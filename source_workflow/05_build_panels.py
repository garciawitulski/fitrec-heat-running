#!/usr/bin/env python3
"""Reconstruct the six local analysis inputs from the original FitRec files.

All working data remain under --work-dir. Original inputs are read-only.
Use --stage inspect for a read-only dependency and input inventory.
"""
from __future__ import annotations
import argparse
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import secrets
import shutil
import subprocess
import sys
import tempfile

BUNDLE = Path(__file__).resolve().parent / "pipeline"
RAW = {
    "endomondoHR.json.gz": "31a49f8ec2fa5d038983e7b3bfe35f5f7eabee581180c803023f011f046681b9",
    "endomondoMeta.json.gz": "fb6956c506aa068f2f7d2a64478a286b5d663e45052caca1020988cffc475b6f",
}
DEPENDENCIES = ("numpy", "pandas", "pyarrow", "pyproj", "xarray", "netCDF4", "scipy", "timezonefinder", "tzdata")

def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def local_input(source, target, immutable=False):
    """Share immutable source bytes where possible; never overwrite either file."""
    target.parent.mkdir(parents=True, exist_ok=True)
    detach = False
    if target.exists():
        if target.stat().st_size != source.stat().st_size or digest(target) != digest(source):
            raise ValueError(f"Existing input differs: {target}")
        detach = not immutable and os.path.samefile(source, target)
        if not detach:
            return
    if immutable:
        try:
            os.link(source, target)
            return
        except OSError:
            pass
    with tempfile.NamedTemporaryFile(prefix=".copy-", suffix=".part", dir=target.parent, delete=False) as handle:
        temporary = Path(handle.name)
        with source.open("rb") as incoming:
            shutil.copyfileobj(incoming, handle, length=1024 * 1024)
    if digest(temporary) != digest(source):
        raise ValueError(f"Input copy checksum mismatch: {target}")
    if target.exists() and not detach:
        raise FileExistsError(f"Destination appeared while copying: {target}")
    temporary.replace(target)

def obtain_raw(raw, download):
    for name, expected in RAW.items():
        target = raw / name
        if not target.exists() and download:
            from urllib.request import urlopen
            raw.mkdir(parents=True, exist_ok=True)
            temporary = raw / (name + ".part")
            print(json.dumps({"downloading": name, "provider": "UC San Diego"}), flush=True)
            with urlopen("https://mcauleylab.ucsd.edu/public_datasets/gdrive/fitrec/" + name, timeout=14400) as response, temporary.open("wb") as out:
                shutil.copyfileobj(response, out, length=1024 * 1024)
            if digest(temporary) != expected:
                raise ValueError(f"Downloaded FitRec release checksum differs: {name}")
            temporary.replace(target)
        if not target.is_file():
            raise FileNotFoundError(f"Missing {name}; provide --raw-dir or use --download")

def install(work, raw, weather):
    marker = work / ".fitrec-source-workspace.json"
    if work.exists() and any(work.iterdir()) and not marker.exists():
        children = list(work.iterdir())
        runner_logs_only = len(children) == 1 and children[0].name == "logs" and children[0].is_dir() and all(
            child.is_file() and child.suffix == ".log" and child.name.startswith("prepare_") for child in children[0].iterdir())
        if not runner_logs_only:
            raise ValueError("Use an empty work directory or an existing FitRec source workspace")
    work.mkdir(parents=True, exist_ok=True)
    marker.write_text(json.dumps({"purpose": "FitRec SSM local reconstruction", "bundle": digest(BUNDLE / "source_manifest.json")}, indent=2) + "\n")
    manifest = json.loads((BUNDLE / "source_manifest.json").read_text())
    for item in manifest["files"]:
        source = BUNDLE / "project" / item["path"]
        if digest(source) != item["sha256"]:
            raise ValueError(f"Bundled source checksum mismatch: {item['path']}")
        target = work / item["path"]
        target.parent.mkdir(parents=True, exist_ok=True)
        if not target.exists() or digest(target) != item["sha256"]:
            shutil.copyfile(source, target)
    shutil.copyfile(BUNDLE / "prepare.py", work / "prepare_source.py")
    for name, expected in RAW.items():
        source = raw / name
        if not source.is_file() or digest(source) != expected:
            raise ValueError(f"Missing or nonmatching original FitRec file: {source}")
        local_input(source, work / "data/raw" / name, immutable=True)
    if weather:
        if (weather / "data/external").is_dir():
            weather = weather / "data/external"
        for name in ("era5_land_mask", "stage1c_full", "revision4_weather_extra"):
            source_dir = weather / name
            if source_dir.exists():
                for source in source_dir.rglob("*"):
                    if name == "stage1c_full" and source.relative_to(source_dir).parts[0] not in ("era5_land", "era5_land_edge"):
                        continue
                    if source.is_file() and source.suffix.lower() in (".json", ".nc", ".nc4", ".npz", ".zip"):
                        local_input(source, work / "data/external" / name / source.relative_to(source_dir), immutable=source.suffix.lower() in (".nc", ".nc4", ".zip"))

def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work-dir", required=True, type=Path)
    p.add_argument("--raw-dir", type=Path)
    p.add_argument("--weather-cache", type=Path)
    p.add_argument("--download", action="store_true", help="Allow missing Copernicus requests using the user's configured CDS client")
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--stage", choices=("inspect", "source", "weather", "panels", "all"), default="all")
    args = p.parse_args(argv)
    work = args.work_dir.resolve()
    raw = args.raw_dir.resolve() if args.raw_dir else work / "data/raw"
    if args.stage == "inspect":
        print(json.dumps({"work_dir": str(work), "record_level_dir": str(work / "data/record_level"),
            "dependencies": {name: importlib.util.find_spec(name) is not None for name in DEPENDENCIES},
            "raw_files": {name: (raw / name).is_file() for name in RAW},
            "weather_cache": str(args.weather_cache) if args.weather_cache else None}, indent=2))
        return 0
    missing = [name for name in DEPENDENCIES if importlib.util.find_spec(name) is None]
    if missing:
        p.error("Missing packages: " + ", ".join(missing) + "; install source_workflow/requirements.txt")
    if args.workers < 1:
        p.error("--workers must be positive")
    # A fresh default raw directory is inside the managed workspace; establish
    # the marker before downloading, after applying the same strict empty/logs guard.
    if args.download and raw == work / "data/raw" and not (work / ".fitrec-source-workspace.json").exists():
        if work.exists() and any(x.name != "logs" for x in work.iterdir()):
            p.error("Use an empty work directory for a fresh source download")
        work.mkdir(parents=True, exist_ok=True)
        (work / ".fitrec-source-workspace.json").write_text(json.dumps({"purpose": "FitRec SSM local reconstruction"}) + "\n")
    obtain_raw(raw, args.download)
    weather_cache = args.weather_cache.resolve() if args.weather_cache and args.stage in ("all", "weather") else None
    install(work, raw, weather_cache)
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    env["FITREC_HASH_SECRET"] = env.get("FITREC_HASH_SECRET") or secrets.token_hex(32)
    stages = ("source", "weather", "panels") if args.stage == "all" else (args.stage,)
    for stage in stages:
        cmd = [sys.executable, "-B", str(work / "prepare_source.py"), stage, "--workers", str(args.workers)]
        if args.download:
            cmd.append("--download")
        print(json.dumps({"stage": stage, "status": "STARTED"}), flush=True)
        subprocess.run(cmd, cwd=work, env=env, check=True)
    print(json.dumps({"status": "COMPLETE", "stages": stages, "record_level_dir": str(work / "data/record_level")}))
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
