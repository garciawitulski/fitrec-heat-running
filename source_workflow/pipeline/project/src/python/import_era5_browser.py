"""Import one locally supplied CDS browser download for the prepared Stage 1B pilot.

This module performs no network requests and reads no credentials. Its separate
success marker authorizes only the prepared pilot; it deliberately does not write
the legacy downloader's unscoped era5_pilot_success.json marker.
"""
from __future__ import annotations
from robust_io import robust_rename

import argparse
from contextlib import contextmanager
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import stat
import sys
import uuid
import zipfile

sys.dont_write_bytecode = True
from project_io import PROJECT, install_write_guard, output_path
from download_era5_points import (
    DATASET, DATA_PAGE, DOC, VARIABLES, check_completed, digest_file,
    inspect_netcdf, now, private_path, request_digest, request_for, save,
)

REQUESTS = "data/external/stage1b_pilot_requests.json"
PREPARATION = "data/external/stage1b_weather_manifest.json"
INDEX = "data/external/era5_download_index.json"
SUCCESS = "data/external/stage1b_browser_pilot_success.json"
SCOPE = "STAGE1B_STRATIFIED_TECHNICAL_PILOT_ONLY"
MAX_POINTS = 24
MAX_PAYLOAD_BYTES = 64 * 1024 * 1024
MAX_MEMBER_BYTES = 32 * 1024 * 1024
MAX_EXPANDED_BYTES = 64 * 1024 * 1024
MAX_MEMBERS = 4


def load_pilot(ordinal):
    """Use only the canonical prepared pilot and verify its input provenance."""
    document = json.loads(private_path(REQUESTS).read_text(encoding="utf-8"))
    if (document.get("scope") != SCOPE or document.get("full_download_allowed") is not False
            or document.get("ready_for_download") is not True or document.get("blocking_reasons")):
        raise ValueError("Prepared Stage 1B pilot is not approved for import")
    entries = document["requests"]
    if not 1 <= len(entries) <= MAX_POINTS or not 1 <= ordinal <= len(entries):
        raise ValueError("Pilot ordinal is outside the prepared bounded request set")
    digests = []
    for item in entries:
        request = request_for(item)
        # This importer is deliberately limited to the current one-day pilot.
        if item["start_date"] != item["end_date"] or item.get("cds_request") != request:
            raise ValueError("Prepared pilot request shape changed; review required")
        token = request_digest(request)
        if item.get("request_sha256") != token:
            raise ValueError("Prepared request integrity failed")
        digests.append(token)
    if len(digests) != len(set(digests)):
        raise ValueError("Prepared pilot requests are duplicated")
    preparation = json.loads(private_path(PREPARATION).read_text(encoding="utf-8"))
    if preparation.get("request_digests") != digests:
        raise ValueError("Prepared pilot selection differs from its manifest")
    provenance = document["provenance"]
    for name in ("sessions", "clock"):
        if (preparation["provenance"].get(name + "_sha256") != provenance[name + "_sha256"]
                or digest_file(output_path(provenance[name + "_path"])) != provenance[name + "_sha256"]):
            raise ValueError("Prepared pilot input provenance changed")
    authorization = {"scope": SCOPE, "allowed_request_digests": digests,
                     "requests_file": REQUESTS, "full_download_allowed": False,
                     "sessions_sha256": provenance["sessions_sha256"],
                     "clock_sha256": provenance["clock_sha256"]}
    return entries[ordinal - 1], authorization


def joint_physical_validation(files):
    """Check paired hourly values without clipping, filling or changing units."""
    import numpy as np
    import xarray as xr
    found = {}
    for path in files:
        with xr.open_dataset(path, engine="netcdf4") as data:
            for short, long in (("t2m", "2m_temperature"), ("d2m", "2m_dewpoint_temperature")):
                aliases = [key for key in (short, long) if key in data.data_vars]
                if len(aliases) > 1 or (aliases and short in found):
                    raise ValueError("Ambiguous or repeated weather variable")
                if aliases:
                    found[short] = np.asarray(data[aliases[0]].values).reshape(-1)
    if set(found) != {"t2m", "d2m"} or found["t2m"].shape != found["d2m"].shape:
        raise ValueError("Weather variables do not form one paired series")
    temperature, dewpoint = found["t2m"], found["d2m"]
    joint = np.isfinite(temperature) & np.isfinite(dewpoint)
    positive = all(bool((values[np.isfinite(values)] > 0).all()) for values in found.values())
    infinite = any(bool(np.isinf(values).any()) for values in found.values())
    above_air = int((joint & (dewpoint > temperature + .1)).sum())
    coverage = float(joint.mean()) if joint.size else 0.
    result = {"requested_calendar_hours": int(joint.size), "joint_finite_hours": int(joint.sum()),
              "joint_finite_fraction": coverage, "positive_kelvin_check": positive,
              "infinite_values_present": infinite, "dewpoint_exceeds_air_by_over_0p1K_hours": above_air,
              "first_point_gate_pass": coverage > .90 and positive and not infinite and above_air == 0,
              "threshold_scope": "First-point transport check over requested calendar hours; not full pilot run-hour assessment",
              "full_download_allowed": False}
    if not result["first_point_gate_pass"]:
        raise ValueError("Paired finite coverage or physical weather checks failed")
    return result


def strict_metadata(files, request):
    """Check tiny point-series shapes before loading potentially compressed data."""
    import numpy as np
    import xarray as xr
    for path in files:
        with xr.open_dataset(path, engine="netcdf4", cache=False,
                             decode_times=False, create_default_indexes=False) as data:
            time_name = next((name for name in ("time", "valid_time") if name in data.coords), None)
            if time_name is None or data[time_name].ndim != 1 or data[time_name].size != 24:
                raise ValueError("Expected one one-day hourly time dimension")
            time_dimension = data[time_name].dims[0]
            for coord in ("latitude", "longitude"):
                if coord not in data.coords or data[coord].size != 1:
                    raise ValueError("Expected singleton geographic coordinates")
                value = float(np.asarray(data[coord].values).reshape(-1)[0])
                lower, upper = (-90, 90) if coord == "latitude" else (-180, 360)
                if not np.isfinite(value) or not lower <= value <= upper:
                    raise ValueError("Invalid weather coordinate range")
                delta = value - request["location"][coord]
                distance = abs((delta + 180) % 360 - 180) if coord == "longitude" else abs(delta)
                if distance > .051:
                    raise ValueError("Weather point differs from requested nominal cell")
            for name in ("t2m", "d2m", *VARIABLES):
                if name in data.data_vars:
                    variable = data[name]
                    if (time_dimension not in variable.dims or variable.sizes[time_dimension] != 24
                            or any(size != 1 for dim, size in variable.sizes.items() if dim != time_dimension)):
                        raise ValueError("Weather variable is not indexed by the hourly point-series axis")


def validated(files, request):
    strict_metadata(files, request)
    result = inspect_netcdf(files, request)
    result["paired_physical_checks"] = joint_physical_validation(files)
    result["pilot_usable"] = True
    return result


def safe_unpack(payload, staging):
    """Bound expanded bytes and reject paths, links and non-NetCDF members."""
    if not zipfile.is_zipfile(payload):
        with payload.open("rb") as stream:
            magic = stream.read(8)
        if not (magic.startswith(b"CDF") or magic == b"\x89HDF\r\n\x1a\n"):
            raise ValueError("Browser payload is not recognized NetCDF or ZIP")
        return [payload]
    with zipfile.ZipFile(payload) as archive:
        members = archive.infolist()
        if not 1 <= len(members) <= MAX_MEMBERS:
            raise ValueError("Browser archive member count exceeds the bounded pilot")
        names = set()
        expanded = 0
        for member in members:
            name = member.filename
            mode = member.external_attr >> 16
            # Flattening is not used to excuse traversal or ambiguous names.
            if (member.is_dir() or "\\" in name or ":" in name
                    or PurePosixPath(name).is_absolute() or PureWindowsPath(name).is_absolute()
                    or any(part in (".", "..") for part in name.split("/"))
                    or len(PurePosixPath(name).parts) != 1 or not name.lower().endswith(".nc")
                    or name.casefold() in names or member.flag_bits & 1
                    or (stat.S_IFMT(mode) not in (0, stat.S_IFREG))):
                raise ValueError("Unsafe or unexpected browser archive member")
            if not 0 < member.file_size <= MAX_MEMBER_BYTES:
                raise ValueError("Browser archive member exceeds the bounded pilot size")
            expanded += member.file_size
            if expanded > MAX_EXPANDED_BYTES:
                raise ValueError("Browser archive expanded size exceeds the bounded pilot")
            names.add(name.casefold())
        files = []
        for i, member in enumerate(members):
            target = staging / f"{i:02d}.nc"
            written = 0
            with archive.open(member) as source, target.open("xb") as destination:
                while block := source.read(min(1024 * 1024, MAX_MEMBER_BYTES + 1 - written)):
                    written += len(block)
                    if written > member.file_size or written > MAX_MEMBER_BYTES:
                        raise ValueError("Browser archive expanded size mismatch")
                    destination.write(block)
            if written != member.file_size:
                raise ValueError("Browser archive member was truncated")
            files.append(target)
    return files


def immutable_json(path, value):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(value, handle, indent=2, ensure_ascii=True)
        handle.write("\n")
    path.chmod(stat.S_IREAD)


@contextmanager
def import_lock():
    lock = private_path("data/external/.era5_browser_import.lock")
    lock.parent.mkdir(parents=True, exist_ok=True)
    with lock.open("x", encoding="utf-8") as handle:
        handle.write("Browser import in progress; a stale lock needs explicit review.\n")
    try:
        yield
    finally:
        lock.unlink()


def check_scope_marker(authorization):
    marker = json.loads(private_path(SUCCESS).read_text(encoding="utf-8"))
    if (marker.get("pilot_authorization") != authorization
            or marker.get("request_sha256") != authorization["allowed_request_digests"][0]
            or marker.get("status") != "COMPLETE"
            or request_digest(marker["request"]) != marker["request_sha256"]):
        raise ValueError("First-point marker does not authorize this prepared pilot")
    recorded = {entry["path"] for entry in marker["files"]}
    if not set(marker["netcdf_files"]).issubset(recorded):
        raise ValueError("First-point NetCDF files lack integrity receipts")
    check_completed(marker)
    files = [private_path(name) for name in marker["netcdf_files"]]
    validated(files, marker["request"])
    return marker


def register(manifest, ordinal, authorization):
    """Update the compatible index while preserving immutable existing receipts."""
    index_path = private_path(INDEX)
    before = index_path.read_bytes() if index_path.exists() else None
    index = json.loads(before) if before is not None else {"completed": []}
    rows = index["completed"]
    tokens = [row["request_sha256"] for row in rows]
    if len(tokens) != len(set(tokens)):
        raise ValueError("Existing weather index has duplicate requests")
    row = {key: manifest[key] for key in ("cell_id", "request_sha256", "netcdf_files", "validation")}
    if manifest["request_sha256"] in tokens:
        previous = rows[tokens.index(manifest["request_sha256"])]
        if previous != row:
            raise ValueError("Existing weather index conflicts with the validated receipt")
    else:
        if (index_path.read_bytes() if index_path.exists() else None) != before:
            raise RuntimeError("Weather index changed concurrently; retry after review")
        save(index_path, {**index, "updated_at_utc": now(), "selected_points_current_run": 1,
                          "completed": rows + [row]})
    marker_path = private_path(SUCCESS)
    if ordinal == 1:
        if marker_path.exists():
            check_scope_marker(authorization)
        else:
            immutable_json(marker_path, {**manifest, "pilot_authorization": authorization})


def import_browser(source_relative, ordinal=1):
    """Import a project-local source; do not alter that supplied original."""
    item, authorization = load_pilot(ordinal)
    source = output_path(source_relative)
    if not source.is_file() or not 0 < source.stat().st_size <= MAX_PAYLOAD_BYTES:
        raise ValueError("Browser payload missing or exceeds the bounded pilot size")
    source_digest = digest_file(source)
    request = item["cds_request"]
    folder = private_path("data/external/era5_points/" + item["request_sha256"])
    with import_lock():
        if ordinal > 1:
            check_scope_marker(authorization)
        if folder.exists():
            manifest_path = folder / "manifest.json"
            if not manifest_path.is_file():
                raise ValueError("Unregistered weather artifacts already exist; review required")
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            if (manifest.get("status") != "COMPLETE" or manifest.get("request") != request
                    or manifest.get("request_sha256") != item["request_sha256"]):
                raise ValueError("Existing weather receipt differs from this request")
            check_completed(manifest)
            if not set(manifest["netcdf_files"]).issubset({entry["path"] for entry in manifest["files"]}):
                raise ValueError("Existing NetCDF files lack integrity receipts")
            if source_digest not in {entry["sha256"] for entry in manifest["files"]}:
                raise ValueError("A different payload is already registered; refusing replacement")
            validated([private_path(name) for name in manifest["netcdf_files"]], request)
            register(manifest, ordinal, authorization)
            return {"status": "REUSED_VERIFIED", "ordinal": ordinal, "full_download_allowed": False}
        staging = private_path("data/external/era5_browser_staging/" + uuid.uuid4().hex)
        staging.mkdir(parents=True, exist_ok=False)
        suffix = ".zip" if zipfile.is_zipfile(source) else ".nc"
        payload = staging / ("response" + suffix)
        try:
            with source.open("rb") as src, payload.open("xb") as destination:
                copied = 0
                while block := src.read(1024 * 1024):
                    copied += len(block)
                    if copied > MAX_PAYLOAD_BYTES:
                        raise ValueError("Browser source exceeded the copy size bound")
                    destination.write(block)
            if digest_file(payload) != source_digest or digest_file(source) != source_digest:
                raise ValueError("Browser source changed during immutable copy")
            payload.chmod(stat.S_IREAD)
            files = safe_unpack(payload, staging)
            validation = validated(files, request)
            all_files = list(dict.fromkeys([payload] + files))
            for path in all_files:
                path.chmod(stat.S_IREAD)
            folder.parent.mkdir(parents=True, exist_ok=True)
            # Windows rename refuses a destination created concurrently.
            if folder.exists():
                raise RuntimeError("Weather destination appeared concurrently; review required")
            robust_rename(staging, folder)
            files = [folder / path.name for path in files]
            all_files = [folder / path.name for path in all_files]
            for variable in validation["variables"].values():
                variable["file"] = (folder / Path(variable["file"]).name).relative_to(PROJECT).as_posix()
            manifest = {"dataset": DATASET, "cell_id": item["cell_id"], "request": request,
                        "request_sha256": item["request_sha256"], "status": "COMPLETE",
                        "completed_at_utc": now(), "validation": validation,
                        "netcdf_files": [path.relative_to(PROJECT).as_posix() for path in files],
                        "files": [{"path": path.relative_to(PROJECT).as_posix(), "bytes": path.stat().st_size,
                                   "sha256": digest_file(path)} for path in all_files],
                        "acquisition": {"route": "CDS_BROWSER_DOWNLOAD_DECLARED", "api_transport_used": False,
                                        "transport_verified_by_importer": False, "provider_job_id": "UNRESOLVED",
                                        "source_path": source.relative_to(PROJECT).as_posix(),
                                        "source_sha256": source_digest, "imported_at_utc": now(),
                                        "dataset_url": DATA_PAGE, "documentation_url": DOC,
                                        "provider": "Copernicus C3S / ECMWF (declared browser source)",
                                        "provider_version": "UNRESOLVED; see original payload attributes",
                                        "license": "CC-BY per dataset documentation; acceptance is not verified by this importer"},
                        "pilot_authorization": authorization,
                        "privacy": "Private location-linked weather subset; do not commit or publicly disclose"}
            immutable_json(folder / "manifest.json", manifest)
            register(manifest, ordinal, authorization)
            return {"status": "IMPORTED_VALIDATED", "ordinal": ordinal, "full_download_allowed": False}
        except Exception as exc:
            # Retain failed original/extraction bytes privately for diagnosis.
            if staging.exists():
                for path in staging.iterdir():
                    if path.is_file():
                        path.chmod(stat.S_IREAD)
                immutable_json(staging / "import_failure.json", {"status": "REJECTED",
                               "error_class": type(exc).__name__, "recorded_at_utc": now(),
                               "source_sha256": source_digest, "full_download_allowed": False})
            raise


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", required=True, help="Project-relative original browser payload")
    parser.add_argument("--ordinal", type=int, default=1, choices=range(1, MAX_POINTS + 1),
                        help="Prepared Stage 1B pilot point number; default 1")
    args = parser.parse_args(argv)
    install_write_guard()
    result = import_browser(args.source, args.ordinal)
    print(f"Browser pilot point {result['ordinal']}: {result['status']}; full acquisition remains disabled", flush=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        print(f"Browser import stopped: {type(exc).__name__}; sensitive details suppressed", flush=True)
        raise SystemExit(1)
