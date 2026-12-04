"""Private, pilot-gated ERA5-Land point time-series acquisition through CDS.

Credentials are read only by the standard CDS client from its local configuration.
No credentials, coordinates, cell identifiers or signed URLs are logged. All
outputs, caches and temporary files remain within this research project.
"""
from __future__ import annotations
from robust_io import robust_rename

import argparse
import contextlib
from datetime import date, datetime, timezone
import hashlib
import importlib.metadata
import io
import json
import logging
import os
from pathlib import Path
import shutil
import stat
import sys
import tempfile
from urllib.parse import urlsplit
import warnings
import zipfile

sys.dont_write_bytecode = True
from project_io import PROJECT, install_write_guard, output_path, write_json

VENDOR = PROJECT / ".vendor/cdsapi"
if VENDOR.exists():
    sys.path.insert(0, str(VENDOR))

DATASET = "reanalysis-era5-land-timeseries"
CATALOGUE = "https://cds.climate.copernicus.eu/api/catalogue/v1/collections/" + DATASET
DATA_PAGE = "https://cds.climate.copernicus.eu/datasets/" + DATASET
DOC = "https://confluence.ecmwf.int/spaces/CKB/pages/536218894/ERA5-Land+hourly+Analysis+Ready+Cloud+Optimised+ARCO+data+on+single+levels+from+1950+to+present+Product+User+Guide+PUG"
VARIABLES = ["2m_temperature", "2m_dewpoint_temperature"]
EXTERNAL = "data/external"


def now():
    return datetime.now(timezone.utc).isoformat()


def digest_file(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def private_path(relative):
    """Constrain active location-linked files to the private external directory."""
    path = output_path(relative)
    if not path.is_relative_to(output_path(EXTERNAL)):
        raise ValueError("Location-linked weather files must remain in data/external")
    return path


def save(path, value):
    """Preserve prior operational metadata through the shared versioned writer.

    Active files stay in data/external. Prior versions are preserved under the
    project's separately ignored data/metadata/versions/data/external directory.
    """
    relative = Path(path).resolve().relative_to(PROJECT).as_posix()
    private_path(relative)
    write_json(relative, value)


def request_for(item):
    lat, lon = float(item["latitude"]), float(item["longitude"])
    if not (-90 <= lat <= 90 and -180 <= lon <= 179.9):
        raise ValueError("Invalid geographic range")
    start, end = date.fromisoformat(item["start_date"]), date.fromisoformat(item["end_date"])
    if start > end or start < date(1950, 1, 2):
        raise ValueError("Invalid date range")
    if not isinstance(item["cell_id"], str) or not item["cell_id"]:
        raise ValueError("Nonempty cell_id required")
    return {"variable": VARIABLES.copy(), "date": [f"{start}/{end}"],
        "location": {"longitude": lon, "latitude": lat}, "data_format": "netcdf"}


def request_digest(request):
    return hashlib.sha256(json.dumps({"dataset": DATASET, "request": request}, sort_keys=True).encode()).hexdigest()


def verify_source():
    import requests
    response = requests.get(CATALOGUE, timeout=60)
    response.raise_for_status()
    catalogue = response.json()
    form_url = next(x["href"] for x in catalogue["links"] if x["rel"] == "form")
    if urlsplit(form_url).hostname != "object-store.os-api.cci2.ecmwf.int":
        raise RuntimeError("Unexpected official form hosting; review required")
    response = requests.get(form_url, timeout=60)
    response.raise_for_status()
    form = response.json()
    widgets = {w["name"]: w for w in form}
    if not all(v in widgets["variable"]["details"]["values"] for v in VARIABLES):
        raise RuntimeError("Official variable availability changed")
    if widgets["location"]["type"] != "GeographicLocationWidget" or widgets["date"]["type"] != "DateRangeWidget":
        raise RuntimeError("Official request schema changed")
    return {"verified_at_utc": now(), "provider": "Copernicus C3S / ECMWF", "dataset": DATASET,
        "doi": "10.24381/ee82e357", "catalogue_url": CATALOGUE, "dataset_url": DATA_PAGE,
        "documentation_url": DOC, "form_url": form_url,
        "license": catalogue["license"], "access_restrictions": "CDS account and manually accepted dataset terms",
        "provider_version": catalogue.get("version", "UNRESOLVED; continuously updated dataset"),
        "access_date_utc": now(), "geographic_coverage": catalogue["extent"]["spatial"],
        "temporal_coverage_catalogue": catalogue["extent"]["temporal"],
        "current_available_date_range": widgets["date"]["details"],
        "sampling": "Hourly UTC; nearest provider grid point, nominal 0.1 degrees",
        "variables": VARIABLES, "units_expected": "K", "purpose": "Feasibility thermal support; not a frozen exposure model",
        "format": "netcdf", "form_snapshot": form,
        "schema_verification": "Official catalogue form plus current official frontend serializer: date is list of slash-separated ranges, location is longitude/latitude object"}


def inspect_netcdf(files, request):
    import numpy as np
    import xarray as xr
    from datetime import timedelta
    start, end = [date.fromisoformat(x) for x in request["date"][0].split("/")]
    expected = np.arange(np.datetime64(start.isoformat(), "h"), np.datetime64((end+timedelta(days=1)).isoformat(), "h"))
    found = {}
    for path in files:
        with xr.open_dataset(path, engine="netcdf4") as dataset:
            time_name = next((x for x in ("time", "valid_time") if x in dataset.coords), None)
            if time_name is None:
                raise ValueError("Missing NetCDF time coordinate")
            times = np.asarray(dataset[time_name].values).reshape(-1).astype("datetime64[ns]")
            if not np.array_equal(times, expected.astype("datetime64[ns]")):
                raise ValueError("Incomplete or unexpected hourly time coverage")
            for coord in ("latitude", "longitude"):
                values = np.asarray(dataset[coord].values).reshape(-1)
                if values.size != 1 or not np.isfinite(values[0]):
                    raise ValueError("Expected one valid grid point")
                delta = abs(float(values[0]) - request["location"][coord])
                if coord == "longitude":
                    delta = min(delta, 360-delta)
                if delta > 0.051:
                    raise ValueError("Returned grid point is not nearest nominal 0.1 degree cell")
            for short, longname in (("t2m", "2m_temperature"), ("d2m", "2m_dewpoint_temperature")):
                key = next((x for x in (short, longname) if x in dataset.data_vars), None)
                if key is None:
                    continue
                values = np.asarray(dataset[key].values).reshape(-1)
                if dataset[key].attrs.get("units") not in ("K", "kelvin", "Kelvin"):
                    raise ValueError("Temperature units are not verified Kelvin")
                if values.size != expected.size:
                    raise ValueError("Temperature shape differs from point time series")
                finite = np.isfinite(values)
                found[longname] = {"netcdf_name": key, "units": "K", "expected_hours": len(expected),
                    "finite_hours": int(finite.sum()), "missing_hours": int((~finite).sum()),
                    "file": path.relative_to(PROJECT).as_posix()}
    if set(found) != set(VARIABLES):
        raise ValueError("Requested temperature or dewpoint variable absent")
    return {"status": "PASS", "hourly_UTC_axis": "PASS", "nearest_point": "PASS", "variables": found,
        "pilot_usable": all(v["finite_hours"] > 0 for v in found.values())}


def check_completed(manifest):
    for f in manifest["files"]:
        path = private_path(f["path"])
        if not path.exists() or path.stat().st_size != f["bytes"] or digest_file(path) != f["sha256"]:
            raise RuntimeError("Completed weather artifact changed; refusing overwrite")


def acquire(client, item, request, source):
    token = request_digest(request)
    folder = private_path(f"{EXTERNAL}/era5_points/{token}")
    folder.mkdir(parents=True, exist_ok=True)
    manifest_path = folder / "manifest.json"
    if manifest_path.exists():
        previous = json.loads(manifest_path.read_text(encoding="utf-8"))
        if previous.get("status") == "COMPLETE":
            check_completed(previous)
            return previous
    manifest = {"dataset": DATASET, "cell_id": item["cell_id"], "request": request,
        "request_sha256": token, "status": "REQUESTED", "requested_at_utc": now(),
        "source_manifest": f"{EXTERNAL}/era5_source_manifest.json", "license": source["license"],
        "privacy": "Private location-linked weather subset; do not commit or publicly disclose"}
    save(manifest_path, manifest)
    pending = folder / "response.part"
    payloads = list(folder.glob("response.nc")) + list(folder.glob("response.zip"))
    if payloads:
        raise RuntimeError("Unregistered finalized payload exists; review before resuming")
    # CDS/multiurl handles interruption during its active download. A later run
    # starts that incomplete request again; completed verified points are reused.
    if pending.exists():
        preserved = folder / ("response.interrupted." + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f") + ".part")
        robust_rename(pending, preserved)
    for incomplete in folder.glob("[0-9][0-9].nc"):
        robust_rename(incomplete, incomplete.with_name(incomplete.stem + ".interrupted." + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f") + ".nc"))
    client.retrieve(DATASET, request, str(pending))
    if not pending.exists() or pending.stat().st_size == 0:
        raise RuntimeError("CDS produced no data payload")
    files = []
    if zipfile.is_zipfile(pending):
        final = folder / "response.zip"
        with zipfile.ZipFile(pending) as archive:
            if archive.testzip() is not None:
                raise ValueError("CDS archive CRC failed")
            members = [x for x in archive.infolist() if not x.is_dir()]
            if not members or any(not m.filename.lower().endswith(".nc") for m in members):
                raise ValueError("Unexpected archive format")
            for i, member in enumerate(members):
                target = folder / f"{i:02d}.nc"
                with archive.open(member) as src, target.open("xb") as dst:
                    shutil.copyfileobj(src, dst)
                files.append(target)
    else:
        with pending.open("rb") as stream:
            magic = stream.read(8)
        if not (magic.startswith(b"CDF") or magic == b"\x89HDF\r\n\x1a\n"):
            raise ValueError("CDS payload is not recognized NetCDF")
        final = folder / "response.nc"
        files = [pending]
    validation = inspect_netcdf(files, request)
    robust_rename(pending, final)
    files = [final if f == pending else f for f in files]
    for variable in validation["variables"].values():
        if variable["file"].endswith("/response.part"):
            variable["file"] = final.relative_to(PROJECT).as_posix()
    all_files = list(dict.fromkeys([final] + files))
    for path in all_files:
        path.chmod(stat.S_IREAD)
    manifest.update(status="COMPLETE", completed_at_utc=now(), validation=validation,
        netcdf_files=[f.relative_to(PROJECT).as_posix() for f in files],
        files=[{"path": f.relative_to(PROJECT).as_posix(), "bytes": f.stat().st_size, "sha256": digest_file(f)} for f in all_files])
    save(manifest_path, manifest)
    return manifest


MASSIVE_DOWNLOAD_POINTS = 24  # anything beyond the fixed pilot size


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--requests", default=f"{EXTERNAL}/era5_requests.json")
    parser.add_argument("--limit", type=int, default=1, help="Default one pilot point; 0 means all after successful pilot")
    parser.add_argument("--credentials-ready", action="store_true", help="User confirmed local CDS credentials and accepted dataset terms")
    parser.add_argument("--dry-run", action="store_true", help="Validate request shapes without reading credentials or submitting requests")
    args = parser.parse_args()
    if args.limit < 0:
        raise ValueError("Limit cannot be negative")
    install_write_guard()
    temp = output_path(".tmp/cds-runtime")
    temp.mkdir(parents=True, exist_ok=True)
    os.environ["TMP"] = os.environ["TEMP"] = str(temp)
    tempfile.tempdir = str(temp)
    input_path = private_path(args.requests)
    entries = json.loads(input_path.read_text(encoding="utf-8"))
    if isinstance(entries, dict):
        # Check canonical project readiness before shaping requests, dry-run
        # validation, credentials, provider metadata or any other network call.
        # Do not log blocking reasons: they can contain private diagnostics.
        if entries.get("ready_for_download") is not True or entries.get("blocking_reasons"):
            print("ERA5 acquisition blocked: project request readiness is not approved; no network request submitted", flush=True)
            return 2
        entries = entries["requests"]
    if not entries:
        raise ValueError("No weather points supplied")
    shaped = [(item, request_for(item)) for item in entries]
    if args.limit:
        shaped = shaped[:args.limit]
    if args.dry_run:
        print(f"Request validation PASS: {len(shaped)} selected point(s); credentials not accessed", flush=True)
        return 0
    if len(shaped) > MASSIVE_DOWNLOAD_POINTS:
        # Approved 2026-09-28: massive downloads require the full test suite green on the current code.
        from test_gate import require_green
        require_green()
    if not args.credentials_ready:
        print("CDS credentials/terms readiness not confirmed; no weather request submitted", flush=True)
        return 2
    pilot_path = output_path(f"{EXTERNAL}/era5_pilot_success.json")
    if len(shaped) > 1:
        if not pilot_path.exists():
            raise RuntimeError("Run and validate --limit 1 before batch retrieval")
        pilot = json.loads(pilot_path.read_text(encoding="utf-8"))
        check_completed(pilot)
        if not pilot["validation"]["pilot_usable"]:
            raise RuntimeError("Prior pilot did not contain usable temperatures")
    source = verify_source()
    save(output_path(f"{EXTERNAL}/era5_source_manifest.json"), source)
    min_date = date.fromisoformat(source["current_available_date_range"]["minStart"])
    max_date = date.fromisoformat(source["current_available_date_range"]["maxEnd"])
    if any(date.fromisoformat(x[0]["start_date"]) < min_date or date.fromisoformat(x[0]["end_date"]) > max_date for x in shaped):
        raise ValueError("Requested dates outside currently available provider range")
    packages = {d.metadata["Name"]: d.version for d in importlib.metadata.distributions(path=[str(VENDOR)])}
    save(output_path(f"{EXTERNAL}/era5_environment_manifest.json"), {"python": sys.version, "local_vendor_packages": packages,
        "netcdf4": importlib.metadata.version("netCDF4"), "xarray": importlib.metadata.version("xarray"), "recorded_at_utc": now()})
    import cdsapi
    logging.disable(logging.CRITICAL)
    warnings.filterwarnings("ignore")
    sink = io.StringIO()
    with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
        client = cdsapi.Client(quiet=True, debug=False, progress=False, verify=True, timeout=120, retry_max=3, sleep_max=15,
            info_callback=lambda *a, **k: None, warning_callback=lambda *a, **k: None,
            error_callback=lambda *a, **k: None, debug_callback=lambda *a, **k: None)
    endpoint = urlsplit(client.url)
    if endpoint.scheme != "https" or endpoint.hostname != "cds.climate.copernicus.eu" or endpoint.path.rstrip("/") != "/api":
        raise RuntimeError("Local CDS client endpoint differs from the official CDS API")
    index_path = output_path(f"{EXTERNAL}/era5_download_index.json")
    previous_index = json.loads(index_path.read_text(encoding="utf-8")) if index_path.exists() else {"completed": []}
    index = {x["request_sha256"]: x for x in previous_index["completed"]}
    for i, (item, request) in enumerate(shaped, 1):
        print(f"Retrieving/validating weather point {i}/{len(shaped)}", flush=True)
        with contextlib.redirect_stdout(sink), contextlib.redirect_stderr(sink):
            manifest = acquire(client, item, request, source)
        index[manifest["request_sha256"]] = {"cell_id": item["cell_id"], "request_sha256": manifest["request_sha256"],
            "netcdf_files": manifest["netcdf_files"], "validation": manifest["validation"]}
        if len(shaped) == 1 and manifest["validation"]["pilot_usable"]:
            save(pilot_path, manifest)
        save(index_path, {"updated_at_utc": now(), "selected_points_current_run": len(shaped), "completed": list(index.values())})
        print(f"Weather point {i}/{len(shaped)} complete; integrity and hourly coverage verified", flush=True)
        sink.seek(0)
        sink.truncate(0)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as exc:
        # Never print raw remote errors: they can contain signed URLs or request locations.
        response = getattr(exc, "response", None)
        code = getattr(response, "status_code", None)
        print(f"ERA5 acquisition stopped: {type(exc).__name__}; HTTP status={code}; sensitive error details suppressed", flush=True)
        raise SystemExit(1)
