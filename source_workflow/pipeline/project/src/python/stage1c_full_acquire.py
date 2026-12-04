"""Stage 1C full weather acquisition: ERA5-Land (primary, land-aware) and ERA5 (uniform sensitivity).

Plan -> scratch download -> validation -> checksum -> robust move -> immutable receipt.
Requests are deterministic per grid point and merged date window, so they are
idempotent and resumable: an existing receipt is revalidated by checksum and never
replaced. Massive runs require FITREC_SCRATCH_DIR and a green test gate
(`test_gate.require_green()`) immediately before the first request. No HR value is
read; coordinates stay in private files and progress output carries counts only.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import date, datetime, timedelta, timezone
import hashlib
import json
import logging
import os
from pathlib import Path
import stat
import sys
import threading
import time

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

from project_io import PROJECT, install_write_guard, output_path, sha256, utc_now, write_json
from robust_io import release_handles, require_explicit_scratch, robust_rename

ROOT = "data/external/stage1c_full"
SOURCES = {
    "era5_land": {"dataset": "reanalysis-era5-land-timeseries", "grid": 0.1},
    "era5": {"dataset": "reanalysis-era5-single-levels-timeseries", "grid": 0.25},
}
VARIABLES = ["2m_temperature", "2m_dewpoint_temperature"]
WINDOW_GAP_DAYS = 365  # dates closer than this share one request window (bounds the request count)
PHYSICAL_KELVIN = (180.0, 340.0)
MAX_PAYLOAD_BYTES = 256 * 1024 * 1024
# The CDS rejects new jobs once a per-user queue for the dataset is full ("number queued requests ...
# temporarily limited"): six parallel jobs were rejected, four ran; throttled jobs wait and do not use attempts.
DEFAULT_WORKERS = 4
THROTTLE_MARKERS = ("queued requests", "temporarily limited", "too many requests")
THROTTLE_WAITS = 20
NETWORK_WAITS = 40  # connection errors (e.g. an outage or sleep) pause the worker instead of consuming attempts
POLL_SLEEP_MAX = 5
# release_handles() closes every cached NetCDF handle process-wide and HDF5 is not thread-safe, so all local
# file work (moves, unpacking, validation, checksums) is serialised; only provider downloads run in parallel.
LOCAL_IO_LOCK = threading.RLock()
VENDOR = PROJECT / ".vendor/cdsapi"
if VENDOR.exists():
    sys.path.insert(0, str(VENDOR))
CANDIDATES = "data/interim/private/stage1c_cohort_spatial_candidates.parquet"
SESSIONS = "data/interim/stage1b_sessions.parquet"


def private(relative):
    path = output_path(relative)
    if not path.is_relative_to(output_path(ROOT)):
        raise ValueError("Full-linkage weather artifacts must stay in their private subtree")
    return path


def cell_key(latitude, longitude, grid):
    lat = round(round(float(latitude) / grid) * grid, 4)
    lon = round(((round(float(longitude) / grid) * grid + 180) % 360) - 180, 4)
    return f"{lat:.4f},{lon:.4f}"


def bracket_hours(start_utc, end_utc):
    """Stage 1B bracket rule: whole UTC hours floor(start)..ceil(end), inclusive."""
    first = int(np.floor(start_utc / 3600) * 3600)
    last = int(np.ceil(end_utc / 3600) * 3600)
    return range(first, last + 1, 3600)


def session_dates(start_utc, end_utc):
    return sorted({datetime.fromtimestamp(h, timezone.utc).date() for h in bracket_hours(start_utc, end_utc)})


def windows(dates, gap_days=WINDOW_GAP_DAYS):
    """Merge sorted dates into [start, end] windows whenever the gap is at most gap_days."""
    dates = sorted(set(dates))
    if not dates:
        return []
    out, start, previous = [], dates[0], dates[0]
    for day in dates[1:]:
        if (day - previous).days > gap_days:
            out.append((start, previous))
            start = day
        previous = day
    out.append((start, previous))
    return out


def request_for(source, key, start, end):
    latitude, longitude = (float(x) for x in key.split(","))
    return {"variable": list(VARIABLES), "date": [f"{start.isoformat()}/{end.isoformat()}"],
            "location": {"longitude": longitude, "latitude": latitude}, "data_format": "netcdf"}


def digest(source, request):
    return hashlib.sha256(json.dumps({"dataset": SOURCES[source]["dataset"], "request": request}, sort_keys=True).encode()).hexdigest()


def history_sessions():
    """History sessions (outcome and non-outcome) with nominal cell, GPS proxy and bracket dates (private)."""
    candidates = pd.read_parquet(output_path(CANDIDATES), columns=[
        "session_hash", "user_hash", "geo_mean_y", "geo_mean_x", "rounded_latitude", "rounded_longitude",
        "cell_key", "central_lsm", "all_eligible_HR_history"])
    candidates = candidates.loc[candidates.all_eligible_HR_history]
    clock = pd.read_parquet(output_path(SESSIONS), columns=["session_hash", "canonical_start_utc", "canonical_end_utc"])
    frame = candidates.merge(clock, on="session_hash", how="left", validate="one_to_one")
    if frame[["canonical_start_utc", "canonical_end_utc"]].isna().any().any():
        raise ValueError("History session without canonical clock")
    return frame.reset_index(drop=True)


def plan(source, required):
    """required: {cell_key: iterable of dates} -> deterministic request entries."""
    entries = []
    for key in sorted(required):
        for start, end in windows(required[key]):
            request = request_for(source, key, start, end)
            entries.append({"source": source, "cell_key": key, "start_date": start.isoformat(), "end_date": end.isoformat(),
                            "request": request, "request_sha256": digest(source, request)})
    if len({e["request_sha256"] for e in entries}) != len(entries):
        raise ValueError("Duplicate request digests in plan")
    return entries


def era5_land_phase1(frame, mask):
    """Land central cells, plus every land cell in the 3x3 of a marine centre, with the dates that could use it."""
    from stage1c_spatial import neighbourhood
    required = {}
    frame = frame.assign(dates=[session_dates(a, b) for a, b in zip(frame.canonical_start_utc, frame.canonical_end_utc)])
    for (lat, lon), group in frame.groupby(["rounded_latitude", "rounded_longitude"], sort=True):
        dates = set().union(*group.dates)
        if float(group.central_lsm.iloc[0]) > .5:
            required.setdefault(cell_key(lat, lon, .1), set()).update(dates)
        else:
            first = group.iloc[0]
            cells = neighbourhood(float(first.geo_mean_y), float(first.geo_mean_x), float(lat), float(lon), 1, mask=mask)
            for row in cells.loc[cells.land_cell & cells.ring.eq(1)].itertuples():
                required.setdefault(cell_key(row.candidate_latitude, row.candidate_longitude, .1), set()).update(dates)
    return required


def era5_required(frame):
    """ERA5 sensitivity: every history session at its nearest 0.25-degree point (uniform, no land rule)."""
    required = {}
    for lat, lon, start, end in zip(frame.geo_mean_y, frame.geo_mean_x, frame.canonical_start_utc, frame.canonical_end_utc):
        required.setdefault(cell_key(lat, lon, .25), set()).update(session_dates(start, end))
    return required


def validate(files, entry):
    """Structure, coordinates, hourly UTC axis, units, physics and missingness of one point series."""
    import xarray as xr
    start, end = date.fromisoformat(entry["start_date"]), date.fromisoformat(entry["end_date"])
    expected = np.arange(np.datetime64(start.isoformat(), "h"), np.datetime64((end + timedelta(days=1)).isoformat(), "h"))
    latitude, longitude = (float(x) for x in entry["cell_key"].split(","))
    values, point = {}, None
    for path in files:
        with xr.open_dataset(path, engine="netcdf4", cache=False) as ds:
            name = next((x for x in ("valid_time", "time") if x in ds.coords), None)
            if name is None:
                raise ValueError("Missing time coordinate")
            times = np.asarray(ds[name].values).reshape(-1).astype("datetime64[h]")
            if len(np.unique(times)) != len(times):
                raise ValueError("Duplicate timestamps")
            if not np.array_equal(times, expected):
                raise ValueError("Hourly UTC axis differs from the requested window")
            coords = []
            for coord, target in (("latitude", latitude), ("longitude", longitude)):
                v = np.asarray(ds[coord].values).reshape(-1)
                if v.size != 1 or not np.isfinite(v[0]):
                    raise ValueError("Expected exactly one grid point")
                delta = abs(((float(v[0]) - target + 180) % 360) - 180) if coord == "longitude" else abs(float(v[0]) - target)
                if delta > 1e-3:
                    raise ValueError("Returned grid point differs from the requested cell")
                coords.append(float(v[0]))
            if point is not None and point != coords:
                raise ValueError("Variables returned at different points")
            point = coords
            for short, long in (("t2m", VARIABLES[0]), ("d2m", VARIABLES[1])):
                key = next((x for x in (short, long) if x in ds.data_vars), None)
                if key is None:
                    continue
                if short in values:
                    raise ValueError("Duplicate weather variable")
                if ds[key].attrs.get("units") not in ("K", "kelvin", "Kelvin"):
                    raise ValueError("Units are not Kelvin")
                array = np.asarray(ds[key].values, dtype=float).reshape(-1)
                if array.size != expected.size:
                    raise ValueError("Variable length differs from the hourly axis")
                values[short] = array
    if set(values) != {"t2m", "d2m"}:
        raise ValueError("Temperature or dewpoint missing")
    t, d = values["t2m"], values["d2m"]
    if np.isinf(t).any() or np.isinf(d).any():
        raise ValueError("Infinite values")
    finite_t, finite_d = np.isfinite(t), np.isfinite(d)
    if ((t[finite_t] < PHYSICAL_KELVIN[0]) | (t[finite_t] > PHYSICAL_KELVIN[1])).any() or \
            ((d[finite_d] < PHYSICAL_KELVIN[0]) | (d[finite_d] > PHYSICAL_KELVIN[1])).any():
        raise ValueError("Physically implausible Kelvin values")
    both = finite_t & finite_d
    if (d[both] > t[both] + 0.1).any():
        raise ValueError("Dewpoint exceeds temperature")
    joint = int(both.sum())
    return {"status": "PASS", "expected_hours": int(expected.size), "joint_finite_hours": joint,
            "temperature_finite_hours": int(finite_t.sum()), "dewpoint_finite_hours": int(finite_d.sum()),
            "finite_masks_identical": bool(np.array_equal(finite_t, finite_d)),
            "provider_all_missing": joint == 0, "partially_missing": 0 < joint < expected.size}


def unpack(payload, folder):
    from import_era5_browser import safe_unpack
    if payload.stat().st_size > MAX_PAYLOAD_BYTES:
        raise ValueError("Payload exceeds the size bound")
    return safe_unpack(payload, folder)


def receipt_path(entry):
    return private(f"{ROOT}/{entry['source']}/originals/{entry['request_sha256']}/receipt.json")


def revalidate(entry):
    receipt = json.loads(receipt_path(entry).read_text(encoding="utf-8"))
    if receipt.get("request_sha256") != entry["request_sha256"] or receipt.get("request") != entry["request"]:
        raise ValueError("Receipt does not match the planned request")
    for item in receipt["files"]:
        path = private(item["path"])
        if not path.is_file() or path.stat().st_size != item["bytes"] or sha256(path) != item["sha256"]:
            raise ValueError("Stored weather file changed; refusing to replace it")
    return receipt


def acquire_one(client, entry, scratch):
    """Download to scratch, validate, checksum, move into the private store and write an immutable receipt."""
    with LOCAL_IO_LOCK:
        if receipt_path(entry).exists():
            return revalidate(entry), "REUSED"
        source = entry["source"]
        work = scratch / source / entry["request_sha256"]
        if work.exists() and not any(work.iterdir()):
            work.rmdir()  # an earlier attempt that never received a byte
        elif work.exists():
            stale = work.with_name(work.name + ".stale." + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f"))
            robust_rename(work, stale)
        work.mkdir(parents=True)
    pending = work / "response.part"
    # No stdout redirection here: it is process-global and unsafe across worker threads; the client is quiet.
    client.retrieve(SOURCES[source]["dataset"], entry["request"], str(pending))
    if not pending.is_file() or pending.stat().st_size == 0:
        raise ValueError("Empty provider response")
    with LOCAL_IO_LOCK:
        return _store(entry, work, pending)


def _store(entry, work, pending):
    source = entry["source"]
    import zipfile
    final = work / ("response.zip" if zipfile.is_zipfile(pending) else "response.nc")
    robust_rename(pending, final)  # inside the scratch directory, before any validation handle is opened
    files = unpack(final, work)
    validation = validate(files, entry)
    release_handles()
    folder = private(f"{ROOT}/{source}/originals/{entry['request_sha256']}")
    folder.parent.mkdir(parents=True, exist_ok=True)
    if folder.exists():  # a move interrupted before its receipt: set aside (never used, never deleted)
        orphans = private(f"{ROOT}/{source}/orphans")
        orphans.mkdir(parents=True, exist_ok=True)
        robust_rename(folder, orphans / f"{entry['request_sha256']}.{datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%S%f')}")
    robust_rename(work, folder)
    moved = sorted(p for p in folder.iterdir() if p.is_file())
    netcdf = [folder / Path(p).name for p in files]
    receipt = {"status": "COMPLETE", "source": source, "dataset": SOURCES[source]["dataset"],
               "request": entry["request"], "request_sha256": entry["request_sha256"], "cell_key": entry["cell_key"],
               "start_date": entry["start_date"], "end_date": entry["end_date"], "completed_at_utc": utc_now(),
               "validation": validation, "netcdf_files": [p.relative_to(PROJECT).as_posix() for p in netcdf],
               "files": [{"path": p.relative_to(PROJECT).as_posix(), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in moved]}
    for path in moved:
        path.chmod(stat.S_IREAD)
    write_json(receipt_path(entry).relative_to(PROJECT).as_posix(), receipt)
    receipt_path(entry).chmod(stat.S_IREAD)
    return receipt, "DOWNLOADED"


def failure_reason(error):
    """Coarse, coordinate-free category of a failed attempt (the provider message itself is never stored)."""
    text = str(error).lower()
    if any(marker in text for marker in THROTTLE_MARKERS):
        return "PROVIDER_QUEUE_LIMIT"
    if isinstance(error, ValueError):
        return "VALIDATION_OR_PAYLOAD"
    if "rejected" in text or "400" in text:
        return "PROVIDER_REJECTED"
    if any(marker in text for marker in ("timed out", "timeout", "connection")):
        return "NETWORK"
    return "OTHER"


def record_failure(entry, error):
    write_json(f"{ROOT}/{entry['source']}/failures/{entry['request_sha256']}.json",
               {"status": "FAILED", "exception_class": type(error).__name__, "reason": failure_reason(error),
                "recorded_at_utc": utc_now(), "details_suppressed": True})


def make_client():
    import cdsapi
    # Clients are created inside worker threads, so no (process-global) stdout redirection; callbacks are silenced.
    client = cdsapi.Client(quiet=True, debug=False, progress=False, verify=True, timeout=300, retry_max=5,
                           sleep_max=POLL_SLEEP_MAX,
                           warning_callback=lambda *a, **k: None, info_callback=lambda *a, **k: None,
                           debug_callback=lambda *a, **k: None, error_callback=lambda *a, **k: None)
    from urllib.parse import urlsplit
    endpoint = urlsplit(client.url)
    if endpoint.scheme != "https" or endpoint.hostname != "cds.climate.copernicus.eu":
        raise ValueError("Unexpected CDS endpoint")
    return client


def run(entries, workers=DEFAULT_WORKERS, attempts=3, throttle_wait=90.0):
    """Acquire every planned request; returns counts only."""
    scratch = require_explicit_scratch() / "stage1c_full"
    runtime = scratch / "runtime"
    runtime.mkdir(parents=True, exist_ok=True)
    import tempfile
    previous = {k: os.environ.get(k) for k in ("TMP", "TEMP")}, tempfile.tempdir
    os.environ["TMP"] = os.environ["TEMP"] = str(runtime)
    tempfile.tempdir = str(runtime)
    try:
        return _run(entries, workers, attempts, throttle_wait, scratch)
    finally:
        for key, value in previous[0].items():
            if value is None:
                os.environ.pop(key, None)
            else:
                os.environ[key] = value
        tempfile.tempdir = previous[1]


def _run(entries, workers, attempts, throttle_wait, scratch):
    from test_gate import require_green
    logging.disable(logging.CRITICAL)
    pending = [e for e in entries if not receipt_path(e).exists()]
    require_green()  # immediately before the first massive request
    counts = {"planned": len(entries), "already_complete": len(entries) - len(pending), "downloaded": 0, "failed": 0,
              "throttle_waits": 0, "network_waits": 0}
    lock, local = threading.Lock(), threading.local()

    def work(entry):
        if not hasattr(local, "client"):
            local.client = make_client()
        attempt, waits, outages = 0, 0, 0
        while True:
            try:
                acquire_one(local.client, entry, scratch)
                return True
            except Exception as error:  # noqa: BLE001 - recorded without private details
                reason = failure_reason(error)
                if reason == "PROVIDER_QUEUE_LIMIT" and waits < THROTTLE_WAITS:
                    waits += 1
                    with lock:
                        counts["throttle_waits"] += 1
                    time.sleep(throttle_wait * (1 + (waits % 3)))
                    continue
                if reason == "NETWORK" and outages < NETWORK_WAITS:
                    outages += 1
                    with lock:
                        counts["network_waits"] += 1
                    time.sleep(throttle_wait / 1.5)
                    continue
                attempt += 1
                if attempt >= attempts:
                    record_failure(entry, error)
                    return False
                time.sleep(min(60, 5 * attempt))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        futures = [pool.submit(work, e) for e in pending]
        for n, future in enumerate(as_completed(futures), 1):
            with lock:
                counts["downloaded" if future.result() else "failed"] += 1
                if n % 25 == 0 or n == len(futures):
                    print(json.dumps({"progress": n, "of": len(futures), "at_utc": utc_now(), **counts}), flush=True)
    return counts


def write_plan(source, phase, entries):
    relative = f"{ROOT}/{source}/plan_{phase}.json"
    document = {"source": source, "dataset": SOURCES[source]["dataset"], "phase": phase, "created_at_utc": utc_now(),
                "window_gap_days": WINDOW_GAP_DAYS, "requests": entries}
    path = private(relative)
    if path.exists():
        old = json.loads(path.read_text(encoding="utf-8"))
        if [e["request_sha256"] for e in old["requests"]] != [e["request_sha256"] for e in entries]:
            raise ValueError("A stored plan differs from the rebuilt plan; review before changing it")
        return old
    write_json(relative, document)
    return document


def acquire_phase(source, phase, required, workers, passes=3):
    """Plan one phase and acquire it, re-running outstanding requests up to `passes` times."""
    document = write_plan(source, phase, plan(source, required))
    counts = {"failed": 0}
    for _ in range(passes):
        counts = run(document["requests"], workers)
        if counts["failed"] == 0:
            break
    print(json.dumps({"source": source, "phase": phase, "requests": len(document["requests"]),
                      "cells": len({e["cell_key"] for e in document["requests"]}), **counts}), flush=True)
    return counts["failed"] == 0


def pipeline(workers=DEFAULT_WORKERS, max_phases=6):
    """ERA5-Land phase 1, then further phases until no session awaits a download; ERA5 only afterwards."""
    from stage1c_spatial import load_mask
    from stage1c_full_linkage import additional_candidates
    frame = history_sessions()
    if not acquire_phase("era5_land", "phase1", era5_land_phase1(frame, load_mask()), workers):
        return "ERA5_LAND_INCOMPLETE"
    for number in range(2, max_phases + 1):
        needed = additional_candidates(f"phase{number}")
        if not needed:
            break
        if not acquire_phase("era5_land", f"phase{number}", needed, workers):
            return "ERA5_LAND_INCOMPLETE"
    else:
        return "ERA5_LAND_PHASE_LIMIT_REACHED"
    if not acquire_phase("era5", "phase1", era5_required(frame), workers):
        return "ERA5_INCOMPLETE"
    return "COMPLETE"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    if argv is None and "--pipeline" in sys.argv[1:] or argv is not None and "--pipeline" in argv:
        parser.add_argument("--pipeline", action="store_true", help="ERA5-Land phases until resolved, then ERA5")
        parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
        args = parser.parse_args(argv)
        install_write_guard()
        print(json.dumps({"pipeline": pipeline(args.workers)}), flush=True)
        return 0
    parser.add_argument("--source", choices=sorted(SOURCES), required=True)
    parser.add_argument("--phase", default="phase1")
    parser.add_argument("--plan-only", action="store_true")
    parser.add_argument("--workers", type=int, default=DEFAULT_WORKERS)
    parser.add_argument("--limit", type=int, default=0, help="Acquire only the first N planned requests (0 = all)")
    args = parser.parse_args(argv)
    install_write_guard()
    frame = history_sessions()
    if args.source == "era5_land" and args.phase == "phase1":
        from stage1c_spatial import load_mask
        required = era5_land_phase1(frame, load_mask())
    elif args.source == "era5":
        required = era5_required(frame)
    else:
        from stage1c_full_linkage import additional_candidates
        required = additional_candidates(args.phase)
    document = write_plan(args.source, args.phase, plan(args.source, required))
    entries = document["requests"][:args.limit or None]
    summary = {"source": args.source, "phase": args.phase, "cells": len({e["cell_key"] for e in document["requests"]}),
               "requests": len(document["requests"])}
    print(json.dumps(summary), flush=True)
    if args.plan_only:
        return 0
    print(json.dumps(run(entries, args.workers)), flush=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(json.dumps({"status": "STOPPED", "exception_class": type(error).__name__, "private_details_suppressed": True}), flush=True)
        raise SystemExit(1)
