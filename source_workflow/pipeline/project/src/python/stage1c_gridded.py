"""Bounded Stage1C ERA5-Land gridded pilot; never retrieve cohort time series."""
from __future__ import annotations
from robust_io import robust_rename
import argparse
import contextlib
from datetime import datetime, timezone
import hashlib
import io
import json
import logging
import os
from pathlib import Path
import stat
import sys
import tempfile
import zipfile
from urllib.parse import urlsplit

sys.dont_write_bytecode = True
from project_io import PROJECT, output_path, write_json, write_text, sha256, utc_now, install_write_guard
import download_era5_points as original
from import_era5_browser import safe_unpack
import numpy as np
import pandas as pd
import xarray as xr

DATASET = "reanalysis-era5-land"
BASE = "data/external/era5_land/pilot_land_aware"
MASK_BASE = "data/external/era5_land/stage1c_cds_mask"
PLAN = BASE + "/gridded_plan.json"
INDEX = BASE + "/gridded_index.json"
SOURCE = "data/external/era5_land/stage1c_source.json"


def private(relative):
    path = output_path(relative)
    if not path.is_relative_to(output_path("data/external/era5_land")):
        raise ValueError("Stage1C acquisition must stay in its private weather subtree")
    return path


def digest(request):
    return hashlib.sha256(json.dumps({"dataset": DATASET, "request": request}, sort_keys=True).encode()).hexdigest()


def settings():
    config = json.loads(output_path("config/stage1c_pilot.json").read_text())
    if any(config[k] for k in ("full_cohort_weather_download_enabled", "primary_model_enabled", "confirmation_access_authorized")):
        raise ValueError("Bounded pilot scope violated")
    return config


def expected_times(request):
    dates = [f'{request["year"]}-{request["month"]}-{d}' for d in request["day"]]
    return np.array([np.datetime64(day + "T" + hour, "ns") for day in dates for hour in request["time"]])


def prepare():
    settings()
    original_plan = json.loads(output_path("data/external/stage1b_pilot_requests.json").read_text())
    selected = pd.read_parquet(output_path("data/interim/stage1b_weather_pilot_sessions.parquet"),
                               columns=["session_hash", "geo_mean_y", "geo_mean_x", "cell_latitude", "cell_longitude"])
    expected = pd.read_parquet(output_path("data/interim/stage1b_weather_expected_hours.parquet"),
                               columns=["session_hash", "request_sha256", "time_utc"])
    if len(selected) != 24 or len(expected) != 66 or selected.session_hash.duplicated().any():
        raise ValueError("Fixed original pilot changed")
    by_digest = {r["request_sha256"]: r for r in original_plan["requests"]}
    entries = []
    for row in selected.itertuples(index=False):
        brackets = expected.loc[expected.session_hash.eq(row.session_hash)]
        keys = brackets.request_sha256.unique()
        if len(keys) != 1 or keys[0] not in by_digest:
            raise ValueError("Original pilot request linkage changed")
        original_item = by_digest[keys[0]]
        times = pd.to_datetime(brackets.time_utc, unit="s", utc=True)
        dates = sorted(times.dt.strftime("%Y-%m-%d").unique())
        if len(dates) != 1:
            raise ValueError("This fixed pilot is expected to need one UTC date per point")
        date = dates[0]
        y, x = float(original_item["latitude"]), float(original_item["longitude"])
        if abs(y-row.cell_latitude) > 1e-6 or abs(x-row.cell_longitude) > 1e-6:
            raise ValueError("Prepared original cell differs from selected session")
        request = {"variable": ["2m_temperature", "2m_dewpoint_temperature"],
                   "year": date[:4], "month": date[5:7], "day": [date[8:]],
                   "time": sorted(times.dt.strftime("%H:%M").unique().tolist()),
                   "area": [round(y+.10001, 5), round(x-.10001, 5), round(y-.10001, 5), round(x+.10001, 5)],
                   "data_format": "netcdf", "download_format": "unarchived"}
        if not (-90 <= request["area"][2] <= request["area"][0] <= 90 and -180 <= request["area"][1] <= request["area"][3] <= 180):
            raise ValueError("Pilot boundary area requires separately reviewed wrapping")
        entries.append({"session_hash": row.session_hash, "cell_id": original_item["cell_id"],
                        "original_request_sha256": keys[0], "original_latitude": float(row.geo_mean_y),
                        "original_longitude": float(row.geo_mean_x), "rounded_latitude": y, "rounded_longitude": x,
                        "request": request, "request_sha256": digest(request), "ring": 1})
    # Deterministic order; no HR, temperature values or future response enter selection.
    plan = {"scope": "STAGE1C_FIXED_24_PILOT_ONLY", "created_utc": utc_now(), "entries": entries,
            "expected_run_hour_brackets": 66, "original_request_digests": sorted(by_digest),
            "original_pilot_selection_sha256": sha256(output_path("data/interim/stage1b_weather_pilot_sessions.parquet")),
            "original_expected_brackets_sha256": sha256(output_path("data/interim/stage1b_weather_expected_hours.parquet")),
            "variables": ["2m_temperature", "2m_dewpoint_temperature"],
            "mask_request_separate": "One invariant global field; provider does not apply geographic extraction to invariants"}
    if private(PLAN).exists():
        old = json.loads(private(PLAN).read_text())
        if old["entries"] != entries:
            raise ValueError("Original bounded gridded plan changed")
        return old
    write_json(PLAN, plan)
    return plan


def load_grid(files, request):
    expected = expected_times(request)
    arrays, coords = {}, None
    for path in files:
        with xr.open_dataset(path, engine="netcdf4") as ds:
            t = next((x for x in ("valid_time", "time") if x in ds.coords), None)
            if t is None or not np.array_equal(np.asarray(ds[t].values).reshape(-1).astype("datetime64[ns]"), expected):
                raise ValueError("Gridded request UTC hours differ from expected")
            y, x = np.asarray(ds.latitude.values).reshape(-1), np.asarray(ds.longitude.values).reshape(-1)
            if (ds.latitude.attrs.get("units") not in ("degrees_north", "degree_north")
                    or ds.longitude.attrs.get("units") not in ("degrees_east", "degree_east")):
                raise ValueError("Returned coordinate units are not verified degrees")
            x = (x+180) % 360-180
            if len(y) != 3 or len(x) != 3 or len(set(y)) != 3 or len(set(x)) != 3:
                raise ValueError("Expected exactly a 3 by 3 grid")
            n, w, s, e = request["area"]
            if not (np.isfinite(y).all() and np.isfinite(x).all() and y.min() >= s-1e-5 and y.max() <= n+1e-5
                    and x.min() >= w-1e-5 and x.max() <= e+1e-5):
                raise ValueError("Returned gridded coordinates outside requested area")
            if not (np.allclose(np.diff(np.sort(y)), .1, atol=1e-5) and np.allclose(np.diff(np.sort(x)), .1, atol=1e-5)):
                raise ValueError("Returned spatial resolution differs from 0.1 degree")
            current = (y, x)
            if coords is not None and not all(np.array_equal(a, b) for a, b in zip(coords, current)):
                raise ValueError("Variable grids differ")
            coords = current
            for name in ("t2m", "d2m"):
                if name not in ds:
                    continue
                da = ds[name]
                for dim in set(da.dims)-{t, "latitude", "longitude"}:
                    if da.sizes[dim] != 1:
                        raise ValueError("Unexpected non-singleton source dimension")
                    da = da.isel({dim: 0}, drop=True)
                if da.attrs.get("units") not in ("K", "kelvin", "Kelvin") or set(da.dims) != {t, "latitude", "longitude"}:
                    raise ValueError("Unexpected temperature units or dimensions")
                values = da.transpose(t, "latitude", "longitude").values.astype(float)
                if np.isinf(values).any() or np.any(np.isfinite(values) & (values <= 0)):
                    raise ValueError("Invalid observed Kelvin values")
                if name in arrays:
                    raise ValueError("Duplicate source weather variable")
                arrays[name] = values
    if set(arrays) != {"t2m", "d2m"} or coords is None:
        raise ValueError("Weather variable missing")
    if np.any(arrays["d2m"] > arrays["t2m"]+.1):
        raise ValueError("Dewpoint exceeds air temperature")
    return expected, coords[0], coords[1], arrays


def validate_mask(files):
    seen = []
    for path in files:
        with xr.open_dataset(path, engine="netcdf4") as ds:
            if "lsm" not in ds:
                continue
            values = np.asarray(ds.lsm.values)
            if values.size != 1801*3600 or not np.isfinite(values).all() or values.min() < -1e-6 or values.max() > 1+1e-6:
                raise ValueError("Invariant mask shape/range invalid")
            seen.append({"file": path.relative_to(PROJECT).as_posix(), "shape": list(values.shape),
                         "unit": ds.lsm.attrs.get("units"), "grid_cells": int(values.size)})
    if len(seen) != 1:
        raise ValueError("Expected one global static mask")
    return {"status": "PASS", "mask": seen[0]}


def compare_mask_sources():
    """Bind the shared invariant reference to the current requested CDS field."""
    from stage1c_spatial import load_mask, LandMask
    index_path = private(MASK_BASE + "/index.json")
    receipt = json.loads(index_path.read_text())["receipt"]
    if receipt["dataset"] != DATASET or receipt["request"]["variable"] != ["land_sea_mask"]:
        raise ValueError("Unexpected invariant-mask source")
    original.check_completed(receipt)
    with xr.open_dataset(private(receipt["netcdf_files"][0]), engine="netcdf4") as ds:
        da = ds.lsm.squeeze(drop=True).transpose("latitude", "longitude")
        current = LandMask(da.latitude.values, da.longitude.values, da.values)
        published = load_mask()
        maximum, compared = 0., 0
        for offset in range(0, len(published.latitude), 100):
            ys, xs = published.latitude[offset:offset+100, None], published.longitude[None, :]
            new, old = current.lookup(ys, xs), published.lookup(ys, xs)
            maximum = max(maximum, float(np.max(np.abs(new-old))))
            compared += new.size
        result = {"status": "COMPARED_CURRENT_CDS_AND_PUBLISHED_STATIC_MASK", "generated_at_utc": utc_now(),
                  "grid_cells_compared": compared, "maximum_absolute_fraction_difference": maximum,
                  "masks_equivalent_within_1e_6": maximum <= 1e-6,
                  "current_CDS_dataset": DATASET, "current_CDS_variable": "land_sea_mask",
                  "current_CDS_receipt_sha256": sha256(index_path),
                  "published_mask_sha256": published.provenance["sha256"],
                  "units_current_CDS": ds.lsm.attrs.get("units"), "no_full_temporal_download": True,
                  "comparison_code_sha256": sha256(Path(__file__))}
    write_json("outputs/audit/stage1c_mask_source_comparison.json", result)
    if not result["masks_equivalent_within_1e_6"]:
        raise ValueError("Current CDS and published static masks disagree")
    return result


def acquire(client, request, relative_root, mask=False):
    """Reviewed contained immutable acquisition; credentials never serialized."""
    settings()
    token = digest(request)
    folder = private(relative_root + "/" + token)
    folder.mkdir(parents=True, exist_ok=True)
    receipt = folder / "manifest.json"
    if receipt.exists():
        previous = json.loads(receipt.read_text())
        if previous.get("status") == "COMPLETE":
            if previous["dataset"] != DATASET or previous["request"] != request:
                raise ValueError("Receipt request mismatch")
            original.check_completed(previous)
            return previous
    pending = folder / "response.part"
    if pending.exists():
        robust_rename(pending, folder / ("interrupted_" + datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%f") + ".part"))
    write_json(receipt.relative_to(PROJECT).as_posix(), {"status": "REQUESTED", "request": request, "dataset": DATASET, "created_utc": utc_now()})
    # The standard client alone reads the user configuration; never record its contents.
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        client.retrieve(DATASET, request, str(pending))
    files = safe_unpack(pending, folder)
    if mask:
        validation = validate_mask(files)
    else:
        times, ys, xs, arrays = load_grid(files, request)
        validation = {"status": "PASS", "requested_utc_hours": len(times), "grid_cells": len(ys)*len(xs),
                      "joint_finite_grid_hours": int((np.isfinite(arrays["t2m"]) & np.isfinite(arrays["d2m"])).sum())}
    final = folder / ("response.zip" if zipfile.is_zipfile(pending) else "response.nc")
    if final.exists():
        raise ValueError("Refusing to overwrite a finalized original")
    robust_rename(pending, final)
    files = [final if p == pending else p for p in files]
    if mask and validation["mask"]["file"] == pending.relative_to(PROJECT).as_posix():
        validation["mask"]["file"] = final.relative_to(PROJECT).as_posix()
    all_files = list(dict.fromkeys([final]+files))
    for path in all_files:
        path.chmod(stat.S_IREAD)
    result = {"status": "COMPLETE", "dataset": DATASET, "request": request, "request_sha256": token,
              "completed_utc": utc_now(), "source_manifest": SOURCE, "validation": validation,
              "netcdf_files": [p.relative_to(PROJECT).as_posix() for p in files],
              "files": [{"path": p.relative_to(PROJECT).as_posix(), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in all_files]}
    # Keep a stable immutable-response manifest; subsequent invocations verify rather than replace it.
    write_json(receipt.relative_to(PROJECT).as_posix(), result)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=["prepare", "mask", "compare-mask", "gridded"], default="prepare")
    parser.add_argument("--limit", type=int, default=1)
    args = parser.parse_args(argv)
    install_write_guard();settings()
    write_text(".tmp/stage1c-runtime/.gitkeep", "")
    runtime = output_path(".tmp/stage1c-runtime")
    os.environ.update(TMP=str(runtime), TEMP=str(runtime), TMPDIR=str(runtime))
    tempfile.tempdir = str(runtime)
    logging.disable(logging.CRITICAL)
    plan = prepare()
    if args.mode == "prepare":
        print(json.dumps({"status": "FIXED_PILOT_PREPARED", "requests": len(plan["entries"]), "expected_brackets": 66}))
        return 0
    if args.mode == "compare-mask":
        result = compare_mask_sources()
        print(json.dumps({"status": result["status"], "grid_cells_compared": result["grid_cells_compared"],
                          "maximum_absolute_fraction_difference": result["maximum_absolute_fraction_difference"]}))
        return 0
    import cdsapi
    client = cdsapi.Client(quiet=True, debug=False, progress=False, verify=True, timeout=120, retry_max=2, sleep_max=15,
                          warning_callback=lambda *a, **k: None, info_callback=lambda *a, **k: None,
                          debug_callback=lambda *a, **k: None, error_callback=lambda *a, **k: None)
    endpoint = urlsplit(client.url)
    if (endpoint.scheme != "https" or endpoint.hostname != "cds.climate.copernicus.eu"
            or endpoint.path.rstrip("/") != "/api"):
        raise ValueError("Unexpected CDS client endpoint")
    if args.mode == "mask":
        request = {"variable": ["land_sea_mask"], "year": "2020", "month": "01", "day": ["01"],
                   "time": ["00:00"], "data_format": "netcdf", "download_format": "unarchived"}
        receipt = acquire(client, request, MASK_BASE, mask=True)
        write_json(MASK_BASE + "/index.json", {"status": "COMPLETE", "receipt": receipt})
        print(json.dumps({"status": "STATIC_MASK_RECEIVED", "files": len(receipt["files"])}), flush=True)
        return 0
    if args.limit < 0 or args.limit > 24:
        raise ValueError("Pilot limit must remain within 24")
    entries = plan["entries"][:args.limit or 24]
    index = {"scope": plan["scope"], "dataset": DATASET, "completed": []}
    for number, item in enumerate(entries, 1):
        print(f"Validating/retrieving gridded pilot area {number}/{len(entries)}", flush=True)
        receipt = acquire(client, item["request"], BASE + "/gridded_originals")
        index["completed"].append({"session_hash": item["session_hash"], "request_sha256": item["request_sha256"],
                                  "manifest": (BASE + "/gridded_originals/" + item["request_sha256"] + "/manifest.json")})
        write_json(INDEX, index)
        print(f"Gridded pilot area {number}/{len(entries)} received and structurally verified", flush=True)
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        response = getattr(error, "response", None)
        print(json.dumps({"status": "STAGE1C_GRIDDED_STOPPED", "exception_class": type(error).__name__,
                          "http_status": getattr(response, "status_code", None), "private_details_suppressed": True}), flush=True)
        raise SystemExit(1)
