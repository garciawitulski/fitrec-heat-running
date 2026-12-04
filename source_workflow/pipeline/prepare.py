"""Portable adapter for the preserved scientific implementation in project/.

This file is installed at the root of the user's local reconstruction workspace.
It invokes the original transformations; it never reads another project checkout.
"""
from __future__ import annotations
import argparse
import ast
from datetime import datetime, timezone
import hashlib
import importlib.util
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys
import numpy as np
import pandas as pd

PROJECT = Path(__file__).resolve().parent
sys.dont_write_bytecode = True
sys.path.insert(0, str(PROJECT / "src/python"))
from empirical_common import write_parquet
from project_io import sha256, output_path

def save(relative, frame):
    write_parquet(relative, frame)

def save_analysis(relative, frame):
    """Use the original pandas writer inside explicitly named private folders."""
    allowed = ("analyses/heat_behaviour_20261001/private/", "analyses/revision4_20261105/private/",
               "analyses/ambient_heat_weighted_20261004/private/")
    if not relative.startswith(allowed) or not relative.endswith(".parquet"):
        raise ValueError("Analysis output must be a supported private Parquet path")
    path = output_path(relative)
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_parquet(path, index=False)

def module(name, relative):
    spec = importlib.util.spec_from_file_location(name, PROJECT / relative)
    obj = importlib.util.module_from_spec(spec)
    sys.modules[name] = obj
    spec.loader.exec_module(obj)
    return obj

def run(relative, *args, env=None):
    subprocess.run([sys.executable, "-B", str(PROJECT / relative), *map(str, args)], cwd=PROJECT, env=env, check=True)

def report(stage, values):
    target = PROJECT / "data/metadata/source_workflow" / f"{stage}.json"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(json.dumps({"stage": stage, "utc": datetime.now(timezone.utc).isoformat(), **values}, indent=2, default=str) + "\n")
    print(json.dumps({"stage": stage, **values}, default=str), flush=True)

SOURCE_OUTPUTS = ["data/interim/" + name + ".parquet" for name in (
    "hr_session_audit", "metadata_sessions", "stage1b_clock_sessions", "stage1b_metadata_history", "stage1b_sessions")]
WEATHER_OUTPUTS = ["data/interim/private/stage1c_cohort_spatial_candidates.parquet",
    "data/interim/private/stage1c_full_assignments.parquet", "data/interim/private/stage1c_full_exposures.parquet",
    "data/interim/private/stage1c_full_series_era5_land.npz", "data/interim/private/stage1c_full_series_era5_land_edge.npz",
    "analyses/heat_behaviour_20261001/private/sessions.parquet", "analyses/heat_behaviour_20261001/private/runner_days.parquet"]

def stage_signature(stage):
    """Code signatures are stage-specific: editing panels does not stale source."""
    source_modules = ["audit_fitrec_hr", "audit_fitrec_metadata", "stage1b_cache", "stage1b_clock", "stage1b_signals",
        "stage1b_process_signals", "stage1b_sample", "stage1b_metadata_history", "empirical_common", "project_io", "public_privacy", "public_years", "robust_io"]
    weather_modules = ["stage1b_weather", "stage1c_spatial", "stage1c_full_acquire", "stage1c_full_linkage", "stage1b_training_history",
                       "download_era5_points", "import_era5_browser", "test_gate"]
    if stage == "source":
        paths = [PROJECT / "src/python" / (name + ".py") for name in source_modules]
        paths += sorted((PROJECT / "config").glob("*.yaml"))
        adapter = ("source", "run", "save")
    elif stage == "weather":
        paths = [PROJECT / "src/python" / (name + ".py") for name in weather_modules]
        paths += [PROJECT / relative for relative in ("analyses/heat_behaviour_20261001/code/derive.py", "analyses/heat_behaviour_20261001/code/common.py",
            "analyses/heat_behaviour_20261001/code/edge_weather.py", "analyses/revision4_20261105/code/acquire_weather_extra.py")]
        adapter = ("weather", "extra_weather", "candidates", "acquire_entries", "ensure_mask", "archived_unavailable_requests", "behaviour_frames", "save_analysis", "module", "temperature_index", "_read_temperature_request")
    else:
        paths = sorted((PROJECT / "analyses").rglob("*.py")) + sorted((PROJECT / "replication_helpers").glob("*.py"))
        paths += [PROJECT / "submission_economics_human_biology_20261130/code/ladder_econ.py"]
        adapter = ("panels", "save_analysis", "read_extra_store", "_read_extra_request", "module")
    if stage in ("weather", "panels"):
        paths += [PROJECT / "analyses/heat_behaviour_20261001/spec" / name for name in ("config.json", "config.sha256")]
    code = {p.relative_to(PROJECT).as_posix(): sha256(p) for p in paths}
    parsed = ast.parse(Path(__file__).read_text())
    for node in parsed.body:
        if isinstance(node, ast.FunctionDef) and node.name in adapter:
            code["adapter:" + node.name] = hashlib.sha256(ast.dump(node, include_attributes=False).encode()).hexdigest()
    return code

def stage_receipt(stage):
    return PROJECT / "data/metadata/source_workflow" / (stage + "_receipt.json")

def weather_document_hashes():
    paths = []
    for relative in ("data/external/era5_land_mask", "data/external/stage1c_full/era5_land",
                     "data/external/stage1c_full/era5_land_edge", "data/external/revision4_weather_extra"):
        folder = PROJECT / relative
        paths.extend(path for path in folder.rglob("*.json") if path.name == "receipt.json" or path.name.startswith("plan_") or path.name == "acquisition_provenance.json")
    return {path.relative_to(PROJECT).as_posix(): sha256(path) for path in sorted(paths)}

def verify_stage(stage):
    path = stage_receipt(stage)
    if not path.is_file():
        raise RuntimeError(f"Missing {stage} stage receipt; run --stage {stage} first")
    receipt = json.loads(path.read_text())
    if receipt["code"] != stage_signature(stage):
        raise RuntimeError(f"The {stage} preparation code changed; rerun --stage {stage}")
    if stage == "source":
        actual = {name: sha256(PROJECT / "data/raw" / name) for name in ("endomondoHR.json.gz", "endomondoMeta.json.gz")}
    elif stage == "weather":
        actual = {"source_receipt": verify_stage("source")}
    else:
        actual = {"source_receipt": verify_stage("source"), "weather_receipt": verify_stage("weather")}
    if actual != receipt["inputs"]:
        raise RuntimeError(f"The {stage} inputs changed; rerun --stage {stage}")
    if stage == "weather" and receipt.get("cache_documents") != weather_document_hashes():
        raise RuntimeError("Weather plans or acquisition receipts changed; rerun --stage weather")
    for relative, expected in receipt["outputs"].items():
        path = PROJECT / relative
        if not path.is_file() or sha256(path) != expected:
            raise RuntimeError(f"The {stage} output changed: {relative}; rerun that stage")
    return receipt

def complete_stage(stage, inputs):
    paths = SOURCE_OUTPUTS if stage == "source" else WEATHER_OUTPUTS if stage == "weather" else [
        path.relative_to(PROJECT).as_posix() for path in sorted((PROJECT / "data/record_level").glob("*.parquet"))]
    packages = ("numpy", "pandas", "pyarrow", "pyproj", "xarray", "netCDF4", "scipy", "timezonefinder", "tzdata")
    versions = {}
    for package in packages:
        try:
            versions[package] = importlib.metadata.version(package)
        except importlib.metadata.PackageNotFoundError:
            versions[package] = "not reported by package metadata"
    receipt = {"stage": stage, "code": stage_signature(stage), "inputs": inputs,
        "runtime": {"python": sys.version, "packages": versions},
        "outputs": {relative: sha256(PROJECT / relative) for relative in paths}}
    if stage == "weather":
        receipt["cache_documents"] = weather_document_hashes()
    path = stage_receipt(stage)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(receipt, indent=2) + "\n")

def source(workers):
    run("src/python/audit_fitrec_hr.py", "--workers", workers)
    run("src/python/audit_fitrec_metadata.py")
    h = pd.read_parquet(PROJECT / "data/interim/hr_session_audit.parquet")
    m = pd.read_parquet(PROJECT / "data/interim/metadata_sessions.parquet")
    duplicates = m.session_hash.duplicated(keep=False)
    unique = m.loc[~duplicates & m.session_hash.notna()]
    joined = h.merge(unique, on="session_hash", how="left", suffixes=("_hr", "_meta"), indicator=True, validate="many_to_one")
    if not joined._merge.eq("both").all() or not joined.user_hash_hr.eq(joined.user_hash_meta).all():
        raise ValueError("Raw HR/metadata linkage does not match the approved one-to-one source keys")
    h["source_row_order"] = h.session_hash.map(unique.set_index("session_hash").source_line_number)
    if h.source_row_order.isna().any():
        raise ValueError("Missing original metadata order")
    save("data/interim/hr_session_audit.parquet", h)
    save("data/interim/joined_session_audit.parquet", joined)
    for name, flags in (("stage1b_cache", []), ("stage1b_clock", ["--require-pointwise"]),
                        ("stage1b_process_signals", ["--workers", workers]),
                        ("stage1b_metadata_history", []), ("stage1b_sample", [])):
        run(f"src/python/{name}.py", *flags)
    sessions = pd.read_parquet(PROJECT / "data/interim/stage1b_sessions.parquet")
    report("source", {"hr_records": len(h), "metadata_records": len(m), "duplicate_metadata_rows_excluded_from_link": int(duplicates.sum()),
        "linked_hr_records": len(joined), "stage1b_running_records": len(sessions), "source_row_order": "original metadata line number"})

def candidates(mask):
    from stage1b_weather import eligible_candidates, cell_coordinates
    frame = pd.read_parquet(PROJECT / "data/interim/stage1b_sessions.parquet")
    clock = pd.read_parquet(PROJECT / "data/interim/stage1b_clock_sessions.parquet", columns=["session_hash", "user_hash", "hr_minus_metadata_start_seconds"])
    frame = frame.merge(clock.rename(columns={"user_hash": "clock_user_hash"}), on="session_hash", how="left", validate="one_to_one")
    if not frame.user_hash.eq(frame.clock_user_hash).all():
        raise ValueError("Clock user linkage differs")
    _, counts = eligible_candidates(frame)
    lower = datetime(1990, 1, 1, tzinfo=timezone.utc).timestamp()
    upper = datetime(2027, 1, 1, tzinfo=timezone.utc).timestamp()
    cutoff = min(datetime.now(timezone.utc).timestamp(), upper)
    geography = np.isfinite(frame.geo_mean_y) & np.isfinite(frame.geo_mean_x) & frame.geo_mean_y.abs().le(90) & frame.geo_mean_x.abs().le(180)
    span = (np.isfinite(frame.canonical_start_utc) & np.isfinite(frame.canonical_end_utc)
        & frame.canonical_start_utc.ge(lower) & frame.canonical_start_utc.lt(upper)
        & frame.canonical_end_utc.le(cutoff) & frame.canonical_end_utc.gt(frame.canonical_start_utc)
        & (frame.canonical_end_utc - frame.canonical_start_utc).le(1440 * 60))
    keep = frame.clock_eligible & frame.event_main_keep & geography & span
    if int(keep.sum()) != counts["clock_deduplicated_geolocated_HR_history_sessions"]:
        raise ValueError("History selection differs from the original weather rule")
    history = frame.loc[keep].copy().reset_index(drop=True)
    history["all_eligible_HR_history"] = True
    history["outcome_eligible_B"] = history.screen_eligible
    history["reference_segment_contributors_B"] = history.reference_segments.gt(0) & history.screen_eligible
    history["rounded_latitude"], history["rounded_longitude"], history["cell_key"] = cell_coordinates(history.geo_mean_y, history.geo_mean_x)
    history["central_lsm"] = mask.lookup(history.rounded_latitude.to_numpy(), history.rounded_longitude.to_numpy())
    if (len(history), history.user_hash.nunique(), history.cell_key.nunique(), int((~history.screen_eligible).sum())) != (115036, 862, 5723, 38682):
        raise ValueError("Original weather population counts differ")
    save("data/interim/private/stage1c_cohort_spatial_candidates.parquet", history)
    report("weather_selection", {"before": len(frame), "after": len(history), "runners": int(history.user_hash.nunique()), "counts": counts})
    return history

def ensure_mask(download):
    """Obtain the public ECMWF invariant mask and verify the study checksum."""
    provenance = PROJECT / "data/external/era5_land_mask/acquisition_provenance.json"
    if provenance.is_file():
        return
    folder = provenance.parent
    name = "lsm_1279l4_0.1x0.1.grb_v4_unpack.nc"
    path = folder / name
    expected = "9df65151d1608990851e2aa8d0e1e4ca063b5181b0568493c42676d2572b202c"
    url = "https://confluence.ecmwf.int/download/attachments/140385202/" + name + "?version=1&modificationDate=1591983422208&api=v2"
    if not path.exists():
        if not download:
            raise FileNotFoundError("ECMWF invariant mask missing; provide --weather-cache or --download")
        from urllib.request import urlretrieve
        folder.mkdir(parents=True, exist_ok=True)
        temporary = folder / (name + ".part")
        urlretrieve(url, temporary)
        if sha256(temporary) != expected:
            raise ValueError("Downloaded ECMWF invariant mask checksum differs")
        temporary.replace(path)
    if sha256(path) != expected:
        raise ValueError("ECMWF invariant mask checksum differs")
    provenance.write_text(json.dumps({"path": path.relative_to(PROJECT).as_posix(), "sha256": expected, "url": url}, indent=2) + "\n")

def acquire_entries(acq, entries, download, workers, allowed_missing=()):
    """Use the original request validator and immutable receipt writer.

    The historical whole-project test gate concerned unrelated analyses. This
    adapter checks the concrete source requests and delegates byte validation
    and storage to the original acquire_one implementation.
    """
    from concurrent.futures import ThreadPoolExecutor
    missing = []
    for entry in entries:
        if acq.receipt_path(entry).exists():
            acq.revalidate(entry)
        else:
            missing.append(entry)
    allowed_missing = set(allowed_missing)
    to_fetch = [entry for entry in missing if entry["request_sha256"] not in allowed_missing]
    if to_fetch and download:
        scratch = PROJECT / "data/scratch/weather"
        scratch.mkdir(parents=True, exist_ok=True)
        def one(entry):
            try:
                return acq.acquire_one(acq.make_client(), entry, scratch)
            except Exception as error:
                acq.record_failure(entry, error)
                raise RuntimeError("Copernicus request failed: " + acq.failure_reason(error)) from None
        with ThreadPoolExecutor(max_workers=workers) as pool:
            for number, _ in enumerate(pool.map(one, to_fetch), 1):
                if number % 25 == 0:
                    print(json.dumps({"downloaded_requests": number, "missing_requests_initially": len(missing)}), flush=True)
        missing = [entry for entry in entries if not acq.receipt_path(entry).is_file()]
    if {entry["request_sha256"] for entry in missing} - allowed_missing:
        raise FileNotFoundError(f"{len(missing)} weather requests are missing. Supply a receipt cache or use --download with your configured CDS account")
    return len(missing)

def weather(download, workers):
    import stage1c_full_acquire as acq
    import stage1c_full_linkage as link
    from stage1c_spatial import load_mask
    ensure_mask(download)
    mask = load_mask()
    selected = candidates(mask)
    frame = acq.history_sessions()
    entries = acq.plan("era5_land", acq.era5_land_phase1(frame, mask))
    acq.write_plan("era5_land", "phase1", entries)
    acquire_entries(acq, entries, download, workers)
    for number in range(2, 7):
        index = temperature_index(link, link.load_receipts("era5_land"), "era5_land", workers)
        assigned, needed = link.assign_all(frame, mask, index)
        if not needed:
            break
        entries = acq.plan("era5_land", needed)
        acq.write_plan("era5_land", f"phase{number}", entries)
        acquire_entries(acq, entries, download, workers)
    else:
        # The last acquisition can resolve the remaining requests. Check its
        # responses before declaring that the phase limit was reached.
        index = temperature_index(link, link.load_receipts("era5_land"), "era5_land", workers)
        assigned, needed = link.assign_all(frame, mask, index)
        if needed:
            raise RuntimeError("ERA5-Land linkage still has unresolved requests after six phases")
    save(link.ASSIGNMENTS, assigned)
    for cap in link.CAPS:
        assigned[f"temp_c_{cap}km"], assigned[f"dew_c_{cap}km"] = link.exposures(assigned, index, assigned[f"cell_{cap}km"])
    # The 0.25-degree ERA5 sensitivity is absent from the SSM specification and
    # its export. Retain the original loader's legacy column as explicitly
    # unconstructed; no SSM inclusion condition uses this column.
    assigned["era5_temp_c"] = np.nan
    events, metadata, audit = link.history_events()
    events["current_temp_c"] = events.session_hash.map(assigned.set_index("session_hash").temp_c_10km)
    outcome_ids = set(selected.loc[selected.outcome_eligible_B, "session_hash"])
    anchors = assigned.loc[assigned.session_hash.isin(outcome_ids), ["session_hash", "user_hash", "canonical_start_utc"]].reset_index(drop=True)
    prior = link.prior_dose(anchors, events, metadata)
    assigned = assigned.merge(prior, on="session_hash", how="left", validate="one_to_one")
    save(link.EXPOSURES, assigned)
    report("weather", {"history_sessions": len(selected), "assigned_10km": int(assigned.temp_c_10km.notna().sum()),
        "prior_history": audit, "legacy_era5_sensitivity": "not constructed; absent from SSM exports and sample filters"})
    behaviour_frames(index, {})
    # These extra UTC dates contribute only to lagged daily temperature. The
    # principal session and runner-day derivation above continues to use base data.
    sys.path.insert(0, str(PROJECT / "analyses/heat_behaviour_20261001/code"))
    edge = module("source_edge_weather", "analyses/heat_behaviour_20261001/code/edge_weather.py")
    hb = pd.read_parquet(PROJECT / "analyses/heat_behaviour_20261001/private/sessions.parquet")
    acq.SOURCES["era5_land_edge"] = dict(acq.SOURCES["era5_land"])
    edge_entries = acq.plan("era5_land_edge", edge.required_dates(hb.loc[hb.day_max_c.isna()], index))
    acq.write_plan("era5_land_edge", "edge1", edge_entries)
    acquire_entries(acq, edge_entries, download, workers)
    temperature_index(link, link.load_receipts("era5_land_edge"), "era5_land_edge", workers)
    extra_weather(download, workers)

def behaviour_frames(index_land, index_era5):
    sys.path.insert(0, str(PROJECT / "analyses/heat_behaviour_20261001/code"))
    import derive
    frame, flow = derive.load_sessions()
    frame = derive.add_local_time(frame)
    frame = derive.add_day_exposures(frame, index_land, index_era5)
    panel, _ = derive.runner_days(frame, index_land)
    save_analysis("analyses/heat_behaviour_20261001/private/sessions.parquet", frame)
    save_analysis("analyses/heat_behaviour_20261001/private/runner_days.parquet", panel)
    report("behaviour_frames", {"flow": flow, "sessions": len(frame), "runner_days": len(panel),
        "complete_session_days": int(frame.day_max_c.notna().sum()), "complete_runner_days": int(panel.day_max_c.notna().sum())})

def extra_weather(download, workers):
    import stage1c_full_acquire as acq
    extra = module("source_weather_extra", "analyses/revision4_20261105/code/acquire_weather_extra.py")
    sessions = pd.read_parquet(PROJECT / "analyses/heat_behaviour_20261001/private/sessions.parquet")
    cells = set(sessions.loc[sessions.day_max_c.notna(), "cell_10km"].dropna())
    entries = []
    for path in sorted((PROJECT / "data/external/stage1c_full/era5_land").glob("plan_phase*.json")):
        for old in json.loads(path.read_text())["requests"]:
            if old["cell_key"] in cells:
                request = dict(old["request"], variable=list(extra.VARIABLES))
                entries.append({"source": "era5_land", "cell_key": old["cell_key"], "start_date": old["start_date"],
                    "end_date": old["end_date"], "request": request, "request_sha256": acq.digest("era5_land", request)})
    entries.sort(key=lambda item: (item["cell_key"], item["start_date"]))
    if len(entries) != len({item["request_sha256"] for item in entries}):
        raise ValueError("Duplicate precipitation request")
    if cells - {item["cell_key"] for item in entries}:
        raise ValueError("Session cell without temperature request windows")
    acq.ROOT, acq.VARIABLES, acq.validate = extra.ROOT, extra.VARIABLES, extra.validate_extra
    # A supplied original cache can also contain fixed-speed-cohort cells. Its
    # immutable superset plan is retained and checked, never silently truncated.
    plan_path = PROJECT / extra.ROOT / "era5_land/plan_a3.json"
    if plan_path.is_file():
        old = json.loads(plan_path.read_text())["requests"]
        if not {e["request_sha256"] for e in entries}.issubset({e["request_sha256"] for e in old}):
            raise ValueError("Extra-weather cache lacks required source request windows")
        entries = old
    else:
        acq.write_plan("era5_land", "a3", entries)
    # Whole-plan and availability-vector fingerprints identify the archived
    # release without publishing any individual location/request identifier.
    unavailable = archived_unavailable_requests(entries)
    if any(acq.receipt_path(e).is_file() for e in entries if e["request_sha256"] in unavailable):
        raise ValueError("The archived unavailable A3 request now has a response; use the study cache version before reconstructing its samples")
    missing = acquire_entries(acq, entries, download, workers, allowed_missing=unavailable)
    report("extra_weather", {"requests": len(entries), "requests_without_receipt": missing, "session_cells": len(cells)})

def archived_unavailable_requests(entries):
    plan_digest = hashlib.sha256(json.dumps([e["request_sha256"] for e in entries], separators=(",", ":")).encode()).hexdigest()
    releases = {
        "a4e0e9d36f4aafb60ce0e93b502b0904c32cd5c2bba06d9743a07d3c566e0523": "af32d66a3822837118e3fc2e7ce2e8361cd8198f47d672be9396f3ee89340816",
        "2a5c0c92448ddacffe71b839263bb44ed14c308ef9027d50cd1ed99b007dbb6d": "84f4053017f2fc36df5c2784df6800d8c7adb22786f14ba16e31037e4cbceff8",
    }
    if plan_digest not in releases:
        raise ValueError("Extra-weather request plan differs from both the study release and its SSM subset")
    availability = bytearray([1] * len(entries))
    for i, entry in enumerate(entries):
        availability[i] = 0
        if hashlib.sha256(availability).hexdigest() == releases[plan_digest]:
            return {entry["request_sha256"]}
        availability[i] = 1
    raise ValueError("Study availability fingerprint could not be reconstructed")

def _read_temperature_request(receipt):
    import stage1c_full_linkage as link
    try:
        return link._read_series(receipt)
    except Exception as error:
        raise RuntimeError("Original temperature reader failed (" + type(error).__name__ + ")") from None

def temperature_index(link, receipts, source, workers=4):
    """Keep the original cache reader/writer; parallelize only uncached reads."""
    from collections import deque
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    workers = max(1, min(4, workers))
    if workers == 1:
        return link.series_index(receipts, source)
    pool = None
    pending = deque()
    remaining = iter(receipts)
    original = link._read_series
    def submit_next():
        receipt = next(remaining, None)
        if receipt is not None:
            pending.append((receipt, pool.submit(_read_temperature_request, receipt)))
    def ordered_reader(receipt):
        nonlocal pool
        if pool is None:
            pool = ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn"))
            for _ in range(2 * workers):
                submit_next()
        if not pending:
            raise RuntimeError("Temperature reader request count changed")
        expected, future = pending.popleft()
        if receipt != expected:
            raise RuntimeError("Temperature reader receipt order changed")
        result = future.result()
        submit_next()
        return result
    link._read_series = ordered_reader
    try:
        result = link.series_index(receipts, source)
        if pending:
            raise RuntimeError("Temperature reader left unconsumed receipts")
        return result
    finally:
        link._read_series = original
        if pool is not None:
            pool.shutdown(wait=True, cancel_futures=True)

def _read_extra_request(entry):
    """One original NetCDF reader in an independent process."""
    import round4_a3 as a3
    at = {}
    try:
        return a3.read_request(entry, at=at)
    except a3.A3StoreError:
        raise
    except Exception as error:
        raise a3.A3StoreError("Library read failed at " + str(at.get("step", "reader")) + " (" + type(error).__name__ + ")") from None

def read_extra_store(a3, workers=4):
    """Parallelize only file reads; preserve the original ordered reduction.

    Spawned workers import the unmodified reader from its original module. The
    parent temporarily supplies its results to the original read_store, which
    performs all original missing-response, overlap and assembly checks.
    """
    from collections import deque
    from concurrent.futures import ProcessPoolExecutor
    from multiprocessing import get_context
    workers = max(1, min(4, workers))
    if workers == 1:
        return a3.read_store()
    plan = json.loads(output_path(f"{a3.STORE}/{a3.SOURCE}/{a3.PLAN_NAME}").read_text(encoding="utf-8"))
    remaining = iter(plan["requests"])
    with ProcessPoolExecutor(max_workers=workers, mp_context=get_context("spawn")) as pool:
        pending = deque()
        def submit_next():
            entry = next(remaining, None)
            if entry is not None:
                pending.append((entry, pool.submit(_read_extra_request, entry)))
        for _ in range(2 * workers):
            submit_next()
        original = a3.read_request
        def ordered_reader(entry, store=a3.STORE, at=None):
            if store != a3.STORE or not pending:
                raise a3.A3StoreError("Parallel reader request count/store changed")
            expected, future = pending.popleft()
            if entry != expected:
                raise a3.A3StoreError("Parallel reader request order changed")
            if at is not None:
                at["step"] = "original reader in worker process"
            result = future.result()
            submit_next()
            return result
        a3.read_request = ordered_reader
        try:
            result = a3.read_store()
            if pending:
                raise a3.A3StoreError("Parallel reader left unconsumed requests")
            return result
        finally:
            a3.read_request = original

def panels(workers=4):
    sys.path.insert(0, str(PROJECT / "submission_economics_human_biology_20261130/code"))
    import ladder_econ as le
    r4, mc = le.r4, le.mc
    sessions, main = r4.load_main()
    panel = r4.load_panel()
    modal, zone = r4.runner_zone(sessions)
    prior = module("source_daily_history", "analyses/ambient_heat_history_20261004/code/prepare_history.py")
    anchored = prior.anchor_sessions(main, sessions, prior.modal_cells(sessions))
    index, cache_metadata, overlap_hours = prior.load_caches()
    daily = prior.daily_histories(anchored, index)
    save_analysis("analyses/ambient_heat_weighted_20261004/private/behaviour_daily_weighted.parquet", daily)
    del index, anchored
    rise, setting = r4.local_solar(main.geo_mean_y, main.geo_mean_x, main.gps_iana_zone, main.local_date)
    extra = pd.DataFrame({"session_hash": main.session_hash.to_numpy(), "sunrise_local_min": rise,
        "sunset_local_min": setting, "at_usual_cell": main.cell_10km.eq(main.user_hash.map(modal)).to_numpy()})
    series = daily.assign(day=r4.as_day(daily.history_anchor_date)).set_index(["user_hash", "day"]).daily_max_c
    for k in (1, 2, 3):
        idx = pd.MultiIndex.from_arrays([main.user_hash.to_numpy(), r4.as_day(main.local_date) + np.timedelta64(k, "D")])
        extra[f"lead{k}_c"] = series.reindex(idx).to_numpy(float)
    save_analysis("analyses/revision4_20261105/private/main_extra.parquet", extra)
    key = panel.user_hash.map(modal)
    if key.isna().any():
        raise ValueError("Panel runner lacks a modal cell")
    latitude = key.str.split(",").str[0].astype(float)
    longitude = key.str.split(",").str[1].astype(float)
    rise, setting = r4.local_solar(latitude, longitude, panel.user_hash.map(zone), panel.local_date)
    save_analysis("analyses/revision4_20261105/private/panel_extra.parquet", pd.DataFrame({"user_hash": panel.user_hash.to_numpy(),
        "date_key": panel.date_key.to_numpy(), "sunrise_local_min": rise, "sunset_local_min": setting}))
    import round4_a3 as a3
    index, spans, counts, overlap = read_extra_store(a3, workers)
    a3.check_overlaps(overlap)
    votes = a3.stamp_convention(index, spans)
    convention = votes[0]
    values = a3.a3d.daily_table(index, a3.text_keys(main.cell_10km), a3.epoch_seconds(main.day_start_utc, "day_start_utc"),
        a3.epoch_seconds(main.day_end_utc, "day_end_utc"), convention)
    main_extra = pd.DataFrame({"session_hash": main.session_hash.to_numpy(), **{name: values[:, i] for i, name in enumerate(a3.DAILY_TERMS)}})
    start, end = a3.runner_day_bounds(panel, zone)
    values = a3.a3d.daily_table(index, a3.text_keys(key), start, end, convention)
    panel_extra = pd.DataFrame({"user_hash": panel.user_hash.to_numpy(), "date_key": panel.date_key.to_numpy(),
        **{name: values[:, i] for i, name in enumerate(a3.DAILY_TERMS)}})
    a3.check_extra(main_extra, ["session_hash"], main, a3.DAILY_TERMS, "a3_main_extra")
    a3.check_extra(panel_extra, ["user_hash", "date_key"], panel, a3.DAILY_TERMS, "a3_panel_extra")
    summary, failed = a3.prep_summary(counts, votes, overlap, {"main": (main_extra, a3.DAILY_TERMS), "panel": (panel_extra, a3.DAILY_TERMS)})
    if failed:
        raise ValueError("Extra-weather coverage below the original threshold: " + ", ".join(failed))
    save_analysis("analyses/revision4_20261105/private/a3_main_extra.parquet", main_extra)
    save_analysis("analyses/revision4_20261105/private/a3_panel_extra.parquet", panel_extra)
    _, agreement = r4.panel_with_series()
    if agreement > 1e-6:
        raise ValueError("Usual-cell daily temperatures differ from runner-day temperatures")
    le.EXPOSURE = "bins"
    le.stage_prep()
    out = PROJECT / "data/record_level"
    out.mkdir(parents=True, exist_ok=True)
    env = os.environ.copy()
    env["FITREC_HEAT_PAPER_CODE"] = str(PROJECT / "submission_economics_human_biology_20261130/code")
    for part in ("sessions", "runner_days", "runner_weeks", "recorded_runs"):
        run("replication_helpers/export_record_level.py", out, part, env=env)
    run("replication_helpers/export_clock_zones.py", PROJECT, out)
    outputs = {}
    for part in ("sessions", "runner_days", "runner_weeks", "recorded_runs", "clock_zones", "clock_changes"):
        path = out / (part + ".parquet")
        frame = pd.read_parquet(path)
        outputs[part] = {"rows": len(frame), "columns": list(frame), "sha256": sha256(path)}
    report("panels", {"outputs": outputs, "daily_history_rows": len(daily), "temperature_agreement_max_c": agreement,
        "cache_metadata": cache_metadata, "overlap_hours": overlap_hours, "extra_weather": summary})

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage", choices=("source", "weather", "panels"))
    p.add_argument("--workers", type=int, default=4)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    if args.stage == "source":
        inputs = {name: sha256(PROJECT / "data/raw" / name) for name in ("endomondoHR.json.gz", "endomondoMeta.json.gz")}
        source(args.workers)
    elif args.stage == "weather":
        inputs = {"source_receipt": verify_stage("source")}
        weather(args.download, args.workers)
    else:
        inputs = {"source_receipt": verify_stage("source"), "weather_receipt": verify_stage("weather")}
        panels(args.workers)
    complete_stage(args.stage, inputs)

if __name__ == "__main__":
    main()
