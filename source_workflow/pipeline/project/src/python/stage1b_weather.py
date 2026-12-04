"""Prepare a private, stratified ERA5-Land pilot; assess only received data.

Default execution submits no request and reads no credential contents. A prepared
request is not a completed linkage. Full retrieval requires a >90% observed joint
hour linkage rate, verified Kelvin units, UTC coverage and nearest-grid checks.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

from empirical_common import write_parquet
from project_io import PROJECT, install_write_guard, output_path, sha256, utc_now, write_json, write_text
from public_privacy import SUPPRESSED_RUNNERS, runner_gated
from download_era5_points import DATASET, DATA_PAGE, VARIABLES, request_for, request_digest, inspect_netcdf, check_completed

SESSIONS = "data/interim/stage1b_sessions.parquet"
CLOCK = "data/interim/stage1b_clock_sessions.parquet"
REQUESTS = "data/external/stage1b_pilot_requests.json"
MANIFEST = "data/external/stage1b_weather_manifest.json"
EXPECTED = "data/interim/stage1b_weather_expected_hours.parquet"
SELECTED = "data/interim/stage1b_weather_pilot_sessions.parquet"
SUMMARY = "outputs/audit/stage1b_weather_summary.json"
MAX_CELLS = 24
LINKAGE_THRESHOLD = .90
KELVIN_UNITS = {"K", "kelvin", "Kelvin"}


def access_presence():
    """Existence/presence only: never read files, tokens or configuration values."""
    home_config = (Path.home() / ".cdsapirc").is_file()
    env_key = bool(os.environ.get("CDSAPI_KEY"))
    env_url = bool(os.environ.get("CDSAPI_URL"))
    env_rc = bool(os.environ.get("CDSAPI_RC"))
    custom_config = Path(os.environ["CDSAPI_RC"]).is_file() if env_rc else False
    configured = home_config or custom_config or (env_key and env_url)
    return {"status": "CONFIGURATION_PRESENT_NOT_AUTHENTICATED" if configured else "ACCESS_NOT_CONFIGURED",
            "home_config_exists": home_config, "custom_config_env_present": env_rc,
            "custom_config_exists": custom_config, "api_key_env_present": env_key,
            "api_url_env_present": env_url, "authentication_verified": False,
            "dataset_terms_acceptance_verified": False}


def verified_api_access(entries):
    """Recognize a prior actual API download, not current token validity.

    The browser importer deliberately never creates this API success receipt.
    Bind it to this prepared pilot and check its immutable payloads before use.
    No credential file contents are read by this evaluator.
    """
    path = output_path("data/external/era5_pilot_success.json")
    if not path.exists():
        return {"authentication_verified": False, "authentication_evidence": "No matching verified API receipt"}
    receipt = json.loads(path.read_text(encoding="utf-8"))
    first = entries[0]
    if (receipt.get("status") != "COMPLETE" or receipt.get("dataset") != DATASET
            or receipt.get("request_sha256") != first["request_sha256"]
            or receipt.get("request") != first["cds_request"]):
        return {"authentication_verified": False, "authentication_evidence": "API receipt does not match this pilot"}
    check_completed(receipt)
    return {"authentication_verified": True,
            "authentication_evidence": "Actual API download with matching request and verified immutable payloads",
            "authentication_verified_at_utc": receipt.get("completed_at_utc"),
            "current_token_revalidated_by_this_script": False}


def assess_calendar_hours(received, requested_points):
    """Report all downloaded hours separately from the session-hour denominator."""
    if received.empty:
        return {"completed_requests": 0, "validated_requests": 0, "pilot_complete": False,
                "calendar_hours_received": 0, "calendar_joint_finite_hours": 0,
                "calendar_joint_finite_fraction": None, "calendar_physical_checks_pass": False}
    t = received.t2m_k.to_numpy(dtype=float)
    d = received.d2m_k.to_numpy(dtype=float)
    joint = np.isfinite(t) & np.isfinite(d)
    nonpositive = int(((np.isfinite(t) & (t <= 0)) | (np.isfinite(d) & (d <= 0))).sum())
    infinite = int((np.isinf(t) | np.isinf(d)).sum())
    above = int((joint & (d > t + .1)).sum())
    points = int(received.request_sha256.nunique())
    return {"completed_requests": points, "validated_requests": points,
            "pilot_complete": points == requested_points,
            "calendar_hours_received": len(received), "calendar_joint_finite_hours": int(joint.sum()),
            "calendar_joint_finite_fraction": float(joint.mean()),
            "calendar_nonpositive_kelvin_hours": nonpositive, "calendar_infinite_hours": infinite,
            "calendar_dewpoint_exceeds_air_by_over_0p1K_hours": above,
            "calendar_physical_checks_pass": nonpositive == 0 and infinite == 0 and above == 0}


def cell_coordinates(latitude, longitude):
    """Nominal 0.1-degree grid, deterministic half-up ties; no land snapping."""
    lat = np.asarray(latitude, dtype=float)
    lon = np.asarray(longitude, dtype=float)
    if not (np.isfinite(lat).all() and np.isfinite(lon).all() and
            (np.abs(lat) <= 90).all() and (np.abs(lon) <= 180).all()):
        raise ValueError("Invalid input coordinates")
    lat_index = np.floor(lat * 10 + .5).astype(int)
    lon_index = (np.floor(lon * 10 + .5).astype(int) + 1800) % 3600 - 1800
    keys = np.asarray([f"{a}:{b}" for a, b in zip(lat_index, lon_index)])
    return lat_index / 10, lon_index / 10, keys


def eligible_candidates(frame):
    required = {"session_hash", "user_hash", "source_row_order", "clock_eligible", "event_main_keep",
                "screen_eligible", "canonical_start_utc", "canonical_end_utc", "geo_mean_y", "geo_mean_x",
                "hr_minus_metadata_start_seconds"}
    if required - set(frame):
        raise ValueError("Final Stage 1B input schema incomplete")
    if frame.session_hash.isna().any() or frame.session_hash.duplicated().any():
        raise ValueError("Final session keys are ambiguous")
    geography = (np.isfinite(frame.geo_mean_y) & np.isfinite(frame.geo_mean_x)
                 & frame.geo_mean_y.abs().le(90) & frame.geo_mean_x.abs().le(180))
    timing = (np.isfinite(frame.canonical_start_utc) & np.isfinite(frame.canonical_end_utc)
              & frame.canonical_end_utc.gt(frame.canonical_start_utc))
    mask = frame.clock_eligible & frame.event_main_keep & frame.screen_eligible & geography & timing
    candidate = frame.loc[mask].copy()
    candidate["cell_latitude"], candidate["cell_longitude"], candidate["cell_key"] = cell_coordinates(candidate.geo_mean_y, candidate.geo_mean_x)
    date = pd.to_datetime(candidate.canonical_start_utc, unit="s", utc=True)
    candidate["year"] = date.dt.year
    candidate["quarter"] = date.dt.quarter
    candidate["year_quarter"] = date.dt.year.astype(str) + "Q" + date.dt.quarter.astype(str)
    candidate["source_offset"] = candidate.hr_minus_metadata_start_seconds.astype(int)
    candidate = candidate.sort_values("source_row_order", kind="stable").reset_index(drop=True)
    # Align recorded history with A's calendar/span rule before requiring GPS.
    lower = datetime(1990, 1, 1, tzinfo=timezone.utc).timestamp()
    upper = datetime(2027, 1, 1, tzinfo=timezone.utc).timestamp()
    cutoff = min(datetime.now(timezone.utc).timestamp(), upper)
    history_span = (timing & frame.canonical_start_utc.ge(lower) & frame.canonical_start_utc.lt(upper)
                    & frame.canonical_end_utc.le(cutoff)
                    & (frame.canonical_end_utc-frame.canonical_start_utc).le(1440*60))
    history_base = frame.clock_eligible & frame.event_main_keep
    history_without_geography = history_base & history_span
    history = history_without_geography & geography
    counts = {"final_running_sessions": len(frame), "outcome_screen_sessions": int(frame.screen_eligible.sum()),
              "pilot_candidate_sessions": len(candidate), "pilot_candidate_runners": int(candidate.user_hash.nunique()),
              "pilot_candidate_cells": int(candidate.cell_key.nunique()),
              "clock_event_history_records_before_calendar_span_rules": int(history_base.sum()),
              "history_calendar_or_span_exclusions": int((history_base & ~history_span).sum()),
              "clock_event_calendar_span_HR_history_sessions": int(history_without_geography.sum()),
              "history_otherwise_eligible_but_missing_valid_geography": int((history_without_geography & ~geography).sum()),
              "clock_deduplicated_geolocated_HR_history_sessions": int(history.sum()),
              "history_sessions_outside_outcome_screen": int((history & ~frame.screen_eligible).sum())}
    return candidate, counts


def select_pilot(candidate, maximum=MAX_CELLS):
    if not 1 <= maximum <= MAX_CELLS:
        raise ValueError("Pilot size must be between 1 and 24 distinct cells")
    remaining = candidate.copy()
    selected = []
    seen = {name: set() for name in ("user_hash", "year", "quarter", "year_quarter", "source_offset")}
    weights = {"user_hash": 4, "year": 3, "quarter": 2, "year_quarter": 3, "source_offset": 2}
    while len(remaining) and len(selected) < maximum:
        score = sum(weight * ~remaining[column].isin(seen[column]) for column, weight in weights.items())
        best = remaining.assign(_score=score).sort_values(["_score", "source_row_order"], ascending=[False, True], kind="stable").iloc[0]
        selected.append(best.drop(labels="_score"))
        for column in seen:
            seen[column].add(best[column])
        remaining = remaining.loc[remaining.cell_key.ne(best.cell_key)]
    return pd.DataFrame(selected, columns=candidate.columns).reset_index(drop=True)


def build_requests(selected):
    entries, expected = [], []
    for row in selected.itertuples(index=False):
        first_hour = int(np.floor(row.canonical_start_utc / 3600) * 3600)
        last_hour = int(np.ceil(row.canonical_end_utc / 3600) * 3600)
        first_date = datetime.fromtimestamp(first_hour, timezone.utc).date().isoformat()
        last_date = datetime.fromtimestamp(last_hour, timezone.utc).date().isoformat()
        cell_id = hashlib.sha256(row.cell_key.encode()).hexdigest()
        item = {"cell_id": cell_id, "latitude": float(row.cell_latitude), "longitude": float(row.cell_longitude),
                "start_date": first_date, "end_date": last_date}
        request = request_for(item)
        digest = request_digest(request)
        entries.append({**item, "request_sha256": digest, "cds_request": request})
        for hour in range(first_hour, last_hour + 1, 3600):
            expected.append({"session_hash": row.session_hash, "user_hash": row.user_hash,
                             "request_sha256": digest, "time_utc": hour})
    return entries, pd.DataFrame(expected, columns=["session_hash", "user_hash", "request_sha256", "time_utc"])


def assess_received_hours(expected, received):
    """Joint t2m/d2m linkage is computed over requested pilot run-hour brackets."""
    if expected.empty:
        raise ValueError("Cannot evaluate an empty pilot denominator")
    if received.empty:
        return {"pilot_status": "NOT_RUN", "expected_hours": len(expected), "received_expected_hours": 0,
                "linked_hours": None, "hourly_linkage_rate": None, "units_validation": "NOT_ASSESSED",
                "full_download_gate_pass": False, "thermal_support_status": "NOT_ASSESSED"}
    required = {"request_sha256", "time_utc", "t2m_k", "d2m_k", "temperature_units", "dewpoint_units", "source_validation_pass"}
    if required - set(received):
        raise ValueError("Received weather schema incomplete")
    if received.duplicated(["request_sha256", "time_utc"]).any():
        raise ValueError("Duplicate weather point-hour keys")
    data = expected.merge(received[list(required)], on=["request_sha256", "time_utc"], how="left", validate="many_to_one", indicator=True)
    present = data._merge.eq("both")
    units = data.temperature_units.isin(KELVIN_UNITS) & data.dewpoint_units.isin(KELVIN_UNITS)
    source_valid = data.source_validation_pass.fillna(False).astype(bool)
    finite = np.isfinite(data.t2m_k) & np.isfinite(data.d2m_k)
    linked = present & units & source_valid & finite
    rate = float(linked.mean())
    all_units = bool(units[present].all()) and bool(present.any())
    positive_kelvin = bool(((data.t2m_k[linked] > 0) & (data.d2m_k[linked] > 0)).all())
    dewpoint_above_air = int((linked & (data.d2m_k > data.t2m_k + .1)).sum())
    return {"pilot_status": "EVALUATED_RECEIVED_DATA", "expected_hours": len(expected),
            "received_expected_hours": int(present.sum()), "linked_hours": int(linked.sum()),
            "hourly_linkage_rate": rate, "units_validation": "PASS" if all_units else "FAIL",
            "source_grid_time_validation": "PASS" if bool(source_valid[present].all()) else "FAIL",
            "positive_kelvin_check": positive_kelvin, "dewpoint_exceeds_air_by_over_0p1K_hours": dewpoint_above_air,
            "full_download_gate_pass": rate > LINKAGE_THRESHOLD and all_units and bool(source_valid[present].all()) and positive_kelvin and dewpoint_above_air == 0,
            "thermal_support_status": "NOT_ASSESSED",
            "interpretation": "Technical pilot only; successful linkage does not establish within-runner current-versus-prior thermal support"}


def read_received(index_relative, entries):
    """Revalidate actual provider NetCDF metadata, coordinates and UTC axis."""
    import xarray as xr
    path = output_path(index_relative)
    if not path.is_relative_to(output_path("data/external")):
        raise ValueError("Pilot download index must remain private")
    index = json.loads(path.read_text(encoding="utf-8"))
    completed = {item["request_sha256"]: item for item in index["completed"]}
    results = []
    for item in entries:
        receipt = completed.get(item["request_sha256"])
        if receipt is None:
            continue
        paths = [output_path(relative) for relative in receipt["netcdf_files"]]
        if any(not path.is_relative_to(output_path("data/external")) for path in paths):
            raise ValueError("Weather artifact outside private directory")
        for folder in {path.parent for path in paths}:
            receipt_manifest = json.loads((folder / "manifest.json").read_text(encoding="utf-8"))
            if receipt_manifest.get("request_sha256") != item["request_sha256"] or receipt_manifest.get("status") != "COMPLETE":
                raise ValueError("Provider receipt does not match prepared request")
            check_completed(receipt_manifest)
        inspect_netcdf(paths, item["cds_request"])
        variables = {}
        for path in paths:
            with xr.open_dataset(path, engine="netcdf4") as data:
                time_name = next(x for x in ("time", "valid_time") if x in data.coords)
                times = np.asarray(data[time_name].values).reshape(-1).astype("datetime64[s]").astype(np.int64)
                for short, long, value, unit in (("t2m", "2m_temperature", "t2m_k", "temperature_units"), ("d2m", "2m_dewpoint_temperature", "d2m_k", "dewpoint_units")):
                    name = next((key for key in (short, long) if key in data.data_vars), None)
                    if name is None:
                        continue
                    if value in variables:
                        raise ValueError("Weather variable repeated across response files")
                    variables[value] = pd.DataFrame({"time_utc": times, value: np.asarray(data[name].values).reshape(-1), unit: data[name].attrs["units"]})
        merged = variables["t2m_k"].merge(variables["d2m_k"], on="time_utc", validate="one_to_one")
        merged["request_sha256"] = item["request_sha256"]
        merged["source_validation_pass"] = True
        results.append(merged)
    return pd.concat(results, ignore_index=True) if results else pd.DataFrame()


def interval_union_minutes(starts, ends):
    """Elapsed union of valid intervals; touching boundaries add no overlap."""
    starts, ends = np.asarray(starts, dtype=float), np.asarray(ends, dtype=float)
    if len(starts) != len(ends) or not np.isfinite(starts).all() or not np.isfinite(ends).all() or np.any(ends <= starts):
        raise ValueError("Interval union requires finite positive paired spans")
    if not len(starts):
        return 0.0
    order = np.argsort(starts, kind="stable")
    left, right = float(starts[order[0]]), float(ends[order[0]])
    seconds = 0.0
    for index in order[1:]:
        start, end = float(starts[index]), float(ends[index])
        if start <= right:
            right = max(right, end)
        else:
            seconds += right - left
            left, right = start, end
    return (seconds + right - left) / 60


def prior_overlap_summary(history, anchors, label, lookback_days=14):
    """Independent prior masks; public-only sums/quantiles, no event changes."""
    tolerance_minutes = 1e-6
    output = {"history": label, "anchor_sessions": len(anchors), "anchor_runners": int(anchors.user_hash.nunique())}
    groups = {user: group.sort_values("event_start_utc", kind="stable") for user, group in history.groupby("user_hash", sort=False)}
    sums = np.zeros(len(anchors)); unions = np.zeros(len(anchors))
    count_disagreements = 0; minutes_disagreements = 0
    prefix = "hr" if label == "A_HR_ONLY" else "all"
    for user, anchor_group in anchors.reset_index(drop=True).groupby("user_hash", sort=False):
        events = groups.get(user)
        if events is None:
            continue
        starts, ends = events.event_start_utc.to_numpy(), events.event_end_utc.to_numpy()
        for index, row in anchor_group.iterrows():
            anchor = float(row.anchor_start_utc)
            lo = np.searchsorted(starts, anchor - lookback_days*86400, side="left")
            hi = np.searchsorted(starts, anchor, side="left")
            prior = ends[lo:hi] < anchor
            selected_starts, selected_ends = starts[lo:hi][prior], ends[lo:hi][prior]
            sums[index] = float(np.sum(selected_ends-selected_starts)/60)
            unions[index] = interval_union_minutes(selected_starts, selected_ends)
            count_column = "prior_"+prefix+"_recorded_sessions"
            minutes_column = "prior_"+prefix+"_recorded_elapsed_minutes"
            if count_column in anchors:
                count_disagreements += len(selected_starts) != row[count_column]
            if minutes_column in anchors:
                minutes_disagreements += abs(sums[index]-row[minutes_column]) > tolerance_minutes
    excess = sums-unions
    if np.any(excess < -tolerance_minutes):
        raise AssertionError("Interval union cannot exceed summed interval spans")
    affected = excess > tolerance_minutes
    positive_excess = np.maximum(excess, 0)
    if count_disagreements or minutes_disagreements:
        raise AssertionError("Independent overlap audit disagrees with recorded history features")
    output.update(anchors_with_inter_history_overlap=int(affected.sum()),
                  runners_with_any_affected_anchor=int(anchors.reset_index(drop=True).loc[affected,"user_hash"].nunique()),
                  affected_anchor_fraction=float(affected.mean()) if len(anchors) else None,
                  sum_recorded_elapsed_minutes_across_anchors=float(sums.sum()),
                  sum_union_interval_minutes_across_anchors=float(unions.sum()),
                  sum_double_counted_simultaneous_minutes_across_anchors=float(positive_excess.sum()),
                  numerical_comparison_tolerance_minutes=tolerance_minutes,
                  independent_count_disagreements=int(count_disagreements),
                  independent_elapsed_disagreements=int(minutes_disagreements))
    for name, values in (("summed_recorded_minutes",sums),("union_interval_minutes",unions),("double_counted_minutes_all_anchors",positive_excess),("double_counted_minutes_affected_anchors",positive_excess[affected])):
        output[name+"_quantiles"] = {str(q):float(v) for q,v in zip([0,.25,.5,.75,.9,.95,1],np.quantile(values,[0,.25,.5,.75,.9,.95,1]))} if len(values) else {}
    return output


def write_history_overlap_audit():
    from stage1b_training_history import build_history_sources
    paths = {"sessions": output_path(SESSIONS),
             "metadata_history": output_path("data/interim/stage1b_metadata_history.parquet"),
             "anchor_history_features": output_path("data/interim/stage1b_training_history.parquet")}
    history_receipt = json.loads(output_path("outputs/audit/stage1b_training_history_summary.json").read_text(encoding="utf-8"))
    if history_receipt["input_sha256"]["stage1b_sessions"] != sha256(paths["sessions"]) or history_receipt["input_sha256"]["stage1b_metadata_history"] != sha256(paths["metadata_history"]):
        raise ValueError("Recorded history features do not match current source inputs; regenerate histories first")
    sessions = pd.read_parquet(paths["sessions"])
    metadata = pd.read_parquet(paths["metadata_history"], columns=["session_hash","user_hash","source_line_number","sport","has_hr_record","start_utc","last_utc","eligible_recorded_running_history"])
    anchors = pd.read_parquet(paths["anchor_history_features"])
    if len(anchors) != history_receipt["eligible_anchor_records"] or anchors.session_hash.isna().any() or anchors.session_hash.duplicated().any():
        raise ValueError("Ambiguous history anchor keys")
    windows = anchors.prior_window_days.unique()
    if len(windows) != 1:
        raise ValueError("Expected one predefined lookback window")
    a,b,_ = build_history_sources(sessions, metadata)
    rows = [prior_overlap_summary(history,anchors,label,float(windows[0])) for history,label in ((a,"A_HR_ONLY"),(b,"B_ALL_ELIGIBLE_RECORDED"))]
    summary = {"status":"COMPLETE_DESCRIPTIVE_INTERVAL_OVERLAP_AUDIT", "created_at_utc":utc_now(),
               "prior_window_days":float(windows[0]),
               "window_rule":"Event starts in [anchor-lookback, anchor), ends strictly before anchor; identical to existing A/B history definition",
               "rows":rows,"overlaps_not_proven_duplicates":True,"eligibility_changed":False,"event_counts_changed":False,
               "interpretation":"Union duration removes double-counted simultaneous logged time. It does not establish duplicate events, active exercise duration, complete recording, thermal exposure or a corrected event count.",
               "aggregation_warning":"Totals sum over repeated anchor windows; they are not unique person-time over the cohort. The same historical event may enter multiple subsequent anchors.",
               "input_sha256":{name:sha256(path) for name,path in paths.items()},"audit_code_sha256":sha256(Path(__file__)),"models_estimated":[]}
    write_json("outputs/audit/stage1b_history_overlap.json",summary)
    return summary


STRATA = "outputs/audit/stage1b_weather_pilot_strata.csv"


def gated_offsets(selected):
    counts = {str(k): int(v) for k, v in selected.source_offset.value_counts().items()}
    runners = {str(k): int(v) for k, v in selected.groupby("source_offset").user_hash.nunique().items()}
    return runner_gated(counts, runners, all_or_nothing=True)


def pilot_strata(selected):
    """Year/quarter/offset strata. Every pilot cell pools fewer than 10 runners, and even the list of years
    present would reveal members of sparse years, so only the stratification dimensions are published."""
    return [{"dimension": field, "category": "WITHHELD_ALL_CELLS", "pilot_sessions": SUPPRESSED_RUNNERS}
            for field in ("year", "quarter", "source_offset")]


def refresh_public_pilot_strata():
    """Rewrite only the public strata and offset counts from the private pilot selection."""
    selected = pd.read_parquet(output_path(SELECTED), columns=["user_hash", "year", "quarter", "source_offset"])
    write_text(STRATA, pd.DataFrame(pilot_strata(selected)).to_csv(index=False))
    summary = json.loads(output_path(SUMMARY).read_text(encoding="utf-8"))
    summary["pilot_source_offset_counts"] = gated_offsets(selected)
    summary["pilot_years"] = summary["pilot_quarters"] = SUPPRESSED_RUNNERS
    write_json(SUMMARY, summary)
    return {"strata_rows": len(pilot_strata(selected)), "offset_counts": summary["pilot_source_offset_counts"]}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sessions", default=SESSIONS)
    parser.add_argument("--maximum-cells", type=int, default=MAX_CELLS)
    parser.add_argument("--audit-history-overlap", action=argparse.BooleanOptionalAction, default=True, help="Default: regenerate prior-event overlap audit from current history inputs without altering eligibility")
    parser.add_argument("--evaluate-index", default=None, help="Existing private download index; automatically uses the canonical index if present; submits no requests")
    parser.add_argument("--public-strata-only", action="store_true",
                        help="Rewrite only the runner-gated public pilot strata and offset counts")
    args = parser.parse_args(argv)
    if args.public_strata_only:
        install_write_guard()
        print(json.dumps(refresh_public_pilot_strata()))
        return 0
    if args.evaluate_index is None and output_path("data/external/era5_download_index.json").is_file():
        args.evaluate_index = "data/external/era5_download_index.json"
    install_write_guard()
    if args.audit_history_overlap:
        write_history_overlap_audit()
    access = access_presence()
    source = output_path(args.sessions)
    if not source.exists():
        raise FileNotFoundError("Final Stage 1B session table not available")
    clock_summary = json.loads(output_path("outputs/audit/clock_resolution_summary.json").read_text())
    if clock_summary["status"] == "CANONICAL_CLOCK_UNRESOLVED":
        raise RuntimeError("Absolute clock remains unresolved")
    columns = ["session_hash", "user_hash", "source_row_order", "clock_eligible", "event_main_keep", "screen_eligible",
               "canonical_start_utc", "canonical_end_utc", "geo_mean_y", "geo_mean_x"]
    frame = pd.read_parquet(source, columns=columns)
    clock = pd.read_parquet(output_path(CLOCK), columns=["session_hash", "user_hash", "hr_minus_metadata_start_seconds"])
    frame = frame.merge(clock.rename(columns={"user_hash": "clock_user_hash"}), on="session_hash", how="left", validate="one_to_one")
    if not frame.user_hash.eq(frame.clock_user_hash).all():
        raise ValueError("Session-clock user linkage failed")
    candidate, counts = eligible_candidates(frame)
    selected = select_pilot(candidate, args.maximum_cells)
    if selected.empty:
        raise RuntimeError("No eligible final-sample weather pilot cells")
    entries, expected = build_requests(selected)
    provenance = {"sessions_path": args.sessions, "sessions_sha256": sha256(source),
                  "clock_path": CLOCK, "clock_sha256": sha256(output_path(CLOCK)),
                  "generated_at_utc": utc_now(), "clock_status": clock_summary["status"]}
    if args.evaluate_index:
        prior = json.loads(output_path(MANIFEST).read_text())
        if prior["provenance"]["sessions_sha256"] != provenance["sessions_sha256"]:
            raise ValueError("Final sample changed after pilot request preparation")
        if prior["request_digests"] != [item["request_sha256"] for item in entries]:
            raise ValueError("Pilot request selection changed after preparation")
    received = read_received(args.evaluate_index, entries) if args.evaluate_index else pd.DataFrame()
    assessment = assess_received_hours(expected, received)
    calendar = assess_calendar_hours(received, len(entries))
    api_access = verified_api_access(entries)
    actual_access_status = "API_DOWNLOAD_VERIFIED" if api_access["authentication_verified"] else access["status"]
    # Retain the prespecified run-hour denominator for the >90% linkage gate.
    # Whole-calendar missingness is reported, not a new sample-selection rule.
    technical_pass = (calendar["pilot_complete"] and assessment["full_download_gate_pass"]
                      and calendar["calendar_physical_checks_pass"])
    request_document = {"ready_for_download": True, "blocking_reasons": [], "scope": "STAGE1B_STRATIFIED_TECHNICAL_PILOT_ONLY",
                        "full_download_allowed": False, "credentials_and_terms_still_required": not api_access["authentication_verified"],
                        "requests": entries, "provenance": provenance}
    manifest = {"provenance": provenance, "request_digests": [item["request_sha256"] for item in entries],
                "dataset": DATASET, "variables": VARIABLES, "expected_units": "K", "selection": "Greedy coverage of runner/year/quarter/year-quarter/source-offset with distinct nominal 0.1 degree cells; raw source-row-order tie-break; no HR outcomes or temperature values",
                "weights": {"runner": 4, "year": 3, "quarter": 2, "year_quarter": 3, "source_offset": 2},
                "assignment": "Nearest nominal grid point; no elevation correction, land snapping or local-time shift",
                "temporal_scope": "Full UTC dates enclosing floor(start hour) through ceil(end hour); no interpolation selected by this pilot",
                "pilot_scope_limitation": "At most 24 selected sessions/cells; full later linkage must include eligible outcomes and geolocated prior logged exercise history",
                "access": access, "api_access_evidence": api_access,
                "assessment": assessment, "calendar_assessment": calendar,
                "technical_pilot_passed": technical_pass, "full_linkage_completed": False}
    write_json(REQUESTS, request_document)
    write_json(MANIFEST, manifest)
    write_parquet(SELECTED, selected)
    write_parquet(EXPECTED, expected)
    if not received.empty:
        write_parquet("data/interim/stage1b_weather_received_hours.parquet", received)
    coverage = {"pilot_cells": len(selected), "pilot_sessions": len(selected), "pilot_runners": int(selected.user_hash.nunique()),
                "pilot_years": SUPPRESSED_RUNNERS, "pilot_quarters": SUPPRESSED_RUNNERS,
                "pilot_source_offset_counts": gated_offsets(selected),
                "expected_run_hour_brackets": len(expected), "prepared_requests": len(entries)}
    summary = {"stage": "Stage1B_weather", "generated_at_utc": utc_now(), "access_status": actual_access_status,
               "access_presence_only": access, "request_preparation_status": "PREPARED_FINAL_SAMPLE",
               **counts, **coverage, **assessment, **calendar, **api_access,
               "technical_pilot_passed": technical_pass, "full_linkage_completed": False,
               "scientific_pilot_passed": False,
               "scientific_pilot_pending": ("Review the separate internal-temperature diagnostic and pilot source limitations before full-cohort acquisition"
                                             if technical_pass else "The complete technical pilot has not passed; broader acquisition remains blocked"),
               "full_download_threshold": "Technical check only: complete prepared pilot, observed joint hourly linkage > 0.90 and units/grid/time/physical checks PASS; internal-temperature diagnostic reviewed separately",
               "external_weather_requests_submitted_by_this_script": 0, "global_default_request_file_modified": False,
               "provenance": provenance, "internal_weather_unit_status": "UNRESOLVED; internal numeric codes do not establish units",
               "histories_limitation": "Metadata-only exercise events lack source GPS; their thermal exposures are not silently assigned to a home or prior route",
               "models_estimated": []}
    write_json(SUMMARY, summary)
    write_text(STRATA, pd.DataFrame(pilot_strata(selected)).to_csv(index=False))
    doc = f'''# Stage 1B weather preflight and technical pilot

Access: **{actual_access_status}**. Pilot: **{assessment['pilot_status']}**. Complete prepared requests: **{calendar['completed_requests']}/{len(entries)}**. Technical pilot passed: **{technical_pass}**. Thermal support: **NOT_ASSESSED**.

The final Stage 1B session table provides {counts['pilot_candidate_sessions']:,} eligible pilot candidates after canonical-clock, deduplicated-event, outcome-screen, date and location checks. The private request set contains {len(entries)} distinct cells and selected sessions from {coverage['pilot_runners']} runners, spanning {coverage['pilot_years']} years, {len(coverage['pilot_quarters'])} quarters and both observed source offsets when supported. Selection uses runner/year/quarter/year-quarter/offset coverage and source-order ties; no HR values or temperature outcomes enter selection. The pilot is a technical linkage check, not a representative thermal-support sample.

Requests use ERA5-Land point time series, both 2m temperature and dewpoint temperature, and whole UTC dates covering floor(session start hour) through ceil(session end hour). The selected nominal 0.1-degree cell is sent to the provider; returned grid coordinates and hourly UTC coverage must be checked. No land-cell replacement, altitude correction, timezone shift or exposure interpolation is silently applied. Exact locations, session keys, request bodies and timestamps remain in ignored private project folders.

There are {len(expected)} requested run-hour brackets. Actual linkage rate is **{assessment['hourly_linkage_rate']}**; `None` means unassessed, not zero. Preparing requests supplies no exposure data. The strict full-download gate is observed joint finite temperature/dewpoint linkage above 90%, source NetCDF Kelvin units and grid/time verification, positive Kelvin values, and no dewpoint greater than air temperature by more than the predeclared 0.1 K diagnostic tolerance. Failures are flagged, never clipped or imputed. A passing pilot still leaves thermal variation and prior-exposure support unassessed.

This evaluator checks configuration existence and environment-variable presence without reading or logging credential contents. It also verifies any matching first-point API receipt and immutable payload checksums. Authentication evidence: {json.dumps(api_access, sort_keys=True)}. A completed actual API download establishes successful access at its acquisition time, not perpetual token validity. A CDS account, valid local token configuration and manual acceptance of the dataset terms are required by [official CDS instructions](https://cds.climate.copernicus.eu/how-to-api). Current configuration-presence results: {json.dumps(access, sort_keys=True)}.

The separate complete-calendar-hour assessment is {json.dumps(calendar, sort_keys=True)}. It does not replace the run-hour denominator. These are technical checks; full-cohort linkage is still incomplete and the separate internal-temperature diagnostic must be reviewed before broader acquisition.

The [official ERA5-Land time-series catalogue](https://cds.climate.copernicus.eu/datasets/reanalysis-era5-land-timeseries?tab=overview), checked 2026-09-28 UTC, documents hourly data, a 0.1-degree grid, nearest-grid-point selection, and Kelvin temperature/dewpoint units. Its DOI is 10.24381/ee82e357. Request shaping reuses the already verified `download_era5_points.request_for` serializer; the downloader rechecks the live official form before retrieval.

Private files: `{REQUESTS}`, `{MANIFEST}`, `{SELECTED}`, `{EXPECTED}`. The original globally clock-blocked `era5_requests.json` is untouched. Preparation: `python -B src/python/stage1b_weather.py`; by default this also regenerates the interval-overlap audit and requires history features whose source checksums match the current session and metadata tables. After legitimate access setup, use the existing downloader with this Stage 1B request file and its first-point gate; evaluate completed receipts with `python -B src/python/stage1b_weather.py --evaluate-index data/external/era5_download_index.json`. This module itself never submits CDS requests. It rejects evaluation if the final session table or selected request set changed.

The eventual complete linkage must include eligible outcome sessions and prior logged HR exercise outside the outcome screen: {counts['clock_deduplicated_geolocated_HR_history_sessions']:,} clock-eligible, deduplicated, geolocated HR history sessions are currently represented, including {counts['history_sessions_outside_outcome_screen']:,} outside the outcome screen. History-calendar/span validity removes {counts['history_calendar_or_span_exclusions']:,} clock/event-retained records using A's 1990-2026 calendar, audit cutoff and positive span of at most 1,440 minutes; {counts['history_otherwise_eligible_but_missing_valid_geography']:,} otherwise eligible records lack valid direct geography. This is not a complete personal exposure history. Overlapping prior recorded events may cover the same minutes. Future thermal-minute histories must avoid counting simultaneous time twice; an interval union fixes duration double-counting but does not prove duplicate events, validate training activity, or resolve event counts. The separate `stage1b_history_overlap.json` reports the magnitude without changing eligibility. Metadata-only events do not supply GPS; weather cannot be assigned to them by silently assuming residence or a usual route. Internal weather units and assignment times remain unresolved.

No main adaptation model, confirmation sample, thermal interaction, or power result is produced here. Generated {summary['generated_at_utc']}. Source session SHA256: {provenance['sessions_sha256']}.
'''
    write_text("docs/STAGE1B_WEATHER.md", doc)
    print(json.dumps({"access_status": summary["access_status"], "pilot_status": assessment["pilot_status"], "prepared_cells": len(entries), "hourly_linkage_rate": assessment["hourly_linkage_rate"], "thermal_support_status": "NOT_ASSESSED"}))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print("Stage1B weather stopped: " + type(error).__name__ + "; private details suppressed")
        raise SystemExit(1)
