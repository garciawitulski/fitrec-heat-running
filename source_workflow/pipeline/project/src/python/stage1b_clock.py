"""Resolve a documented eligible clock subset without fitting any HR model.

Predefined primary endpoint/pointwise tolerance: one second; sensitivities zero
and five seconds. ISO-Z metadata is an explicit UTC anchor. Diagnostics about a
Pacific-local conversion are evidence about a hypothesis, not an assumed repair.
Weather release additionally requires complete, session-specific pointwise checks.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timedelta, timezone
import importlib.metadata
import json
import re
from pathlib import Path
import sys
from zoneinfo import ZoneInfo

sys.dont_write_bytecode = True
PROJECT_ROOT = Path(__file__).resolve().parents[2]
VENDOR = PROJECT_ROOT / ".vendor" / "timezone"
if VENDOR.exists():
    sys.path.insert(0, str(VENDOR))

import numpy as np
import pandas as pd
from timezonefinder import TimezoneFinder

from empirical_common import write_parquet
from project_io import install_write_guard, output_path, sha256, utc_now, write_json, write_text
from public_privacy import MIN_PUBLIC_RUNNERS, SUPPRESSED_RUNNERS

PRIMARY_TOLERANCE_SECONDS = 1.0
SENSITIVITY_TOLERANCES_SECONDS = (0.0, 1.0, 5.0)
MIN_PUBLIC_WEATHER_CELL = 10
MIN_PUBLIC_GEOGRAPHIC_CELL = 100
# L030: a published timezone must also pool at least this many runners; smaller zones are pooled.
MIN_PUBLIC_GEOGRAPHIC_RUNNERS = 10
POOLED_ZONE_SCOPE = "POOLED_ZONES_BELOW_PUBLIC_RUNNER_OR_RECORD_THRESHOLD"
WINDOW_FIELDS = ("observed_last_old_offset_metadata_date", "observed_first_new_offset_metadata_date",
                 "window_records", "window_pacific_naive_either_fold_mismatches")
PACIFIC = ZoneInfo("America/Los_Angeles")
UTC_EPOCH = datetime(1970, 1, 1, tzinfo=timezone.utc)
EARLIEST_WEATHER_DATE = datetime(1950, 1, 1, tzinfo=timezone.utc)
JOINED_PATH = "data/interim/joined_session_audit.parquet"
POINTWISE_DEFAULT = "data/interim/stage1b_pointwise_clock.parquet"
PRIVATE_PATH = "data/interim/stage1b_clock_sessions.parquet"
SUMMARY_PATH = "outputs/audit/clock_resolution_summary.json"

INPUT_COLUMNS = [
    "session_hash", "user_hash_hr", "user_hash_meta", "is_running", "screen_eligible",
    "valid_identifiers", "duplicate_session_key", "timestamp_points",
    "start_utc_hr", "end_utc", "start_utc_meta", "last_utc", "timestamp_n",
    "timestamp_valid_n", "timestamp_parse_failures", "timestamp_decreases",
    "duration_raw", "duration_raw_type", "geo_mean_y", "geo_mean_x",
    "weather_raw_json", "source_line_number",
]


def epoch_datetime(value):
    if pd.isna(value) or not np.isfinite(value):
        return None
    try:
        return UTC_EPOCH + timedelta(seconds=float(value))
    except (ValueError, OverflowError):
        return None


def utc_iso(value):
    parsed = epoch_datetime(value)
    return parsed.isoformat() if parsed is not None else None


def quantiles(values):
    array = np.asarray(values, dtype=float)
    array = array[np.isfinite(array)]
    if not len(array):
        return {}
    return {str(p): float(v) for p, v in zip((0, .01, .25, .5, .75, .99, 1), np.quantile(array, (0, .01, .25, .5, .75, .99, 1)))}


def csv_content(rows):
    return pd.DataFrame(rows).to_csv(index=False, lineterminator="\n")


def markdown_table(rows):
    """Render small public diagnostic tables without optional tabulate dependency."""
    if not rows:
        return "No rows."
    columns = list(rows[0])
    def cell(value):
        return str(value).replace("|", "\\|").replace("\n", " ")
    lines = ["| " + " | ".join(columns) + " |", "| " + " | ".join(["---"] * len(columns)) + " |"]
    lines.extend("| " + " | ".join(cell(row.get(column, "")) for column in columns) + " |" for row in rows)
    return "\n".join(lines)


def finite_weather_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and np.isfinite(value)


def parse_internal_weather(value):
    result = {"temperature_raw": np.nan, "humidity_raw": np.nan}
    if not isinstance(value, str):
        return result
    try:
        weather = json.loads(value)
    except (ValueError, TypeError):
        return result
    if not isinstance(weather, dict):
        return result
    for field in ("temperature", "humidity"):
        item = weather.get(field)
        if finite_weather_number(item):
            result[field + "_raw"] = float(item)
    return result


def timezone_assignments(frame):
    """Offline current-boundary lookup; local historic offsets come from IANA."""
    assignments = []
    with TimezoneFinder(in_memory=True) as finder:
        for latitude, longitude in zip(frame.geo_mean_y, frame.geo_mean_x):
            if not np.isfinite(latitude) or not np.isfinite(longitude) or abs(latitude) > 90 or abs(longitude) > 180:
                assignments.append(None)
                continue
            try:
                assignments.append(finder.timezone_at(lat=float(latitude), lng=float(longitude)))
            except (ValueError, OverflowError):
                assignments.append(None)
    return pd.Series(assignments, index=frame.index, dtype="string")


def clock_diagnostics(frame):
    rows = []
    for index, row in frame.iterrows():
        meta = epoch_datetime(row.start_utc_meta)
        hr = epoch_datetime(row.start_utc_hr)
        zone_name = row.gps_iana_zone
        offset = row.hr_minus_metadata_start_seconds
        item = {
            "pacific_naive_wall_fold0_match": False,
            "pacific_naive_wall_either_fold_match": False,
            "pacific_offset_at_actual_instant_match": False,
            "workout_zone_offset_match": False,
            "metadata_local_hour": np.nan,
            "numeric_hr_local_hour": np.nan,
            "local_calendar_date_changed": False,
            "utc_calendar_date_changed": False,
            "meta_utc_date": None,
        }
        if meta is not None:
            item["meta_utc_date"] = meta.date().isoformat()
        if meta is not None and hr is not None and np.isfinite(offset):
            fold0 = -meta.replace(tzinfo=PACIFIC, fold=0).utcoffset().total_seconds()
            fold1 = -meta.replace(tzinfo=PACIFIC, fold=1).utcoffset().total_seconds()
            actual = -meta.astimezone(PACIFIC).utcoffset().total_seconds()
            item["pacific_naive_wall_fold0_match"] = abs(offset - fold0) <= PRIMARY_TOLERANCE_SECONDS
            item["pacific_naive_wall_either_fold_match"] = min(abs(offset - fold0), abs(offset - fold1)) <= PRIMARY_TOLERANCE_SECONDS
            item["pacific_offset_at_actual_instant_match"] = abs(offset - actual) <= PRIMARY_TOLERANCE_SECONDS
            item["utc_calendar_date_changed"] = meta.date() != hr.date()
        if pd.notna(zone_name) and meta is not None and hr is not None:
            try:
                zone = ZoneInfo(str(zone_name))
                meta_local = meta.astimezone(zone)
                hr_local = hr.astimezone(zone)
                item["metadata_local_hour"] = meta_local.hour
                item["numeric_hr_local_hour"] = hr_local.hour
                item["local_calendar_date_changed"] = meta_local.date() != hr_local.date()
                if np.isfinite(offset):
                    item["workout_zone_offset_match"] = abs(offset + meta_local.utcoffset().total_seconds()) <= PRIMARY_TOLERANCE_SECONDS
            except (ValueError, OverflowError):
                pass
        rows.append(item)
    return pd.DataFrame(rows, index=frame.index)


def historical_transitions(frame):
    """Bracket observed shifts against historic Pacific rules, no individual IDs."""
    finite = frame.loc[frame.endpoint_comparable & frame.valid_metadata_calendar].copy()
    if finite.empty:
        return []
    # Every published window or date must pool >=10 distinct runners (approved rule).
    runners_by_day = finite.groupby("meta_utc_date").user_hash.nunique()
    years = sorted({epoch_datetime(value).year for value in finite.start_utc_meta})
    rows = []
    for year in years:
        beginning = datetime(year, 1, 1, tzinfo=timezone.utc)
        ending = datetime(year + 1, 1, 1, tzinfo=timezone.utc)
        previous_offset = beginning.astimezone(PACIFIC).utcoffset().total_seconds()
        t = beginning + timedelta(hours=1)
        while t < ending:
            next_offset = t.astimezone(PACIFIC).utcoffset().total_seconds()
            if next_offset != previous_offset:
                local_after = t.astimezone(PACIFIC)
                local_day = local_after.date()
                center = datetime.combine(local_day, datetime.min.time(), tzinfo=timezone.utc)
                lower = (center - timedelta(days=2) - UTC_EPOCH).total_seconds()
                upper = (center + timedelta(days=3) - UTC_EPOCH).total_seconds()
                window = finite.loc[finite.start_utc_meta.between(lower, upper, inclusive="left")]
                old = window.loc[window.hr_minus_metadata_start_seconds.eq(-previous_offset)]
                new = window.loc[window.hr_minus_metadata_start_seconds.eq(-next_offset)]
                row = {
                    "row_type": "historical_Pacific_transition_bracket",
                    "year": year,
                    "official_transition_utc": t.isoformat(),
                    "pacific_local_time_after_transition": local_after.isoformat(),
                    "expected_hr_minus_metadata_before_seconds": -previous_offset,
                    "expected_hr_minus_metadata_after_seconds": -next_offset,
                    "observed_last_old_offset_metadata_date": epoch_datetime(old.start_utc_meta.max()).date().isoformat() if len(old) else None,
                    "observed_first_new_offset_metadata_date": epoch_datetime(new.start_utc_meta.min()).date().isoformat() if len(new) else None,
                    "window_records": len(window),
                    "window_pacific_naive_either_fold_mismatches": int((~window.pacific_naive_wall_either_fold_match).sum()),
                    "interpretation": "Observed logs provide date-level brackets, not continuous measurements of an exact transition instant. Metadata fields are treated as naive wall time only for the conversion-error hypothesis.",
                }
                if 0 < window.user_hash.nunique() < MIN_PUBLIC_RUNNERS:
                    row.update({key: SUPPRESSED_RUNNERS for key in WINDOW_FIELDS})
                else:
                    for key, part in (("observed_last_old_offset_metadata_date", old), ("observed_first_new_offset_metadata_date", new)):
                        day = row[key]
                        if day is not None and part.loc[part.meta_utc_date.eq(day), "user_hash"].nunique() < MIN_PUBLIC_RUNNERS:
                            row[key] = SUPPRESSED_RUNNERS
                rows.append(row)
            previous_offset = next_offset
            t += timedelta(hours=1)
    # Modal-change dates next to a suppressed transition date would reveal it; collect those windows first.
    hidden = [(epoch_datetime((datetime.fromisoformat(r["official_transition_utc"]) - UTC_EPOCH).total_seconds() - 3 * 86400).date().isoformat(),
               epoch_datetime((datetime.fromisoformat(r["official_transition_utc"]) - UTC_EPOCH).total_seconds() + 3 * 86400).date().isoformat())
              for r in rows if SUPPRESSED_RUNNERS in (r["observed_last_old_offset_metadata_date"], r["observed_first_new_offset_metadata_date"])]
    daily = finite.groupby("meta_utc_date")["hr_minus_metadata_start_seconds"].agg(lambda x: x.value_counts().index[0])
    prior_date, prior_offset = None, None
    for day, offset in daily.items():
        if prior_offset is not None and offset != prior_offset:
            public = (min(runners_by_day.get(prior_date, 0), runners_by_day.get(day, 0)) >= MIN_PUBLIC_RUNNERS
                      and not any(low <= d <= high for low, high in hidden for d in (prior_date, day)))
            rows.append({
                "row_type": "empirical_daily_modal_offset_change",
                "year": int(day[:4]),
                "prior_observed_date": prior_date if public else SUPPRESSED_RUNNERS,
                "first_observed_date_new_modal_offset": day if public else SUPPRESSED_RUNNERS,
                "expected_hr_minus_metadata_before_seconds": prior_offset,
                "expected_hr_minus_metadata_after_seconds": offset,
                "interpretation": "Modal change between observed dates, not proof of a continuously observed transition.",
            })
        prior_date, prior_offset = day, offset
    return rows


def load_pointwise(frame, relative_path):
    path = output_path(relative_path)
    if not path.exists():
        frame["pointwise_clock_checked"] = False
        frame["pointwise_clock_pass"] = False
        frame["pointwise_max_abs_residual_seconds"] = np.nan
        frame["matched_timestamp_points"] = np.nan
        frame["unmatched_timestamp_points"] = np.nan
        frame["nonconstant_hr_offset_points"] = np.nan
        frame["ordered_point_count_agrees"] = False
        frame["pointwise_user_agreement"] = False
        return frame, {"available": False, "path": relative_path}
    pointwise = pd.read_parquet(path)
    required = {
        "session_hash", "user_hash", "ordered_point_count_agrees", "pointwise_clock_checked", "pointwise_clock_pass",
        "pointwise_max_abs_residual_seconds", "matched_timestamp_points",
        "unmatched_timestamp_points", "nonconstant_hr_offset_points",
    }
    missing = required - set(pointwise)
    if missing:
        raise ValueError("Pointwise clock check schema missing: " + ", ".join(sorted(missing)))
    if pointwise.session_hash.isna().any() or pointwise.session_hash.duplicated().any():
        raise ValueError("Pointwise clock keys must be nonmissing and unique")
    pointwise = pointwise[list(required)].rename(columns={"user_hash": "pointwise_user_hash"})
    frame = frame.merge(pointwise, on="session_hash", how="left", validate="one_to_one")
    frame["pointwise_user_agreement"] = frame.user_hash.eq(frame.pointwise_user_hash)
    for field in ("pointwise_clock_checked", "pointwise_clock_pass", "ordered_point_count_agrees"):
        frame[field] = frame[field].fillna(False).astype(bool)
    return frame, {"available": True, "path": relative_path, "sha256": sha256(path), "input_records": len(pointwise)}


def eligibility_at_tolerance(frame, tolerance):
    endpoint = frame.endpoint_core_valid & frame.endpoint_duration_residual_seconds.abs().le(tolerance)
    # Supplier counts matches at 1 second. Re-evaluate sensitivities from the
    # complete-array maximum rather than incorrectly freezing its 1-second pass.
    complete_points = (
        frame.matched_timestamp_points.add(frame.unmatched_timestamp_points).eq(frame.timestamp_points)
        & frame.ordered_point_count_agrees & frame.pointwise_user_agreement
        & np.isfinite(frame.pointwise_max_abs_residual_seconds)
    )
    pointwise = (
        frame.pointwise_clock_checked & complete_points
        & frame.pointwise_max_abs_residual_seconds.le(tolerance)
    )
    return endpoint, endpoint & pointwise


def geographic_rows(comparable):
    """Per-zone Pacific-conversion agreement, publishing only zones with >=100 records and >=10 runners.

    Zones below either threshold are pooled into one row so no published timezone isolates a runner.
    """
    note = "Current boundary polygons with historical IANA rules; geography is not an exposure assignment"
    rows, pooled = [], []
    for zone, group in comparable.dropna(subset=["gps_iana_zone"]).groupby("gps_iana_zone"):
        if len(group) < MIN_PUBLIC_GEOGRAPHIC_CELL or group.user_hash.nunique() < MIN_PUBLIC_GEOGRAPHIC_RUNNERS:
            pooled.append(group)
            continue
        rows.append({"check": "geographic_pattern", "scope": str(zone), "metric": "pacific_naive_either_fold_matching_fraction",
                     "value": float(group.pacific_naive_wall_either_fold_match.mean()), "denominator": len(group), "note": note})
    if pooled:
        group = pd.concat(pooled)
        rows.append({"check": "geographic_pattern", "scope": POOLED_ZONE_SCOPE, "metric": "pacific_naive_either_fold_matching_fraction",
                     "value": float(group.pacific_naive_wall_either_fold_match.mean()), "denominator": len(group),
                     "note": note + f"; pooled zones with <{MIN_PUBLIC_GEOGRAPHIC_CELL} records or <{MIN_PUBLIC_GEOGRAPHIC_RUNNERS} runners"})
    return rows


DST_METRICS = ("pacific_naive_wall_fold0_match", "pacific_naive_wall_either_fold_match",
               "pacific_offset_at_actual_instant_match", "workout_zone_offset_match")


def dst_publishable(comparable):
    """{metric: True if both the matching and the non-matching set pool 0 or >=10 runners}."""
    out = {}
    for name in DST_METRICS:
        base = comparable.loc[comparable.gps_iana_zone.notna()] if name == "workout_zone_offset_match" else comparable
        flags = base[name].astype(bool)
        sizes = (base.user_hash[flags].nunique(), base.user_hash[~flags].nunique())
        out[name] = all(size == 0 or size >= MIN_PUBLIC_RUNNERS for size in sizes)
    return out


def refresh_public_geography():
    """Rewrite only the public geographic rows from the existing private clock table (L030); private files untouched."""
    import csv
    import io
    private = pd.read_parquet(output_path(PRIVATE_PATH), columns=["user_hash", "endpoint_comparable", "gps_iana_zone",
                                                                  "pacific_naive_wall_either_fold_match"])
    rows = geographic_rows(private.loc[private.endpoint_comparable])
    audit_path = "outputs/audit/clock_resolution_audit.csv"
    old = pd.read_csv(output_path(audit_path), keep_default_na=False, dtype=str)  # keep other rows byte-exact
    previous = old.loc[old.check.eq("geographic_pattern")].set_index("scope")
    for row in rows:
        if row["scope"] != POOLED_ZONE_SCOPE:
            kept = previous.loc[row["scope"]]
            if abs(float(kept.value) - row["value"]) > 1e-12 or int(float(kept.denominator)) != row["denominator"]:
                raise ValueError("Recomputed public zone row differs from the original clock audit")
    first = int(old.index[old.check.eq("geographic_pattern")].min())
    others = old.loc[~old.check.eq("geographic_pattern")].to_dict("records")
    updated = others[:first] + rows + others[first:]
    write_text(audit_path, csv_content(updated))
    summary = json.loads(output_path(SUMMARY_PATH).read_text(encoding="utf-8"))
    published = sum(r["scope"] != POOLED_ZONE_SCOPE for r in rows)
    summary.pop("geographic_groups_with_at_least_100_records", None)
    summary["geographic_groups_published"] = published
    summary["geographic_group_public_rule"] = f">={MIN_PUBLIC_GEOGRAPHIC_CELL} comparable records and >={MIN_PUBLIC_GEOGRAPHIC_RUNNERS} runners; smaller zones pooled"
    write_json(SUMMARY_PATH, summary)
    doc_path = "docs/CLOCK_RESOLUTION.md"
    doc = output_path(doc_path).read_text(encoding="utf-8")
    marker = "Geographic-pattern rows cover "
    start = doc.index(marker)
    end = doc.index(".", start)
    doc = doc[:start] + (f"Geographic-pattern rows cover {published} zones with at least {MIN_PUBLIC_GEOGRAPHIC_CELL} comparable "
                         f"records and {MIN_PUBLIC_GEOGRAPHIC_RUNNERS} runners; smaller zones are pooled into one row") + doc[end:]
    write_text(doc_path, doc)
    transitions_path = "outputs/audit/clock_offset_transitions.csv"
    clock = pd.read_parquet(output_path(PRIVATE_PATH), columns=["user_hash", "endpoint_comparable", "start_utc_meta", "last_utc",
                                                                "hr_minus_metadata_start_seconds", "pacific_naive_wall_either_fold_match"])
    earliest = (EARLIEST_WEATHER_DATE - UTC_EPOCH).total_seconds()
    latest = (datetime.now(timezone.utc) - UTC_EPOCH).total_seconds()
    clock["valid_metadata_calendar"] = clock.start_utc_meta.between(earliest, latest) & clock.last_utc.between(earliest, latest)
    clock["meta_utc_date"] = [None if (d := epoch_datetime(v)) is None else d.date().isoformat() for v in clock.start_utc_meta]
    transitions = historical_transitions(clock)
    existing_transitions = pd.read_csv(output_path(transitions_path), keep_default_na=False, dtype=str).to_dict("records")
    if len(existing_transitions) != len(transitions):
        raise ValueError("Rebuilt transition rows differ in number from the published audit")
    for old, new in zip(existing_transitions, transitions):
        for key, value in new.items():
            text = "" if value is None else str(value)
            if SUPPRESSED_RUNNERS in (text, old.get(key)) or old.get(key, "").startswith("SUPPRESSED"):
                continue
            if text != old.get(key, "") and not (text.replace(".0", "") == old.get(key, "").replace(".0", "")):
                raise ValueError("Rebuilt transition row differs from the published audit")
    write_text(transitions_path, csv_content(transitions))
    suppressed = sum(v == SUPPRESSED_RUNNERS for r in transitions for v in r.values())
    # DST conversion metrics recomputed with the original diagnostic function; published values must match.
    dst_frame = pd.read_parquet(output_path(PRIVATE_PATH), columns=["user_hash", "endpoint_comparable", "start_utc_meta", "start_utc_hr",
                                                                    "hr_minus_metadata_start_seconds", "gps_iana_zone"])
    comparable = dst_frame.loc[dst_frame.endpoint_comparable].reset_index(drop=True)
    comparable = pd.concat([comparable, clock_diagnostics(comparable)], axis=1)
    publishable = dst_publishable(comparable)
    audit = pd.read_csv(output_path(audit_path), keep_default_na=False, dtype=str)
    for index, row in audit.loc[audit.check.eq("DST_and_geography")].iterrows():
        name = row.metric
        base = comparable.loc[comparable.gps_iana_zone.notna()] if name == "workout_zone_offset_match" else comparable
        if row.value != SUPPRESSED_RUNNERS and int(float(row.value)) != int(base[name].astype(bool).sum()):
            raise ValueError("Recomputed DST metric differs from the published audit")
        if not publishable[name]:
            audit.loc[index, "value"] = SUPPRESSED_RUNNERS
    write_text(audit_path, csv_content(audit.to_dict("records")))
    summary = json.loads(output_path(SUMMARY_PATH).read_text(encoding="utf-8"))
    summary["offset_end_counts_seconds"] = SUPPRESSED_RUNNERS
    hours_path = "outputs/audit/local_hour_plausibility.csv"
    hours = pd.read_csv(output_path(hours_path), keep_default_na=False, dtype=str)
    for column in ("temperature_raw_n", "humidity_raw_n"):
        small_n = hours[column].map(lambda v: v not in ("", SUPPRESSED_RUNNERS) and 0 < float(v) < MIN_PUBLIC_WEATHER_CELL)
        hours.loc[small_n, column] = SUPPRESSED_RUNNERS
    write_text(hours_path, csv_content(hours.to_dict("records")))
    for name, ok in publishable.items():
        key = name + "_records"
        if key in summary and not ok:
            summary[key] = SUPPRESSED_RUNNERS
    write_json(SUMMARY_PATH, summary)
    doc = output_path("docs/CLOCK_RESOLUTION.md").read_text(encoding="utf-8")
    if not publishable["pacific_naive_wall_fold0_match"]:
        doc = re.sub(r"reproduces [\d,]+ offsets with fold zero", "reproduces all but fewer than 10 runners' offsets with fold zero", doc)
    write_text("docs/CLOCK_RESOLUTION.md", doc)
    return {"published_zones": published, "pooled_rows": len(rows) - published, "previous_zone_rows": len(previous),
            "transition_dates_suppressed": suppressed, "dst_metrics_suppressed": [k for k, v in publishable.items() if not v]}


def local_hour_table(frame):
    rows = []
    for scope, subset in (("all_running_comparable", frame.loc[frame.endpoint_comparable]), ("strict_original_screen", frame.loc[frame.screen_eligible]), ("clock_eligible_subset", frame.loc[frame.clock_eligible])):
        for candidate, column in (("metadata_ISO_UTC", "metadata_local_hour"), ("HR_numeric_epoch_as_UTC", "numeric_hr_local_hour")):
            valid = subset.loc[subset[column].notna()]
            for hour in range(24):
                group = valid.loc[valid[column].eq(hour)]
                temp = group.temperature_raw.dropna()
                humidity = group.humidity_raw.dropna()
                rows.append({
                    "scope": scope, "clock_candidate": candidate, "local_hour": hour,
                    "sessions": len(group), "runners": int(group.user_hash.nunique()),
                    "share_of_sessions_with_resolved_local_hour": len(group) / len(valid) if len(valid) else None,
                    "temperature_raw_n": len(temp) if len(temp) >= MIN_PUBLIC_WEATHER_CELL or not len(temp) else SUPPRESSED_RUNNERS,
                    "temperature_raw_mean": float(temp.mean()) if len(temp) >= MIN_PUBLIC_WEATHER_CELL else None,
                    "temperature_raw_median": float(temp.median()) if len(temp) >= MIN_PUBLIC_WEATHER_CELL else None,
                    "humidity_raw_n": len(humidity) if len(humidity) >= MIN_PUBLIC_WEATHER_CELL or not len(humidity) else SUPPRESSED_RUNNERS,
                    "humidity_raw_mean": float(humidity.mean()) if len(humidity) >= MIN_PUBLIC_WEATHER_CELL else None,
                    "weather_interpretation": "Unverified internal weather units and assignment time; supportive descriptive comparison only, not independent clock validation.",
                })
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pointwise", default=POINTWISE_DEFAULT)
    parser.add_argument("--require-pointwise", action="store_true")
    parser.add_argument("--public-geography-only", action="store_true",
                        help="Rewrite only public timezone rows from the existing private clock table")
    args = parser.parse_args(argv)
    install_write_guard()
    if args.public_geography_only:
        print(json.dumps(refresh_public_geography()))
        return 0
    source = output_path(JOINED_PATH)
    data = pd.read_parquet(source, columns=INPUT_COLUMNS)
    frame = data.loc[data.is_running].copy().reset_index(drop=True)
    if frame.session_hash.isna().any() or frame.session_hash.duplicated().any():
        raise ValueError("Existing joined running session keys are ambiguous")
    frame["user_hash"] = frame.user_hash_hr
    frame["user_key_agreement"] = frame.user_hash_hr.eq(frame.user_hash_meta)
    frame["hr_span_seconds"] = frame.end_utc - frame.start_utc_hr
    frame["metadata_span_seconds"] = frame.last_utc - frame.start_utc_meta
    frame["hr_minus_metadata_start_seconds"] = frame.start_utc_hr - frame.start_utc_meta
    frame["hr_minus_metadata_end_seconds"] = frame.end_utc - frame.last_utc
    frame["endpoint_duration_residual_seconds"] = frame.hr_span_seconds - frame.metadata_span_seconds
    frame["endpoint_comparable"] = np.isfinite(frame[["start_utc_hr", "end_utc", "start_utc_meta", "last_utc"]]).all(axis=1)
    now_epoch = (datetime.now(timezone.utc) - UTC_EPOCH).total_seconds()
    earliest_epoch = (EARLIEST_WEATHER_DATE - UTC_EPOCH).total_seconds()
    frame["valid_metadata_calendar"] = frame.start_utc_meta.between(earliest_epoch, now_epoch) & frame.last_utc.between(earliest_epoch, now_epoch)
    frame["endpoint_core_valid"] = (
        frame.endpoint_comparable & frame.user_key_agreement & frame.valid_identifiers
        & ~frame.duplicate_session_key & frame.valid_metadata_calendar
        & frame.hr_span_seconds.gt(0) & frame.metadata_span_seconds.gt(0)
        & frame.timestamp_parse_failures.eq(0) & frame.timestamp_decreases.eq(0)
        & frame.timestamp_valid_n.eq(frame.timestamp_n)
    )
    frame["proposed_start_utc"] = frame.start_utc_meta
    frame["proposed_end_utc"] = frame.start_utc_meta + frame.hr_span_seconds
    frame["gps_iana_zone"] = timezone_assignments(frame)
    frame = pd.concat([frame, clock_diagnostics(frame)], axis=1)
    weather = pd.DataFrame([parse_internal_weather(value) for value in frame.weather_raw_json], index=frame.index)
    frame = pd.concat([frame, weather], axis=1)
    frame, pointwise_provenance = load_pointwise(frame, args.pointwise)
    frame["endpoint_eligible"], frame["clock_eligible"] = eligibility_at_tolerance(frame, PRIMARY_TOLERANCE_SECONDS)
    frame["canonical_start_utc"] = frame.proposed_start_utc.where(frame.clock_eligible)
    frame["canonical_end_utc"] = frame.proposed_end_utc.where(frame.clock_eligible)
    frame["clock_resolution_reason"] = "RESOLVED_METADATA_ANCHOR_AND_POINTWISE_ELAPSED_AGREEMENT"
    frame.loc[~frame.pointwise_clock_checked, "clock_resolution_reason"] = "POINTWISE_VALIDATION_PENDING_OR_UNAVAILABLE"
    checked_bad = frame.pointwise_clock_checked & ~frame.clock_eligible
    frame.loc[checked_bad, "clock_resolution_reason"] = "POINTWISE_VALIDATION_OR_COMPLETENESS_FAILED"
    frame.loc[~frame.endpoint_eligible, "clock_resolution_reason"] = "ENDPOINT_OR_SOURCE_VALIDITY_FAILED"
    frame.loc[~frame.endpoint_comparable, "clock_resolution_reason"] = "ENDPOINT_CLOCK_INCOMPARABLE"
    eligible = int(frame.clock_eligible.sum())
    status = "CANONICAL_CLOCK_RESOLVED" if eligible == len(frame) else ("RESOLVED_FOR_ELIGIBLE_SUBSET" if eligible else "CANONICAL_CLOCK_UNRESOLVED")
    tolerance_rows = []
    audit_rows = []
    clock_flow = []
    retained = pd.Series(True, index=frame.index)
    flow_conditions = [
        ("comparable_endpoints", frame.endpoint_comparable),
        ("unambiguous_matched_session_and_user", frame.user_key_agreement & frame.valid_identifiers & ~frame.duplicate_session_key),
        ("valid_metadata_calendar", frame.valid_metadata_calendar),
        ("positive_both_spans", frame.hr_span_seconds.gt(0) & frame.metadata_span_seconds.gt(0)),
        ("metadata_timestamp_sequence_parseable_nondecreasing", frame.timestamp_parse_failures.eq(0) & frame.timestamp_decreases.eq(0) & frame.timestamp_valid_n.eq(frame.timestamp_n)),
        ("endpoint_duration_agreement_primary_tolerance", frame.endpoint_duration_residual_seconds.abs().le(PRIMARY_TOLERANCE_SECONDS)),
        ("complete_pointwise_agreement_primary_tolerance", frame.clock_eligible),
    ]
    for step, condition in flow_conditions:
        before = int(retained.sum())
        retained &= condition
        clock_flow.append({"step": step, "records_before": before, "excluded_this_step": before-int(retained.sum()), "records_retained": int(retained.sum()), "runners_retained": int(frame.loc[retained,"user_hash"].nunique())})
    assert retained.equals(frame.clock_eligible)


    def metric(check, name, value, denominator=None, note="", scope="running"):
        audit_rows.append({"check": check, "scope": scope, "metric": name, "value": value, "denominator": denominator, "note": note})

    metric("source", "running_records", len(frame), note="All linked HR running records, not a final analytic population")
    metric("source", "distinct_runners", frame.user_hash.nunique())
    for row in clock_flow:
        metric("sequential_clock_flow", "excluded_this_step", row["excluded_this_step"], row["records_before"], "Earlier exclusions are not counted twice; retained=" + str(row["records_retained"]), row["step"])

    metric("endpoints", "comparable_records", int(frame.endpoint_comparable.sum()), len(frame))
    metric("endpoints", "incomparable_records", int((~frame.endpoint_comparable).sum()), len(frame))
    metric("endpoints", "nonzero_duration_disagreement", int((frame.endpoint_comparable & frame.endpoint_duration_residual_seconds.ne(0)).sum()), int(frame.endpoint_comparable.sum()))
    for tolerance in SENSITIVITY_TOLERANCES_SECONDS:
        ep, elig = eligibility_at_tolerance(frame, tolerance)
        item = {"tolerance_seconds": tolerance, "endpoint_eligible_records": int(ep.sum()), "fully_clock_eligible_records": int(elig.sum()), "fully_clock_eligible_runners": int(frame.loc[elig, "user_hash"].nunique())}
        tolerance_rows.append(item)
        metric("predefined_tolerance", "endpoint_eligible_records", item["endpoint_eligible_records"], len(frame), note=f"Tolerance={tolerance}s; primary=1s; predeclared before application")
        metric("predefined_tolerance", "fully_clock_eligible_records", item["fully_clock_eligible_records"], len(frame), note=f"Tolerance={tolerance}s; requires complete pointwise verification")
    comparable = frame.loc[frame.endpoint_comparable]
    for name in ("pacific_naive_wall_fold0_match", "pacific_naive_wall_either_fold_match", "pacific_offset_at_actual_instant_match", "workout_zone_offset_match"):
        denom = int(comparable.gps_iana_zone.notna().sum()) if name == "workout_zone_offset_match" else len(comparable)
        value = int(comparable[name].sum()) if dst_publishable(comparable)[name] else SUPPRESSED_RUNNERS
        metric("DST_and_geography", name, value, denom, "Conversion-error hypothesis, not proof of original code")
    zone_rows = geographic_rows(comparable)
    audit_rows.extend(zone_rows)
    geographic_groups = sum(row["scope"] != POOLED_ZONE_SCOPE for row in zone_rows)
    for scope, subset in (("all_running_comparable", comparable), ("strict_original_screen", frame.loc[frame.screen_eligible])):
        local = subset.loc[subset.metadata_local_hour.notna() & subset.numeric_hr_local_hour.notna()]
        metric("local_hour", "metadata_local_midnight_to_0459_fraction", float(local.metadata_local_hour.lt(5).mean()) if len(local) else None, len(local), "Predefined descriptive midnight-04:59 window; night running is not an error", scope)
        metric("local_hour", "numeric_hr_local_midnight_to_0459_fraction", float(local.numeric_hr_local_hour.lt(5).mean()) if len(local) else None, len(local), "Behavioral plausibility cannot independently validate a clock", scope)
        metric("date_assignment", "changed_local_calendar_date_records", int(local.local_calendar_date_changed.sum()), len(local), "Different dates implied by clock candidates", scope)
        metric("date_assignment", "changed_UTC_calendar_date_records", int(subset.utc_calendar_date_changed.sum()), len(subset), "Different dates implied by clock candidates", scope)
    duration_diagnostics = {}
    good_duration = frame.loc[np.isfinite(frame.duration_raw) & frame.duration_raw.gt(0) & frame.endpoint_comparable & frame.metadata_span_seconds.gt(0)]
    for unit, factor in (("seconds", 1.0), ("minutes", 60.0), ("hours", 3600.0)):
        error_meta = good_duration.duration_raw * factor - good_duration.metadata_span_seconds
        error_hr = good_duration.duration_raw * factor - good_duration.hr_span_seconds
        duration_diagnostics[unit] = {
            "n": len(good_duration), "median_abs_difference_vs_metadata_span_seconds": float(error_meta.abs().median()) if len(error_meta) else None,
            "fraction_within_1_second_vs_metadata_span": float(error_meta.abs().le(1).mean()) if len(error_meta) else None,
            "median_abs_difference_vs_HR_span_seconds": float(error_hr.abs().median()) if len(error_hr) else None,
        }
        metric("metadata_duration", "fraction_within_1_second_of_metadata_span", duration_diagnostics[unit]["fraction_within_1_second_vs_metadata_span"], len(good_duration), f"Diagnostic interpretation of duration_raw as {unit}; units and active/elapsed definition remain unverified")
    metric("internal_weather", "records_with_numeric_internal_temperature", int(frame.temperature_raw.notna().sum()), len(frame), "Not independent validation: source units and weather timestamp unspecified")
    metric("internal_weather", "records_with_numeric_internal_humidity", int(frame.humidity_raw.notna().sum()), len(frame), "No conversion or meteorological linkage performed")
    metric("pointwise", "checked_records", int(frame.pointwise_clock_checked.sum()), len(frame))
    metric("pointwise", "user_key_disagreement_records", int((frame.pointwise_clock_checked & ~frame.pointwise_user_agreement).sum()), int(frame.pointwise_clock_checked.sum()))
    metric("pointwise", "interior_disagreement_despite_equal_endpoints", int((frame.endpoint_comparable & frame.endpoint_duration_residual_seconds.eq(0) & frame.pointwise_max_abs_residual_seconds.gt(PRIMARY_TOLERANCE_SECONDS)).sum()), int(frame.endpoint_comparable.sum()), "Endpoint agreement alone is insufficient")
    metric("decision", "clock_eligible_records", eligible, len(frame), status)
    metric("decision", "original_strict_screen_clock_eligible_records", int((frame.screen_eligible & frame.clock_eligible).sum()), int(frame.screen_eligible.sum()), status)
    transitions = historical_transitions(frame)
    hour_rows = local_hour_table(frame)
    versions = {name: importlib.metadata.version(name) for name in ("timezonefinder", "timezonefinder-data", "tzdata", "numpy", "pandas", "h3")}
    summary = {
        "stage": "Stage1B_clock_resolution", "generated_at_utc": utc_now(), "status": status,
        "scope": "All HR-file records labelled run; metadata-only events not granted HR pointwise validation",
        "running_records": len(frame), "running_users": int(frame.user_hash.nunique()),
        "primary_tolerance_seconds": PRIMARY_TOLERANCE_SECONDS,
        "sensitivity_tolerances_seconds": list(SENSITIVITY_TOLERANCES_SECONDS), "tolerance_results": tolerance_rows,
        "comparable_endpoint_records": int(frame.endpoint_comparable.sum()),
        "incomparable_endpoint_records": int((~frame.endpoint_comparable).sum()),
        "duration_disagreement_records": int((frame.endpoint_comparable & frame.endpoint_duration_residual_seconds.ne(0)).sum()),
        "offset_start_counts_seconds": {str(k): int(v) for k, v in comparable.hr_minus_metadata_start_seconds.value_counts().items()},
        # End counts minus start counts would isolate the few records that cross a DST instant.
        "offset_end_counts_seconds": SUPPRESSED_RUNNERS,
        "pacific_naive_wall_fold0_match_records": int(comparable.pacific_naive_wall_fold0_match.sum()),
        "pacific_naive_wall_either_fold_match_records": int(comparable.pacific_naive_wall_either_fold_match.sum()),
        "gps_IANA_assigned_records": int(frame.gps_iana_zone.notna().sum()),
        "geographic_groups_published": geographic_groups,
        "geographic_group_public_rule": f">={MIN_PUBLIC_GEOGRAPHIC_CELL} comparable records and >={MIN_PUBLIC_GEOGRAPHIC_RUNNERS} runners; smaller zones pooled",
        "clock_eligible_records": eligible, "clock_eligible_users": int(frame.loc[frame.clock_eligible, "user_hash"].nunique()),
        "strict_original_screen_clock_eligible_records": int((frame.screen_eligible & frame.clock_eligible).sum()),
        "strict_original_screen_records": int(frame.screen_eligible.sum()),
        "pointwise_provenance": pointwise_provenance,
        "pointwise_checked_records": int(frame.pointwise_clock_checked.sum()),
        "pointwise_pass_at_one_second_records": int(frame.pointwise_clock_pass.sum()),
        "pointwise_residual_over_one_second_records": int(frame.pointwise_max_abs_residual_seconds.gt(1).sum()),
        "interior_disagreement_despite_equal_endpoints_records": int((frame.endpoint_comparable & frame.endpoint_duration_residual_seconds.eq(0) & frame.pointwise_max_abs_residual_seconds.gt(PRIMARY_TOLERANCE_SECONDS)).sum()),
        "metadata_timestamp_decrease_records": int(frame.timestamp_decreases.gt(0).sum()),
        "clock_sample_flow": clock_flow,
        "all_comparable_local_hour_diagnostics": {row["metric"]: {"value": row["value"], "denominator": row["denominator"]} for row in audit_rows if row["scope"] == "all_running_comparable" and row["check"] in ("local_hour", "date_assignment")},
        "clock_reason_counts": {str(k): int(v) for k, v in frame.clock_resolution_reason.value_counts().items()},
        "internal_weather_numeric_temperature_records": int(frame.temperature_raw.notna().sum()),
        "internal_weather_numeric_humidity_records": int(frame.humidity_raw.notna().sum()),
        "duration_raw_unit_hypotheses": duration_diagnostics,
        "reconstruction": "metadata_start_utc + (hr_timestamp - hr_timestamp_first)",
        "weather_release_allowed_for_clock_eligible_subset_only": status != "CANONICAL_CLOCK_UNRESOLVED",
        "canonical_absolute_clock_basis": "Source metadata explicit ISO UTC indicator, independently matched by workout and user; numerical HR clock is used only for validated elapsed time",
        "clock_truth_limitation": "No independent device/author UTC calibration; resolved means source-reconciled for an eligible subset, not externally proven perfect absolute time",
        "geography_limitation": "GPS session median and current timezone-boundary polygons; historical IANA offset rules do not validate historical polygon boundaries, coastal GPS or within-run timezone crossings",
        "internal_weather_limitation": "Unknown units, provider and assignment time; local-hour/weather summaries are descriptive, cannot select a clock",
        "software": versions,
        "software_source": "https://pypi.org/project/timezonefinder/; loaded from the active Python environment; versions recorded in software",
        "audit_code_sha256": sha256(Path(__file__)),
        "postrun_presentation_only_code_change": False,
        "source_artifact_sha256": sha256(source), "models_estimated": [], "external_weather_downloaded_by_this_stage": False,
    }
    output_columns = [
        "session_hash", "user_hash", "source_line_number", "screen_eligible",
        "start_utc_hr", "end_utc", "start_utc_meta", "last_utc", "hr_span_seconds", "metadata_span_seconds",
        "hr_minus_metadata_start_seconds", "hr_minus_metadata_end_seconds", "endpoint_duration_residual_seconds",
        "endpoint_comparable", "endpoint_eligible", "pointwise_clock_checked", "pointwise_clock_pass",
        "pointwise_max_abs_residual_seconds", "matched_timestamp_points", "unmatched_timestamp_points",
        "nonconstant_hr_offset_points", "ordered_point_count_agrees", "pointwise_user_agreement", "clock_eligible", "clock_resolution_reason",
        "proposed_start_utc", "proposed_end_utc", "canonical_start_utc", "canonical_end_utc",
        "gps_iana_zone", "metadata_local_hour", "numeric_hr_local_hour",
        "local_calendar_date_changed", "utc_calendar_date_changed", "pacific_naive_wall_either_fold_match",
    ]
    write_parquet(PRIVATE_PATH, frame[output_columns])
    write_text("outputs/audit/clock_resolution_audit.csv", csv_content(audit_rows))
    write_text("outputs/audit/clock_offset_transitions.csv", csv_content(transitions))
    write_text("outputs/audit/local_hour_plausibility.csv", csv_content(hour_rows))
    write_json(SUMMARY_PATH, summary)
    doc = f'''# Stage 1B clock resolution

Status: **{status}**. Generated {summary['generated_at_utc']}.

## Decision and predefined rule

The primary endpoint and pointwise timestamp tolerance is **1 second**, with **0 and 5 second** sensitivities. This rule was recorded in this document before applying Stage 1B eligibility. It was not selected using HR, temperature or sample size. The proposed clock is `metadata_start_utc + (hr_timestamp - hr_timestamp_first)`.

There are {len(frame):,} linked HR running records; {int(frame.endpoint_comparable.sum()):,} have comparable endpoint clocks. The primary endpoint screen admits {int(frame.endpoint_eligible.sum()):,} records. Complete pointwise verification is available for {int(frame.pointwise_clock_checked.sum()):,}; {eligible:,} records from {summary['clock_eligible_users']:,} runners meet the full clock rule. Canonical start/end fields are missing for every ineligible record. External weather is permitted by this clock task only for explicitly eligible records and only when status is resolved; other Stage 1B quality and access gates still apply.

Eligibility additionally requires unambiguous source/user matching, valid explicit metadata timestamps, positive durations, no metadata timestamp decrease, and a complete timestamp-level comparison. Calendar dates must lie between the external reanalysis start (1950) and the audit time. Pointwise comparison must cover every HR timestamp with no residual offset variation beyond the stated tolerance. The supplier's 1-second point counts are retained, while each sensitivity is recomputed from its complete-array maximum residual. No universal seven-hour subtraction is performed.

## Historical transition evidence

The numeric HR clock differs from the metadata UTC-labelled clock by {json.dumps(summary['offset_start_counts_seconds'], sort_keys=True)} seconds/counts among comparable starts. Treating the metadata clock fields as naive Pacific local time reproduces {summary['pacific_naive_wall_fold0_match_records']:,} offsets with fold zero and {summary['pacific_naive_wall_either_fold_match_records']:,} allowing either DST fold. This is a tested conversion-error hypothesis, not proof of the unpublished original conversion.

`clock_offset_transitions.csv` provides historical Pacific transition instants and date-level brackets from observed logs, plus empirical dates when the modal offset changes. No participant timestamp is published in those brackets. Logs do not continuously observe the exact instant of a transition. Historical rules are supplied by IANA tzdata {versions['tzdata']}; no modern constant DST schedule was imposed on historical years.

## Geography, local hour and date assignment

Offline lookup assigns an IANA zone to {summary['gps_IANA_assigned_records']:,} records using the median valid GPS position. Geographic-pattern rows cover {geographic_groups} zones with at least {MIN_PUBLIC_GEOGRAPHIC_CELL} comparable records and {MIN_PUBLIC_GEOGRAPHIC_RUNNERS} runners; smaller zones are pooled into one row. The test compares the same Pacific conversion hypothesis across workout zones; agreement across diverse locations supports a source-environment error rather than a workout-location offset. It is descriptive evidence, not a formal proof of geographic independence.

`local_hour_plausibility.csv` compares both candidate clocks, using historical local offsets in the GPS-assigned IANA zone. Midnight-04:59 is a predefined descriptive window, not an exclusion criterion. Actual nighttime exercise is possible. Among {summary['all_comparable_local_hour_diagnostics']['metadata_local_midnight_to_0459_fraction']['denominator']:,} sessions with both local hours, the midnight-04:59 share is {summary['all_comparable_local_hour_diagnostics']['metadata_local_midnight_to_0459_fraction']['value']:.2%} for the metadata clock and {summary['all_comparable_local_hour_diagnostics']['numeric_hr_local_midnight_to_0459_fraction']['value']:.2%} for HR numeric epochs interpreted as UTC. The local calendar date differs for {int(summary['all_comparable_local_hour_diagnostics']['changed_local_calendar_date_records']['value']):,} of those sessions. These patterns support the metadata anchor but do not independently establish true device time. Date changes between clock candidates are explicitly counted; changing a calendar day can affect lag windows and days-since-exercise, even when within-session duration is unchanged.

Timezonefinder {versions['timezonefinder']} uses boundary data {versions['timezonefinder-data']}. These are contemporary polygons with historical IANA time rules; coastal locations, historical border changes and sessions crossing zones remain limitations. Exact coordinates and individual timestamps appear only in private source/derived data, not the public diagnostic tables.

## Duration and endpoint consistency

There are {summary['duration_disagreement_records']:,} comparable records whose HR and metadata spans differ. All tolerance counts are reported without choosing the tolerance that maximizes retention:

{markdown_table(tolerance_rows)}

The scalar `duration_raw` is separately compared under seconds/minutes/hours hypotheses. Its official unit and whether it represents active rather than elapsed time remain unresolved. Therefore it is a diagnostic and does not override the directly represented timestamp endpoints.

The sequential clock flow is:

{markdown_table(clock_flow)}

## Pointwise evidence

{summary['pointwise_pass_at_one_second_records']:,} sessions pass complete ordered pointwise comparison at one second. There are {summary['pointwise_residual_over_one_second_records']:,} sequences with larger interior residuals, including {summary['interior_disagreement_despite_equal_endpoints_records']:,} whose endpoints agree exactly. Such sequences demonstrate why endpoint-only correction is insufficient; all are excluded by the complete clock rule. The {summary['metadata_timestamp_decrease_records']:,} sequences with decreasing metadata timestamps are separately excluded; duplicate timestamps are not themselves a clock exclusion and remain subject to the separate repair audit.

{json.dumps(pointwise_provenance, indent=2)}

The pointwise supplier must match records by the validated key and compare complete paired timestamp sequences or document a valid point-matching rule. Equal sequence lengths alone are insufficient. If pointwise evidence is unavailable, canonical fields remain missing and status remains unresolved, regardless of favorable endpoint agreement.

## Internal-weather check

There are {summary['internal_weather_numeric_temperature_records']:,} running records with numeric internal temperature and {summary['internal_weather_numeric_humidity_records']:,} with numeric internal humidity. The local-hour table includes their unconverted summaries only when at least {MIN_PUBLIC_WEATHER_CELL} observations contribute. No weather type code is interpreted as temperature. Unknown units and weather-assignment times prevent these data from independently certifying either clock. Comparison with independent reanalysis belongs to the later authorized pilot after clock resolution.

## Interpretation and sources

Resolved status means an explicit source UTC anchor has been reconciled with the eligible sensor sequence. It does not claim independent device calibration or proof that every source UTC label is physically exact. Eligible-subset exclusions and source-reconstruction flags must persist into every weather/history join. A full source-file correction is not asserted.

The [author's FitRec split code](https://github.com/nijianmo/fit-rec/blob/master/FitRec/data_split.py) uses `time.localtime()` when converting already-numeric timestamps. The public repository does not contain the original ISO-to-epoch conversion; this use is a clue, not proof of causation. [Python documentation](https://docs.python.org/3/library/time.html#time.mktime) distinguishes local-time `mktime()` from UTC conversion. The metadata `Z` indicator explicitly designates UTC under [RFC 3339](https://www.rfc-editor.org/rfc/rfc3339#section-5.6).

The active Python environment supplies timezonefinder. Versions: {json.dumps(versions, sort_keys=True)}. Source: [timezonefinder package](https://pypi.org/project/timezonefinder/9.0.0/) and its separately versioned timezone boundary dataset.

Reproduce using `python -B src/python/stage1b_clock.py --pointwise {args.pointwise}`. Adding `--require-pointwise` returns a nonzero exit when no eligible subset can be established. This task estimates no exposure-outcome model and does not open confirmation.
'''
    write_text("docs/CLOCK_RESOLUTION.md", doc)
    print(json.dumps({"status": status, "endpoint_eligible": int(frame.endpoint_eligible.sum()), "pointwise_checked": summary["pointwise_checked_records"], "clock_eligible": eligible, "private_output": PRIVATE_PATH}))
    return 2 if args.require_pointwise and status == "CANONICAL_CLOCK_UNRESOLVED" else 0


if __name__ == "__main__":
    raise SystemExit(main())
