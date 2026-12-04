"""Audit original FitRec metadata without modifying or silently cleaning records.

Public outputs contain only schema and aggregate diagnostics. The private table
contains pseudonymous keys and original numeric metadata; URLs and raw IDs are
never persisted. Numeric units are deliberately left unresolved. Date conversion
accepts only explicit timezone offsets and does not use the host local timezone.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timedelta, timezone
import gzip
import json
import math
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True

from empirical_common import parse_record, pseudonym, write_parquet
from project_io import PROJECT, install_write_guard, output_path, write_json
from public_years import pooled_year_counts


EXPECTED_TOP_LEVEL = {
    "userId", "hydration", "sport", "ascent", "descent", "calories",
    "duration", "id", "timestamp", "distance", "url", "weather", "gender",
}
NUMERIC_FIELDS = ("hydration", "ascent", "descent", "calories", "duration", "distance")
SPECIAL_NUMBERS = {-9999, -999, -99, -9, 7, 8, 9, 77, 88, 99, 999, 9999}
UTC_EPOCH = datetime(1970, 1, 1, tzinfo=timezone.utc)
SPECIAL_TEXT = {"dk", "ref", "na", "n/a", "unknown", "not asked", "refused", "don't know"}


def finite_number(value):
    return isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value)


def quantiles(values):
    if not values:
        return None
    ordered = sorted(values)
    result = {}
    for label, probability in (("min", 0), ("p01", .01), ("p25", .25), ("median", .5), ("p75", .75), ("p99", .99), ("max", 1)):
        position = (len(ordered) - 1) * probability
        low, high = math.floor(position), math.ceil(position)
        result[label] = ordered[low] + (ordered[high] - ordered[low]) * (position - low)
    return result


def scalar_type(value):
    return type(value).__name__


class FieldAudit:
    """Type and missingness audit; never infer a missing-value recode."""

    def __init__(self):
        self.present = 0
        self.types = Counter()
        self.null = 0
        self.empty_string = 0
        self.empty_list = 0
        self.empty_dict = 0
        self.array_lengths = Counter()
        self.element_types = Counter()
        self.special = Counter()

    def add(self, value, permit_special_values=False):
        self.present += 1
        self.types[scalar_type(value)] += 1
        if value is None:
            self.null += 1
        elif isinstance(value, str):
            self.empty_string += int(value == "")
            if permit_special_values and value.strip().lower() in SPECIAL_TEXT:
                self.special[value.strip().lower()] += 1
        elif isinstance(value, list):
            self.empty_list += int(not value)
            self.array_lengths[len(value)] += 1
            self.element_types.update(scalar_type(item) for item in value)
        elif isinstance(value, dict):
            self.empty_dict += int(not value)
        elif permit_special_values and finite_number(value) and value in SPECIAL_NUMBERS:
            self.special[str(value)] += 1

    def summary(self, total):
        return {
            "present_records": self.present,
            "absent_records": total - self.present,
            "types": dict(self.types),
            "explicit_null_records": self.null,
            "empty_string_records": self.empty_string,
            "empty_list_records": self.empty_list,
            "empty_dict_records": self.empty_dict,
            "array_lengths": dict(sorted(self.array_lengths.items())),
            "array_element_types": dict(self.element_types),
            "candidate_special_values_NOT_RECODED": dict(self.special),
            "special_code_meaning": "UNRESOLVED; numeric appearance is not evidence of missingness",
        }


def parse_timestamp(value):
    """Return UTC epoch seconds only for ISO timestamps with explicit timezone."""
    if not isinstance(value, str):
        return None, "non_string"
    try:
        parsed = datetime.fromisoformat(value.replace("Z", "+00:00"))
        if parsed.tzinfo is None:
            return None, "no_timezone"
        return (parsed.astimezone(timezone.utc) - UTC_EPOCH).total_seconds(), None
    except (ValueError, OverflowError, OSError):
        return None, "parse_failure"


def inspect_timestamps(value):
    result = {
        "timestamp_n": len(value) if isinstance(value, list) else None,
        "start_utc": None, "last_utc": None, "time_span_seconds": None,
        "timestamp_parse_failures": 0, "timestamp_decreases": 0,
        "timestamp_adjacent_duplicates": 0, "timestamp_valid_n": 0,
    }
    errors = Counter()
    if not isinstance(value, list):
        errors["not_list"] += 1
        return result, errors
    if not value:
        errors["empty_list"] += 1
        return result, errors
    previous = None
    for index, item in enumerate(value):
        current, error = parse_timestamp(item)
        if error:
            errors[error] += 1
            result["timestamp_parse_failures"] += 1
            previous = None
            continue
        result["timestamp_valid_n"] += 1
        if index == 0:
            result["start_utc"] = current
        if index == len(value) - 1:
            result["last_utc"] = current
        if previous is not None:
            result["timestamp_decreases"] += int(current < previous)
            result["timestamp_adjacent_duplicates"] += int(current == previous)
        previous = current
    if result["start_utc"] is not None and result["last_utc"] is not None:
        result["time_span_seconds"] = result["last_utc"] - result["start_utc"]
    return result, errors


def iter_metadata_lines(source, stream_state):
    """Classify exceptions as stream failures only around the actual read."""
    with gzip.open(source, "rt", encoding="utf-8") as stream:
        line_number = 0
        while True:
            try:
                line = stream.readline()
            except (EOFError, OSError, UnicodeError) as error:
                stream_state["error"] = type(error).__name__
                return
            if not line:
                stream_state["complete"] = True
                return
            line_number += 1
            yield line_number, line


def audit_metadata(source: Path, *, limit=None, aggregate_only=False):
    fields = defaultdict(FieldAudit)
    weather_fields = defaultdict(FieldAudit)
    numeric = defaultdict(list)
    numeric_nonfinite = Counter()
    numeric_negative = Counter()
    numeric_zero = Counter()
    sports, genders, years, weather_types = Counter(), Counter(), Counter(), Counter()
    year_users = defaultdict(set)  # distinct runners per year, for the >=10-runner public rule
    timestamp_errors, timestamp_sessions = Counter(), Counter()
    array_lengths = Counter()
    raw_ids = Counter()
    raw_users = set()
    id_users = defaultdict(set)
    key_failures = Counter()
    parse_errors = Counter()
    private_rows = []
    duration_ratios = []
    duration_agreement = Counter()
    invalid_record_lines = []
    n_read = n_valid = weather_dict_records = 0
    limit_reached = False
    gzip_complete = False
    stream_error = None
    stream_state = {"complete": False, "error": None}
    audit_calendar_year = datetime.now(timezone.utc).year
    for line_number, line in iter_metadata_lines(source, stream_state):
        if limit is not None and n_read >= limit:
            limit_reached = True
            break
        n_read += 1
        try:
            record = parse_record(line)
            if not isinstance(record, dict):
                raise TypeError("record is not a mapping")
        except Exception as error:
            parse_errors[type(error).__name__] += 1
            if len(invalid_record_lines) < 20:
                invalid_record_lines.append(line_number)
            continue
        n_valid += 1
        for name, value in record.items():
            safe_special = name in NUMERIC_FIELDS or name in {"sport", "gender"}
            fields[str(name)].add(value, safe_special)
        sport = record.get("sport")
        gender = record.get("gender")
        if isinstance(sport, str):
            sports[sport] += 1
        if isinstance(gender, str):
            genders[gender] += 1
        sid, uid = record.get("id"), record.get("userId")
        valid_sid = isinstance(sid, int) and not isinstance(sid, bool)
        valid_uid = isinstance(uid, int) and not isinstance(uid, bool)
        if valid_sid:
            raw_ids[sid] += 1
        else:
            key_failures["id_not_integer_or_absent"] += 1
        if valid_uid:
            raw_users.add(uid)
        else:
            key_failures["userId_not_integer_or_absent"] += 1
        if valid_sid and valid_uid:
            id_users[sid].add(uid)
        timing, errors = inspect_timestamps(record.get("timestamp"))
        timestamp_errors.update(errors)
        if timing["timestamp_n"] is not None:
            array_lengths[timing["timestamp_n"]] += 1
        for name in ("timestamp_parse_failures", "timestamp_decreases", "timestamp_adjacent_duplicates"):
            timestamp_sessions[name] += int(timing[name] > 0)
        timing["timestamp_first_year"] = None
        timing["timestamp_first_year_before_1900"] = False
        timing["timestamp_first_year_after_audit_year"] = False
        if timing["start_utc"] is not None:
            try:
                # Python datetime arithmetic avoids Windows CRT calendar limits.
                first_year = (UTC_EPOCH + timedelta(seconds=timing["start_utc"])).year
                timing["timestamp_first_year"] = first_year
                timing["timestamp_first_year_before_1900"] = first_year < 1900
                timing["timestamp_first_year_after_audit_year"] = first_year > audit_calendar_year
                years[first_year] += 1
                year_users[first_year].add(uid if valid_uid else None)
                timestamp_sessions["first_year_before_1900"] += int(first_year < 1900)
                timestamp_sessions["first_year_after_audit_year"] += int(first_year > audit_calendar_year)
            except (ValueError, OverflowError):
                timestamp_sessions["first_timestamp_calendar_conversion_failure"] += 1
        for name in NUMERIC_FIELDS:
            value = record.get(name)
            if finite_number(value):
                numeric[name].append(value)
                numeric_negative[name] += int(value < 0)
                numeric_zero[name] += int(value == 0)
            elif isinstance(value, (int, float)) and not isinstance(value, bool):
                numeric_nonfinite[name] += 1
        duration, span = record.get("duration"), timing["time_span_seconds"]
        if finite_number(duration) and duration > 0 and span is not None and span > 0:
            duration_ratios.append(span / duration)
            for label, factor in (("duration_if_seconds", 1), ("duration_if_minutes", 60), ("duration_if_hours", 3600)):
                duration_agreement[label + "_within_1_percent"] += int(abs(duration * factor - span) / span <= .01)
        weather = record.get("weather")
        if isinstance(weather, dict):
            weather_dict_records += 1
            for name, value in weather.items():
                weather_fields[str(name)].add(value, True)
            weather_type = weather.get("type")
            if isinstance(weather_type, (str, int, float, bool)):
                weather_types[str(weather_type)] += 1
        if not aggregate_only:
            row = {
                "session_hash": pseudonym(sid, "session") if valid_sid else None,
                "user_hash": pseudonym(uid, "user") if valid_uid else None,
                "source_line_number": line_number,
                "session_key_occurrence": raw_ids[sid] if valid_sid else None,
                "sport": sport if isinstance(sport, str) else None,
                "gender": gender if isinstance(gender, str) else None,
                **timing,
            }
            # Original numeric values remain on their source scale; invalid
            # types are audited and have an explicit per-field type column.
            for name in NUMERIC_FIELDS:
                value = record.get(name)
                row[name + "_raw"] = value if finite_number(value) else None
                row[name + "_raw_type"] = scalar_type(value) if name in record else "absent"
            # Preserve weather scalars/structure without inventing a unit or
            # flattening heterogeneous later records into guessed columns.
            row["weather_raw_json"] = json.dumps(weather, ensure_ascii=True, allow_nan=False) if isinstance(weather, dict) else None
            row["weather_raw_type"] = scalar_type(weather) if "weather" in record else "absent"
            private_rows.append(row)
    gzip_complete = stream_state["complete"]
    stream_error = stream_state["error"]
    all_weather_names = sorted(weather_fields)
    complete = gzip_complete and not parse_errors and stream_error is None
    summary = {
        "audit": "original_metadata_schema_and_measurement",
        "source_file": source.name,
        "source_compressed_bytes": source.stat().st_size,
        "scan_complete": complete,
        "scope": "full" if gzip_complete else "bounded_or_incomplete",
        "requested_limit": limit,
        "limit_reached": limit_reached,
        "read_lines": n_read,
        "parsed_records": n_valid,
        "parse_error_counts": dict(parse_errors),
        "first_invalid_line_numbers": invalid_record_lines,
        "gzip_stream_error_type": stream_error,
        "source_row_exclusions": "None; unparseable lines counted, all parsed records retained in private output if requested",
        "distinct_session_ids": len(raw_ids),
        "distinct_user_ids": len(raw_users),
        "duplicate_session_ids": sum(count > 1 for count in raw_ids.values()),
        "duplicate_session_rows_beyond_first": sum(count - 1 for count in raw_ids.values()),
        "session_ids_with_multiple_users": sum(len(users) > 1 for users in id_users.values()),
        "invalid_key_counts": dict(key_failures),
        "schema": {key: audit.summary(n_valid) for key, audit in sorted(fields.items())},
        "new_fields_vs_first_1000_record_schema": sorted(set(fields) - EXPECTED_TOP_LEVEL),
        "expected_prefix_fields_absent_entirely": sorted(EXPECTED_TOP_LEVEL - set(fields)),
        "sport_counts": dict(sports),
        "gender_counts": dict(genders),
        "first_timestamp_year_counts": pooled_year_counts(dict(years), year_users),
        "timestamp_list_length_counts": dict(sorted(array_lengths.items())),
        "timestamp_error_value_counts": dict(timestamp_errors),
        "timestamp_affected_record_counts": dict(timestamp_sessions),
        "calendar_flag_audit_year": audit_calendar_year,
        "calendar_flag_interpretation": "Years before1900 or after audit year are flagged, not dropped. Flags distinguish syntactically valid but implausible dates from parse failure.",
        "weather_dict_records": weather_dict_records,
        "weather_schema": {key: audit.summary(weather_dict_records) for key, audit in sorted(weather_fields.items())},
        "weather_type_code_counts_UNRESOLVED": dict(weather_types),
        "weather_names_containing_temperature_or_humidity": [name for name in all_weather_names if any(token in name.lower() for token in ("temp", "humid"))],
        "numeric_metadata_source_scale_profiles": {
            name: {"n_finite": len(numeric[name]), "n_negative": numeric_negative[name], "n_zero": numeric_zero[name], "n_nonfinite": numeric_nonfinite[name], "quantiles": quantiles(numeric[name]), "unit": "UNRESOLVED for this metadata field; no conversion performed"}
            for name in NUMERIC_FIELDS
        },
        "span_seconds_divided_by_duration_raw": {"n_comparable": len(duration_ratios), "quantiles": quantiles(duration_ratios), "candidate_unit_agreement": dict(duration_agreement), "interpretation": "Diagnostic only. Agreement does not verify source units or whether duration excludes pauses."},
        "codebook_status": "Partial official documentation only. Missing-code meanings, sport universe, metadata duration/distance/weather units and structural missingness remain UNRESOLVED.",
        "recoding_performed": False,
        "private_output_rows": len(private_rows) if not aggregate_only else None,
    }
    return summary, private_rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", default="data/raw/endomondoMeta.json.gz")
    parser.add_argument("--output-private", default="data/interim/metadata_sessions.parquet")
    parser.add_argument("--summary", default="outputs/audit/metadata_audit_summary.json")
    parser.add_argument("--aggregate-only", action="store_true", help="No file writes or secret needed; JSON aggregates to stdout")
    parser.add_argument("--limit", type=int, help="Bounded prefix only; implies --aggregate-only")
    args = parser.parse_args(argv)
    if args.limit is not None and args.limit <= 0:
        parser.error("--limit must be positive")
    aggregate_only = args.aggregate_only or args.limit is not None
    if not aggregate_only and not os.environ.get("FITREC_HASH_SECRET"):
        parser.error("FITREC_HASH_SECRET is required for private output")
    source = output_path(args.source)
    if source.name.endswith(".part") and args.limit is None:
        parser.error("A partial download can only be inspected with an explicit --limit")
    if not source.is_file():
        parser.error("Source file is unavailable")
    install_write_guard()
    summary, rows = audit_metadata(source, limit=args.limit, aggregate_only=aggregate_only)
    if aggregate_only:
        print(json.dumps(summary, ensure_ascii=True, allow_nan=False, indent=2))
    else:
        if not summary["scan_complete"]:
            summary["private_output_written"] = False
            write_json(args.summary, summary)
            print(json.dumps({"status": "INCOMPLETE", "summary": args.summary, "parsed_records": summary["parsed_records"]}))
            return 2
        write_parquet(args.output_private, rows)
        summary["private_output_written"] = True
        write_json(args.summary, summary)
        print(json.dumps({"status": "COMPLETE", "summary": args.summary, "private_output": args.output_private, "parsed_records": summary["parsed_records"]}))
    return 0 if summary["scan_complete"] or args.limit is not None else 2


if __name__ == "__main__":
    raise SystemExit(main())
