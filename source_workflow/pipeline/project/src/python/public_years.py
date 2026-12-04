"""Runner-gated calendar-year tables for the Stage 1A source audits (approved >=10-runner rule).

Years are temporal categories. Consecutive years at either end that pool fewer than
10 distinct runners are merged into '<=YYYY' / '>=YYYY' tails; implausible years
(before 1990 or after the audit year) form one 'implausible' bucket; any remaining
cell below 10 runners is suppressed. Record totals are preserved.
`python -B src/python/public_years.py` rewrites the three public year tables from
the private per-session audits without re-reading the raw source files.
"""
from __future__ import annotations

import json
import sys
sys.dont_write_bytecode = True

from project_io import install_write_guard, output_path, write_json
from public_privacy import MIN_PUBLIC_RUNNERS, SUPPRESSED_RUNNERS

PLAUSIBLE = (1990, 2026)


def pooled_year_counts(records_by_year, runners_by_year):
    """{year: records}, {year: set(runners)} -> ordered public {label: records or suppressed}."""
    years = sorted(int(y) for y in records_by_year)
    plausible = [y for y in years if PLAUSIBLE[0] <= y <= PLAUSIBLE[1]]
    buckets = []  # (label, records, runners)
    implausible = [y for y in years if y not in plausible]
    if implausible:
        buckets.append(("implausible_year", sum(records_by_year[y] for y in implausible),
                        set().union(*(runners_by_year[y] for y in implausible))))
    low, high = 0, len(plausible)
    # Merge small years into each tail until the tail pools >= 10 runners; large edge years keep their label.
    tail = set()
    while low < high and (len(tail) < MIN_PUBLIC_RUNNERS if tail else len(runners_by_year[plausible[low]]) < MIN_PUBLIC_RUNNERS):
        tail |= runners_by_year[plausible[low]]
        low += 1
    lower = (f"<={plausible[low - 1]}", sum(records_by_year[y] for y in plausible[:low]), tail) if low else None
    tail = set()
    while high > low and (len(tail) < MIN_PUBLIC_RUNNERS if tail else len(runners_by_year[plausible[high - 1]]) < MIN_PUBLIC_RUNNERS):
        tail |= runners_by_year[plausible[high - 1]]
        high -= 1
    upper = (f">={plausible[high]}", sum(records_by_year[y] for y in plausible[high:]), tail) if high < len(plausible) else None
    middle = [(str(y), records_by_year[y], runners_by_year[y]) for y in plausible[low:high]]
    ordered = ([lower] if lower else []) + middle + ([upper] if upper else []) + buckets
    public = {label: (records if len(runners) >= MIN_PUBLIC_RUNNERS else SUPPRESSED_RUNNERS) for label, records, runners in ordered}
    small = [label for label, _, runners in ordered if 0 < len(runners) < MIN_PUBLIC_RUNNERS]
    if len(small) == 1:
        # Complementary suppression: the smallest other cell, so the total cannot reveal the hidden one.
        others = sorted((records, label) for label, records, runners in ordered if label not in small and records)
        if others:
            public[others[0][1]] = SUPPRESSED_RUNNERS
    return public


def year_sets(frame, year_column):
    records = frame.groupby(year_column).size().to_dict()
    runners = frame.groupby(year_column).user_hash.agg(set).to_dict()
    return {int(k): int(v) for k, v in records.items()}, {int(k): v for k, v in runners.items()}


def refresh():
    import pandas as pd
    hr = pd.read_parquet(output_path("data/interim/hr_session_audit.parquet"), columns=["user_hash", "start_year"]).dropna()
    meta = pd.read_parquet(output_path("data/interim/metadata_sessions.parquet"), columns=["user_hash", "timestamp_first_year"]).dropna()
    hr_records, hr_runners = year_sets(hr, "start_year")
    meta_records, meta_runners = year_sets(meta, "timestamp_first_year")
    changes = {}
    for path, key, records, runners in (("outputs/audit/hr_audit_summary.json", "calendar_year_records", hr_records, hr_runners),
                                        ("outputs/audit/metadata_audit_summary.json", "first_timestamp_year_counts", meta_records, meta_runners),
                                        ("data/metadata/metadata_observed_dictionary.json", "first_timestamp_year_counts", meta_records, meta_runners)):
        document = json.loads(output_path(path).read_text(encoding="utf-8"))
        published = document[key]
        if any(not str(v).startswith("SUPPRESSED") and not k.startswith(("<", ">", "implausible")) and int(v) != records.get(int(k))
               for k, v in published.items()):
            raise ValueError("Private year counts differ from the published audit")
        document[key] = pooled_year_counts(records, runners)
        document[key + "_public_rule"] = "Years pooled or suppressed so every published cell has at least 10 distinct runners"
        write_json(path, document)
        changes[path] = len(document[key])
    return changes


if __name__ == "__main__":
    install_write_guard()
    print(json.dumps(refresh()))
