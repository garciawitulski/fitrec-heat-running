#!/usr/bin/env python3
"""Write the two inputs of the clock-change models (record_level/R/01_models.R, part clock) (maintainer only).

clock_zones    one row per run of the session file: `session_id` and `gps_iana_zone`, the IANA time zone at the median GPS
               position of the run, taken from the clock audit of the project (the zone used to convert UTC start times to
               local time). Runs are matched to the audit by runner, local date and start time (within one minute).
clock_changes  one row per switch to or from daylight saving time in each zone of the runs between October 2005 and March
               2017: `gps_iana_zone`, `change` (the first local date with the new offset at noon) and `forward` (1 for the
               switch to summer time). A switch is a day on which the offset from UTC at local noon differs by 60 minutes from
               that of the previous day.
Both files are written as Parquet (R) and Stata 118 files. clock_zones derives from the licensed FitRec records and is not
distributed; clock_changes holds only the public time-zone rules.

Usage: python maintainer/export_clock_zones.py <project_dir> <out_dir>
  <project_dir>  directory with data/interim/stage1b_clock_sessions.parquet (the clock audit)
  <out_dir>      directory with sessions.parquet and _runner_codes.parquet written by export_record_level.py
"""
import sys
from datetime import date, datetime, timedelta
from pathlib import Path
from zoneinfo import ZoneInfo

import pandas as pd


def main(project, out):
    project, out = Path(project), Path(out)
    codes = pd.read_parquet(out / "_runner_codes.parquet")
    audit = pd.read_parquet(project / "data/interim/stage1b_clock_sessions.parquet",
                            columns=["user_hash", "canonical_start_utc", "gps_iana_zone"]).dropna()
    audit = audit.merge(codes, on="user_hash")
    if audit.canonical_start_utc.dtype == object:
        audit["utc"] = pd.to_datetime(audit.canonical_start_utc, utc=True, errors="coerce")
    else:
        audit["utc"] = pd.to_datetime(audit.canonical_start_utc, unit="s", utc=True, errors="coerce")
    audit = audit.dropna(subset=["utc"])
    parts = []
    for zone, grp in audit.groupby("gps_iana_zone"):
        local = grp.utc.dt.tz_convert(zone)
        parts.append(pd.DataFrame({"runner_id": grp.runner_id.values, "gps_iana_zone": zone,
                                   "local_date": local.dt.strftime("%Y-%m-%d").values,
                                   "start_min": (local.dt.hour * 60 + local.dt.minute + local.dt.second / 60).values}))
    zones = pd.concat(parts, ignore_index=True)
    sessions = pd.read_parquet(out / "sessions.parquet", columns=["session_id", "runner_id", "local_date", "start_minutes_local"])
    m = sessions.merge(zones, on=["runner_id", "local_date"])
    m["distance"] = (m.start_min - m.start_minutes_local).abs()
    m = m.loc[m.distance < 1].sort_values("distance").drop_duplicates("session_id")
    print("runs matched to a time zone:", len(m), "of", len(sessions))
    zone_file = m[["session_id", "gps_iana_zone"]].sort_values("session_id").reset_index(drop=True)
    rows = []
    for zone in sorted(zone_file.gps_iana_zone.unique()):
        tz = ZoneInfo(zone)
        day, prev = date(2005, 10, 1), None
        while day <= date(2017, 3, 31):
            offset = datetime(day.year, day.month, day.day, 12, 0, tzinfo=tz).utcoffset().total_seconds() / 60
            if prev is not None and abs(offset - prev) == 60:
                rows.append((zone, day.isoformat(), int(offset > prev)))
            prev, day = offset, day + timedelta(days=1)
    changes = pd.DataFrame(rows, columns=["gps_iana_zone", "change", "forward"])
    print("time zones:", zone_file.gps_iana_zone.nunique(), "| switches:", len(changes))
    for name, frame in (("clock_zones", zone_file), ("clock_changes", changes)):
        frame.to_parquet(out / f"{name}.parquet", index=False)
        frame.to_stata(out / f"{name}.dta", write_index=False, version=118)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
