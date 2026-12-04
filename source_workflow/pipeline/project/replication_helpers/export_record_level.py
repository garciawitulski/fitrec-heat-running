#!/usr/bin/env python3
"""Write the record-level analysis files of this replication package (maintainer only).

The files are built from the project's linked FitRec and ERA5-Land frames with the same functions that produced the paper
(ladder_econ.py and the registered engine it imports, in the private analysis code of the project), so that the R and
Stata scripts in record_level/ use exactly the regressors of the paper: the registered season and calendar-year terms,
local day-of-week, the daily weather at the session cell or the usual cell, and the outcomes.

Each file is written as Parquet (read by the R scripts) and as Stata .dta (read by the Stata scripts):
  sessions        one row per recorded run with heart-rate data (106,600 runs by 820 runners)
  runner_days     one row per runner-day of follow-up at the usual cell, with the daily maxima and precipitation of
                  days t-7 to t+3 for the distributed-lag models
  runner_weeks    one row per complete Monday-to-Sunday runner-week, with days in each 5 degree C bin
  recorded_runs   one row per recorded run of the panel runners (with or without heart rate), for the selection check
The files contain record-level information derived from licensed FitRec data and are not distributed.

Usage (one file per call to limit memory use; FITREC_HEAT_PAPER_CODE is the directory that holds ladder_econ.py):
  FITREC_HEAT_PAPER_CODE=<dir> python -B maintainer/export_record_level.py <out_dir> sessions|runner_days|runner_weeks|recorded_runs
"""
import gc
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
sys.path.insert(0, os.environ["FITREC_HEAT_PAPER_CODE"])
import ladder_econ as le  # noqa: E402

le.EXPOSURE = "bins"
r4, mc, eb, cm = le.r4, le.mc, le.eb, le.cm
SPORTS = list(le.SPORTS)


def temporal(frame, weekday=True):
    """Registered season terms, calendar year and local weekday, as used by ladder_econ.design."""
    t = mc.REGISTERED_TEMPORAL(frame, le.CONFIG)
    years = [c for c in t.columns if c.startswith("year_")]
    labels = np.array([int(c[5:]) for c in years])
    yd = t[years].to_numpy(float)
    base = min(labels) - 1
    year = np.where(yd.sum(axis=1) > 0, labels[np.argmax(yd, axis=1)], base)
    out = pd.DataFrame({"year": year.astype(int)})
    if weekday:
        dd = eb.dow_controls(frame).to_numpy(float)
        out["dow"] = np.where(dd.sum(axis=1) > 0, np.argmax(dd, axis=1) + 1, 0).astype(int)
    for c in ("season_sin1", "season_cos1", "season_sin2", "season_cos2"):
        out[c] = t[c].to_numpy(float)
    return out


BINARY = ("start_before_09", "start_after_19", "run", "run_any_recorded", "has_hr_record") + tuple(f"sport_{x}" for x in SPORTS)


def runner_codes(out, hashes=None, extend=None):
    """Integer runner identifiers in the sorted order of the private hashes (the hashes are not exported): 1..820 for the
    runners of the session file, then new codes for any runner of another file without sessions there."""
    path = out / "_runner_codes.parquet"
    if hashes is not None:
        codes = pd.DataFrame({"user_hash": sorted(set(hashes))})
        codes["runner_id"] = np.arange(1, len(codes) + 1, dtype=np.int32)
        out.mkdir(parents=True, exist_ok=True)
        codes.to_parquet(path, index=False)
    codes = pd.read_parquet(path)
    if extend is not None:
        new = sorted(set(extend) - set(codes.user_hash))
        if new:
            add = pd.DataFrame({"user_hash": new, "runner_id": np.arange(len(codes) + 1, len(codes) + 1 + len(new), dtype=np.int32)})
            codes = pd.concat([codes, add], ignore_index=True)
            codes.to_parquet(path, index=False)
            print("runners without sessions in the session file:", len(new))
    return dict(codes.itertuples(index=False, name=None))


def write(frame, out, name):
    out.mkdir(parents=True, exist_ok=True)
    for c in frame.columns:
        if c in BINARY:
            v = frame[c].to_numpy(float)
            if np.isfinite(v).all() and np.isin(v, (0.0, 1.0)).all():
                frame[c] = v.astype(np.int8)
    frame.to_parquet(out / f"{name}.parquet", index=False)
    stata = frame.copy()
    for c in stata.columns:
        if stata[c].dtype == bool:
            stata[c] = stata[c].astype(np.int8)
    stata.to_stata(out / f"{name}.dta", write_index=False, version=118)
    print(name, frame.shape, "runners", frame.runner_id.nunique())


def sessions(out):
    _, main, hour_cols, reference_hour = le.session_frame()
    extra = pd.read_parquet(le.R4 / "private/main_extra.parquet",
                            columns=["session_hash", "sunrise_local_min", "sunset_local_min", "at_usual_cell"])
    main = main.merge(extra, on="session_hash", how="left", validate="one_to_one")
    t = temporal(main)
    hours = main[hour_cols].to_numpy(float)
    labels = np.array([int(c[-2:]) for c in hour_cols])
    start_hour = np.where(hours.sum(axis=1) > 0, labels[np.argmax(hours, axis=1)], reference_hour)
    codes = runner_codes(out, main.user_hash)
    f = pd.DataFrame({
        "session_id": np.arange(1, len(main) + 1, dtype=np.int32), "runner_id": main.user_hash.map(codes).astype(np.int32),
        "local_date": pd.to_datetime(main.local_date).dt.strftime("%Y-%m-%d"), "year_month": main.year_month_local.astype(str),
        "cell_10km": main.cell_10km.astype(str), "at_usual_cell": main.at_usual_cell.fillna(False).astype(np.int8),
        "start_hour": start_hour.astype(int), "weekend": main.weekend.astype(np.int8)})
    f = pd.concat([f, t], axis=1)
    for c in ("day_max_c", "a3_precip_mm", "a3_wind_ms", "a3_rad_mj", "day_max_dew_c", "geo_mean_y",
              "start_minutes_local", "start_before_09", "start_after_19", "session_day_percentile",
              "gps_speed_median_m_s", "log_duration", "log_distance", "gap_c", "duration_minutes", "gps_distance_km"):
        f[c] = main[c].to_numpy(float)
    f["sunrise_h"] = main.sunrise_local_min.to_numpy(float) / 60.0
    f["sunset_h"] = main.sunset_local_min.to_numpy(float) / 60.0
    write(f, out, "sessions")


def runner_days(out):
    sessions_frame, _ = r4.load_main()
    local = set(r4.local_runners(sessions_frame))
    del sessions_frame
    gc.collect()
    panel = le.panel_frame(with_series=True)
    outcomes = le.read_private("panel_outcomes.parquet")
    daylight = pd.read_parquet(le.R4 / "private/panel_extra.parquet")
    for frame in (outcomes, daylight):
        if not ((frame.user_hash.to_numpy() == panel.user_hash.to_numpy()).all()
                and (frame.date_key.to_numpy() == panel.date_key.to_numpy()).all()):
            raise RuntimeError("Panel rows out of order")
    t = temporal(panel)
    codes = runner_codes(out, extend=panel.user_hash)
    f = pd.DataFrame({"runner_id": panel.user_hash.map(codes).astype(np.int32), "date_key": panel.date_key.astype(str),
                      "year_month": panel.year_month_local.astype(str),
                      "usual_runner": panel.user_hash.isin(local).astype(np.int8)})
    f = pd.concat([f, t], axis=1)
    f["weekend"] = (f.dow >= 5).astype(np.int8) if "weekend" not in panel else panel.weekend.astype(np.int8).to_numpy()
    for c in ["day_max_c"] + list(r4.DLNM_NAMES) + ["a3_precip_mm", "a3_wind_ms", "a3_rad_mj", "day_max_dew_c"]:
        if c in panel:
            f[c] = panel[c].to_numpy(float)
    day = r4.as_day(panel.local_date)
    series = pd.Series(panel.a3_precip_mm.to_numpy(float), index=pd.MultiIndex.from_arrays([panel.user_hash.to_numpy(), day]))
    for k in range(-3, 8):
        name = f"precip_lag{k}" if k >= 0 else f"precip_lead{-k}"
        f[name] = series.reindex(pd.MultiIndex.from_arrays([panel.user_hash.to_numpy(), day - np.timedelta64(k, "D")])).to_numpy(float)
    f["sunrise_h"] = daylight.sunrise_local_min.to_numpy(float) / 60.0
    f["sunset_h"] = daylight.sunset_local_min.to_numpy(float) / 60.0
    f["run"] = panel.run.to_numpy(float)
    f["run_any_recorded"] = outcomes.run_any_recorded.to_numpy(float)
    for s in SPORTS:
        f[f"sport_{s}"] = outcomes[f"sport_{s}"].to_numpy(float)
    write(f, out, "runner_days")


def runner_weeks(out):
    sessions_frame, _ = r4.load_main()
    local = set(r4.local_runners(sessions_frame))
    del sessions_frame
    weeks = le.read_private("weeks.parquet")
    weeks = le.weekly_bin_counts(weeks)
    t = temporal(weeks, weekday=False)
    thursday = pd.to_datetime(weeks.canonical_start_utc, unit="s", utc=True)
    codes = runner_codes(out, extend=weeks.user_hash)
    f = pd.DataFrame({"runner_id": weeks.user_hash.map(codes).astype(np.int32), "week": weeks.week.astype(str),
                      "year_month": thursday.dt.strftime("%Y-%m"), "usual_runner": weeks.user_hash.isin(local).astype(np.int8)})
    f = pd.concat([f, t], axis=1)
    for c in ([f"wbin_{k}" for k in le.BIN_KEYS if k != le.BIN_REF] + ["a3_precip_mm", "a3_wind_ms", "a3_rad_mj",
              "days_a3_precip_mm", "days_a3_wind_ms", "days_a3_rad_mj", "minutes", "km", "runs", "any_workouts"]):
        f[c] = weeks[c].to_numpy(float)
    write(f, out, "runner_weeks")


def recorded_runs(out):
    sessions_frame, _ = r4.load_main()
    panel = le.panel_frame()
    _, zone = r4.runner_zone(sessions_frame)
    meta = pd.read_parquet(le.PROJECT / "data/interim/stage1b_metadata_history.parquet",
                           columns=["session_hash", "user_hash", "start_utc", "has_hr_record", "eligible_recorded_running_history"])
    runs = meta.loc[meta.eligible_recorded_running_history.astype(bool) & meta.user_hash.isin(set(panel.user_hash))].reset_index(drop=True)
    runs["date_key"] = mc.local_dates(runs, zone)
    runs = runs[["session_hash", "user_hash", "date_key", "has_hr_record"]].merge(panel, on=["user_hash", "date_key"], how="inner",
                                                                                  validate="many_to_one")
    t = temporal(runs)
    codes = runner_codes(out, extend=runs.user_hash)
    f = pd.DataFrame({"run_id": np.arange(1, len(runs) + 1, dtype=np.int32), "runner_id": runs.user_hash.map(codes).astype(np.int32),
                      "date_key": runs.date_key.astype(str)})
    f = pd.concat([f, t], axis=1)
    f["day_max_c"] = runs.day_max_c.to_numpy(float)
    f["a3_precip_mm"] = runs.a3_precip_mm.to_numpy(float)
    f["has_hr_record"] = runs.has_hr_record.astype(float).to_numpy()
    write(f, out, "recorded_runs")


if __name__ == "__main__":
    target, which = Path(sys.argv[1]), sys.argv[2]
    {"sessions": sessions, "runner_days": runner_days, "runner_weeks": runner_weeks, "recorded_runs": recorded_runs}[which](target)
