"""Day-level heat exposure, session outcomes and the runner-day participation panel.

Run from the project root after the Stage 1C linkage. Reads the private ERA5-Land and ERA5
hourly series already downloaded (no new requests), the session-level exposures, the clock
and audit tables, and writes:
  private/sessions.parquet      one row per session of the behavioural cohort
  private/runner_days.parquet   one row per runner-day of the participation panel
  outputs/derivation_summary.json  exposure distributions and counts only (no outcome-exposure
                                   cross-tabulation, which is reserved for the registered models)

The day's exposure is the maximum of the hourly 2 m air temperature over the local calendar day
of the session (00:00-23:59 in the GPS IANA zone) at the session's assigned cell; it is missing
when any hour of that day is missing. No value is imputed.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402
from project_io import output_path  # noqa: E402
import stage1c_full_acquire as acquire  # noqa: E402
import stage1c_full_linkage as linkage  # noqa: E402

KELVIN = 273.15
MIN_SPAN_DAYS = 60          # participation panel: minimum span in the modal cell
MIN_DAY_HOURS = 23          # a local day has 23, 24 or 25 whole hours
TOLERANCE_C = 1e-3          # equality tolerance for the session's position within the day's hourly values
CLOCK = "data/interim/stage1b_clock_sessions.parquet"
AUDIT = "data/interim/hr_session_audit.parquet"


# ---------------------------------------------------------------- hourly series access

def hourly(index, key, hours):
    """(t, d) in Celsius at the requested epoch hours; NaN wherever the stored windows do not cover an hour."""
    hours = np.asarray(hours, dtype=np.int64)
    t = np.full(len(hours), np.nan)
    d = np.full(len(hours), np.nan)
    for first, ts, ds in index.get(key, []):
        offset = hours - int(first)
        position = offset // 3600
        inside = (offset >= 0) & (position < len(ts)) & (offset % 3600 == 0)
        t[inside] = ts[position[inside]]
        d[inside] = ds[position[inside]]
    return t - KELVIN, d - KELVIN


def epoch_seconds(index):
    """UTC epoch seconds of a tz-aware DatetimeIndex (any resolution); NaN for missing entries."""
    utc = index.tz_convert("UTC")
    origin = pd.Timestamp(0, tz="UTC")
    filled = utc.where(~utc.isna(), origin)
    seconds = ((filled - origin) // pd.Timedelta(seconds=1)).to_numpy().astype(float)
    return np.where(utc.isna(), np.nan, seconds)


def day_hours(start, end):
    """The whole UTC hours of a local day: from the first whole hour at or after its start to the last before its end."""
    first = int(-(-int(start) // 3600) * 3600)
    return np.arange(first, int(end), 3600)


def local_day_bounds(utc_seconds, zone):
    """Local calendar date and the UTC epoch seconds of its start and of the next day's start.

    DST-aware: a local day has 23, 24 or 25 hours. Midnights that do not exist are shifted
    forward; ambiguous midnights give a missing bound.
    """
    stamps = pd.to_datetime(np.asarray(utc_seconds, dtype="int64"), unit="s", utc=True).tz_convert(zone)
    wall = stamps.tz_localize(None)
    day = wall.normalize()
    start = day.tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
    end = (day + pd.Timedelta(days=1)).tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
    minutes = (wall.hour * 60 + wall.minute).astype(float)
    return day.date, epoch_seconds(start), epoch_seconds(end), minutes, wall.weekday.astype(int)


def day_metrics(index, key, start, end, session_temp=np.nan):
    """Daily maximum, mean and minimum temperature, dew point summaries and the session's position in the day."""
    out = {"day_hours": np.nan, "day_max_c": np.nan, "day_mean_c": np.nan, "day_min_c": np.nan,
           "day_max_dew_c": np.nan, "day_mean_dew_c": np.nan, "session_day_percentile": np.nan, "heat_avoided_c": np.nan}
    if not isinstance(key, str) or not np.isfinite(start) or not np.isfinite(end) or end <= start:
        return out
    hours = day_hours(start, end)
    t, d = hourly(index, key, hours)
    out["day_hours"] = float(len(hours))
    if len(hours) < MIN_DAY_HOURS or not np.isfinite(t).all() or not np.isfinite(d).all():
        return out
    out.update({"day_max_c": float(t.max()), "day_mean_c": float(t.mean()), "day_min_c": float(t.min()),
                "day_max_dew_c": float(d.max()), "day_mean_dew_c": float(d.mean())})
    if np.isfinite(session_temp):
        # Hourly values are stored as float32 Kelvin, so equality is judged within a thousandth of a degree.
        below = np.sum(t < session_temp - TOLERANCE_C)
        equal = np.sum(np.abs(t - session_temp) <= TOLERANCE_C)
        out["session_day_percentile"] = float((below + 0.5 * equal) / len(t))
        out["heat_avoided_c"] = float(session_temp - t.max())
    return out


# ---------------------------------------------------------------- cohort

def load_sessions():
    """Behavioural cohort: history-A running sessions with a resolved clock, a GPS time zone and a session temperature."""
    candidates = pd.read_parquet(output_path(acquire.CANDIDATES), columns=[
        "session_hash", "user_hash", "geo_mean_y", "geo_mean_x", "all_eligible_HR_history",
        "outcome_eligible_B", "reference_segment_contributors_B"])
    candidates = candidates.loc[candidates.all_eligible_HR_history.astype(bool)]
    sessions = pd.read_parquet(output_path(acquire.SESSIONS), columns=[
        "session_hash", "clock_eligible", "event_main_keep", "canonical_start_utc", "canonical_end_utc",
        "duration_minutes", "gps_distance_km"])
    clock = pd.read_parquet(output_path(CLOCK), columns=["session_hash", "gps_iana_zone"])
    audit = pd.read_parquet(output_path(AUDIT), columns=["session_hash", "is_running", "gender", "gps_speed_median_m_s", "hr_mean", "hr_max", "hr_min"])
    exposures = pd.read_parquet(output_path(linkage.EXPOSURES), columns=[
        "session_hash", "temp_c_10km", "dew_c_10km", "temp_c_20km", "era5_temp_c", "prior_recorded_minutes",
        "prior_hr_events", "prior_history_complete_A", "fitness_speed_kmh_28d", "minutes_ge25"])
    assignments = pd.read_parquet(output_path(linkage.ASSIGNMENTS), columns=["session_hash", "cell_10km", "cell_20km"])
    frame = (candidates.merge(sessions, on="session_hash", validate="one_to_one")
             .merge(clock, on="session_hash", how="left", validate="one_to_one")
             .merge(audit, on="session_hash", how="left", validate="one_to_one")
             .merge(exposures, on="session_hash", how="left", validate="one_to_one")
             .merge(assignments, on="session_hash", how="left", validate="one_to_one"))
    keep = (frame.clock_eligible.astype(bool) & frame.event_main_keep.astype(bool) & frame.is_running.fillna(False).astype(bool)
            & frame.temp_c_10km.notna() & frame.gps_iana_zone.notna() & frame.duration_minutes.gt(0)
            & frame.hr_min.notna() & frame.gps_speed_median_m_s.notna() & frame.gps_distance_km.gt(0))
    ids = ["session_hash", "user_hash"]
    with_temperature = frame.temp_c_10km.notna()
    # History A is a published population (exact); every later total is guarded against it.
    flow = {"history_A_sessions": int(len(frame)), "behavioural_cohort": {"sessions": int(keep.sum()), "runners": int(frame.loc[keep, "user_hash"].nunique())}}
    return frame.loc[keep].reset_index(drop=True), flow


def add_local_time(frame):
    frame = frame.copy()
    for col in ("local_date", "day_start_utc", "day_end_utc", "start_minutes_local", "local_weekday"):
        frame[col] = np.nan
    frame["local_date"] = frame["local_date"].astype(object)
    for zone, group in frame.groupby("gps_iana_zone", sort=False):
        dates, start, end, minutes, weekday = local_day_bounds(group.canonical_start_utc.to_numpy(), zone)
        frame.loc[group.index, "local_date"] = list(dates)
        frame.loc[group.index, "day_start_utc"] = start
        frame.loc[group.index, "day_end_utc"] = end
        frame.loc[group.index, "start_minutes_local"] = minutes
        frame.loc[group.index, "local_weekday"] = weekday
    frame["local_weekday"] = frame.local_weekday.astype(int)
    frame["weekend"] = frame.local_weekday.ge(5)
    frame["start_before_09"] = frame.start_minutes_local.lt(9 * 60)
    frame["start_after_19"] = frame.start_minutes_local.ge(19 * 60)
    frame["year_month_local"] = [f"{d.year}-{d.month:02d}" for d in frame.local_date]
    return frame


def add_day_exposures(frame, index_land, index_era5):
    frame = frame.copy()
    primary = pd.DataFrame([day_metrics(index_land, k, s, e, t) for k, s, e, t in
                            zip(frame.cell_10km, frame.day_start_utc, frame.day_end_utc, frame.temp_c_10km)])
    frame = pd.concat([frame, primary], axis=1)
    frame["day_max_c_20km"] = [day_metrics(index_land, k, s, e)["day_max_c"] for k, s, e in zip(frame.cell_20km, frame.day_start_utc, frame.day_end_utc)]
    era5_keys = linkage.era5_cells(frame)
    frame["day_max_era5_c"] = [day_metrics(index_era5, k, s, e)["day_max_c"] for k, s, e in zip(era5_keys, frame.day_start_utc, frame.day_end_utc)]
    frame["log_duration"] = np.log(frame.duration_minutes)
    frame["log_distance"] = np.log(frame.gps_distance_km)
    return frame


# ---------------------------------------------------------------- participation panel

def runner_days(frame, index_land):
    """Runner-day panel in each runner's modal cell: daily maximum at that cell and whether a run was recorded (anywhere)."""
    counts = frame.groupby(["user_hash", "cell_10km"]).size().reset_index(name="k")
    modal = counts.sort_values(["user_hash", "k", "cell_10km"], ascending=[True, False, True]).drop_duplicates("user_hash")
    run_dates = frame.groupby("user_hash").local_date.apply(set)
    rows, flow = [], {"runners_considered": int(modal.user_hash.nunique()), "runners_with_span": 0}
    for user, cell in zip(modal.user_hash, modal.cell_10km):
        here = frame.loc[frame.user_hash.eq(user) & frame.cell_10km.eq(cell)]
        zone = here.gps_iana_zone.mode().iloc[0]
        south = bool(here.geo_mean_y.mean() < 0)
        first, last = min(here.local_date), max(here.local_date)
        span = (pd.Timestamp(last) - pd.Timestamp(first)).days + 1
        if span < MIN_SPAN_DAYS:
            continue
        flow["runners_with_span"] += 1
        days = pd.date_range(first, last, freq="D")
        starts = days.tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
        ends = (days + pd.Timedelta(days=1)).tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
        s_epoch, e_epoch = epoch_seconds(starts), epoch_seconds(ends)
        valid = np.isfinite(s_epoch) & np.isfinite(e_epoch)
        hours = day_hours(np.nanmin(s_epoch), np.nanmax(e_epoch))
        t, d = hourly(index_land, cell, hours)
        base = int(hours[0])
        dates_here = run_dates[user]
        for day, ok, s, e in zip(days, valid, s_epoch, e_epoch):
            record = {"user_hash": user, "local_date": day.date(), "year_month_local": f"{day.year}-{day.month:02d}",
                      "local_weekday": int(day.weekday()), "weekend": day.weekday() >= 5, "south": south,
                      "noon_utc": float(s + 12 * 3600) if ok else np.nan, "run": day.date() in dates_here,
                      "day_max_c": np.nan, "day_mean_c": np.nan, "day_max_dew_c": np.nan}
            if ok:
                a = (int(day_hours(s, e)[0]) - base) // 3600
                b = a + len(day_hours(s, e))
                tt, dd = t[a:b], d[a:b]
                if len(tt) >= MIN_DAY_HOURS and np.isfinite(tt).all() and np.isfinite(dd).all():
                    record.update({"day_max_c": float(tt.max()), "day_mean_c": float(tt.mean()), "day_max_dew_c": float(dd.max())})
            rows.append(record)
    panel = pd.DataFrame(rows)
    flow.update({"runner_days": int(len(panel)), "runner_days_with_exposure": int(panel.day_max_c.notna().sum()),
                 "run_days": int(panel.run.sum()), "no_run_days": int((~panel.run).sum())})
    return panel, flow


# ---------------------------------------------------------------- summary

def quantiles(series, q=(.01, .05, .1, .25, .5, .75, .9, .95, .99)):
    s = pd.Series(series).dropna()
    return {f"p{int(round(100 * k))}": round(float(s.quantile(k)), 4) for k in q} if len(s) else {}  # 4 decimals: tables round once to 1


def panel_summary(frame, panel):
    """Participation-panel counts from the derived panel; runner totals as floors."""
    return {"runners_considered": cm.public_count(frame.user_hash.nunique()), "runners_with_span": cm.public_count(panel.user_hash.nunique()),
            "runner_days": int(len(panel)), "runner_days_with_exposure": int(panel.day_max_c.notna().sum()),
            "run_days": int(panel.run.sum()), "no_run_days": int((~panel.run.astype(bool)).sum())}


def summary(frame, panel, flow):
    # Exposure percentiles describe the analysis sample (sessions with a complete local day), including the session temperature.
    # Session and runner totals are published only when no difference from an already published
    # population pools 1-9 runners (guard_totals); otherwise as floors.
    ids = ["session_hash", "user_hash"]
    guarded = cm.guard_totals({"with_day_exposure": frame.loc[frame.day_max_c.notna(), ids],
                               "with_day_exposure_20km": frame.loc[frame.day_max_c_20km.notna(), ids],
                               "with_day_exposure_era5": frame.loc[frame.day_max_era5_c.notna(), ids],
                               "in_steady_speed_cohort": frame.loc[frame.reference_segment_contributors_B.astype(bool), ids]})
    out = {"analysis_id": "FITREC-HEAT-BEHAVIOUR-20261001", "derived_at_utc": cm.utc_now(), "flow": flow,
           "behavioural_cohort": {**flow["behavioural_cohort"],
                                  "with_day_exposure": guarded["with_day_exposure"],
                                  "with_day_exposure_20km": guarded["with_day_exposure_20km"],
                                  "with_day_exposure_era5": guarded["with_day_exposure_era5"],
                                  "in_steady_speed_cohort": guarded["in_steady_speed_cohort"],
                                  "time_zones": int(frame.gps_iana_zone.nunique()),
                                  "local_day_hours": {str(int(k)): int(v) for k, v in frame.day_hours.value_counts().items() if np.isfinite(k)}},
           "exposure_distribution": {"day_max_c": quantiles(frame.day_max_c), "day_mean_c": quantiles(frame.day_mean_c),
                                     "session_temp_c": quantiles(frame.loc[frame.day_max_c.notna(), "temp_c_10km"]), "day_max_dew_c": quantiles(frame.day_max_dew_c),
                                     "sessions_with_day_max_ge_25": int(frame.day_max_c.ge(25).sum()), "sessions_with_day_max_ge_30": int(frame.day_max_c.ge(30).sum()),
                                     "within_runner_sd_day_max_c": round(float((frame.day_max_c - frame.groupby("user_hash").day_max_c.transform("mean")).std()), 2)},
           "participation_panel": {**panel_summary(frame, panel), "day_max_c": quantiles(panel.day_max_c)}}
    return out


def main(summary_only=False):
    if summary_only:  # rebuild the public summary from the private derivation without recomputing the series
        _, flow = load_sessions()
        frame = pd.read_parquet(BASE_PRIVATE / "sessions.parquet")
        panel = pd.read_parquet(BASE_PRIVATE / "runner_days.parquet")
    else:
        frame, flow = load_sessions()
        frame = add_local_time(frame)
        index_land = linkage.series_index(linkage.load_receipts("era5_land"), "era5_land")
        index_era5 = linkage.series_index(linkage.load_receipts("era5"), "era5")
        frame = add_day_exposures(frame, index_land, index_era5)
        panel, _ = runner_days(frame, index_land)
        cm.write_private("sessions.parquet", frame)
        cm.write_private("runner_days.parquet", panel)
    out = summary(frame, panel, flow)
    cm.write_public("outputs/derivation_summary.json", out)
    print(json.dumps(out, indent=1, default=cm._json_default))


BASE_PRIVATE = cm.BASE / "private"

if __name__ == "__main__":
    import json
    main(summary_only="--summary-only" in sys.argv)
