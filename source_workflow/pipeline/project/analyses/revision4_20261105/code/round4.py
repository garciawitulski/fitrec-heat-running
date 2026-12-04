"""Round 4 of the revision (5 November 2026): checks A1 to A5 on the main specification and the model ladders of B1 and
B2. Pre-specification: analyses/revision4_20261105/PLAN.md, written before any estimate of this round was computed.

The registered estimation code is reused through analyses/revision_20261104/code/main_col3.py (engine, locked
configuration and the column-(3) switch). Every modified model is compared with the unmodified model on the same sample,
after the unmodified model has reproduced the saved column-(3) fit.

Run from the project root, one stage per call (each stage stays under three minutes on the analysis machine):
  python -B analyses/revision4_20261105/code/round4.py --stage prep
  python -B analyses/revision4_20261105/code/round4.py --stage a1
  python -B analyses/revision4_20261105/code/round4.py --stage a1_panel
  python -B analyses/revision4_20261105/code/round4.py --stage a1_clock
  python -B analyses/revision4_20261105/code/round4.py --stage a2
Public outputs are aggregates only; fits, exact counts and session-level frames stay under private/.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pickle
import platform
import sys
import time
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
REV = PROJECT / "analyses/revision_20261104"
R3 = PROJECT / "analyses/revision3_20261104"
HB = PROJECT / "analyses/heat_behaviour_20261001"
EW = PROJECT / "analyses/ambient_heat_weighted_20261004"
PCT = PROJECT / "analyses/primary_temperature_percentiles_20261004"
sys.path.insert(0, str(REV / "code"))
import main_col3 as mc  # noqa: E402  (registered engine, locked configuration, column switch)

eb, en, rb, a1d, cm = mc.eb, mc.en, mc.rb, mc.a1d, mc.cm
CONFIG, SPECS, DAILY, SESSION, LABELS, H2, PRIMARY = mc.CONFIG, mc.SPECS, mc.DAILY, mc.SESSION, mc.LABELS, mc.H2, mc.PRIMARY
STARTED = time.time()
ZENITH = 90.833
DAYLIGHT = ["sunrise_h", "sunset_h"]
LEADS = ["lead1_per5", "lead2_per5", "lead3_per5"]
mc.UNITS.update({"start_minus_sunrise": "minutes", "start_before_sunrise": "percentage points",
                 "start_after_sunset": "percentage points", "hr_difference": "beats/min"})
mc.PROB.update({"start_before_sunrise", "start_after_sunset"})


# ---------------------------------------------------------------- input and output

def log(*parts):
    print(f"[{time.time() - STARTED:6.1f}s]", *parts, flush=True)


def write_public(relative, obj):
    path = ROOT / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    obj = mc.strip_runner_derived(obj)
    if isinstance(obj, pd.DataFrame):
        text = obj.to_csv(index=False, lineterminator="\n")
    elif isinstance(obj, str):
        text = obj
    else:
        text = json.dumps(obj, indent=1, default=cm._json_default)
    mc.assert_public(path.relative_to(PROJECT).as_posix(), text)  # raises before writing
    path.write_text(text, encoding="utf-8", newline="\n")


def write_private(name, obj):
    path = ROOT / "private" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_parquet(path, index=False)
    else:
        path.write_bytes(pickle.dumps(obj))


def read_private(name):
    path = ROOT / "private" / name
    return pd.read_parquet(path) if path.suffix == ".parquet" else pickle.loads(path.read_bytes())


def manifest(stage, extra=None):
    code = Path(__file__).read_bytes()
    write_public(f"outputs/manifests/{stage}.json", {
        "stage": stage, "completed_at_utc": cm.utc_now(), "seconds": round(time.time() - STARTED, 1),
        "code_sha256": hashlib.sha256(code).hexdigest(),
        "main_col3_sha256": hashlib.sha256((REV / "code/main_col3.py").read_bytes()).hexdigest(),
        "plan_sha256": hashlib.sha256((ROOT / "PLAN.md").read_bytes()).hexdigest(), "locked_config_sha256": cm.digest(cm.CONFIG),
        "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, **(extra or {})})


def as_day(values):
    return pd.to_datetime(pd.Series(np.asarray(values, dtype=object))).dt.normalize().to_numpy().astype("datetime64[D]")


# ---------------------------------------------------------------- samples

def load_main():
    sessions = mc.load_sessions()
    return sessions, mc.main_sample(sessions)


def load_physio():
    physio = pd.read_parquet(R3 / "private/physio.parquet")
    day = physio.loc[physio.day_max_c.notna()].reset_index(drop=True)
    if len(physio) != 19350 or len(day) != 18626:
        raise RuntimeError("Physiological-cohort contract changed")
    return physio, day


def runner_zone(sessions):
    """Modal zone at each runner's usual cell, as main_col3.stage_robust_hr."""
    modal = mc.usual_cell(sessions)
    here = sessions.loc[sessions.cell_10km.eq(sessions.user_hash.map(modal))]
    return modal, here.groupby("user_hash").gps_iana_zone.agg(lambda s: s.mode().iloc[0])


def load_panel():
    """Registered participation panel, prepared exactly as main_col3.stage_robust_hr."""
    panel = pd.read_parquet(HB / "private/runner_days.parquet")
    panel = panel.loc[panel.day_max_c.notna()].copy()
    panel["run"] = panel.run.astype(float)
    panel["canonical_start_utc"] = panel.noon_utc
    panel["geo_mean_y"] = np.where(panel.south, -1.0, 1.0)
    panel["date_key"] = pd.to_datetime(panel.local_date).dt.strftime("%Y-%m-%d")
    panel = panel.reset_index(drop=True)
    if len(panel) != 503410 or panel.user_hash.nunique() != 729:
        raise RuntimeError("Participation-panel contract changed")
    return panel


# ---------------------------------------------------------------- solar times and clock changes

def solar_utc_minutes(lat, lon, days):
    """Sunrise and sunset in minutes after 00:00 UTC of each date (NOAA general solar-position equations, zenith 90.833)."""
    d = pd.DatetimeIndex(pd.to_datetime(np.asarray(days)))
    doy = d.dayofyear.to_numpy(float)
    ndays = np.where(d.is_leap_year, 366.0, 365.0)
    g = 2 * np.pi / ndays * (doy - 1)
    eqt = 229.18 * (0.000075 + 0.001868 * np.cos(g) - 0.032077 * np.sin(g) - 0.014615 * np.cos(2 * g) - 0.040849 * np.sin(2 * g))
    dec = (0.006918 - 0.399912 * np.cos(g) + 0.070257 * np.sin(g) - 0.006758 * np.cos(2 * g) + 0.000907 * np.sin(2 * g)
           - 0.002697 * np.cos(3 * g) + 0.00148 * np.sin(3 * g))
    phi = np.radians(np.asarray(lat, float))
    c = np.cos(np.radians(ZENITH)) / (np.cos(phi) * np.cos(dec)) - np.tan(phi) * np.tan(dec)
    ha = np.degrees(np.arccos(np.where(np.abs(c) <= 1, c, np.nan)))
    lon = np.asarray(lon, float)
    return 720 - 4 * (lon + ha) - eqt, 720 - 4 * (lon - ha) - eqt


def noon_offsets(zones, days):
    """UTC offset (minutes) at local noon of each date in each IANA zone, with the zone's historical rules."""
    days = as_day(days)
    keys = pd.DataFrame({"zone": np.asarray(zones, dtype=object), "day": days})
    cache = {}
    for zone, day in keys.drop_duplicates().itertuples(index=False):
        ts = pd.Timestamp(day)
        cache[(zone, day)] = datetime(ts.year, ts.month, ts.day, 12, tzinfo=ZoneInfo(str(zone))).utcoffset().total_seconds() / 60
    return np.array([cache[(z, d)] for z, d in zip(keys.zone, keys.day)], float)


def local_solar(lat, lon, zones, days):
    rise, set_ = solar_utc_minutes(lat, lon, days)
    offset = noon_offsets(zones, days)
    return rise + offset, set_ + offset


def solar_self_test():
    """Published almanac times (timeanddate.com) for two places, to 4 minutes."""
    cases = [(55.6761, 12.5683, "Europe/Copenhagen", "2014-06-21", 4 * 60 + 25, 21 * 60 + 57),
             (40.4168, -3.7038, "Europe/Madrid", "2014-12-21", 8 * 60 + 33, 17 * 60 + 51)]
    worst = 0.0
    for lat, lon, zone, day, rise_ref, set_ref in cases:
        rise, set_ = local_solar([lat], [lon], [zone], [day])
        worst = max(worst, abs(rise[0] - rise_ref), abs(set_[0] - set_ref))
    if worst > 4:
        raise RuntimeError(f"Solar equations off by {worst:.1f} minutes")
    return worst


def clock_changes(zones):
    """Dates on which the UTC offset at local noon changes by one hour (the first day on the new clock)."""
    days = pd.date_range("2005-10-01", "2017-03-31", freq="D")
    rows = []
    for zone in sorted(set(zones)):
        tz = ZoneInfo(str(zone))
        off = np.array([datetime(d.year, d.month, d.day, 12, tzinfo=tz).utcoffset().total_seconds() / 60 for d in days])
        for i in np.flatnonzero(np.diff(off) != 0) + 1:
            shift = off[i] - off[i - 1]
            if abs(shift) == 60:
                rows.append({"zone": zone, "change_day": np.datetime64(days[i].date(), "D"), "shift_minutes": shift})
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- shared estimation helpers

def vec(fit, label, anchors=None):
    anchors = anchors or mc.anchors_for(fit.spec)
    return eb.contrast_vector(fit, fit.spec, CONFIG, anchors[label], anchors["P50"])


def unit_vector(fit, name):
    v = np.zeros(len(fit.names))
    v[fit.names.index(name)] = 1.0
    return v


def display_value(outcome, log_scale, value):
    if value is None:
        return None
    if log_scale:
        return 100 * float(np.expm1(value))
    if outcome in mc.PROB:
        return 100 * float(value)
    return float(value)


def contrast_row(fit, vector, **info):
    res = en.linear_contrast(fit, vector)
    log_scale = bool(fit.spec.get("log", False))
    outcome = fit.spec["outcome"]
    out = {**info, "model_id": fit.spec["id"], "outcome": outcome, **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")}}
    for k in ("estimate", "ci_low", "ci_high"):
        out[f"display_{k}"] = display_value(outcome, log_scale, res[k])
    out["display_unit"] = mc.UNITS.get(outcome, "")
    return out


def compare_fits(sample, base, modified, kind, extra_info=None):
    """Base and modified fits on one sample with their joint covariance: contrasts and their difference at P90 and P95."""
    (f0, f1), joint, g = mc.joint_fit(sample, [base, modified])
    rows = []
    totals = mc.public_totals(sample)
    for label in LABELS:
        v0, v1 = vec(f0, label), vec(f1, label)
        info = {"check": kind, "base_model": base["id"], "target_label": label, "sessions": totals["sessions"],
                "runners": totals["runners"], **(extra_info or {})}
        rows.append(contrast_row(f0, v0, version="without", **info))
        rows.append(contrast_row(f1, v1, version="with", **info))
        diff = a1d.contrast_from([f0.beta, f1.beta], [-v0, v1], joint, g - 1)
        log_scale = bool(base.get("log", False))
        scale = 100.0 if (log_scale or base["outcome"] in mc.PROB) else 1.0
        rows.append({**info, "version": "with_minus_without", "model_id": modified["id"], "outcome": base["outcome"],
                     **diff, **{f"display_{k}": scale * diff[k] for k in ("estimate", "ci_low", "ci_high")},
                     "display_unit": ("log points x 100" if log_scale else mc.UNITS.get(base["outcome"], ""))})
    return f0, f1, rows


def reproduce(fit, saved, label):
    if not mc.same_fit(fit, saved):
        raise RuntimeError(f"Saved column-(3) fit not reproduced: {label}")


# ---------------------------------------------------------------- stage: prep

def stage_prep():
    worst = solar_self_test()
    sessions, main = load_main()
    modal, zone = runner_zone(sessions)
    # Session-level solar times at the session's mean GPS position, local clock of the session's zone.
    rise, set_ = local_solar(main.geo_mean_y, main.geo_mean_x, main.gps_iana_zone, main.local_date)
    extra = pd.DataFrame({"session_hash": main.session_hash.to_numpy(), "sunrise_local_min": rise, "sunset_local_min": set_,
                          "at_usual_cell": main.cell_10km.eq(main.user_hash.map(modal)).to_numpy()})
    # Leads: daily maximum at the usual cell (weighted-history analysis) on the three following local days.
    daily = pd.read_parquet(EW / "private/behaviour_daily_weighted.parquet", columns=["user_hash", "history_anchor_date", "daily_max_c"])
    daily["day"] = as_day(daily.history_anchor_date)
    if daily.duplicated(["user_hash", "day"]).any():
        raise RuntimeError("Duplicate runner-days in the usual-cell daily series")
    series = daily.set_index(["user_hash", "day"]).daily_max_c

    def leads(frame):
        day = as_day(frame.local_date)
        out = {}
        for k in (1, 2, 3):
            idx = pd.MultiIndex.from_arrays([frame.user_hash.to_numpy(), day + np.timedelta64(k, "D")])
            out[f"lead{k}_c"] = series.reindex(idx).to_numpy(float)
        return pd.DataFrame(out)
    extra = pd.concat([extra, leads(main).set_index(extra.index)], axis=1)
    physio, _ = load_physio()
    cells = sessions.set_index("session_hash").cell_10km
    pextra = pd.DataFrame({"session_hash": physio.session_hash.to_numpy(),
                           "at_usual_cell": physio.session_hash.map(cells).eq(physio.user_hash.map(modal)).to_numpy()})
    pextra = pd.concat([pextra, leads(physio).set_index(pextra.index)], axis=1)
    # Runner-days: solar times at the centre of the usual cell, with the usual zone.
    panel = load_panel()
    key = panel.user_hash.map(modal)
    if key.isna().any():
        raise RuntimeError("Panel runner without a usual cell")
    lat = key.str.split(",").str[0].astype(float).to_numpy()
    lon = key.str.split(",").str[1].astype(float).to_numpy()
    prise, pset = local_solar(lat, lon, panel.user_hash.map(zone).to_numpy(), panel.local_date)
    panel_extra = pd.DataFrame({"user_hash": panel.user_hash.to_numpy(), "date_key": panel.date_key.to_numpy(),
                                "sunrise_local_min": prise, "sunset_local_min": pset})
    # Agreement of the two usual-cell rules (main_col3.usual_cell and the weighted-history modal cell).
    weighted = pd.read_parquet(EW / "private/behaviour_sessions_weighted.parquet", columns=["session_hash", "at_modal_cell"])
    agree = extra.merge(weighted, on="session_hash", how="left", validate="one_to_one")
    write_private("main_extra.parquet", extra)
    write_private("physio_extra.parquet", pextra)
    write_private("panel_extra.parquet", panel_extra)
    finite = lambda f, cols: float(np.isfinite(f[cols].to_numpy(float)).all(axis=1).mean())
    summary = {
        "solar_self_test_worst_minutes": worst,
        "main_share_with_sunrise_and_sunset": finite(extra, ["sunrise_local_min", "sunset_local_min"]),
        "main_share_with_three_leads": finite(extra, ["lead1_c", "lead2_c", "lead3_c"]),
        "main_share_at_usual_cell": float(extra.at_usual_cell.mean()),
        "usual_cell_rules_agreement": float((agree.at_usual_cell == agree.at_modal_cell.astype(bool)).mean()),
        "physio_share_with_three_leads": finite(pextra, ["lead1_c", "lead2_c", "lead3_c"]),
        "physio_share_at_usual_cell": float(pextra.at_usual_cell.mean()),
        "panel_share_with_sunrise_and_sunset": finite(panel_extra, ["sunrise_local_min", "sunset_local_min"]),
        "main_sunrise_local_quantiles_h": dict(zip(("p05", "p50", "p95"), np.nanquantile(rise / 60, [.05, .5, .95]).round(2).tolist())),
        "main_sunset_local_quantiles_h": dict(zip(("p05", "p50", "p95"), np.nanquantile(set_ / 60, [.05, .5, .95]).round(2).tolist())),
    }
    write_public("outputs/prep_summary.json", summary)
    manifest("prep", summary)
    log(summary)


# ---------------------------------------------------------------- A1: daylight

A1_MODELS = ("b1_heat_avoided", "b2_speed", "b3_log_duration", "h1_hr_mean", "s_start_minutes", "s_start_before_09", "s_start_after_19")


def main_with_extra():
    sessions, main = load_main()
    extra = read_private("main_extra.parquet")
    main = main.merge(extra, on="session_hash", how="left", validate="one_to_one")
    main["sunrise_h"] = main.sunrise_local_min / 60
    main["sunset_h"] = main.sunset_local_min / 60
    return sessions, main


def stage_a1():
    mc.use_column(3)
    _, main = main_with_extra()
    saved = mc.read_private("fits_main.pkl")["fits"]
    ok = main.loc[np.isfinite(main[DAYLIGHT].to_numpy(float)).all(axis=1)].reset_index(drop=True)
    rows, coefs, fits = [], [], {}
    for mid in A1_MODELS:
        base = SPECS[mid]
        f_full, _ = mc.fit_model(main, base)
        reproduce(f_full, saved[mid], mid)
        sample = mc.complete(ok, base)
        modified = dict(base, id=mid + "_daylight", extra_controls=list(base.get("extra_controls", ())) + DAYLIGHT,
                        label=base["label"] + ", sunrise and sunset clock times added")
        f0, f1, r = compare_fits(sample, base, modified, "A1a daylight controls")
        rows += r
        fits[modified["id"]] = f1
        for name in DAYLIGHT:
            coefs.append(contrast_row(f1, unit_vector(f1, name), check="A1a daylight controls", term=name + " (per hour)"))
    # A1c: start relative to daylight.
    ok = ok.assign(start_minus_sunrise=ok.start_minutes_local - ok.sunrise_local_min,
                   start_before_sunrise=(ok.start_minutes_local < ok.sunrise_local_min).astype(float),
                   start_after_sunset=(ok.start_minutes_local >= ok.sunset_local_min).astype(float))
    relative = []
    for outcome, label in (("start_minus_sunrise", "Start minus sunrise (minutes)"),
                           ("start_before_sunrise", "Started before sunrise (probability)"),
                           ("start_after_sunset", "Started at or after sunset (probability)")):
        spec = dict(SPECS["s_start_minutes"], id="a1c_" + outcome, outcome=outcome, label=label, group="A1c start relative to daylight")
        f, sample = mc.fit_model(ok, spec)
        fits[spec["id"]] = f
        frame = mc.estimand_frame(f, sample, "A1c start relative to daylight")
        frame["outcome_mean"] = float(sample[outcome].mean())
        relative.append(frame)
    descr = {"sessions_with_daylight": mc.public_totals(ok)["sessions"],
             "share_started_before_sunrise": float(ok.start_before_sunrise.mean()),
             "share_started_at_or_after_sunset": float(ok.start_after_sunset.mean()),
             "median_start_minus_sunrise_min": float(ok.start_minus_sunrise.median())}
    write_private("fits_a1.pkl", fits)
    write_public("outputs/a1_daylight_contrasts.csv", pd.DataFrame(rows))
    write_public("outputs/a1_daylight_coefficients.csv", pd.DataFrame(coefs))
    write_public("outputs/a1_start_relative_contrasts.csv", pd.concat(relative, ignore_index=True))
    write_public("outputs/a1_descriptives.json", descr)
    manifest("a1", descr)
    show = pd.DataFrame(rows)
    log("\n" + show[["base_model", "target_label", "version", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))
    log("\n" + pd.DataFrame(coefs)[["model_id", "term", "estimate", "ci_low", "ci_high"]].round(3).to_string(index=False))
    log("\n" + pd.concat(relative)[["model_id", "target_label", "display_estimate", "display_ci_low", "display_ci_high", "p_value"]].round(3).to_string(index=False))
    log(descr)


def stage_a1_panel():
    mc.use_column(3)
    panel = load_panel()
    extra = read_private("panel_extra.parquet")
    if not (extra.user_hash.to_numpy() == panel.user_hash.to_numpy()).all() or not (extra.date_key.to_numpy() == panel.date_key.to_numpy()).all():
        raise RuntimeError("Panel rows out of order")
    panel["sunrise_h"] = extra.sunrise_local_min.to_numpy() / 60
    panel["sunset_h"] = extra.sunset_local_min.to_numpy() / 60
    base = SPECS["p_run"]
    f_full, _ = mc.fit_model(panel, base)
    published = pd.read_csv(PCT / "outputs/table2_contrasts.csv")
    old = float(published.loc[published.model_id.eq("p_run") & published.target_label.eq("P95"), "estimate"].iloc[0])
    new = en.linear_contrast(f_full, vec(f_full, "P95"))["estimate"]
    if abs(new - old) > 1e-8:
        raise RuntimeError("Registered participation estimate not reproduced")
    ok = panel.loc[np.isfinite(panel[DAYLIGHT].to_numpy(float)).all(axis=1)].reset_index(drop=True)
    modified = dict(base, id="p_run_daylight", extra_controls=DAYLIGHT, label=base["label"] + ", sunrise and sunset at the usual cell added")
    f0, f1, rows = compare_fits(ok, base, modified, "A1b participation, daylight controls")
    coefs = [contrast_row(f1, unit_vector(f1, n), check="A1b participation, daylight controls", term=n + " (per hour)") for n in DAYLIGHT]
    write_private("fits_a1_panel.pkl", {"p_run_daylight": f1})
    write_public("outputs/a1_participation_contrasts.csv", pd.DataFrame(rows))
    write_public("outputs/a1_participation_coefficients.csv", pd.DataFrame(coefs))
    manifest("a1_panel", {"registered_reproduction_abs_difference": abs(new - old)})
    log("\n" + pd.DataFrame(rows)[["target_label", "version", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))
    log("\n" + pd.DataFrame(coefs)[["term", "estimate", "ci_low", "ci_high"]].round(4).to_string(index=False))


def stage_a1_clock():
    mc.use_column(3)
    _, main = main_with_extra()
    changes = clock_changes(main.gps_iana_zone.unique())
    main["day"] = as_day(main.local_date)
    main["change_day"] = np.datetime64("NaT", "D")
    main["shift_minutes"] = np.nan
    for zone, index in main.groupby("gps_iana_zone").groups.items():
        ch = changes.loc[changes.zone.eq(zone)].sort_values("change_day")
        if ch.empty:
            continue
        cd = ch.change_day.to_numpy().astype("datetime64[D]")
        sh = ch.shift_minutes.to_numpy(float)
        days = main.loc[index, "day"].to_numpy().astype("datetime64[D]")
        pos = np.searchsorted(cd, days, side="right")
        prev_ok = pos > 0
        prev_gap = np.where(prev_ok, (days - cd[np.maximum(pos - 1, 0)]).astype(int), 10**6)
        next_ok = pos < len(cd)
        next_gap = np.where(next_ok, (days - cd[np.minimum(pos, len(cd) - 1)]).astype(int), -10**6)
        use_prev = prev_ok & (prev_gap >= 0) & (prev_gap <= 20)
        use_next = next_ok & (next_gap <= -1) & (next_gap >= -21)
        chosen = np.where(use_prev, np.maximum(pos - 1, 0), np.where(use_next, np.minimum(pos, len(cd) - 1), -1))
        keep = chosen >= 0
        idx = np.asarray(index)[keep]
        main.loc[idx, "change_day"] = cd[chosen[keep]]
        main.loc[idx, "shift_minutes"] = sh[chosen[keep]]
    near = main.loc[main.shift_minutes.notna()].reset_index(drop=True)
    near["days_from"] = (near.day.to_numpy().astype("datetime64[D]") - near.change_day.to_numpy().astype("datetime64[D]")).astype(int)
    fwd = (near.shift_minutes > 0).to_numpy(float)
    after = (near.days_from >= 0).to_numpy(float)
    d = near.days_from.to_numpy(float)
    design = pd.concat([
        eb.exposure_basis(near.day_max_c, "rcs3", CONFIG),
        pd.DataFrame({"after_forward": after * fwd, "after_back": after * (1 - fwd),
                      "days_forward_before": d * fwd * (1 - after), "days_forward_after": d * fwd * after,
                      "days_back_before": d * (1 - fwd) * (1 - after), "days_back_after": d * (1 - fwd) * after}),
        eb.dow_controls(near)], axis=1)
    groups = (near.user_hash.astype(str) + "|" + near.gps_iana_zone.astype(str) + "|" + near.change_day.astype(str)).to_numpy()
    near["start_minus_sunrise"] = near.start_minutes_local - near.sunrise_local_min
    rows, fits = [], {}
    for outcome in ("start_minutes_local", "start_minus_sunrise"):
        y = near[outcome].to_numpy(float)
        spec = {"id": f"a1d_clock_change_{outcome}", "outcome": outcome, "exposure": "day_max_c", "form": "rcs3"}
        fit = eb.fit(y, design, groups, near.user_hash.to_numpy(), None, spec, CONFIG)
        fits[spec["id"]] = fit
        for name, v in (("jump_forward", unit_vector(fit, "after_forward")), ("jump_back", unit_vector(fit, "after_back")),
                        ("share_of_clock_shift_followed", (unit_vector(fit, "after_forward") - unit_vector(fit, "after_back")) / 120)):
            res = en.linear_contrast(fit, v)
            rows.append({"check": "A1d clock changes", "outcome": outcome, "quantity": name,
                         **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")}})
    totals = mc.public_totals(near)
    descr = {"sessions_within_21_days_of_a_change": totals["sessions"], "runners": totals["runners"],
             "changes_forward_share_of_sessions": float(fwd.mean()),
             "runner_change_windows": f">={cm.floor10(len(set(groups)))}", "zones_with_changes": int(changes.zone.nunique())}
    write_private("fits_a1_clock.pkl", fits)
    write_public("outputs/a1_clock_change.csv", pd.DataFrame(rows))
    write_public("outputs/a1_clock_change_descriptives.json", descr)
    manifest("a1_clock", descr)
    log("\n" + pd.DataFrame(rows)[["outcome", "quantity", "estimate", "ci_low", "ci_high", "p_value"]].round(3).to_string(index=False))
    log(descr)


# ---------------------------------------------------------------- A2: future temperature

A2_MAIN = ("h1_hr_mean", "b1_heat_avoided", "b2_speed", "b3_log_duration", "s_start_minutes")


def lead_columns(frame):
    frame = frame.copy()
    for k in (1, 2, 3):
        frame[f"lead{k}_per5"] = frame[f"lead{k}_c"] / 5.0
    return frame


def a2_rows(sample, base, sample_label, saved=None):
    modified = dict(base, id=base["id"] + "_leads", extra_controls=list(base.get("extra_controls", ())) + LEADS,
                    label=base["label"] + ", daily maximum on the three following days added")
    sample = mc.complete(sample.loc[np.isfinite(sample[LEADS].to_numpy(float)).all(axis=1)].reset_index(drop=True), base)
    f0, f1, rows = compare_fits(sample, base, modified, "A2 future temperature", {"sample": sample_label})
    leads = []
    for name in LEADS:
        r = contrast_row(f1, unit_vector(f1, name), check="A2 future temperature", sample=sample_label, term=name)
        r["z"] = r["estimate"] / r["se"]
        leads.append(r)
    test = en.joint_test(f1, np.vstack([unit_vector(f1, n) for n in LEADS]), "three_leads_jointly_zero")
    test.pop("denominator_df", None)
    test.update({"model_id": modified["id"], "sample": sample_label})
    return rows, leads, test, f1


def stage_a2():
    mc.use_column(3)
    _, main = main_with_extra()
    main = lead_columns(main)
    physio, day = load_physio()
    pextra = read_private("physio_extra.parquet")
    physio = lead_columns(physio.merge(pextra, on="session_hash", how="left", validate="one_to_one"))
    day = lead_columns(day.merge(pextra, on="session_hash", how="left", validate="one_to_one"))
    saved_main = mc.read_private("fits_main.pkl")["fits"]
    saved_physio = mc.read_private("fits_physio.pkl")["fits"]
    ov = mc.overlap_specs()["ov_segment_hr_daymax_fixed_speed"]
    f, _ = mc.fit_model(physio, SPECS[H2])
    reproduce(f, saved_physio[H2], H2)
    f, _ = mc.fit_model(day, ov)
    reproduce(f, saved_physio[ov["id"]], ov["id"])
    for mid in A2_MAIN:
        f, _ = mc.fit_model(main, SPECS[mid])
        reproduce(f, saved_main[mid], mid)
    rows, leads, tests, fits = [], [], [], {}
    jobs = [(main, SPECS[m]) for m in A2_MAIN] + [(physio, SPECS[H2]), (day, ov)]
    for frame, base in jobs:
        for sample_label, subset in (("all with three leads", frame), ("at the usual cell", frame.loc[frame.at_usual_cell.astype(bool)])):
            r, l, t, f1 = a2_rows(subset.reset_index(drop=True), base, sample_label)
            rows += r
            leads += l
            tests.append(t)
            fits[(f1.spec["id"], sample_label)] = f1
            log(base["id"], sample_label, "joint p", round(t["p_value"], 4) if t.get("p_value") is not None else None)
    write_private("fits_a2.pkl", fits)
    write_public("outputs/a2_lead_contrasts.csv", pd.DataFrame(rows))
    write_public("outputs/a2_lead_coefficients.csv", pd.DataFrame(leads))
    write_public("outputs/a2_lead_joint_tests.csv", pd.DataFrame(tests))
    manifest("a2")
    show = pd.DataFrame(leads)
    log("\n" + show[["model_id", "sample", "term", "estimate", "ci_low", "ci_high", "z"]].round(3).to_string(index=False))
    log("\n" + pd.DataFrame(tests)[["model_id", "sample", "F_statistic", "numerator_df", "p_value"]].round(4).to_string(index=False))
    show = pd.DataFrame(rows)
    log("\n" + show.loc[show.target_label.eq("P95"), ["base_model", "sample", "version", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))


# ---------------------------------------------------------------- interaction fits shared by A4 and A5

def spline_delta(target, reference, knots_key=None):
    basis = eb.exposure_basis([target, reference], "rcs3", CONFIG, knots_key=knots_key)
    return (basis.iloc[0] - basis.iloc[1]).to_dict()


def interaction_fit(sample, spec, group, levels, fid):
    """The specification's design with the exposure spline interacted with indicators of every level but the first."""
    sample = mc.complete(sample, spec).reset_index(drop=True)
    design = eb.design_matrix(sample, spec, CONFIG)
    dcols = [c for c in design.columns if c.startswith("D") and c[1:].isdigit()]
    values = sample[group].to_numpy()
    extra = {}
    for level in levels[1:]:
        indicator = (values == level).astype(float)
        extra[f"g_{level}"] = indicator
        for c in dcols:
            extra[f"g_{level}:{c}"] = indicator * design[c].to_numpy()
    design = pd.concat([design, pd.DataFrame(extra)], axis=1)
    fspec = dict(spec, id=fid)
    fit = eb.fit(eb.outcome_vector(sample, spec), design, mc.fe_groups(sample, spec.get("fixed_effect", "runner")),
                 sample.user_hash.to_numpy(), None, fspec, CONFIG)
    log(fid, "rows", fit.diagnostics["sessions"], "rank", fit.diagnostics["rank"])
    return fit, sample, dcols


def group_contrasts(fit, sample, group, levels, dcols, anchors, knots_key, info):
    rows = []
    for label in LABELS:
        delta = spline_delta(anchors[label], anchors["P50"], knots_key)
        for level in levels:
            v = np.zeros(len(fit.names))
            for c in dcols:
                v[fit.names.index(c)] = delta[c]
                if level != levels[0]:
                    v[fit.names.index(f"g_{level}:{c}")] = delta[c]
            totals = mc.public_totals(sample.loc[sample[group].to_numpy() == level])
            rows.append(contrast_row(fit, v, target_label=label, group_level=str(level), sessions=totals["sessions"],
                                     runners=totals["runners"], **info))
    restrictions = np.vstack([unit_vector(fit, f"g_{level}:{c}") for level in levels[1:] for c in dcols])
    test = en.joint_test(fit, restrictions, "exposure_spline_by_group_interaction")
    test.pop("denominator_df", None)
    return rows, {**info, "model_id": fit.spec["id"], **test}


# ---------------------------------------------------------------- A4: record resolution

RAW = PROJECT / "data/interim/stage1b_raw"
RES_PARTS = 3


def stage_a4_prep(part):
    import pyarrow.parquet as pq
    chunks = json.loads((RAW / "manifest.json").read_text(encoding="utf-8"))["chunks"]
    _, main = load_main()
    physio, _ = load_physio()
    wanted = set(main.session_hash) | set(physio.session_hash)
    rows = []
    for chunk in chunks[part - 1::RES_PARTS]:
        table = pq.read_table(PROJECT / chunk["path"], columns=["session_hash", "raw_t"])
        for h, t in zip(table.column("session_hash").to_pylist(), table.column("raw_t").to_pylist()):
            if h not in wanted:
                continue
            t = np.asarray(t if t is not None else [], float)
            t = np.sort(t[np.isfinite(t)])
            n = len(t)
            if n < 2:
                rows.append((h, n, np.nan, np.nan))
                continue
            d = np.diff(t)
            d = d[d > 0]
            rows.append((h, n, float(np.median(d)) if len(d) else np.nan, float((t[-1] - t[0]) / (n - 1))))
    write_private(f"resolution_part{part}.parquet", pd.DataFrame(rows, columns=["session_hash", "n_points", "median_dt_s", "mean_dt_s"]))
    log("part", part, "sessions", len(rows))


def load_resolution():
    res = pd.concat([read_private(f"resolution_part{k}.parquet") for k in range(1, RES_PARTS + 1)], ignore_index=True)
    if res.session_hash.duplicated().any():
        raise RuntimeError("Duplicate sessions in the resolution parts")
    res["capped"] = (res.n_points == 500).astype(float)
    res["log_median_dt"] = np.log(res.median_dt_s)
    return res


def describe_resolution(frame, label):
    bands = pd.cut(frame.duration_minutes, [0, 30, 60, 90, np.inf], right=False, labels=["<30", "30-60", "60-90", ">=90"])
    rows = []
    for band, part in [("all", frame)] + [(str(b), frame.loc[bands.eq(b)]) for b in bands.cat.categories]:
        if len(part) < 100:
            continue
        q = part.median_dt_s.quantile([.1, .5, .9]).to_numpy()
        rows.append({"sample": label, "duration_band_min": band, "sessions": mc.public_totals(part)["sessions"],
                     "share_capped_at_500": float(part.capped.mean()), "median_interval_p10_s": q[0],
                     "median_interval_p50_s": q[1], "median_interval_p90_s": q[2]})
    return rows


def stage_a4():
    mc.use_column(3)
    mc.UNITS.update({"log_median_dt": "percent", "capped": "percentage points"})
    mc.PROB.update({"capped"})
    res = load_resolution()
    sessions, main = load_main()
    main = main.merge(res, on="session_hash", how="left", validate="one_to_one")
    physio, day = load_physio()
    duration = sessions.set_index("session_hash").duration_minutes
    physio = physio.merge(res, on="session_hash", how="left", validate="one_to_one")
    physio["duration_minutes"] = physio.session_hash.map(duration)
    day = day.merge(res, on="session_hash", how="left", validate="one_to_one")
    descr = describe_resolution(main, "main") + describe_resolution(physio, "fixed-speed cohort")
    # A4b: does heat change record resolution?
    heat = []
    for outcome, label, is_log in (("log_median_dt", "Median interval between readings (log seconds)", True),
                                   ("capped", "Record capped at 500 readings (probability)", False)):
        spec = dict(SPECS["b1_heat_avoided"], id=f"a4b_{outcome}", outcome=outcome, log=is_log, label=label, group="A4b record resolution")
        f, sample = mc.fit_model(main, spec)
        heat.append(mc.estimand_frame(f, sample, "A4b record resolution"))
    # A4c: interactions with resolution groups.
    q1, q2 = physio.median_dt_s.quantile([1 / 3, 2 / 3]).to_numpy()
    tercile = lambda x: np.where(x <= q1, "t1", np.where(x <= q2, "t2", "t3"))
    physio["dt_tercile"] = tercile(physio.median_dt_s.to_numpy())
    day["dt_tercile"] = tercile(day.median_dt_s.to_numpy())
    physio["record"] = np.where(physio.capped > 0, "capped", "uncapped")
    day["record"] = np.where(day.capped > 0, "capped", "uncapped")
    day["hr_difference"] = day.hr_lag60 - day.session_hr_mean
    paired = dict(mc.overlap_specs()["ov_segment_hr_daymax_speed_free"], id="a4c_paired_speed_free", outcome="hr_difference",
                  label="Steady-segment (speed free) minus whole-session mean heart rate, common sessions")
    rows, tests, fits = [], [], {}
    for frame, spec, anchors, knots in ((physio, SPECS[H2], SESSION, "session_temp_rcs3"), (day, paired, DAILY, None)):
        for group, levels in (("dt_tercile", ["t1", "t2", "t3"]), ("record", ["uncapped", "capped"])):
            fid = f"{spec['id']}_by_{group}"
            fit, sample, dcols = interaction_fit(frame, spec, group, levels, fid)
            r, t = group_contrasts(fit, sample, group, levels, dcols, anchors, knots, {"check": "A4c record resolution", "grouping": group})
            rows += r
            tests.append(t)
            fits[fid] = fit
    cut = {"median_interval_tercile_cutpoints_s": [float(q1), float(q2)]}
    write_private("fits_a4.pkl", fits)
    write_public("outputs/a4_resolution_descriptives.csv", pd.DataFrame(descr))
    write_public("outputs/a4_heat_and_resolution.csv", pd.concat(heat, ignore_index=True))
    write_public("outputs/a4_group_contrasts.csv", pd.DataFrame(rows))
    write_public("outputs/a4_group_tests.csv", pd.DataFrame(tests))
    write_public("outputs/a4_cutpoints.json", cut)
    manifest("a4", cut)
    log("\n" + pd.DataFrame(descr).round(3).to_string(index=False))
    log("\n" + pd.concat(heat)[["model_id", "target_label", "display_estimate", "display_ci_low", "display_ci_high", "p_value"]].round(3).to_string(index=False))
    show = pd.DataFrame(rows)
    log("\n" + show[["model_id", "target_label", "group_level", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))
    log("\n" + pd.DataFrame(tests)[["model_id", "F_statistic", "numerator_df", "p_value"]].round(4).to_string(index=False))
    log(cut)


# ---------------------------------------------------------------- A5: heat history

EWP = EW / "private"
HISTORY_WEIGHTS = 2.0 ** (-np.arange(1, 15) / 7.0)  # halves every seven days; only ratios matter


def ew_frame(model):
    frame = pd.read_parquet(EWP / f"fit_design_{model}.parquet")
    rows = pd.read_csv(EWP / f"design_rows_{model}.csv")
    if len(frame) != len(rows) or not (frame.user_hash.to_numpy() == rows.user_hash.to_numpy()).all():
        raise RuntimeError(f"Sealed design rows do not align: {model}")
    if np.abs(frame.H.to_numpy() - (rows.history14_exp7_c.to_numpy() - 20) / 5).max() > 1e-9:
        raise RuntimeError(f"History term is not (history14_exp7_c - 20) / 5: {model}")
    frame["session_hash"] = rows.session_hash.to_numpy()
    frame["anchor_day"] = as_day(rows.history_anchor_date)
    frame["history14_exp7_c"] = rows.history14_exp7_c.to_numpy()
    return frame


def ew_columns(frame, drop_prefixes=("year_",), drop=()):
    skip = {"user_hash", "y", "session_hash", "anchor_day", "history14_exp7_c"} | set(drop)
    return [c for c in frame.columns if c not in skip and not c.startswith(drop_prefixes) and not c.startswith("aux_")]


def ew_fit(frame, columns, groups, fid):
    fit = eb.fit(frame["y"].to_numpy(float), frame[columns], groups, frame.user_hash.to_numpy(), None, {"id": fid, "outcome": "y"}, CONFIG)
    log(fid, "rows", fit.diagnostics["sessions"], "rank", fit.diagnostics["rank"])
    return fit


def history_rows(fit, terms, anchors, knots_key, info):
    rows = []
    for term in terms:
        for label in LABELS:
            delta = spline_delta(anchors[label], anchors["P50"], knots_key)
            v = np.zeros(len(fit.names))
            for c, value in delta.items():
                v[fit.names.index(f"{term}:{c}")] = value
            res = en.linear_contrast(fit, v)
            rows.append({**info, "model_id": fit.spec["id"], "history_term": term, "quantity": "modification_per_5C",
                         "target_label": label, **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")}})
        res = en.linear_contrast(fit, unit_vector(fit, term))
        rows.append({**info, "model_id": fit.spec["id"], "history_term": term, "quantity": "level_per_5C_at_current_20C",
                     "target_label": "", **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")}})
    return rows


def add_history_terms(frame, terms, dcols=("D1", "D2")):
    for term in terms:
        for c in dcols:
            frame[f"{term}:{c}"] = frame[term].to_numpy() * frame[c].to_numpy()
    return frame


def lag_matrix(model, frame):
    source = "h2_lag_values.parquet" if model == "EW14_H2" else "behaviour_lag_values.parquet"
    lags = pd.read_parquet(EWP / source)
    lags = frame[["session_hash"]].merge(lags, on="session_hash", how="left", validate="one_to_one")
    return lags[[f"lag{k:02d}_daily_max_c" for k in range(1, 15)]].to_numpy(float)


def weighted_mean(values, weights):
    finite = np.isfinite(values)
    w = np.where(finite, weights[None, :], 0.0)
    return np.where(w.sum(axis=1) > 0, np.nansum(np.where(finite, values, 0.0) * w, axis=1) / w.sum(axis=1), np.nan)


def fitness_index(physio, h2_fit):
    """Mean segment heart rate minus the speed-spline part of the H2 fit, over each runner's sessions 28 to 42 days earlier
    with session temperature below its P50."""
    basis = en.restricted_cubic_basis(physio.speed_lag60.to_numpy(float), np.asarray(CONFIG["speed_knots"], float))
    beta = np.array([h2_fit.beta[h2_fit.names.index(n)] for n in ("speed_rcs1", "speed_rcs2")])
    residual = physio.hr_lag60.to_numpy(float) - basis @ beta
    cool = (physio.temp_c_10km.to_numpy(float) < SESSION["P50"]).astype(float)
    days = as_day(physio.local_date).astype("int64")
    index = np.full(len(physio), np.nan)
    for _, idx in physio.groupby("user_hash").indices.items():
        order = idx[np.argsort(days[idx], kind="stable")]
        d = days[order]
        cs = np.concatenate([[0.0], np.cumsum(residual[order] * cool[order])])
        cq = np.concatenate([[0.0], np.cumsum(cool[order])])
        lo = np.searchsorted(d, d - 42, side="left")
        hi = np.searchsorted(d, d - 28, side="right")
        count = cq[hi] - cq[lo]
        index[order] = np.where(count > 0, (cs[hi] - cs[lo]) / np.maximum(count, 1), np.nan)
    return index


def stage_a5():
    mc.use_column(3)
    sessions, _ = load_main()
    year_month = sessions.set_index("session_hash").year_month_local.astype(str)
    registered = pd.read_csv(R3 / "outputs/history_contrasts.csv", float_precision="round_trip")
    levels3 = pd.read_csv(R3 / "outputs/history_levels.csv", float_precision="round_trip")
    daily = pd.read_parquet(EW / "private/behaviour_daily_weighted.parquet", columns=["user_hash", "history_anchor_date", "daily_max_c"])
    daily["day"] = as_day(daily.history_anchor_date)
    series = daily.set_index(["user_hash", "day"]).daily_max_c
    physio, _ = load_physio()
    h2_saved = mc.read_private("fits_physio.pkl")["fits"][H2]
    rows, checks, notes = [], {}, {}
    for model in ("EW14_H2", "EW14_H1"):
        knots = "session_temp_rcs3" if model == "EW14_H2" else None
        reg = registered.loc[registered.model_id.eq(model)]
        anchors = {"P50": float(reg.reference_c.iloc[0]), **{r.target_label: float(r.target_c) for r in reg.itertuples()}}
        frame = ew_frame(model)
        runner = frame.user_hash.to_numpy()
        base_cols = ew_columns(frame)
        base = ew_fit(frame, base_cols, runner, f"{model}_col3")
        # Reproduction of round 3.
        for r in reg.itertuples():
            delta = spline_delta(r.target_c, r.reference_c, knots)
            v = np.zeros(len(base.names))
            for c, value in delta.items():
                v[base.names.index(f"H:{c}")] = value
            checks[f"{model}@{r.target_label}"] = abs(en.linear_contrast(base, v)["estimate"] - float(r.estimate))
        checks[f"{model}@level"] = abs(en.linear_contrast(base, unit_vector(base, "H"))["estimate"]
                                       - float(levels3.loc[levels3.model_id.eq(model), "estimate"].iloc[0]))
        if max(v for k, v in checks.items() if k.startswith(model)) > 1e-8:
            raise RuntimeError(f"Round-3 history estimates not reproduced: {checks}")
        info = lambda check, sample: {"check": check, "history_model": model, **mc.public_totals(sample.assign(user_hash=sample.user_hash))}
        rows += history_rows(base, ["H"], anchors, knots, {"check": "round-3 column (3), reproduced", "history_model": model,
                                                           **mc.public_totals(frame)})
        # A5a: runner-by-year-month effects in place of runner effects and the seasonal pairs.
        ym = frame.session_hash.map(year_month)
        if ym.isna().any():
            raise RuntimeError("Session without a year-month")
        groups = (frame.user_hash.astype(str) + "|" + ym.astype(str)).to_numpy()
        fa = ew_fit(frame, ew_columns(frame, ("year_", "season_")), groups, f"{model}_runner_month")
        rows += history_rows(fa, ["H"], anchors, knots, info("A5a runner-by-year-month effects", frame))
        # A5b: lag 1 against the weighted mean of lags 2 to 14.
        lags = lag_matrix(model, frame)
        full = weighted_mean(lags, HISTORY_WEIGHTS)
        recon = np.nanmax(np.abs(full - frame.history14_exp7_c.to_numpy()))
        notes[f"{model}_history_reconstruction_max_abs_c"] = float(recon)
        if not recon < 1e-6:
            raise RuntimeError(f"Weighted history not reconstructed from its lags: {recon}")
        split = frame.assign(L1=(lags[:, 0] - 20) / 5, L2_14=(weighted_mean(lags[:, 1:], HISTORY_WEIGHTS[1:]) - 20) / 5)
        split = split.loc[np.isfinite(split[["L1", "L2_14"]].to_numpy(float)).all(axis=1)].reset_index(drop=True)
        split = add_history_terms(split, ["L1", "L2_14"])
        cols = ew_columns(split, drop=("H", "H:D1", "H:D2"))
        fb = ew_fit(split, cols, split.user_hash.to_numpy(), f"{model}_lag1_split")
        rows += history_rows(fb, ["L1", "L2_14"], anchors, knots, info("A5b lag 1 and lags 2-14", split))
        same = ew_fit(split, ew_columns(split, drop=("L1", "L2_14", "L1:D1", "L1:D2", "L2_14:D1", "L2_14:D2")), split.user_hash.to_numpy(), f"{model}_col3_split_sample")
        rows += history_rows(same, ["H"], anchors, knots, info("A5b weighted history, same sample", split))
        # A5c: four weekly means over lags 1 to 28.
        more = np.column_stack([series.reindex(pd.MultiIndex.from_arrays([frame.user_hash.to_numpy(), frame.anchor_day.to_numpy() - np.timedelta64(k, "D")])).to_numpy(float)
                                for k in range(1, 29)])
        both = np.isfinite(more[:, :14]) & np.isfinite(lags)
        notes[f"{model}_lags_1_14_agreement_max_abs_c"] = float(np.abs(more[:, :14][both] - lags[both]).max())
        weekly = frame.assign(**{f"W{j + 1}": (more[:, 7 * j:7 * j + 7].mean(axis=1) - 20) / 5 for j in range(4)})
        weekly = weekly.loc[np.isfinite(more).all(axis=1)].reset_index(drop=True)
        weekly = add_history_terms(weekly, ["W1", "W2", "W3", "W4"])
        wterms = [f"W{j}" for j in range(1, 5)]
        cols = ew_columns(weekly, drop=("H", "H:D1", "H:D2"))
        fc = ew_fit(weekly, cols, weekly.user_hash.to_numpy(), f"{model}_weekly_28")
        rows += history_rows(fc, wterms, anchors, knots, info("A5c weekly means over lags 1-28", weekly))
        same = ew_fit(weekly, ew_columns(weekly, drop=tuple(wterms) + tuple(f"{w}:{c}" for w in wterms for c in ("D1", "D2"))),
                      weekly.user_hash.to_numpy(), f"{model}_col3_weekly_sample")
        rows += history_rows(same, ["H"], anchors, knots, info("A5c weighted history, same sample", weekly))
        # A5d: time-varying fitness (fixed-speed model only).
        if model == "EW14_H2":
            index = pd.Series(fitness_index(physio, h2_saved), index=physio.session_hash)
            fit_frame = frame.assign(aux_fitness=frame.session_hash.map(index).to_numpy(float))
            fit_frame = fit_frame.loc[np.isfinite(fit_frame.aux_fitness)].reset_index(drop=True)
            cols = ew_columns(fit_frame)
            f0 = ew_fit(fit_frame, cols, fit_frame.user_hash.to_numpy(), f"{model}_fitness_sample")
            fit_frame["fitness_index"] = fit_frame.aux_fitness
            f1 = ew_fit(fit_frame, cols + ["fitness_index"], fit_frame.user_hash.to_numpy(), f"{model}_fitness_index")
            rows += history_rows(f0, ["H"], anchors, knots, info("A5d without fitness index, same sample", fit_frame))
            rows += history_rows(f1, ["H"], anchors, knots, info("A5d with fitness index", fit_frame))
            coef = en.linear_contrast(f1, unit_vector(f1, "fitness_index"))
            notes["A5d_fitness_index_coefficient_per_beat"] = {k: coef[k] for k in ("estimate", "ci_low", "ci_high", "p_value")}
            notes["A5d_share_of_history_rows_with_index"] = float(len(fit_frame) / len(frame))
    write_public("outputs/a5_history.csv", pd.DataFrame(rows))
    write_public("outputs/a5_notes.json", {**notes, "round3_reproduction_max_abs": max(checks.values())})
    manifest("a5", {"round3_reproduction_max_abs": max(checks.values())})
    show = pd.DataFrame(rows)
    log("\n" + show[["check", "history_model", "history_term", "quantity", "target_label", "estimate", "ci_low", "ci_high", "p_value"]].round(3).to_string(index=False))
    log(notes, "reproduction", max(checks.values()))


def stage_a5_fitness_h2():
    """A5d for the fixed-speed model itself (no history): H2 with and without the fitness index on one sample."""
    mc.use_column(3)
    physio, _ = load_physio()
    h2_saved = mc.read_private("fits_physio.pkl")["fits"][H2]
    f, _ = mc.fit_model(physio, SPECS[H2])
    reproduce(f, h2_saved, H2)
    physio["fitness_index"] = fitness_index(physio, h2_saved)
    ok = physio.loc[np.isfinite(physio.fitness_index)].reset_index(drop=True)
    modified = dict(SPECS[H2], id="h2_fitness_index", extra_controls=list(SPECS[H2]["extra_controls"]) + ["fitness_index"],
                    label="Fixed-speed heart rate, fitness index added")
    f0, f1, rows = compare_fits(ok, SPECS[H2], modified, "A5d fitness index")
    coef = contrast_row(f1, unit_vector(f1, "fitness_index"), check="A5d fitness index", term="fitness_index (per beat)")
    write_public("outputs/a5_fitness_h2.csv", pd.DataFrame(rows + [coef]))
    manifest("a5_fitness_h2", {"share_with_index": float(len(ok) / len(physio))})
    log("\n" + pd.DataFrame(rows)[["target_label", "version", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))
    log(coef["estimate"], coef["ci_low"], coef["ci_high"], "share", len(ok) / len(physio))


def stage_a5_season():
    mc.use_column(3)
    physio, _ = load_physio()
    month = pd.to_datetime(pd.Series(physio.local_date.to_numpy(dtype=object))).dt.month.to_numpy()
    shifted = np.where(physio.geo_mean_y.to_numpy(float) < 0, (month + 5) % 12 + 1, month)
    physio["warm_part"] = np.select([np.isin(shifted, (5, 6)), shifted == 7, np.isin(shifted, (8, 9))], ["early", "middle", "late"], "")
    warm = physio.loc[physio.warm_part.ne("")].reset_index(drop=True)
    fit, sample, dcols = interaction_fit(warm, SPECS[H2], "warm_part", ["early", "middle", "late"], "a5e_h2_by_warm_season_part")
    rows, test = group_contrasts(fit, sample, "warm_part", ["early", "middle", "late"], dcols, SESSION, "session_temp_rcs3",
                                 {"check": "A5e warm-season timing"})
    write_private("fits_a5_season.pkl", {"a5e": fit})
    write_public("outputs/a5_warm_season.csv", pd.DataFrame(rows))
    write_public("outputs/a5_warm_season_test.json", test)
    manifest("a5_season")
    log("\n" + pd.DataFrame(rows)[["target_label", "group_level", "sessions", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))
    log({k: test.get(k) for k in ("F_statistic", "numerator_df", "p_value")})


# ---------------------------------------------------------------- B1 and B2: model ladders for the PI's choice

LADDER = {1: (False, False, False), 2: (True, False, False), 3: (True, True, False), 4: (True, True, True)}  # controls, runner FE, year FE
BINS = [(-np.inf, 0.0, "below_0"), (0.0, 10.0, "0_10"), (10.0, 20.0, "10_20"), (20.0, 25.0, "20_25"), (25.0, 30.0, "25_30"), (30.0, np.inf, "30_plus")]
BIN_REFERENCE = "10_20"
SPORTS = {
    "any_sport": None,
    "outdoor_running": ["run"],
    "treadmill_running": ["treadmill running"],
    "outdoor_cycling": ["bike", "bike (transport)", "mountain bike"],
    "indoor_cycling": ["indoor cycling"],
    "walking_hiking": ["walk", "hiking", "fitness walking"],
    "indoor_training": ["weight training", "core stability training", "circuit training", "elliptical", "aerobics", "yoga",
                        "pilates", "gymnastics", "stair climing"],
    "swimming": ["swimming"],
    "indoor_all": ["treadmill running", "indoor cycling", "weight training", "core stability training", "circuit training",
                   "elliptical", "aerobics", "yoga", "pilates", "gymnastics", "stair climing"],
}


def ladder_fit(sample, y, exposure, column, fid, outcome, weekday=True):
    controls, runner_fe, year_fe = LADDER[column]
    parts = [exposure.reset_index(drop=True)]
    temporal = mc.REGISTERED_TEMPORAL(sample, CONFIG) if (controls or year_fe) else None
    if controls:
        parts.append(temporal[[c for c in temporal.columns if c.startswith("season_")]].reset_index(drop=True))
        if weekday:
            parts.append(eb.dow_controls(sample).reset_index(drop=True))
    if year_fe:
        parts.append(temporal[[c for c in temporal.columns if c.startswith("year_")]].reset_index(drop=True))
    design = pd.concat(parts, axis=1)
    groups = sample.user_hash.to_numpy() if runner_fe else np.zeros(len(sample))
    spec = {"id": fid, "outcome": outcome, "log": False, "column": column}
    fit = eb.fit(np.asarray(y, float), design, groups, sample.user_hash.to_numpy(), None, spec, CONFIG)
    log(fid, "column", column, "rows", fit.diagnostics["sessions"], "rank", fit.diagnostics["rank"])
    return fit


def ladder_row(fit, v, quantity, label, sample, y, scale, unit, **extra):
    res = en.linear_contrast(fit, v)
    totals = mc.public_totals(sample)
    controls, runner_fe, year_fe = LADDER[fit.spec["column"]]
    return {"model_id": fit.spec["id"].rsplit("_c", 1)[0], "outcome": fit.spec["outcome"], "quantity": quantity,
            "target_label": label, "column": fit.spec["column"], **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")},
            **{f"display_{k}": (scale * res[k] if res[k] is not None else None) for k in ("estimate", "ci_low", "ci_high")},
            "display_unit": unit, "units": totals["sessions"], "runners": totals["runners"], "outcome_mean": float(np.mean(y)),
            "controls": controls, "runner_fe": runner_fe, "year_fe": year_fe, "se_type": "runner-clustered CR1, t(G-1)", **extra}


def panel_with_series():
    """Registered participation panel with the usual-cell daily maximum on days t-7 to t+3."""
    panel = load_panel()
    daily = pd.read_parquet(EW / "private/behaviour_daily_weighted.parquet", columns=["user_hash", "history_anchor_date", "daily_max_c"])
    daily["day"] = as_day(daily.history_anchor_date)
    series = daily.set_index(["user_hash", "day"]).daily_max_c
    day = as_day(panel.local_date)
    users = panel.user_hash.to_numpy()
    for k in range(-3, 8):
        name = f"tmax_lag{k}" if k >= 0 else f"tmax_lead{-k}"
        panel[name] = series.reindex(pd.MultiIndex.from_arrays([users, day - np.timedelta64(k, "D")])).to_numpy(float)
    both = np.isfinite(panel.tmax_lag0) & np.isfinite(panel.day_max_c)
    agreement = float(np.abs(panel.tmax_lag0[both] - panel.day_max_c[both]).max())
    return panel, agreement


def stage_b1_daily():
    panel, agreement = panel_with_series()
    if agreement > 1e-6:
        raise RuntimeError(f"Usual-cell series differs from the panel's daily maximum: {agreement}")
    names = [f"tmax_lead{k}" for k in (3, 2, 1)] + [f"tmax_lag{k}" for k in range(0, 8)]
    sample = panel.loc[np.isfinite(panel[names].to_numpy(float)).all(axis=1)].reset_index(drop=True)
    exposure = pd.concat([eb.exposure_basis(sample[n], "rcs3", CONFIG, prefix=n.replace("tmax_", "") + "_D") for n in names], axis=1)
    y = sample.run.to_numpy(float)
    rows, fits = [], {}
    for column in LADDER:
        fit = ladder_fit(sample, y, exposure, column, f"b1_daily_dlnm_c{column}", "run")
        fits[column] = fit
        for label in LABELS:
            delta = spline_delta(DAILY[label], DAILY["P50"])
            def vector(prefixes):
                v = np.zeros(len(fit.names))
                for p in prefixes:
                    for c, value in delta.items():
                        v[fit.names.index(f"{p}_{c}")] = value
                return v
            for quantity, prefixes in (("day_0", ["lag0"]), ("days_1_to_7", [f"lag{k}" for k in range(1, 8)]),
                                       ("cumulative_days_0_to_7", [f"lag{k}" for k in range(0, 8)]),
                                       ("leads_1_to_3_sum", [f"lead{k}" for k in (1, 2, 3)])):
                rows.append(ladder_row(fit, vector(prefixes), quantity, label, sample, y, 100.0, "percentage points"))
        test = en.joint_test(fit, np.vstack([unit_vector(fit, f"lead{k}_D{i}") for k in (1, 2, 3) for i in (1, 2)]), "leads_jointly_zero")
        rows.append({"model_id": "b1_daily_dlnm", "outcome": "run", "quantity": "leads_joint_test", "column": column,
                     "F_statistic": test.get("F_statistic"), "numerator_df": test.get("numerator_df"), "p_value": test.get("p_value")})
    write_private("fits_b1_daily.pkl", fits)
    write_public("outputs/b1_daily_ladder.csv", pd.DataFrame(rows))
    manifest("b1_daily", {"usual_cell_series_agreement_max_abs_c": agreement})
    show = pd.DataFrame(rows)
    show = show.loc[show.target_label.eq("P95") | show.quantity.eq("leads_joint_test")]
    log("\n" + show[["quantity", "column", "display_estimate", "display_ci_low", "display_ci_high", "p_value"]].round(3).to_string(index=False))


def bin_counts(values):
    out = {}
    for low, high, name in BINS:
        if name != BIN_REFERENCE:
            out[f"bin_{name}"] = ((values >= low) & (values < high)).astype(float)
    return pd.DataFrame(out)


def metadata_days(panel_users, zone):
    meta = pd.read_parquet(PROJECT / "data/interim/stage1b_metadata_history.parquet",
                           columns=["user_hash", "sport", "start_utc", "metadata_signature_redundant"])
    plausible = np.isfinite(meta.start_utc) & meta.start_utc.between(946684800, 1514764800)  # 2000-01-01 to 2018-01-01 UTC
    meta = meta.loc[meta.user_hash.isin(panel_users) & ~meta.metadata_signature_redundant.astype(bool) & plausible]
    meta = meta.reset_index(drop=True)
    meta["date_key"] = mc.local_dates(meta, zone)
    return meta


def stage_b1_weekly():
    sessions, _ = load_main()
    panel = load_panel()
    modal, zone = runner_zone(sessions)
    iso = pd.to_datetime(panel.local_date).dt.isocalendar()
    panel["week"] = iso.year.astype(str).to_numpy() + "-" + iso.week.astype(str).str.zfill(2).to_numpy()
    # Recorded heart-rate runs: minutes and kilometres by runner and local date (analysis sessions).
    s = sessions.assign(date_key=pd.to_datetime(sessions.local_date).dt.strftime("%Y-%m-%d"))
    by_day = s.groupby(["user_hash", "date_key"]).agg(minutes=("duration_minutes", "sum"), km=("gps_distance_km", "sum")).reset_index()
    panel = panel.merge(by_day, on=["user_hash", "date_key"], how="left", validate="one_to_one")
    panel[["minutes", "km"]] = panel[["minutes", "km"]].fillna(0.0)
    meta = metadata_days(set(panel.user_hash), zone)
    any_counts = meta.groupby(["user_hash", "date_key"]).size().rename("any_workouts").reset_index()
    panel = panel.merge(any_counts, on=["user_hash", "date_key"], how="left", validate="one_to_one")
    panel["any_workouts"] = panel.any_workouts.fillna(0.0)
    bins = bin_counts(panel.day_max_c.to_numpy(float))
    panel = pd.concat([panel, bins], axis=1)
    weeks = panel.groupby(["user_hash", "week"]).agg(
        days=("run", "size"), runs=("run", "sum"), minutes=("minutes", "sum"), km=("km", "sum"), any_workouts=("any_workouts", "sum"),
        canonical_start_utc=("noon_utc", "mean"), geo_mean_y=("geo_mean_y", "first"),
        **{c: (c, "sum") for c in bins.columns}).reset_index()
    weeks = weeks.loc[weeks.days.eq(7)].reset_index(drop=True)
    rows, fits = [], {}
    wexposure = weeks[list(bins.columns)]
    for outcome, unit in (("runs", "runs per week"), ("minutes", "minutes per week"), ("km", "km per week"), ("any_workouts", "workouts per week")):
        y = weeks[outcome].to_numpy(float)
        for column in LADDER:
            fit = ladder_fit(weeks, y, wexposure, column, f"b1_weekly_{outcome}_c{column}", outcome, weekday=False)
            fits[(outcome, column)] = fit
            for b in bins.columns:
                rows.append(ladder_row(fit, unit_vector(fit, b), f"one_more_day_{b[4:]}_instead_of_10_20", "", weeks, y, 1.0, unit,
                                       level="runner-week"))
    # The same bins in a daily model of the heart-rate run.
    y = panel.run.to_numpy(float)
    for column in LADDER:
        fit = ladder_fit(panel, y, bins, column, f"b1_daily_bins_c{column}", "run")
        for b in bins.columns:
            rows.append(ladder_row(fit, unit_vector(fit, b), f"day_in_{b[4:]}_instead_of_10_20", "", panel, y, 1.0, "runs per day",
                                   level="runner-day"))
    write_public("outputs/b1_weekly_ladder.csv", pd.DataFrame(rows))
    manifest("b1_weekly", {"complete_runner_weeks": f">={cm.floor10(len(weeks))}"})
    show = pd.DataFrame(rows)
    show = show.loc[show.quantity.str.contains("30_plus")]
    log("\n" + show[["model_id", "quantity", "column", "display_estimate", "display_ci_low", "display_ci_high", "outcome_mean"]].round(3).to_string(index=False))


def stage_b2(part):
    sessions, _ = load_main()
    panel = load_panel()
    modal, zone = runner_zone(sessions)
    meta = metadata_days(set(panel.user_hash), zone)
    exposure = eb.exposure_basis(panel.day_max_c, "rcs3", CONFIG)
    outcomes = list(SPORTS)[part - 1::3]
    rows = []
    for outcome in outcomes:
        sports = SPORTS[outcome]
        chosen = meta if sports is None else meta.loc[meta.sport.isin(sports)]
        days = set(zip(chosen.user_hash, chosen.date_key))
        y = np.fromiter(((u, d) in days for u, d in zip(panel.user_hash, panel.date_key)), float, len(panel))
        for column in LADDER:
            fit = ladder_fit(panel, y, exposure, column, f"b2_{outcome}_c{column}", outcome)
            for label in LABELS:
                delta = spline_delta(DAILY[label], DAILY["P50"])
                v = np.array([delta.get(n, 0.0) for n in fit.names])
                rows.append(ladder_row(fit, v, "contrast", label, panel, y, 100.0, "percentage points"))
    write_public(f"outputs/b2_ladder_part{part}.csv", pd.DataFrame(rows))
    manifest(f"b2_part{part}", {"outcomes": outcomes})
    show = pd.DataFrame(rows)
    show = show.loc[show.target_label.eq("P95")]
    log("\n" + show[["model_id", "column", "display_estimate", "display_ci_low", "display_ci_high", "outcome_mean"]].round(3).to_string(index=False))


def fmt(row, digits):
    f = "{:." + str(digits) + "f}"
    return f"{f.format(row.display_estimate)} ({f.format(row.display_ci_low)} to {f.format(row.display_ci_high)})"


def stage_b_tables():
    """Markdown tables of the B1 and B2 ladders (P95 against P50, or one more day in a bin) for the PI's choice."""
    daily = pd.read_csv(ROOT / "outputs/b1_daily_ladder.csv")
    weekly = pd.read_csv(ROOT / "outputs/b1_weekly_ladder.csv")
    b2 = pd.concat([pd.read_csv(ROOT / f"outputs/b2_ladder_part{k}.csv") for k in (1, 2, 3)], ignore_index=True)
    head = "| | (1) | (2) | (3) | (4) |\n|---|---|---|---|---|\n"
    flags = ("| Controls (weekday, seasonal pairs) | No | Yes | Yes | Yes |\n| Runner fixed effects | No | No | Yes | Yes |\n"
             "| Calendar-year indicators | No | No | No | Yes |\n| Standard errors | runner CR1, t(G-1) | runner CR1, t(G-1) | runner CR1, t(G-1) | runner CR1, t(G-1) |\n")
    out = ["# Model ladders of B1 and B2 (round 4)\n",
           "Estimates with 95% runner-clustered CR1 confidence intervals. Each row uses one common sample across the four columns.\n",
           "## B1, daily distributed lags: heart-rate run on day t, daily maximum P95 against P50 on each day (percentage points)\n", head]
    p95 = daily.loc[daily.target_label.eq("P95")]
    for quantity, label in (("day_0", "Same day"), ("days_1_to_7", "Days 1 to 7 after (sum)"),
                            ("cumulative_days_0_to_7", "Cumulative, days 0 to 7"), ("leads_1_to_3_sum", "Days 1 to 3 before (sum)")):
        sub = p95.loc[p95.quantity.eq(quantity)].sort_values("column")
        out.append(f"| {label} | " + " | ".join(fmt(r, 2) for r in sub.itertuples()) + " |\n")
    tests = daily.loc[daily.quantity.eq("leads_joint_test")].sort_values("column")
    out.append("| Leads, joint test p | " + " | ".join(f"{p:.3f}" for p in tests.p_value) + " |\n")
    meta = p95.iloc[0]
    out.append(f"| Runner-days; runners; mean | {meta.units}; {meta.runners}; {meta.outcome_mean:.3f} | | | |\n")
    out.append(flags)
    out.append("\n## B1, weekly totals: one more day at 30 C or more instead of 10-20 C\n\n" + head)
    for model, label, digits in (("b1_weekly_runs", "Heart-rate runs per week", 3), ("b1_weekly_minutes", "Minutes run per week", 2),
                                 ("b1_weekly_km", "Kilometres run per week", 2), ("b1_weekly_any_workouts", "Workouts of any sport per week", 3),
                                 ("b1_daily_bins", "Heart-rate run on the day (daily model, same bins)", 3)):
        sub = weekly.loc[weekly.model_id.eq(model) & weekly.quantity.str.contains("30_plus")].sort_values("column")
        out.append(f"| {label} | " + " | ".join(fmt(r, digits) for r in sub.itertuples()) + f" |\n")
        r = sub.iloc[0]
        out.append(f"| (units; runners; mean) | {r.units}; {r.runners}; {r.outcome_mean:.3f} | | | |\n")
    out.append(flags)
    out.append("\n## B2, at least one workout on the day, daily maximum P95 against P50 (percentage points)\n\n" + head)
    labels = {"any_sport": "Any sport", "outdoor_running": "Outdoor running (any record)", "treadmill_running": "Treadmill running",
              "outdoor_cycling": "Outdoor cycling", "indoor_cycling": "Indoor cycling", "walking_hiking": "Walking and hiking",
              "indoor_training": "Indoor training", "swimming": "Swimming", "indoor_all": "All indoor sessions"}
    p95 = b2.loc[b2.target_label.eq("P95")]
    for outcome, label in labels.items():
        sub = p95.loc[p95.outcome.eq(outcome)].sort_values("column")
        out.append(f"| {label} (mean {sub.outcome_mean.iloc[0]:.3f}) | " + " | ".join(fmt(r, 2) for r in sub.itertuples()) + " |\n")
    r = p95.iloc[0]
    out.append(f"| Runner-days; runners | {r.units}; {r.runners} | | | |\n")
    out.append(flags)
    text = "".join(out)
    write_public("outputs/b_ladder_tables.md", text)
    log("\n" + text)


# ---------------------------------------------------------------- B1 and B2: checks agreed after the PI chose column (3)

CHECK_SPORTS = {**SPORTS, "cycling_transport": ["bike (transport)"], "cycling_recreation": ["bike", "mountain bike"]}
SPLIT_ONLY = ("cycling_transport", "cycling_recreation")
LOCAL_SHARE = 0.8
DLNM_NAMES = [f"tmax_lead{k}" for k in (3, 2, 1)] + [f"tmax_lag{k}" for k in range(0, 8)]


def col3_design(sample, exposure, weekday=True, runner_month=False):
    parts = [exposure.reset_index(drop=True)]
    if not runner_month:
        temporal = mc.REGISTERED_TEMPORAL(sample, CONFIG)
        parts.append(temporal[[c for c in temporal.columns if c.startswith("season_")]].reset_index(drop=True))
    if weekday:
        parts.append(eb.dow_controls(sample).reset_index(drop=True))
    return pd.concat(parts, axis=1)


def check_fit(sample, y, exposure, fid, outcome, variant, weekday=True, month_key="year_month_local", date_key="date_key"):
    runner_month = variant == "runner_by_year_month"
    design = col3_design(sample, exposure, weekday, runner_month)
    if runner_month:
        groups = (sample.user_hash.astype(str) + "|" + sample[month_key].astype(str)).to_numpy()
    else:
        groups = sample.user_hash.to_numpy()
    cluster2 = sample[date_key].astype(str).to_numpy() if variant == "two_way_runner_date" else None
    spec = {"id": fid, "outcome": outcome, "log": False, "variant": variant}
    fit = eb.fit(np.asarray(y, float), design, groups, sample.user_hash.to_numpy(), cluster2, spec, CONFIG)
    log(fid, variant, "rows", fit.diagnostics["sessions"], "rank", fit.diagnostics["rank"])
    return fit


def check_row(fit, v, quantity, label, sample, y, scale, unit, family, check):
    res = en.linear_contrast(fit, v)
    totals = mc.public_totals(sample)
    return {"family": family, "check": check, "model_id": fit.spec["id"], "outcome": fit.spec["outcome"], "quantity": quantity,
            "target_label": label, **{k: res[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")},
            **{f"display_{k}": (scale * res[k] if res[k] is not None else None) for k in ("estimate", "ci_low", "ci_high")},
            "display_unit": unit, "units": totals["sessions"], "runners": totals["runners"], "outcome_mean": float(np.mean(y)),
            "variance": "two-way runner and date CR1" if fit.spec["variant"] == "two_way_runner_date" else "runner-clustered CR1"}


def local_runners(sessions):
    modal = mc.usual_cell(sessions)
    at = sessions.cell_10km.eq(sessions.user_hash.map(modal))
    share = at.groupby(sessions.user_hash).mean()
    return set(share.index[share >= LOCAL_SHARE])


def dlnm_rows(fit, sample, y, check, rows):
    for label in LABELS:
        delta = spline_delta(DAILY[label], DAILY["P50"])

        def vector(prefixes):
            v = np.zeros(len(fit.names))
            for p in prefixes:
                for c, value in delta.items():
                    v[fit.names.index(f"{p}_{c}")] = value
            return v
        for quantity, prefixes in (("day_0", ["lag0"]), ("days_1_to_7", [f"lag{k}" for k in range(1, 8)]),
                                   ("cumulative_days_0_to_7", [f"lag{k}" for k in range(0, 8)]),
                                   ("leads_1_to_3_sum", [f"lead{k}" for k in (1, 2, 3)])):
            rows.append(check_row(fit, vector(prefixes), quantity, label, sample, y, 100.0, "percentage points", "B1 daily", check))
    test = en.joint_test(fit, np.vstack([unit_vector(fit, f"lead{k}_D{i}") for k in (1, 2, 3) for i in (1, 2)]), "leads_jointly_zero")
    rows.append({"family": "B1 daily", "check": check, "model_id": fit.spec["id"], "outcome": fit.spec["outcome"],
                 "quantity": "leads_joint_test", "F_statistic": test.get("F_statistic"), "numerator_df": test.get("numerator_df"),
                 "p_value": test.get("p_value")})


def stage_b1_checks_daily():
    sessions, _ = load_main()
    _, zone = runner_zone(sessions)
    panel, agreement = panel_with_series()
    keep = np.isfinite(panel[DLNM_NAMES].to_numpy(float)).all(axis=1)
    sample = panel.loc[keep].reset_index(drop=True)
    exposure = pd.concat([eb.exposure_basis(sample[n], "rcs3", CONFIG, prefix=n.replace("tmax_", "") + "_D") for n in DLNM_NAMES], axis=1)
    y = sample.run.to_numpy(float)
    rows = []
    f3 = check_fit(sample, y, exposure, "b1_daily_dlnm", "run", "column_3")
    if not mc.same_fit(f3, read_private("fits_b1_daily.pkl")[3]):
        raise RuntimeError("Column (3) of the B1 daily ladder not reproduced")
    dlnm_rows(f3, sample, y, "column (3)", rows)
    dlnm_rows(check_fit(sample, y, exposure, "b1_daily_dlnm", "run", "runner_by_year_month"), sample, y, "runner-by-year-month effects", rows)
    dlnm_rows(check_fit(sample, y, exposure, "b1_daily_dlnm", "run", "two_way_runner_date"), sample, y, "two-way clustering, runner and date", rows)
    local = sample.user_hash.isin(local_runners(sessions)).to_numpy()
    sub, xsub, ysub = sample.loc[local].reset_index(drop=True), exposure.loc[local].reset_index(drop=True), y[local]
    dlnm_rows(check_fit(sub, ysub, xsub, "b1_daily_dlnm_local", "run", "column_3"), sub, ysub, "column (3), runners at least 80% at the usual cell", rows)
    # Any recorded run, with or without heart rate (main_col3.stage_robust_hr).
    meta = pd.read_parquet(PROJECT / "data/interim/stage1b_metadata_history.parquet",
                           columns=["session_hash", "user_hash", "start_utc", "eligible_recorded_running_history"])
    runs = meta.loc[meta.eligible_recorded_running_history & meta.user_hash.isin(set(sample.user_hash))].reset_index(drop=True)
    runs["date_key"] = mc.local_dates(runs, zone)
    any_run = set(zip(runs.user_hash, runs.date_key))
    y_any = np.maximum(y, np.fromiter(((u, d) in any_run for u, d in zip(sample.user_hash, sample.date_key)), float, len(sample)))
    dlnm_rows(check_fit(sample, y_any, exposure, "b1_daily_dlnm_any_run", "run_any_recorded", "column_3"), sample, y_any,
              "column (3), any recorded run", rows)
    write_public("outputs/b1_checks_daily.csv", pd.DataFrame(rows))
    manifest("b1_checks_daily", {"local_runner_share_rule": LOCAL_SHARE, "local_runners": cm.public_count(int(sub.user_hash.nunique()))})
    show = pd.DataFrame(rows)
    show = show.loc[show.target_label.eq("P95") & show.quantity.isin(["day_0", "cumulative_days_0_to_7"])]
    log("\n" + show[["check", "quantity", "display_estimate", "display_ci_low", "display_ci_high", "outcome_mean"]].round(3).to_string(index=False))


def weekly_frame(sessions, panel, zone):
    """Runner by local ISO week with seven panel days (as stage_b1_weekly), with the month of the week's Thursday."""
    iso = pd.to_datetime(panel.local_date).dt.isocalendar()
    panel = panel.copy()
    panel["week"] = iso.year.astype(str).to_numpy() + "-" + iso.week.astype(str).str.zfill(2).to_numpy()
    s = sessions.assign(date_key=pd.to_datetime(sessions.local_date).dt.strftime("%Y-%m-%d"))
    by_day = s.groupby(["user_hash", "date_key"]).agg(minutes=("duration_minutes", "sum"), km=("gps_distance_km", "sum")).reset_index()
    panel = panel.merge(by_day, on=["user_hash", "date_key"], how="left", validate="one_to_one")
    panel[["minutes", "km"]] = panel[["minutes", "km"]].fillna(0.0)
    bins = bin_counts(panel.day_max_c.to_numpy(float))
    panel = pd.concat([panel, bins], axis=1)
    weeks = panel.groupby(["user_hash", "week"]).agg(
        days=("run", "size"), runs=("run", "sum"), minutes=("minutes", "sum"), km=("km", "sum"),
        canonical_start_utc=("noon_utc", "mean"), geo_mean_y=("geo_mean_y", "first"),
        **{c: (c, "sum") for c in bins.columns}).reset_index()
    weeks = weeks.loc[weeks.days.eq(7)].reset_index(drop=True)
    weeks["year_month_local"] = pd.to_datetime(weeks.canonical_start_utc, unit="s", utc=True).dt.strftime("%Y-%m")
    return weeks, list(bins.columns)


def stage_b1_checks_weekly():
    sessions, _ = load_main()
    _, zone = runner_zone(sessions)
    weeks, bins = weekly_frame(sessions, load_panel(), zone)
    ladder = pd.read_csv(ROOT / "outputs/b1_weekly_ladder.csv", float_precision="round_trip")
    local = weeks.user_hash.isin(local_runners(sessions)).to_numpy()
    rows = []
    for outcome, unit in (("runs", "runs per week"), ("minutes", "minutes per week"), ("km", "km per week")):
        y = weeks[outcome].to_numpy(float)
        exposure = weeks[bins]
        jobs = [("column (3)", weeks, y, exposure, "column_3"),
                ("runner-by-year-month effects", weeks, y, exposure, "runner_by_year_month"),
                ("two-way clustering, runner and week", weeks, y, exposure, "two_way_runner_date"),
                ("column (3), runners at least 80% at the usual cell", weeks.loc[local].reset_index(drop=True), y[local],
                 exposure.loc[local].reset_index(drop=True), "column_3")]
        for check, sample, yy, xx, variant in jobs:
            fit = check_fit(sample, yy, xx, f"b1_weekly_{outcome}", outcome, variant, weekday=False, date_key="week")
            for b in ("bin_25_30", "bin_30_plus"):
                rows.append(check_row(fit, unit_vector(fit, b), f"one_more_day_{b[4:]}_instead_of_10_20", "", sample, yy, 1.0, unit, "B1 weekly", check))
            if check == "column (3)":
                old = float(ladder.loc[ladder.model_id.eq(f"b1_weekly_{outcome}") & ladder.column.eq(3) &
                                       ladder.quantity.eq("one_more_day_30_plus_instead_of_10_20"), "estimate"].iloc[0])
                if abs(rows[-1]["estimate"] - old) > 1e-8:
                    raise RuntimeError(f"Column (3) of the weekly ladder not reproduced: {outcome}")
    write_public("outputs/b1_checks_weekly.csv", pd.DataFrame(rows))
    manifest("b1_checks_weekly")
    show = pd.DataFrame(rows)
    show = show.loc[show.quantity.str.contains("30_plus")]
    log("\n" + show[["model_id", "check", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))


def stage_b2_checks(part):
    sessions, _ = load_main()
    panel = load_panel()
    _, zone = runner_zone(sessions)
    meta = metadata_days(set(panel.user_hash), zone)
    exposure = eb.exposure_basis(panel.day_max_c, "rcs3", CONFIG)
    ladder = pd.concat([pd.read_csv(ROOT / f"outputs/b2_ladder_part{k}.csv", float_precision="round_trip") for k in (1, 2, 3)])
    local = panel.user_hash.isin(local_runners(sessions)).to_numpy()
    outcomes = list(CHECK_SPORTS)[part - 1::4]
    rows = []
    for outcome in outcomes:
        sports = CHECK_SPORTS[outcome]
        chosen = meta if sports is None else meta.loc[meta.sport.isin(sports)]
        days = set(zip(chosen.user_hash, chosen.date_key))
        y = np.fromiter(((u, d) in days for u, d in zip(panel.user_hash, panel.date_key)), float, len(panel))
        jobs = [("column (3)", panel, y, exposure, "column_3")]
        if outcome not in SPLIT_ONLY:
            jobs += [("runner-by-year-month effects", panel, y, exposure, "runner_by_year_month"),
                     ("two-way clustering, runner and date", panel, y, exposure, "two_way_runner_date"),
                     ("column (3), runners at least 80% at the usual cell", panel.loc[local].reset_index(drop=True), y[local],
                      exposure.loc[local].reset_index(drop=True), "column_3")]
        for check, sample, yy, xx, variant in jobs:
            fit = check_fit(sample, yy, xx, f"b2_{outcome}", outcome, variant)
            for label in LABELS:
                delta = spline_delta(DAILY[label], DAILY["P50"])
                v = np.array([delta.get(n, 0.0) for n in fit.names])
                rows.append(check_row(fit, v, "contrast", label, sample, yy, 100.0, "percentage points", "B2", check))
                if check == "column (3)" and outcome not in SPLIT_ONLY:
                    old = float(ladder.loc[ladder.outcome.eq(outcome) & ladder.column.eq(3) & ladder.target_label.eq(label), "estimate"].iloc[0])
                    if abs(rows[-1]["estimate"] - old) > 1e-8:
                        raise RuntimeError(f"Column (3) of the B2 ladder not reproduced: {outcome}")
    write_public(f"outputs/b2_checks_part{part}.csv", pd.DataFrame(rows))
    manifest(f"b2_checks_part{part}", {"outcomes": outcomes})
    show = pd.DataFrame(rows)
    show = show.loc[show.target_label.eq("P95")]
    log("\n" + show[["outcome", "check", "display_estimate", "display_ci_low", "display_ci_high"]].round(3).to_string(index=False))


def stage_b_checks_tables():
    daily = pd.read_csv(ROOT / "outputs/b1_checks_daily.csv")
    weekly = pd.read_csv(ROOT / "outputs/b1_checks_weekly.csv")
    b2 = pd.concat([pd.read_csv(ROOT / f"outputs/b2_checks_part{k}.csv") for k in (1, 2, 3, 4)], ignore_index=True)
    out = ["# Checks of B1 and B2 under column (3) (round 4)\n\n",
           "P95 against P50 (daily models) or one more day at 30 C or more (weekly), with 95% intervals. Column (3): seasonal pairs, "
           "weekday indicators and runner fixed effects, runner-clustered CR1.\n\n",
           "## B1, daily distributed lags (percentage points)\n\n| Check | Same day | Cumulative, days 0 to 7 | Leads, sum | Leads, joint p |\n|---|---|---|---|---|\n"]
    p95 = daily.loc[daily.target_label.eq("P95")]
    for check in daily.check.drop_duplicates():
        sub = p95.loc[p95.check.eq(check)].set_index("quantity")
        test = daily.loc[daily.check.eq(check) & daily.quantity.eq("leads_joint_test"), "p_value"].iloc[0]
        out.append(f"| {check} | {fmt(sub.loc['day_0'], 2)} | {fmt(sub.loc['cumulative_days_0_to_7'], 2)} | "
                   f"{fmt(sub.loc['leads_1_to_3_sum'], 2)} | {test:.3f} |\n")
    out.append("\n## B1, weekly totals: one more day at 30 C or more instead of 10-20 C\n\n| Check | Runs | Minutes | Kilometres |\n|---|---|---|---|\n")
    hot = weekly.loc[weekly.quantity.str.contains("30_plus")]
    for check in weekly.check.drop_duplicates():
        sub = hot.loc[hot.check.eq(check)].set_index("outcome")
        out.append(f"| {check} | {fmt(sub.loc['runs'], 3)} | {fmt(sub.loc['minutes'], 2)} | {fmt(sub.loc['km'], 2)} |\n")
    out.append("\n## B2, at least one workout on the day (percentage points)\n\n")
    checks = list(b2.check.drop_duplicates())
    out.append("| Outcome | " + " | ".join(checks) + " |\n|---|" + "---|" * len(checks) + "\n")
    p95 = b2.loc[b2.target_label.eq("P95")]
    for outcome in CHECK_SPORTS:
        cells = []
        for check in checks:
            sub = p95.loc[p95.outcome.eq(outcome) & p95.check.eq(check)]
            cells.append(fmt(sub.iloc[0], 2) if len(sub) else "")
        out.append(f"| {outcome.replace('_', ' ')} | " + " | ".join(cells) + " |\n")
    text = "".join(out)
    write_public("outputs/b_checks_tables.md", text)
    log("\n" + text)


def stage_b_figure():
    """Per-day contrasts of the chosen B1 model (column 3) for the main-text figure: each day from three days before to
    seven days after, and the running sum from the same day, at P90 and P95 against P50. Presentation of the saved fit
    only; no new model."""
    fit = read_private("fits_b1_daily.pkl")[3]
    days = [("lead3", -3), ("lead2", -2), ("lead1", -1)] + [(f"lag{k}", k) for k in range(0, 8)]
    n, g = int(fit.diagnostics["sessions"]), int(fit.diagnostics["runners"])
    rows = []
    for label in LABELS:
        delta = spline_delta(DAILY[label], DAILY["P50"])
        running = np.zeros(len(fit.names))
        for prefix, day in days:
            v = np.zeros(len(fit.names))
            for c, value in delta.items():
                v[fit.names.index(f"{prefix}_{c}")] = value
            single = en.linear_contrast(fit, v)
            row = {"model_id": "b1_daily_dlnm_c3", "target_label": label, "day_relative_to_hot_day": day,
                   **{f"day_{k}": single[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")}}
            if day >= 0:
                running = running + v
                cum = en.linear_contrast(fit, running)
                row.update({f"cumulative_{k}": cum[k] for k in ("estimate", "se", "ci_low", "ci_high", "p_value")})
            rows.append(row)
    out = pd.DataFrame(rows)
    out["units"] = "percentage points of the daily probability of a heart-rate run (estimates x 100 in display)"
    out["runner_days"] = f">={cm.floor10(n)}"
    out["runners"] = cm.public_count(g)
    write_public("outputs/b1_lag_profile.csv", out)
    manifest("b_figure")
    show = out.loc[out.target_label.eq("P95"), ["day_relative_to_hot_day", "day_estimate", "day_ci_low", "day_ci_high", "cumulative_estimate"]]
    log("\n" + (show.set_index("day_relative_to_hot_day") * 100).round(3).to_string())


STAGES = {"prep": stage_prep, "a1": stage_a1, "a1_panel": stage_a1_panel, "a1_clock": stage_a1_clock, "a2": stage_a2,
          "a4_prep": stage_a4_prep, "a4": stage_a4, "a5": stage_a5, "a5_fitness_h2": stage_a5_fitness_h2, "a5_season": stage_a5_season,
          "b1_daily": stage_b1_daily, "b1_weekly": stage_b1_weekly, "b2": stage_b2, "b_tables": stage_b_tables,
          "b1_checks_daily": stage_b1_checks_daily, "b1_checks_weekly": stage_b1_checks_weekly, "b2_checks": stage_b2_checks,
          "b_checks_tables": stage_b_checks_tables, "b_figure": stage_b_figure}
PARTED = {"a4_prep", "b2", "b2_checks"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=sorted(STAGES))
    parser.add_argument("--part", type=int, default=1)
    args = parser.parse_args()
    if args.stage in PARTED:
        STAGES[args.stage](args.part)
    else:
        STAGES[args.stage]()


if __name__ == "__main__":
    main()
