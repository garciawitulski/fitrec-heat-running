"""Model ladder with daily weather controls for the Economics & Human Biology version (30 November 2026).

Brief: code/PROMPT_estimacion_escalera.md. Behavioural outcomes only (no heart rate). Four additive columns on one
common sample per outcome; the PI chooses the main column, so nothing here selects one or runs robustness checks.
  (1) exposure only: three-knot restricted cubic spline of the daily maximum (registered knots), pooled OLS with an
      intercept;
  (2) + two annual sine-cosine pairs (hemisphere-shifted), local day-of-week indicators and the three daily weather terms
      of analysis A3 as linear terms. PI decision of 30 November 2026: total daily precipitation (mm) only; the version with
      precipitation, mean 10-m wind speed and total downward solar radiation (--weather weather3) is kept as a check;
  (3) + runner fixed effects;
  (4) + calendar-year fixed effects, additive.
Weather is taken at the session cell for session outcomes, at the usual cell on the same day for the daily panel, and as
weekly means of the daily terms for the weekly models. The fixed-hour gap adds local start-hour indicators in every
column, because they define that estimand. Inference: runner-clustered CR1 with t(G - 1), pointwise 95% intervals; the
timing component uses the joint covariance of the two gap fits.

Engine, knots, anchors, samples and the A3 weather frames are the registered ones, imported unchanged from
analyses/heat_behaviour_20261001, analyses/revision_20261104/code/main_col3.py and
analyses/revision4_20261105/code/round4.py. Nothing is written outside submission_economics_human_biology_20261130.

Run from the project root, one stage per call (each under three minutes on the desktop VM):
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage prep
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage reproduce
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage sessions --part 1   (parts 1-2)
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage daily --part 1      (parts 1-2)
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage sports --part 1     (parts 1-4)
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage weekly
  python -B submission_economics_human_biology_20261130/code/ladder_econ.py --stage tables
Add --weather weather3 to any ladder stage for the three-term version (outputs/weather3/). Public outputs are aggregates checked by assert_public; fits and row-level frames stay under private/.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import pickle
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.dont_write_bytecode = True
EHB = Path(__file__).resolve().parents[1]
PROJECT = EHB.parent
R4 = PROJECT / "analyses/revision4_20261105"
sys.path.insert(0, str(R4 / "code"))
import round4 as r4  # noqa: E402  (imports main_col3, the registered engine and the locked configuration)

mc, eb, en, a1d, cm = r4.mc, r4.eb, r4.en, r4.a1d, r4.cm
CONFIG, DAILY, LABELS, LADDER = r4.CONFIG, r4.DAILY, r4.LABELS, r4.LADDER
WEATHER3 = ["a3_precip_mm", "a3_wind_ms", "a3_rad_mj"]     # analysis A3 (Table S28)
WEATHER_SETS = {"precip": ["a3_precip_mm"], "weather3": WEATHER3, "none": ["a3_precip_mm"]}
OUTPUT_DIRS = {"precip": "outputs", "weather3": "outputs/weather3", "none": "outputs/noweather"}
USE_WEATHER = True   # False for --weather none: same precipitation-complete samples, no weather term in the design
WEATHER = list(WEATHER_SETS["precip"])   # PI decision of 30 November 2026: precipitation only in columns (2)-(4)
OUT = OUTPUT_DIRS["precip"]
STARTED = time.time()
TOL = 1e-8
FULL = R4 / "private/full_precision/outputs"   # unrounded copies of the published round-4 outputs

# PI decision of 30 November 2026: 5 degree C bins of the daily maximum are the main functional form and the spline
# becomes a robustness check. --exposure bins writes every output under outputs/bins_main/ (spline outputs unchanged).
EXPOSURE = "spline"
BIN_CUTS = [0, 5, 10, 15, 20, 25, 30]
BIN_KEYS = ["lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus"]
BIN_REF = "15_20"   # holds the median (15.40 degrees C) and is the modal bin of runs and runner-days
BIN_NAMES = {"lt0": "below 0", "0_5": "0 to 5", "5_10": "5 to 10", "10_15": "10 to 15", "15_20": "15 to 20",
             "20_25": "20 to 25", "25_30": "25 to 30", "30plus": "30 or more"}


def bin_index(values):
    """Index of the 5 degree C bin of each daily maximum (0 = below 0 ... 7 = 30 or more); -1 when not finite."""
    v = np.asarray(values, float)
    idx = np.digitize(v, BIN_CUTS, right=False)
    idx[~np.isfinite(v)] = -1
    return idx


def targets():
    return list(LABELS) if EXPOSURE == "spline" else [k for k in BIN_KEYS if k != BIN_REF]


def top_label():
    return "P95" if EXPOSURE == "spline" else "30plus"


def week_top():
    return "one_more_day_30_plus_instead_of_10_20" if EXPOSURE == "spline" else "one_more_day_30plus_instead_of_15_20"


def root():
    return "outputs" if EXPOSURE == "spline" else "outputs/bins_main"

# id, column, display unit, display transform ("level", "x100" or "pct"), family
SESSION_OUTCOMES = {
    1: [("start_minutes", "start_minutes_local", "minutes", "level"),
        ("start_before_09", "start_before_09", "percentage points", "x100"),
        ("start_after_19", "start_after_19", "percentage points", "x100")],
    2: [("day_percentile", "session_day_percentile", "percentile points", "x100"),
        ("speed", "gps_speed_median_m_s", "m/s", "level"),
        ("log_duration", "log_duration", "percent", "pct"),
        ("log_distance", "log_distance", "percent", "pct")],
}
SPORTS = {**r4.SPORTS, "cycling_recreation": ["bike", "mountain bike"], "cycling_transport": ["bike (transport)"]}


# ---------------------------------------------------------------- input and output

def log(*parts):
    print(f"[{time.time() - STARTED:6.1f}s]", *parts, flush=True)


def write_public(relative, obj):
    path = EHB / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        text = obj.to_csv(index=False, lineterminator="\n")
    elif isinstance(obj, str):
        text = obj
    else:
        text = json.dumps(obj, indent=1, default=cm._json_default)
    mc.assert_public(path.relative_to(PROJECT).as_posix(), text)  # raises before writing
    path.write_text(text, encoding="utf-8", newline="\n")
    return path


def write_private(name, obj):
    path = EHB / "private" / name
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(obj, pd.DataFrame):
        obj.to_parquet(path, index=False)
    else:
        path.write_bytes(pickle.dumps(obj))


def read_private(name):
    path = EHB / "private" / name
    return pd.read_parquet(path) if path.suffix == ".parquet" else pickle.loads(path.read_bytes())


def manifest(stage, extra=None):
    write_public(f"{OUT}/manifests/{stage}.json", {"weather_terms": WEATHER,
        "stage": stage, "completed_at_utc": cm.utc_now(), "seconds": round(time.time() - STARTED, 1),
        "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
        "round4_sha256": hashlib.sha256((R4 / "code/round4.py").read_bytes()).hexdigest(),
        "main_col3_sha256": hashlib.sha256((mc.ROOT / "code/main_col3.py").read_bytes()).hexdigest(),
        "locked_config_sha256": cm.digest(cm.CONFIG), "python": platform.python_version(),
        "numpy": np.__version__, "pandas": pd.__version__, **(extra or {})})


# ---------------------------------------------------------------- design, fit and contrasts

def basis(values, prefix="D"):
    if EXPOSURE == "bins":
        idx = bin_index(values)
        out = pd.DataFrame({f"{prefix}{k}": (idx == j).astype(float) for j, k in enumerate(BIN_KEYS) if k != BIN_REF})
        out.loc[idx < 0, :] = np.nan
        return out
    return eb.exposure_basis(values, "rcs3", CONFIG, prefix=prefix)


def design(sample, exposure, column, weather=True, weekday=True, fixed=None, weather_cols=None):
    """Columns (1)-(4) of the brief. `fixed` holds terms that define the estimand and enter every column."""
    controls, runner_fe, year_fe = LADDER[column]
    parts = [exposure.reset_index(drop=True)]
    if fixed is not None:
        parts.append(fixed.reset_index(drop=True))
    temporal = mc.REGISTERED_TEMPORAL(sample, CONFIG) if (controls or year_fe) else None
    if controls:
        parts.append(temporal[[c for c in temporal.columns if c.startswith("season_")]].reset_index(drop=True))
        if weekday:
            parts.append(eb.dow_controls(sample).reset_index(drop=True))
        if weather and (USE_WEATHER or weather_cols is not None):
            parts.append(sample[weather_cols or WEATHER].astype(float).reset_index(drop=True))
    if year_fe:
        parts.append(temporal[[c for c in temporal.columns if c.startswith("year_")]].reset_index(drop=True))
    groups = sample.user_hash.to_numpy() if runner_fe else np.zeros(len(sample))
    return pd.concat(parts, axis=1), groups


def fit_column(sample, y, exposure, column, fid, outcome, **kw):
    X, groups = design(sample, exposure, column, **kw)
    spec = {"id": fid, "outcome": outcome, "log": False, "column": column}
    fit = eb.fit(np.asarray(y, float), X, groups, sample.user_hash.to_numpy(), None, spec, CONFIG)
    log(fid, "column", column, "rows", fit.diagnostics["sessions"], "rank", fit.diagnostics["rank"],
        "full rank" if fit.diagnostics["full_rank_after_absorption"] else "RANK DEFICIENT")
    return fit, X, groups


def spline_vector(fit, label, prefixes=("",)):
    if EXPOSURE == "bins":   # unit vector on the bin coefficient(s); P95 and P90 map to the two hottest bins
        key = {"P95": "30plus", "P90": "25_30"}.get(label, label)
        v = np.zeros(len(fit.names))
        for p in prefixes:
            v[fit.names.index(f"{p}D{key}")] += 1.0
        return v
    delta = r4.spline_delta(DAILY[label], DAILY["P50"])
    v = np.zeros(len(fit.names))
    for p in prefixes:
        for name, value in delta.items():
            v[fit.names.index(p + name)] += value
    return v


def transform(kind, value):
    if value is None:
        return None
    if kind == "pct":
        return 100 * float(np.expm1(value))
    return (100 * float(value)) if kind == "x100" else float(value)


def outcome_mean(kind, y):
    y = np.asarray(y, float)
    return float(np.mean(np.exp(y))) if kind == "pct" else float((100 if kind == "x100" else 1) * np.mean(y))


def result_row(res, sample, y, family, outcome_id, quantity, label, column, unit, kind, **extra):
    controls, runner_fe, year_fe = LADDER[column]
    totals = mc.public_totals(sample)
    return {"family": family, "outcome_id": outcome_id, "quantity": quantity, "target_label": label, "column": column,
            **{k: res.get(k) for k in ("estimate", "se", "ci_low", "ci_high", "p_value")},
            **{f"display_{k}": transform(kind, res.get(k)) for k in ("estimate", "ci_low", "ci_high")},
            "display_unit": unit, "units": totals["sessions"], "runners": totals["runners"],
            "outcome_mean": outcome_mean(kind, y), "controls_and_weather": controls, "runner_fe": runner_fe,
            "year_fe": year_fe, "se_type": "runner-clustered CR1, t(G-1)", **extra}


def joint_covariance(inputs, cluster):
    """Joint runner-clustered CR1 covariance of several fits on one sample (main_col3.joint_fit for explicit designs)."""
    cores = [eb._core(np.asarray(y, float), X, g) for y, X, g in inputs]
    code, levels = pd.factorize(np.asarray(cluster), sort=True)
    g = len(levels)
    scores = []
    for core in cores:
        s = np.zeros((g, core["p"]))
        np.add.at(s, code, core["z"] * core["residual"][:, None])
        scores.append(s)
    factors = [g / (g - 1) * (c["n"] - 1) / (c["n"] - c["rank"]) for c in cores]
    blocks = [[None] * len(cores) for _ in cores]
    for j, cj in enumerate(cores):
        for k, ck in enumerate(cores):
            vz = np.sqrt(factors[j] * factors[k]) * cj["bread"] @ (scores[j].T @ scores[k]) @ ck["bread"].T
            blocks[j][k] = vz / cj["scale"][:, None] / ck["scale"][None, :]
    joint = np.block(blocks)
    return (joint + joint.T) / 2, g


# ---------------------------------------------------------------- frames

def session_frame():
    sessions, main = r4.load_main()
    extra = pd.read_parquet(R4 / "private/a3_main_extra.parquet", columns=["session_hash"] + WEATHER3)
    main = main.merge(extra, on="session_hash", how="left", validate="one_to_one")
    hours, reference_hour = a1d.hour_indicators(main)
    main = pd.concat([main.reset_index(drop=True), hours.reset_index(drop=True)], axis=1)
    main["gap_c"] = -main.heat_avoided_c.to_numpy(float)  # daily maximum minus session temperature
    return sessions, main, list(hours.columns), reference_hour


def panel_frame(with_series=False):
    panel = r4.panel_with_series()[0] if with_series else r4.load_panel()
    extra = pd.read_parquet(R4 / "private/a3_panel_extra.parquet")
    if not ((extra.user_hash.to_numpy() == panel.user_hash.to_numpy()).all()
            and (extra.date_key.to_numpy() == panel.date_key.to_numpy()).all()):
        raise RuntimeError("Panel rows and A3 weather rows are out of order")
    for name in WEATHER3:
        panel[name] = extra[name].to_numpy(float)
    return panel


def finite(frame, columns):
    return np.isfinite(frame[columns].to_numpy(float)).all(axis=1)


# ---------------------------------------------------------------- stage: prep (private outcome frames)

def stage_prep():
    sessions, _ = r4.load_main()
    panel = panel_frame()
    _, zone = r4.runner_zone(sessions)
    key = panel.user_hash.astype(str).to_numpy() + "|" + panel.date_key.astype(str).to_numpy()
    out = pd.DataFrame({"user_hash": panel.user_hash.to_numpy(), "date_key": panel.date_key.to_numpy()})
    # Any recorded run, with or without heart rate (round4.stage_b1_checks_daily).
    meta = pd.read_parquet(PROJECT / "data/interim/stage1b_metadata_history.parquet",
                           columns=["session_hash", "user_hash", "start_utc", "eligible_recorded_running_history"])
    runs = meta.loc[meta.eligible_recorded_running_history.astype(bool) & meta.user_hash.isin(set(panel.user_hash))].reset_index(drop=True)
    runs["date_key"] = mc.local_dates(runs, zone)
    any_keys = pd.Index(runs.user_hash.astype(str).to_numpy() + "|" + runs.date_key.astype(str).to_numpy()).unique()
    out["run_any_recorded"] = np.maximum(panel.run.to_numpy(float), pd.Index(key).isin(any_keys).astype(float))
    # Workout types from the FitRec workout summaries (round4.stage_b2 and the checks).
    workouts = r4.metadata_days(set(panel.user_hash), zone)
    for outcome, sports in SPORTS.items():
        chosen = workouts if sports is None else workouts.loc[workouts.sport.isin(sports)]
        keys = pd.Index(chosen.user_hash.astype(str).to_numpy() + "|" + chosen.date_key.astype(str).to_numpy()).unique()
        out[f"sport_{outcome}"] = pd.Index(key).isin(keys).astype(float)
    write_private("panel_outcomes.parquet", out)
    log("panel outcomes", {c: round(float(out[c].mean()), 4) for c in out.columns if c not in ("user_hash", "date_key")})
    # Weekly frame (round4.stage_b1_weekly), with weekly means of the three weather terms.
    iso = pd.to_datetime(panel.local_date).dt.isocalendar()
    panel["week"] = iso.year.astype(str).to_numpy() + "-" + iso.week.astype(str).str.zfill(2).to_numpy()
    s = sessions.assign(date_key=pd.to_datetime(sessions.local_date).dt.strftime("%Y-%m-%d"))
    by_day = s.groupby(["user_hash", "date_key"]).agg(minutes=("duration_minutes", "sum"), km=("gps_distance_km", "sum")).reset_index()
    panel = panel.merge(by_day, on=["user_hash", "date_key"], how="left", validate="one_to_one")
    panel[["minutes", "km"]] = panel[["minutes", "km"]].fillna(0.0)
    any_counts = workouts.groupby(["user_hash", "date_key"]).size().rename("any_workouts").reset_index()
    panel = panel.merge(any_counts, on=["user_hash", "date_key"], how="left", validate="one_to_one")
    panel["any_workouts"] = panel.any_workouts.fillna(0.0)
    bins = r4.bin_counts(panel.day_max_c.to_numpy(float))
    panel = pd.concat([panel.reset_index(drop=True), bins.reset_index(drop=True)], axis=1)
    for w in WEATHER3:
        panel[f"finite_{w}"] = np.isfinite(panel[w].to_numpy(float)).astype(float)
    weeks = panel.groupby(["user_hash", "week"]).agg(
        days=("run", "size"), runs=("run", "sum"), minutes=("minutes", "sum"), km=("km", "sum"),
        any_workouts=("any_workouts", "sum"), canonical_start_utc=("noon_utc", "mean"), geo_mean_y=("geo_mean_y", "first"),
        **{f"days_{w}": (f"finite_{w}", "sum") for w in WEATHER3}, **{w: (w, "mean") for w in WEATHER3},
        **{c: (c, "sum") for c in bins.columns}).reset_index()
    weeks = weeks.loc[weeks.days.eq(7)].reset_index(drop=True)
    write_private("weeks.parquet", weeks)
    manifest("prep", {"complete_runner_weeks": f">={cm.floor10(len(weeks))}"})


# ---------------------------------------------------------------- stage: reproduction of published values

def stage_reproduce():
    rows = []

    def add(check, model, reference, mine, note=""):
        diff = abs(reference - mine) if reference is not None and mine is not None else None
        rows.append({"check": check, "model": model, "reference": reference, "mine": mine, "abs_difference": diff,
                     "within_tolerance": (diff is not None and diff < TOL), "note": note})
        log(check, model, reference, mine, diff)

    sessions, main, hour_cols, _ = session_frame()
    mc.use_column(3)
    saved = mc.read_private("fits_main.pkl")["fits"]
    a3 = pd.read_csv(FULL / "a3_weather_contrasts.csv")
    ok = main.loc[finite(main, WEATHER3)].reset_index(drop=True)
    for mid in ("s_start_minutes", "s_start_before_09", "s_start_after_19", "b1_heat_avoided", "b2_speed", "b3_log_duration",
                "s_day_percentile", "s_log_distance"):
        spec = mc.SPECS[mid]
        fit, sample = mc.fit_model(main, spec)
        same = bool(mc.same_fit(fit, saved[mid])) if mid in saved else None
        reg = en.linear_contrast(fit, r4.vec(fit, "P95"))["estimate"]
        y = sample[spec["outcome"]].to_numpy(float)
        mine, _, _ = fit_column(sample, y, basis(sample.day_max_c), 3, mid + "_mine_c3", spec["outcome"], weather=False)
        add("column (3) without weather, full sample: registered fit vs ladder design", mid, reg,
            en.linear_contrast(mine, spline_vector(mine, "P95"))["estimate"],
            f"saved registered fit reproduced: {same}")
        published = a3.loc[a3.base_model.eq(mid) & a3.target_label.eq("P95") & a3.version.eq("with")]
        if len(published):
            sw = ok.loc[np.isfinite(ok[spec["outcome"]].to_numpy(float))].reset_index(drop=True)
            yw = sw[spec["outcome"]].to_numpy(float)
            fw, _, _ = fit_column(sw, yw, basis(sw.day_max_c), 3, mid + "_weather_c3", spec["outcome"], weather_cols=WEATHER3)
            add("column (3) with weather: published Table S28 (A3) vs ladder design", mid,
                float(published.estimate.iloc[0]), en.linear_contrast(fw, spline_vector(fw, "P95"))["estimate"])
    # Fixed-hour gap and timing component, column (3) without weather (published 2.45 and 0.65 degrees C).
    sample = main.loc[np.isfinite(main.gap_c.to_numpy(float))].reset_index(drop=True)
    y = sample.gap_c.to_numpy(float)
    f_obs, X_obs, g = fit_column(sample, y, basis(sample.day_max_c), 3, "gap_mine_c3", "gap_c", weather=False)
    f_fix, X_fix, _ = fit_column(sample, y, basis(sample.day_max_c), 3, "gap_fixed_hour_mine_c3", "gap_c", weather=False,
                                 fixed=sample[hour_cols])
    joint, groups = joint_covariance([(y, X_obs, g), (y, X_fix, g)], sample.user_hash.to_numpy())
    v_obs, v_fix = spline_vector(f_obs, "P95"), spline_vector(f_fix, "P95")
    fixed = en.linear_contrast(f_fix, v_fix)["estimate"]
    timing = a1d.contrast_from([f_obs.beta, f_fix.beta], [v_obs, -v_fix], joint, groups - 1)
    add("fixed-hour gap, column (3) without weather (published 2.45, rounded)", "gap_fixed_hour", 2.45, round(fixed, 2),
        f"unrounded {fixed:.4f}")
    add("timing component, column (3) without weather (published 0.65, 0.54 to 0.75, rounded)", "gap_timing", 0.65,
        round(timing["estimate"], 2), f"unrounded {timing['estimate']:.4f} ({timing['ci_low']:.3f} to {timing['ci_high']:.3f})")
    # Participation: registered runner-by-year-month model, and with the A3 weather terms.
    panel = panel_frame()
    fit, _ = mc.fit_model(panel, mc.SPECS["p_run"])
    published = pd.read_csv(r4.PCT / "outputs/table2_contrasts.csv")
    old = float(published.loc[published.model_id.eq("p_run") & published.target_label.eq("P95"), "estimate"].iloc[0])
    add("participation, runner-by-year-month, without weather (published -0.61 pp)", "p_run", old,
        en.linear_contrast(fit, r4.vec(fit, "P95"))["estimate"])
    pw = panel.loc[finite(panel, WEATHER3)].reset_index(drop=True)
    X = pd.concat([basis(pw.day_max_c), eb.dow_controls(pw).reset_index(drop=True), pw[WEATHER3].reset_index(drop=True)], axis=1)
    groups = (pw.user_hash.astype(str) + "|" + pw.year_month_local.astype(str)).to_numpy()
    fw = eb.fit(pw.run.to_numpy(float), X, groups, pw.user_hash.to_numpy(), None, {"id": "p_run_weather_mine"}, CONFIG)
    import io  # the unrounded participation table is kept as text in this private pickle
    a3p = pd.read_csv(io.StringIO(pickle.loads((R4 / "private/a3_participation_full_precision.pkl").read_bytes())
                                  ["a3_participation_contrasts.csv"]["text"]))
    ref = float(a3p.loc[a3p.target_label.eq("P95") & a3p.version.eq("with"), "estimate"].iloc[0])
    add("participation, runner-by-year-month, with weather (published Table S28 B, -2.22 pp)", "p_run", ref,
        en.linear_contrast(fw, spline_vector(fw, "P95"))["estimate"])
    # Published panel ladders without weather, column (3): distributed lags, one workout type and weekly minutes.
    full_daily = pd.read_csv(FULL / "b1_daily_ladder.csv")
    ref = float(full_daily.loc[full_daily.quantity.eq("cumulative_days_0_to_7") & full_daily.target_label.eq("P95")
                               & full_daily.column.eq(3), "estimate"].iloc[0])
    series = panel_frame(with_series=True)
    sd = series.loc[finite(series, r4.DLNM_NAMES)].reset_index(drop=True)
    xd = pd.concat([basis(sd[n], prefix=n.replace("tmax_", "") + "_D") for n in r4.DLNM_NAMES], axis=1)
    fd, _, _ = fit_column(sd, sd.run.to_numpy(float), xd, 3, "dlnm_run_mine_c3", "run", weather=False)
    add("distributed lags, cumulative days 0-7, column (3) without weather (published -1.77 pp)", "b1_daily_dlnm", ref,
        en.linear_contrast(fd, spline_vector(fd, "P95", [f"lag{k}_" for k in range(8)]))["estimate"])
    outcomes = read_private("panel_outcomes.parquet")
    b2 = pd.concat([pd.read_csv(f) for f in sorted(FULL.glob("b2_ladder_part*.csv"))], ignore_index=True)
    ref = float(b2.loc[b2.model_id.eq("b2_outdoor_cycling") & b2.target_label.eq("P95") & b2.column.eq(3), "estimate"].iloc[0])
    fs, _, _ = fit_column(panel, outcomes.sport_outdoor_cycling.to_numpy(float), basis(panel.day_max_c), 3, "sport_cycling_mine_c3",
                          "outdoor_cycling", weather=False)
    add("outdoor cycling, column (3) without weather (published 3.97 pp)", "b2_outdoor_cycling", ref,
        en.linear_contrast(fs, spline_vector(fs, "P95"))["estimate"])
    weeks = read_private("weeks.parquet")
    wk = pd.read_csv(FULL / "b1_weekly_ladder.csv")
    ref = float(wk.loc[wk.model_id.eq("b1_weekly_minutes") & wk.quantity.eq("one_more_day_30_plus_instead_of_10_20")
                       & wk.column.eq(3), "estimate"].iloc[0])
    bins = [c for c in weeks.columns if c.startswith("bin_")]
    fw2, _, _ = fit_column(weeks, weeks.minutes.to_numpy(float), weeks[bins], 3, "weekly_minutes_mine_c3", "minutes",
                           weather=False, weekday=False)
    add("weekly minutes per day of 30 C or more, column (3) without weather (published -1.96)", "b1_weekly_minutes", ref,
        en.linear_contrast(fw2, r4.unit_vector(fw2, "bin_30_plus"))["estimate"])
    out = pd.DataFrame(rows)
    write_public("outputs/reproduction_checks.csv", out)
    manifest("reproduce", {"all_within_tolerance": bool(out.within_tolerance.all())})
    if not out.within_tolerance.all():
        raise RuntimeError("Reproduction failed:\n" + out.loc[~out.within_tolerance].to_string(index=False))


# ---------------------------------------------------------------- stage: session ladder

def stage_sessions(part):
    _, main, hour_cols, reference_hour = session_frame()
    ok = main.loc[finite(main, WEATHER)].reset_index(drop=True)
    rows = []
    for outcome_id, column_name, unit, kind in SESSION_OUTCOMES[part]:
        sample = ok.loc[np.isfinite(ok[column_name].to_numpy(float))].reset_index(drop=True)
        y = sample[column_name].to_numpy(float)
        exposure = basis(sample.day_max_c)
        for column in LADDER:
            fit, _, _ = fit_column(sample, y, exposure, column, f"{outcome_id}_c{column}", column_name)
            for label in targets():
                res = en.linear_contrast(fit, spline_vector(fit, label))
                rows.append(result_row(res, sample, y, "session", outcome_id, "contrast", label, column, unit, kind))
    if part == 1:
        sample = ok.loc[np.isfinite(ok.gap_c.to_numpy(float))].reset_index(drop=True)
        y = sample.gap_c.to_numpy(float)
        exposure = basis(sample.day_max_c)
        for column in LADDER:
            f_obs, X_obs, g = fit_column(sample, y, exposure, column, f"gap_c{column}", "gap_c")
            f_fix, X_fix, _ = fit_column(sample, y, exposure, column, f"gap_fixed_hour_c{column}", "gap_c", fixed=sample[hour_cols])
            joint, groups = joint_covariance([(y, X_obs, g), (y, X_fix, g)], sample.user_hash.to_numpy())
            for label in targets():
                v_obs, v_fix = spline_vector(f_obs, label), spline_vector(f_fix, label)
                rows.append(result_row(en.linear_contrast(f_obs, v_obs), sample, y, "session", "gap", "contrast", label, column,
                                       "degrees C", "level"))
                rows.append(result_row(en.linear_contrast(f_fix, v_fix), sample, y, "session", "gap_fixed_hour", "contrast", label,
                                       column, "degrees C", "level", reference_start_hour=reference_hour))
                timing = a1d.contrast_from([f_obs.beta, f_fix.beta], [v_obs, -v_fix], joint, groups - 1)
                rows.append(result_row(timing, sample, y, "session", "gap_timing_component", "observed minus fixed hour", label,
                                       column, "degrees C", "level"))
    write_public(f"{OUT}/ladder_sessions_part{part}.csv", pd.DataFrame(rows))
    manifest(f"sessions_part{part}", {"sessions_with_weather": mc.public_totals(ok)["sessions"]})
    show = pd.DataFrame(rows)
    log("\n" + show.loc[show.target_label.eq(top_label()), ["outcome_id", "column", "display_estimate", "display_ci_low",
                                                      "display_ci_high"]].round(3).to_string(index=False))


# ---------------------------------------------------------------- stage: daily panel ladder

def stage_daily(part):
    rows = []
    outcomes = read_private("panel_outcomes.parquet")
    if part == 1:
        panel = panel_frame()
        if not ((outcomes.user_hash.to_numpy() == panel.user_hash.to_numpy()).all()
                and (outcomes.date_key.to_numpy() == panel.date_key.to_numpy()).all()):
            raise RuntimeError("Private outcome rows out of order")
        panel["run_any_recorded"] = outcomes.run_any_recorded.to_numpy(float)
        sample = panel.loc[finite(panel, WEATHER)].reset_index(drop=True)
        exposure = basis(sample.day_max_c)
        for outcome in ("run", "run_any_recorded"):
            y = sample[outcome].to_numpy(float)
            for column in LADDER:
                fit, _, _ = fit_column(sample, y, exposure, column, f"same_day_{outcome}_c{column}", outcome)
                for label in targets():
                    rows.append(result_row(en.linear_contrast(fit, spline_vector(fit, label)), sample, y, "daily",
                                           f"same_day_{outcome}", "contrast", label, column, "percentage points", "x100"))
    else:
        panel = panel_frame(with_series=True)
        names = r4.DLNM_NAMES
        sample = panel.loc[finite(panel, names + WEATHER)].reset_index(drop=True)
        exposure = pd.concat([basis(sample[n], prefix=n.replace("tmax_", "") + "_D") for n in names], axis=1)
        y = sample.run.to_numpy(float)
        quantities = (("day_0", ["lag0_"]), ("days_1_to_7", [f"lag{k}_" for k in range(1, 8)]),
                      ("cumulative_days_0_to_7", [f"lag{k}_" for k in range(0, 8)]),
                      ("leads_1_to_3_sum", [f"lead{k}_" for k in (1, 2, 3)]))
        if EXPOSURE == "bins":
            quantities += tuple((f"day_{k}", [f"lag{k}_"] if k >= 0 else [f"lead{-k}_"]) for k in range(-3, 8) if k != 0)
            quantities += tuple((f"cumulative_days_0_to_{k}", [f"lag{j}_" for j in range(k + 1)]) for k in range(1, 7))
        for column in LADDER:
            fit, _, _ = fit_column(sample, y, exposure, column, f"dlnm_run_c{column}", "run")
            for label in targets():
                for quantity, prefixes in quantities:
                    rows.append(result_row(en.linear_contrast(fit, spline_vector(fit, label, prefixes)), sample, y, "daily",
                                           "dlnm_run", quantity, label, column, "percentage points", "x100"))
            test = en.joint_test(fit, np.vstack([r4.unit_vector(fit, n) for n in fit.names if n.startswith(("lead1_D", "lead2_D", "lead3_D"))]),
                                 "leads_jointly_zero")
            rows.append({"family": "daily", "outcome_id": "dlnm_run", "quantity": "leads_joint_test", "column": column,
                         "F_statistic": test.get("F_statistic"), "numerator_df": test.get("numerator_df"), "p_value": test.get("p_value"),
                         "units": mc.public_totals(sample)["sessions"], "runners": mc.public_totals(sample)["runners"]})
    write_public(f"{OUT}/ladder_daily_part{part}.csv", pd.DataFrame(rows))
    manifest(f"daily_part{part}")
    show = pd.DataFrame(rows)
    show = show.loc[show.target_label.eq(top_label()) | show.quantity.eq("leads_joint_test")]
    log("\n" + show[["outcome_id", "quantity", "column", "display_estimate", "display_ci_low", "display_ci_high",
                     "p_value"]].round(3).to_string(index=False))


# ---------------------------------------------------------------- stage: workout types

def stage_sports(part):
    panel = panel_frame()
    outcomes = read_private("panel_outcomes.parquet")
    if not (outcomes.user_hash.to_numpy() == panel.user_hash.to_numpy()).all():
        raise RuntimeError("Private outcome rows out of order")
    keep = finite(panel, WEATHER)
    sample = panel.loc[keep].reset_index(drop=True)
    exposure = basis(sample.day_max_c)
    rows = []
    for outcome in list(SPORTS)[part - 1::4]:
        y = outcomes[f"sport_{outcome}"].to_numpy(float)[keep]
        for column in LADDER:
            fit, _, _ = fit_column(sample, y, exposure, column, f"sport_{outcome}_c{column}", outcome)
            for label in targets():
                rows.append(result_row(en.linear_contrast(fit, spline_vector(fit, label)), sample, y, "sports", outcome,
                                       "contrast", label, column, "percentage points", "x100"))
    write_public(f"{OUT}/ladder_sports_part{part}.csv", pd.DataFrame(rows))
    manifest(f"sports_part{part}")
    show = pd.DataFrame(rows)
    log("\n" + show.loc[show.target_label.eq(top_label()), ["outcome_id", "column", "display_estimate", "display_ci_low",
                                                      "display_ci_high", "outcome_mean"]].round(3).to_string(index=False))


# ---------------------------------------------------------------- stage: weekly totals

def weekly_bin_counts(weeks):
    """Days per runner-week in each 5 degree C bin of the daily maximum (bins mode), as the days-per-bin counts of
    Garcia-Witulski et al. (2023); weeks are the Monday-to-Sunday ISO weeks of stage_prep."""
    panel = panel_frame()
    iso = pd.to_datetime(panel.local_date).dt.isocalendar()
    week = iso.year.astype(str).to_numpy() + "-" + iso.week.astype(str).str.zfill(2).to_numpy()
    idx = bin_index(panel.day_max_c)
    days = pd.DataFrame({f"wbin_{k}": (idx == j).astype(float) for j, k in enumerate(BIN_KEYS) if k != BIN_REF})
    days["user_hash"], days["week"] = panel.user_hash.to_numpy(), week
    counts = days.groupby(["user_hash", "week"], sort=False).sum().reset_index()
    return weeks.merge(counts, on=["user_hash", "week"], how="left", validate="one_to_one")


def stage_weekly():
    weeks = read_private("weeks.parquet")
    sample = weeks.loc[weeks[[f"days_{w}" for w in WEATHER]].eq(7).all(axis=1) & finite(weeks, WEATHER)].reset_index(drop=True)
    if EXPOSURE == "bins":
        sample = weekly_bin_counts(sample)
        bins, ref, cut = [f"wbin_{k}" for k in BIN_KEYS if k != BIN_REF], BIN_REF, 5
    else:
        bins, ref, cut = [c for c in sample.columns if c.startswith("bin_")], "10_20", 4
    exposure = sample[bins]
    rows = []
    for outcome, unit in (("minutes", "minutes per week"), ("km", "km per week"), ("runs", "runs per week"),
                          ("any_workouts", "workouts per week")):
        y = sample[outcome].to_numpy(float)
        for column in LADDER:
            fit, _, _ = fit_column(sample, y, exposure, column, f"weekly_{outcome}_c{column}", outcome, weekday=False)
            for b in bins:
                rows.append(result_row(en.linear_contrast(fit, r4.unit_vector(fit, b)), sample, y, "weekly", f"weekly_{outcome}",
                                       f"one_more_day_{b[cut:]}_instead_of_{ref}", "", column, unit, "level", level="runner-week"))
    write_public(f"{OUT}/ladder_weekly.csv", pd.DataFrame(rows))
    manifest("weekly", {"runner_weeks": f">={cm.floor10(len(sample))}"})
    show = pd.DataFrame(rows)
    log("\n" + show.loc[show.quantity.str.contains("30_plus|30plus"), ["outcome_id", "column", "display_estimate", "display_ci_low",
                                                               "display_ci_high", "outcome_mean"]].round(3).to_string(index=False))


# ---------------------------------------------------------------- stage: tables

ORDER = [("start_minutes", "contrast", "Local start time, minutes", 1),
         ("start_before_09", "contrast", "Start before 09:00, pp", 1),
         ("start_after_19", "contrast", "Start at or after 19:00, pp", 1),
         ("gap", "contrast", "Gap below the daily maximum, °C", 2),
         ("gap_fixed_hour", "contrast", "  at a fixed start hour, °C", 2),
         ("gap_timing_component", "observed minus fixed hour", "  due to the change in start hour, °C", 2),
         ("day_percentile", "contrast", "Rank of run temperature in the day, percentile points", 1),
         ("speed", "contrast", "Median speed, m/s", 3),
         ("log_duration", "contrast", "Duration, %", 1),
         ("log_distance", "contrast", "Distance, %", 1),
         ("same_day_run", "contrast", "Run with heart-rate data, same day, pp", 2),
         ("same_day_run_any_recorded", "contrast", "Any recorded run, same day, pp", 2),
         ("dlnm_run", "day_0", "Distributed lags: day 0, pp", 2),
         ("dlnm_run", "cumulative_days_0_to_7", "Distributed lags: cumulative days 0 to 7, pp", 2),
         ("dlnm_run", "leads_1_to_3_sum", "Distributed lags: sum of days -3 to -1, pp", 2),
         ("dlnm_run", "leads_joint_test", "  joint test of the leads, p", 3),
         ("any_sport", "contrast", "Any workout, pp", 2),
         ("outdoor_running", "contrast", "Outdoor run, any record, pp", 2),
         ("treadmill_running", "contrast", "Treadmill run, pp", 2),
         ("outdoor_cycling", "contrast", "Outdoor ride, pp", 2),
         ("cycling_recreation", "contrast", "  logged as recreation, pp", 2),
         ("cycling_transport", "contrast", "  logged as transport, pp", 2),
         ("indoor_cycling", "contrast", "Indoor cycling, pp", 2),
         ("walking_hiking", "contrast", "Walking or hiking, pp", 2),
         ("swimming", "contrast", "Swimming, pp", 2),
         ("indoor_training", "contrast", "Indoor training, pp", 2),
         ("indoor_all", "contrast", "Any indoor session, pp", 2),
         ("weekly_minutes", "one_more_day_30_plus_instead_of_10_20", "Weekly minutes run, per day ≥30 °C instead of 10-20 °C", 2),
         ("weekly_km", "one_more_day_30_plus_instead_of_10_20", "Weekly km run, per day ≥30 °C instead of 10-20 °C", 2),
         ("weekly_runs", "one_more_day_30_plus_instead_of_10_20", "Weekly runs, per day ≥30 °C instead of 10-20 °C", 3),
         ("weekly_any_workouts", "one_more_day_30_plus_instead_of_10_20", "Weekly workouts, per day ≥30 °C instead of 10-20 °C", 3)]


def stage_tables():
    files = sorted((EHB / OUT).glob("ladder_*_part*.csv")) + [EHB / OUT / "ladder_weekly.csv"]
    out = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    write_public(f"{OUT}/ladder_econ_contrasts.csv", out)
    md = ["| Outcome (P95 vs P50 unless stated) | (1) | (2) | (3) | (4) | Units; runners; mean |", "|---|---|---|---|---|---|"]
    tex = [r"\begin{tabular}{lllll}", r"\toprule", r"Outcome & (1) & (2) & (3) & (4) \\", r"\midrule"]
    for outcome_id, quantity, label, digits in ORDER:
        if EXPOSURE == "bins":
            quantity = quantity.replace("one_more_day_30_plus_instead_of_10_20", week_top())
            label = label.replace("10-20 °C", "15-20 °C")
        sub = out.loc[out.outcome_id.eq(outcome_id) & out.quantity.eq(quantity)]
        if quantity != "leads_joint_test" and "target_label" in sub and sub.target_label.notna().any() and not outcome_id.startswith("weekly"):
            sub = sub.loc[sub.target_label.eq(top_label())]
        sub = sub.sort_values("column")
        if len(sub) != 4:
            md.append(f"| {label} | missing | | | | |")
            continue
        if quantity == "leads_joint_test":
            cells = [f"{p:.3f}" for p in sub.p_value]
            meta = ""
        else:
            f = "{:." + str(digits) + "f}"
            cells = [f"{f.format(r.display_estimate)} ({f.format(r.display_ci_low)} to {f.format(r.display_ci_high)})" for r in sub.itertuples()]
            r0 = sub.iloc[0]
            meta = f"{r0.units}; {r0.runners}; {r0.outcome_mean:.3g}"
        md.append(f"| {label} | " + " | ".join(cells) + f" | {meta} |")
        tex.append(label.replace("%", r"\%").replace("≥", r"$\geq$") + " & " + " & ".join(c.replace("−", "-") for c in cells) + r" \\")
    md += [f"| Seasonal pairs, weekday and weather ({', '.join(WEATHER)}) | No | Yes | Yes | Yes | |",
           "| Runner fixed effects | No | No | Yes | Yes | |", "| Calendar-year fixed effects | No | No | No | Yes | |",
           "| Standard errors | runner CR1, t(G−1) | runner CR1, t(G−1) | runner CR1, t(G−1) | runner CR1, t(G−1) | |"]
    tex += [r"Seasonal pairs, weekday and weather & No & Yes & Yes & Yes \\", r"Runner fixed effects & No & No & Yes & Yes \\",
            r"Calendar-year fixed effects & No & No & No & Yes \\", r"\bottomrule", r"\end{tabular}"]
    note = ("\nEstimates are modelled changes at the 95th percentile of the daily maximum (30.51 °C) relative to the median "
            "(15.40 °C), from a three-knot restricted cubic spline, with 95% runner-clustered CR1 intervals (t with G - 1 degrees "
            "of freedom). Weekly rows give the change per additional day of 30 °C or more in place of a day of 10 to 20 °C. "
            f"Weather terms ({', '.join(WEATHER)}; ERA5-Land): at the session cell, at the usual cell "
            "on the same day for the daily panel, and as weekly means for the weekly models. The gap is the daily maximum minus "
            "the session temperature; the fixed-hour row adds local start-hour indicators in every column, and the timing row is "
            "the difference with its joint covariance. Units are sessions, runner-days or runner-weeks; runner counts are floors. "
            "No column is selected here.\n")
    write_public(f"{OUT}/ladder_econ_p95.md", "\n".join(md) + "\n" + note)
    write_public(f"{OUT}/ladder_econ_p95.tex", "\n".join(tex) + "\n")
    stages = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted((EHB / OUT / "manifests").glob("*.json"))}
    write_public(f"{OUT}/manifest.json", {"script": "code/ladder_econ.py", "weather_terms": WEATHER,
                                           "code_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                                           "stages": {k: {"seconds": v.get("seconds"), "code_sha256": v.get("code_sha256")}
                                                      for k, v in stages.items()},
                                           "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__})
    print("\n".join(md))


STAGES = {"prep": stage_prep, "reproduce": stage_reproduce, "sessions": stage_sessions, "daily": stage_daily,
          "sports": stage_sports, "weekly": stage_weekly, "tables": stage_tables}
PARTED = {"sessions": (1, 2), "daily": (1, 2), "sports": (1, 2, 3, 4)}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", required=True, choices=sorted(STAGES))
    parser.add_argument("--part", type=int)
    parser.add_argument("--weather", default="precip", choices=sorted(WEATHER_SETS))
    parser.add_argument("--exposure", default="spline", choices=["spline", "bins"])
    args = parser.parse_args()
    global WEATHER, OUT, USE_WEATHER, EXPOSURE
    EXPOSURE = args.exposure
    WEATHER, OUT = list(WEATHER_SETS[args.weather]), OUTPUT_DIRS[args.weather].replace("outputs", root(), 1)
    USE_WEATHER = args.weather != "none"
    if args.stage in PARTED:
        if args.part not in PARTED[args.stage]:
            raise SystemExit(f"--part must be one of {PARTED[args.stage]}")
        STAGES[args.stage](args.part)
    else:
        STAGES[args.stage]()
    log("done", args.stage, args.part or "")


if __name__ == "__main__":
    main()
