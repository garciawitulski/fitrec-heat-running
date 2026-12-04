"""Revision of 4 November 2026: the main specification chosen by the PI from the model ladder, and the agreed checks.

PI decisions of 4 November 2026 (model ladder, analyses/model_ladder_20261104):
  * Column (3) is the main model for the behavioural outcomes, whole-session heart rate and the fixed-speed benchmark:
    runner fixed effects; two hemisphere-shifted annual Fourier pairs; local day-of-week indicators (behavioural and
    whole-session outcomes) or the segment-speed spline, recorded running minutes over the previous 14 days and 28-day
    fitness speed (fixed-speed model); no calendar-year indicators.
    The registered specification (spec/analysis_plan.md, section 7) also included calendar-year indicators. Dropping
    them is a post hoc change made after the registered results were known; it is disclosed as such and the registered
    estimates stay in analyses/heat_behaviour_20261001 and analyses/primary_temperature_percentiles_20261004.
  * Agreed checks: (a) the fixed-speed benchmark (start hour and weekday added; daily-maximum models in the common
    sessions); (b) season and place (runner x year-month effects, runner x cell effects, sessions at the usual cell);
    (c) heart-rate recording (participation rebuilt from every recorded run; probability that a recorded run carries
    heart rate).

The registered estimation code is reused unchanged. Column (3) is obtained by wrapping engine.temporal_controls so that
it returns the seasonal pairs only; specifications with temporal "none" (runner x year-month effects) are unaffected.
Before any column-(3) fit, the code reproduces the saved registered heat-avoided and fixed-hour fits and their joint
covariance exactly, and the decomposition function reproduces the published decomposition from the saved fits.

Run from the project root, one stage per call:
  python -B analyses/revision_20261104/code/main_col3.py --stage fit_main
  python -B analyses/revision_20261104/code/main_col3.py --stage fit_physio
  python -B analyses/revision_20261104/code/main_col3.py --stage post
  python -B analyses/revision_20261104/code/main_col3.py --stage robust_ym
  python -B analyses/revision_20261104/code/main_col3.py --stage robust_cell
  python -B analyses/revision_20261104/code/main_col3.py --stage robust_hr
  python -B analyses/revision_20261104/code/main_col3.py --stage sensitivity --part 1   (parts 1-3)
  python -B analyses/revision_20261104/code/main_col3.py --stage sensitivity_combine
  python -B analyses/revision_20261104/code/main_col3.py --stage a2
Public outputs are aggregates only (session totals exact only for populations already published, runner totals as
floors otherwise); fits, exact counts and session-level frames stay under private/.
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
from scipy import stats

sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[1]
PROJECT = ROOT.parents[1]
HB = PROJECT / "analyses/heat_behaviour_20261001"
PCT = PROJECT / "analyses/primary_temperature_percentiles_20261004"
A2DIR = PROJECT / "analyses/session_composition_20261009"
LADDER = PROJECT / "analyses/model_ladder_20261104"
sys.path.insert(0, str(HB / "code"))
import common as cm  # noqa: E402  (puts the validated engine and the privacy checker on sys.path)
import engine_b as eb  # noqa: E402
import engine as en  # noqa: E402
import run_behaviour as rb  # noqa: E402
import a1_diurnal as a1d  # noqa: E402
from public_privacy import assert_public  # noqa: E402

CONFIG = cm.read_config()
if cm.digest(cm.CONFIG) != (HB / "spec/config.sha256").read_text().strip():
    raise RuntimeError("Locked configuration checksum mismatch")

# Equal-weight percentiles of the original exposure distributions (manuscript anchors).
DAILY = {"P50": 15.399438476562523, "P90": 27.64072875976565, "P95": 30.50571594238283}
SESSION = {"P50": 12.610009765625023, "P90": 23.21722564697266, "P95": 25.92856826782229}
LABELS = ("P90", "P95")
PRIMARY = rb.PRIMARY
SPECS = {s["id"]: s for s in rb.registry()}
SECONDARY_MAIN = ("s_start_minutes", "s_start_before_09", "s_start_after_19", "s_day_percentile", "s_log_distance")
WEEKEND = tuple("w_" + m for m in PRIMARY)
H2 = "h2_pooled_session_temp"
EXACT_SESSIONS = {106600, 106341, 19350, 18626, 503410}
# 819 heart-rate runners differ from the 820 main-sample runners by one runner, so that count is published as a floor;
# the 259 sessions without an admissible heart rate come from 10 runners, so 106,341 sessions stay exact.
EXACT_RUNNERS = {106600: 820, 19350: 669, 503410: 729}
PROB = {"start_before_09", "start_after_19", "run", "run_any_recorded", "session_day_percentile", "hr_recorded"}
UNITS = {"heat_avoided_c": "C", "gps_speed_median_m_s": "m/s", "log_duration": "percent", "hr_mean": "beats/min",
         "start_minutes_local": "minutes", "start_before_09": "percentage points", "start_after_19": "percentage points",
         "session_day_percentile": "percentile points", "log_distance": "percent", "speed_lag60": "m/s",
         "run": "percentage points", "run_any_recorded": "percentage points", "hr_recorded": "percentage points",
         "hr_lag60": "beats/min", "session_hr_mean": "beats/min", "duration_minutes": "minutes", "gps_distance_km": "km",
         "walk_share_20_pct": "percentage points", "walk_share_15_pct": "percentage points",
         "pause_share_pct": "percentage points", "speed_cv_60s": "unitless"}
STARTED = time.time()


# ---------------------------------------------------------------- column (3)

REGISTERED_TEMPORAL = en.temporal_controls


def seasonal_pairs(sample, config):
    """Column (3): the registered temporal controls without the calendar-year indicators."""
    frame = REGISTERED_TEMPORAL(sample, config)
    return frame.loc[:, [c for c in frame.columns if c.startswith("season_")]]


def use_column(k):
    if k not in (3, 4):
        raise ValueError(f"Unknown column {k}")
    en.temporal_controls = seasonal_pairs if k == 3 else REGISTERED_TEMPORAL


# ---------------------------------------------------------------- input and output

def log(*parts):
    print(f"[{time.time() - STARTED:6.1f}s]", *parts, flush=True)


RUNNER_DERIVED = ("inference_df", "denominator_df")   # G - 1 would reveal exact runner counts behind published floors


def strip_runner_derived(obj):
    """Drop degrees of freedom that equal the number of runners minus one from public outputs (disclosure rule)."""
    if isinstance(obj, pd.DataFrame):
        return obj.drop(columns=[c for c in RUNNER_DERIVED if c in obj.columns])
    if isinstance(obj, dict):
        return {k: strip_runner_derived(v) for k, v in obj.items() if k not in RUNNER_DERIVED}
    if isinstance(obj, list):
        return [strip_runner_derived(v) for v in obj]
    return obj


def write_public(relative, obj):
    path = ROOT / relative
    path.parent.mkdir(parents=True, exist_ok=True)
    obj = strip_runner_derived(obj)
    if isinstance(obj, pd.DataFrame):
        text = obj.to_csv(index=False, lineterminator="\n")
    elif isinstance(obj, str):
        text = obj
    else:
        text = json.dumps(obj, indent=1, default=cm._json_default)
    assert_public(path.relative_to(PROJECT).as_posix(), text)  # raises before writing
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
        "code_sha256": hashlib.sha256(code).hexdigest(), "locked_config_sha256": cm.digest(cm.CONFIG),
        "python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__, **(extra or {})})


def public_totals(sample):
    n, g = int(len(sample)), int(sample.user_hash.nunique())
    sessions = str(n) if n in EXACT_SESSIONS else f">={cm.floor10(n)}"
    runners = str(g) if EXACT_RUNNERS.get(n) == g else cm.public_count(g)
    return {"sessions": sessions, "runners": runners}


def load_sessions():
    sessions = pd.read_parquet(HB / "private/sessions.parquet")
    if sessions.session_hash.isna().any() or sessions.session_hash.duplicated().any():
        raise RuntimeError("Session keys were not read uniquely and completely")
    return sessions


def main_sample(sessions):
    main = sessions.loc[sessions.day_max_c.notna()].reset_index(drop=True)
    q = main.day_max_c.quantile([.5, .9, .95]).to_numpy()
    if len(main) != 106600 or main.user_hash.nunique() != 820 or not np.allclose(q, [DAILY[k] for k in ("P50", "P90", "P95")], rtol=0, atol=1e-12):
        raise RuntimeError("Main-sample contract changed")
    return main


def physio_sample(sessions):
    import cohort  # physiological (steady-speed) cohort of the unified analysis
    cohort.country_labels = lambda lat, lon: np.full(len(lat), "NA", dtype=object)  # labels are not used here
    _, _, physio = cohort.build()
    merged = ["day_max_c", "day_mean_c", "local_date", "local_weekday", "weekend", "year_month_local"]  # as run_behaviour.load_samples
    if any(c in physio.columns for c in merged):
        raise RuntimeError("Unexpected column clash with the physiological cohort")
    physio = physio.merge(sessions[["session_hash"] + merged], on="session_hash", how="left", validate="one_to_one")
    extra = sessions[["session_hash", "start_minutes_local", "hr_mean", "cell_10km"]].rename(columns={
        "start_minutes_local": "session_start_minutes_local", "hr_mean": "session_hr_mean", "cell_10km": "session_cell_10km"})
    physio = physio.merge(extra, on="session_hash", how="left", validate="one_to_one").reset_index(drop=True)
    q = physio.temp_c_10km.quantile([.5, .9, .95]).to_numpy()
    if len(physio) != 19350 or physio.user_hash.nunique() != 669 or not np.allclose(q, [SESSION[k] for k in ("P50", "P90", "P95")], rtol=0, atol=1e-12):
        raise RuntimeError("Physiological-cohort contract changed")
    return physio


# ---------------------------------------------------------------- estimation

def fe_groups(sample, fe):
    if fe == "runner":
        return sample.user_hash.to_numpy()
    if fe == "runner_month":
        return (sample.user_hash.astype(str) + "|" + sample.year_month_local.astype(str)).to_numpy()
    if fe == "runner_cell":
        return (sample.user_hash.astype(str) + "|" + sample.cell_10km.astype(str)).to_numpy()
    raise ValueError(f"Unknown fixed effect: {fe}")


def complete(sample, spec):
    y = sample[spec["outcome"]].to_numpy(float)
    return sample.loc[np.isfinite(y)].reset_index(drop=True)


def fit_model(sample, spec):
    """engine_b.fit_spec, extended to runner x cell effects; complete cases of the outcome; runner clusters."""
    sample = complete(sample, spec)
    design = eb.design_matrix(sample, spec, CONFIG)
    cluster2 = sample.local_date.astype(str).to_numpy() if spec.get("cluster") == "runner_date" else None
    result = eb.fit(eb.outcome_vector(sample, spec), design, fe_groups(sample, spec.get("fixed_effect", "runner")),
                    sample.user_hash.to_numpy(), cluster2, spec, CONFIG)
    log(spec["id"], "rows", result.diagnostics["sessions"], "rank", result.diagnostics["rank"])
    return result, sample


def joint_fit(sample, specs):
    """a1_diurnal.joint_fit generalised to any absorbed effects; clusters remain runners (CR1, sqrt(f_j f_k) cross factor)."""
    sample = sample.reset_index(drop=True)
    cluster = sample.user_hash.to_numpy()
    cores, results = [], []
    for spec in specs:
        groups = fe_groups(sample, spec.get("fixed_effect", "runner"))
        design = eb.design_matrix(sample, spec, CONFIG)
        y = eb.outcome_vector(sample, spec)
        cores.append(eb._core(y, design, groups))
        results.append(eb.fit(y, design, groups, cluster, None, spec, CONFIG))
        log(spec["id"], "rows", results[-1].diagnostics["sessions"], "rank", results[-1].diagnostics["rank"])
    code, levels = pd.factorize(cluster, sort=True)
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
    return results, (joint + joint.T) / 2, g


def same_fit(a, b, beta_tol=1e-9, vcov_tol=1e-10):
    """Equal names and coefficients; covariance to 1e-10 absolute (cross-platform BLAS differences are about 1e-12)."""
    return a.names == b.names and np.allclose(a.beta, b.beta, atol=beta_tol, rtol=0) and np.allclose(a.vcov, b.vcov, atol=vcov_tol, rtol=0)


# ---------------------------------------------------------------- contrasts, curves, display

def anchors_for(spec):
    return SESSION if spec["exposure"] == "temp_c_10km" else DAILY


def estimand_frame(fit_result, sample=None, group=None, labels=LABELS):
    spec = fit_result.spec
    anchors = anchors_for(spec)
    rows = eb.estimand_rows(fit_result, spec, CONFIG, [anchors[k] for k in labels], anchors["P50"])
    rows["target_label"] = np.repeat(labels, len(rows) // len(labels))
    rows["reference_label"] = "P50"
    rows["exposure"] = spec["exposure"]
    rows["group"] = group or spec.get("group", "")
    rows["fixed_effect"] = spec.get("fixed_effect", "runner")
    rows["temporal"] = "seasonal pairs" if spec.get("temporal", "fourier") == "fourier" and en.temporal_controls is seasonal_pairs else spec.get("temporal", "fourier")
    if sample is not None:
        totals = public_totals(sample)
        rows["sessions"], rows["runners"] = totals["sessions"], totals["runners"]
    rows["inference_df"] = fit_result.diagnostics["inference_df"]
    return display(rows)


def display(rows):
    rows = rows.copy()
    for column in ("estimate", "ci_low", "ci_high"):
        rows[f"display_{column}"] = rows[column].astype(float)
    log_mask = rows.log_scale.astype(bool)
    prob_mask = rows.outcome.isin(PROB)
    for column in ("estimate", "ci_low", "ci_high"):
        rows.loc[log_mask, f"display_{column}"] = 100 * np.expm1(rows.loc[log_mask, column].astype(float))
        rows.loc[prob_mask, f"display_{column}"] = 100 * rows.loc[prob_mask, column].astype(float)
    rows["display_unit"] = rows.outcome.map(UNITS)
    if rows.display_unit.isna().any():
        raise RuntimeError(f"Missing display unit: {sorted(set(rows.loc[rows.display_unit.isna(), 'outcome']))}")
    return rows


def grid_for(anchors, envelope):
    return np.unique(np.concatenate([np.arange(np.ceil(envelope[0] / .5) * .5, envelope[1] + 1e-9, .5),
                                     [anchors["P50"], anchors["P90"], anchors["P95"]]]))


def curve_rows(fit_result, sample, envelope):
    spec = fit_result.spec
    anchors = anchors_for(spec)
    strata = ({"weekday": False, "weekend": True, "weekend_minus_weekday": "difference"} if spec.get("modifier") == "weekend"
              else {"all": None})
    rows = []
    for stratum, weekend in strata.items():
        for temperature in grid_for(anchors, envelope):
            vector = eb.contrast_vector(fit_result, spec, CONFIG, float(temperature), anchors["P50"], weekend)
            result = en.linear_contrast(fit_result, vector)
            support = eb.support(sample, spec["exposure"], float(temperature), anchors["P50"])
            support.pop("_exact")
            rows.append({"model_id": spec["id"], "outcome": spec["outcome"], "stratum": stratum, "exposure_c": float(temperature),
                         "reference_c": anchors["P50"], "exposure": spec["exposure"], **result, **support})
    return rows


def holm(frame, ids):
    frame = frame.copy()
    frame["p_holm_primary_family"] = np.nan
    mask = frame.model_id.isin(ids) & frame.target_label.eq("P95") & frame.contrast.eq("R")
    if mask.sum() != len(ids):
        raise RuntimeError("Holm family size changed")
    frame.loc[mask, "p_holm_primary_family"] = en.holm_adjust(frame.loc[mask, "p_value"].to_numpy())
    return frame


# ---------------------------------------------------------------- descriptive decomposition

def decompose(b1, b2, h1, h2, main, target, reference, a1=None, joint=None):
    """Descriptive decomposition of the heart-rate response (the published accounting map with the reference explicit).

    b1, b2, h1: heat-avoided, speed and whole-session heart-rate fits on the main sample; h2: fixed-speed fit with the
    session-temperature spline and the segment-speed spline. With a1 (fixed-hour heat-avoided fit) and the joint b1/a1
    covariance, the fixed-hour benchmark is added. Normal delta-method intervals; independent blocks otherwise.
    """
    level_vector, ybar = rb.level_vector(b1, b1.spec, CONFIG, main, reference)
    v1 = eb.contrast_vector(b1, b1.spec, CONFIG, target, reference)
    v2 = eb.contrast_vector(b2, b2.spec, CONFIG, target, reference)
    vh = eb.contrast_vector(h1, h1.spec, CONFIG, target, reference)
    t_idx = [i for i, nm in enumerate(h2.names) if nm.startswith("D") and nm[1:].isdigit()]
    s_idx = [i for i, nm in enumerate(h2.names) if nm.startswith("speed_rcs")]
    if len(t_idx) != 2 or len(s_idx) != 2:
        raise RuntimeError("Unexpected fixed-speed design")
    knots = np.asarray(CONFIG["speed_knots"], float)
    vbar = CONFIG["typical_segment_speed_m_s"]
    with_a1 = a1 is not None
    ordered = [b1, a1, b2, h1, h2] if with_a1 else [b1, b2, h1, h2]
    sizes = [len(f.beta) for f in ordered]
    edges = np.cumsum([0] + sizes)
    va = eb.contrast_vector(a1, a1.spec, CONFIG, target, reference) if with_a1 else None

    def temperature(beta, t1, t0):
        a = eb.exposure_basis([t1], "rcs3", CONFIG, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        b = eb.exposure_basis([t0], "rcs3", CONFIG, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        return float((a - b) @ beta[t_idx])

    def speed(beta, v_1, v_0):
        return float((en.restricted_cubic_basis([v_1], knots)[0] - en.restricted_cubic_basis([v_0], knots)[0]) @ beta[s_idx])

    def parts(theta):
        betas = [theta[edges[i]:edges[i + 1]] for i in range(len(sizes))]
        beta1, beta_a, beta2, beta_h, beta_s = betas if with_a1 else (betas[0], None, *betas[1:])
        level = ybar + float(level_vector @ beta1)
        r1, r2, rh = float(v1 @ beta1), float(v2 @ beta2), float(vh @ beta_h)
        t0 = reference + level
        no_behaviour = temperature(beta_s, target + level, t0)
        timing = temperature(beta_s, target + level + r1, t0)
        pace = speed(beta_s, vbar + r2, vbar)
        if with_a1:
            ra = float(va @ beta_a)
            out = a1d.fixed_hour_parts(no_behaviour, temperature(beta_s, target + level + ra, t0), timing, pace, rh)
            out.update(heat_avoided_change_c=r1, heat_avoided_change_fixed_hour_c=ra, heat_avoided_change_behavioural_c=r1 - ra,
                       behavioural_share_of_heat_avoided_change=(r1 - ra) / r1 if abs(r1) > 1e-12 else np.nan)
            return out
        return {"session_temperature_on_reference_day_c": t0, "heat_avoided_change_c": r1, "speed_change_m_s": r2,
                "net_heart_rate_change": rh, "rise_without_behavioural_change": no_behaviour,
                "rise_with_observed_timing": timing, "speed_contribution": pace, "predicted_rise_timing_and_speed": timing + pace,
                "offset_fraction": 1 - rh / no_behaviour if abs(no_behaviour) > 1e-12 else np.nan,
                "timing_offset_fraction": 1 - timing / no_behaviour if abs(no_behaviour) > 1e-12 else np.nan}

    theta = np.concatenate([f.beta for f in ordered])
    covariance = np.zeros((len(theta), len(theta)))
    for i, f in enumerate(ordered):
        covariance[edges[i]:edges[i + 1], edges[i]:edges[i + 1]] = f.vcov
    if with_a1:
        covariance[:edges[2], :edges[2]] = joint
        active = set(np.flatnonzero(np.concatenate([np.abs(level_vector) + np.abs(v1), va, v2, vh, np.zeros(sizes[4])])))
        active |= {edges[4] + i for i in t_idx + s_idx}
    else:
        active = set(np.flatnonzero(np.concatenate([np.abs(level_vector) + np.abs(v1), v2, vh, np.zeros(sizes[3])])))
        active |= {edges[3] + i for i in t_idx + s_idx}
    point = parts(theta)
    gradients = {key: np.zeros(len(theta)) for key in point}
    for i in sorted(active):
        step = 1e-6 * max(1.0, abs(theta[i]))
        up, down = theta.copy(), theta.copy()
        up[i] += step
        down[i] -= step
        hi, lo = parts(up), parts(down)
        for key in point:
            gradients[key][i] = (hi[key] - lo[key]) / (2 * step)
    critical = stats.norm.ppf(.975)
    result = {"target_c": float(target), "reference_c": float(reference), "typical_segment_speed_m_s": vbar}
    for key, value in point.items():
        se = float(np.sqrt(max(float(gradients[key] @ covariance @ gradients[key]), 0.0)))
        result[key] = {"estimate": float(value), "se": se, "ci_low": float(value) - critical * se, "ci_high": float(value) + critical * se}
    return result


def compare_decomposition(mine, published, tolerance=1e-8):
    worst = 0.0
    for key, item in published.items():
        if isinstance(item, dict):
            for field, value in item.items():
                worst = max(worst, abs(value - mine[key][field]))
    if worst > tolerance:
        raise RuntimeError(f"Published decomposition not reproduced (max difference {worst})")
    return worst


def fixed_hour_contrasts(b1, a1, joint, target, reference):
    df = b1.diagnostics["inference_df"]
    v1 = eb.contrast_vector(b1, b1.spec, CONFIG, target, reference)
    va = eb.contrast_vector(a1, a1.spec, CONFIG, target, reference)
    out = {}
    for name, vectors in (("R_main", [v1, np.zeros_like(va)]), ("R_fixed_hour", [np.zeros_like(v1), va]), ("R_behavioural", [v1, -va])):
        out[name] = a1d.contrast_from([b1.beta, a1.beta], vectors, joint, df)
    return out


# ---------------------------------------------------------------- stage: main fits

def stage_fit_main():
    sessions = load_sessions()
    main = main_sample(sessions)
    hours, reference_hour = a1d.hour_indicators(main)
    main_h = pd.concat([main, hours], axis=1)
    a1spec = a1d.a1_spec(SPECS["b1_heat_avoided"], hours.columns)
    # Validation of the machinery against the saved registered fits (temporal controls with calendar-year indicators).
    use_column(4)
    saved = pickle.loads((HB / "private/a1_fits.pkl").read_bytes())
    (b1_reg, a1_reg), joint_reg, _ = joint_fit(main_h, [SPECS["b1_heat_avoided"], a1spec])
    checks = {"b1_registered_reproduced": same_fit(b1_reg, saved["b1_refit"]), "a1_registered_reproduced": same_fit(a1_reg, saved["a1"]),
              "joint_covariance_reproduced": bool(np.allclose(joint_reg, saved["joint_vcov"], atol=1e-10, rtol=0))}
    if not all(checks.values()):
        raise RuntimeError(f"Registered fits not reproduced: {checks}")
    log("registered fits reproduced", checks)
    use_column(3)
    (b1, a1fit), joint, _ = joint_fit(main_h, [SPECS["b1_heat_avoided"], a1spec])
    fits = {"b1_heat_avoided": b1}
    for mid in ("b2_speed", "b3_log_duration", "h1_hr_mean") + SECONDARY_MAIN + WEEKEND:
        fits[mid], _ = fit_model(main, SPECS[mid])
    write_private("fits_main.pkl", {"fits": fits, "a1": a1fit, "joint_vcov": joint, "reference_hour": reference_hour, "validation": checks})
    manifest("fit_main", {"validation": checks, "models": sorted(fits) + [a1fit.spec["id"]], "fixed_hour_reference_hour": int(reference_hour)})


# ---------------------------------------------------------------- stage: physiological fits and the benchmark checks (a)

def overlap_specs():
    h2 = SPECS[H2]
    base = {"log": False, "sample": "physio_day", "fixed_effect": "runner", "temporal": "fourier", "group": "Benchmark check (a)"}
    return {
        "ov_h2_session_temp": dict(h2, id="ov_h2_session_temp", sample="physio_day", group="Benchmark check (a)",
                                   label="Fixed-speed heart rate against session temperature (common sessions)"),
        "ov_segment_hr_daymax_fixed_speed": {**base, "id": "ov_segment_hr_daymax_fixed_speed", "outcome": "hr_lag60",
                                             "exposure": "day_max_c", "form": "rcs3", "dow": False,
                                             "extra_controls": ["speed_rcs", "prior_recorded_minutes", "fitness_speed_kmh_28d"],
                                             "label": "Steady-segment heart rate against the daily maximum, at fixed speed"},
        "ov_segment_hr_daymax_speed_free": {**base, "id": "ov_segment_hr_daymax_speed_free", "outcome": "hr_lag60",
                                            "exposure": "day_max_c", "form": "rcs3", "dow": False,
                                            "extra_controls": ["prior_recorded_minutes", "fitness_speed_kmh_28d"],
                                            "label": "Steady-segment heart rate against the daily maximum, speed not held fixed"},
        "ov_session_hr_daymax": {**base, "id": "ov_session_hr_daymax", "outcome": "session_hr_mean", "exposure": "day_max_c",
                                 "form": "rcs3", "dow": False, "extra_controls": ["prior_recorded_minutes", "fitness_speed_kmh_28d"],
                                 "label": "Whole-session mean heart rate against the daily maximum, same controls"},
        "ov_h1_main_spec": dict(SPECS["h1_hr_mean"], id="ov_h1_main_spec", outcome="session_hr_mean", sample="physio_day",
                                group="Benchmark check (a)", label="Whole-session mean heart rate, main specification (common sessions)"),
    }


def stage_fit_physio():
    sessions = load_sessions()
    physio = physio_sample(sessions)
    physio_day = physio.loc[physio.day_max_c.notna()].reset_index(drop=True)
    if len(physio_day) != 18626:
        raise RuntimeError("Common-session contract changed")
    use_column(3)
    fits, samples = {}, {}
    fits[H2], samples[H2] = fit_model(physio, SPECS[H2])
    fits["s_segment_speed"], samples["s_segment_speed"] = fit_model(physio_day, SPECS["s_segment_speed"])
    # (a) start hour and weekday added to the fixed-speed model
    hours, reference_hour = a1d.hour_indicators(pd.DataFrame({"start_minutes_local": physio.session_start_minutes_local.to_numpy(float)}))
    with_hours = pd.concat([physio, hours], axis=1)
    spec = dict(SPECS[H2], id="h2_hour_weekday", dow=True, group="Benchmark check (a)",
                label="Fixed-speed heart rate, local start-hour and weekday indicators added",
                extra_controls=list(SPECS[H2]["extra_controls"]) + list(hours.columns))
    fits["h2_hour_weekday"], samples["h2_hour_weekday"] = fit_model(with_hours, spec)
    for mid, spec in overlap_specs().items():
        fits[mid], samples[mid] = fit_model(physio_day, spec)
    keep = ["session_hash", "user_hash", "temp_c_10km", "day_max_c", "hr_lag60", "speed_lag60", "session_hr_mean"]
    write_private("physio.parquet", physio[keep])
    write_private("fits_physio.pkl", {"fits": fits, "reference_hour_physio": reference_hour,
                                      "sizes": {k: (len(v), int(v.user_hash.nunique())) for k, v in samples.items()}})
    manifest("fit_physio", {"models": sorted(fits), "start_hour_reference_physio": int(reference_hour)})


# ---------------------------------------------------------------- stage: contrasts, curves and decomposition

def stage_post():
    sessions = load_sessions()
    main = main_sample(sessions)
    physio = read_private("physio.parquet")
    physio_day = physio.loc[physio.day_max_c.notna()].reset_index(drop=True)
    fm, fp = read_private("fits_main.pkl"), read_private("fits_physio.pkl")
    fits = {**fm["fits"], **fp["fits"]}
    a1fit, joint = fm["a1"], fm["joint_vcov"]
    use_column(3)
    samples = {mid: complete(main, fits[mid].spec) for mid in fm["fits"]}
    samples[H2] = physio
    samples["s_segment_speed"] = physio_day

    # 1. The decomposition function reproduces the published decomposition from the saved registered fits.
    reg = pickle.loads((HB / "private/fits.pkl").read_bytes())
    reg_a1 = pickle.loads((HB / "private/a1_fits.pkl").read_bytes())
    published_a1 = json.loads((PCT / "outputs/decomposition_a1.json").read_text(encoding="utf-8"))
    published = json.loads((PCT / "outputs/decomposition.json").read_text(encoding="utf-8"))
    worst = {}
    for label in LABELS:
        mine_a1 = decompose(reg["b1_heat_avoided"], reg["b2_speed"], reg["h1_hr_mean"], reg[H2], main, DAILY[label], DAILY["P50"],
                            reg_a1["a1"], reg_a1["joint_vcov"])
        mine = decompose(reg["b1_heat_avoided"], reg["b2_speed"], reg["h1_hr_mean"], reg[H2], main, DAILY[label], DAILY["P50"])
        worst[label] = {"fixed_hour": compare_decomposition(mine_a1, published_a1[label]), "original": compare_decomposition(mine, published[label])}
    log("published decomposition reproduced", worst)

    # 2. Column-(3) estimates reproduce the model ladder.
    ladder = pd.read_csv(LADDER / "outputs/ladder_contrasts.csv")
    ladder_check = {}
    for mid, lid in (("b1_heat_avoided", "b1_heat_avoided"), ("b2_speed", "b2_speed"), ("b3_log_duration", "b3_log_duration"),
                     ("h1_hr_mean", "h1_hr_mean"), ("s_start_minutes", "s_start_minutes"), (H2, "h2_fixed_speed")):
        f = fits[mid]
        anchors = anchors_for(f.spec)
        v = eb.contrast_vector(f, f.spec, CONFIG, anchors["P95"], anchors["P50"])
        est = en.linear_contrast(f, v)["estimate"]
        lad = float(ladder.loc[ladder.model_id.eq(lid) & ladder.column.eq(3) & ladder.target.eq("P95"), "estimate"].iloc[0])
        ladder_check[mid] = abs(est - lad)
    if max(ladder_check.values()) > 1e-8:
        raise RuntimeError(f"Ladder column (3) not reproduced: {ladder_check}")

    # 3. Contrasts at P90 and P95 versus P50, Holm in the primary family at P95.
    groups = {**{m: "Primary" for m in PRIMARY}, **{m: "Secondary outcomes" for m in SECONDARY_MAIN + ("s_segment_speed",)},
              **{m: "Weekend modifier" for m in WEEKEND}, H2: "Physiological (fixed speed)"}
    frames = [estimand_frame(fits[m], samples[m], groups[m]) for m in groups]
    est = holm(pd.concat(frames, ignore_index=True), PRIMARY)
    registered = pd.read_csv(PCT / "outputs/estimands.csv")
    p_run = registered.loc[registered.model_id.eq("p_run") & registered.contrast.eq("R")].copy()
    p_run["fixed_effect"], p_run["temporal"] = "runner_month", "none (unaffected by the column choice)"
    est = pd.concat([est, p_run], ignore_index=True)
    write_public("outputs/main/estimands.csv", est)
    table2 = est.loc[est.group.isin(["Primary", "Secondary outcomes", "Participation (exploratory)"]) & est.contrast.eq("R")]
    if len(table2) != 22:
        raise RuntimeError("Table 2 must have 11 outcomes and two targets")
    write_public("outputs/main/table2_contrasts.csv", table2)
    write_public("outputs/main/weekend_contrasts.csv", est.loc[est.model_id.isin(WEEKEND)])
    write_public("outputs/main/h2_contrasts.csv", est.loc[est.model_id.eq(H2)])
    keys = ["model_id", "contrast", "target_label"]
    comparison = est.merge(registered[keys + ["estimate", "se", "ci_low", "ci_high", "p_value", "display_estimate", "display_ci_low", "display_ci_high"]],
                           on=keys, how="left", suffixes=("", "_registered"), validate="one_to_one")
    comparison["estimate_minus_registered"] = comparison.estimate - comparison.estimate_registered
    write_public("outputs/main/comparison_with_registered.csv", comparison)
    joint_tests = []
    for m in groups:
        joint_tests.extend(eb.joint_tests(fits[m], fits[m].spec))
    write_public("outputs/main/joint_tests.json", joint_tests)

    # 4. Curves along the plot envelope (P1-P99 of each exposure).
    session_env = tuple(float(v) for v in physio.temp_c_10km.quantile([.01, .99]))
    rows = []
    for m in PRIMARY + ("s_start_minutes", "s_day_percentile") + WEEKEND + (H2,):
        envelope = session_env if m == H2 else tuple(CONFIG["plot_envelope"])
        rows.extend(curve_rows(fits[m], samples[m], envelope))
    curves = pd.DataFrame(rows)
    write_public("outputs/main/curves.csv", curves.loc[curves.model_id.isin(PRIMARY + (H2,))])
    write_public("outputs/main/weekend_curves.csv", curves.loc[curves.model_id.isin(WEEKEND)])
    write_public("outputs/main/a1_secondary_curves.csv", curves.loc[curves.model_id.isin(["s_start_minutes", "s_day_percentile"])])

    # 5. Fixed start hour: contrasts and curves (joint covariance of the two heat-avoided fits).
    b1 = fits["b1_heat_avoided"]
    fixed = [{"quantity": name, "target_label": label, "target_c": DAILY[label], "reference_c": DAILY["P50"], **value}
             for label in LABELS for name, value in fixed_hour_contrasts(b1, a1fit, joint, DAILY[label], DAILY["P50"]).items()]
    write_public("outputs/main/fixed_hour_contrasts.csv", pd.DataFrame(fixed))
    fixed_curves = []
    names = {"R_main": "heat_avoided_change_c", "R_fixed_hour": "heat_avoided_change_fixed_hour_c", "R_behavioural": "heat_avoided_change_behavioural_c"}
    for t in grid_for(DAILY, CONFIG["plot_envelope"]):
        for name, value in fixed_hour_contrasts(b1, a1fit, joint, float(t), DAILY["P50"]).items():
            fixed_curves.append({"quantity": names[name], "exposure_c": float(t), "reference_c": DAILY["P50"], **value})
    write_public("outputs/main/fixed_hour_curves.csv", pd.DataFrame(fixed_curves))

    # 6. Descriptive decomposition (original and fixed-hour benchmarks), at P90/P95 and along the range.
    d_main = {label: decompose(b1, fits["b2_speed"], fits["h1_hr_mean"], fits[H2], main, DAILY[label], DAILY["P50"]) for label in LABELS}
    d_a1 = {label: decompose(b1, fits["b2_speed"], fits["h1_hr_mean"], fits[H2], main, DAILY[label], DAILY["P50"], a1fit, joint) for label in LABELS}
    write_public("outputs/main/decomposition.json", d_main)
    write_public("outputs/main/decomposition_a1.json", d_a1)
    curve_main, curve_a1 = [], []
    for t in grid_for(DAILY, CONFIG["plot_envelope"]):
        if abs(t - DAILY["P50"]) < 1e-12:
            continue
        for output, kwargs in ((curve_main, {}), (curve_a1, {"a1": a1fit, "joint": joint})):
            result = decompose(b1, fits["b2_speed"], fits["h1_hr_mean"], fits[H2], main, float(t), DAILY["P50"], **kwargs)
            for key, item in result.items():
                if isinstance(item, dict):
                    output.append({"exposure_c": float(t), "reference_c": DAILY["P50"], "quantity": key, **item})
    write_public("outputs/main/decomposition_curve.csv", pd.DataFrame(curve_main))
    write_public("outputs/main/decomposition_a1_curves.csv", pd.DataFrame(curve_a1))

    # 7. Modelled session-temperature levels (ancillary display values).
    vector, ybar = rb.level_vector(b1, b1.spec, CONFIG, main, DAILY["P50"])
    r0 = ybar + float(vector @ b1.beta)
    levels = {"reference_daily_maximum_c": DAILY["P50"], "reference_heat_avoided_signed_c": r0, "reference_session_temperature_c": DAILY["P50"] + r0, "by_target": {}}
    for label in LABELS:
        r1 = float(eb.contrast_vector(b1, b1.spec, CONFIG, DAILY[label], DAILY["P50"]) @ b1.beta)
        ra = float(eb.contrast_vector(a1fit, a1fit.spec, CONFIG, DAILY[label], DAILY["P50"]) @ a1fit.beta)
        levels["by_target"][label] = {"daily_maximum_c": DAILY[label], "session_temperature_if_reference_heat_avoided_applied_c": DAILY[label] + r0,
                                      "session_temperature_at_unchanged_clock_hour_c": DAILY[label] + r0 + ra,
                                      "session_temperature_with_observed_timing_c": DAILY[label] + r0 + r1,
                                      "signed_heat_avoided_change_c": r1, "signed_heat_avoided_change_fixed_hour_c": ra,
                                      "signed_heat_avoided_change_behavioural_c": r1 - ra}
    write_public("outputs/main/decomposition_levels.json", levels)

    # 8. Benchmark check (a): contrasts and the decomposition under the fixed-speed model with start hour and weekday.
    bench_ids = ("h2_hour_weekday",) + tuple(overlap_specs())
    bench = pd.concat([estimand_frame(fits[m], complete(physio_day if m.startswith("ov_") else physio, fits[m].spec), "Benchmark check (a)")
                       for m in bench_ids] + [est.loc[est.model_id.eq(H2)]], ignore_index=True)
    write_public("outputs/robust/benchmark_contrasts.csv", bench)
    d_bench = {label: decompose(b1, fits["b2_speed"], fits["h1_hr_mean"], fits["h2_hour_weekday"], main, DAILY[label], DAILY["P50"], a1fit, joint) for label in LABELS}
    d_bench_original = {label: decompose(b1, fits["b2_speed"], fits["h1_hr_mean"], fits["h2_hour_weekday"], main, DAILY[label], DAILY["P50"]) for label in LABELS}
    write_public("outputs/robust/benchmark_decomposition_a1.json", d_bench)
    write_public("outputs/robust/benchmark_decomposition.json", d_bench_original)
    manifest("post", {"published_decomposition_max_difference": worst, "ladder_column3_max_difference": max(ladder_check.values()),
                      "holm_family": list(PRIMARY)})
    summary = table2.loc[table2.target_label.eq("P95"), ["model_id", "display_estimate", "display_ci_low", "display_ci_high", "p_value", "p_holm_primary_family"]]
    log("\n" + summary.to_string(index=False))
    for label in LABELS:
        log(label, {k: round(v["estimate"], 4) for k, v in d_a1[label].items() if isinstance(v, dict)})


# ---------------------------------------------------------------- stage: season and place (b)

def stage_robust_ym():
    sessions = load_sessions()
    main = main_sample(sessions)
    use_column(3)
    hours, _ = a1d.hour_indicators(main)
    main_h = pd.concat([main, hours], axis=1)
    b1ym = SPECS["b1_heat_avoided_runner_month"]
    a1ym = dict(a1d.a1_spec(b1ym, hours.columns), id="a1_heat_avoided_fixed_hour_runner_month")
    (f_b1, f_a1), joint, _ = joint_fit(main_h, [b1ym, a1ym])
    fits = {"b1_heat_avoided_runner_month": f_b1}
    for mid in ("b2_speed_runner_month", "b3_log_duration_runner_month", "h1_hr_mean_runner_month"):
        fits[mid], _ = fit_model(main, SPECS[mid])
    start = dict(SPECS["s_start_minutes"], id="s_start_minutes_runner_month", fixed_effect="runner_month", temporal="none",
                 group="Season and place (b)", label="Local start time, runner x year-month effects")
    fits[start["id"]], _ = fit_model(main, start)
    registered = pd.read_csv(PCT / "outputs/sensitivity_contrasts.csv")
    check = {}
    for mid in ("b1_heat_avoided_runner_month", "b2_speed_runner_month", "b3_log_duration_runner_month", "h1_hr_mean_runner_month"):
        f = fits[mid]
        v = eb.contrast_vector(f, f.spec, CONFIG, DAILY["P95"], DAILY["P50"])
        old = float(registered.loc[registered.model_id.eq(mid) & registered.target_label.eq("P95"), "estimate"].iloc[0])
        check[mid] = abs(en.linear_contrast(f, v)["estimate"] - old)
    if max(check.values()) > 1e-8:
        raise RuntimeError(f"Registered runner x year-month estimates not reproduced: {check}")
    fp = read_private("fits_physio.pkl")
    fm = read_private("fits_main.pkl")
    h2 = fp["fits"][H2]
    d_a1 = {label: decompose(f_b1, fits["b2_speed_runner_month"], fits["h1_hr_mean_runner_month"], h2, main, DAILY[label], DAILY["P50"], f_a1, joint)
            for label in LABELS}
    d_original = {label: decompose(f_b1, fits["b2_speed_runner_month"], fits["h1_hr_mean_runner_month"], h2, main, DAILY[label], DAILY["P50"])
                  for label in LABELS}
    rows = [estimand_frame(fits[m], complete(main, fits[m].spec), "Season and place (b)") for m in fits]
    fixed = [{"quantity": name, "target_label": label, **value}
             for label in LABELS for name, value in fixed_hour_contrasts(f_b1, f_a1, joint, DAILY[label], DAILY["P50"]).items()]
    write_private("fits_robust_ym.pkl", {"fits": fits, "a1": f_a1, "joint_vcov": joint})
    write_public("outputs/robust/runner_month_contrasts.csv", pd.concat(rows, ignore_index=True))
    write_public("outputs/robust/runner_month_fixed_hour_contrasts.csv", pd.DataFrame(fixed))
    write_public("outputs/robust/runner_month_decomposition_a1.json", d_a1)
    write_public("outputs/robust/runner_month_decomposition.json", d_original)
    manifest("robust_ym", {"registered_runner_month_max_difference": max(check.values())})
    for label in LABELS:
        log(label, {k: round(v["estimate"], 4) for k, v in d_a1[label].items() if isinstance(v, dict)})


def usual_cell(sessions):
    """Each runner's modal 10-km cell over all eligible sessions, ties to the lower cell id (derive.runner_days)."""
    counts = sessions.groupby(["user_hash", "cell_10km"]).size().reset_index(name="k")
    modal = counts.sort_values(["user_hash", "k", "cell_10km"], ascending=[True, False, True]).drop_duplicates("user_hash")
    return modal.set_index("user_hash").cell_10km


def stage_robust_cell():
    sessions = load_sessions()
    main = main_sample(sessions)
    use_column(3)
    modal = usual_cell(sessions)
    main["at_usual_cell"] = main.cell_10km.eq(main.user_hash.map(modal))
    usual = main.loc[main.at_usual_cell].reset_index(drop=True)
    fits, rows = {}, []
    for mid in PRIMARY + ("s_start_minutes",):
        spec = dict(SPECS[mid], id=mid + "_runner_cell", fixed_effect="runner_cell", group="Season and place (b)")
        fits[spec["id"]], sample = fit_model(main, spec)
        rows.append(estimand_frame(fits[spec["id"]], sample, "Season and place (b)"))
        spec = dict(SPECS[mid], id=mid + "_usual_cell", sample="main_usual_cell", group="Season and place (b)")
        fits[spec["id"]], sample = fit_model(usual, spec)
        rows.append(estimand_frame(fits[spec["id"]], sample, "Season and place (b)"))
    cells_per_runner = main.groupby("user_hash").cell_10km.nunique()
    descriptive = {"share_of_main_sessions_at_usual_cell": float(main.at_usual_cell.mean()),
                   "usual_cell_sessions": public_totals(usual)["sessions"], "usual_cell_runners": public_totals(usual)["runners"],
                   "runners_with_more_than_one_cell": cm.public_count(int((cells_per_runner > 1).sum())),
                   "median_cells_per_runner": float(cells_per_runner.median()),
                   "runner_cell_groups": f">={cm.floor10(main.groupby(['user_hash', 'cell_10km']).ngroups)}"}
    write_private("fits_robust_cell.pkl", {"fits": fits})
    write_public("outputs/robust/place_contrasts.csv", pd.concat(rows, ignore_index=True))
    write_public("outputs/robust/place_descriptives.json", descriptive)
    manifest("robust_cell", descriptive)


# ---------------------------------------------------------------- stage: heart-rate recording (c)

def local_dates(frame, zone_by_runner):
    out = pd.Series(index=frame.index, dtype=object)
    stamp = pd.to_datetime(frame.start_utc, unit="s", utc=True)
    zones = frame.user_hash.map(zone_by_runner)
    for zone, index in zones.groupby(zones).groups.items():
        out.loc[index] = stamp.loc[index].dt.tz_convert(zone).dt.strftime("%Y-%m-%d").to_numpy()
    return out


def stage_robust_hr():
    sessions = load_sessions()
    use_column(3)
    panel = pd.read_parquet(HB / "private/runner_days.parquet")
    panel = panel.loc[panel.day_max_c.notna()].copy()  # as run_behaviour.load_samples
    panel["run"] = panel.run.astype(float)
    panel["canonical_start_utc"] = panel.noon_utc
    panel["geo_mean_y"] = np.where(panel.south, -1.0, 1.0)
    panel["date_key"] = pd.to_datetime(panel.local_date).dt.strftime("%Y-%m-%d")
    panel = panel.reset_index(drop=True)
    if len(panel) != 503410 or panel.user_hash.nunique() != 729:
        raise RuntimeError("Participation-panel contract changed")
    # Runner time zone: the modal zone at the usual cell (derive.runner_days); applied to every recorded run.
    modal = usual_cell(sessions)
    here = sessions.loc[sessions.cell_10km.eq(sessions.user_hash.map(modal))]
    zone = here.groupby("user_hash").gps_iana_zone.agg(lambda s: s.mode().iloc[0])
    meta = pd.read_parquet(PROJECT / "data/interim/stage1b_metadata_history.parquet",
                           columns=["session_hash", "user_hash", "start_utc", "has_hr_record", "eligible_recorded_running_history"])
    runs = meta.loc[meta.eligible_recorded_running_history & meta.user_hash.isin(set(panel.user_hash))].reset_index(drop=True)
    runs["date_key"] = local_dates(runs, zone)
    # Agreement of the zone rule with the session's own local date, for runs that are analysis sessions.
    own = runs.merge(sessions[["session_hash", "local_date"]], on="session_hash", how="inner")
    agreement = float((pd.to_datetime(own.local_date).dt.strftime("%Y-%m-%d") == own.date_key).mean())
    # (c1) participation from every recorded run (with or without heart rate), registered participation model.
    any_run = set(zip(runs.user_hash, runs.date_key))
    panel["run_any_recorded"] = np.maximum(panel.run.to_numpy(), np.fromiter(((u, d) in any_run for u, d in zip(panel.user_hash, panel.date_key)), float, len(panel)))
    p_reg, _ = fit_model(panel, SPECS["p_run"])
    published = pd.read_csv(PCT / "outputs/table2_contrasts.csv")
    old = float(published.loc[published.model_id.eq("p_run") & published.target_label.eq("P95"), "estimate"].iloc[0])
    new = en.linear_contrast(p_reg, eb.contrast_vector(p_reg, p_reg.spec, CONFIG, DAILY["P95"], DAILY["P50"]))["estimate"]
    if abs(new - old) > 1e-8:
        raise RuntimeError("Registered participation estimate not reproduced")
    p_any_spec = dict(SPECS["p_run"], id="p_run_any_recorded", outcome="run_any_recorded", group="Heart-rate recording (c)",
                      label="Recorded any run on the day (with or without heart rate)")
    p_any, _ = fit_model(panel, p_any_spec)
    # (c2) probability that a recorded run carries heart rate, daily maximum at the usual cell on its local date.
    keep = panel[["user_hash", "date_key", "day_max_c", "year_month_local", "local_weekday", "south", "local_date", "noon_utc"]]
    runs = runs.merge(keep, on=["user_hash", "date_key"], how="inner", validate="many_to_one")
    runs["hr_recorded"] = runs.has_hr_record.astype(float)
    runs["canonical_start_utc"] = runs.noon_utc  # seasonal phase of the local day, as in the participation panel
    runs["geo_mean_y"] = np.where(runs.south, -1.0, 1.0)
    hr_spec = {"id": "c_hr_recorded", "group": "Heart-rate recording (c)", "label": "Recorded run carries heart rate (probability)",
               "outcome": "hr_recorded", "log": False, "sample": "recorded_runs", "exposure": "day_max_c", "form": "rcs3",
               "fixed_effect": "runner", "temporal": "fourier", "dow": True}
    hr_ym = dict(hr_spec, id="c_hr_recorded_runner_month", fixed_effect="runner_month", temporal="none",
                 label="Recorded run carries heart rate (probability), runner x year-month effects")
    f_hr, s_hr = fit_model(runs, hr_spec)
    f_hr_ym, _ = fit_model(runs, hr_ym)
    rows = [estimand_frame(p_reg, panel, "Participation (registered)"), estimand_frame(p_any, panel, "Heart-rate recording (c)"),
            estimand_frame(f_hr, s_hr, "Heart-rate recording (c)"), estimand_frame(f_hr_ym, s_hr, "Heart-rate recording (c)")]
    out = pd.concat(rows, ignore_index=True)
    near = lambda t: (runs.day_max_c - t).abs().le(2.0)
    descriptive = {
        "recorded_runs_in_panel_windows": f">={cm.floor10(len(runs))}",
        "share_of_recorded_runs_with_heart_rate": float(runs.hr_recorded.mean()),
        "share_with_heart_rate_within_2C_of_P50": float(runs.loc[near(DAILY["P50"]), "hr_recorded"].mean()),
        "share_with_heart_rate_within_2C_of_P95": float(runs.loc[near(DAILY["P95"]), "hr_recorded"].mean()),
        "runner_days_with_a_heart_rate_run_share": float(panel.run.mean()),
        "runner_days_with_any_recorded_run_share": float(panel.run_any_recorded.mean()),
        "zone_rule_agreement_with_session_local_date": agreement,
        "zone_rule": "local date of every recorded run in the runner's modal time zone at the usual cell; exposure is the daily maximum at the usual cell",
    }
    write_private("fits_robust_hr.pkl", {"fits": {"p_run": p_reg, "p_run_any_recorded": p_any, "c_hr_recorded": f_hr, "c_hr_recorded_runner_month": f_hr_ym}})
    write_public("outputs/robust/hr_recording_contrasts.csv", out)
    write_public("outputs/robust/hr_recording_descriptives.json", descriptive)
    rows_curve = []
    for f, sample in ((p_reg, panel), (p_any, panel), (f_hr, s_hr)):
        rows_curve.extend(curve_rows(f, sample, tuple(CONFIG["plot_envelope"])))
    write_public("outputs/robust/hr_recording_curves.csv", pd.DataFrame(rows_curve))
    manifest("robust_hr", {"registered_participation_difference": abs(new - old), **descriptive})
    log("\n" + out.loc[out.target_label.eq("P95"), ["model_id", "display_estimate", "display_ci_low", "display_ci_high", "p_value"]].to_string(index=False))
    log(descriptive)


# ---------------------------------------------------------------- stage: registered sensitivity set under column (3)

def sensitivity_samples(main):
    counts = main.groupby("user_hash").session_hash.transform("size")
    return {"main": main, "main_20to180": main.loc[main.duration_minutes.between(20, 180)].reset_index(drop=True),
            "main_ge20": main.loc[counts.ge(20)].reset_index(drop=True),
            "main_era5": main.loc[main.day_max_era5_c.notna()].reset_index(drop=True),
            "main_cap20": main.loc[main.day_max_c_20km.notna()].reset_index(drop=True),
            "main_prior": main.loc[main.prior_recorded_minutes.notna()].reset_index(drop=True)}


def sensitivity_ids():
    ids = [s["id"] for s in rb.registry() if s["group"] == "Sensitivity"]
    return [ids[i::3] for i in range(3)]


def stage_sensitivity(part):
    sessions = load_sessions()
    main = main_sample(sessions)
    samples = sensitivity_samples(main)
    use_column(3)
    rows, fits = [], {}
    for mid in sensitivity_ids()[part - 1]:
        spec = SPECS[mid]
        fits[mid], sample = fit_model(samples[spec["sample"]], spec)
        rows.append(estimand_frame(fits[mid], sample, "Sensitivity"))
    write_private(f"fits_sensitivity_{part}.pkl", fits)
    write_private(f"sensitivity_{part}.parquet", pd.concat(rows, ignore_index=True))
    manifest(f"sensitivity_{part}", {"models": sorted(fits)})


def stage_sensitivity_combine():
    frames = [read_private(f"sensitivity_{p}.parquet") for p in (1, 2, 3)]
    out = pd.concat(frames, ignore_index=True)
    registered = pd.read_csv(PCT / "outputs/sensitivity_contrasts.csv")
    keys = ["model_id", "contrast", "target_label"]
    out = out.merge(registered[keys + ["estimate", "ci_low", "ci_high", "display_estimate", "display_ci_low", "display_ci_high"]],
                    on=keys, how="left", suffixes=("", "_registered"), validate="one_to_one")
    expected = len([s for s in rb.registry() if s["group"] == "Sensitivity"]) * len(LABELS)
    if len(out) != expected:
        raise RuntimeError("Sensitivity set incomplete")
    write_public("outputs/robust/sensitivity_contrasts.csv", out)
    manifest("sensitivity_combine", {"contrasts": len(out)})


# ---------------------------------------------------------------- stage: session composition (addendum A2) under column (3)

def stage_a2():
    sessions = load_sessions()
    main = main_sample(sessions)
    composition = pd.read_parquet(A2DIR / "private/composition.parquet")
    if not composition.session_hash.is_unique:
        raise RuntimeError("Duplicate session_hash in composition.parquet")
    frame = main.merge(composition.drop(columns=["user_hash"]), on="session_hash", how="left", validate="one_to_one")
    use_column(3)
    base = {k: v for k, v in SPECS["b2_speed"].items() if k not in ("id", "group", "label", "outcome", "log", "sample", "parent")}
    outcomes = [("walk20", "walk_share_20_pct"), ("walk15", "walk_share_15_pct"), ("pause", "pause_share_pct"), ("cv", "speed_cv_60s")]
    rows, fits = [], {}
    for key, outcome in outcomes:
        for suffix, subset in (("", frame), ("_dense", frame.loc[frame.median_interval_s.le(15.0)])):
            spec = {"id": f"a2_{key}{suffix}", "group": "Addendum A2", "outcome": outcome, "log": False, "sample": "main_cc" + suffix, **base}
            fits[spec["id"]], sample = fit_model(subset.reset_index(drop=True), spec)
            f = estimand_frame(fits[spec["id"]], sample, "Addendum A2")
            f["outcome_mean"] = float(sample[outcome].mean())
            rows.append(f)
    out = pd.concat(rows, ignore_index=True)
    write_private("fits_a2.pkl", fits)
    write_public("outputs/robust/a2_contrasts.csv", out)
    manifest("a2", {"models": sorted(fits)})
    log("\n" + out.loc[out.target_label.eq("P95"), ["model_id", "display_estimate", "display_ci_low", "display_ci_high", "p_value"]].to_string(index=False))


STAGES = {"fit_main": stage_fit_main, "fit_physio": stage_fit_physio, "post": stage_post, "robust_ym": stage_robust_ym,
          "robust_cell": stage_robust_cell, "robust_hr": stage_robust_hr, "sensitivity_combine": stage_sensitivity_combine, "a2": stage_a2}

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--stage", required=True, choices=sorted(STAGES) + ["sensitivity"])
    parser.add_argument("--part", type=int, default=1)
    args = parser.parse_args()
    if args.stage == "sensitivity":
        stage_sensitivity(args.part)
    else:
        STAGES[args.stage]()
    log("done", args.stage)
