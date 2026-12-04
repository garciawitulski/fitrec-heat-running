"""Registered estimation for the behavioural-adaptation analysis (plan: spec/analysis_plan.md).

Run from the project root after derive.py. Locks the exposure-only constants (knots, plotting
range, calendar years) before any fit, then estimates the primary family, the secondary outcomes,
the weekend modifier, the sensitivity budget, the participation panel and the pooled physiological
model used by the accounting decomposition. Public outputs are aggregates only; fits and
full-precision estimates stay private.
"""
from __future__ import annotations

import json
import pickle
import sys
import traceback
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402
import engine_b as eb  # noqa: E402
import engine as en  # noqa: E402

BASE, PROJECT = cm.BASE, cm.PROJECT
UNIFIED = PROJECT / "analyses/unified_cohort_20261001"
TARGETS = (25.0, 30.0)
REFERENCE = 20.0
PRIMARY = ("b1_heat_avoided", "b2_speed", "b3_log_duration", "h1_hr_mean")
GRID_STEP = 0.5


# ---------------------------------------------------------------- samples

def load_samples():
    sessions = pd.read_parquet(BASE / "private/sessions.parquet")
    panel = pd.read_parquet(BASE / "private/runner_days.parquet")
    import cohort  # single-cohort analysis: the physiological (steady-speed) cohort
    _, _, physio = cohort.build()
    physio = physio.merge(sessions[["session_hash", "day_max_c", "day_mean_c", "local_date", "local_weekday", "weekend",
                                    "year_month_local"]], on="session_hash", how="left", validate="one_to_one")
    main = sessions.loc[sessions.day_max_c.notna()].reset_index(drop=True)
    panel = panel.loc[panel.day_max_c.notna()].copy()
    panel["run"] = panel.run.astype(float)
    panel["canonical_start_utc"] = panel.noon_utc
    panel["geo_mean_y"] = np.where(panel.south, -1.0, 1.0)  # hemisphere only; no coordinate is stored
    counts = main.groupby("user_hash").session_hash.transform("size")
    samples = {
        "main": main,
        "main_20to180": main.loc[main.duration_minutes.between(20, 180)].reset_index(drop=True),
        "main_ge20": main.loc[counts.ge(20)].reset_index(drop=True),
        "main_era5": main.loc[main.day_max_era5_c.notna()].reset_index(drop=True),
        "main_cap20": main.loc[main.day_max_c_20km.notna()].reset_index(drop=True),
        "main_prior": main.loc[main.prior_recorded_minutes.notna()].reset_index(drop=True),
        "physio": physio.reset_index(drop=True),
        "physio_day": physio.loc[physio.day_max_c.notna()].reset_index(drop=True),
        "panel": panel.reset_index(drop=True),
    }
    return samples


# ---------------------------------------------------------------- locked constants

def lock_config(samples):
    if cm.CONFIG.exists():
        config = cm.read_config()
        if cm.digest(cm.CONFIG) != (BASE / "spec/config.sha256").read_text().strip():
            raise RuntimeError("Locked configuration checksum mismatch")
        return config
    main = samples["main"]
    unified = json.loads((UNIFIED / "spec/config.json").read_text(encoding="utf-8"))
    quant = lambda s, q: [float(v) for v in s.quantile(q)]
    years = set()
    for name in ("main", "physio", "panel"):
        years |= set(int(y) for y in pd.to_datetime(samples[name].canonical_start_utc, unit="s", utc=True).dt.year.unique())
    config = {
        "analysis_id": "FITREC-HEAT-BEHAVIOUR-20261001", "version": "1.0", "locked_at_utc": cm.utc_now(),
        "status": "EXPOSURE_ONLY_CONSTANTS_LOCKED_BEFORE_FITS",
        "exposure": "day_max_c: maximum hourly 2 m temperature over the local calendar day at the assigned ERA5-Land cell",
        "reference_c": REFERENCE, "target_c": list(TARGETS),
        "knots": {"rcs3": quant(main.day_max_c, [.1, .5, .9]), "rcs4": quant(main.day_max_c, [.05, .35, .65, .95]),
                  "session_temp_rcs3": list(unified["temperature_knots"]["F3"])},
        "speed_knots": list(unified["speed_knots"]),
        "calendar_year_levels": sorted(years),
        "plot_envelope": quant(main.day_max_c, [.01, .99]),
        "support_rule": {"window_halfwidth_c": 2, "minimum_runners": cm.MIN_PUBLIC_RUNNERS,
                         "within_runner": "at least 10 runners with sessions near 20 C, near the target, and near both"},
        "inference": "runner-clustered CR1 G/(G-1)*(N-1)/(N-rank), t(G-1); two-way runner x date as sensitivity; pointwise 95% intervals",
        "multiplicity": "Holm within the primary family (b1, b2, b3, h1) at the 30 C target; nominal elsewhere",
        "typical_segment_speed_m_s": float(samples["physio"].speed_lag60.mean()),
    }
    for name, knots in config["knots"].items():
        if not np.all(np.diff(knots) > 0):
            raise RuntimeError(f"Coincident knots: {name}")
    cm.write_public("spec/config.json", config)
    cm.write_public("spec/config.sha256", cm.digest(cm.CONFIG) + "\n")
    return config


# ---------------------------------------------------------------- registry

def registry():
    base = {"exposure": "day_max_c", "form": "rcs3", "fixed_effect": "runner", "temporal": "fourier", "dow": True}
    outcomes = {"b1_heat_avoided": ("heat_avoided_c", False), "b2_speed": ("gps_speed_median_m_s", False),
                "b3_log_duration": ("log_duration", True), "h1_hr_mean": ("hr_mean", False)}
    labels = {"b1_heat_avoided": "Heat avoided: session temperature minus the day's maximum (C)",
              "b2_speed": "Median whole-session speed (m/s)", "b3_log_duration": "Duration (log minutes)",
              "h1_hr_mean": "Whole-session mean heart rate (beats/min)"}
    specs = []
    for mid, (outcome, log) in outcomes.items():
        specs.append({"id": mid, "group": "Primary", "label": labels[mid], "outcome": outcome, "log": log, "sample": "main", **base})
    secondary = [("s_start_minutes", "start_minutes_local", "Local start time (minutes from midnight)", False, "main"),
                 ("s_start_before_09", "start_before_09", "Started before 09:00 local (probability)", False, "main"),
                 ("s_start_after_19", "start_after_19", "Started at or after 19:00 local (probability)", False, "main"),
                 ("s_day_percentile", "session_day_percentile", "Session temperature as a percentile of the day's hours", False, "main"),
                 ("s_log_distance", "log_distance", "Distance (log km)", True, "main"),
                 ("s_segment_speed", "speed_lag60", "Speed in steady-speed segments (m/s)", False, "physio_day")]
    for mid, outcome, label, log, sample in secondary:
        specs.append({"id": mid, "group": "Secondary outcomes", "label": label, "outcome": outcome, "log": log, "sample": sample, **base})
    for mid, (outcome, log) in outcomes.items():
        specs.append({"id": "w_" + mid, "group": "Weekend modifier", "label": labels[mid] + ", weekend vs weekday", "outcome": outcome,
                      "log": log, "sample": "main", **base, "dow": False, "modifier": "weekend"})
    changes = [("daymean", "Daily mean instead of daily maximum", {"exposure": "day_mean_c"}, "main"),
               ("era5", "ERA5 0.25 degree daily maximum", {"exposure": "day_max_era5_c"}, "main_era5"),
               ("cap20", "Weather cell within 20 km", {"exposure": "day_max_c_20km"}, "main_cap20"),
               ("twoway", "Two-way clustering, runner x date", {"cluster": "runner_date"}, "main"),
               ("runner_month", "Runner x year-month effects", {"fixed_effect": "runner_month", "temporal": "none"}, "main"),
               ("dew", "Daily maximum dew point added", {"extra_controls": ["day_max_dew_c"]}, "main"),
               ("20to180", "Sessions of 20-180 min", {}, "main_20to180"),
               ("ge20", "Runners with at least 20 sessions", {}, "main_ge20"),
               ("hinge", "Hinge at 20 C", {"form": "hinge"}, "main"),
               ("rcs4", "Four-knot spline", {"form": "rcs4"}, "main"),
               ("prior14", "Recorded running time in the previous 14 days added (sessions with a computed history)",
                {"extra_controls": ["prior_recorded_minutes"]}, "main_prior")]
    for mid, (outcome, log) in outcomes.items():
        for suffix, label, change, sample in changes:
            specs.append({"id": f"{mid}_{suffix}", "group": "Sensitivity", "label": label, "outcome": outcome, "log": log,
                          "sample": sample, "parent": mid, **base, **change})
    specs.append({"id": "b3_log_duration_levels", "group": "Sensitivity", "label": "Duration in minutes (levels)", "outcome": "duration_minutes",
                  "log": False, "sample": "main", "parent": "b3_log_duration", **base})
    specs.append({"id": "s_log_distance_levels", "group": "Sensitivity", "label": "Distance in km (levels)", "outcome": "gps_distance_km",
                  "log": False, "sample": "main", "parent": "s_log_distance", **base})
    specs.append({"id": "p_run", "group": "Participation (exploratory)", "label": "Recorded a run on the day (probability)", "outcome": "run",
                  "log": False, "sample": "panel", "exposure": "day_max_c", "form": "rcs3", "fixed_effect": "runner_month", "temporal": "none", "dow": True})
    specs.append({"id": "p_run_twoway", "group": "Participation (exploratory)", "label": "Recorded a run on the day, two-way clustering", "outcome": "run",
                  "log": False, "sample": "panel", "exposure": "day_max_c", "form": "rcs3", "fixed_effect": "runner_month", "temporal": "none",
                  "dow": True, "cluster": "runner_date", "parent": "p_run"})
    specs.append({"id": "h2_pooled_session_temp", "group": "Physiological (fixed speed)",
                  "label": "Heart rate in steady-speed segments against session temperature at fixed speed", "outcome": "hr_lag60", "log": False,
                  "sample": "physio", "exposure": "temp_c_10km", "form": "rcs3", "knots_key": "session_temp_rcs3", "fixed_effect": "runner",
                  "temporal": "fourier", "dow": False, "extra_controls": ["speed_rcs", "prior_recorded_minutes", "fitness_speed_kmh_28d"]})
    ids = [s["id"] for s in specs]
    if len(ids) != len(set(ids)):
        raise RuntimeError("Duplicate model ids")
    return specs


# ---------------------------------------------------------------- curves and decomposition

def curve_rows(fit_result, spec, config):
    lo, hi = config["plot_envelope"]
    grid = np.arange(np.ceil(lo / GRID_STEP) * GRID_STEP, hi + 1e-9, GRID_STEP)
    rows = []
    for d in grid:
        v = eb.contrast_vector(fit_result, spec, config, float(d), REFERENCE)
        rows.append({"model_id": spec["id"], "outcome": spec["outcome"], "exposure_c": float(d), **en.linear_contrast(fit_result, v)})
    return pd.DataFrame(rows)


def level_vector(fit_result, spec, config, sample, target):
    """Vector giving mean(y) + [s(target) - mean_j s(D_j)]: the sample-average modelled level at the target."""
    basis = eb.exposure_basis(sample[spec["exposure"]], spec["form"], config, knots_key=spec.get("knots_key"))
    at = eb.exposure_basis([target], spec["form"], config, knots_key=spec.get("knots_key")).iloc[0]
    diff = at - basis.mean(axis=0)
    v = np.zeros(len(fit_result.names))
    for i, name in enumerate(fit_result.names):
        if name in diff.index:
            v[i] = diff[name]
    return v, float(sample[spec["outcome"]].mean())


def delta_method(function, betas, vcovs, step=1e-6):
    """Estimate and standard error of function(stacked beta) with block-diagonal covariance (independent fits)."""
    sizes = [len(b) for b in betas]
    theta = np.concatenate(betas)
    value = function(theta)
    grad = np.zeros(len(theta))
    for i in range(len(theta)):
        h = step * max(1.0, abs(theta[i]))
        up, down = theta.copy(), theta.copy()
        up[i] += h
        down[i] -= h
        grad[i] = (function(up) - function(down)) / (2 * h)
    variance, start = 0.0, 0
    for size, vc in zip(sizes, vcovs):
        g = grad[start:start + size]
        variance += float(g @ vc @ g)
        start += size
    return float(value), float(np.sqrt(max(variance, 0.0)))


def decomposition(fits, specs, samples, config, target=30.0):
    """Accounting decomposition at D = target vs 20 C (not causal mediation); assumptions in the plan, section 7."""
    spec = {s["id"]: s for s in specs}
    b1, b2, h1, h2 = (fits[k] for k in ("b1_heat_avoided", "b2_speed", "h1_hr_mean", "h2_pooled_session_temp"))
    main = samples["main"]
    v_level20, ybar = level_vector(b1, spec["b1_heat_avoided"], config, main, REFERENCE)
    v_r1 = eb.contrast_vector(b1, spec["b1_heat_avoided"], config, target, REFERENCE)
    v_r2 = eb.contrast_vector(b2, spec["b2_speed"], config, target, REFERENCE)
    v_rh = eb.contrast_vector(h1, spec["h1_hr_mean"], config, target, REFERENCE)
    s_spec = spec["h2_pooled_session_temp"]
    names2 = h2.names
    t_index = [i for i, nm in enumerate(names2) if nm.startswith("D") and nm[1:].isdigit()]
    speed_index = [i for i, nm in enumerate(names2) if nm.startswith("speed_rcs")]
    vbar = config["typical_segment_speed_m_s"]
    speed_knots = np.asarray(config["speed_knots"], float)

    def g(beta2, t1, t0):
        b_1 = eb.exposure_basis([t1], "rcs3", config, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        b_0 = eb.exposure_basis([t0], "rcs3", config, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        return float((b_1 - b_0) @ beta2[t_index])

    def h(beta2, v1, v0):
        s_1 = en.restricted_cubic_basis([v1], speed_knots)[0]
        s_0 = en.restricted_cubic_basis([v0], speed_knots)[0]
        return float((s_1 - s_0) @ beta2[speed_index])

    n1, n2, nh, n4 = len(b1.beta), len(b2.beta), len(h1.beta), len(h2.beta)

    def parts(theta):
        beta1, beta_2, beta_h, beta2 = theta[:n1], theta[n1:n1 + n2], theta[n1 + n2:n1 + n2 + nh], theta[n1 + n2 + nh:]
        level20 = ybar + float(v_level20 @ beta1)          # heat avoided on a 20 C day
        r1 = float(v_r1 @ beta1)                            # change in heat avoided
        r2 = float(v_r2 @ beta_2)                           # change in speed
        rh = float(v_rh @ beta_h)                           # observed net change in mean heart rate
        t0 = REFERENCE + level20
        rise_no_behaviour = g(beta2, target + level20, t0)
        rise_timing = g(beta2, target + level20 + r1, t0)
        speed_term = h(beta2, vbar + r2, vbar)
        predicted = rise_timing + speed_term
        offset = 1.0 - rh / rise_no_behaviour if abs(rise_no_behaviour) > 1e-12 else np.nan
        return {"session_temperature_on_reference_day_c": t0, "heat_avoided_change_c": r1, "speed_change_m_s": r2,
                "net_heart_rate_change": rh, "rise_without_behavioural_change": rise_no_behaviour,
                "rise_with_observed_timing": rise_timing, "speed_contribution": speed_term,
                "predicted_rise_timing_and_speed": predicted, "offset_fraction": offset,
                "timing_offset_fraction": 1.0 - rise_timing / rise_no_behaviour if abs(rise_no_behaviour) > 1e-12 else np.nan}

    betas = [b1.beta, b2.beta, h1.beta, h2.beta]
    vcovs = [b1.vcov, b2.vcov, h1.vcov, h2.vcov]
    out = {"target_c": target, "reference_c": REFERENCE, "typical_segment_speed_m_s": vbar}
    crit = stats.norm.ppf(0.975)
    for key in parts(np.concatenate(betas)):
        est, se = delta_method(lambda theta, k=key: parts(theta)[k], betas, vcovs)
        out[key] = {"estimate": est, "se": se, "ci_low": est - crit * se, "ci_high": est + crit * se}
    out["note"] = ("Accounting under additivity and linearity: f_T from the pooled fixed-speed model applied to the session temperature "
                   "implied by the day's maximum and the modelled heat avoided; the speed term applies the segment speed spline around the "
                   "typical segment speed to the change in whole-session median speed; independent fits, delta-method normal intervals.")
    return out


# ---------------------------------------------------------------- main

def main():
    started = cm.utc_now()
    samples = load_samples()
    config = lock_config(samples)
    specs = registry()
    fits, estimands, tests, curves, model_rows, failures = {}, [], [], [], [], {}
    for spec in specs:
        sample = samples[spec["sample"]]
        try:
            fit_result = eb.fit_spec(sample, spec, config)
        except Exception as error:  # the registry is fixed; a failure is recorded, never silently dropped
            failures[spec["id"]] = {"error": repr(error), "trace": traceback.format_exc()}
            model_rows.append({"model_id": spec["id"], "group": spec["group"], "label": spec["label"], "outcome": spec["outcome"],
                               "sample": spec["sample"], "parent": spec.get("parent"), "status": "FAILED"})
            continue
        fits[spec["id"]] = fit_result
        estimands.append(eb.estimand_rows(fit_result, spec, config, TARGETS, REFERENCE))
        tests.extend(eb.joint_tests(fit_result, spec))
        if spec["id"] in PRIMARY or spec["id"] in ("p_run", "h2_pooled_session_temp"):
            curves.append(curve_rows(fit_result, spec, config))
        d = fit_result.diagnostics
        model_rows.append({"model_id": spec["id"], "group": spec["group"], "label": spec["label"], "outcome": spec["outcome"],
                           "sample": spec["sample"], "parent": spec.get("parent"), "status": "ESTIMATED",
                           "rows": d["sessions"], "runners_exact": d["runners"], "rank": d["rank"], "full_rank": d["full_rank_after_absorption"],
                           "two_way_eigenvalues_clipped": d.get("two_way_eigenvalues_clipped", False)})
        print(spec["id"], "rows", d["sessions"], "rank", d["rank"], flush=True)
    estimands = pd.concat(estimands, ignore_index=True)
    # Holm within the primary family at the 30 C target.
    mask = estimands.model_id.isin(PRIMARY) & estimands.target_c.eq(30.0) & estimands.contrast.eq("R")
    estimands["p_holm_primary_family"] = np.nan
    estimands.loc[mask, "p_holm_primary_family"] = eb.holm_adjust(estimands.loc[mask, "p_value"].tolist())
    # Support for the main sample (the exposure-only rule), physiological sample and panel.
    support = {name: [eb.support(samples[name], "day_max_c", t, REFERENCE) for t in TARGETS] for name in ("main", "physio_day", "panel")}
    support_public = {name: [{k: v for k, v in row.items() if not k.startswith("_")} for row in rows] for name, rows in support.items()}
    # Disclosure-guarded totals.
    panel = samples["panel"].assign(session_hash=lambda f: f.user_hash.astype(str) + "|" + f.local_date.astype(str))
    totals = cm.guard_totals({"main": samples["main"], "main_20to180": samples["main_20to180"], "main_ge20": samples["main_ge20"],
                              "main_era5": samples["main_era5"], "main_cap20": samples["main_cap20"], "main_prior": samples["main_prior"], "physio": samples["physio"],
                              "physio_day": samples["physio_day"], "panel": panel})
    exact = {k: {"sessions": int(len(v)), "runners": int(v.user_hash.nunique())} for k, v in samples.items()}
    for row in model_rows:
        if row["status"] == "ESTIMATED":
            total = totals[row["sample"]]
            row["sessions"] = total["sessions"] if row["sample"] != "panel" else total["sessions"]
            row["runners"] = total["runners"]
            del row["runners_exact"]
    decomposition_out = decomposition(fits, specs, samples, config) if all(k in fits for k in PRIMARY + ("h2_pooled_session_temp",)) else {"status": "NOT_COMPUTED"}
    public_estimands = estimands.copy()
    for col in ("estimate", "se", "ci_low", "ci_high"):
        public_estimands[col] = public_estimands[col].astype(float).round(4)
    public_estimands["p_value"] = public_estimands.p_value.astype(float).round(4)
    public_estimands["p_holm_primary_family"] = public_estimands.p_holm_primary_family.astype(float).round(4)
    cm.write_private("fits.pkl", fits)
    cm.write_private("estimands_full_precision.parquet", estimands)
    cm.write_private("totals_exact.json", exact)
    cm.write_private("support_exact.json", support)
    cm.write_private("failures.json", failures)
    cm.write_public("outputs/model_registry.json", model_rows)
    cm.write_public("outputs/estimands.csv", public_estimands.to_csv(index=False, lineterminator="\n"))
    cm.write_public("outputs/global_tests.csv", pd.DataFrame(tests).round(4).to_csv(index=False, lineterminator="\n"))
    cm.write_public("outputs/curves.csv", pd.concat(curves, ignore_index=True).round(4).to_csv(index=False, lineterminator="\n"))
    cm.write_public("outputs/support.json", support_public)
    cm.write_public("outputs/totals.json", totals)
    cm.write_public("outputs/decomposition.json", decomposition_out)
    cm.write_public("outputs/execution_manifest.json", {
        "analysis_id": config["analysis_id"], "started_at_utc": started, "completed_at_utc": cm.utc_now(),
        "locked_config_sha256": cm.digest(cm.CONFIG), "models_registered": len(specs), "models_estimated": len(fits),
        "models_failed": sorted(failures), "code_sha256": {p.name: cm.digest(p) for p in sorted((BASE / "code").glob("*.py"))},
        "multiplicity_family": list(PRIMARY)})
    print(json.dumps({"estimated": len(fits), "registered": len(specs), "failed": sorted(failures)}))


if __name__ == "__main__":
    main()
