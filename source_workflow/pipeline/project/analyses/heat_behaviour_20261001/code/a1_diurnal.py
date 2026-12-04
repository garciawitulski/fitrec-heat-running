"""Addendum A1 (spec/addendum_A1.md): behavioural timing versus the diurnal structure of hot days.

Refits the registered heat-avoided model with indicators of the local start hour on the main
sample, computes the joint runner-clustered covariance of the two heat-avoided fits, and adds the
benchmark at an unchanged clock hour to the accounting decomposition. Run from the project root
after run_behaviour.py, whose fits are read from private/fits.pkl and must be reproduced exactly.
Public outputs are aggregates only.
"""
from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402
import engine_b as eb  # noqa: E402
import engine as en  # noqa: E402
import run_behaviour as rb  # noqa: E402

REFERENCE = rb.REFERENCE
TARGETS = rb.TARGETS
WINDOW_C = 1.0          # descriptive diurnal range: days whose maximum lies within 1 C of 20 and 30 C


# ---------------------------------------------------------------- design

def hour_indicators(sample):
    """Indicators of the local start hour (0-23), omitting the modal hour as the reference level."""
    hours = (np.floor(en._finite(sample.start_minutes_local, "local start minutes") / 60.0)).astype(int)
    if hours.min() < 0 or hours.max() > 23:
        raise ValueError("Local start hour outside 0-23")
    reference = int(np.argmax(np.bincount(hours, minlength=24)))
    columns = {f"start_hour_{h:02d}": (hours == h).astype(float) for h in range(24) if h != reference}
    return pd.DataFrame(columns), reference


def a1_spec(b1_spec, hour_columns):
    spec = dict(b1_spec)
    spec.update({"id": "a1_heat_avoided_fixed_hour", "group": "Addendum A1",
                 "label": "Heat avoided at a fixed local start hour (C)",
                 "extra_controls": list(b1_spec.get("extra_controls", ())) + list(hour_columns)})
    return spec


# ---------------------------------------------------------------- joint inference

def joint_fit(sample, specs, config):
    """Fits specs on one sample (runner fixed effects, runner clusters) and returns the fits and their joint CR1 covariance.

    Diagonal blocks equal the one-way covariance of engine_b.fit; the cross blocks use the stacked
    cluster scores with the factor sqrt(f_j f_k), f = G/(G-1) (N-1)/(N-rank).
    """
    sample = sample.reset_index(drop=True)
    groups = sample.user_hash.to_numpy()
    cores, results = [], []
    for spec in specs:
        design = eb.design_matrix(sample, spec, config)
        y = eb.outcome_vector(sample, spec)
        cores.append(eb._core(y, design, groups))
        results.append(eb.fit(y, design, groups, groups, None, spec, config))
    code, levels = pd.factorize(groups, sort=True)
    g = len(levels)
    scores = []
    for core in cores:
        s = np.zeros((g, core["p"]))
        np.add.at(s, code, core["z"] * core["residual"][:, None])
        scores.append(s)
    factors = [g / (g - 1) * (core["n"] - 1) / (core["n"] - core["rank"]) for core in cores]
    blocks = [[None] * len(cores) for _ in cores]
    for j, cj in enumerate(cores):
        for k, ck in enumerate(cores):
            vz = np.sqrt(factors[j] * factors[k]) * cj["bread"] @ (scores[j].T @ scores[k]) @ ck["bread"].T
            blocks[j][k] = vz / cj["scale"][:, None] / ck["scale"][None, :]
    joint = np.block(blocks)
    return results, (joint + joint.T) / 2, g


def contrast_from(betas, vectors, joint, df):
    """Estimate, SE and t interval of sum_k v_k' beta_k under the joint covariance."""
    v = np.concatenate(vectors)
    theta = np.concatenate(betas)
    estimate = float(v @ theta)
    se = float(np.sqrt(max(float(v @ joint @ v), 0.0)))
    crit = float(stats.t.ppf(0.975, df))
    p = float(2 * stats.t.sf(abs(estimate / se), df)) if se > 1e-14 else None
    return {"estimate": estimate, "se": se, "ci_low": estimate - crit * se, "ci_high": estimate + crit * se, "p_value": p}


# ---------------------------------------------------------------- decomposition at an unchanged clock hour

def fixed_hour_parts(rise_no_behaviour, rise_fixed_hour, rise_timing, speed_term, net):
    """Arithmetic of the decomposition against both benchmarks (addendum A1, item 3)."""
    predicted = rise_timing + speed_term
    out = {"rise_without_behavioural_change": rise_no_behaviour, "rise_at_unchanged_clock_hour": rise_fixed_hour,
           "diurnal_structure_part": rise_no_behaviour - rise_fixed_hour, "behavioural_timing_part": rise_fixed_hour - rise_timing,
           "rise_with_observed_timing": rise_timing, "speed_contribution": speed_term,
           "predicted_rise_timing_and_speed": predicted, "net_heart_rate_change": net}
    safe = abs(rise_fixed_hour) > 1e-12
    out.update({
        "total_offset_fraction_fixed_hour": 1.0 - net / rise_fixed_hour if safe else np.nan,
        "timing_offset_fraction_fixed_hour": 1.0 - rise_timing / rise_fixed_hour if safe else np.nan,
        "speed_offset_fraction_fixed_hour": -speed_term / rise_fixed_hour if safe else np.nan,
        "unexplained_fraction_fixed_hour": (predicted - net) / rise_fixed_hour if safe else np.nan,
        "structural_fraction_of_registered_benchmark": 1.0 - rise_fixed_hour / rise_no_behaviour if abs(rise_no_behaviour) > 1e-12 else np.nan,
        "total_offset_fraction_registered": 1.0 - net / rise_no_behaviour if abs(rise_no_behaviour) > 1e-12 else np.nan,
    })
    return out


def decomposition_a1(fits, a1_fit, specs, a1, samples, config, joint_ba, target):
    """Delta-method decomposition with the joint covariance for (b1, A1) and registered blocks for the other fits."""
    spec = {s["id"]: s for s in specs}
    b1, b2, h1, h2 = (fits[k] for k in ("b1_heat_avoided", "b2_speed", "h1_hr_mean", "h2_pooled_session_temp"))
    main = samples["main"]
    v_level20, ybar = rb.level_vector(b1, spec["b1_heat_avoided"], config, main, REFERENCE)
    v_r1 = eb.contrast_vector(b1, spec["b1_heat_avoided"], config, target, REFERENCE)
    v_ra = eb.contrast_vector(a1_fit, a1, config, target, REFERENCE)
    v_r2 = eb.contrast_vector(b2, spec["b2_speed"], config, target, REFERENCE)
    v_rh = eb.contrast_vector(h1, spec["h1_hr_mean"], config, target, REFERENCE)
    t_index = [i for i, nm in enumerate(h2.names) if nm.startswith("D") and nm[1:].isdigit()]
    speed_index = [i for i, nm in enumerate(h2.names) if nm.startswith("speed_rcs")]
    vbar = config["typical_segment_speed_m_s"]
    speed_knots = np.asarray(config["speed_knots"], float)

    def g(beta2, t1, t0):
        b_1 = eb.exposure_basis([t1], "rcs3", config, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        b_0 = eb.exposure_basis([t0], "rcs3", config, knots_key="session_temp_rcs3").iloc[0].to_numpy()
        return float((b_1 - b_0) @ beta2[t_index])

    def h(beta2, v1, v0):
        return float((en.restricted_cubic_basis([v1], speed_knots)[0] - en.restricted_cubic_basis([v0], speed_knots)[0]) @ beta2[speed_index])

    sizes = [len(b1.beta), len(a1_fit.beta), len(b2.beta), len(h1.beta), len(h2.beta)]
    edges = np.cumsum([0] + sizes)

    def parts(theta):
        beta1, beta_a, beta_2, beta_h, beta2 = (theta[edges[i]:edges[i + 1]] for i in range(5))
        level20 = ybar + float(v_level20 @ beta1)
        r1, ra = float(v_r1 @ beta1), float(v_ra @ beta_a)
        r2, rh = float(v_r2 @ beta_2), float(v_rh @ beta_h)
        t0 = REFERENCE + level20
        out = fixed_hour_parts(g(beta2, target + level20, t0), g(beta2, target + level20 + ra, t0),
                               g(beta2, target + level20 + r1, t0), h(beta2, vbar + r2, vbar), rh)
        out.update({"heat_avoided_change_c": r1, "heat_avoided_change_fixed_hour_c": ra,
                    "heat_avoided_change_behavioural_c": r1 - ra,
                    "behavioural_share_of_heat_avoided_change": (r1 - ra) / r1 if abs(r1) > 1e-12 else np.nan})
        return out

    theta = np.concatenate([b1.beta, a1_fit.beta, b2.beta, h1.beta, h2.beta])
    vcov = np.zeros((len(theta), len(theta)))
    vcov[:edges[2], :edges[2]] = joint_ba
    for i, fit_result in ((2, b2), (3, h1), (4, h2)):
        vcov[edges[i]:edges[i + 1], edges[i]:edges[i + 1]] = fit_result.vcov
    # Only exposure, level and speed coefficients enter the decomposition; the gradient is zero elsewhere.
    active = sorted(set(np.flatnonzero(np.concatenate([np.abs(v_level20) + np.abs(v_r1), v_ra, v_r2, v_rh, np.zeros(sizes[4])]))) |
                    {edges[4] + i for i in t_index + speed_index})
    base = parts(theta)
    grads = {key: np.zeros(len(theta)) for key in base}
    for i in active:
        step = 1e-6 * max(1.0, abs(theta[i]))
        up, down = theta.copy(), theta.copy()
        up[i] += step
        down[i] -= step
        hi, lo = parts(up), parts(down)
        for key in base:
            grads[key][i] = (hi[key] - lo[key]) / (2 * step)
    crit = stats.norm.ppf(0.975)
    out = {"target_c": float(target), "reference_c": REFERENCE}
    for key, value in base.items():
        se = float(np.sqrt(max(float(grads[key] @ vcov @ grads[key]), 0.0)))
        out[key] = {"estimate": float(value), "se": se, "ci_low": float(value) - crit * se, "ci_high": float(value) + crit * se}
    return out


# ---------------------------------------------------------------- descriptive diurnal range

def diurnal_range(main):
    rows = {}
    span = main.day_max_c - main.day_min_c
    for target in (REFERENCE,) + TARGETS:
        near = (main.day_max_c - target).abs().le(WINDOW_C)
        runners = int(main.loc[near, "user_hash"].nunique())
        if runners < cm.MIN_PUBLIC_RUNNERS:
            rows[f"{target:g}"] = {"runners": cm.public_count(runners), "status": "SUPPRESSED"}
            continue
        rows[f"{target:g}"] = {"runners": cm.public_count(runners), "mean_range_c": round(float(span[near].mean()), 2),
                               "median_range_c": round(float(span[near].median()), 2)}
    return {"window_c": WINDOW_C, "weighting": "sessions", "by_daily_maximum": rows}


# ---------------------------------------------------------------- main

def main():
    config = cm.read_config()
    if cm.digest(cm.CONFIG) != (cm.BASE / "spec/config.sha256").read_text().strip():
        raise RuntimeError("Locked configuration checksum mismatch")
    fits = pickle.load(open(cm.BASE / "private/fits.pkl", "rb"))
    samples = rb.load_samples()
    specs = rb.registry()
    spec = {s["id"]: s for s in specs}
    hours, reference_hour = hour_indicators(samples["main"])
    main = pd.concat([samples["main"].reset_index(drop=True), hours], axis=1)
    samples["main"] = main
    a1 = a1_spec(spec["b1_heat_avoided"], hours.columns)
    (b1_refit, a1_fit), joint, groups = joint_fit(main, [spec["b1_heat_avoided"], a1], config)
    if not (b1_refit.names == fits["b1_heat_avoided"].names and np.allclose(b1_refit.beta, fits["b1_heat_avoided"].beta, atol=1e-9)
            and np.allclose(b1_refit.vcov, fits["b1_heat_avoided"].vcov, atol=1e-12)):
        raise RuntimeError("The registered heat-avoided fit was not reproduced")
    n1 = len(b1_refit.beta)
    if not (np.allclose(joint[:n1, :n1], b1_refit.vcov, atol=1e-12) and np.allclose(joint[n1:, n1:], a1_fit.vcov, atol=1e-12)):
        raise RuntimeError("Joint covariance blocks do not match the one-way fits")
    df = groups - 1

    estimands = []
    for target in TARGETS:
        v1 = eb.contrast_vector(b1_refit, spec["b1_heat_avoided"], config, target, REFERENCE)
        va = eb.contrast_vector(a1_fit, a1, config, target, REFERENCE)
        zeros1, zerosa = np.zeros_like(v1), np.zeros_like(va)
        for label, vectors in (("R_registered", (v1, zerosa)), ("R_fixed_hour", (zeros1, va)), ("R_behavioural", (v1, -va))):
            estimands.append({"quantity": label, "target_c": float(target), "reference_c": REFERENCE,
                              **contrast_from([b1_refit.beta, a1_fit.beta], vectors, joint, df)})
    decomposition = {f"{t:g}": decomposition_a1(fits, a1_fit, specs, a1, samples, config, joint, t) for t in TARGETS}

    lo, hi = config["plot_envelope"]
    grid = np.arange(np.ceil(lo / rb.GRID_STEP) * rb.GRID_STEP, hi + 1e-9, rb.GRID_STEP)
    curve_rows = []
    keys = ("rise_without_behavioural_change", "rise_at_unchanged_clock_hour", "rise_with_observed_timing",
            "predicted_rise_timing_and_speed", "net_heart_rate_change", "heat_avoided_change_c",
            "heat_avoided_change_fixed_hour_c", "heat_avoided_change_behavioural_c")
    for d in grid:
        if abs(d - REFERENCE) < 1e-9:
            continue
        out = decomposition_a1(fits, a1_fit, specs, a1, samples, config, joint, float(d))
        for key in keys:
            curve_rows.append({"exposure_c": float(d), "quantity": key, **{k: round(v, 4) for k, v in out[key].items()}})
    secondary = pd.concat([rb.curve_rows(fits[m], spec[m], config) for m in ("s_start_minutes", "s_day_percentile")], ignore_index=True)

    totals = json.loads((cm.BASE / "outputs/totals.json").read_text(encoding="utf-8"))
    d = a1_fit.diagnostics
    result = {
        "addendum": "A1 (spec/addendum_A1.md), approved by the author on 2026-10-02 before fitting",
        "sample": "main", "sessions": totals["main"]["sessions"], "runners": totals["main"]["runners"],
        "reference_start_hour_local": reference_hour, "rank": d["rank"], "full_rank": d["full_rank_after_absorption"],
        "inference": "joint runner-clustered CR1 covariance of the registered and fixed-hour heat-avoided fits; t(G-1)",
        "diurnal_range": diurnal_range(main),
        "estimands": [{k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()} for row in estimands],
        "decomposition": {t: {k: ({kk: round(vv, 4) for kk, vv in v.items()} if isinstance(v, dict) else v) for k, v in out.items()}
                          for t, out in decomposition.items()},
        "note": ("Accounting decomposition (not causal mediation). The fixed-hour contrast conditions on the start hour, which runners "
                 "choose after seeing the weather; it describes the diurnal structure at the hours used. Registered estimands unchanged."),
    }
    cm.write_private("a1_fits.pkl", {"b1_refit": b1_refit, "a1": a1_fit, "joint_vcov": joint})
    cm.write_public("outputs/a1_diurnal.json", result)
    cm.write_public("outputs/a1_curves.csv", pd.DataFrame(curve_rows).to_csv(index=False, lineterminator="\n"))
    cm.write_public("outputs/a1_secondary_curves.csv", secondary.round(4).to_csv(index=False, lineterminator="\n"))
    for row in estimands:
        print(row["quantity"], row["target_c"], round(row["estimate"], 3), (round(row["ci_low"], 3), round(row["ci_high"], 3)))
    for t, out in decomposition.items():
        print("target", t, {k: round(v["estimate"], 3) for k, v in out.items() if isinstance(v, dict)})
    print("diurnal range", result["diurnal_range"])


if __name__ == "__main__":
    main()
