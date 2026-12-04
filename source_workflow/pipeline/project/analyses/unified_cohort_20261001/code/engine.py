"""Unified-cohort estimation engine (2026-10-01). Importing this module performs no fits or IO.

Verbatim copy of the validated PF003 engine (analyses/functional_form_pf003_20260930/
code/estimate.py) with two additive extensions used by the single-cohort analysis:
  * adjustment blocks A4_S4 (speed spline, hemisphere-aligned seasonal cosine and
    fractional calendar year, prior training minutes and fitness proxy) and A4_RM
    (speed spline plus the two training-history covariates, for runner x year-month
    fixed effects, where calendar terms are omitted);
  * a runner x route-family fixed effect ("runner_route", requires family_id).
Every PF003 code path is unchanged; the driver checks that this engine reproduces the
stored PF003 full-precision contrasts before any unified fit.

Original PF003 analysis contract (2026-09-30):
  Estimand: speed-adjusted session mean HR temperature associations and modification
  by recorded prior heat dose; R_d(T), high-minus-low C(T), and level difference L(T).
  Outcome: frozen hr_lag60, bpm, mean over the original session reference segments.
  Exposure: frozen temp_c_10km, C; modifier: original tertile or minutes_ge25.
  Unit/sample: original eligible recorded running sessions, partitions kept separate.
  Weights: one per session. FE: runner, or runner x UTC calendar year-month.
  Trends: A2 calendar year indicators and two annual Fourier pairs, leap-year aware,
  Southern Hemisphere phase shifted by 0.5 annual cycle; no additional trend.
  Clustering: runner, full CR1 covariance; G/(G-1)*(N-1)/(N-K), t(G-1).
  Forms/reference: F0-F4 centered at 20 C; original lowest relative-dose category.
  Missingness: fail on missing required values; driver forms complete-case samples
  and separately reruns the reference on every additional-control sample.
  Variation: demeaned temperature, dose and products, conditional on retained FE;
  interaction coefficients are not automatically purely within-person or causal.

No outcome-dependent model selection or output overwrite is implemented here.
The driver must verify its exposure-only lock before invoking fit_model. All model
objects contain exact sample diagnostics and must be saved only under private/.
Public export is the driver's responsibility. No fixed-effect coefficients or
individual records are exported by the table helpers.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats


RANK_RTOL = 1e-10
ESTIMABILITY_RTOL = 1e-8


def _finite(values, label):
    out = np.asarray(values, dtype=float)
    if not np.isfinite(out).all():
        raise ValueError(f"Non-finite values in required input {label}")
    return out


def restricted_cubic_basis(values, knots, center=None):
    """Natural cubic truncated-power basis: linear plus k-2 nonlinear columns.

    Nonlinear terms are divided by (last-first knot)^2. The function and first
    two derivatives are continuous; the tails beyond outer knots are linear.
    No knot deduplication or adaptive relocation is allowed.
    """
    x = _finite(values, "spline values").reshape(-1)
    k = _finite(knots, "spline knots").reshape(-1)
    if len(k) < 3 or np.any(np.diff(k) <= 0):
        raise ValueError("Restricted cubic spline requires >=3 strictly increasing fixed knots")

    def raw(z):
        cols = [z]
        for knot in k[:-2]:
            h = (np.maximum(z-knot, 0)**3
                 - np.maximum(z-k[-2], 0)**3 * (k[-1]-knot)/(k[-1]-k[-2])
                 + np.maximum(z-k[-1], 0)**3 * (k[-2]-knot)/(k[-1]-k[-2]))
            cols.append(h/(k[-1]-k[0])**2)
        return np.column_stack(cols)

    out = raw(x)
    return out if center is None else out - raw(np.array([float(center)]))


def temperature_basis(values, form, config):
    t = _finite(values, "temperature").reshape(-1)
    x = (t-20.0)/8.0
    if form == "F0":
        basis = np.maximum(x, 0)[:, None]
    elif form == "F1":
        basis = np.column_stack([x, np.maximum(x, 0)])
    elif form == "F2":
        basis = np.column_stack([x, x*x])
    elif form in ("F3", "F4"):
        knots = (np.asarray(config["temperature_knots"][form], float)-20)/8
        expected = 3 if form == "F3" else 4
        if len(knots) != expected:
            raise ValueError(f"{form} requires exactly {expected} knots")
        basis = restricted_cubic_basis(x, knots, center=0)
    else:
        raise ValueError(f"Unknown temperature form: {form}")
    return pd.DataFrame(basis, columns=[f"T{i+1}" for i in range(basis.shape[1])])


def temporal_controls(sample, config):
    stamp = pd.to_datetime(_finite(sample.canonical_start_utc, "canonical_start_utc"), unit="s", utc=True)
    years = np.asarray(stamp.year, dtype=int)
    year_start = pd.to_datetime([f"{v}-01-01" for v in years], utc=True)
    year_end = pd.to_datetime([f"{v+1}-01-01" for v in years], utc=True)
    phase = np.asarray((stamp-year_start)/(year_end-year_start), dtype=float)
    south = _finite(sample.geo_mean_y, "hemisphere latitude") < 0
    phase = (phase + 0.5*south) % 1
    levels = [int(v) for v in config["calendar_year_levels"]]
    if len(set(levels)) != len(levels) or levels != sorted(levels) or not levels:
        raise ValueError("calendar_year_levels must be nonempty unique sorted fixed years")
    if not set(years).issubset(levels):
        raise ValueError("Session year absent from locked calendar year levels")
    out = {f"year_{year}": (years == year).astype(float) for year in levels[1:]}
    for harmonic in (1, 2):
        out[f"season_sin{harmonic}"] = np.sin(2*np.pi*harmonic*phase)
        out[f"season_cos{harmonic}"] = np.cos(2*np.pi*harmonic*phase)
    return pd.DataFrame(out)


def alternative_temporal_controls(sample):
    """Hemisphere-aligned seasonal cosine (peak mid-July in the north) and fractional calendar year."""
    stamp = pd.to_datetime(_finite(sample.canonical_start_utc, "canonical_start_utc"), unit="s", utc=True)
    day = np.asarray(stamp.dayofyear, dtype=float)
    season = np.cos(2*np.pi*(day-196)/365.25)
    season = np.where(_finite(sample.geo_mean_y, "hemisphere latitude") < 0, -season, season)
    return pd.DataFrame({"season_index": season,
                         "calendar_year_fractional": np.asarray(stamp.year, dtype=float)+(day-1)/365.25})


def control_matrix(sample, spec, config):
    adjustment = spec["adjustment"]
    if adjustment not in ("A0", "A1", "A2", "A3", "A4", "A4_A2", "A4_S4", "A4_RM"):
        raise ValueError(f"Unknown adjustment block: {adjustment}")
    speed = _finite(sample.speed_lag60, "speed_lag60")
    if adjustment == "A0":
        controls = pd.DataFrame({"speed_linear": speed})
    else:
        knots = config["speed_knots"]
        if len(knots) != 3:
            raise ValueError("The speed spline requires exactly three locked knots")
        sb = restricted_cubic_basis(speed, knots, center=knots[1])
        controls = pd.DataFrame(sb, columns=[f"speed_rcs{i+1}" for i in range(sb.shape[1])])
    if adjustment == "A4_S4":
        controls = pd.concat([controls, alternative_temporal_controls(sample)], axis=1)
    elif adjustment not in ("A0", "A1", "A4_RM") and spec.get("fixed_effect", "runner") != "runner_month":
        controls = pd.concat([controls, temporal_controls(sample, config)], axis=1)
    if adjustment in ("A3", "A4"):
        weather = config.get("weather_columns", [])
        if not weather:
            raise ValueError("Locked complete meteorological block is unavailable")
        for column in weather:
            controls[column] = _finite(sample[column], column)
    if adjustment in ("A4", "A4_A2", "A4_S4", "A4_RM"):
        for column in ("prior_recorded_minutes", "fitness_speed_kmh_28d"):
            controls[column] = _finite(sample[column], column)
    return controls


def _dose_matrix(sample, kind):
    if kind == "categorical":
        dose = _finite(sample.tertile, "tertile")
        if not np.isin(dose, [1, 2, 3]).all():
            raise ValueError("Original dose categories must be 1, 2, 3")
        return pd.DataFrame({"dose_middle": (dose == 2).astype(float), "dose_high": (dose == 3).astype(float)})
    if kind == "continuous":
        dose = _finite(sample.minutes_ge25, "minutes_ge25")
        if np.any(dose < 0):
            raise ValueError("Negative prior dose")
        return pd.DataFrame({"dose_positive": (dose > 0).astype(float), "dose_log1p_hours": np.log1p(dose/60)})
    raise ValueError(f"Unknown dose parameterization: {kind}")


def design_matrix(sample, spec, config):
    """Complete hierarchical design; never selects terms by p or observed signs."""
    basis = temperature_basis(sample.temp_c_10km, spec["form"], config)
    dose = _dose_matrix(sample, spec.get("dose", "categorical"))
    controls = control_matrix(sample, spec, config)
    parts = [basis, dose]
    interactions = {f"{t}:{d}": basis[t].to_numpy()*dose[d].to_numpy() for t in basis for d in dose}
    parts += [pd.DataFrame(interactions), controls]
    if spec.get("interaction_controls", False):
        extra = {f"{t}:{c}": basis[t].to_numpy()*controls[c].to_numpy() for t in basis for c in controls}
        extra.update({f"{d}:{c}": dose[d].to_numpy()*controls[c].to_numpy() for d in dose for c in controls})
        parts.append(pd.DataFrame(extra))
    out = pd.concat(parts, axis=1)
    if out.columns.duplicated().any():
        raise ValueError("Duplicate model design column")
    _finite(out, "complete model design")
    return out


def demean(values, groups):
    values = np.asarray(values, dtype=float)
    is_vector = values.ndim == 1
    values = values[:, None] if is_vector else values
    code, levels = pd.factorize(np.asarray(groups), sort=True)
    if np.any(code < 0):
        raise ValueError("Missing fixed-effect identifier")
    counts = np.bincount(code)
    sums = np.zeros((len(levels), values.shape[1]))
    np.add.at(sums, code, values)
    out = values - (sums/counts[:, None])[code]
    return (out[:, 0] if is_vector else out), code, counts


@dataclass
class FitResult:
    names: list[str]
    beta: np.ndarray
    vcov: np.ndarray
    nullspace_scaled: np.ndarray
    column_scale: np.ndarray
    diagnostics: dict[str, Any]
    spec: dict[str, Any] = field(default_factory=dict)
    config: dict[str, Any] = field(default_factory=dict)
    control_means: dict[str, float] = field(default_factory=dict)

    def is_estimable(self, contrast):
        contrast = np.atleast_2d(np.asarray(contrast, float))
        scaled = contrast/self.column_scale[None, :]
        residual = np.linalg.norm(scaled @ self.nullspace_scaled, axis=1)
        norm = np.linalg.norm(scaled, axis=1)
        return bool(np.all(residual <= ESTIMABILITY_RTOL*np.maximum(norm, 1e-14)))


def fit_within(y, design, fixed_effect, cluster):
    """OLS with absorbed FE, numerical row-space audit and CR1 runner covariance.

    Column-scaled SVD stabilizes multi-basis interactions. No scientific columns
    are discarded. K is the numerical rank of the demeaned design (equals the
    original count of retained regressors when full rank). Singular systems retain
    all terms and allow only contrasts that lie in the estimable row space.
    """
    names = list(design.columns)
    xx = _finite(design, "design")
    yy = _finite(y, "outcome")
    if len(yy) != len(xx) or len(xx) == 0:
        raise ValueError("Outcome/design length mismatch or empty sample")
    x, fe_code, fe_counts = demean(xx, fixed_effect)
    yd, _, _ = demean(yy, fixed_effect)
    cluster_code, cluster_levels = pd.factorize(np.asarray(cluster), sort=True)
    if np.any(cluster_code < 0):
        raise ValueError("Missing cluster identifier")
    n, p = x.shape
    g = len(cluster_levels)
    if g < 2:
        raise ValueError("Cluster inference requires at least two runners")
    norms = np.linalg.norm(x, axis=0)
    absorbed = np.abs(x).sum(axis=0) <= 1e-9
    scale = np.where(absorbed, 1.0, norms)
    z = x/scale
    z[:, absorbed] = 0.0
    u, singular, vt = np.linalg.svd(z, full_matrices=False)
    tolerance = RANK_RTOL*singular[0] if len(singular) else RANK_RTOL
    rank = int(np.sum(singular > tolerance))
    if rank == 0 or n <= rank:
        raise ValueError("No residual design degrees of freedom or zero design rank")
    vr = vt[:rank].T
    theta = vr @ ((u[:, :rank].T @ yd)/singular[:rank])
    beta = theta/scale
    residual = yd-z @ theta
    bread_z = (vr/singular[:rank]**2) @ vr.T
    scores = np.zeros((g, p))
    np.add.at(scores, cluster_code, z*residual[:, None])
    cr1 = g/(g-1)*(n-1)/(n-rank)
    vcov_z = cr1*bread_z @ (scores.T @ scores) @ bread_z
    vcov = vcov_z/scale[:, None]/scale[None, :]
    vcov = (vcov+vcov.T)/2
    # n >= p for every bounded real specification; the full nullspace also covers
    # synthetic underdetermined designs without silently losing p-n directions.
    if p > len(singular):
        _, _, vt_full = np.linalg.svd(z, full_matrices=True)
        nullspace = vt_full[rank:].T
    else:
        nullspace = vt[rank:].T
    informative = np.any(np.abs(x) > 1e-10, axis=1)
    diagnostics = {
        "sessions": int(n), "runners": int(g), "fixed_effect_groups": int(len(fe_counts)),
        "parameters_requested": int(p), "parameters_nonabsorbed": int((~absorbed).sum()),
        "rank": rank, "nullity": p-rank, "rank_relative_tolerance": RANK_RTOL,
        "full_rank_after_absorption": bool(rank == (~absorbed).sum()),
        "absorbed_terms": [name for name, flag in zip(names, absorbed) if flag],
        "singular_values_scaled": singular.tolist(),
        "condition_number_scaled_identified_space": float(singular[0]/singular[rank-1]),
        "singleton_sessions": int(np.sum(fe_counts == 1)),
        "nonsingleton_sessions": int(np.sum(fe_counts[fe_counts >= 2])),
        "nonsingleton_groups": int(np.sum(fe_counts >= 2)),
        "sessions_with_any_demeaned_design_variation": int(informative.sum()),
        "groups_with_any_demeaned_design_variation": int(len(np.unique(fe_code[informative]))),
        "runners_with_any_demeaned_design_variation": int(len(np.unique(cluster_code[informative]))),
        "cr1_factor": float(cr1), "cr1_K": rank, "inference_df": int(g-1),
        "critical_t": float(stats.t.ppf(0.975, g-1)),
        "residual_sum_squares": float(residual @ residual),
    }
    return FitResult(names, beta, vcov, nullspace, scale, diagnostics)


def fit_model(sample, spec, config):
    sample = sample.reset_index(drop=True)
    if sample.user_hash.isna().any():
        raise ValueError("Missing runner identifier")
    if spec.get("fixed_effect", "runner") not in ("runner", "runner_month", "runner_route"):
        raise ValueError("Unknown fixed-effect specification")
    design = design_matrix(sample, spec, config)
    if spec.get("fixed_effect", "runner") == "runner_month":
        stamp = pd.to_datetime(sample.canonical_start_utc, unit="s", utc=True)
        fe = sample.user_hash.astype(str) + "|" + stamp.dt.strftime("%Y-%m")
    elif spec.get("fixed_effect", "runner") == "runner_route":
        if sample.family_id.isna().any():
            raise ValueError("Missing route family for the runner x route fixed effect")
        fe = sample.user_hash.astype(str) + "|" + sample.family_id.astype(str)
    else:
        fe = sample.user_hash
    fit = fit_within(sample.hr_lag60, design, fe, sample.user_hash)
    fit.spec = dict(spec)
    fit.config = dict(config)
    fit.control_means = control_matrix(sample, spec, config).mean().to_dict()
    td, fe_code, _ = demean(sample.temp_c_10km, fe)
    thermal = np.abs(td) > 1e-10
    cluster_code, _ = pd.factorize(sample.user_hash, sort=True)
    dose = _dose_matrix(sample, spec.get("dose", "categorical"))
    dd, _, _ = demean(dose, fe)
    dose_variation = np.any(np.abs(dd) > 1e-10, axis=1)
    thermal_groups = np.unique(fe_code[thermal])
    dose_groups = np.unique(fe_code[dose_variation])
    both_groups = np.intersect1d(thermal_groups, dose_groups)
    in_both = np.isin(fe_code, both_groups)
    in_thermal = np.isin(fe_code, thermal_groups)
    # Partial out every other retained design column from the full T x dose
    # block. This is an exposure/covariate-only rank diagnostic, not a refit or
    # proof that a particular standardized contrast has adequate local support.
    xd, _, _ = demean(design.to_numpy(float), fe)
    z = xd/fit.column_scale
    absorbed_ix = [fit.names.index(name) for name in fit.diagnostics["absorbed_terms"]]
    z[:, absorbed_ix] = 0.0
    block = np.array([i for i, name in enumerate(fit.names)
                      if name.startswith("T") and len(name.split(":")) == 2
                      and name.split(":")[1].startswith("dose_")], dtype=int)
    remainder = np.array([i for i in range(len(fit.names)) if i not in block], dtype=int)
    u0, s0, _ = np.linalg.svd(z[:, remainder], full_matrices=False)
    tolerance = RANK_RTOL*fit.diagnostics["singular_values_scaled"][0]
    rank0 = int(np.sum(s0 > tolerance))
    residual_block = z[:, block]-u0[:, :rank0] @ (u0[:, :rank0].T @ z[:, block])
    block_singular = np.linalg.svd(residual_block, compute_uv=False)
    fit.diagnostics.update({
        "sessions_with_temperature_variation_in_FE": int(thermal.sum()),
        "groups_with_temperature_variation": int(len(np.unique(fe_code[thermal]))),
        "runners_with_temperature_variation_in_FE": int(len(np.unique(cluster_code[thermal]))),
        "groups_with_dose_variation": int(len(np.unique(fe_code[dose_variation]))),
        "groups_with_both_temperature_and_dose_variation": int(len(both_groups)),
        "sessions_in_groups_with_both_temperature_and_dose_variation": int(in_both.sum()),
        "runners_in_groups_with_both_temperature_and_dose_variation": int(len(np.unique(cluster_code[in_both]))),
        "sessions_in_groups_with_temperature_variation": int(in_thermal.sum()),
        "thermal_by_dose_terms_requested": int(len(block)),
        "thermal_by_dose_rank_conditional_on_other_design": int(np.sum(block_singular > tolerance)),
        "thermal_by_dose_residual_singular_values_scaled": block_singular.tolist(),
        "variation_diagnostic_note": "Counts describe design variation, not independent identification or adequate support for each contrast; contrast-specific row-space checks are separate.",
    })
    return fit


def prediction_vector(fit, temperature, dose):
    """Mean design at one T/dose, standardizing to the same full fitted sample.

    FE are omitted only because every subsequent contrast compares the same
    runner to itself. This function must not be used to report absolute mean HR.
    """
    t = temperature_basis([temperature], fit.spec["form"], fit.config).iloc[0].to_dict()
    if fit.spec.get("dose", "categorical") == "categorical":
        if dose not in (1, 2, 3):
            raise ValueError("Prediction dose category must be 1, 2 or 3")
        d = {"dose_middle": float(dose == 2), "dose_high": float(dose == 3)}
    else:
        if dose < 0:
            raise ValueError("Prediction dose must be nonnegative minutes")
        d = {"dose_positive": float(dose > 0), "dose_log1p_hours": float(np.log1p(dose/60))}
    c = fit.control_means
    row = {**t, **d, **c}
    row.update({f"{tn}:{dn}": tv*dv for tn, tv in t.items() for dn, dv in d.items()})
    if fit.spec.get("interaction_controls", False):
        row.update({f"{tn}:{cn}": tv*cv for tn, tv in t.items() for cn, cv in c.items()})
        row.update({f"{dn}:{cn}": dv*cv for dn, dv in d.items() for cn, cv in c.items()})
    if set(row) != set(fit.names):
        raise RuntimeError("Prediction/fitted design mismatch")
    return np.array([row[name] for name in fit.names])


def linear_contrast(fit, vector):
    v = np.asarray(vector, float)
    if v.shape != (len(fit.names),):
        raise ValueError("Invalid contrast shape")
    if not fit.is_estimable(v):
        return {"estimable": False, "status": "NOT_ESTIMABLE_IN_WITHIN_DESIGN", "estimate": None,
                "se": None, "ci_low": None, "ci_high": None, "p_value": None}
    estimate = float(v @ fit.beta)
    variance = float(v @ fit.vcov @ v)
    if variance < -1e-8:
        raise ArithmeticError("Negative contrast variance")
    se = float(np.sqrt(max(0, variance)))
    crit = fit.diagnostics["critical_t"]
    p = float(2*stats.t.sf(abs(estimate/se), fit.diagnostics["inference_df"])) if se > 1e-14 else None
    return {"estimable": True, "status": "ESTIMABLE", "estimate": estimate, "se": se,
            "ci_low": estimate-crit*se, "ci_high": estimate+crit*se, "p_value": p}


def contrast_table(fit, sample=None, temperatures=(25.0, 28.0), dose_values=None):
    """Return pointwise contrasts; sample argument retained for explicit API use.

    The fitted complete-case empirical covariate distribution is already stored
    in fit.control_means; passing another distribution is intentionally unsupported.
    """
    if sample is not None and len(sample) != fit.diagnostics["sessions"]:
        raise ValueError("Contrast sample differs from fitted standardization sample")
    categorical = fit.spec.get("dose", "categorical") == "categorical"
    doses = {"low": 1, "middle": 2, "high": 3} if categorical else {
        "zero": 0.0, **(dose_values or fit.config["dose_values"])}
    base_name = "low" if categorical else "zero"
    rows = []
    ref = {name: prediction_vector(fit, 20, value) for name, value in doses.items()}
    for temperature in temperatures:
        m = {name: prediction_vector(fit, temperature, value) for name, value in doses.items()}
        r = {name: m[name]-ref[name] for name in doses}
        contrasts = {f"R_{name}": vector for name, vector in r.items()}
        comparison = ["high"] if categorical else [name for name in doses if name != base_name]
        for name in comparison:
            suffix = "" if categorical else f"_{name}"
            contrasts[f"C{suffix}"] = r[name]-r[base_name]
            contrasts[f"L{suffix}"] = m[name]-m[base_name]
        for name, vector in contrasts.items():
            rows.append({"model_id": fit.spec.get("id", ""), "temperature_c": float(temperature),
                         "contrast": name, "reference_temperature_c": 20.0,
                         "interval_type": "pointwise 95% runner-cluster CR1 t",
                         **linear_contrast(fit, vector)})
    return pd.DataFrame(rows)


def coefficient_table(fit):
    eye = np.eye(len(fit.names))
    return pd.DataFrame([{"model_id": fit.spec.get("id", ""), "term": name,
                          **linear_contrast(fit, eye[i])} for i, name in enumerate(fit.names)])


def joint_test(fit, restrictions, label):
    r = np.atleast_2d(np.asarray(restrictions, float))
    if r.shape[1] != len(fit.names):
        raise ValueError("Joint-test matrix has wrong width")
    out = {"test": label, "restrictions_requested": int(len(r)), "denominator_df": fit.diagnostics["inference_df"]}
    if not fit.is_estimable(r):
        return {**out, "status": "NOT_ESTIMABLE_IN_WITHIN_DESIGN", "p_value": None}
    cov = r @ fit.vcov @ r.T
    q = int(np.linalg.matrix_rank(cov, tol=max(np.linalg.norm(cov, 2), 1e-300)*RANK_RTOL))
    if q != len(r):
        return {**out, "status": "SINGULAR_CLUSTER_COVARIANCE_FOR_JOINT_NULL", "numerator_df": q, "p_value": None}
    effect = r @ fit.beta
    wald = float(effect @ np.linalg.solve(cov, effect))
    statistic = max(wald, 0)/q
    return {**out, "status": "ESTIMABLE", "numerator_df": q, "F_statistic": statistic,
            "p_value": float(stats.f.sf(statistic, q, fit.diagnostics["inference_df"]))}


def joint_tests(fit):
    eye = np.eye(len(fit.names))
    names = fit.names
    temp = [n for n in names if n.startswith("T") and ":" not in n]
    nonlinear = set(temp[1:]) if fit.spec["form"] != "F0" else set()
    interaction = [i for i, n in enumerate(names) if len(n.split(":")) == 2 and n.split(":")[0] in temp and n.split(":")[1].startswith("dose_")]
    high = [i for i, n in enumerate(names) if n.endswith(":dose_high") and n.split(":")[0] in temp]
    nonlinear_ix = [i for i, n in enumerate(names) if n.split(":")[0] in nonlinear]
    out = []
    for label, ix in [("complete_temperature_by_dose_interaction", interaction), ("high_minus_low_curve_global", high), ("temperature_nonlinearity_all_dose_and_control_terms", nonlinear_ix)]:
        if not ix:
            out.append({"test": label, "status": "NOT_APPLICABLE", "p_value": None})
        else:
            out.append(joint_test(fit, eye[ix], label))
    return out


def model_specs(config):
    """The bounded registry, including an unavailable A3 attempt when applicable."""
    base = {"fixed_effect": "runner", "dose": "categorical", "interaction_controls": False}
    out = [{**base, "id": "F0_A0", "form": "F0", "adjustment": "A0"},
           {**base, "id": "F0_A1", "form": "F0", "adjustment": "A1"}]
    out += [{**base, "id": f"{form}_A2", "form": form, "adjustment": "A2"} for form in ("F0", "F1", "F2", "F3", "F4")]
    out.append({**base, "id": "F3_A3", "form": "F3", "adjustment": "A3"})
    adjustment = "A4" if config.get("weather_columns") else "A4_A2"
    out.append({**base, "id": f"F3_{adjustment}", "form": "F3", "adjustment": adjustment})
    out.append({**base, "id": "F3_A2_I", "form": "F3", "adjustment": "A2", "interaction_controls": True})
    out.append({**base, "id": "F3_runner_month", "form": "F3", "adjustment": "A1", "fixed_effect": "runner_month"})
    out.append({**base, "id": "F3_A2_continuous", "form": "F3", "adjustment": "A2", "dose": "continuous"})
    return out


def reproduce_original(sample):
    """Invoke the original pure fitter without its mutating main() workflow."""
    import stage1d_estimation as original
    frame = original.add_regressors(sample.copy(), "temp_c_10km", "tertile")
    frame["speed"] = frame.speed_lag60
    return original.fit_fe(frame, "hr_lag60", original.REGRESSORS+["speed"], frame.user_hash, frame.user_hash)


def holm_adjust(p_values):
    """Holm stepdown with missing attempts conservatively retained as p=1 slots."""
    p = np.asarray([1.0 if v is None or not np.isfinite(v) else float(v) for v in p_values])
    if np.any((p < 0) | (p > 1)):
        raise ValueError("P values must be between zero and one")
    order = np.argsort(p, kind="stable")
    adjusted_sorted = np.minimum(1, np.maximum.accumulate((len(p)-np.arange(len(p)))*p[order]))
    adjusted = np.empty(len(p))
    adjusted[order] = adjusted_sorted
    return [None if v is None or not np.isfinite(v) else float(adjusted[i]) for i, v in enumerate(p_values)]


if __name__ == "__main__":
    raise SystemExit("Import this module through the locked PF003 driver; no standalone real-data fit is authorized here.")
