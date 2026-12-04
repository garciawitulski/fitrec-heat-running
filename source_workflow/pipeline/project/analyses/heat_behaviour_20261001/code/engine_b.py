"""Estimation for the behavioural-adaptation analysis.

Runner fixed effects, a restricted cubic spline of the day's maximum temperature centred at 20 C,
calendar and day-of-week controls, CR1 clustering by runner (one-way, as in the validated engine)
or two-way by runner and calendar date (Cameron, Gelbach and Miller), linear contrasts at fixed
targets and joint Wald tests. The spline basis, the within transformation, the estimability audit
and the contrast/test functions are those of the validated single-cohort engine.
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm  # noqa: E402,F401  (puts the validated engine on sys.path)
import engine as en  # noqa: E402

CENTER = 20.0
SCALE = 10.0
FORMS = ("rcs3", "rcs4", "hinge", "linear")


# ---------------------------------------------------------------- design

def exposure_basis(values, form, config, prefix="D", knots_key=None):
    """Basis of the exposure, centred at 20 C and scaled so that 30 C maps to 1.

    `knots_key` selects another locked knot set of the same form, such as the session-temperature
    knots of the earlier physiological model."""
    x = (en._finite(values, "exposure").reshape(-1) - CENTER) / SCALE
    if form == "hinge":
        basis = np.maximum(x, 0)[:, None]
    elif form == "linear":
        basis = x[:, None]
    elif form in ("rcs3", "rcs4"):
        knots = (np.asarray(config["knots"][knots_key or form], float) - CENTER) / SCALE
        if len(knots) != (3 if form == "rcs3" else 4):
            raise ValueError(f"{form} requires {3 if form == 'rcs3' else 4} knots")
        basis = en.restricted_cubic_basis(x, knots, center=0)
    else:
        raise ValueError(f"Unknown exposure form: {form}")
    return pd.DataFrame(basis, columns=[f"{prefix}{i + 1}" for i in range(basis.shape[1])])


def dow_controls(sample):
    weekday = en._finite(sample.local_weekday, "local weekday").astype(int)
    return pd.DataFrame({f"dow_{k}": (weekday == k).astype(float) for k in range(1, 7)})


def control_matrix(sample, spec, config):
    parts = []
    temporal = spec.get("temporal", "fourier")
    if temporal == "fourier":
        parts.append(en.temporal_controls(sample, config))
    elif temporal != "none":
        raise ValueError(f"Unknown temporal control set: {temporal}")
    if spec.get("dow", True):
        parts.append(dow_controls(sample))
    for extra in spec.get("extra_controls", ()):
        if extra == "speed_rcs":
            parts.append(pd.DataFrame(en.restricted_cubic_basis(sample.speed_lag60, np.asarray(config["speed_knots"], float)),
                                      columns=["speed_rcs1", "speed_rcs2"]))
        else:
            parts.append(pd.DataFrame({extra: en._finite(sample[extra], extra)}))
    return pd.concat(parts, axis=1) if parts else pd.DataFrame(index=range(len(sample)))


def design_matrix(sample, spec, config):
    exposure = exposure_basis(sample[spec["exposure"]], spec["form"], config, knots_key=spec.get("knots_key"))
    parts = [exposure]
    if spec.get("modifier") == "weekend":
        w = sample.weekend.astype(float).to_numpy()
        parts.append(pd.DataFrame({"weekend": w}))
        parts.append(exposure.mul(w, axis=0).add_prefix("weekend:"))
    parts.append(control_matrix(sample, spec, config))
    design = pd.concat(parts, axis=1)
    if design.columns.duplicated().any():
        raise ValueError("Duplicate design columns")
    return design


# ---------------------------------------------------------------- fitting

def _core(y, design, fixed_effect):
    """Within-transformed OLS with the column-scaled SVD of the validated engine; returns everything the covariance needs."""
    names = list(design.columns)
    xx = en._finite(design, "design")
    yy = en._finite(y, "outcome")
    if len(yy) != len(xx) or len(xx) == 0:
        raise ValueError("Outcome/design length mismatch or empty sample")
    x, fe_code, fe_counts = en.demean(xx, fixed_effect)
    yd, _, _ = en.demean(yy, fixed_effect)
    n, p = x.shape
    norms = np.linalg.norm(x, axis=0)
    absorbed = np.abs(x).sum(axis=0) <= 1e-9
    scale = np.where(absorbed, 1.0, norms)
    z = x / scale
    z[:, absorbed] = 0.0
    u, singular, vt = np.linalg.svd(z, full_matrices=False)
    tolerance = en.RANK_RTOL * singular[0] if len(singular) else en.RANK_RTOL
    rank = int(np.sum(singular > tolerance))
    if rank == 0 or n <= rank:
        raise ValueError("No residual design degrees of freedom or zero design rank")
    vr = vt[:rank].T
    theta = vr @ ((u[:, :rank].T @ yd) / singular[:rank])
    residual = yd - z @ theta
    bread = (vr / singular[:rank] ** 2) @ vr.T
    if p > len(singular):
        _, _, vt_full = np.linalg.svd(z, full_matrices=True)
        nullspace = vt_full[rank:].T
    else:
        nullspace = vt[rank:].T
    return {"names": names, "z": z, "scale": scale, "absorbed": absorbed, "theta": theta, "beta": theta / scale,
            "residual": residual, "bread": bread, "rank": rank, "n": n, "p": p, "nullspace": nullspace,
            "fe_counts": fe_counts, "singular": singular}


def _meat(core, cluster):
    code, levels = pd.factorize(np.asarray(cluster), sort=True)
    if np.any(code < 0):
        raise ValueError("Missing cluster identifier")
    g = len(levels)
    scores = np.zeros((g, core["p"]))
    np.add.at(scores, code, core["z"] * core["residual"][:, None])
    return scores.T @ scores, g


def fit(y, design, fixed_effect, cluster, cluster2=None, spec=None, config=None):
    """One-way CR1 by `cluster`, or two-way (cluster, cluster2) with the intersection correction.

    The two-way estimate V1 + V2 - V12 is made positive semidefinite by clipping negative
    eigenvalues, and the t reference uses min(G1, G2) - 1 degrees of freedom.
    """
    core = _core(y, design, fixed_effect)
    n, rank, p = core["n"], core["rank"], core["p"]
    meat1, g1 = _meat(core, cluster)
    if g1 < 2:
        raise ValueError("Cluster inference requires at least two clusters")
    factor = lambda g: g / (g - 1) * (n - 1) / (n - rank)
    bread = core["bread"]
    clipped = False
    if cluster2 is None:
        vcov_z = factor(g1) * bread @ meat1 @ bread
        df, groups = g1 - 1, {"runners": int(g1)}
    else:
        meat2, g2 = _meat(core, cluster2)
        pair = pd.Series(np.asarray(cluster)).astype(str) + "|" + pd.Series(np.asarray(cluster2)).astype(str)
        meat12, g12 = _meat(core, pair.to_numpy())
        vcov_z = bread @ (factor(g1) * meat1 + factor(g2) * meat2 - factor(g12) * meat12) @ bread
        vcov_z = (vcov_z + vcov_z.T) / 2
        values, vectors = np.linalg.eigh(vcov_z)
        if values.min() < 0:
            clipped = True
            vcov_z = (vectors * np.maximum(values, 0)) @ vectors.T
        df, groups = min(g1, g2) - 1, {"runners": int(g1), "dates": int(g2), "runner_dates": int(g12)}
    scale = core["scale"]
    vcov = vcov_z / scale[:, None] / scale[None, :]
    vcov = (vcov + vcov.T) / 2
    diagnostics = {"sessions": int(n), "runners": int(g1), "clusters": groups, "fixed_effect_groups": int(len(core["fe_counts"])),
                   "parameters_requested": int(p), "rank": int(rank), "nullity": int(p - rank),
                   "full_rank_after_absorption": bool(rank == int((~core["absorbed"]).sum())),
                   "absorbed_terms": [nm for nm, flag in zip(core["names"], core["absorbed"]) if flag],
                   "condition_number_scaled_identified_space": float(core["singular"][0] / core["singular"][rank - 1]),
                   "inference_df": int(df), "critical_t": float(stats.t.ppf(0.975, df)), "two_way": cluster2 is not None,
                   "two_way_eigenvalues_clipped": clipped, "residual_sum_squares": float(core["residual"] @ core["residual"])}
    return en.FitResult(core["names"], core["beta"], vcov, core["nullspace"], scale, diagnostics, spec or {}, config or {})


def outcome_vector(sample, spec):
    y = en._finite(sample[spec["outcome"]], spec["outcome"])
    return y


def fit_spec(sample, spec, config):
    """Fit one registered specification on a sample that already satisfies its row requirements."""
    sample = sample.reset_index(drop=True)
    design = design_matrix(sample, spec, config)
    fe = spec.get("fixed_effect", "runner")
    if fe == "runner":
        groups = sample.user_hash.to_numpy()
    elif fe == "runner_month":
        groups = (sample.user_hash.astype(str) + "|" + sample.year_month_local.astype(str)).to_numpy()
    else:
        raise ValueError(f"Unknown fixed effect: {fe}")
    cluster2 = sample.local_date.astype(str).to_numpy() if spec.get("cluster") == "runner_date" else None
    return fit(outcome_vector(sample, spec), design, groups, sample.user_hash.to_numpy(), cluster2, spec, config)


# ---------------------------------------------------------------- estimands

def contrast_vector(fit_result, spec, config, target, reference=CENTER, weekend=None):
    """Modelled outcome at `target` minus at `reference`; for the weekend modifier, within one stratum or their difference."""
    b1 = exposure_basis([target], spec["form"], config, knots_key=spec.get("knots_key")).iloc[0].to_numpy()
    b0 = exposure_basis([reference], spec["form"], config, knots_key=spec.get("knots_key")).iloc[0].to_numpy()
    diff = dict(zip([f"D{i + 1}" for i in range(len(b1))], b1 - b0))
    v = np.zeros(len(fit_result.names))
    for i, name in enumerate(fit_result.names):
        if name in diff and weekend != "difference":
            v[i] = diff[name]
        elif name.startswith("weekend:") and name[8:] in diff and weekend in (True, "difference"):
            v[i] = diff[name[8:]]
    return v


def estimand_rows(fit_result, spec, config, targets, reference=CENTER):
    rows = []
    strata = [None] if spec.get("modifier") != "weekend" else [False, True, "difference"]
    for target in targets:
        for stratum in strata:
            label = {None: "R", False: "R_weekday", True: "R_weekend", "difference": "R_weekend_minus_weekday"}[stratum]
            v = contrast_vector(fit_result, spec, config, target, reference, stratum)
            rows.append({"model_id": spec["id"], "outcome": spec["outcome"], "contrast": label, "target_c": float(target),
                         "reference_c": float(reference), "log_scale": bool(spec.get("log", False)),
                         "interval_type": "pointwise 95% " + ("runner-date two-way" if spec.get("cluster") == "runner_date" else "runner-cluster CR1") + " t",
                         **en.linear_contrast(fit_result, v)})
    return pd.DataFrame(rows)


def joint_tests(fit_result, spec):
    eye = np.eye(len(fit_result.names))
    names = fit_result.names
    out = []
    nonlinear = [i for i, nm in enumerate(names) if nm.startswith("D") and nm[1:].isdigit() and int(nm[1:]) >= 2]
    out.append(en.joint_test(fit_result, eye[nonlinear], "exposure_nonlinearity") if nonlinear
               else {"test": "exposure_nonlinearity", "status": "NOT_APPLICABLE", "p_value": None})
    interaction = [i for i, nm in enumerate(names) if nm.startswith("weekend:D")]
    out.append(en.joint_test(fit_result, eye[interaction], "weekend_by_exposure_interaction") if interaction
               else {"test": "weekend_by_exposure_interaction", "status": "NOT_APPLICABLE", "p_value": None})
    exposure = [i for i, nm in enumerate(names) if nm.startswith("D") and nm[1:].isdigit()]
    out.append(en.joint_test(fit_result, eye[exposure], "any_exposure_association"))
    return [{"model_id": spec["id"], "outcome": spec["outcome"], **row} for row in out]


# ---------------------------------------------------------------- support

def support(sample, exposure, target, reference=CENTER, halfwidth=2.0):
    """Runners with sessions near the reference, near the target, and both (within runner)."""
    near_ref = set(sample.loc[(sample[exposure] - reference).abs().le(halfwidth), "user_hash"])
    near_target = set(sample.loc[(sample[exposure] - target).abs().le(halfwidth), "user_hash"])
    bridge = near_ref & near_target
    minimum = cm.MIN_PUBLIC_RUNNERS
    return {"target_c": float(target), "reference_runners": cm.public_count(len(near_ref)), "target_runners": cm.public_count(len(near_target)),
            "bridge_runners": cm.public_count(len(bridge)),
            "within_runner_support": bool(len(near_ref) >= minimum and len(near_target) >= minimum and len(bridge) >= minimum),
            "_exact": {"reference": len(near_ref), "target": len(near_target), "bridge": len(bridge)}}


def holm_adjust(p_values):
    return en.holm_adjust(p_values)
