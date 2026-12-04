"""Thermal support and outcome-blind precision simulation for Stage 1C full linkage.

Only exposure distributions are used: current temperature, recorded prior heat dose,
runner, runner-route and calendar structure. Heart rate is never read; the simulated
outcome is pure noise plus a hypothetical attenuation, so no observed effect enters.
Definitions: config/stage1c_full_linkage.json and config/stage1c_full_linkage_operational.json.
"""
from __future__ import annotations

import sys
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
from scipy import sparse, stats

BINS = (20.0, 25.0, 28.0)
BIN_LABELS = ("<20 C", "20-<25 C", "25-<28 C", ">=28 C")
TERTILE_LABELS = {1: "low", 2: "middle", 3: "high"}
KNOT_C, SPAN_C = 20.0, 8.0


def temperature_bin(values):
    values = np.asarray(values, float)
    out = np.full(len(values), None, dtype=object)
    finite = np.isfinite(values)
    out[finite] = np.array(BIN_LABELS, dtype=object)[np.digitize(values[finite], BINS)]
    return out


def heat_regressor(temperature):
    """g(T) = max(T - 20, 0) / 8: its coefficient is the 20->28 C penalty in bpm."""
    return np.clip(np.asarray(temperature, float) - KNOT_C, 0, None) / SPAN_C


def design(frame):
    """Slope regressors (g, middle, high, g x middle, g x high); target is the last column."""
    g = heat_regressor(frame.current_temp_c)
    middle = frame.tertile.eq(2).to_numpy(float)
    high = frame.tertile.eq(3).to_numpy(float)
    return np.column_stack([g, middle, high, g * middle, g * high])


def indicator(codes):
    codes = pd.factorize(pd.Series(codes), sort=False)[0]
    return sparse.csr_matrix((np.ones(len(codes)), (np.arange(len(codes)), codes)), shape=(len(codes), codes.max() + 1))


def demean(matrix, groups):
    """Within transformation by the fixed-effect indicator (sparse)."""
    counts = np.asarray(groups.sum(axis=0)).ravel()
    means = (groups.T @ matrix) / counts[:, None]
    return matrix - groups @ means


def influence(frame, fixed_effect):
    """Within-transformed design, target influence vector a (beta_target = a'y) and identification flag."""
    groups = indicator(fixed_effect)
    x = demean(design(frame), groups)
    keep = np.abs(x).sum(axis=0) > 1e-9
    if not keep[-1]:
        return x, None, groups
    xk = x[:, keep]
    gram = xk.T @ xk
    if np.linalg.matrix_rank(gram) < xk.shape[1]:
        return x, None, groups
    a = np.linalg.solve(gram, xk.T)[-1]
    return xk, a, groups


def effective_contributors(frame, a):
    """Runners with non-zero influence, Kish effective number of runners and top-10 influence share."""
    if a is None:
        return {"runners_with_influence": 0, "kish_effective_runners": 0.0, "top10_influence_share": None}
    weight = pd.Series(a ** 2).groupby(frame.user_hash.to_numpy()).sum()
    share = weight / weight.sum()
    nonzero = share[share > 1e-12]
    return {"runners_with_influence": int(len(nonzero)), "kish_effective_runners": float(1 / (nonzero ** 2).sum()),
            "top10_influence_share": float(nonzero.sort_values(ascending=False).head(10).sum())}


def simulate(frame, fixed_effect, iccs, sds, attenuations, replicates=1000, seed=20260928, chunk=100, alpha=0.05):
    """Power, median CI half-width and bias for every (attenuation, ICC, SD) cell.

    Standardized noise z = sqrt(icc) u[runner x quarter] + sqrt(1 - icc) e. The estimator is linear, so for
    residual SD s and true attenuation delta: estimate = delta + s * a'z and SE = s * SE(z) exactly.
    """
    frame = frame.reset_index(drop=True)
    x, a, groups = influence(frame, fixed_effect)
    n, k = x.shape
    clusters = indicator(frame.user_hash)
    g = clusters.shape[1]
    shock = indicator(frame.user_hash.astype(str) + "|" + frame.quarter.astype(str))
    if a is None or g < 2 or n <= k:
        return {"identified": False, "sessions": n, "runners": g}, []
    crit = float(stats.t.ppf(1 - alpha / 2, g - 1))
    scale = g / (g - 1) * (n - 1) / (n - k)
    gram_inv_xt = np.linalg.solve(x.T @ x, x.T)
    rng = np.random.default_rng(seed)
    rows = []
    for icc in iccs:
        estimates, errors = [], []
        for start in range(0, replicates, chunk):
            m = min(chunk, replicates - start)
            z = np.sqrt(icc) * (shock @ rng.standard_normal((shock.shape[1], m))) + np.sqrt(1 - icc) * rng.standard_normal((n, m))
            zt = demean(z, groups)
            residual = zt - x @ (gram_inv_xt @ zt)
            score = clusters.T @ (a[:, None] * residual)
            estimates.append(a @ zt)
            errors.append(np.sqrt(scale * (score ** 2).sum(axis=0)))
        est, se = np.concatenate(estimates), np.concatenate(errors)
        for sd in sds:
            for delta in attenuations:
                t = np.abs(delta + sd * est) / (sd * se)
                rows.append({"attenuation_bpm": delta, "icc": icc, "residual_sd_bpm": sd,
                             "power": float(np.mean(t > crit)), "median_ci_half_width_bpm": float(np.median(crit * sd * se)),
                             "mean_bias_bpm": float(np.mean(sd * est))})
    return {"identified": True, "sessions": n, "runners": g, "fixed_effects": int(groups.shape[1]),
            "critical_t": crit, "replicates": replicates, **effective_contributors(frame, a)}, rows


def power_at(rows, attenuation, icc=0.3, sd=10):
    for row in rows:
        if row["attenuation_bpm"] == attenuation and row["icc"] == icc and row["residual_sd_bpm"] == sd:
            return row["power"]
    return 0.0


def within_share(values, groups):
    """Share of the total sum of squares that lies within groups."""
    values = pd.Series(np.asarray(values, float))
    groups = pd.Series(np.asarray(groups))
    ok = values.notna()
    values, groups = values[ok], groups[ok]
    total = float(((values - values.mean()) ** 2).sum())
    within = float(((values - values.groupby(groups).transform("mean")) ** 2).sum())
    return within / total if total > 0 else None


def informative(frame, by):
    """Units (runner or runner-route) with sessions <20 and >=25 C and with low and high prior-dose tertiles."""
    flags = frame.assign(cool=frame.current_temp_c.lt(20), hot=frame.current_temp_c.ge(25),
                         low=frame.tertile.eq(1), high=frame.tertile.eq(3)).groupby(by)[["cool", "hot", "low", "high"]].any()
    return flags.index[flags.all(axis=1)]


def contrast_support(frame, low, high):
    per = frame.groupby("user_hash").current_temp_c.agg(lambda v: bool((v <= low).any() and (v >= high).any()))
    return {"sessions_at_or_below_low": frame.current_temp_c.le(low), "sessions_at_or_above_high": frame.current_temp_c.ge(high),
            "runners_with_both": set(per.index[per])}


def within_runner_iqr(frame, minimum=4):
    grouped = frame.groupby("user_hash").current_temp_c
    size = grouped.size()
    iqr = grouped.quantile(.75) - grouped.quantile(.25)
    return iqr[size >= minimum]


def season_index(epoch, latitude):
    """Hemisphere-adjusted cosine of day of year: +1 mid-July in the north, mid-January in the south."""
    day = pd.to_datetime(np.asarray(epoch, float), unit="s", utc=True).dayofyear.to_numpy(float)
    value = np.cos(2 * np.pi * (day - 196) / 365.25)
    return np.where(np.asarray(latitude, float) < 0, -value, value)


def fractional_year(epoch):
    stamp = pd.to_datetime(np.asarray(epoch, float), unit="s", utc=True)
    return (stamp.year + (stamp.dayofyear - 1) / 365.25).to_numpy(float)


def quarter(epoch):
    stamp = pd.to_datetime(np.asarray(epoch, float), unit="s", utc=True)
    return (stamp.year * 10 + stamp.quarter).to_numpy()


def correlations(frame, target, covariates):
    """Pooled and within-runner Pearson correlations of target with each covariate (pairwise complete)."""
    out = {}
    for name in covariates:
        part = frame[["user_hash", target, name]].dropna()
        if len(part) < 3 or part[name].nunique() < 2 or part[target].nunique() < 2:
            out[name] = {"pooled": None, "within_runner": None, "sessions": int(len(part))}
            continue
        demeaned = part[[target, name]] - part.groupby("user_hash")[[target, name]].transform("mean")
        within = demeaned[target].corr(demeaned[name]) if demeaned[name].std() > 0 and demeaned[target].std() > 0 else None
        out[name] = {"pooled": float(part[target].corr(part[name])),
                     "within_runner": None if within is None or not np.isfinite(within) else float(within),
                     "sessions": int(len(part))}
    return out
