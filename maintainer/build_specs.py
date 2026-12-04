#!/usr/bin/env python3
"""Write the three specification files that drive the R and Stata reproductions (maintainer only).

scripts/spec/contrasts.csv     every contrast reported in the tables, figures and text: the model, the terms and weights of a
                               linear combination of its temperature coefficients (or of the two jump terms of the clock-change
                               models), with the value under the null hypothesis when it is not zero, a Wald test of several
                               terms, or the difference between two models fitted on the same runs (timing component);
scripts/spec/tables.csv        the cells of Tables 1 to 3 and S2 to S4 (row, column, contrast or descriptive value, decimals);
scripts/spec/text_numbers.csv  the numbers printed in the text, as expressions in the estimates (see scripts/spec/README.md);
                               only the macros listed in data/published/numbers.csv are kept.

The spline weights use the basis of the paper (record_level/R/00_setup.R): x = (t - 20)/10, a linear term and one natural
cubic term divided by (k3 - k1)^2, centred at 20 C, with knots at the 10th, 50th and 90th percentiles of the daily maximum.
Usage: python maintainer/build_specs.py   (reads data/aggregate/spline_bins.csv for the bin averages of the spline and
       data/published/numbers.csv for the numbers printed in the text)
"""
import re
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "scripts/spec"
KNOTS = np.array([4.064111328125023, 15.399438476562523, 27.64072875976565])
P50, P90, P95 = 15.399438476562523, 27.64072875976565, 30.50571594238283
KEYS = ["lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus"]
KEEP = [k for k in KEYS if k != "15_20"]


def rcs(t):
    k = (KNOTS - 20) / 10

    def raw(z):
        h = (np.maximum(z - k[0], 0) ** 3 - np.maximum(z - k[1], 0) ** 3 * (k[2] - k[0]) / (k[2] - k[1])
             + np.maximum(z - k[2], 0) ** 3 * (k[1] - k[0]) / (k[2] - k[1]))
        return np.array([z, h / (k[2] - k[0]) ** 2])
    return raw((t - 20) / 10) - raw(0.0)


def g(x):
    return format(float(x), ".17g")


ROWS = []


def add(model, quantity, terms, weights=None, kind="linear", model_2="", null_value=""):
    weights = [1.0] * len(terms) if weights is None else weights
    ROWS.append({"id": f"{model}|{quantity}", "model_id": model, "quantity": quantity, "type": kind,
                 "terms": " ".join(terms), "weights": " ".join(g(w) for w in weights) if kind != "joint" else "",
                 "model_2": model_2, "null_value": null_value})


def add_timing(model, fixed, quantity, terms, weights=None, name=None):
    weights = [1.0] * len(terms) if weights is None else weights
    ROWS.append({"id": f"{name}|{quantity}", "model_id": model, "quantity": quantity, "type": "timing",
                 "terms": " ".join(terms), "weights": " ".join(g(w) for w in weights), "model_2": fixed, "null_value": ""})


SESSION = ["start_minutes", "start_before_09", "start_after_19", "gap", "day_percentile", "speed", "log_duration", "log_distance"]
ROBUST_S = ["start_minutes", "start_before_09", "start_after_19", "gap", "speed"]
SPORTS = ["any_sport", "outdoor_running", "treadmill_running", "outdoor_cycling", "cycling_recreation", "cycling_transport",
          "indoor_cycling", "walking_hiking", "swimming", "indoor_training", "indoor_all"]
DAILY = ["same_day_run", "same_day_run_any_recorded"]
ROBUST_D = ["same_day_run", "any_sport", "outdoor_cycling", "indoor_cycling", "indoor_all"]
WEEKLY = ["minutes", "km", "runs", "any_workouts"]
GRID_A1 = np.round(np.arange(-5, 36.01, 0.5), 2)


def bins_of(model, prefix="D", every=True):
    for key in (KEEP if every else ["30plus", "25_30"]):
        add(model, f"bin_{key}", [f"{prefix}{key}"])


def spline_block(model, bins_table, curve_ref=False):
    b50 = rcs(P50)
    for name, t in (("P95", P95), ("P90", P90)):
        add(model, f"spline_{name}", ["S1", "S2"], list(rcs(t) - b50))
    sb = bins_table.loc[bins_table.model_id.eq(model)].set_index("bin")
    ref = sb.loc["15_20", ["mean_S1", "mean_S2"]].to_numpy(float)
    for key in KEYS:
        add(model, f"spline_bin_{key}", ["S1", "S2"], list(sb.loc[key, ["mean_S1", "mean_S2"]].to_numpy(float) - ref))
    if curve_ref:
        for t in GRID_A1:
            add(model, f"curve_ref_{t:g}", ["S1", "S2"], list(rcs(t) - ref))


def contrasts():
    sb = pd.read_csv(REPO / "data/aggregate/spline_bins.csv")
    # Runs: ladder, weather variants, robustness checks, weekend interaction, spline.
    for o in SESSION + ["gap_fixed_hour"]:
        for spec in ["c1", "c2", "c3", "c4", "noprecip", "weather3"]:
            bins_of(f"session/{o}/{spec}", every=(spec == "c4"))
        if o in ROBUST_S:
            for spec in ["dew", "sun", "months", "runner_season", "twoway", "cell", "usual", "equal"]:
                add(f"session/{o}/{spec}", "bin_30plus", ["D30plus"])
            # Weekend interaction, clustered by runner; for two outcomes also by runner and date (weekend_twoway).
            for variant in (["weekend", "weekend_twoway"] if o in ("start_before_09", "gap") else ["weekend"]):
                m = f"session/{o}/{variant}"
                add(m, "weekday_30plus", ["D30plus"])
                add(m, "weekend_30plus", ["D30plus", "weekend_D30plus"])
                add(m, "weekend_minus_weekday_30plus", ["weekend_D30plus"])
                add(m, "weekend_joint_test", [f"weekend_D{k}" for k in KEEP], kind="joint")
    for spec in ["c1", "c2", "c3", "c4", "noprecip", "weather3"]:
        for key in (KEEP if spec == "c4" else ["30plus", "25_30"]):
            add_timing(f"session/gap/{spec}", f"session/gap_fixed_hour/{spec}", f"bin_{key}", [f"D{key}"],
                       name=f"session/gap_timing/{spec}")
    figs_ref = {"start_minutes", "start_before_09", "start_after_19", "gap", "speed", "log_distance"}
    for o in SESSION:
        spline_block(f"spline/session/{o}", sb, curve_ref=o in figs_ref)
    b50 = rcs(P50)
    m, f = "spline/session/gap", "spline/session/gap_fixed_hour"
    for name, t in (("P95", P95), ("P90", P90)):
        add(f, f"spline_{name}", ["S1", "S2"], list(rcs(t) - b50))
        add_timing(m, f, f"spline_{name}", ["S1", "S2"], list(rcs(t) - b50), name="spline/session/gap_timing")
    # Runner-days: same-day participation and workout types.
    for o in DAILY + SPORTS:
        fam = "sports" if o in SPORTS else "daily"
        for spec in ["c1", "c2", "c3", "c4", "noprecip", "weather3"]:
            bins_of(f"{fam}/{o}/{spec}", every=(spec == "c4"))
        if o in ROBUST_D:
            for spec in ["dew", "sun", "months", "runner_season", "twoway", "usual", "equal"]:
                add(f"{fam}/{o}/{spec}", "bin_30plus", ["D30plus"])
        spline_block(f"spline/{fam}/{o}", sb, curve_ref=o in {"same_day_run", "outdoor_cycling", "outdoor_running"})
    add("daily/same_day_run/c4_precipitation", "precipitation_per_mm", ["a3_precip_mm"])
    # Daily probability of a run starting in each local time window (main specification).
    for w in ["before_09", "09_12", "12_17", "17_19", "after_19"]:
        add(f"daily/window_{w}/c4", "bin_30plus", ["D30plus"])
    # Distributed lags.
    def lag(k, key):
        return f"lag{k}_D{key}" if k >= 0 else f"lead{-k}_D{key}"
    for spec in ["c1", "c2", "c3", "c4", "noprecip", "weather3", "dew", "months", "runner_season", "twoway", "usual", "equal", "plags"]:
        m = f"lags/run/{spec}"
        for key in (["30plus", "25_30"] if spec == "c4" else ["30plus"]):
            sfx = "" if key == "30plus" else "_25_30"
            add(m, "day_0" + sfx, [lag(0, key)])
            add(m, "days_1_to_7" + sfx, [lag(k, key) for k in range(1, 8)])
            add(m, "cumulative_days_0_to_7" + sfx, [lag(k, key) for k in range(0, 8)])
            add(m, "leads_1_to_3_sum" + sfx, [lag(k, key) for k in (-3, -2, -1)])
            if key == "30plus":
                for k in [-3, -2, -1] + list(range(1, 8)):
                    add(m, f"day_{k}", [lag(k, key)])
                for k in range(1, 7):
                    add(m, f"cumulative_days_0_to_{k}", [lag(j, key) for j in range(0, k + 1)])
        # Joint null over all seven non-reference bins in each of the three lead days (21 terms).
        add(m, "leads_joint_test", [lag(k, key) for k in (-3, -2, -1) for key in KEEP], kind="joint")
    v = rcs(P95) - rcs(P50)
    for k in range(-3, 8):
        pre = f"lag{k}_" if k >= 0 else f"lead{-k}_"
        add("spline/lags/run", f"spline_P95_day_{k}", [pre + "S1", pre + "S2"], list(v))
    for k in range(0, 8):
        terms = [f"lag{j}_S{i}" for j in range(0, k + 1) for i in (1, 2)]
        add("spline/lags/run", f"spline_P95_cumulative_0_to_{k}", terms, list(v) * (k + 1))
    # Weekly totals: runs is the sum of daily indicators of at least one run with heart-rate data.
    # The selection models describe recording of heart rate.
    for o in WEEKLY:
        specs = ["c1", "c2", "c3", "c4", "noprecip", "weather3"] + (
            ["months", "runner_season", "twoway", "equal", "usual"] if o in ("minutes", "km") else [])
        for spec in specs:
            add(f"weekly/{o}/{spec}", "one_more_day_30plus", ["wbin_30plus"])
    add("selection/hr_recorded/c4", "bin_30plus", ["D30plus"])
    # Clock changes: shifts of the start time after the spring and autumn changes, and the share of the one-hour shift that
    # runners follow, (forward - back) / 120 minutes, tested against zero and against one. bins_precip is the version reported
    # in the text; bins_noprecip drops the precipitation and spline uses the spline without precipitation (Table S4).
    for v in ["bins_precip", "bins_noprecip", "spline"]:
        m = f"clock/start_minutes/{v}"
        add(m, "jump_forward", ["forward_jump"])
        add(m, "jump_back", ["back_jump"])
        add(m, "share_of_clock_shift_followed", ["forward_jump", "back_jump"], [1 / 120, -1 / 120])
        add(m, "share_of_clock_shift_followed_vs_one", ["forward_jump", "back_jump"], [1 / 120, -1 / 120], null_value=1)
    out = pd.DataFrame(ROWS)
    assert out.id.is_unique, out.loc[out.id.duplicated(), "id"].tolist()[:5]
    return out


# ---------------------------------------------------------------- table layout (same row order as data/published)

def tables():
    cells = []

    def put(table, panel, order, label, column, cid, digits, kind="cell"):
        cells.append({"table": table, "panel": panel, "row_order": order, "row": label, "column": column,
                      "contrast_id": cid, "digits": digits, "kind": kind})
    sess = [("start_minutes", "Start time, minutes", 1), ("start_before_09", "Start before 09:00, pp", 1),
            ("start_after_19", "Start at or after 19:00, pp", 1), ("gap", "Gap below the maximum, °C", 2),
            ("gap_fixed_hour", "  At a fixed start hour", 2), ("gap_timing", "  Due to the start hour", 2),
            ("day_percentile", "Rank within the day, pctl.", 1), ("speed", "Median speed, m/s", 3),
            ("log_duration", "Duration, %", 1), ("log_distance", "Distance, %", 1)]
    lags = [("day_0", "Distributed lags: hot day"), ("days_1_to_7", "  following seven days"),
            ("cumulative_days_0_to_7", "  cumulative, days 0 to 7"), ("leads_1_to_3_sum", "  three days before")]
    weekly = [("minutes", "Minutes run", 2), ("km", "Kilometres run", 2), ("runs", "Days with a run", 3), ("any_workouts", "Workouts in any sport", 3)]
    sports = [("any_sport", "Any workout"), ("outdoor_running", "Outdoor run, any record"), ("treadmill_running", "Treadmill run"),
              ("outdoor_cycling", "Outdoor ride"), ("cycling_recreation", "  Logged as recreation"),
              ("cycling_transport", "  Logged as transport"), ("indoor_cycling", "Indoor cycling"),
              ("walking_hiking", "Walking or hiking"), ("swimming", "Swimming"), ("indoor_training", "Indoor training"),
              ("indoor_all", "Any indoor session")]
    pa, pb = "A. Recorded a run with heart-rate data, percentage points", "B. Weekly totals, per extra day of 30 °C or more instead of 15 to 20 °C"
    # Table 1
    for i, (o, label, d) in enumerate(sess, start=1):
        for c in range(1, 5):
            put("table1", "", i, label, c, f"session/{o}/c{c}|bin_30plus", d)
    # Table 2
    order = 0
    for o, label in (("same_day_run", "Same day"), ("same_day_run_any_recorded", "Same day, any recorded run")):
        order += 1
        for c in range(1, 5):
            put("table2", pa, order, label, c, f"daily/{o}/c{c}|bin_30plus", 2)
    for q, label in lags:
        order += 1
        for c in range(1, 5):
            put("table2", pa, order, label, c, f"lags/run/c{c}|{q}", 2)
    order += 1
    for c in range(1, 5):
        put("table2", pa, order, "  joint test of the leads, p", c, f"lags/run/c{c}|leads_joint_test", 3, "p")
    for o, label, d in weekly:
        order += 1
        for c in range(1, 5):
            put("table2", pb, order, label, c, f"weekly/{o}/c{c}|one_more_day_30plus", d)
    # Table 3
    for i, (o, label) in enumerate(sports, start=1):
        for c in range(1, 5):
            put("table3", "", i, label, c, f"sports/{o}/c{c}|bin_30plus", 2)
    # Table S2: 25 to 30 bin of the main specification, without precipitation, with wind and radiation, main.
    order = 0
    for o, label, d in sess:
        order += 1
        for c, (spec, q) in enumerate((("c4", "bin_25_30"), ("noprecip", "bin_30plus"), ("weather3", "bin_30plus"), ("c4", "bin_30plus")), 1):
            put("tableS2", "A. Runs", order, label, c, f"session/{o}/{spec}|{q}", d)
    pb2 = "B. Recorded a run with heart-rate data, percentage points"
    for o, label in (("same_day_run", "Same day"), ("same_day_run_any_recorded", "Same day, any recorded run")):
        order += 1
        for c, (spec, q) in enumerate((("c4", "bin_25_30"), ("noprecip", "bin_30plus"), ("weather3", "bin_30plus"), ("c4", "bin_30plus")), 1):
            put("tableS2", pb2, order, label, c, f"daily/{o}/{spec}|{q}", 2)
    for q, label in lags:
        order += 1
        for c, (spec, qq) in enumerate((("c4", q + "_25_30"), ("noprecip", q), ("weather3", q), ("c4", q)), 1):
            put("tableS2", pb2, order, label, c, f"lags/run/{spec}|{qq}", 2)
    order += 1
    for c, spec in ((2, "noprecip"), (3, "weather3"), (4, "c4")):
        put("tableS2", pb2, order, "  joint test of the leads, p", c, f"lags/run/{spec}|leads_joint_test", 3, "p")
    pc = "C. Weekly totals, per extra day of 30 °C or more instead of 15 to 20 °C"
    for o, label, d in weekly:
        order += 1
        for c, spec in ((2, "noprecip"), (3, "weather3"), (4, "c4")):
            put("tableS2", pc, order, label, c, f"weekly/{o}/{spec}|one_more_day_30plus", d)
    pd_ = "D. Logged at least one workout of each type, percentage points"
    for o, label in sports:
        order += 1
        for c, (spec, q) in enumerate((("c4", "bin_25_30"), ("noprecip", "bin_30plus"), ("weather3", "bin_30plus"), ("c4", "bin_30plus")), 1):
            put("tableS2", pd_, order, label, c, f"sports/{o}/{spec}|{q}", 2)
    # Table S3
    checks_a = [("c4", "Main specification"), ("weather3", "+ wind and solar radiation"), ("dew", "+ daily maximum dew point"),
                ("sun", "+ sunrise and sunset"), ("months", "Calendar-month effects by hemisphere"),
                ("runner_season", "Runner-specific seasonal cycles"), ("twoway", "Two-way clustering, runner and date"),
                ("cell", "Runner-by-grid-cell effects"), ("usual", "Usual location only"), ("equal", "Equal weight per runner"),
                ("spline", "Restricted cubic spline")]
    order = 0
    for check, label in checks_a:
        order += 1
        for c, (o, d) in enumerate((("start_minutes", 1), ("start_before_09", 1), ("start_after_19", 1), ("gap", 2), ("speed", 3)), 1):
            cid = f"spline/session/{o}|spline_bin_30plus" if check == "spline" else f"session/{o}/{check}|bin_30plus"
            put("tableS3", "A. Runs", order, label, c, cid, d)
    checks_b = [c for c in checks_a if c[0] not in ("cell", "spline")] + [("plags", "Precipitation on days t-7 to t+3"),
                                                                        ("spline", "Restricted cubic spline")]
    pbb = "B. Runner-days and runner-weeks"
    for check, label in checks_b:
        order += 1
        row = {1: None, 2: None, 3: None, 4: None, 5: None}
        if check not in ("plags",):
            row[1] = "spline/daily/same_day_run|spline_bin_30plus" if check == "spline" else (
                None if check == "plags" else f"daily/same_day_run/{check}|bin_30plus")
            row[4] = "spline/sports/outdoor_cycling|spline_bin_30plus" if check == "spline" else f"sports/outdoor_cycling/{check}|bin_30plus"
        if check not in ("sun", "spline"):
            row[2] = f"lags/run/{check}|cumulative_days_0_to_7"
            row[3] = f"lags/run/{check}|leads_1_to_3_sum"
        if check in ("c4", "weather3", "months", "runner_season", "twoway", "usual", "equal"):
            row[5] = f"weekly/minutes/{check}|one_more_day_30plus"
        for c in range(1, 6):
            if row[c]:
                put("tableS3", pbb, order, label, c, row[c], 2)
    # Table S4: clock changes in the three versions; the counts are the released floors and the descriptive values.
    versions = ("bins_precip", "bins_noprecip", "spline")
    for order, (q, label, d) in enumerate((("jump_forward", "Clocks go forward, minutes", 1), ("jump_back", "Clocks go back, minutes", 1),
                                           ("share_of_clock_shift_followed", "Share of the clock change followed", 2)), 1):
        for c, v in enumerate(versions, 1):
            put("tableS4", "", order, label, c, f"clock/start_minutes/{v}|{q}", d)
    for c, v in enumerate(versions, 1):
        put("tableS4", "", 4, "p-value, share equal to zero", c, f"clock/start_minutes/{v}|share_of_clock_shift_followed", 3, "p")
        put("tableS4", "", 5, "p-value, share equal to one", c, f"clock/start_minutes/{v}|share_of_clock_shift_followed_vs_one", 3, "plt")
    for order, (q, label) in enumerate((("sessions_at_least", "Sessions"), ("runners_at_least", "Runners"),
                                        ("time_zones", "Time zones"), ("switches", "Clock switches")), 6):
        for c, v in enumerate(versions, 1):
            put("tableS4", "", order, label, c, f"clock/{v}/{q}", 0, "desc")
    return pd.DataFrame(cells)


# ---------------------------------------------------------------- numbers in the text (port of code/numbers_bins.py)

def text_numbers():
    rows = []

    def num(macro, expr, d):
        rows.append({"macro": macro, "style": "num", "expr": expr, "expr_high": "", "digits": d})

    def ci(macro, lo, hi, d):
        rows.append({"macro": macro, "style": "ci", "expr": lo, "expr_high": hi, "digits": d})

    def pval(macro, expr):
        rows.append({"macro": macro, "style": "pval", "expr": expr, "expr_high": "", "digits": 3})

    def est(macro, cid, d, sign=1, with_ci=True, ci_name=None):
        e = f"{{E:{cid}}}" if sign == 1 else f"-{{E:{cid}}}"
        num(macro, e, d)
        if with_ci:
            if sign == 1:
                ci(ci_name or macro + "CI", f"{{L:{cid}}}", f"{{H:{cid}}}", d)
            else:
                ci(ci_name or macro + "CI", f"-{{H:{cid}}}", f"-{{L:{cid}}}", d)

    S = lambda o, spec="c4", q="bin_30plus": f"session/{o}/{spec}|{q}"
    T = lambda spec="c4", q="bin_30plus": f"session/gap_timing/{spec}|{q}"
    est("StartPnfAbs", S("start_minutes"), 1, -1, ci_name="StartPnfCIAbs")
    est("EarlyPnf", S("start_before_09"), 1)
    est("LatePnf", S("start_after_19"), 1)
    est("GapPnfAbs", S("gap"), 2, ci_name="GapPnfCIAbs")
    est("GapFixedHour", S("gap_fixed_hour"), 2)
    est("GapTiming", T(), 2)
    num("GapTimingShare", f"100 * {{E:{T()}}} / {{E:{S('gap')}}}", 0)
    ref, top = "{D:sessions/15_20/mean_daily_maximum}", "{D:sessions/30plus/mean_daily_maximum}"
    diff = f"({top} - {ref})"
    num("BinMeanRef", ref, 1)
    num("BinMeanTop", top, 1)
    num("BinMeanDiff", diff, 1)
    num("SessRiseFixedHour", f"{diff} - {{E:{S('gap_fixed_hour')}}}", 1)
    num("SessRiseObserved", f"{diff} - {{E:{S('gap')}}}", 1)
    num("TimingOffsetShare", f"100 * {{E:{T()}}} / ({diff} - {{E:{S('gap_fixed_hour')}}})", 0)
    num("ContrastResidSD", f"{diff} / {{N:ResidSDMain}}", 1)
    est("RankPnf", S("day_percentile"), 1)
    est("SpeedPnfAbs", S("speed"), 3, -1, ci_name="SpeedPnfCIAbs")
    num("SpeedPnfPct", f"100 * -{{E:{S('speed')}}} / {{M:session/speed/c4}}", 1)
    for name, o in (("DurPnf", "log_duration"), ("DistPnf", "log_distance")):
        est(name, S(o), 1)
        num(name + "Abs", f"-{{E:{S(o)}}}", 1)
    num("StartNext", f"-{{E:{S('start_minutes', q='bin_25_30')}}}", 1)
    num("EarlyNext", f"{{E:{S('start_before_09', q='bin_25_30')}}}", 1)
    num("LateNext", f"{{E:{S('start_after_19', q='bin_25_30')}}}", 1)
    est("PartNext", "daily/same_day_run/c4|bin_25_30", 2, -1, ci_name="PartNextCIAbs")
    num("StartNoPrecip", f"-{{E:{S('start_minutes', 'noprecip')}}}", 1)
    num("GapNoPrecip", f"{{E:{S('gap', 'noprecip')}}}", 2)
    num("SpeedNoPrecip", f"-{{E:{S('speed', 'noprecip')}}}", 3)
    num("StartWthree", f"-{{E:{S('start_minutes', 'weather3')}}}", 1)
    num("GapWthree", f"{{E:{S('gap', 'weather3')}}}", 2)
    num("GapFixedWthree", f"{{E:{S('gap_fixed_hour', 'weather3')}}}", 2)
    num("SpeedWthree", f"-{{E:{S('speed', 'weather3')}}}", 3)
    num("TimingWthree", f"{{E:{T('weather3')}}}", 2)
    # Participation
    rate_ref = "{D:runner_days/15_20/run_rate_percent}"
    num("RunRateTop", "{D:runner_days/30plus/run_rate_percent}", 1)
    num("ShareDaysRefBin", "100 * {D:runner_days/15_20/share_of_runner_days}", 1)
    num("ShareDaysTopBin", "100 * {D:runner_days/30plus/share_of_runner_days}", 1)
    num("EarlyShareRef", "{D:sessions/15_20/share_start_before_09}", 1)
    num("LateShareRef", "{D:sessions/15_20/share_start_after_19}", 1)
    num("EarlyShareTop", "{D:sessions/30plus/share_start_before_09}", 1)
    num("LateShareTop", "{D:sessions/30plus/share_start_after_19}", 1)
    num("ShareSessRefBin", "100 * {D:sessions/15_20/share_of_sessions}", 1)
    P = "daily/same_day_run/c4|bin_30plus"
    est("PartAbs", P, 2, -1, ci_name="PartCIAbs")
    num("PartShare", f"100 * -{{E:{P}}} / {rate_ref}", 0)
    num("RefRunRate", rate_ref, 1)
    pn = "daily/same_day_run/noprecip|bin_30plus"
    est("PartNoPrecipAbs", pn, 2, -1, ci_name="PartNoPrecipCIAbs")
    ci("PartNoPrecipCI", f"{{L:{pn}}}", f"{{H:{pn}}}", 2)
    num("PartWthreeAbs", "-{E:daily/same_day_run/weather3|bin_30plus}", 2)
    a = "daily/same_day_run_any_recorded/c4|bin_30plus"
    est("PartAnyRunAbs", a, 2, -1, ci_name="PartAnyRunCIAbs")
    ci("PartAnyRunCI", f"{{L:{a}}}", f"{{H:{a}}}", 2)
    for name, q in (("DLDayZero", "day_0"), ("DLAfter", "days_1_to_7"), ("DLCum", "cumulative_days_0_to_7"), ("DLLeads", "leads_1_to_3_sum")):
        est(name, f"lags/run/c4|{q}", 2)
    num("DLLeadsP", "{P:lags/run/c4|leads_joint_test}", 3)
    num("DLLeadsNoPrecip", "{E:lags/run/noprecip|leads_1_to_3_sum}", 2)
    num("DLLeadsNoPrecipP", "{P:lags/run/noprecip|leads_joint_test}", 3)
    num("DLExpectedDays", f"8 * {rate_ref}", 0)
    num("DLLostDays", "-{E:lags/run/c4|cumulative_days_0_to_7}", 1)
    num("DLLostShare", f"100 * -{{E:lags/run/c4|cumulative_days_0_to_7}} / (8 * {rate_ref})", 1)
    for name, o, d in (("WkMinutes", "minutes", 2), ("WkKm", "km", 2)):
        w = f"weekly/{o}/c4|one_more_day_30plus"
        est(name, w, d, -1)
        num(name + "Mean", f"{{M:weekly/{o}/c4}}", 0 if o == "minutes" else 1)
        num(name + "Share", f"100 * -{{E:{w}}} / {{M:weekly/{o}/c4}}", 1)
    for name, o in (("WkRuns", "runs"), ("WkAnyWorkouts", "any_workouts")):
        est(name, f"weekly/{o}/c4|one_more_day_30plus", 3)
    acts = {"ActAny": "any_sport", "ActCyc": "outdoor_cycling", "ActCycRec": "cycling_recreation", "ActCycTrans": "cycling_transport",
            "ActRun": "outdoor_running", "ActTread": "treadmill_running", "ActSwim": "swimming", "ActIndoorCyc": "indoor_cycling"}
    for name, o in acts.items():
        est(name, f"sports/{o}/c4|bin_30plus", 2)
    est("ActCycNext", "sports/outdoor_cycling/c4|bin_25_30", 2)
    num("ActIndoorCycSeason", "{E:sports/indoor_cycling/runner_season|bin_30plus}", 2)
    est("ActAnyNext", "sports/any_sport/c4|bin_25_30", 2)
    num("ActAnyNoPrecip", "{E:sports/any_sport/noprecip|bin_30plus}", 2)
    num("ActCycNoPrecip", "{E:sports/outdoor_cycling/noprecip|bin_30plus}", 2)
    num("ActAnyWthree", "{E:sports/any_sport/weather3|bin_30plus}", 2)
    est("ActCycWthree", "sports/outdoor_cycling/weather3|bin_30plus", 2)
    est("ActCycTransWthree", "sports/cycling_transport/weather3|bin_30plus", 2)
    num("ActCycNoFE", "{E:sports/outdoor_cycling/c1|bin_30plus}", 2)
    # Daylight and weekends
    est("StartSun", S("start_minutes", "sun"), 1, -1)
    est("SpeedSun", S("speed", "sun"), 3, -1)
    num("EarlySun", f"{{E:{S('start_before_09', 'sun')}}}", 1)
    num("LateSun", f"{{E:{S('start_after_19', 'sun')}}}", 1)
    W = lambda o, q: f"session/{o}/weekend|{q}"
    est("WeekendGapDiff", W("gap", "weekend_minus_weekday_30plus"), 2)
    est("WeekendEarlyDiff", W("start_before_09", "weekend_minus_weekday_30plus"), 1)
    num("WeekendEarlyWeekday", f"{{E:{W('start_before_09', 'weekday_30plus')}}}", 1)
    num("WeekendEarlyWeekend", f"{{E:{W('start_before_09', 'weekend_30plus')}}}", 1)
    est("WeekendStartWeekday", W("start_minutes", "weekday_30plus"), 1, -1)
    est("WeekendStartWeekend", W("start_minutes", "weekend_30plus"), 1, -1)
    pval("WeekendGapP", f"{{P:{W('gap', 'weekend_joint_test')}}}")
    pval("WeekendEarlyP", f"{{P:{W('start_before_09', 'weekend_joint_test')}}}")
    # Weekend interaction with two-way clustering by runner and date
    W2 = lambda o, q: f"session/{o}/weekend_twoway|{q}"
    e2, g2 = W2("start_before_09", "weekend_minus_weekday_30plus"), W2("gap", "weekend_minus_weekday_30plus")
    ci("WeekendEarlyDiffTwCI", f"{{L:{e2}}}", f"{{H:{e2}}}", 1)
    ci("WeekendGapDiffTwCI", f"{{L:{g2}}}", f"{{H:{g2}}}", 2)
    pval("WeekendTwP", f"max({{P:{W2('start_before_09', 'weekend_joint_test')}}}, {{P:{W2('gap', 'weekend_joint_test')}}})")
    # Daily probability of a run starting in each local time window: absolute change and rate on days of 15 to 20 C
    wins = {"WinEarly": "before_09", "WinMorning": "09_12", "WinMidday": "12_17", "WinEvening": "17_19", "WinLate": "after_19"}
    for name, w in wins.items():
        num(name, f"abs({{E:daily/window_{w}/c4|bin_30plus}})", 2)
        num(name + "Base", f"{{D:runner_days/15_20/window_{w}_rate_percent}}", 2)
    num("WinLostSum", "-({E:daily/window_09_12/c4|bin_30plus} + {E:daily/window_12_17/c4|bin_30plus} + "
                      "{E:daily/window_17_19/c4|bin_30plus})", 1)
    num("WinGainSum", "{E:daily/window_before_09/c4|bin_30plus} + {E:daily/window_after_19/c4|bin_30plus}", 1)
    # Clock changes (bins and precipitation of the main specification; the earlier spline version for comparison)
    K = lambda q, v="bins_precip": f"clock/start_minutes/{v}|{q}"
    est("DSTForward", K("jump_forward"), 1)
    est("DSTBack", K("jump_back"), 1, -1)
    est("DSTShare", K("share_of_clock_shift_followed"), 2)
    num("DSTShareSpline", f"{{E:{K('share_of_clock_shift_followed', 'spline')}}}", 2)
    num("DSTSessions", "{D:clock/bins_precip/sessions_at_least}", 0)
    num("DSTSessionsAbout", "floor({D:clock/bins_precip/sessions_at_least} / 1000 + 0.5) * 1000", 0)
    pval("DSTShareOnePv", f"{{P:{K('share_of_clock_shift_followed_vs_one')}}}")
    num("DSTRunners", "{D:clock/bins_precip/runners_at_least}", 0)
    num("DSTZones", "{D:clock/bins_precip/time_zones}", 0)
    # Robustness (Table S3 checks)
    for name, spec in (("StartCell", "cell"), ("StartUsual", "usual"), ("StartDew", "dew")):
        num(name, f"-{{E:{S('start_minutes', spec)}}}", 1)
    est("StartEqual", S("start_minutes", "equal"), 1, -1)
    tw = S("start_minutes", "twoway")
    ci("StartTwoWayCI", f"-{{H:{tw}}}", f"-{{L:{tw}}}", 1)
    checks = ["c4", "weather3", "dew", "sun", "months", "runner_season", "twoway", "cell", "usual", "equal"]
    items = ", ".join(f"-{{E:{S('start_minutes', c)}}}" for c in checks if c != "equal")
    num("StartMinRobust", f"min({items})", 1)
    num("StartMaxRobust", f"max({items})", 1)
    num("EarlySeason", f"{{E:{S('start_before_09', 'runner_season')}}}", 1)
    num("LateSeason", f"{{E:{S('start_after_19', 'runner_season')}}}", 1)
    for name, o, d in (("Early", "start_before_09", 1), ("Late", "start_after_19", 1), ("Gap", "gap", 2)):
        items = ", ".join(f"{{E:{S(o, c)}}}" for c in checks)
        num(name + "MinRobust", f"min({items})", d)
        num(name + "MaxRobust", f"max({items})", d)
    num("GapDew", f"{{E:{S('gap', 'dew')}}}", 2)
    est("SpeedDew", S("speed", "dew"), 3, -1)
    est("SpeedEqualW", S("speed", "equal"), 3, -1)
    pchecks = ["c4", "weather3", "dew", "sun", "months", "runner_season", "twoway", "usual", "equal"]
    items = ", ".join(f"-{{E:daily/same_day_run/{c}|bin_30plus}}" for c in pchecks)
    num("PartMinRobust", f"min({items})", 2)
    num("PartMaxRobust", f"max({items})", 2)
    ci("PartTwoWayCI", "-{H:daily/same_day_run/twoway|bin_30plus}", "-{L:daily/same_day_run/twoway|bin_30plus}", 2)
    u = "daily/same_day_run/usual|bin_30plus"
    est("PartUsual", u, 2, -1, ci_name="PartUsualCIAbs")
    ci("PartUsualCI", f"{{L:{u}}}", f"{{H:{u}}}", 2)
    num("PartEqual", "-{E:daily/same_day_run/equal|bin_30plus}", 2)
    lchecks = ["c4", "weather3", "dew", "months", "runner_season", "twoway", "usual", "equal", "plags"]
    items = ", ".join(f"{{E:lags/run/{c}|cumulative_days_0_to_7}}" for c in lchecks)
    num("DLCumSmallRobust", f"max({items})", 2)
    num("DLCumLargeRobust", f"min({items})", 2)
    for name, c in (("DLCumUsual", "usual"), ("DLCumPlags", "plags"), ("DLCumTwoWay", "twoway")):
        est(name, f"lags/run/{c}|cumulative_days_0_to_7", 2)
    items = ", ".join(f"{{E:lags/run/{c}|leads_1_to_3_sum}}" for c in lchecks)
    num("DLLeadsMinRobust", f"min({items})", 2)
    num("DLLeadsMaxRobust", f"max({items})", 2)
    cyc = ["c4", "dew", "sun", "months", "runner_season", "twoway", "usual", "equal"]
    for name, c in (("CycDew", "dew"), ("CycUsual", "usual")):
        num(name, f"{{E:sports/outdoor_cycling/{c}|bin_30plus}}", 2)
    items = ", ".join(f"{{E:sports/outdoor_cycling/{c}|bin_30plus}}" for c in cyc)
    num("CycMaxRobust", f"max({items})", 2)
    num("CycMinRobust", f"min({items})", 2)
    # Weekly running time lost per year: the weekly coefficient times the expected number of days of 30 C or more per year
    # (share of runner-days in the top bin x 365.25), against mean weekly running time x 365.25 / 7
    hot = "(365.25 * {D:runner_days/30plus/share_of_runner_days})"
    wm = "weekly/minutes/c4|one_more_day_30plus"
    num("HotDaysYear", hot, 0)
    num("AnnualLossMin", f"-{{E:{wm}}} * {hot}", 0)
    ci("AnnualLossMinCI", f"-{{H:{wm}}} * {hot}", f"-{{L:{wm}}} * {hot}", 0)
    num("AnnualLossShare", f"100 * -{{E:{wm}}} * {hot} / (365.25 / 7 * {{M:weekly/minutes/c4}})", 1)
    # Selection and bounds
    est("HRShareChange", "selection/hr_recorded/c4|bin_30plus", 2)
    share, share_low = "{B:start_minutes/point_estimate/trimming_share}", "{B:start_minutes/lower_95_limit/trimming_share}"
    num("LeeShare", f"100 * {share}", 1)
    num("LeeShareLow", f"100 * {share_low}", 1)
    num("SpeedLeeLow", "{B:speed/point_estimate/lower_bound}", 3)
    num("SpeedLeeHigh", "{B:speed/point_estimate/upper_bound}", 3)
    num("StartLeeLow", "-{B:start_minutes/point_estimate/lower_bound}", 1)
    num("StartLeeHigh", "{B:start_minutes/point_estimate/upper_bound}", 1)
    num("GapLeeLow", "{B:gap/point_estimate/lower_bound}", 2)
    num("GapLeeHigh", "{B:gap/point_estimate/upper_bound}", 2)
    for name, base in (("SelEarlyMax", "{D:sessions/15_20/share_start_before_09}"), ("SelLateMax", "{D:sessions/15_20/share_start_after_19}")):
        num(name, f"{base} * {share} / (1 - {share})", 1)
        num(name + "Low", f"{base} * {share_low} / (1 - {share_low})", 1)
    est("PrecipCoefRun", "daily/same_day_run/c4_precipitation|precipitation_per_mm", 2, -1)
    # Spline averaged over the bins (robustness of the functional form)
    sp = lambda o: f"spline/session/{o}|spline_bin_30plus"
    est("SplStart", sp("start_minutes"), 1, -1)
    for name, o, d, sign in (("SplEarly", "start_before_09", 1, 1), ("SplLate", "start_after_19", 1, 1), ("SplGap", "gap", 2, 1),
                             ("SplSpeed", "speed", 3, -1), ("SplDur", "log_duration", 1, 1), ("SplDist", "log_distance", 1, 1)):
        num(name, ("-" if sign < 0 else "") + f"{{E:{sp(o)}}}", d)
    est("SplPart", "spline/daily/same_day_run|spline_bin_30plus", 2, -1)
    est("SplCyc", "spline/sports/outdoor_cycling|spline_bin_30plus", 2)
    # Ladder
    for k, c in (("One", 1), ("Two", 2), ("Three", 3)):
        num(f"LadderStart{k}", f"-{{E:{S('start_minutes', f'c{c}')}}}", 1)
        num(f"LadderSpeed{k}", f"-{{E:{S('speed', f'c{c}')}}}", 3)
    num("LadderTimingOne", f"{{E:{T('c1')}}}", 2)
    num("LadderTimingTwo", f"{{E:{T('c2')}}}", 2)
    items = ", ".join(f"-{{E:daily/same_day_run/c{c}|bin_30plus}}" for c in (1, 2, 3, 4))
    num("LadderPartMin", f"min({items})", 2)
    num("LadderPartMax", f"max({items})", 2)
    # p values printed in the text: the same contrast as the estimate or interval of the macro without the suffix Pv.
    have = {r["macro"]: r for r in rows}
    for name in PVALUE_MACROS:
        base = next(have[b] for b in (name[:-2] + "CI", name[:-2] + "CIAbs", name[:-2]) if b in have)
        ids = sorted(set(re.findall(r"\{[ELH]:([^}]*)\}", base["expr"] + " " + base["expr_high"])))
        assert len(ids) == 1, (name, ids)
        pval(name, f"{{P:{ids[0]}}}")
    out = pd.DataFrame(rows)
    assert out.macro.is_unique, out.loc[out.macro.duplicated(), "macro"].tolist()
    # Keep the numbers printed in the text (data/published/numbers.csv).
    printed = set(pd.read_csv(REPO / "data/published/numbers.csv").macro)
    return out.loc[out.macro.isin(printed)].reset_index(drop=True)


# p values of the text whose contrast is that of an estimate or interval defined above (macro name + "Pv").
PVALUE_MACROS = ["ActAnyNextPv", "ActAnyPv", "ActCycNextPv", "ActCycPv", "ActCycWthreePv", "ActIndoorCycPv", "ActRunPv",
                 "DLAfterPv", "DLCumPlagsPv", "DLCumPv", "DLCumTwoWayPv", "DLCumUsualPv", "DLDayZeroPv", "DLLeadsPv", "DSTBackPv",
                 "DSTForwardPv", "DSTSharePv", "DistPnfPv", "DurPnfPv", "HRShareChangePv", "PartAnyRunPv", "PartNextPv",
                 "PartNoPrecipPv", "PartPv", "PartUsualPv", "PrecipCoefRunPv", "RankPnfPv", "SpeedDewPv", "SpeedEqualWPv",
                 "SpeedPnfPv", "SpeedSunPv", "SplPartPv", "StartEqualPv", "StartPnfPv", "StartSunPv", "WeekendEarlyDiffPv",
                 "WeekendEarlyDiffTwPv", "WeekendGapDiffPv", "WeekendGapDiffTwPv", "WeekendStartWeekdayPv",
                 "WeekendStartWeekendPv", "WkKmPv", "WkMinutesPv"]


if __name__ == "__main__":
    SPEC.mkdir(parents=True, exist_ok=True)
    c = contrasts()
    c.to_csv(SPEC / "contrasts.csv", index=False)
    t = tables()
    missing = set(t.loc[t.kind.ne("desc"), "contrast_id"]) - set(c.id)
    assert not missing, sorted(missing)[:10]
    desc = pd.read_csv(REPO / "data/aggregate/descriptives.csv")
    keys = set(desc.table + "/" + desc.bin + "/" + desc.quantity)
    assert set(t.loc[t.kind.eq("desc"), "contrast_id"]) <= keys
    # Panel and row labels must be those printed in the paper (indentation and math markup aside).
    pub = pd.read_csv(REPO / "data/published/table_cells.csv", keep_default_na=False, dtype=str)
    lab = t.astype({"row_order": str, "column": str}).merge(
        pub.drop_duplicates(["table", "row_order", "column"]), on=["table", "row_order", "column"], suffixes=("", "_paper"))
    assert len(lab) == len(t), "cells without a printed counterpart"
    clean = lambda s: s.str.replace("$", "", regex=False).str.strip()
    wrong = lab[(clean(lab.panel) != clean(lab.panel_paper)) | (clean(lab.row) != clean(lab.row_paper))]
    assert wrong.empty, wrong[["table", "row_order", "panel", "panel_paper", "row", "row_paper"]].drop_duplicates().to_string()
    t.to_csv(SPEC / "tables.csv", index=False)
    x = text_numbers()
    refs = set(re.findall(r"\{[ELHP]:([^}]*)\}", " ".join(x.expr) + " " + " ".join(x.expr_high)))
    assert not refs - set(c.id), sorted(refs - set(c.id))[:10]
    x.to_csv(SPEC / "text_numbers.csv", index=False)
    print("contrasts", len(c), "| table cells", len(t), "| text numbers", len(x))
    print(c.type.value_counts().to_string())
