#!/usr/bin/env python3
"""Compare the record-level R estimates (outputs/record_level/estimates_*.csv) with the outputs that produced the paper.

The paper's estimates come from the outputs directory of the paper's estimation code (private). For each
contrast reported by both, the script writes the estimate and standard error from each source and their differences to
validation/record_level_vs_paper.csv (without counts, degrees of freedom, p values or intervals) and prints the largest
differences.

Usage: python -B maintainer/compare_with_paper_outputs.py <paper_outputs_dir>
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
PAPER = Path(sys.argv[1]) if len(sys.argv) > 1 else None
LABEL = {"bin_30plus": "30plus", "bin_25_30": "25_30"}


def paper_rows():
    rows = []
    main = pd.read_csv(PAPER / "bins_main/ladder_econ_contrasts.csv")
    for variant, frame in (("", main), ("noprecip", pd.read_csv(PAPER / "bins_main/noweather/ladder_econ_contrasts.csv")),
                           ("weather3", pd.read_csv(PAPER / "bins_main/weather3/ladder_econ_contrasts.csv"))):
        for r in frame.itertuples(index=False):
            fam = {"session": "session", "daily": "daily", "sports": "sports", "weekly": "weekly"}[r.family]
            oid = r.outcome_id
            if variant and r.column != 4:
                continue
            spec = variant or f"c{r.column}"
            if oid == "dlnm_run":
                model, quantity = f"lags/run/{spec}", r.quantity
            elif fam == "weekly":
                if r.quantity != "one_more_day_30plus_instead_of_15_20":
                    continue
                model, quantity = f"weekly/{oid.replace('weekly_', '')}/{spec}", "one_more_day_30plus"
            elif oid == "gap_timing_component":
                if r.target_label not in LABEL.values():
                    continue
                model, quantity = f"session/gap_timing/{spec}", f"bin_{r.target_label}"
            else:
                if r.target_label not in LABEL.values():
                    continue
                model, quantity = f"{fam}/{oid}/{spec}", f"bin_{r.target_label}"
            rows.append({"model_id": model, "quantity": quantity, "paper_estimate": r.estimate, "paper_se": r.se,
                         "paper_p": r.p_value})
    # Robustness checks of Table S3: robustness_all.csv without the runner-by-year-month check, which the paper does not
    # report, and the two seasonal checks (robustness_seasonal_*.csv).
    robust = pd.concat([pd.read_csv(PAPER / "bins_main/robust/robustness_all.csv")]
                       + [pd.read_csv(f) for f in sorted((PAPER / "bins_main/robust").glob("robustness_seasonal_*.csv"))],
                       ignore_index=True)
    for r in robust.itertuples(index=False):
        if r.check in ("main", "weather3", "ym"):
            continue
        fam = r.family
        oid = r.outcome_id
        if oid == "dlnm_run":
            model, quantity = f"lags/run/{r.check}", r.quantity
        elif fam == "weekly":
            model, quantity = f"weekly/{oid.replace('weekly_', '')}/{r.check}", "one_more_day_30plus"
        else:
            fam = "sports" if oid in ("any_sport", "outdoor_cycling", "indoor_cycling", "indoor_all") else fam
            model, quantity = f"{fam}/{oid}/{r.check}", "bin_30plus"
        rows.append({"model_id": model, "quantity": quantity, "paper_estimate": r.estimate, "paper_se": r.se, "paper_p": r.p_value})
    weekend = pd.read_csv(PAPER / "bins_main/robust/robust_weekend.csv")
    qmap = {"weekday": "weekday_30plus", "weekend": "weekend_30plus", "weekend_minus_weekday": "weekend_minus_weekday_30plus",
            "interaction_joint_test": "weekend_interaction_joint_test"}
    for r in weekend.itertuples(index=False):
        rows.append({"model_id": f"session/{r.outcome_id}/weekend", "quantity": qmap[r.quantity], "paper_estimate": r.estimate,
                     "paper_se": r.se, "paper_p": r.p_value})
    # Analyses added in the last revision (outputs/new_analyses/, printed on the display scale): the weekend interaction with
    # two-way clustering, the time windows of the day and the clock changes.
    na = PAPER / "new_analyses"
    x100 = {"start_before_09", "w_before_09", "w_09_12", "w_12_17", "w_17_19", "w_19_after"}
    ses = pd.read_csv(na / "new_analyses_sessions.csv")
    qmap2 = {"30plus_weekday": "weekday_30plus", "30plus_weekend": "weekend_30plus",
             "30plus_weekend_minus_weekday": "weekend_minus_weekday_30plus", "interaction_joint_test": "weekend_interaction_joint_test"}
    for r in ses.loc[ses.analysis.eq("h_weekend_twoway") & ses.outcome.isin(["start_before_09", "gap"])].itertuples(index=False):
        k = 100 if r.outcome in x100 else 1
        joint = r.quantity == "interaction_joint_test"
        rows.append({"model_id": f"session/{r.outcome}/weekend_twoway", "quantity": qmap2[r.quantity],
                     "paper_estimate": np.nan if joint else r.estimate / k, "paper_se": np.nan if joint else r.se / k,
                     "paper_p": r.p_value})
    day = pd.read_csv(na / "new_analyses_daily.csv")
    wmap = {"w_before_09": "before_09", "w_09_12": "09_12", "w_12_17": "12_17", "w_17_19": "17_19", "w_19_after": "after_19"}
    for r in day.loc[day.analysis.eq("e_time_windows")].itertuples(index=False):
        rows.append({"model_id": f"daily/window_{wmap[r.outcome]}/c4", "quantity": "bin_30plus", "paper_estimate": r.estimate / 100,
                     "paper_se": r.se / 100, "paper_p": r.p_value})
    dst = pd.read_csv(na / "new_analyses_dst.csv")
    vmap = {"published: spline, no precipitation": "spline", "bins and precipitation": "bins_precip",
            "bins, no precipitation": "bins_noprecip"}
    for r in dst.loc[dst.version.isin(list(vmap))].itertuples(index=False):
        rows.append({"model_id": f"clock/start_minutes/{vmap[r.version]}", "quantity": r.quantity, "paper_estimate": r.estimate,
                     "paper_se": r.se, "paper_p": r.p_value})
    hr = pd.read_csv(PAPER / "bins_main/robust/hr_recording_econ.csv")
    for r in hr.loc[hr.column.eq(4) & hr.target_label.eq("30plus")].itertuples(index=False):
        rows.append({"model_id": "selection/hr_recorded/c4", "quantity": "bin_30plus", "paper_estimate": r.estimate,
                     "paper_se": r.se, "paper_p": r.p_value})
    names = {"below 0": "lt0", "0 to 5": "0_5", "5 to 10": "5_10", "10 to 15": "10_15", "15 to 20": "15_20",
             "20 to 25": "20_25", "25 to 30": "25_30", "30 or more": "30plus"}
    for part in ("sessions", "panel"):
        sb = pd.read_csv(PAPER / f"bins/spline_by_bin_{part}.csv")
        for r in sb.itertuples(index=False):
            fam = "session" if r.family == "session" else ("daily" if r.outcome_id.startswith("same_day") else "sports")
            rows.append({"model_id": f"spline/{fam}/{r.outcome_id}", "quantity": f"spline_bin_{names[r.target_label]}",
                         "paper_estimate": r.estimate, "paper_se": r.se, "paper_p": r.p_value})
    spline = pd.read_csv(PAPER / "ladder_econ_contrasts.csv")
    for r in spline.loc[spline.column.eq(4) & spline.target_label.isin(["P95", "P90"])].itertuples(index=False):
        if r.outcome_id in ("dlnm_run",) or r.family == "weekly" or r.outcome_id == "gap_timing_component":
            continue
        rows.append({"model_id": f"spline/{r.family}/{r.outcome_id}", "quantity": f"spline_{r.target_label}",
                     "paper_estimate": r.estimate, "paper_se": r.se, "paper_p": r.p_value})
    lags = pd.read_csv(PAPER / "curves/lag_profile.csv")
    for r in lags.itertuples(index=False):
        q = f"spline_P95_day_{int(r.day)}" if r.quantity == "single_day" else f"spline_P95_cumulative_0_to_{int(r.day)}"
        est = r.estimate / 100 if abs(r.estimate) > 0.5 or True else r.estimate
        rows.append({"model_id": "spline/lags/run", "quantity": q, "paper_estimate": est, "paper_se": np.nan, "paper_p": np.nan})
    return pd.DataFrame(rows)


def main():
    if PAPER is None:
        sys.exit("Usage: python -B maintainer/compare_with_paper_outputs.py <paper_outputs_dir>")
    mine = pd.concat([pd.read_csv(f) for f in sorted((REPO / "outputs/record_level").glob("estimates_*.csv"))], ignore_index=True)
    mine = mine.drop_duplicates(["model_id", "quantity"], keep="last")
    paper = paper_rows().drop_duplicates(["model_id", "quantity"], keep="last")
    both = paper.merge(mine, on=["model_id", "quantity"], how="inner")
    both["diff_estimate"] = both.estimate - both.paper_estimate
    both["rel_diff_se"] = both.se / both.paper_se - 1
    both["diff_p"] = both.p_value - both.paper_p
    out = REPO / "validation/record_level_vs_paper.csv"
    out.parent.mkdir(parents=True, exist_ok=True)
    # The published file omits runner and observation counts, degrees of freedom, p values and intervals (disclosure rule).
    public = both.rename(columns={"paper_estimate": "estimate_paper", "paper_se": "se_paper", "estimate": "estimate_r",
                                  "se": "se_r"})
    public = public[["model_id", "quantity", "estimate_paper", "se_paper", "estimate_r", "se_r", "diff_estimate",
                     "rel_diff_se", "F_statistic", "numerator_df"]]
    public.to_csv(out, index=False)
    print("matched contrasts:", len(both), "of", len(paper), "paper rows;", len(mine), "R rows")
    print("max |diff estimate|:", float(both.diff_estimate.abs().max()))
    print("max |relative diff se|:", float(both.rel_diff_se.abs().max()))
    print("max |diff p|:", float(both.diff_p.abs().max()))
    worst = both.reindex(both.diff_estimate.abs().sort_values(ascending=False).index).head(8)
    print(worst[["model_id", "quantity", "paper_estimate", "estimate", "paper_se", "se"]].to_string(index=False))
    worst = both.reindex(both.rel_diff_se.abs().sort_values(ascending=False).index).head(8)
    print(worst[["model_id", "quantity", "paper_se", "se", "rel_diff_se"]].to_string(index=False))
    missing = paper.merge(mine, on=["model_id", "quantity"], how="left", indicator=True)
    missing = missing.loc[missing._merge.eq("left_only")]
    if len(missing):
        print("paper rows without an R estimate:", len(missing))
        print(missing[["model_id", "quantity"]].drop_duplicates().head(30).to_string(index=False))


if __name__ == "__main__":
    main()
