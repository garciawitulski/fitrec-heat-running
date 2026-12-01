#!/usr/bin/env python3
"""Assemble data/aggregate/ and data/published/ from the record-level outputs (maintainer only).

Inputs
  <record_level_output_dir>  the files written by record_level/R/01_models.R (outputs/record_level/): aggregate/models_*,
                             moments_*, cross_*, spline_bins_*, descriptives_* and lee_bounds.csv;
  <paper_dir>                the manuscript directory: manuscript/numbers.tex and numbers_pvalues.tex (the printed numbers),
                             manuscript/manuscript_blind.tex and supplement.tex (the text) and tables/*.tex;
  <earlier_figures>          optional: data/published/figures/ of the earlier version of this repository (tag v1.0; Figure 1
                             series), copied only when given.

Disclosure rule. Counts of observations are released as floors to the nearest ten below. Runner counts are released as an
interval: the floor to the nearest ten below and the smaller of that floor plus nine and the size of the parent cohort (820
runners with sessions, also for the clock-change models, and 729 runners in the daily panel). The scripts compute t-based
p values and confidence limits at both ends of the interval. Every temperature term of every model is supported by at least
ten runners (checked here).

Models with runner-by-year-month effects (specification `ym`) are still in the part files of the earlier version but are not
reported in the paper; they are left out of data/aggregate/.

Usage: python maintainer/assemble_aggregate.py <record_level_output_dir> <paper_dir> [<earlier_figures>]
"""
import re
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
AGG = REPO / "data/aggregate"
PUB = REPO / "data/published"
PARENT = {"session": 820, "clock": 820, "daily": 729, "sports": 729, "lags": 729, "weekly": 729, "selection": 729}


def floor10(x):
    return (pd.to_numeric(x) // 10 * 10).astype("int64")


def combine(src, prefix):
    files = sorted(src.glob(f"{prefix}_*.csv"))
    if not files:
        raise SystemExit(f"no {prefix}_*.csv in {src}")
    return pd.concat([pd.read_csv(f) for f in files], ignore_index=True)


def aggregate(src):
    AGG.mkdir(parents=True, exist_ok=True)
    models = combine(src / "aggregate", "models").drop_duplicates("model_id", keep="last")
    models = models.loc[~models.model_id.str.endswith("/ym")].reset_index(drop=True)   # not reported in the paper
    if models.min_runners_per_term.min() < 10:
        raise SystemExit("a temperature term is supported by fewer than ten runners")
    parent = models.family.map(PARENT)
    if parent.isna().any() or (models.runners > parent).any():
        raise SystemExit("unknown family or runner count above the parent cohort")
    models["observations_at_least"] = floor10(models.observations)
    models["runners_at_least"] = floor10(models.runners)
    models["runners_at_most"] = np.minimum(models.runners_at_least + 9, parent).astype("int64")
    assert ((models.runners >= models.runners_at_least) & (models.runners <= models.runners_at_most)).all()
    models["second_clusters"] = models.dates.where(models.two_way).astype("Int64")   # calendar dates or weeks, two-way only
    keep = ["model_id", "family", "outcome", "specification", "scale", "terms", "observations_at_least", "runners_at_least",
            "runners_at_most", "second_clusters", "two_way", "outcome_mean", "note"]
    models = models[keep].sort_values("model_id").reset_index(drop=True)
    models.to_csv(AGG / "models.csv", index=False, float_format="%.17g")
    moments = combine(src / "aggregate", "moments")
    moments = moments.loc[moments.model_id.isin(models.model_id) & moments.matrix.isin(["A", "b", "M", "V"])]
    moments = moments.drop_duplicates(["model_id", "matrix", "row", "col"], keep="last")
    two_way = set(models.loc[models.two_way, "model_id"])
    assert set(moments.loc[moments.matrix.eq("V"), "model_id"]) == two_way
    moments.to_csv(AGG / "moments.csv", index=False, float_format="%.17g")
    cross = combine(src / "aggregate", "cross").drop_duplicates(["model_1", "model_2", "row", "col"], keep="last")
    cross.to_csv(AGG / "cross_moments.csv", index=False, float_format="%.17g")
    bins = combine(src / "aggregate", "spline_bins").drop_duplicates(["model_id", "bin"], keep="last")
    bins["observations_at_least"] = floor10(bins.observations)
    bins.drop(columns=["observations"]).to_csv(AGG / "spline_bins.csv", index=False, float_format="%.17g")
    desc = combine(src / "aggregate", "descriptives")
    # Released counts of the clock-change models (floors of models.csv), quoted in the text.
    clock = [{"table": "clock", "bin": r.model_id.split("/")[-1], "quantity": q, "value": getattr(r, f)}
             for r in models.loc[models.family.eq("clock")].itertuples()
             for q, f in (("sessions_at_least", "observations_at_least"), ("runners_at_least", "runners_at_least"))]
    desc = pd.concat([desc, pd.DataFrame(clock)], ignore_index=True)
    desc.to_csv(AGG / "descriptives.csv", index=False, float_format="%.17g")
    lee = pd.read_csv(src / "lee_bounds.csv")
    lee.to_csv(AGG / "lee_bounds.csv", index=False, float_format="%.17g")
    print("models", len(models), "| moment rows", len(moments), "| cross rows", len(cross), "| spline bins", len(bins),
          "| descriptives", len(desc), "| Lee rows", len(lee))
    print(models.groupby("family")[["runners_at_least", "runners_at_most"]].agg(["min", "max"]))


# ---------------------------------------------------------------- printed values of the paper

def cell_parts(text):
    """Split a printed cell into the displayed value and its stars; stacked cells hold the value and the standard error."""
    text = text.strip()
    m = re.match(r"\\begin\{tabular\}\[t\]\{@\{\}c@\{\}\}(.*)\\\\\[-1pt\](.*)\\end\{tabular\}$", text)
    if m:
        return [("estimate", m.group(1)), ("se", m.group(2))]
    return [(None, text)]


def clean(text):
    text = re.sub(r"\\tnote\{[a-z]\}", "", text)
    return text.replace("\\quad ", "  ").replace("\\ms", "m/s").replace("\\%", "%").replace("\\,", " ").strip()


def stars_of(value):
    m = re.search(r"\$\^\{(\*+)\}\$", value)
    return (m.group(1) if m else ""), re.sub(r"\$\^\{\*+\}\$", "", value).strip()


# Rows that print the number of observations or runners of each column. The aggregate files release these counts as floors
# (data/aggregate/models.csv), so the exact counts printed under Tables 1 to 3 are not compared; the floors printed in
# Table S4 are.
COUNT_ROWS = {"Runs", "Runners", "Runner-days", "distributed-lag model", "Runner-weeks"}


def is_count_row(label, parts):
    return label.strip() in COUNT_ROWS and all(re.fullmatch(r"[0-9,]+", p) for p in parts if p)


def parse_table(name, tex):
    head_part, rest = tex.split("\\midrule", 1)
    body = rest.split("\\bottomrule", 1)[0]
    first = re.search(r"^\\multicolumn.*\\textit\{([^}]*)\}", head_part, flags=re.M)
    rows, panel, label, order = [], (clean(first.group(1)) if first else ""), None, 0
    for raw in body.split("\n"):
        line = raw.strip()
        if line.startswith("\\multicolumn") and "textit" in line:
            panel = clean(re.search(r"\\textit\{([^}]*)\}", line).group(1))
            continue
        if not line.endswith("\\\\") or "fixed effects" in line or line.startswith("Runs;") or "[b]" in line:
            continue
        parts = [p.strip() for p in line[:-2].split("&")]
        if parts[0] and name != "tableS4" and is_count_row(clean(parts[0]), parts[1:]):
            continue
        if parts[0]:
            label, kind = clean(parts[0]), "estimate"
            order += 1
        else:
            kind = "se"
        for j, value in enumerate(parts[1:], start=1):
            for sub_kind, sub in cell_parts(value):
                k = sub_kind or kind
                star, plain = stars_of(sub)
                rows.append({"table": name, "panel": panel, "row_order": order, "row": label, "column": j, "kind": k,
                             "printed": plain, "stars": star})
    return rows


def parse_descriptives(tex, name="tableS1"):
    body = tex.split("\\midrule", 1)[1].split("\\bottomrule", 1)[0]
    header = ["n", "percent", "mean", "sd", "median", "q1", "q3"]
    rows, panel, order = [], "", 0
    for raw in body.split("\n"):
        line = raw.strip()
        if line.startswith("\\multicolumn"):
            panel = clean(re.search(r"\\textit\{([^}]*)\}", line).group(1))
            panel = panel.replace("$\\geq$", "≥")
            continue
        if not line.endswith("\\\\"):
            continue
        parts = [p.strip() for p in line[:-2].split("&")]
        order += 1
        label = clean(parts[0]).replace("$\\geq$", "≥").replace("°C", "°C")
        for j, value in enumerate(parts[1:]):
            rows.append({"table": name, "panel": panel, "row_order": order, "row": label, "column": j + 1,
                         "statistic": header[j], "printed": value})
    return rows


def published(paper, earlier_figures=None):
    PUB.mkdir(parents=True, exist_ok=True)
    # Every number printed in the text of the paper (main text and supplement), from the macro files of the manuscript.
    text = "".join((paper / f"manuscript/{f}").read_text(encoding="utf-8") for f in ("manuscript_blind.tex", "supplement.tex"))
    used = set(re.findall(r"\\([A-Za-z]+)\{\}", text))
    rows = []
    for f in ("numbers.tex", "numbers_pvalues.tex"):
        macros = (paper / f"manuscript/{f}").read_text(encoding="utf-8")
        rows += [{"macro": m.group(1), "printed": m.group(3)}
                 for m in re.finditer(r"\\newcommand\{\\([A-Za-z]+)\}\{\\(fixed|pv|pend)\{([^}]*)\}\}", macros)
                 if m.group(1) in used]
    pd.DataFrame(rows).to_csv(PUB / "numbers.csv", index=False)
    cells = []
    for name, file in (("table1", "table1_sessions"), ("table2", "table2_panel"), ("table3", "table3_activities"),
                       ("tableS2", "tableS2_weather"), ("tableS3", "tableS3_robustness"), ("tableS4", "tableS4_dst")):
        cells += parse_table(name, (paper / f"tables/{file}.tex").read_text(encoding="utf-8"))
    cells = pd.DataFrame(cells)
    cells.to_csv(PUB / "table_cells.csv", index=False)
    s1 = pd.DataFrame(parse_descriptives((paper / "tables/tableS1_descriptives.tex").read_text(encoding="utf-8")))
    s1.to_csv(PUB / "tableS1_cells.csv", index=False)
    if earlier_figures is not None:
        figs = PUB / "figures"
        figs.mkdir(exist_ok=True)
        for src, dst in (("figure2_hourly.csv", "figure1_hourly.csv"), ("figure2_daily_temperature.csv", "figure1_session_temperature.csv"),
                         ("figure2_daily_participation.csv", "figure1_daily_runs.csv")):
            shutil.copyfile(earlier_figures / src, figs / dst)
    print("numbers", len(rows), "| table cells", len(cells), "| Table S1 cells", len(s1))
    print(cells.groupby(["table", "kind"]).size().unstack(fill_value=0))


if __name__ == "__main__":
    aggregate(Path(sys.argv[1]))
    published(Path(sys.argv[2]), Path(sys.argv[3]) if len(sys.argv) > 3 else None)
