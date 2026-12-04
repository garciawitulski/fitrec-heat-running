"""Construct prior ambient heat histories from existing immutable ERA5-Land caches.

Run from the project root: python -B analyses/ambient_heat_history_20261004/code/prepare_history.py
No downloads, cache regeneration, outcome fitting, or changes to existing analyses.
The H2 cohort is imported unchanged; only new private exposure/diagnostic columns are added.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
PROJECT = BASE.parents[1]
BEHAVIOUR = PROJECT / "analyses/heat_behaviour_20261001"
sys.path.insert(0, str(BEHAVIOUR / "code"))
import common as cm
import derive
import run_behaviour as rb
from public_privacy import assert_public, SUPPRESSED_RUNNERS
from project_io import sha256

PRIVATE = BASE / "private"
OUTPUTS = BASE / "outputs"
DOCS = BASE / "docs"
CACHE_PATHS = [PROJECT / f"data/interim/private/stage1c_full_series_{s}.npz"
               for s in ("era5_land", "era5_land_edge")]
SOURCE_SESSIONS = BEHAVIOUR / "private/sessions.parquet"
WINDOWS = (14, 7)
REFERENCE = 20.0
GRID = np.arange(20.0, 28.0001, 0.25)
MIN_BRIDGE = 10
HALF_WINDOW = 2.0
MIN_HISTORY_WIDTH = 5.0


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def dump(path, obj, public=False):
    text = json.dumps(obj, indent=2, default=cm._json_default, allow_nan=False) + "\n"
    if public:
        assert_public(path.relative_to(PROJECT).as_posix(), text)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def file_manifest(paths):
    return {p.relative_to(PROJECT).as_posix(): {"sha256": sha256(p), "bytes": p.stat().st_size}
            for p in paths}


def load_caches():
    """Read, validate and combine the previously built caches without series_index()."""
    index, metadata = {}, []
    for path in CACHE_PATHS:
        with np.load(path, allow_pickle=False) as stored:
            require(set(stored.files) == {"digest", "keys", "firsts", "offsets", "t", "d"},
                    "Unexpected hourly cache schema")
            keys, firsts, offsets = stored["keys"], stored["firsts"], stored["offsets"]
            ts, ds = stored["t"], stored["d"]
            require(keys.ndim == firsts.ndim == offsets.ndim == ts.ndim == ds.ndim == 1,
                    "Hourly cache arrays must be one-dimensional")
            require(len(keys) == len(firsts) == len(offsets) - 1, "Cache record dimensions differ")
            require(offsets[0] == 0 and offsets[-1] == len(ts) == len(ds), "Cache offsets invalid")
            require((np.diff(offsets) > 0).all(), "Cache has empty or reversed intervals")
            require((firsts % 3600 == 0).all(), "Hourly intervals do not start at whole UTC hours")
            require(not np.isinf(ts).any() and not np.isinf(ds).any(), "Infinite cached meteorology")
            for j, key in enumerate(keys.tolist()):
                require(isinstance(key, str) and bool(key), "Cache cell key missing")
                a, b = int(offsets[j]), int(offsets[j + 1])
                index.setdefault(key, []).append((int(firsts[j]), ts[a:b], ds[a:b]))
            metadata.append({"path": path.relative_to(PROJECT).as_posix(),
                             "receipt_set_digest": str(stored["digest"]),
                             "schema": {k: {"dtype": str(stored[k].dtype), "shape": list(stored[k].shape)}
                                        for k in stored.files},
                             "intervals": len(keys), "stored_hour_rows": len(ts)})
    # Overlapping cached intervals must agree, so overlay order cannot change finite temperature.
    overlap_hours = 0
    for intervals in index.values():
        ordered = sorted(intervals, key=lambda v: v[0])
        for j, (first, ts, _) in enumerate(ordered):
            last = first + 3600 * len(ts)
            for nxt, nt, _ in ordered[j + 1:]:
                if nxt >= last:
                    break
                end = min(last, nxt + 3600 * len(nt))
                n = (end - nxt) // 3600
                a = ts[(nxt - first) // 3600:(nxt - first) // 3600 + n]
                b = nt[:n]
                jointly_finite = np.isfinite(a) & np.isfinite(b)
                require(np.array_equal(np.isfinite(a), np.isfinite(b)),
                        "Overlapping caches differ in missingness")
                require(np.allclose(a[jointly_finite], b[jointly_finite], atol=0.001, rtol=0),
                        "Overlapping caches disagree on air temperature")
                overlap_hours += n
    return index, metadata, overlap_hours


def modal_cells(source):
    """Replicate derive.runner_days modal-cell and modal-zone tie rules, without its span filter."""
    required = ["session_hash", "user_hash", "cell_10km", "gps_iana_zone", "canonical_start_utc", "local_date"]
    require(source[required].notna().all().all(), "Modal source fields incomplete")
    require(source.session_hash.is_unique, "Modal source session keys duplicate")
    counts = source.groupby(["user_hash", "cell_10km"]).size().reset_index(name="k")
    modal = (counts.sort_values(["user_hash", "k", "cell_10km"], ascending=[True, False, True])
             .drop_duplicates("user_hash"))
    zones = (source.groupby(["user_hash", "cell_10km"]).gps_iana_zone
             .agg(lambda x: x.mode().iloc[0]).rename("modal_zone").reset_index())
    modal = modal.merge(zones, on=["user_hash", "cell_10km"], validate="one_to_one")
    modal = modal.rename(columns={"cell_10km": "modal_cell", "k": "modal_recorded_sessions"})
    require(modal.user_hash.is_unique, "Modal mapping not one row per runner")
    return modal


def anchor_sessions(original, source, modal):
    out = original.merge(modal, on="user_hash", how="left", validate="many_to_one", sort=False)
    require(out.modal_cell.notna().all() and out.modal_zone.notna().all(), "H2 runner lacks modal mapping")
    here = source[["session_hash", "cell_10km", "gps_iana_zone"]].rename(
        columns={"cell_10km": "recorded_cell", "gps_iana_zone": "recorded_zone"})
    out = out.merge(here, on="session_hash", how="left", validate="one_to_one", sort=False)
    require(out.recorded_cell.notna().all(), "H2 session missing from behavioural source")
    out["history_anchor_date"] = pd.Series(index=out.index, dtype="datetime64[ns]")
    out["history_anchor_start_utc"] = np.nan
    for zone, group in out.groupby("modal_zone", sort=False):
        stamps = pd.to_datetime(group.canonical_start_utc.to_numpy(), unit="s", utc=True)
        local = stamps.tz_convert(zone).tz_localize(None).normalize()
        starts = local.tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
        out.loc[group.index, "history_anchor_date"] = local.to_numpy()
        out.loc[group.index, "history_anchor_start_utc"] = derive.epoch_seconds(starts)
    out["at_modal_cell"] = out.recorded_cell.eq(out.modal_cell)
    out["at_modal_zone"] = out.recorded_zone.eq(out.modal_zone)
    out["same_anchor_date_as_recorded"] = out.history_anchor_date.eq(pd.to_datetime(out.local_date))
    finite = out.history_anchor_start_utc.notna()
    require((out.loc[finite, "history_anchor_start_utc"] <= out.loc[finite, "canonical_start_utc"]).all(),
            "Modal date starts after current session")
    return out


def daily_histories(anchored, index):
    """One hourly read per runner span; calendar-day maxima; shift-then-roll excludes current day."""
    parts = []
    for j, (user, group) in enumerate(anchored.groupby("user_hash", sort=False)):
        require(group.modal_cell.nunique() == group.modal_zone.nunique() == 1, "Unstable modal mapping")
        cell, zone = group.modal_cell.iloc[0], group.modal_zone.iloc[0]
        first = group.history_anchor_date.min() - pd.Timedelta(days=14)
        last = group.history_anchor_date.max()
        days = pd.date_range(first, last, freq="D")
        starts = days.tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
        ends = (days + pd.Timedelta(days=1)).tz_localize(zone, nonexistent="shift_forward", ambiguous="NaT")
        ss, ee = derive.epoch_seconds(starts), derive.epoch_seconds(ends)
        valid_bounds = np.isfinite(ss) & np.isfinite(ee) & (ee > ss)
        hours = derive.day_hours(np.nanmin(ss), np.nanmax(ee))
        require(len(hours) > 0, "Runner span contains no hourly timestamps")
        t, _ = derive.hourly(index, cell, hours)
        expected = np.zeros(len(days), dtype=np.int64)
        finite_hours = np.zeros(len(days), dtype=np.int64)
        daily_max = np.full(len(days), np.nan)
        nonwhole_offset = np.zeros(len(days), dtype=bool)
        for d in np.flatnonzero(valid_bounds):
            hh = derive.day_hours(ss[d], ee[d])
            expected[d] = len(hh)
            require(expected[d] in (23, 24, 25), "Unexpected local-day whole-hour count")
            require((hh >= ss[d]).all() and (hh < ee[d]).all(), "Hour lies outside its local date")
            nonwhole_offset[d] = bool(ss[d] % 3600)
            a = (hh[0] - hours[0]) // 3600
            tt = t[a:a + len(hh)]
            require(len(tt) == len(hh), "Incomplete hourly slice")
            finite_hours[d] = int(np.isfinite(tt).sum())
            if finite_hours[d] == expected[d]:
                daily_max[d] = float(tt.max())
        daily = pd.DataFrame({"user_hash": user, "history_anchor_date": days,
                              "day_start_utc": ss, "day_end_utc": ee,
                              "bounds_valid": valid_bounds, "expected_hours": expected,
                              "finite_temperature_hours": finite_hours,
                              "nonwhole_utc_offset": nonwhole_offset,
                              "daily_max_c": daily_max})
        lagged = daily.daily_max_c.shift(1)
        for k in WINDOWS:
            daily[f"history{k}_c"] = lagged.rolling(k, min_periods=k).mean()
            daily[f"complete_days{k}"] = (lagged.notna().astype(int).rolling(k, min_periods=1).sum()
                                             .fillna(0).astype(int))
        daily["history_first_lag_date"] = days - pd.Timedelta(days=14)
        daily["history_last_lag_date"] = days - pd.Timedelta(days=1)
        parts.append(daily)
        if (j + 1) % 100 == 0:
            print(f"Constructed calendar histories for {j + 1} runners", flush=True)
    panel = pd.concat(parts, ignore_index=True)
    require(not panel.duplicated(["user_hash", "history_anchor_date"]).any(), "Duplicate runner-day keys")
    return panel


def summary(values):
    s = pd.Series(values).dropna()
    if not len(s):
        return {"count": 0}
    q = {f"p{int(x * 100):02d}": float(s.quantile(x)) for x in (.01, .05, .25, .5, .75, .95, .99)}
    return {"count": len(s), "mean": float(s.mean()), "sd": float(s.std()) if len(s) > 1 else None,
            "minimum": float(s.min()), "maximum": float(s.max()), **q}


def rounded_summary(values):
    return {k: round(v, 5) if isinstance(v, float) else v for k, v in summary(values).items()}


def correlation(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) < 2 or np.std(a) == 0 or np.std(b) == 0:
        return None
    return float(np.corrcoef(a, b)[0, 1])


def history_variation(frame, column):
    if not len(frame):
        return {"n_sessions": 0, "n_runners": 0}
    means = frame.groupby("user_hash")[[column, "temp_c_10km"]].transform("mean")
    hh = frame[column] - means[column]
    tt = frame.temp_c_10km - means.temp_c_10km
    return {"n_sessions": len(frame), "n_runners": frame.user_hash.nunique(),
            "history_c": rounded_summary(frame[column]),
            "history_within_runner_sd_c": float(hh.std()) if len(hh) > 1 else None,
            "correlation_with_current_temperature": correlation(frame[column], frame.temp_c_10km),
            "within_runner_correlation_with_current_temperature": correlation(hh, tt)}


def support(sample):
    """Exposure-only display eligibility and history-overlap diagnostics, before any fit."""
    p01, p99 = sample.temp_c_10km.quantile([.01, .99]).to_numpy(float)
    ref = sample.loc[sample.temp_c_10km.between(REFERENCE - HALF_WINDOW, REFERENCE + HALF_WINDOW)]
    ref_users = set(ref.user_hash)
    result = {"status": "EXPOSURE_ONLY_BEFORE_FITTING", "sample_rule": "complete 14-day and 7-day histories",
              "reference_c": REFERENCE, "target_c": [25.0, 28.0],
              "current_temperature_p01_c": float(p01), "current_temperature_p99_c": float(p99),
              "window_half_width_c": HALF_WINDOW, "minimum_runner_bridge": MIN_BRIDGE,
              "minimum_history_overlap_width_c_diagnostic": MIN_HISTORY_WIDTH,
              "history_overlap_rule": "diagnostic only; does not select sample or alter locked model",
              "overall": {str(k): history_variation(sample, f"history{k}_c") for k in WINDOWS},
              "reference_window": {str(k): history_variation(ref, f"history{k}_c") for k in WINDOWS},
              "grid": []}
    for target in GRID:
        win = sample.loc[sample.temp_c_10km.between(target - HALF_WINDOW, target + HALF_WINDOW)]
        bridge = len(ref_users & set(win.user_hash))
        within = bool(p01 <= target <= p99 and p01 <= REFERENCE <= p99)
        row = {"temperature_c": float(target), "n_sessions": len(win), "n_runners": win.user_hash.nunique(),
               "runner_bridge": bridge, "within_current_temperature_p01_p99": within,
               "display_supported": bool(within and bridge >= MIN_BRIDGE), "histories": {}}
        for k in WINDOWS:
            col = f"history{k}_c"
            lo = max(float(ref[col].quantile(.05)), float(win[col].quantile(.05))) if len(ref) and len(win) else None
            hi = min(float(ref[col].quantile(.95)), float(win[col].quantile(.95))) if len(ref) and len(win) else None
            width = max(0.0, hi - lo) if lo is not None else 0.0
            row["histories"][str(k)] = {**history_variation(win, col),
                                         "reference_target_overlap_p05_p95_c": [lo, hi],
                                         "overlap_width_c": width,
                                         "overlap_at_least_5c": bool(width >= MIN_HISTORY_WIDTH)}
        result["grid"].append(row)
    return result


def public_support(value):
    """Runner totals are floors; detailed summaries of windows below 10 runners are suppressed."""
    if isinstance(value, list):
        return [public_support(v) for v in value]
    if not isinstance(value, dict):
        return round(value, 5) if isinstance(value, float) else value
    if "n_runners" in value and 0 < value["n_runners"] < 10:
        return {"n_runners": SUPPRESSED_RUNNERS, "status": "SUPPRESSED_MIN10_RUNNER_RULE"}
    return {k: cm.public_count(v) if k in ("n_runners", "runner_bridge") else public_support(v)
            for k, v in value.items()}


def build_coverage(original, out, daily, source, manifest, overlap_hours):
    complete14 = out.history14_c.notna()
    complete7 = out.history7_c.notna()
    complete = complete14 & complete7
    require(not (complete14 & ~complete7).any(), "Complete 14-day history lacks complete 7-day history")
    masks = {"original_h2": np.ones(len(out), bool), "complete14": complete14,
             "complete7": complete7, "common_model_sample": complete, "missing14": ~complete14}
    totals = {name: {"sessions": int(mask.sum()), "runners": cm.public_count(out.loc[mask, "user_hash"].nunique())}
              for name, mask in masks.items()}
    calendar_required = daily.history_anchor_date < daily.groupby("user_hash").history_anchor_date.transform("max")
    cal = daily.loc[calendar_required]
    expected_distribution = {}
    for n, group in cal.loc[cal.bounds_valid].groupby("expected_hours"):
        expected_distribution[str(int(n))] = {"runner_days": len(group),
                                               "runners": cm.public_count(group.user_hash.nunique())}
    metrics = {}
    for k in WINDOWS:
        metrics[f"history{k}_c_all_available"] = rounded_summary(out[f"history{k}_c"])
        metrics[f"history{k}_c_common_sample"] = rounded_summary(out.loc[complete, f"history{k}_c"])
    nonwhole_runners = cal.loc[cal.nonwhole_utc_offset, "user_hash"].nunique()
    nonwhole_days = int(cal.nonwhole_utc_offset.sum())
    if 0 < nonwhole_runners < 10:
        nonwhole_days = SUPPRESSED_RUNNERS
    result = {"analysis_id": "FITREC-AMBIENT-HEAT-HISTORY-20261004", "created_at_utc": cm.utc_now(),
              "raw_or_original_inputs_modified": False,
              "source_behavioural_sessions": len(source), "sample_flow": totals,
              "original_h2_columns_retained_unchanged": len(original.columns),
              "new_window_definition": "Equal-day mean of daily maxima at runner modal cell in its modal IANA zone; d-14..d-1 or d-7..d-1; all expected whole UTC hours finite for every included calendar day; air temperature only",
              "no_run_day_policy": "Included calendar days irrespective of a recorded run",
              "missing_policy": "No imputation, no partial-window averaging; missing history retained in private session file",
              "calendar_coverage": {"runner_days_needed_before_last_anchor": len(cal),
                                    "runner_days_complete_temperature": int(cal.daily_max_c.notna().sum()),
                                    "runner_days_incomplete_temperature": int(cal.daily_max_c.isna().sum()),
                                    "runner_days_invalid_bounds": int((~cal.bounds_valid).sum()),
                                    "expected_hour_counts": expected_distribution,
                                    "runner_days_with_nonwhole_utc_offset": nonwhole_days,
                                    "runners_with_nonwhole_utc_offset": cm.public_count(nonwhole_runners),
                                    "overlapping_cache_hours_checked": overlap_hours},
              "session_diagnostics": {"at_modal_cell_share": round(float(out.at_modal_cell.mean()), 6),
                                      "at_modal_zone_share": round(float(out.at_modal_zone.mean()), 6),
                                      "same_modal_and_recorded_date_share": round(float(out.same_anchor_date_as_recorded.mean()), 6)},
              "history_distributions": metrics,
              "source_files": manifest,
              "checks": {"one_row_per_original_session": True, "original_columns_bitwise_equal": True,
                         "unique_runner_day_keys": True, "14_and_7_day_sample_identical": True,
                         "current_day_excluded": True, "future_hours_excluded": True,
                         "cache_inputs_sha256_unchanged": True}}
    return result


def write_dictionary(original, source, out, coverage):
    known = {
        "session_hash": "Existing private session linkage key; unique; unchanged; no public values.",
        "user_hash": "Existing private runner grouping key; unchanged; modal mapping, runner fixed effects and clustering.",
        "temp_c_10km": "Current session air temperature in Celsius from original assigned ERA5-Land cell; original H2 exposure unchanged.",
        "hr_lag60": "Mean HR in selected stable-speed two-minute windows, pairing HR at t+60 seconds with speed at t; beats/min; original H2 outcome unchanged.",
        "speed_lag60": "Mean GPS-derived speed over the same paired bins and selected windows; metres/second; unchanged.",
        "prior_recorded_minutes": "Recorded elapsed running minutes from completed History-A events in the original preceding 14-day window; unchanged.",
        "fitness_speed_kmh_28d": "Median prior whole-session GPS speed in the original 28-day window; km/h; unchanged.",
        "canonical_start_utc": "Verified metadata-anchored start, epoch seconds UTC; converted to modal-zone date only for the new exposure anchor.",
        "geo_mean_y": "Existing private session latitude used by original H2 solely for hemisphere of cyclic seasonal controls; unchanged.",
        "local_date": "Existing session-local calendar date at recorded session zone; unchanged and compared with new modal-zone anchor.",
        "local_weekday": "Existing session-local weekday index 0-6; retained; not included in original H2 or new models.",
        "year_month_local": "Existing session-local year-month string; unchanged; not used as new fixed effect.",
        "weekend": "Existing Saturday/Sunday flag; unchanged; not a new control.",
    }
    lines = ["# Ambient heat history data dictionary", "", "Analysis: FITREC-AMBIENT-HEAT-HISTORY-20261004.", "",
             "## Scope and verified documentation", "",
             "This extension reads existing derived inputs. It does not reopen or recode raw FitRec fields. Existing H2 outcomes, exposures, controls and selection remain exactly as returned by `run_behaviour.load_samples()['physio']`. Every original column is preserved; the table below distinguishes analytically used fields from unchanged pass-through fields. No coded-missing conversion is applied.", "",
             "Definitions were checked against `docs/data_dictionary.md`, `data/metadata/documented_schema.csv`, `docs/CLOCK_RESOLUTION.md`, `analyses/functional_form_pf003_20260930/docs/covariate_dictionary.md`, `analyses/unified_cohort_20261001/code/cohort.py`, and the current H2 model code. The source documentation defines ERA5-Land t2m as Kelvin and UTC hourly time. Daily and window constructions are defined by this extension and `derive.day_hours`/`derive.epoch_seconds`.", "",
             "## Existing H2 columns", "", "| Column | Type | Definition and extension role | Missing sessions |", "|---|---|---|---:|"]
    for c in original.columns:
        meaning = known.get(c, "Unchanged inherited H2/cohort column; no new analytical or exposure-construction role. Original derivation remains in cohort.build and Stage 1C/1D code.")
        lines.append(f"| `{c}` | {original[c].dtype} | {meaning} | {int(original[c].isna().sum())} |")
    lines += ["", "## Modal-location input and tie rules", "",
              "Input: `analyses/heat_behaviour_20261001/private/sessions.parquet`. The full current behavioural cohort is used, including sessions outside H2. Each runner's cell is the most frequent `cell_10km`; equal frequencies resolve to the lexicographically first cell, exactly as in `derive.runner_days`. The zone is `gps_iana_zone.mode().iloc[0]` among that runner's sessions in the selected cell. No 60-day minimum span restriction is applied. The modal assignment is estimated from the full observed record; the temperature histories themselves use only preceding calendar dates.", "",
              "| Input column | Definition and role |", "|---|---|",
              "| `session_hash` | Existing unique private session key; one-to-one diagnostic join. |",
              "| `user_hash` | Existing private runner key; many-to-one modal mapping. |",
              "| `cell_10km` | Original validated ERA5-Land assignment under 10 km cap; categorical private cache key; frequency defines modal cell. |",
              "| `gps_iana_zone` | Existing session GPS-assigned IANA zone; modal zone defines prior calendar days. |",
              "| `canonical_start_utc` | Verified start, UTC epoch seconds; no recoding. |",
              "| `local_date` | Existing date at recorded session zone; diagnostic comparison with modal date. |", "",
              f"The input has {len(source)} rows and {len(source.columns)} columns. The six fields above are the complete construction/join subset; other columns are neither selected nor transformed for modal mapping. Source and code SHA-256 values are recorded in `outputs/history_coverage.json`.", "",
              "## Hourly cache schema", "", "| Array | Definition |", "|---|---|",
              "| `keys` | Private assigned-cell key for each stored hourly interval. |",
              "| `firsts` | UTC epoch seconds at first hourly value of each interval. |",
              "| `offsets` | Half-open positions of each interval in concatenated t/d arrays. |",
              "| `t` | Hourly 2 m air temperature, float32 Kelvin; subtract 273.15 for Celsius. |",
              "| `d` | Hourly 2 m dewpoint, float32 Kelvin; read for original schema compatibility, unused in this exposure. |",
              "| `digest` | Private stored receipt-set digest. Cache file SHA-256 separately records immutable input version. |", "",
              "Caches are read directly with `np.load(allow_pickle=False)`; `series_index()` is never called. Original plus already downloaded edge cache are combined. Overlapping finite temperatures and missingness must agree. Native NaN denotes unavailable meteorology; no numeric value is treated as a special missing code.", "",
              "## New session variables", "", "| Column | Definition | Unit / missingness |", "|---|---|",
              "| `history_anchor_date` | Current session UTC start converted to runner modal IANA zone, then local date. | Date; private. |",
              "| `history_anchor_start_utc` | Start of that modal-zone date. Nonexistent midnight shifts forward; ambiguous midnight remains missing. | UTC epoch seconds; private. |",
              "| `history14_c` | Equal-day arithmetic mean of modal-cell daily maximum air temperature on d-14 through d-1. Every day requires all expected whole UTC hours finite. | Celsius; missing if any required day is incomplete. |",
              "| `history7_c` | Same construction on d-7 through d-1. | Celsius; missing if any required day is incomplete. |",
              "| `complete_days14`, `complete_days7` | Number of complete-temperature dates in preceding calendar window. | Integer 0..14 or 0..7. |",
              "| `history_first_lag_date`, `history_last_lag_date` | Dates d-14 and d-1 of primary history. | Date; private. |",
              "| `modal_cell`, `modal_zone`, `modal_recorded_sessions` | Selected private modal assignment and count of source sessions supporting its cell. | Private categorical fields/count. |",
              "| `recorded_cell`, `recorded_zone` | Original session location/zone copied for diagnostic comparison only. | Private categorical fields. |",
              "| `at_modal_cell`, `at_modal_zone`, `same_anchor_date_as_recorded` | Session/modal assignment agreement flags. | Boolean; descriptive only, no restriction. |", "",
              "## Daily file", "",
              "`private/daily_history.parquet` contains one row per runner and date from 14 days before that runner's first H2 anchor through its last H2 anchor. `daily_max_c` is the maximum of every finite hourly air temperature in the day. `expected_hours` counts whole UTC timestamps in [local midnight, next local midnight), using the original ceil-to-whole-hour convention, including half-hour zones. `finite_temperature_hours` records actual coverage, `bounds_valid` records computable day boundaries, and `nonwhole_utc_offset` marks midnights offset from whole UTC hours. Expected counts may be 23, 24 or 25. Rolling histories are computed after shifting daily temperature one date back; thus no anchor-date or later hour enters either history.", "",
              "## Material transformations and sample flow", "",
              f"The existing H2 sample has {len(original)} rows. No input row is dropped from `private/sessions_with_history.parquet`, and all {len(original.columns)} original columns are checked with exact DataFrame equality. Kelvin-to-Celsius conversion and daily/window averaging create new variables only and are fully reversible by rerunning against the recorded input hashes. No imputation, trimming, winsorization or outcome aggregation occurs.", "",
              "Both estimators select the same complete-14-day sample; complete 14 days necessarily implies complete 7 days and this is asserted. The 7-day model is the prespecified window sensitivity. Missingness attrition and pre/post availability are recorded below; support diagnostics do not drop rows.", "",
              "| Stage | Sessions | Runners (floor of 10) |", "|---|---:|---|" ]
    for name, counts in coverage["sample_flow"].items():
        lines.append(f"| {name} | {counts['sessions']} | {counts['runners']} |")
    lines += ["", "Daily/window distributions and exact counts of available/missing daily temperatures are in `outputs/history_coverage.json`; original-column missingness before/after is identical by assertion. All exposure-support diagnostics precede fitting and reside in `outputs/prefit_support.json`; exact support counts and cache metadata remain private.", ""]
    text = "\n".join(lines)
    path = DOCS / "data_dictionary.md"
    assert_public(path.relative_to(PROJECT).as_posix(), text)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def main():
    sources = [SOURCE_SESSIONS, *CACHE_PATHS,
               PROJECT / "data/interim/private/stage1c_full_exposures.parquet",
               PROJECT / "data/interim/private/stage1c_cohort_spatial_candidates.parquet",
               PROJECT / "data/interim/stage1b_sessions.parquet",
               PROJECT / "data/interim/hr_session_audit.parquet",
               PROJECT / "data/interim/private/stage1d_development_outcomes.parquet",
               PROJECT / "data/interim/private/stage1d_confirmation_outcomes.parquet",
               BEHAVIOUR / "code/run_behaviour.py", BEHAVIOUR / "code/derive.py",
               PROJECT / "analyses/unified_cohort_20261001/code/cohort.py"]
    manifest = file_manifest(sources)
    original = rb.load_samples()["physio"]
    require(len(original) == 19350 and original.user_hash.nunique() == 669, "Original H2 population changed")
    require(original.session_hash.is_unique, "Original H2 session key duplicates")
    source = pd.read_parquet(SOURCE_SESSIONS)
    modal = modal_cells(source)
    anchored = anchor_sessions(original, source, modal)
    index, cache_metadata, overlap_hours = load_caches()
    daily = daily_histories(anchored, index)
    joincols = ["user_hash", "history_anchor_date", "history14_c", "history7_c", "complete_days14",
                "complete_days7", "history_first_lag_date", "history_last_lag_date"]
    out = anchored.merge(daily[joincols], on=["user_hash", "history_anchor_date"], how="left",
                         validate="many_to_one", sort=False)
    pd.testing.assert_frame_equal(original, out[original.columns], check_exact=True)
    require(out.complete_days14.notna().all(), "Missing session-to-calendar join")
    require((out.history_last_lag_date < out.history_anchor_date).all(), "Current day entered history")
    require((out.history_first_lag_date == out.history_anchor_date - pd.Timedelta(days=14)).all(),
            "Incorrect first lag date")
    finite_start = out.history_anchor_start_utc.notna()
    require((out.loc[finite_start, "history_anchor_start_utc"] <= out.loc[finite_start, "canonical_start_utc"]).all(),
            "Future exposure date encountered")
    # The d-1 end boundary is the current date start. Test directly for every complete anchor.
    last_days = daily[["user_hash", "history_anchor_date", "day_end_utc"]].rename(
        columns={"history_anchor_date": "history_last_lag_date", "day_end_utc": "last_lag_end_utc"})
    check = out.merge(last_days, on=["user_hash", "history_last_lag_date"], how="left", validate="many_to_one")
    good = check.history14_c.notna()
    require(check.loc[good, "last_lag_end_utc"].notna().all(), "Complete history lacks known final-hour bound")
    require((check.loc[good, "last_lag_end_utc"] <= check.loc[good, "canonical_start_utc"]).all(),
            "A complete window uses future hours")
    require(file_manifest(sources) == manifest, "An original input changed during construction")
    coverage = build_coverage(original, out, daily, source, manifest, overlap_hours)
    sample = out.loc[out.history14_c.notna() & out.history7_c.notna()].reset_index(drop=True)
    require(len(sample) > 0, "No complete histories")
    support_exact = support(sample)
    support_exact["cache_metadata"] = cache_metadata
    support_exact["input_manifest"] = manifest
    support_exact["source_schema"] = {"h2": {c: str(t) for c, t in original.dtypes.items()},
                                      "behaviour": {c: str(t) for c, t in source.dtypes.items()}}
    PRIVATE.mkdir(parents=True, exist_ok=True)
    out.to_parquet(PRIVATE / "sessions_with_history.parquet", index=False)
    daily.to_parquet(PRIVATE / "daily_history.parquet", index=False)
    dump(PRIVATE / "support_exact.json", support_exact)
    public = public_support({k: v for k, v in support_exact.items()
                             if k not in ("cache_metadata", "input_manifest", "source_schema")})
    dump(OUTPUTS / "history_coverage.json", coverage, public=True)
    dump(OUTPUTS / "prefit_support.json", public, public=True)
    write_dictionary(original, source, out, coverage)
    print(json.dumps({"status": "HISTORY_PREPARED", "original_sessions": len(original),
                      "complete14_sessions": len(sample), "complete7_sessions": int(out.history7_c.notna().sum()),
                      "complete14_runners": cm.public_count(sample.user_hash.nunique()),
                      "daily_rows": len(daily), "all_original_columns_unchanged": True,
                      "all_input_sha256_unchanged": True,
                      "supported_grid_points": sum(r["display_supported"] for r in support_exact["grid"])}), flush=True)


if __name__ == "__main__":
    main()
