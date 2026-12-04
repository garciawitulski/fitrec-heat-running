"""Stage 1C-Cohort static land-mask preflight; never acquire cohort time series or read HR values.

All selection flags and reference-segment counts are frozen Stage 1B inputs.
Candidate assignments remain private, separate, reversible diagnostic artifacts.
Finite meteorological availability is UNKNOWN throughout this module.
"""
from __future__ import annotations

from datetime import datetime, timezone
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

from empirical_common import write_parquet
from project_io import PROJECT, install_write_guard, output_path, sha256, utc_now, write_json, write_text
from public_privacy import (DISTANCE_CATEGORIES, LAND_BOUNDS, LAND_CATEGORIES, MIN_PUBLIC_RUNNERS, SUPPRESSED_RUNNERS,
                            distance_category, gated_category_counts,
                            land_category, runner_gated)
from stage1b_weather import CLOCK, SESSIONS, cell_coordinates, eligible_candidates

SUMMARY = "outputs/audit/stage1c_cohort_spatial_preflight.json"
DOC = "docs/STAGE1C_COHORT_SPATIAL_PREFLIGHT.md"
PRIVATE = "data/interim/private/stage1c_cohort_spatial_candidates.parquet"
PROVENANCE = "data/interim/private/stage1c_cohort_spatial_provenance.json"
ROUTES = "data/interim/stage1b_route_assignments.parquet"
FREEZE = "outputs/audit/stage1b_route_freeze.json"
FLOW = "outputs/audit/stage1b_route_flow.csv"
LIMITS = (10, 20, 30)
LAND_THRESHOLD = .5
STRATA = (
    "all_eligible_HR_history", "outcome_eligible_B", "reference_segment_contributors_B",
    "provisional_geometry_families_B", "geometric_repeated_families_B",
    "reference_in_geometric_repeated_families_B", "strict_stable_repeated_route_intersection_B",
)
EXPECTED = dict(zip(STRATA, (115036, 76354, 20817, 76350, 29596, 9088, 6906)))
PROJECTED = ["session_hash", "user_hash", "source_row_order", "clock_eligible", "event_main_keep",
             "screen_eligible", "flow_B_repaired", "canonical_start_utc", "canonical_end_utc",
             "geo_mean_y", "geo_mean_x", "reference_segments"]


def classify_mask(values):
    values = np.asarray(values, dtype=float)
    if not np.isfinite(values).all() or (values < 0).any() or (values > 1).any():
        raise ValueError("Land-sea mask must be finite on [0, 1]")
    return {"land": values > LAND_THRESHOLD, "marine": values <= LAND_THRESHOLD,
            "continuous_coastal": (values > 0) & (values < 1)}


def haversine_km(latitude, longitude, candidate_latitude, candidate_longitude):
    """Original stored GPS representative to cell center, including wrap.

    Legacy geo_mean fields contain coordinate-wise medians of valid repaired
    GPS points, as verified from stage1b_process_signals.geometry.
    """
    lat = np.radians(np.asarray(latitude, dtype=float))
    dest = np.radians(np.asarray(candidate_latitude, dtype=float))
    dy = dest - lat
    dx = np.radians((np.asarray(candidate_longitude)-np.asarray(longitude)+180) % 360-180)
    term = np.sin(dy/2)**2 + np.cos(lat)*np.cos(dest)*np.sin(dx/2)**2
    return 6371.0088 * 2*np.arcsin(np.sqrt(np.clip(term, 0, 1)))


def route_flags(frame, assignments, route_column, minimum_repeats):
    """Reconstruct both intersections explicitly, with frozen IDs and no refit."""
    keys = ["session_hash", "user_hash", "source_row_order"]
    if frame.session_hash.duplicated().any() or assignments.session_hash.duplicated().any():
        raise ValueError("Duplicate session key")
    if assignments[keys+[route_column]].isna().any().any():
        raise ValueError("Incomplete frozen route assignment")
    merged = frame.merge(assignments[keys+[route_column]].rename(columns={route_column: "family_id"}),
                         on=keys, how="left", validate="one_to_one")
    if int(merged.family_id.notna().sum()) != len(assignments):
        raise ValueError("Frozen route keys do not reconcile to sessions")
    geometry = merged.family_id.notna()
    if not merged.loc[geometry, "screen_eligible"].eq(True).all():
        raise ValueError("Geometry assignment outside frozen outcome screen")
    counts = merged.reference_segments.to_numpy(float)
    if not np.isfinite(counts).all() or (counts < 0).any() or (counts % 1 != 0).any():
        raise ValueError("Reference segment counts must be finite nonnegative integers")
    # The stored family IDs are globally unique, but include runner explicitly
    # to fail safely if a future format uses within-runner labels.
    grouped = merged.loc[geometry].groupby(["user_hash", "family_id"], observed=True)
    merged["geometry_repeat_count"] = 0
    merged["stable_repeat_count"] = 0
    merged.loc[geometry, "geometry_repeat_count"] = grouped.family_id.transform("size").to_numpy()
    merged.loc[geometry, "stable_repeat_count"] = grouped.reference_segments.transform(lambda x: x.gt(0).sum()).to_numpy()
    stable = merged.reference_segments.gt(0) & merged.screen_eligible
    repeated = geometry & merged.geometry_repeat_count.ge(minimum_repeats)
    merged["outcome_eligible_B"] = merged.screen_eligible
    merged["reference_segment_contributors_B"] = stable
    merged["provisional_geometry_families_B"] = geometry
    merged["geometric_repeated_families_B"] = repeated
    merged["reference_in_geometric_repeated_families_B"] = repeated & stable
    merged["strict_stable_repeated_route_intersection_B"] = stable & geometry & merged.stable_repeat_count.ge(minimum_repeats)
    return merged


def load_cohort():
    inputs = {"sessions": SESSIONS, "clock": CLOCK, "routes": ROUTES,
              "route_freeze": FREEZE, "route_flow": FLOW,
              "weather_summary": "outputs/audit/stage1b_weather_summary.json",
              "route_config": "config/stage1b.yaml",
              "geometry_definition_code": "src/python/stage1b_process_signals.py",
              "route_accounting_definition_code": "src/python/stage1b_routes.py"}
    before = {name: sha256(output_path(path)) for name, path in inputs.items()}
    freeze = json.loads(output_path(FREEZE).read_text())
    if not freeze["diagnostic_reference_frozen"] or freeze["status"] != "PROVISIONAL_FAMILY_REFERENCE_ONLY":
        raise ValueError("Missing explicit frozen diagnostic route reference")
    if (before["sessions"] != freeze["inputs"]["sessions_sha256"]
            or before["routes"] != freeze["inputs"]["route_assignments_sha256"]):
        raise ValueError("Session or route input differs from frozen reference")
    column = (f"{freeze['algorithm']}_d{int(round(freeze['distance_relative_difference_max']*100)):02d}"
              f"_e{int(freeze['endpoint_distance_m_max'])}_j{int(round(freeze['jaccard_min']*100)):02d}")
    frame = pd.read_parquet(output_path(SESSIONS), columns=PROJECTED)
    for flag in ("clock_eligible", "event_main_keep", "screen_eligible", "flow_B_repaired"):
        if frame[flag].isna().any() or not frame[flag].isin([True, False]).all():
            raise ValueError("Missing or invalid eligibility flag")
    if not frame.screen_eligible.equals(frame.flow_B_repaired):
        raise ValueError("Frozen outcome screen differs from B flow")
    clock = pd.read_parquet(output_path(CLOCK), columns=["session_hash", "user_hash", "hr_minus_metadata_start_seconds"])
    frame = frame.merge(clock.rename(columns={"user_hash": "clock_user_hash"}), on="session_hash", how="left", validate="one_to_one")
    if not frame.user_hash.eq(frame.clock_user_hash).all():
        raise ValueError("Clock user linkage differs")
    candidate, canonical_counts = eligible_candidates(frame)
    lower = datetime(1990, 1, 1, tzinfo=timezone.utc).timestamp()
    upper = datetime(2027, 1, 1, tzinfo=timezone.utc).timestamp()
    cutoff = min(datetime.now(timezone.utc).timestamp(), upper)
    geography = np.isfinite(frame.geo_mean_y) & np.isfinite(frame.geo_mean_x) & frame.geo_mean_y.abs().le(90) & frame.geo_mean_x.abs().le(180)
    span = (np.isfinite(frame.canonical_start_utc) & np.isfinite(frame.canonical_end_utc)
            & frame.canonical_start_utc.ge(lower) & frame.canonical_start_utc.lt(upper)
            & frame.canonical_end_utc.le(cutoff) & frame.canonical_end_utc.gt(frame.canonical_start_utc)
            & (frame.canonical_end_utc-frame.canonical_start_utc).le(1440*60))
    history_mask = frame.clock_eligible & frame.event_main_keep & geography & span
    if int(history_mask.sum()) != canonical_counts["clock_deduplicated_geolocated_HR_history_sessions"]:
        raise ValueError("History mask differs from canonical weather rule")
    if not set(candidate.session_hash).issubset(set(frame.loc[history_mask, "session_hash"])):
        raise ValueError("Outcome candidates are not nested within history set")
    assignments = pd.read_parquet(output_path(ROUTES), columns=["session_hash", "user_hash", "source_row_order", column])
    frame = route_flags(frame, assignments, column, freeze["minimum_geometric_repeats"])
    frame["all_eligible_HR_history"] = history_mask.to_numpy()
    history = frame.loc[frame.all_eligible_HR_history].copy().reset_index(drop=True)
    history["rounded_latitude"], history["rounded_longitude"], history["cell_key"] = cell_coordinates(history.geo_mean_y, history.geo_mean_x)
    for stratum, expected in EXPECTED.items():
        if int(history[stratum].sum()) != expected:
            raise ValueError("Frozen sample count drift in " + stratum)
    if (history.user_hash.nunique() != 862 or (~history.screen_eligible).sum() != 38682
            or history.cell_key.nunique() != 5723):
        raise ValueError("Historical weather population reference drift")
    flow = pd.read_csv(output_path(FLOW))
    row = flow.loc[(flow.flow == "B") & (flow.assignment_scope == "fitted_on_B")
                   & (flow.algorithm == freeze["algorithm"])
                   & flow.minimum_repeats.eq(freeze["minimum_geometric_repeats"])]
    if len(row) != 1:
        raise ValueError("Frozen flow reference is ambiguous")
    row = row.iloc[0]
    reconciliation = {"geometry_sessions": "provisional_geometry_families_B",
                      "geometric_repeated_sessions": "geometric_repeated_families_B",
                      "all_stable_sessions": "reference_segment_contributors_B",
                      "geometric_repeat_stable_intersection_sessions": "reference_in_geometric_repeated_families_B",
                      "strict_stable_repeat_sessions": "strict_stable_repeated_route_intersection_B"}
    for old, new in reconciliation.items():
        if int(row[old]) != int(history[new].sum()):
            raise ValueError("Existing route flow mismatch for " + old)
    if history.loc[history.strict_stable_repeated_route_intersection_B, "family_id"].nunique() != int(row.strict_stable_repeated_clusters):
        raise ValueError("Strict repeated family count mismatch")
    return history, {"source_paths": inputs, "source_sha256": before,
                     "canonical_history_counts": canonical_counts,
                     "route_column": column, "route_freeze": freeze,
                     "eligibility_cutoff_utc": datetime.fromtimestamp(cutoff, timezone.utc).isoformat(),
                     "sample_flow_reconciliation": {old: int(row[old]) for old in reconciliation},
                     "history_runners": int(history.user_hash.nunique())}


def assign_group(original_latitudes, original_longitudes, neighbours, max_ring):
    """Retain central land; otherwise distance-first nearest land within ring.

    Neighbours carry only the static mask. Meteorological finite status is never
    inferred. The stable tie order is candidate latitude then wrapped longitude.
    """
    candidates = pd.DataFrame(neighbours).copy()
    required = {"candidate_latitude", "candidate_longitude", "lsm", "ring"}
    if required - set(candidates):
        raise ValueError("Neighbourhood schema incomplete")
    if candidates.duplicated(["candidate_latitude", "candidate_longitude"]).any():
        raise ValueError("Repeated candidate grid center")
    central = candidates.loc[candidates.ring.eq(0)]
    if len(central) != 1:
        raise ValueError("Exactly one central grid cell is required")
    classify_mask(candidates.lsm)
    n = len(original_latitudes)
    central_lsm = float(central.iloc[0].lsm)
    if central_lsm > LAND_THRESHOLD:
        valid = central
    else:
        valid = candidates.loc[candidates.ring.le(1) & candidates.lsm.gt(LAND_THRESHOLD)]
        if valid.empty and max_ring == 2:
            valid = candidates.loc[candidates.ring.eq(2) & candidates.lsm.gt(LAND_THRESHOLD)]
    valid = valid.sort_values(["candidate_latitude", "candidate_longitude"], kind="stable").reset_index(drop=True)
    result = {"central_lsm": np.full(n, central_lsm),
              "candidate_latitude": np.full(n, np.nan), "candidate_longitude": np.full(n, np.nan),
              "candidate_lsm": np.full(n, np.nan), "candidate_ring": np.full(n, -1, dtype=int),
              "distance_km": np.full(n, np.nan), "delta_latitude": np.full(n, np.nan),
              "wrapped_delta_longitude": np.full(n, np.nan), "reassignment": np.zeros(n, bool)}
    if valid.empty:
        return result
    distances = haversine_km(np.asarray(original_latitudes)[:, None], np.asarray(original_longitudes)[:, None],
                            valid.candidate_latitude.to_numpy()[None, :], valid.candidate_longitude.to_numpy()[None, :])
    selected = valid.iloc[np.argmin(distances, axis=1)].reset_index(drop=True)
    result.update({"candidate_latitude": selected.candidate_latitude.to_numpy(),
                   "candidate_longitude": selected.candidate_longitude.to_numpy(),
                   "candidate_lsm": selected.lsm.to_numpy(), "candidate_ring": selected.ring.to_numpy(int),
                   "distance_km": np.min(distances, axis=1),
                   "delta_latitude": selected.candidate_latitude.to_numpy()-np.asarray(original_latitudes),
                   "wrapped_delta_longitude": (selected.candidate_longitude.to_numpy()-np.asarray(original_longitudes)+180) % 360-180,
                   "reassignment": selected.ring.to_numpy() != 0})
    return result


def evaluate_cohort(history, neighbourhood_function):
    result = history[["session_hash", "user_hash", "source_row_order", "geo_mean_y", "geo_mean_x",
                      "rounded_latitude", "rounded_longitude", "cell_key", "family_id", "reference_segments", *STRATA]].copy()
    for ring in (1, 2):
        prefix = f"ring{ring}_"
        for name in ("candidate_latitude", "candidate_longitude", "candidate_lsm", "candidate_ring", "distance_km",
                     "delta_latitude", "wrapped_delta_longitude", "reassignment"):
            result[prefix+name] = False if name == "reassignment" else np.nan
    result["central_lsm"] = np.nan
    for _, indices in history.groupby("cell_key", sort=False).groups.items():
        group = history.loc[indices]
        first = group.iloc[0]
        neighbours = neighbourhood_function(float(first.geo_mean_y), float(first.geo_mean_x),
                                           float(first.rounded_latitude), float(first.rounded_longitude), max_ring=2)
        for ring in (1, 2):
            selected = assign_group(group.geo_mean_y.to_numpy(), group.geo_mean_x.to_numpy(), neighbours, ring)
            result.loc[indices, "central_lsm"] = selected.pop("central_lsm")
            for name, values in selected.items():
                result.loc[indices, f"ring{ring}_"+name] = values
    classify_mask(result.central_lsm)
    return result


PRIMARY_CAP = 10
POPULATIONS = (
    ("outcome_eligible_B", "All repaired, deduplicated sessions"),
    ("reference_segment_contributors_B", "Sessions with the reference segment"),
    ("provisional_geometry_families_B", "Sessions in provisional geometric families"),
    ("strict_stable_repeated_route_intersection_B", "Strict stable repeated-route sessions"),
)
SUPPLEMENTARY = ("all_eligible_HR_history", "Exposure history needed for prior heat dose (outcome and non-outcome sessions)")
PUBLIC_CSV = "outputs/audit/stage1c_cohort_spatial_preflight_public.csv"
REPORT = "reports/stage1c_cohort_spatial_preflight.html"
DECISION = "STAGE1C_COHORT_PREFLIGHT_DECISION.md"
PRIVATE_DISTRIBUTION = "data/interim/private/stage1c_cohort_preflight_exact.json"
PILOT_DECISION = "outputs/audit/stage1c_pilot_decision.json"
QUANTILES = (0, .05, .1, .25, .5, .75, .9, .95, .99, 1)


def assignment(part, cap, ring=1):
    """Predeclared land-aware rule on the static mask: central land retained, else nearest land in 3x3."""
    distance = part[f"ring{ring}_distance_km"]
    assignable = distance.notna() & distance.le(cap)
    reassigned = assignable & part[f"ring{ring}_reassignment"].astype(bool)
    return assignable, reassigned


def percent(mask):
    return round(100 * float(np.mean(mask)), 1) if len(mask) else None


def gated_percent(mask, gated_cell):
    """A share derived from a suppressed count is suppressed as well."""
    return percent(mask) if not isinstance(gated_cell, str) else SUPPRESSED_RUNNERS


def protect_total(table, hide):
    """When a table's total equals a suppressed count, suppress its smallest non-zero cell as well."""
    if not hide or any(isinstance(v, str) for v in table.values()):
        return table
    nonzero = [(v, k) for k, v in table.items() if v]
    if not nonzero:
        return table
    out = dict(table)
    out[min(nonzero)[1]] = SUPPRESSED_RUNNERS
    return out


def floor_bound(value):
    """0.5-point floor; a floor of 100 would state the exact value, so it becomes >=99.5."""
    return f">={min(np.floor(value * 2) / 2, 99.5):.1f}"


def small(runners):
    return 0 < runners < MIN_PUBLIC_RUNNERS


def coverage_percent(part, cap, ring=1, reference=None):
    """Coverage published exactly only if the unassignable set and the set rescued relative to `reference`
    (a smaller cap or the primary search) each pool 0 or >=10 runners; otherwise a 0.5-point floor."""
    assignable, _ = assignment(part, cap, ring)
    hidden = small(part.user_hash[~assignable].nunique())
    if reference is not None:
        base, _ = assignment(part, *reference)
        hidden = hidden or small(part.user_hash[assignable & ~base].nunique())
    value = 100 * float(assignable.mean())
    return floor_bound(value) if hidden else round(value, 1)


def wilson(successes, n, z=1.959964):
    if not n:
        return None, None
    p = successes / n
    centre = (p + z * z / (2 * n)) / (1 + z * z / n)
    half = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n)
    return max(0.0, centre - half), min(1.0, centre + half)


def pilot_coastal_missing_rate():
    """Provider-missing share of coastal/mixed land cells (0.5<lsm<0.75) observed in the pilot neighbourhoods (private)."""
    cells = pd.read_parquet(output_path("data/interim/private/stage1c_failure_diagnosis_cells.parquet"),
                            columns=["candidate_latitude", "candidate_longitude", "lsm", "weather_observed", "all_joint_nan"])
    observed = cells.loc[cells.weather_observed].drop_duplicates(["candidate_latitude", "candidate_longitude"])
    band = observed.loc[observed.lsm.gt(LAND_THRESHOLD) & observed.lsm.lt(LAND_BOUNDS[1])]
    missing = int(band.all_joint_nan.sum())
    low, high = wilson(missing, len(band))
    dominant = observed.loc[observed.lsm.ge(LAND_BOUNDS[1])]
    return {"coastal_land_cells": int(len(band)), "coastal_land_missing": missing,
            "rate": missing / len(band) if len(band) else None, "wilson95": [low, high],
            "land_dominant_cells": int(len(dominant)), "land_dominant_missing": int(dominant.all_joint_nan.sum())}


def gated_sets(groups):
    """{label: (count, runner set)} -> runner-gated public counts and exact private counts."""
    counts = {label: int(count) for label, (count, _) in groups.items()}
    return runner_gated(counts, {label: len(runners) for label, (_, runners) in groups.items()}), counts


def gated_runner_counts(groups, total=None):
    """{label: runner set} -> runner counts, published only when the count and its complement
    (total minus count) each pool 0 or >=10 runners."""
    counts = {label: len(runners) for label, runners in groups.items()}
    public = runner_gated(counts, counts)
    if total is not None:
        for label, count in counts.items():
            if small(total - count):
                public[label] = SUPPRESSED_RUNNERS
    return public, counts


def cell_classes(part, cap):
    """Classify each nominal cell once: land retained, or marine reassigned for all/some/none of its sessions."""
    assignable, _ = assignment(part, cap)
    frame = part.assign(assignable=assignable)
    classes = {"retained_land_cells": [], "reassigned_all_sessions_cells": [],
               "partially_assignable_cells": [], "unassignable_cells": []}
    for cell, group in frame.groupby("cell_key", sort=False):
        if float(group.central_lsm.iloc[0]) > LAND_THRESHOLD:
            key = "retained_land_cells"
        elif group.assignable.all():
            key = "reassigned_all_sessions_cells"
        elif group.assignable.any():
            key = "partially_assignable_cells"
        else:
            key = "unassignable_cells"
        classes[key].append(set(group.user_hash))
    return {k: (len(v), set().union(*v) if v else set()) for k, v in classes.items()}


def distance_distribution(values):
    values = np.asarray(values, float)
    values = values[np.isfinite(values)]
    if not len(values):
        return {"n": 0}
    histogram, edges = np.histogram(values, bins=np.arange(0, np.ceil(values.max()) + 0.5, 0.5))
    return {"n": int(len(values)), "quantiles_km": {str(q): float(np.quantile(values, q)) for q in QUANTILES},
            "histogram_0p5km": {f"{edges[i]:.1f}-{edges[i + 1]:.1f}": int(n) for i, n in enumerate(histogram) if n}}


def population_summary(part, name, label):
    """Public (runner-gated, categorical) and private (exact) metrics for one session population."""
    assignable, reassigned = assignment(part, PRIMARY_CAP)
    retained, unassignable = assignable & ~reassigned, ~assignable
    assigned_lsm = part.ring1_candidate_lsm.where(assignable)
    land = part.central_lsm.gt(LAND_THRESHOLD)
    runners = lambda mask: set(part.user_hash[mask])
    sessions_public, sessions_exact = gated_sets({"retained": (retained.sum(), runners(retained)),
                                                  "reassigned_within_10km": (reassigned.sum(), runners(reassigned)),
                                                  "unassignable_within_10km": (unassignable.sum(), runners(unassignable))})
    runners_public, runners_exact = gated_runner_counts({"with_retained_sessions": runners(retained),
                                                         "with_reassigned_sessions": runners(reassigned),
                                                         "with_unassignable_sessions": runners(unassignable)},
                                                        total=part.user_hash.nunique())
    unique = part.drop_duplicates("cell_key")
    rule_public, rule_exact = gated_sets({
        "LAND_GT_HALF": (int(unique.central_lsm.gt(LAND_THRESHOLD).sum()), set(part.user_hash[land])),
        "MARINE_OR_EQUAL_HALF": (int(unique.central_lsm.le(LAND_THRESHOLD).sum()), set(part.user_hash[~land]))})
    classes_public, classes_exact = gated_sets(cell_classes(part, PRIMARY_CAP))
    coverage, previous = {}, None
    for cap in LIMITS:
        coverage[f"{cap}km"] = coverage_percent(part, cap, reference=previous)
        previous = (cap, 1)
    # If the primary coverage is floored, any larger cap that rescues part of that small group is floored too,
    # so no exact value reveals where the withheld sessions lie.
    primary = assignment(part, LIMITS[0])[0]
    for cap in LIMITS[1:]:
        wider = assignment(part, cap)[0]
        if isinstance(coverage[f"{LIMITS[0]}km"], str) and not isinstance(coverage[f"{cap}km"], str) and (wider & ~primary).any():
            coverage[f"{cap}km"] = floor_bound(100 * float(wider.mean()))
    coverage["secondary_5x5_10km"] = coverage_percent(part, PRIMARY_CAP, ring=2, reference=(PRIMARY_CAP, 1))
    conservative = assignable & assigned_lsm.ge(LAND_BOUNDS[1])
    coastal = assignable & assigned_lsm.le(LAND_BOUNDS[1]) & ~conservative
    # Tables over assignable (or reassigned) sessions sum to a count that may be suppressed; protect those totals.
    hide_assignable = isinstance(sessions_public["unassignable_within_10km"], str)
    hide_reassigned = isinstance(sessions_public["reassigned_within_10km"], str)
    assigned_land = protect_total(gated_category_counts(assigned_lsm[assignable], part.user_hash[assignable], land_category, LAND_CATEGORIES),
                                  hide_assignable)
    exact = {"sessions": len(part), "runners": int(part.user_hash.nunique()), "unique_cells": int(part.cell_key.nunique()),
             "sessions_by_assignment_10km": sessions_exact, "runners_by_assignment_10km": runners_exact,
             "cells_by_rule_class": rule_exact, "cells_by_assignment_10km": classes_exact,
             "coverage_fraction": {f"{cap}km": float(assignment(part, cap)[0].mean()) for cap in LIMITS},
             "conservative_land_dominant_fraction": float(conservative.mean()),
             "coastal_mixed_assigned_fraction": float(coastal.mean()),
             "assignment_distance_10km": distance_distribution(part.ring1_distance_km[assignable]),
             "reassigned_distance_10km": distance_distribution(part.ring1_distance_km[reassigned]),
             "reassigned_distance_uncapped": distance_distribution(part.ring1_distance_km[part.ring1_reassignment.astype(bool)])}
    public = {"population": name, "label": label, "sessions": len(part), "runners": int(part.user_hash.nunique()),
              "unique_cells": int(part.cell_key.nunique()),
              "cells_by_rule_class": rule_public, "cells_by_assignment_10km": classes_public,
              "sessions_by_assignment_10km": sessions_public, "runners_by_assignment_10km": runners_public,
              "predicted_coverage_percent": coverage,
              "sessions_requiring_reassignment_percent_10km": gated_percent(reassigned, sessions_public["reassigned_within_10km"]),
              "sessions_without_era5_land_percent_10km": gated_percent(unassignable, sessions_public["unassignable_within_10km"]),
              "expected_coverage_before_temporal_download_percent": {
                  "upper_mask_only": coverage["10km"],
                  "conservative_land_dominant_assigned_cells_only": gated_percent(conservative, assigned_land["land-dominant"]),
                  "uncertain_coastal_mixed_assigned_cells": gated_percent(coastal, assigned_land["coastal/mixed"])},
              "assignment_distance_category_sessions_10km": protect_total(gated_category_counts(
                  part.ring1_distance_km[assignable], part.user_hash[assignable], distance_category, DISTANCE_CATEGORIES), hide_assignable),
              "reassigned_distance_category_sessions_10km": protect_total(gated_category_counts(
                  part.ring1_distance_km[reassigned], part.user_hash[reassigned], distance_category, DISTANCE_CATEGORIES), hide_reassigned),
              "assigned_cell_land_category_sessions_10km": assigned_land,
              "central_cell_land_category_sessions": gated_category_counts(
                  part.central_lsm, part.user_hash, land_category, LAND_CATEGORIES)}
    return public, exact


def group_summary(part, label):
    """Runner-route groups (runner x provisional family): assignment completeness and consistency at 10 km."""
    assignable, reassigned = assignment(part, PRIMARY_CAP)
    frame = part.assign(assignable=assignable, reassigned=reassigned,
                        assigned_cell=np.where(assignable, part.ring1_candidate_latitude.round(4).astype(str) + "," +
                                               part.ring1_candidate_longitude.round(4).astype(str), None))
    classes = {"all_sessions_retained": [], "all_assignable_some_reassigned": [], "partially_assignable": [], "none_assignable": []}
    split = []
    for (runner, _), group in frame.groupby(["user_hash", "family_id"], sort=False):
        if group.assignable.all():
            key = "all_sessions_retained" if not group.reassigned.any() else "all_assignable_some_reassigned"
        elif group.assignable.any():
            key = "partially_assignable"
        else:
            key = "none_assignable"
        classes[key].append(runner)
        if group.assignable.all() and group.assigned_cell.nunique() > 1:
            split.append(runner)
    groups = {k: (len(v), set(v)) for k, v in classes.items()}
    public, exact = gated_sets(groups)
    split_public, split_exact = gated_sets({"fully_assignable_groups_spanning_more_than_one_assigned_cell": (len(split), set(split))})
    return ({"label": label, "groups": int(frame.groupby(["user_hash", "family_id"]).ngroups), "runners": int(frame.user_hash.nunique()),
             "groups_by_assignment_10km": public, **split_public},
            {"groups_by_assignment_10km": exact, **split_exact})


def runner_summary(part):
    """Runner-level coverage within the outcome population at 10 km."""
    assignable, reassigned = assignment(part, PRIMARY_CAP)
    per_runner = part.assign(assignable=assignable, reassigned=reassigned).groupby("user_hash").agg(
        coverage=("assignable", "mean"), any_reassigned=("reassigned", "any"), any_unassignable=("assignable", lambda x: (~x).any()))
    bins = {"100%": per_runner.coverage.eq(1), "95-<100%": per_runner.coverage.ge(.95) & per_runner.coverage.lt(1),
            "90-<95%": per_runner.coverage.ge(.9) & per_runner.coverage.lt(.95), "<90%": per_runner.coverage.lt(.9)}
    coverage_public, coverage_exact = gated_runner_counts({k: set(per_runner.index[v]) for k, v in bins.items()}, total=len(per_runner))
    flags_public, flags_exact = gated_runner_counts({"with_any_reassigned_session": set(per_runner.index[per_runner.any_reassigned]),
                                                     "with_any_unassignable_session": set(per_runner.index[per_runner.any_unassignable])},
                                                    total=len(per_runner))
    return ({"runners": int(len(per_runner)), "runners_by_session_coverage_10km": coverage_public, **flags_public,
             "equal_runner_mean_coverage_percent_10km": round(100 * float(per_runner.coverage.mean()), 1)},
            {"runners_by_session_coverage_10km": coverage_exact, **flags_exact,
             "equal_runner_mean_coverage_10km": float(per_runner.coverage.mean())})


def calibrated(populations, rate):
    """Pilot-calibrated coverage: remove the coastal/mixed assigned share at the pilot's missing rate (no rescue by reassignment)."""
    if rate["rate"] is None:
        return {}
    out = {}
    for name, exact in populations.items():
        upper, coastal = exact["coverage_fraction"]["10km"], exact["coastal_mixed_assigned_fraction"]
        out[name] = {"point": upper - coastal * rate["rate"], "wilson_low": upper - coastal * rate["wilson95"][1]}
    return out


def nested_guard(candidates, publics):
    """If two published populations differ by 1-9 runners, withhold the detail of the smaller one.

    Otherwise subtracting two near-identical tables would profile the few runners in the difference.
    """
    names = [p["population"] for p in publics]
    keep = ("population", "label", "sessions", "runners", "unique_cells")
    for big in names:
        for small_name in names:
            if big == small_name:
                continue
            a, b = candidates[big], candidates[small_name]
            if (b & ~a).any():
                continue  # not nested
            difference = candidates.loc[a & ~b, "user_hash"].nunique()
            if small(difference):
                target = next(p for p in publics if p["population"] == small_name)
                for key in list(target):
                    if key not in keep:
                        target[key] = "WITHHELD_NESTED_DIFFERENCE_BELOW_10_RUNNERS"
                target["note"] = f"Differs from {big} by fewer than 10 runners; see that population's figures"


def decide(populations, pilot, config, tests_green, privacy_violations, calibration=None):
    """Predeclared authorization for full weather linkage; the spatial rule is never altered here."""
    threshold = float(config["required_cohort_mask_predicted_coverage_strictly_greater_than"])
    criteria = {"pilot_decision_B": pilot.get("decision") == "B. PILOT_REPAIRED_WITH_LAND_AWARE_RULE",
                "full_test_suite_green_for_current_code": bool(tests_green),
                "public_privacy_violations_zero": privacy_violations == 0}
    for name, exact in populations.items():
        criteria[f"{name}_predicted_coverage_10km_above_{threshold:.2f}"] = bool(exact["coverage_fraction"]["10km"] > threshold)
    robust = {name: bool(exact["conservative_land_dominant_fraction"] > threshold) for name, exact in populations.items()}
    calibration = calibration or {}
    authorized = all(criteria.values())
    return {"full_weather_linkage": "AUTHORIZED" if authorized else "NOT_AUTHORIZED",
            "criteria": criteria, "coverage_threshold": threshold,
            "robustness_conservative_bound_above_threshold": robust,
            # One aggregate flag only: per-population and interval flags would bound the withheld pilot rate (S1C010).
            "robustness_pilot_calibrated_point_above_threshold_all_populations": bool(calibration) and all(v["point"] > threshold for v in calibration.values()),
            "conditions": ["Primary rule unchanged: central land retained, else nearest land in 3x3 within 10 km; beyond 10 km stays unassigned (Case 2 and equivalents)",
                           "ERA5-Land land-aware is the primary candidate source; ERA5 is retrieved as a complete sensitivity, never spliced",
                           "The download script must call test_gate.require_green() immediately before any massive retrieval",
                           "Actual hour-level coverage is re-evaluated after retrieval; the mask-only figures are an upper bound (L029)",
                           "Post-retrieval gate: realised coverage under the full weather-aware rule must exceed the threshold in every analytic population before any exposure is used",
                           "Primary specification NOT_FROZEN; confirmation unopened; no heat-HR model or HR association"]}


def field(population, key, sub=None):
    """Value of a (possibly withheld) population field for the rendered tables."""
    value = population[key]
    if isinstance(value, str) or sub is None:
        return value
    return value[sub]


def csv_rows(summary):
    rows = []
    def emit(population, unit, metric, value):
        if isinstance(value, dict):
            for category, item in value.items():
                rows.append({"population": population, "unit": unit, "metric": metric, "category": category, "value": item})
        else:
            rows.append({"population": population, "unit": unit, "metric": metric, "category": "", "value": value})
    for p in summary["populations"] + [summary["supplementary_population"]]:
        for key, value in p.items():
            if key not in ("population", "label"):
                emit(p["population"], "sessions/cells", key, value)
    for key, value in summary["runner_level"].items():
        emit("runners_outcome_eligible_B", "runners", key, value)
    for name, group in summary["runner_route_groups"].items():
        for key, value in group.items():
            if key != "label":
                emit(name, "runner-route groups", key, value)
    for key, value in summary["families"].items():
        if key != "label":
            emit("provisional_geometric_families", "families", key, value)
    return rows


def html_report(summary):
    import html as markup
    def cell(value):
        return markup.escape(json.dumps(value) if isinstance(value, (dict, list)) else str(value))
    rows = "".join(
        f"<tr><td>{cell(p['label'])}</td><td>{p['sessions']:,}</td><td>{p['runners']:,}</td><td>{p['unique_cells']:,}</td>"
        f"<td>{cell(field(p, 'predicted_coverage_percent', '10km'))}</td><td>{cell(field(p, 'predicted_coverage_percent', '20km'))}</td>"
        f"<td>{cell(field(p, 'predicted_coverage_percent', '30km'))}</td><td>{cell(field(p, 'sessions_requiring_reassignment_percent_10km'))}</td>"
        f"<td>{cell(field(p, 'sessions_without_era5_land_percent_10km'))}</td>"
        f"<td>{cell(field(p, 'expected_coverage_before_temporal_download_percent', 'conservative_land_dominant_assigned_cells_only'))}</td></tr>"
        for p in summary["populations"] + [summary["supplementary_population"]])
    detail = "".join(f"<h3>{cell(p['label'])}</h3><table><tr><th>Metric</th><th>Value</th></tr>" +
                     "".join(f"<tr><td>{cell(k)}</td><td>{cell(v)}</td></tr>" for k, v in p.items() if k not in ("population", "label")) +
                     "</table>" for p in summary["populations"] + [summary["supplementary_population"]])
    groups = "".join(f"<h3>{cell(g['label'])}</h3><table><tr><th>Metric</th><th>Value</th></tr>" +
                     "".join(f"<tr><td>{cell(k)}</td><td>{cell(v)}</td></tr>" for k, v in g.items() if k != "label") + "</table>"
                     for g in [summary["families"], *summary["runner_route_groups"].values()])
    runner = "".join(f"<tr><td>{cell(k)}</td><td>{cell(v)}</td></tr>" for k, v in summary["runner_level"].items())
    d = summary["decision"]
    criteria = "".join(f"<tr><td>{cell(k)}</td><td>{'PASS' if v else 'FAIL'}</td></tr>" for k, v in d["criteria"].items())
    style = ("body{font:15px/1.5 system-ui,sans-serif;color:#1f2937;max-width:1180px;margin:32px auto;padding:0 20px;background:#f7f9fc}"
             "h1{color:#12324b}table{border-collapse:collapse;margin:10px 0 24px;background:#fff}td,th{border:1px solid #d5dde8;padding:5px 9px;text-align:left;vertical-align:top}"
             "th{background:#eef3f8}.big{font-size:20px;font-weight:600}")
    body = (f"<h1>Stage 1C-Cohort land-sea-mask spatial preflight</h1>"
            f"<p class='big'>Full weather linkage: {cell(d['full_weather_linkage'])}</p>"
            "<p>Static-mask application of the predeclared land-aware rule to every unique cell the cohort needs. No hourly weather was "
            "downloaded, no heart-rate value was read and no model was estimated. Hour-level availability is unknown until retrieval, "
            "so predicted coverage is an upper bound; the conservative bound counts only sessions assigned to land-dominant cells "
            "(lsm&gt;=0.75), because every provider-missing land cell seen in the pilot was below that band. Every published category "
            "pools at least 10 distinct runners; smaller cells read SUPPRESSED_MIN10_RUNNER_RULE.</p>"
            "<h2>Coverage by population (percent of sessions)</h2><table><tr><th>Population</th><th>Sessions</th><th>Runners</th>"
            "<th>Unique cells</th><th>Coverage % at 10 km cap</th><th>Coverage % at 20 km cap</th><th>Coverage % at 30 km cap</th>"
            "<th>Reassigned % (10 km cap)</th><th>Without ERA5-Land % (10 km cap)</th>"
            f"<th>Conservative bound %</th></tr>{rows}</table>"
            f"<h2>Decision criteria</h2><table><tr><th>Criterion</th><th>Result</th></tr>{criteria}</table>"
            f"<ul>{''.join('<li>' + cell(c) + '</li>' for c in d['conditions'])}</ul>"
            f"<h2>Runners (outcome-eligible population)</h2><table><tr><th>Metric</th><th>Value</th></tr>{runner}</table>"
            f"<h2>Families and runner-route groups</h2>{groups}<h2>Population detail</h2>{detail}"
            f"<p>Machine-readable: <code>{SUMMARY}</code>, <code>{PUBLIC_CSV}</code>. Decision: <code>{DECISION}</code>.</p>")
    return ("<!doctype html><html lang='en'><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>"
            f"<title>Stage 1C cohort spatial preflight</title><style>{style}</style><body>{body}</body></html>\n")


def decision_markdown(summary):
    d = summary["decision"]
    lines = ["# Stage 1C-Cohort preflight decision", "",
             f"**Full weather linkage: {d['full_weather_linkage']}**", "",
             f"Decided {summary['created_at_utc'][:10]} from the static land-sea-mask preflight over every unique cell the cohort needs "
             "(`src/python/stage1c_cohort_preflight.py`). The predeclared land-aware rule, 10 km primary cap and >"
             f"{100 * d['coverage_threshold']:.0f}% cohort coverage threshold (config/stage1c_pilot.json, unchanged) were applied without "
             "modification. No hourly weather was downloaded, no heart-rate value was read and no model was estimated.", "",
             "| Population | Sessions | Runners | Unique cells | Coverage 10 km | 20 km | 30 km | Reassigned | Without ERA5-Land | Conservative bound |",
             "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|"]
    pct = lambda v: v if isinstance(v, str) and not v.startswith(">=") else f"{v}%"
    for p in summary["populations"] + [summary["supplementary_population"]]:
        coverage = lambda cap: pct(field(p, "predicted_coverage_percent", cap))
        lines.append(f"| {p['label']} | {p['sessions']:,} | {p['runners']:,} | {p['unique_cells']:,} | {coverage('10km')} | {coverage('20km')} | {coverage('30km')} | "
                     f"{pct(field(p, 'sessions_requiring_reassignment_percent_10km'))} | {pct(field(p, 'sessions_without_era5_land_percent_10km'))} | "
                     f"{pct(field(p, 'expected_coverage_before_temporal_download_percent', 'conservative_land_dominant_assigned_cells_only'))} |")
    lines += ["", "Coverage is mask-predicted (upper bound). The conservative bound counts only sessions assigned to land-dominant cells "
              "(lsm>=0.75); every provider-missing land cell observed in the pilot had a lower land fraction (DEVIATIONS L029).", "",
              "## Criteria", ""]
    lines += [f"- {k}: {'PASS' if v else 'FAIL'}" for k, v in d["criteria"].items()]
    lines += ["", "Robustness to the known mask/footprint mismatch (L029):",
              "- Conservative bound (every coastal/mixed assigned cell missing) above the threshold: "
              + "; ".join(f"{k} {'yes' if v else 'no'}" for k, v in d["robustness_conservative_bound_above_threshold"].items()) + ".",
              "- Pilot-calibrated point estimate (coastal/mixed assigned cells missing at the rate seen in the pilot neighbourhoods; no "
              "rescue by reassigning missing land centres) above the threshold in every population: "
              + ("yes" if d["robustness_pilot_calibrated_point_above_threshold_all_populations"] else "no")
              + ". The rate, its interval and per-population values are withheld because they rest on fewer than 10 runners; the "
              "estimate is imprecise because the pilot sample is small and clustered.",
              "", "The full rule reassigns provider-missing land centres to the nearest weather-valid land cell within 10 km, so realised "
              "coverage should exceed the calibrated estimate; it is verified by the post-retrieval gate below.", "",
              "## Conditions", ""]
    lines += [f"- {c}" for c in d["conditions"]]
    runner = summary["runner_level"]
    lines += ["", "## Runners and runner-route groups", "",
              f"Outcome population: {runner['runners']} runners; equal-runner mean coverage at 10 km {runner['equal_runner_mean_coverage_percent_10km']}%. "
              f"Runners by own-session coverage: {json.dumps(runner['runners_by_session_coverage_10km'])}. "
              "Families and runner-route groups by 10 km assignment are in the report. Categories below 10 runners are withheld.", "",
              f"Evidence: `{REPORT}`, `{SUMMARY}`, `{PUBLIC_CSV}`. Exact distance distributions stay private in `{PRIVATE_DISTRIBUTION}`."]
    return "\n".join(lines) + "\n"


def main():
    install_write_guard()
    from stage1c_spatial import load_mask, neighbourhood
    from public_privacy import scan_project
    from test_gate import require_green
    config = json.loads(output_path("config/stage1c_pilot.json").read_text(encoding="utf-8"))
    pilot = json.loads(output_path(PILOT_DECISION).read_text(encoding="utf-8"))
    mask = load_mask()
    mask_before = sha256(output_path(mask.provenance["path"]))
    history, provenance = load_cohort()
    candidates = evaluate_cohort(history, neighbourhood)
    after = {name: sha256(output_path(path)) for name, path in provenance["source_paths"].items()}
    if after != provenance["source_sha256"] or sha256(output_path(mask.provenance["path"])) != mask_before:
        raise ValueError("Frozen inputs or static mask changed during preflight")
    write_parquet(PRIVATE, candidates)
    populations, exact = [], {}
    for name, label in POPULATIONS:
        public, private = population_summary(candidates.loc[candidates[name]], name, label)
        populations.append(public)
        exact[name] = private
    supplementary, supplementary_exact = population_summary(candidates.loc[candidates[SUPPLEMENTARY[0]]], *SUPPLEMENTARY)
    nested_guard(candidates, populations + [supplementary])
    families = candidates.loc[candidates.provisional_geometry_families_B]
    family_public, family_exact = group_summary(families, "Provisional geometric families (runner x family)")
    repeated_public, repeated_exact = group_summary(candidates.loc[candidates.geometric_repeated_families_B],
                                                    "Runner-route groups with at least three sessions")
    strict_public, strict_exact = group_summary(candidates.loc[candidates.strict_stable_repeated_route_intersection_B],
                                                "Strict stable repeated-route runner-route groups")
    runner_public, runner_exact = runner_summary(candidates.loc[candidates.outcome_eligible_B])
    try:
        tests = require_green()
        tests_green = True
    except RuntimeError:
        tests, tests_green = None, False
    summary = {"status": "STAGE1C_COHORT_SPATIAL_PREFLIGHT_COMPLETE", "created_at_utc": utc_now(),
               "time_series_downloads": 0, "HR_values_read": False, "models_estimated": [], "confirmation_sample_accessed": False,
               "rule": {"land_class": "LAND_GT_HALF if lsm>0.5; MARINE_OR_EQUAL_HALF if lsm<=0.5",
                        "assignment": "Retain a land central cell; otherwise the nearest land cell in the 3x3 neighbourhood; primary cap 10 km from the session GPS proxy; beyond the cap stays unassigned",
                        "sensitivities_km": [20, 30], "secondary_search": "5x5 only when the 3x3 has no land cell (diagnostic)",
                        "public_land_categories": "water-dominant lsm<=0.25; coastal/mixed 0.25<lsm<0.75; land-dominant lsm>=0.75 (descriptive only)",
                        "public_distance_categories": list(DISTANCE_CATEGORIES), "minimum_runners_per_published_category": 10,
                        "finite_weather_status": "UNKNOWN_STATIC_MASK_ONLY"},
               "populations": populations, "supplementary_population": supplementary,
               "families": family_public,
               "runner_route_groups": {"geometric_repeated_groups": repeated_public, "strict_stable_repeated_route_groups": strict_public},
               "runner_level": runner_public}
    privacy = scan_project(PROJECT)
    rate = pilot_coastal_missing_rate()
    calibration = calibrated(exact, rate)
    summary["decision"] = decide(exact, pilot, config, tests_green, sum(len(v) for v in privacy.values()), calibration)
    summary["provenance"] = {"source_sha256": provenance["source_sha256"], "mask_source_sha256": mask_before,
                             "config_sha256": sha256(output_path("config/stage1c_pilot.json")),
                             "pilot_decision_sha256": sha256(output_path(PILOT_DECISION)),
                             "test_gate_code_tree_sha256": tests["code_tree_sha256"] if tests else None,
                             "code_sha256": sha256(Path(__file__)), "private_candidates": PRIVATE,
                             "private_candidates_sha256": sha256(output_path(PRIVATE)),
                             "route_specification": provenance["route_column"],
                             "sample_flow_reconciliation": provenance["sample_flow_reconciliation"]}
    write_json(PRIVATE_DISTRIBUTION, {"created_at_utc": summary["created_at_utc"], "populations": exact,
                                      "pilot_coastal_land_missing_rate": rate, "pilot_calibrated_coverage": calibration,
                                      "supplementary_population": supplementary_exact, "families": family_exact,
                                      "runner_route_groups": {"geometric_repeated_groups": repeated_exact, "strict_stable_repeated_route_groups": strict_exact},
                                      "runner_level": runner_exact})
    write_json(PROVENANCE, {**provenance, "created_at_utc": summary["created_at_utc"], "private_candidates_sha256": summary["provenance"]["private_candidates_sha256"],
                            "mask_source_path": mask.provenance["path"], "mask_source_sha256": mask_before})
    write_json(SUMMARY, summary)
    write_text(PUBLIC_CSV, pd.DataFrame(csv_rows(summary)).to_csv(index=False, lineterminator="\n"))
    write_text(REPORT, html_report(summary))
    write_text(DECISION, decision_markdown(summary))
    write_text(DOC, "# Stage 1C cohort spatial preflight\n\nSuperseded by the full-cohort preflight: see "
               f"[decision](../{DECISION}), [report](../{REPORT}) and `{SUMMARY}` / `{PUBLIC_CSV}`. Reproduce with "
               "`python -B src/python/stage1c_cohort_preflight.py`.\n")
    print(json.dumps({"status": summary["status"], "full_weather_linkage": summary["decision"]["full_weather_linkage"],
                      "coverage_10km": {p["population"]: field(p, "predicted_coverage_percent", "10km") for p in populations}}))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except Exception as error:
        print(f"Cohort spatial preflight stopped: {type(error).__name__}; private details suppressed")
        raise SystemExit(1)
