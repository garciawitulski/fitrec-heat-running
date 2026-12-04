"""Formal temporal gate for the Stage 1C-P pilot repair (residual 7/8-hour shift check).

The gate passes only if every component passes:

T1  requested and received hours agree exactly in UTC, for the gridded ERA5-Land
    receipts and the original time-series receipts;
T2  the canonical clock is still metadata_start_utc + elapsed HR time for every
    pilot session;
T3a every planned run-hour bracket is exactly the floor(start)..ceil(end) hour
    set of the canonical clock (offset 0), and none equals the raw-HR clock or
    any +/-25,200 s or +/-28,800 s shifted set;
T3b externally, canonical starts have at most half the local-mean-solar-time
    night-start share (00:00-04:59) of every +/-25,200 s and +/-28,800 s shifted
    alternative, both across all clock-eligible geolocated sessions and within
    the 24 pilot sessions (T2, T3a and T4 are internal-consistency checks; T3b
    is the external one and only detects shifts affecting most sessions);
T4  land-aware reassignment leaves every session's bracket keys unchanged.

Inputs are private; the result holds counts and flags only. No HR values are read.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from public_privacy import runner_gated

RESIDUAL_SHIFTS_SECONDS = (25_200, 28_800)
NIGHT_HOURS = (0, 5)  # local mean solar hours [0, 5)
SHIFT_MARGIN = 0.5  # canonical night share must be <= this fraction of every shifted share
CANONICAL_REASON = "RESOLVED_METADATA_ANCHOR_AND_POINTWISE_ELAPSED_AGREEMENT"


def canonical_brackets(start_utc, end_utc):
    """The Stage 1B bracket rule: whole UTC hours from floor(start) through ceil(end), inclusive."""
    first = int(np.floor(start_utc / 3600) * 3600)
    last = int(np.ceil(end_utc / 3600) * 3600)
    return list(range(first, last + 1, 3600))


def utc_hours(requested, received):
    """T1 for one receipt: identical hour sets, all on exact UTC hour boundaries."""
    requested, received = np.sort(np.asarray(requested, np.int64)), np.sort(np.asarray(received, np.int64))
    return bool(len(requested) == len(received) and np.array_equal(requested, received)
                and not (requested % 3600).any() and not (received % 3600).any())


def bracket_offsets(expected, clock):
    """T3a: per-session comparison of planned brackets with canonical, raw-HR and shifted hour sets."""
    rows = []
    for session, group in expected.groupby("session_hash"):
        c = clock.loc[session]
        planned = sorted(int(t) for t in group.time_utc)
        canonical = canonical_brackets(c.canonical_start_utc, c.canonical_end_utc)
        raw = canonical_brackets(c.start_utc_hr, c.start_utc_hr + c.hr_span_seconds)
        shifted = {s: [t + s for t in canonical] for d in RESIDUAL_SHIFTS_SECONDS for s in (d, -d)}
        rows.append({"equals_canonical": planned == canonical,
                     "equals_raw_hr_clock": planned == raw,
                     "raw_hr_clock_differs": raw != canonical,
                     "equals_residual_shift": any(planned == v for v in shifted.values()),
                     "first_bracket_minus_canonical_floor_s": planned[0] - canonical[0]})
    return pd.DataFrame(rows)


def night_share(start_utc, longitude, shift_seconds=0):
    """Share of starts in local mean solar hours [0, 5) after shifting the UTC clock."""
    solar = ((np.asarray(start_utc, float) + shift_seconds) / 3600 + np.asarray(longitude, float) / 15) % 24
    return float(((solar >= NIGHT_HOURS[0]) & (solar < NIGHT_HOURS[1])).mean())


def diurnal_check(start_utc, longitude, publish_shares=True):
    """T3b: the canonical clock must minimise night starts against every residual 7/8-hour shift.

    Shares are withheld when the scope is too small for the >=10-runner rule.
    """
    shares = {"0": night_share(start_utc, longitude)}
    for d in RESIDUAL_SHIFTS_SECONDS:
        for s in (d, -d):
            shares[f"{s:+d}"] = night_share(start_utc, longitude, s)
    canonical = shares["0"]
    shifted = [v for k, v in shares.items() if k != "0"]
    published = {k: round(v, 4) for k, v in shares.items()} if publish_shares else "SUPPRESSED_MIN10_RUNNER_RULE"
    return {"sessions": int(len(start_utc)), "night_start_share_by_shift_seconds": published,
            "canonical_strictly_lowest": bool(all(canonical < v for v in shifted)),
            "canonical_at_most_margin_of_lowest_shift": bool(canonical <= SHIFT_MARGIN * min(shifted))}


def evaluate_gate(expected, clock, pilot, gridded_hours, timeseries_hours, corrected, reassigned, cohort):
    """Return the formal temporal gate.

    expected: 66 planned (session_hash, request_sha256, time_utc) brackets.
    clock: private clock table indexed by session_hash (canonical/metadata/raw-HR columns).
    pilot: the 24 selected sessions (session_hash, canonical_start_utc, canonical_end_utc).
    gridded_hours: {session_hash: (requested_seconds, received_seconds)} for the gridded receipts.
    timeseries_hours: {request_sha256: (requested_seconds, received_seconds)} for the original receipts.
    corrected: {cap_km: frame of (session_hash, time_utc)} after land-aware assignment.
    reassigned: {cap_km: set of session_hash values moved to another cell}.
    cohort: all clock-eligible geolocated sessions (canonical_start_utc, longitude).
    """
    sessions = sorted(expected.session_hash.unique())
    clock = clock.loc[sessions]
    t1_gridded = {s: utc_hours(*gridded_hours[s]) for s in sessions if s in gridded_hours}
    t1_series = {r: utc_hours(*timeseries_hours[r]) for r in expected.request_sha256.unique() if r in timeseries_hours}
    covered = all(set(g.time_utc.astype(np.int64)) <= set(np.asarray(timeseries_hours[r][1], np.int64))
                  for r, g in expected.groupby("request_sha256") if r in timeseries_hours)
    t1 = {"gridded_receipts_checked": len(t1_gridded), "gridded_requested_equals_received": sum(t1_gridded.values()),
          "timeseries_receipts_checked": len(t1_series), "timeseries_requested_equals_received": sum(t1_series.values()),
          "timeseries_hours_cover_every_planned_bracket": bool(covered)}
    t1["pass"] = bool(len(t1_gridded) == len(sessions) and all(t1_gridded.values())
                      and len(t1_series) == expected.request_sha256.nunique() and all(t1_series.values()) and covered)

    selected = pilot.set_index("session_hash").loc[sessions]
    anchor = (clock.canonical_start_utc - clock.start_utc_meta).abs()
    elapsed = (clock.canonical_end_utc - (clock.start_utc_meta + clock.hr_span_seconds)).abs()
    t2 = {"sessions": len(sessions), "clock_eligible": int(clock.clock_eligible.astype(bool).sum()),
          "pointwise_clock_pass": int(clock.pointwise_clock_pass.astype(bool).sum()),
          "canonical_reason_metadata_anchor": int(clock.clock_resolution_reason.eq(CANONICAL_REASON).sum()),
          "canonical_start_equals_metadata_start": int(anchor.le(1e-6).sum()),
          "canonical_end_equals_metadata_start_plus_elapsed_hr": int(elapsed.le(1e-6).sum()),
          "pilot_selection_uses_canonical_clock": int(((selected.canonical_start_utc - clock.canonical_start_utc).abs().le(1e-6)
                                                      & (selected.canonical_end_utc - clock.canonical_end_utc).abs().le(1e-6)).sum()),
          "raw_hr_minus_metadata_start_seconds_counts": runner_gated(
              {str(int(k)): int(v) for k, v in (clock.start_utc_hr - clock.start_utc_meta).round().value_counts().sort_index().items()},
              {str(int(k)): int(v) for k, v in (clock.start_utc_hr - clock.start_utc_meta).round().value_counts().sort_index().items()}, all_or_nothing=True),
          "raw_hr_offsets_all_residual_7_or_8_hours": bool((clock.start_utc_hr - clock.start_utc_meta).round().abs().isin(RESIDUAL_SHIFTS_SECONDS).all())}
    t2["pass"] = bool(all(t2[k] == len(sessions) for k in ("clock_eligible", "pointwise_clock_pass", "canonical_reason_metadata_anchor",
                                                           "canonical_start_equals_metadata_start",
                                                           "canonical_end_equals_metadata_start_plus_elapsed_hr",
                                                           "pilot_selection_uses_canonical_clock")))

    offsets = bracket_offsets(expected, clock)
    t3a = {"sessions": len(offsets), "brackets_equal_canonical_hours": int(offsets.equals_canonical.sum()),
           "brackets_equal_raw_hr_clock_hours": int(offsets.equals_raw_hr_clock.sum()),
           "sessions_where_raw_hr_clock_differs": int(offsets.raw_hr_clock_differs.sum()),
           "brackets_equal_a_residual_shift": int(offsets.equals_residual_shift.sum()),
           "first_bracket_offset_seconds_counts": {str(int(k)): int(v) for k, v in
                                                    offsets.first_bracket_minus_canonical_floor_s.value_counts().sort_index().items()}}
    t3a["pass"] = bool(t3a["brackets_equal_canonical_hours"] == len(sessions) and not t3a["brackets_equal_raw_hr_clock_hours"]
                       and not t3a["brackets_equal_a_residual_shift"])

    # Pilot sessions are one per runner; pilot night-start cells are too small to publish.
    t3b = {"pilot": diurnal_check(pilot.canonical_start_utc, pilot.longitude, publish_shares=False),
           "cohort": diurnal_check(cohort.canonical_start_utc, cohort.longitude)}
    t3b["margin"] = SHIFT_MARGIN
    t3b["pass"] = bool(all(t3b[scope]["canonical_strictly_lowest"] and t3b[scope]["canonical_at_most_margin_of_lowest_shift"]
                           for scope in ("pilot", "cohort")))

    planned = set(zip(expected.session_hash, expected.time_utc.astype(np.int64)))
    t4 = {}
    for cap, frame in corrected.items():
        keys = set(zip(frame.session_hash, frame.time_utc.astype(np.int64)))
        moved = reassigned.get(cap, set())
        changed = sum(set(t for s, t in keys if s == session) != set(t for s, t in planned if s == session) for session in moved)
        t4[f"{cap}km"] = {"bracket_keys_identical": keys == planned, "reassigned_sessions": len(moved),
                          "reassigned_sessions_with_changed_hours": int(changed)}
    t4["pass"] = bool(t4 and all(v["bracket_keys_identical"] and not v["reassigned_sessions_with_changed_hours"]
                                 for k, v in t4.items() if k != "pass"))

    components = {"T1_requested_equals_received_utc": t1, "T2_canonical_clock_metadata_anchor": t2,
                  "T3a_no_residual_shift_in_planned_brackets": t3a, "T3b_no_systematic_shift_diurnal": t3b,
                  "T4_reassignment_preserves_timing": t4}
    return {"pass": all(c["pass"] for c in components.values()), "residual_shifts_tested_seconds": list(RESIDUAL_SHIFTS_SECONDS),
            "night_window_local_mean_solar_hours": list(NIGHT_HOURS), **components}
