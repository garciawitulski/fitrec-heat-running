"""Stage 1C full linkage: land-aware ERA5-Land assignment, exposures, coverage and prior-history completeness.

The approved rule is applied per session over that session's own run-hour brackets:
a LAND_GT_HALF (lsm>0.5) central cell is kept when every bracket is jointly finite;
an all-missing land centre or any MARINE_OR_EQUAL_HALF centre is reassigned to the
nearest weather-valid land cell in the 3x3 neighbourhood; a partially missing land
centre stays unresolved; candidates beyond the cap stay missing. The primary cap is
10 km; 20 and 30 km are sensitivities. ERA5 is a separate uniform sensitivity at the
nearest 0.25 degree point. No HR value is read; every output here is private.
Operational details: config/stage1c_full_linkage_operational.json.
"""
from __future__ import annotations

from datetime import datetime, timezone
import hashlib
import json
import sys
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd

from project_io import output_path
import stage1c_full_acquire as acquire

CAPS = (10, 20, 30)
PRIMARY_CAP = 10
LAND = 0.5
HEAT_C = 25.0
PRIOR_DAYS = 14
FITNESS_DAYS = 28
DECAY_TAU_DAYS = 7.0
HISTORY_CUTOFF_UTC = datetime(2026, 9, 28, 20, 13, 56, tzinfo=timezone.utc).timestamp()  # config declaration time
EXPOSURES = "data/interim/private/stage1c_full_exposures.parquet"
ASSIGNMENTS = "data/interim/private/stage1c_full_assignments.parquet"
SERIES_CACHE = "data/interim/private/stage1c_full_series_{source}.npz"
UNRESOLVED = ("CENTRE_NOT_DOWNLOADED", "UNRESOLVED_CLOSER_CANDIDATE_NOT_DOWNLOADED", "UNRESOLVED_CANDIDATE_NOT_DOWNLOADED")


def load_receipts(source):
    """Every validated receipt (checksum-revalidated) for one source."""
    root = acquire.private(f"{acquire.ROOT}/{source}/originals")
    receipts = []
    for path in sorted(root.glob("*/receipt.json")) if root.exists() else []:
        receipt = json.loads(path.read_text(encoding="utf-8"))
        acquire.revalidate({"source": source, "request_sha256": receipt["request_sha256"], "request": receipt["request"]})
        receipts.append(receipt)
    return receipts


def _receipts_digest(receipts):
    items = sorted((r["request_sha256"], tuple(sorted(f["sha256"] for f in r["files"]))) for r in receipts)
    return hashlib.sha256(json.dumps(items).encode()).hexdigest()


def _read_series(receipt):
    import xarray as xr
    t = d = first = None
    for relative in receipt["netcdf_files"]:
        with xr.open_dataset(output_path(relative), engine="netcdf4", cache=False) as ds:
            name = next(x for x in ("valid_time", "time") if x in ds.coords)
            first = int(np.asarray(ds[name].values).reshape(-1)[0].astype("datetime64[s]").astype(np.int64))
            for short, long in (("t2m", acquire.VARIABLES[0]), ("d2m", acquire.VARIABLES[1])):
                key = next((x for x in (short, long) if x in ds.data_vars), None)
                if key is not None:
                    array = np.asarray(ds[key].values, dtype=np.float32).reshape(-1)
                    if short == "t2m":
                        t = array
                    else:
                        d = array
    return first, t, d


def series_index(receipts, source=None):
    """{cell_key: [(first_hour_epoch, t2m_K float32, d2m_K float32)]}; cached privately per receipt set."""
    digest = _receipts_digest(receipts)
    cache = output_path(SERIES_CACHE.format(source=source)) if source else None
    if cache is not None and not cache.is_relative_to(output_path("data/interim/private")):
        raise ValueError("Series cache must stay private")
    if cache is not None and cache.is_file():
        with np.load(cache, allow_pickle=False) as stored:
            if str(stored["digest"]) == digest:
                keys, firsts, offsets = stored["keys"], stored["firsts"], stored["offsets"]
                t_all, d_all = stored["t"], stored["d"]
                index = {}
                for i, key in enumerate(keys.tolist()):
                    a, b = int(offsets[i]), int(offsets[i + 1])
                    index.setdefault(key, []).append((int(firsts[i]), t_all[a:b], d_all[a:b]))
                return index
    index, keys, firsts, ts, ds = {}, [], [], [], []
    for receipt in receipts:
        first, t, d = _read_series(receipt)
        index.setdefault(receipt["cell_key"], []).append((first, t, d))
        keys.append(receipt["cell_key"])
        firsts.append(first)
        ts.append(t)
        ds.append(d)
    if cache is not None and receipts:
        offsets = np.concatenate([[0], np.cumsum([len(t) for t in ts])]).astype(np.int64)
        cache.parent.mkdir(parents=True, exist_ok=True)
        with open(cache, "wb") as handle:
            np.savez(handle, digest=np.array(digest), keys=np.array(keys), firsts=np.array(firsts, dtype=np.int64),
                     offsets=offsets, t=np.concatenate(ts), d=np.concatenate(ds))
    return index


def hours_values(index, key, hours):
    """(t, d) float64 arrays at the requested epoch hours, or None when the stored windows do not cover them all."""
    hours = np.asarray(hours, dtype=np.int64)
    t = np.full(len(hours), np.nan)
    d = np.full(len(hours), np.nan)
    covered = np.zeros(len(hours), dtype=bool)
    for first, ts, ds in index.get(key, []):
        position = (hours - first) // 3600
        inside = (position >= 0) & (position < len(ts))
        t[inside], d[inside] = ts[position[inside]], ds[position[inside]]
        covered |= inside
    return (t, d) if covered.all() else None


def valid(values):
    return values is not None and bool((np.isfinite(values[0]) & np.isfinite(values[1])).all())


def all_missing(values):
    return values is not None and bool((~np.isfinite(values[0]) & ~np.isfinite(values[1])).all())


def resolve(session, neighbours, index, cap):
    """Apply the approved rule to one session. Returns (status, chosen cell or None, distance, unknown cells)."""
    hours = list(acquire.bracket_hours(session["canonical_start_utc"], session["canonical_end_utc"]))
    centre = acquire.cell_key(session["rounded_latitude"], session["rounded_longitude"], .1)
    if session["central_lsm"] > LAND:
        values = hours_values(index, centre, hours)
        if values is None:
            return "CENTRE_NOT_DOWNLOADED", None, None, {centre}
        if valid(values):
            distance = session["central_distance_km"]
            return ("RETAINED_CENTRAL", centre, distance, set()) if distance <= cap else ("DISTANCE_CAP", None, None, set())
        if not all_missing(values):
            return "PARTIAL_CENTRAL_MISSINGNESS_UNRESOLVED", None, None, set()
    unknown = set()
    for row in neighbours:  # land cells in the 3x3, sorted by distance, latitude, longitude
        values = hours_values(index, row["cell_key"], hours)
        if values is None:
            unknown.add(row["cell_key"])
            continue
        if valid(values):
            if unknown:
                return "UNRESOLVED_CLOSER_CANDIDATE_NOT_DOWNLOADED", None, None, unknown
            if row["distance_km"] > cap:
                return "DISTANCE_CAP", None, None, set()
            return "REASSIGNED_LAND", row["cell_key"], row["distance_km"], set()
    return ("UNRESOLVED_CANDIDATE_NOT_DOWNLOADED", None, None, unknown) if unknown else ("NO_VALID_LAND_IN_SEARCH", None, None, set())


def neighbour_table(frame, mask):
    """Per nominal cell: land 3x3 neighbours (key, lat, lon, lsm); sets each session's distance to its centre."""
    from stage1c_spatial import neighbourhood, haversine_km
    out = {}
    for (lat, lon), group in frame.groupby(["rounded_latitude", "rounded_longitude"], sort=False):
        first = group.iloc[0]
        cells = neighbourhood(float(first.geo_mean_y), float(first.geo_mean_x), float(lat), float(lon), 1, mask=mask)
        land = cells.loc[cells.land_cell & cells.ring.eq(1)]
        out[(lat, lon)] = [(acquire.cell_key(r.candidate_latitude, r.candidate_longitude, .1), r.candidate_latitude,
                            r.candidate_longitude, float(r.lsm)) for r in land.itertuples()]
        centre = haversine_km(group.geo_mean_y.to_numpy(), group.geo_mean_x.to_numpy(), float(lat), float(lon))
        frame.loc[group.index, "central_distance_km"] = centre
    return out


def assign_all(frame, mask, index):
    """Assignment per session and cap, plus the cells whose download would change an unresolved result."""
    from stage1c_spatial import haversine_km
    frame = frame.copy()
    table = neighbour_table(frame, mask)
    rows, needed = [], {}
    for session in frame.to_dict("records"):
        cells = table[(session["rounded_latitude"], session["rounded_longitude"])]
        lsm = {key: value for key, _, _, value in cells}
        neighbours = sorted(({"cell_key": key, "distance_km": float(haversine_km(session["geo_mean_y"], session["geo_mean_x"], lat, lon)),
                              "lat": lat, "lon": lon} for key, lat, lon, _ in cells),
                            key=lambda r: (r["distance_km"], r["lat"], r["lon"]))
        record = {"session_hash": session["session_hash"]}
        for cap in CAPS:
            status, chosen, distance, unknown = resolve(session, neighbours, index, cap)
            record.update({f"status_{cap}km": status, f"cell_{cap}km": chosen, f"distance_km_{cap}km": distance,
                           f"assigned_lsm_{cap}km": (session["central_lsm"] if status == "RETAINED_CENTRAL"
                                                     else lsm.get(chosen) if chosen else None)})
            for key in unknown:
                needed.setdefault(key, set()).update(acquire.session_dates(session["canonical_start_utc"], session["canonical_end_utc"]))
        rows.append(record)
    return frame.merge(pd.DataFrame(rows), on="session_hash", validate="one_to_one"), needed


def additional_candidates(phase):
    """Cells to download in a further ERA5-Land phase: those an unresolved session still depends on."""
    from stage1c_spatial import load_mask
    frame = acquire.history_sessions()
    _, needed = assign_all(frame, load_mask(), series_index(load_receipts("era5_land"), "era5_land"))
    return needed


def exposures(frame, index, cells):
    """Current temperature and dewpoint (mean over the session's run-hour brackets, Celsius) at the given cells."""
    temps, dews = [], []
    for start, end, cell in zip(frame.canonical_start_utc, frame.canonical_end_utc, cells):
        values = hours_values(index, cell, list(acquire.bracket_hours(start, end))) if isinstance(cell, str) else None
        if valid(values):
            temps.append(float(np.mean(values[0])) - 273.15)
            dews.append(float(np.mean(values[1])) - 273.15)
        else:
            temps.append(np.nan)
            dews.append(np.nan)
    return np.array(temps), np.array(dews)


def era5_cells(frame):
    """Uniform ERA5 sensitivity: nearest 0.25 degree point to the session GPS proxy."""
    return [acquire.cell_key(lat, lon, .25) for lat, lon in zip(frame.geo_mean_y, frame.geo_mean_x)]


def history_events(cutoff=HISTORY_CUTOFF_UTC):
    """History A (HR-source events) and metadata-only B events, with GPS speed for the fitness proxy (no HR values)."""
    from stage1b_training_history import build_history_sources
    sessions = pd.read_parquet(output_path(acquire.SESSIONS), columns=[
        "session_hash", "user_hash", "source_row_order", "clock_eligible", "event_main_keep",
        "canonical_start_utc", "canonical_end_utc", "gps_distance_km", "duration_minutes"])
    metadata = pd.read_parquet(output_path("data/interim/stage1b_metadata_history.parquet"), columns=[
        "session_hash", "user_hash", "source_line_number", "sport", "has_hr_record", "start_utc", "last_utc",
        "eligible_recorded_running_history"])
    a, b, audit = build_history_sources(sessions, metadata, audit_cutoff_utc=cutoff)
    speed = sessions.set_index("session_hash")
    hours = speed.duration_minutes / 60
    kmh = (speed.gps_distance_km / hours).where(speed.gps_distance_km.gt(0) & hours.gt(0))
    a = a.assign(gps_speed_kmh=a.session_hash.map(kmh))
    metadata_only = b.loc[b.history_source.eq("METADATA_ONLY")].reset_index(drop=True)
    return a, metadata_only, audit


def prior_dose(anchors, events, metadata_only, days=PRIOR_DAYS, tau=DECAY_TAU_DAYS, heat=HEAT_C, fitness_days=FITNESS_DAYS):
    """Recorded prior heat exposure in the preceding window (recorded sessions only; never imputes unrecorded days).

    anchors: session_hash, user_hash, canonical_start_utc.
    events: History A with event_start_utc, event_end_utc, recorded_elapsed_minutes, current_temp_c (NaN if unobserved)
    and optionally gps_speed_kmh (fitness proxy over the longer fitness window).
    metadata_only: unlocated recorded events with event_start_utc, event_end_utc.
    Doses are NaN unless every prior HR event in the window has an observed temperature.
    """
    span, fitness_span = days * 86400, fitness_days * 86400
    names = ("prior_hr_events", "prior_events_with_weather", "prior_metadata_only_events", "prior_recorded_minutes",
             "minutes_ge25", "degree_minutes_above25", "minutes_ge25_decayed", "degree_minutes_above25_decayed",
             "fitness_speed_kmh_28d")
    out = {k: np.zeros(len(anchors)) for k in names}
    out["fitness_speed_kmh_28d"][:] = np.nan
    anchors = anchors.reset_index(drop=True)
    by_user = {u: g.sort_values("event_start_utc", kind="mergesort") for u, g in events.groupby("user_hash", sort=False)}
    meta_by_user = {u: g.sort_values("event_start_utc", kind="mergesort") for u, g in metadata_only.groupby("user_hash", sort=False)}
    for user, group in anchors.groupby("user_hash", sort=False):
        anchor_times = group.canonical_start_utc.to_numpy(float)
        meta = meta_by_user.get(user)
        if meta is not None and not meta.empty:
            starts, ends = meta.event_start_utc.to_numpy(float), meta.event_end_utc.to_numpy(float)
            left = np.searchsorted(starts, anchor_times - span, side="left")
            right = np.searchsorted(starts, anchor_times, side="left")
            for index, anchor, lo, hi in zip(group.index, anchor_times, left, right):
                out["prior_metadata_only_events"][index] = int((ends[lo:hi] < anchor).sum())
        source = by_user.get(user)
        if source is None or source.empty:
            continue
        starts, ends = source.event_start_utc.to_numpy(float), source.event_end_utc.to_numpy(float)
        minutes, temps = source.recorded_elapsed_minutes.to_numpy(float), source.current_temp_c.to_numpy(float)
        speeds = source.gps_speed_kmh.to_numpy(float) if "gps_speed_kmh" in source else np.full(len(source), np.nan)
        left = np.searchsorted(starts, anchor_times - span, side="left")
        right = np.searchsorted(starts, anchor_times, side="left")
        far = np.searchsorted(starts, anchor_times - fitness_span, side="left")
        for index, anchor, lo, hi, lo28 in zip(group.index, anchor_times, left, right, far):
            done28 = ends[lo28:hi] < anchor
            fitness = speeds[lo28:hi][done28]
            fitness = fitness[np.isfinite(fitness)]
            if len(fitness):
                out["fitness_speed_kmh_28d"][index] = float(np.median(fitness))
            done = ends[lo:hi] < anchor
            m, t, s = minutes[lo:hi][done], temps[lo:hi][done], starts[lo:hi][done]
            has = np.isfinite(t)
            weight = np.exp(-((anchor - s) / 86400.0) / tau)
            excess = np.clip(np.where(has, t, 0) - heat, 0, None)
            hot = has & (t >= heat)
            out["prior_hr_events"][index] = len(m)
            out["prior_events_with_weather"][index] = int(has.sum())
            out["prior_recorded_minutes"][index] = float(m.sum())
            out["minutes_ge25"][index] = float(m[hot].sum())
            out["degree_minutes_above25"][index] = float((m * excess)[has].sum())
            out["minutes_ge25_decayed"][index] = float((m * weight)[hot].sum())
            out["degree_minutes_above25_decayed"][index] = float((m * excess * weight)[has].sum())
    result = pd.DataFrame(out)
    result["prior_history_complete_A"] = result.prior_events_with_weather.eq(result.prior_hr_events)
    result["prior_history_complete_B"] = result.prior_history_complete_A & result.prior_metadata_only_events.eq(0)
    result["prior_history_partially_observed"] = ~result.prior_history_complete_B
    result["no_recorded_prior_events"] = result.prior_hr_events.eq(0) & result.prior_metadata_only_events.eq(0)
    for dose in ("minutes_ge25", "degree_minutes_above25", "minutes_ge25_decayed", "degree_minutes_above25_decayed"):
        result[dose] = result[dose].where(result.prior_history_complete_A)
    return pd.concat([anchors[["session_hash"]], result], axis=1)


def within_runner_tertile(frame, column, reference=None):
    """Within-runner tertile (1 low, 2 middle, 3 high): low <= q(1/3), high > q(2/3); ties at zero are low.

    Thresholds come from the runner's `reference` sessions (default: all rows with a finite value).
    """
    reference = frame[column].notna() if reference is None else (reference & frame[column].notna())
    quantiles = frame.loc[reference].groupby("user_hash")[column].quantile([1 / 3, 2 / 3]).unstack()
    q1 = frame.user_hash.map(quantiles[1 / 3]) if len(quantiles) else pd.Series(np.nan, index=frame.index)
    q2 = frame.user_hash.map(quantiles[2 / 3]) if len(quantiles) else pd.Series(np.nan, index=frame.index)
    value = frame[column]
    known = value.notna() & q1.notna()
    return np.where(~known, np.nan, np.where(value <= q1, 1, np.where(value > q2, 3, 2)))


def main():
    raise SystemExit("Run through stage1c_full_report.py, which orders acquisition phases, linkage and gates.")


if __name__ == "__main__":
    main()
