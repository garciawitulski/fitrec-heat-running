"""Original A3 weather reading and derivation functions, without historical model/report orchestration."""
from __future__ import annotations
import json
from pathlib import Path, PurePosixPath, PureWindowsPath
import numpy as np
import pandas as pd
import round4 as r4
import a3_derive as a3d
from project_io import output_path, sha256
log = r4.log

HOUR = 3600

STORE = "data/external/revision4_weather_extra"

SOURCE = "era5_land"

PLAN_NAME = "plan_a3.json"

NAMES = {"tp": "total_precipitation", "ssrd": "surface_solar_radiation_downwards",
         "u10": "10m_u_component_of_wind", "v10": "10m_v_component_of_wind"}

UNITS = {"tp": {"m"}, "ssrd": {"Jm**-2", "Jm-2", "J/m2", "J/m^2", "Jm^-2"},
         "u10": {"ms**-1", "ms-1", "m/s", "ms^-1"}, "v10": {"ms**-1", "ms-1", "m/s", "ms^-1"}}

UNIT_LABEL = {"tp": "tp_m", "ssrd": "ssrd_j_per_m2", "u10": "u10_m_per_s", "v10": "v10_m_per_s"}

OVERLAP_TOLERANCE = {"tp": 0.0, "ssrd": 0.0, "u10": 0.0, "v10": 0.0}

MAX_REQUESTS_WITHOUT_RECEIPT = 1

SEED = 20261111

SAMPLE_CELL_DAYS = 2000

MAX_PERCENT_WITHOUT = 1

DAILY_TERMS = ["a3_precip_mm", "a3_wind_ms", "a3_rad_mj"]

SESSION_TERMS = ["a3_s_wind_ms", "a3_s_rad_wm2"]

TERM_LABEL = {"a3_precip_mm": "a3_precip_mm (per mm)", "a3_wind_ms": "a3_wind_ms (per m/s)",
              "a3_rad_mj": "a3_rad_mj (per MJ/m2)", "a3_s_wind_ms": "a3_s_wind_ms (per m/s)",
              "a3_s_rad_wm2": "a3_s_rad_wm2 (per W/m2)"}

RANGES = {"a3_precip_mm": (0.0, 1000.0), "a3_wind_ms": (0.0, 60.0), "a3_rad_mj": (0.0, 45.0),
          "a3_s_wind_ms": (0.0, 60.0), "a3_s_rad_wm2": (0.0, 1400.0)}

class A3StoreError(RuntimeError):
    """A problem in the A3 weather store; the message never names a request, a cell or a date."""

def require(frame, columns, label):
    missing = [c for c in columns if c not in frame.columns]
    if missing:
        raise RuntimeError(f"{label}: columns missing: {missing}")

def _date_epoch(text):
    return int(np.datetime64(str(text), "D").astype("datetime64[s]").astype(np.int64))

def receipt_path(entry, store=STORE):
    return output_path(f"{store}/{SOURCE}/originals/{entry['request_sha256']}/receipt.json")

def read_request(entry, store=STORE, at=None):
    """(first stamp, {short name: float32 array}) of one planned request, or None when it has no receipt.

    As stage1c_full_linkage._read_series for temperature (values kept as float32, files opened one at a time with
    cache=False), for tp, ssrd, u10 and v10; sp and strd are not read. The variables may be spread over the NetCDF files
    of the request, and the time coordinate is valid_time or time. Before a file is read, its size and SHA-256 are
    compared with the receipt (as stage1c_full_acquire.revalidate does, here for the files that are read). `at`, when
    given, receives under "step" a fixed label of the step in progress, so that a failure can be placed without showing
    the message of a library.
    """
    at = {} if at is None else at
    at["step"] = "receipt"
    path = receipt_path(entry, store)
    if not path.is_file():
        return None
    receipt = json.loads(path.read_text(encoding="utf-8"))
    same = all(receipt.get(k) == entry[k] for k in ("request_sha256", "request", "cell_key", "start_date", "end_date"))
    if receipt.get("status") != "COMPLETE" or not same:
        raise A3StoreError("receipt does not match the planned request")
    first = _date_epoch(receipt["start_date"])
    count = 24 * ((_date_epoch(receipt["end_date"]) - first) // 86400 + 1)
    expected = first + HOUR * np.arange(count, dtype=np.int64)
    recorded = {item["path"]: item for item in receipt["files"]}
    if not receipt["netcdf_files"]:
        raise A3StoreError("receipt lists no NetCDF file")
    at["step"] = "open"
    import xarray as xr
    values = {}
    for relative in receipt["netcdf_files"]:
        at["step"] = "checksum"
        file = output_path(relative)
        item = recorded.get(relative)
        if not file.is_relative_to(output_path(store)) or item is None:
            raise A3StoreError("NetCDF file outside the store or absent from its receipt")
        if not file.is_file() or file.stat().st_size != item["bytes"] or sha256(file) != item["sha256"]:
            raise A3StoreError("stored weather file changed since its receipt")
        at["step"] = "open"
        with xr.open_dataset(file, engine="netcdf4", cache=False) as ds:
            at["step"] = "time axis"
            name = next((x for x in ("valid_time", "time") if x in ds.coords), None)
            if name is None:
                raise A3StoreError("missing time coordinate")
            times = np.asarray(ds[name].values).reshape(-1)
            if not np.issubdtype(times.dtype, np.datetime64):
                raise A3StoreError("time coordinate was not decoded as time stamps")
            if not np.array_equal(times.astype("datetime64[s]").astype(np.int64), expected):
                raise A3StoreError("hourly UTC axis differs from the window of the receipt")
            at["step"] = "variable"
            for short, long in NAMES.items():
                key = next((x for x in (short, long) if x in ds.data_vars), None)
                if key is None:
                    continue
                if short in values:
                    raise A3StoreError("duplicate weather variable")
                if str(ds[key].attrs.get("units", "")).replace(" ", "") not in UNITS[short]:
                    raise A3StoreError(f"unexpected units for {short}")
                array = np.asarray(ds[key].values, dtype=np.float32).reshape(-1)
                if array.size != count:
                    raise A3StoreError("variable length differs from the hourly axis")
                values[short] = array
    if set(values) != set(NAMES):
        raise A3StoreError(f"variables missing: {sorted(set(NAMES) - set(values))}")
    return first, values

def read_store(store=STORE):
    """(index, spans, counts, overlap): {cell key: cell series}, {cell key: [(first stamp, hours) per request]},
    requests planned and read, and the overlap report summed over cells. A request without a receipt contributes
    nothing; more of them than MAX_REQUESTS_WITHOUT_RECEIPT stops the stage before any file is read. Requests of one
    cell are kept in the order of the plan (step 1: the first is kept)."""
    plan = json.loads(output_path(f"{store}/{SOURCE}/{PLAN_NAME}").read_text(encoding="utf-8"))
    entries = plan["requests"]
    without = sum(not receipt_path(entry, store).is_file() for entry in entries)
    if without > MAX_REQUESTS_WITHOUT_RECEIPT:
        raise A3StoreError(f"{without} of the {len(entries)} planned requests have no receipt; the decision of the PI "
                           f"covers {MAX_REQUESTS_WITHOUT_RECEIPT}. Nothing was read")
    by_cell, read = {}, 0
    for position, entry in enumerate(entries):
        at = {}
        try:
            got = read_request(entry, store, at)
        except A3StoreError as error:
            raise A3StoreError(f"Request at position {position} of the plan: {error}") from None
        except Exception as error:  # noqa: BLE001 - library messages may carry the path of the request, so only the class is shown
            raise A3StoreError(f"Request at position {position} of the plan could not be read at the step "
                               f"'{at.get('step')}' ({type(error).__name__}; message withheld)") from None
        if got is None:
            continue
        read += 1
        by_cell.setdefault(entry["cell_key"], []).append(got)
        if read % 500 == 0:
            log("requests read", read)
    index, spans = {}, {}
    overlap = {"overlap_stamps": 0, "max_abs_difference": {n: None for n in NAMES}, "finite_mismatch": {n: 0 for n in NAMES}}
    for key in list(by_cell):
        requests = by_cell.pop(key)
        index[key], report = a3d.assemble_cell(requests, tuple(NAMES))
        spans[key] = [(int(first), len(values["tp"])) for first, values in requests]
        overlap["overlap_stamps"] += report["overlap_stamps"]
        for n in NAMES:
            overlap["finite_mismatch"][n] += report["finite_mismatch"][n]
            worst = report["max_abs_difference"][n]
            if worst is not None:
                previous = overlap["max_abs_difference"][n]
                overlap["max_abs_difference"][n] = worst if previous is None else max(previous, worst)
    return index, spans, {"requests_planned": len(entries), "requests_read": read}, overlap

def check_overlaps(overlap):
    """Step 1: where two requests of one cell overlap, the values must agree."""
    worse = {n: d for n, d in overlap["max_abs_difference"].items() if d is not None and d > OVERLAP_TOLERANCE[n]}
    uneven = {n: k for n, k in overlap["finite_mismatch"].items() if k}
    if worse or uneven:
        raise A3StoreError(f"Overlapping requests disagree: largest absolute differences {overlap['max_abs_difference']}, "
                           f"stamps missing in one request only {overlap['finite_mismatch']}, "
                           f"overlapping stamps {overlap['overlap_stamps']}")

def stamp_convention(index, spans):
    """Step 2: (convention, hour-ending count, hour-beginning count, cell-days sampled); raises
    a3_derive.StampConventionError when the larger count is below 90% of the cell-days decided.

    Population: every UTC date inside a request of a cell (cells in the order of their keys, dates ascending) on which
    round4.solar_utc_minutes gives a sunrise and a sunset at the centre of the cell. Sample: 2,000 of them without
    replacement, numpy.random.default_rng(20261111). The sunrise and the sunset of a date are the ones the solar
    equations give for it (minutes after 00:00 UTC of that date, which may fall on the neighbouring UTC date).
    """
    keys = sorted(index)
    cell_of, day_number = [], []
    for i, key in enumerate(keys):
        days = np.unique(np.concatenate([np.arange(first // 86400, (first + HOUR * (n - 1)) // 86400 + 1, dtype=np.int64)
                                         for first, n in spans[key]]))
        cell_of.append(np.full(len(days), i, dtype=np.int64))
        day_number.append(days)
    cell_of, day_number = np.concatenate(cell_of), np.concatenate(day_number)
    lat = np.array([float(k.split(",")[0]) for k in keys])
    lon = np.array([float(k.split(",")[1]) for k in keys])
    rise, set_ = r4.solar_utc_minutes(lat[cell_of], lon[cell_of], day_number.astype("datetime64[D]"))
    eligible = np.flatnonzero(np.isfinite(rise) & np.isfinite(set_))
    rng = np.random.default_rng(SEED)
    pick = np.sort(rng.choice(eligible, size=min(SAMPLE_CELL_DAYS, len(eligible)), replace=False))
    votes = []
    for j in pick:
        midnight = int(day_number[j]) * 86400
        votes.append(a3d.sunrise_vote(index[keys[int(cell_of[j])]], midnight + 60.0 * rise[j], midnight + 60.0 * set_[j]))
    n_ending, n_beginning = a3d.count_votes(votes)
    log("stamp convention: cell-days sampled", len(pick), "hour-ending", n_ending, "hour-beginning", n_beginning)
    return a3d.decide_convention(n_ending, n_beginning), n_ending, n_beginning, len(pick)

def text_keys(series):
    """Cell keys as Python objects (text, or a missing value), whatever the string dtype of the pandas version."""
    return series.to_numpy(dtype=object)

def check_extra(extra, keys, reference, terms, label):
    """Step 8: one row per key, the row order of the frame it extends, values in their ranges, terms missing together.

    In a3_prep each extra frame is built from the key columns of the frame it extends, so the comparison of the order
    cannot fail there; it is kept as the assertion that the specification asks for. The order is enforced where the
    frames are used: a one-to-one merge on session_hash (main sample and cohort) and a comparison of user_hash and
    date_key row by row (panel), as in A1.
    """
    if len(extra) != len(reference) or extra.duplicated(keys).any():
        raise RuntimeError(f"{label}: not one row per key")
    for k in keys:
        if not (extra[k].to_numpy(dtype=object) == reference[k].to_numpy(dtype=object)).all():
            raise RuntimeError(f"{label}: row order differs from the frame it extends")
    finite = np.isfinite(extra[terms].to_numpy(float))
    if (finite.any(axis=1) != finite.all(axis=1)).any():
        raise RuntimeError(f"{label}: the added variables are not missing together")
    for name in terms:
        low, high = RANGES[name]
        x = extra[name].to_numpy(float)
        x = x[np.isfinite(x)]
        if len(x) and (x.min() < low or x.max() > high):
            raise RuntimeError(f"{label}: {name} outside [{low:g}, {high:g}] (smallest {x.min():.6g}, largest {x.max():.6g})")

def distribution(values):
    """5th, 25th, 50th, 75th and 95th percentiles and the share of exact zeros among the rows with a value."""
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if not len(x):
        return None
    q = np.quantile(x, [.05, .25, .5, .75, .95])
    return {**{k: round(float(v), 3) for k, v in zip(("p05", "p25", "p50", "p75", "p95"), q)},
            "share_zero": round(float((x == 0).mean()), 3)}

def epoch_seconds(series, label):
    """A column of UTC epoch seconds as float; stops when its finite values cannot be epoch seconds of 2000 to 2030."""
    x = series.to_numpy(float)
    finite = x[np.isfinite(x)]
    if len(finite) and (finite.min() < 946684800 or finite.max() > 1893456000):
        raise RuntimeError(f"{label} is not in UTC epoch seconds")
    return x

def runner_day_bounds(panel, zone):
    """(start, end) of each runner-day in UTC epoch seconds, by the rule of the temperature panel.

    That rule (derive.runner_days of the heat-behaviour analysis) takes the local midnights of the date and of the next
    date in the runner's usual zone, localised with nonexistent="shift_forward" and ambiguous="NaT", so a day has 23 or
    25 hours when the clock changes. The panel stores neither bound, only noon_utc, which it defined as the start plus
    twelve hours. Both midnights are computed here from date_key and the usual zone (`zone`, indexed by user_hash, as
    round4.runner_zone gives it), and the stage stops unless every start equals noon_utc minus twelve hours. Starts that
    all reproduce show that the zone gives the midnights of the panel on every date of the panel; the end of the last
    day of a run of consecutive days has no later start to be compared with. The stage also stops on a day shorter than
    23 hours or longer than 25, a limit that the temperature rule does not have above (between 2005 and 2018 only two
    Antarctic zones have such days).
    """
    noon = epoch_seconds(panel.noon_utc, "noon_utc")
    names = panel.user_hash.map(zone).to_numpy(dtype=object)
    if not all(isinstance(name, str) for name in names) or not np.isfinite(noon).all():
        raise RuntimeError("Panel runner without a usual zone, or runner-day without a noon")
    dates = pd.to_datetime(panel.date_key.to_numpy(dtype=object), format="%Y-%m-%d")
    origin, second = pd.Timestamp("1970-01-01", tz="UTC"), pd.Timedelta(seconds=1)
    start, end = np.full(len(panel), np.nan), np.full(len(panel), np.nan)
    for name in pd.unique(names):
        here = np.flatnonzero(names == name)
        for bound, days in ((start, dates[here]), (end, dates[here] + pd.Timedelta(days=1))):
            local = pd.DatetimeIndex(days).tz_localize(name, nonexistent="shift_forward", ambiguous="NaT")
            bound[here] = np.asarray((local.tz_convert("UTC") - origin) / second, dtype=float)
    if not (np.isfinite(start).all() and np.isfinite(end).all()) or np.abs(start - (noon - 12 * HOUR)).max() >= 0.5:
        raise RuntimeError("Runner-days whose local midnights do not reproduce the day of the temperature panel (the "
                           "usual zone does not give the midnights the panel was built with)")
    if (end - start).min() < 23 * HOUR or (end - start).max() > 25 * HOUR:
        raise RuntimeError("Runner-days shorter than 23 hours or longer than 25")
    return start, end

def prep_summary(counts, votes, overlap, frames):
    """(public summary, frames that fail the coverage rule).

    Step 5: a frame fails when more than 1% of its rows lack the A3 variables (main sample and panel: the three daily
    variables; fixed-speed cohort: the two session-hour variables). Step 7: aggregates only, shares to three decimals
    and no count of rows without A3 weather. `frames` is {label: (frame, added terms)}.
    """
    convention, n_ending, n_beginning, sampled = votes
    without = {k: int((~np.isfinite(f[terms].to_numpy(float)).all(axis=1)).sum()) for k, (f, terms) in frames.items()}
    failed = [k for k, (f, _) in frames.items() if 100 * without[k] > MAX_PERCENT_WITHOUT * len(f)]
    summary = {
        "requests_planned": counts["requests_planned"], "requests_read": counts["requests_read"],
        "stamp_convention": {"cell_days_sampled": sampled, "hour_ending": n_ending, "hour_beginning": n_beginning,
                             "used": convention},
        "largest_absolute_difference_between_overlapping_requests": {UNIT_LABEL[n]: overlap["max_abs_difference"][n] for n in NAMES},
        "share_with_a3_weather": {k: round(1.0 - without[k] / len(f), 3) for k, (f, _) in frames.items()},
        "coverage_rule": {"maximum_percent_without_a3_weather": MAX_PERCENT_WITHOUT, "passed": not failed, "failed_in": failed},
        "distributions": {k: {n: distribution(f[n]) for n in terms} for k, (f, terms) in frames.items()},
    }
    return summary, failed
