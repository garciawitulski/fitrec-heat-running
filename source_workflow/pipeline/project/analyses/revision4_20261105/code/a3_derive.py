"""Derivations of analysis A3 of round 4 (omitted weather: precipitation, wind and solar radiation).

Pure functions of arrays: no project import, no file access, nothing printed. The rules are those of
.paper_build/a3_20261111/SPEC_A3.md (section "Preparation, stage a3_prep"); each function states the rule it implements.
analyses/revision4_20261105/code/round4_a3.py reads the store and calls these functions; the tests on synthetic series
are in .paper_build/a3_20261111/tests/test_a3_derive.py.

Conventions shared by every function
- Time is UTC epoch seconds. A stamp is a whole UTC hour (a multiple of 3600).
- A cell series is a dictionary {"first": epoch of its first stamp, "tp": array, "ssrd": array, "u10": array,
  "v10": array}; position k of each array is the stamp first + 3600 * k. A stamp outside the arrays does not exist; a
  stamp that exists may hold a non-finite value. Both count as missing.
- Units in: tp in m, ssrd in J/m2, u10 and v10 in m/s. Units out: precipitation in mm, wind speed in m/s, daily solar
  radiation in MJ/m2, session solar radiation in W/m2.
- Instantaneous variables (u10, v10) hold the value at the stamp. Accumulated variables (tp, ssrd) hold the amount of
  one hour: the hour that ends at the stamp ("hour_ending") or the hour that begins at it ("hour_beginning").
"""
from __future__ import annotations

from fractions import Fraction
import math

import numpy as np

HOUR = 3600
VARIABLES = ("tp", "ssrd", "u10", "v10")
HOUR_ENDING = "hour_ending"
HOUR_BEGINNING = "hour_beginning"
CONVENTIONS = (HOUR_ENDING, HOUR_BEGINNING)
MIN_DAY_STAMPS = 23                 # a local day has 23, 24 or 25 whole hours (as derive.MIN_DAY_HOURS for temperature)
SUNRISE_THRESHOLD_J_M2 = 1000.0     # step 2 of the specification
MIN_CONVENTION_SHARE = "0.9"        # step 2 of the specification (text, so that the comparison is exact)


class StampConventionError(RuntimeError):
    """The stamp convention of the accumulated variables cannot be determined under the rule fixed in advance."""


# ---------------------------------------------------------------- whole hours

def floor_hour(t):
    """The last whole hour at or before t."""
    return int(math.floor(float(t) / HOUR)) * HOUR


def ceil_hour(t):
    """The first whole hour at or after t."""
    return int(math.ceil(float(t) / HOUR)) * HOUR


def _check_convention(convention):
    if convention not in CONVENTIONS:
        raise ValueError(f"Unknown stamp convention: {convention}")


def _usable(start, end):
    return bool(np.isfinite(start) and np.isfinite(end) and end > start)


# ---------------------------------------------------------------- step 1: hourly series of a cell

def assemble_cell(requests, variables=VARIABLES):
    """One hourly series per cell from the series of its requests.

    Rule (step 1): stamps are whole UTC hours; where two requests of one cell overlap, the values are compared and the
    first is kept. `requests` is a list of (first_stamp, {variable: array}) in the order in which the requests are to
    be kept (the order of the plan). Returns (series, report). In the series, stamps that no request covers hold NaN.
    The report has, per variable, the largest absolute difference between a kept and a later value where both are
    finite (None when no such pair exists) and the number of overlapping stamps where one is finite and the other is
    not, plus the number of overlapping stamps. Deciding whether the requests agree is left to the caller.
    """
    if not requests:
        raise ValueError("A cell needs at least one request")
    spans = []
    for first, values in requests:
        first = int(first)
        if first % HOUR:
            raise ValueError("The first stamp of a request is not a whole hour")
        lengths = {len(values[name]) for name in variables}
        if len(lengths) != 1:
            raise ValueError("The variables of a request differ in length")
        spans.append((first, lengths.pop()))
    start = min(first for first, _ in spans)
    stop = max(first + HOUR * n for first, n in spans)
    total = (stop - start) // HOUR
    out = {name: np.full(total, np.nan, dtype=np.result_type(*[np.asarray(v[name]).dtype for _, v in requests], np.float32))
           for name in variables}
    covered = np.zeros(total, dtype=bool)
    report = {"overlap_stamps": 0, "max_abs_difference": {name: None for name in variables},
              "finite_mismatch": {name: 0 for name in variables}}
    for (first, n), (_, values) in zip(spans, requests):
        a = (first - start) // HOUR
        block = slice(a, a + n)
        already = covered[block].copy()
        if already.any():
            report["overlap_stamps"] += int(already.sum())
            for name in variables:
                kept = out[name][block][already].astype(np.float64)
                later = np.asarray(values[name])[already].astype(np.float64)
                both = np.isfinite(kept) & np.isfinite(later)
                report["finite_mismatch"][name] += int((np.isfinite(kept) != np.isfinite(later)).sum())
                if both.any():
                    worst = float(np.abs(kept[both] - later[both]).max())
                    previous = report["max_abs_difference"][name]
                    report["max_abs_difference"][name] = worst if previous is None else max(previous, worst)
        new = ~already
        for name in variables:
            target = out[name][block]                 # a view: the assignment below writes into the cell series
            target[new] = np.asarray(values[name])[new]   # the first request that covers a stamp is kept
        covered[block] = True
    series = {"first": int(start), **out}
    return series, report


def values_at(series, name, first_stamp, count):
    """Values of one variable at `count` consecutive stamps from `first_stamp`, as float64; NaN where the series has no
    stamp (the same overlay rule as derive.hourly for temperature)."""
    out = np.full(max(int(count), 0), np.nan)
    if count <= 0:
        return out
    offset = int(first_stamp) - int(series["first"])
    if offset % HOUR:
        raise ValueError("Stamps must be whole hours")
    a = offset // HOUR
    array = series[name]
    low, high = max(a, 0), min(a + int(count), len(array))
    if high > low:
        out[low - a:high - a] = array[low:high]
    return out


# ---------------------------------------------------------------- step 2: stamp convention of tp and ssrd

def sunrise_vote(series, sunrise, sunset, threshold=SUNRISE_THRESHOLD_J_M2):
    """Vote of one cell-day on the stamp convention: HOUR_ENDING, HOUR_BEGINNING or None (not decided).

    Rule (step 2): find the first stamp of the morning with ssrd above the threshold. If it is the whole hour that ends
    the hour containing sunrise, the cell-day votes hour-ending; if it is the whole hour that begins that hour, it votes
    hour-beginning. `sunrise` and `sunset` are epoch seconds of the same solar day.

    Fixed here because the specification does not say it: the morning is every stamp from solar midnight (the midpoint
    of sunrise and sunset minus twelve hours) to solar noon (that midpoint), both included. The cell-day is not decided
    when no stamp of the morning is above the threshold, when any stamp of the morning before the one found is missing
    or not finite, when the stamp found is the first of the morning (nothing shows that it was dark before it), or when
    the stamp found is neither of the two whole hours named by the rule.
    """
    if not _usable(sunrise, sunset):
        return None
    noon = (float(sunrise) + float(sunset)) / 2
    first = ceil_hour(noon - 12 * HOUR)
    count = (floor_hour(noon) - first) // HOUR + 1
    if count < 2:
        return None
    values = values_at(series, "ssrd", first, count)
    above = values > threshold                       # False where the value is missing
    if not above.any():
        return None
    k = int(np.argmax(above))
    if k == 0 or not np.isfinite(values[:k]).all():
        return None
    found = first + k * HOUR
    begins = floor_hour(sunrise)                     # the hour containing sunrise is [begins, begins + 3600)
    if found == begins + HOUR:
        return HOUR_ENDING
    if found == begins:
        return HOUR_BEGINNING
    return None


def count_votes(votes):
    """(hour-ending count, hour-beginning count) of an iterable of votes."""
    votes = list(votes)
    return sum(v == HOUR_ENDING for v in votes), sum(v == HOUR_BEGINNING for v in votes)


def decide_convention(n_ending, n_beginning, minimum_share=MIN_CONVENTION_SHARE):
    """The convention with the larger count; StampConventionError when it cannot be decided.

    Rule (step 2): the convention with the larger count is used; if the larger count is below 90% of the cell-days
    decided (those that voted one way or the other), the stage stops. No cell-day decided, or a tie, also stops.
    """
    n_ending, n_beginning = int(n_ending), int(n_beginning)
    decided = n_ending + n_beginning
    larger = max(n_ending, n_beginning)
    if decided == 0 or n_ending == n_beginning or larger < Fraction(str(minimum_share)) * decided:
        raise StampConventionError(
            f"Stamp convention of the accumulated variables not determined: {n_ending} cell-days hour-ending, "
            f"{n_beginning} hour-beginning, required share of the larger count {minimum_share}")
    return HOUR_ENDING if n_ending > n_beginning else HOUR_BEGINNING


# ---------------------------------------------------------------- step 3: local day

def instant_day_stamps(day_start, day_end):
    """(first stamp, count) of the stamps h with day_start <= h < day_end.

    Rule (step 3, wind): the stamps of the temperature (derive.day_hours): from the first whole hour at or after the
    start of the local day to the last whole hour before its end.
    """
    first = ceil_hour(day_start)
    last = ceil_hour(day_end) - HOUR                 # the last whole hour strictly before day_end
    return first, max((last - first) // HOUR + 1, 0)


def accumulated_day_stamps(day_start, day_end, convention):
    """(first stamp, count) of the stamps of an accumulated variable whose hour belongs to the local day.

    Rule (step 3, precipitation and radiation): day_start < h <= day_end if the stamps are hour-ending,
    day_start <= h < day_end if they are hour-beginning.
    """
    _check_convention(convention)
    if convention == HOUR_BEGINNING:
        return instant_day_stamps(day_start, day_end)
    first = floor_hour(day_start) + HOUR             # the first whole hour strictly after day_start
    last = floor_hour(day_end)                       # the last whole hour at or before day_end
    return first, max((last - first) // HOUR + 1, 0)


def _complete(count, *arrays):
    """Completeness of a variable of a day: at least 23 stamps, and every stamp exists and is finite."""
    return count >= MIN_DAY_STAMPS and all(np.isfinite(a).all() for a in arrays)


def daily_parts(series, day_start, day_end, convention):
    """(precipitation mm, mean wind speed m/s, solar radiation MJ/m2) of one local day, each missing on its own.

    Rules (step 3):
    - wind: mean over the stamps day_start <= h < day_end of the hourly speeds sqrt(u10^2 + v10^2) (the mean of the
      speeds, not the speed of the mean components);
    - precipitation: 1000 * sum(max(tp, 0)) over the stamps of accumulated_day_stamps;
    - solar radiation: sum(max(ssrd, 0)) / 1e6 over the same stamps;
    - completeness, per variable: missing (NaN) unless the day has at least 23 stamps of that variable and every one
      of them exists and is finite. Days of 23 and 25 hours are used with the stamps they have. Nothing is imputed.
    """
    nan = float("nan")
    if not _usable(day_start, day_end):
        return nan, nan, nan
    first, count = instant_day_stamps(day_start, day_end)
    u = values_at(series, "u10", first, count)
    v = values_at(series, "v10", first, count)
    wind = float(np.sqrt(u * u + v * v).mean()) if _complete(count, u, v) else nan
    first, count = accumulated_day_stamps(day_start, day_end, convention)
    tp = values_at(series, "tp", first, count)
    precipitation = float(1000.0 * np.maximum(tp, 0.0).sum()) if _complete(count, tp) else nan
    ssrd = values_at(series, "ssrd", first, count)
    radiation = float(np.maximum(ssrd, 0.0).sum() / 1e6) if _complete(count, ssrd) else nan
    return precipitation, wind, radiation


def daily_values(series, day_start, day_end, convention):
    """daily_parts with the joint rule (step 3): the three daily variables are missing together unless all three are
    available."""
    parts = daily_parts(series, day_start, day_end, convention)
    if not all(np.isfinite(p) for p in parts):
        return float("nan"), float("nan"), float("nan")
    return parts


def daily_table(index, keys, starts, ends, convention):
    """Array (rows, 3) of daily_values, columns precipitation (mm), wind speed (m/s), solar radiation (MJ/m2).

    `index` is {cell key: cell series}; a row whose key is not text or has no series in the index is missing.
    """
    _check_convention(convention)
    keys, starts, ends = list(keys), np.asarray(starts, dtype=float), np.asarray(ends, dtype=float)
    if not len(keys) == len(starts) == len(ends):
        raise ValueError("Keys, starts and ends differ in length")
    out = np.full((len(keys), 3), np.nan)
    for i, key in enumerate(keys):
        series = index.get(key) if isinstance(key, str) else None
        if series is not None:
            out[i] = daily_values(series, starts[i], ends[i], convention)
    return out


# ---------------------------------------------------------------- step 4: session hours

def bracket_stamps(start, end):
    """The stamps from floor(start) to ceil(end), both included, as a list.

    Rule (step 4, wind): the bracket of the session temperature. This is the rule of
    stage1c_full_acquire.bracket_hours, written again here because this module imports nothing from the project;
    round4_a3.py passes the project function itself.
    """
    return list(range(floor_hour(start), ceil_hour(end) + 1, HOUR))


def session_accumulated_stamps(start, end, convention):
    """(first stamp, count) of the stamps of an accumulated variable whose hour overlaps the session.

    Rule (step 4, solar radiation): the clock hours [k, k + 3600) that share a positive length of time with the session
    are those from floor(start) to ceil(end) - 3600 (a session that ends exactly on a whole hour does not reach the
    hour that begins there; one that starts exactly on a whole hour does not reach the hour that ends there). Their
    stamps are k + 3600 if the stamps are hour-ending and k if they are hour-beginning. A session of no length that
    starts on a whole hour overlaps no hour (count 0).
    """
    _check_convention(convention)
    first_hour = floor_hour(start)
    last_hour = ceil_hour(end) - HOUR
    count = max((last_hour - first_hour) // HOUR + 1, 0)
    return (first_hour + HOUR if convention == HOUR_ENDING else first_hour), count


def session_values(series, start, end, convention, bracket=bracket_stamps):
    """(mean wind speed m/s, mean solar radiation W/m2) over the hours of one session.

    Rules (step 4):
    - wind: mean of the hourly speeds sqrt(u10^2 + v10^2) over the stamps of `bracket(start, end)`, unweighted, as the
      session temperature;
    - solar radiation: mean of max(ssrd, 0) / 3600 over the stamps of session_accumulated_stamps, unweighted;
    - missing when any stamp needed is missing or not finite (or when there is no stamp), and the two are missing
      together.
    """
    nan = float("nan")
    if not (np.isfinite(start) and np.isfinite(end)) or end < start:
        return nan, nan
    stamps = [int(h) for h in bracket(start, end)]
    if not stamps or any(b - a != HOUR for a, b in zip(stamps, stamps[1:])):
        return nan, nan
    u = values_at(series, "u10", stamps[0], len(stamps))
    v = values_at(series, "v10", stamps[0], len(stamps))
    first, count = session_accumulated_stamps(start, end, convention)
    ssrd = values_at(series, "ssrd", first, count)
    if count < 1 or not (np.isfinite(u).all() and np.isfinite(v).all() and np.isfinite(ssrd).all()):
        return nan, nan
    return float(np.sqrt(u * u + v * v).mean()), float((np.maximum(ssrd, 0.0) / 3600.0).mean())


def session_table(index, keys, starts, ends, convention, bracket=bracket_stamps):
    """Array (rows, 2) of session_values, columns wind speed (m/s) and solar radiation (W/m2); rows without a text key
    or without a series in the index are missing."""
    _check_convention(convention)
    keys, starts, ends = list(keys), np.asarray(starts, dtype=float), np.asarray(ends, dtype=float)
    if not len(keys) == len(starts) == len(ends):
        raise ValueError("Keys, starts and ends differ in length")
    out = np.full((len(keys), 2), np.nan)
    for i, key in enumerate(keys):
        series = index.get(key) if isinstance(key, str) else None
        if series is not None:
            out[i] = session_values(series, starts[i], ends[i], convention, bracket)
    return out
