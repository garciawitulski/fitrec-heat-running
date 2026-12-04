"""Pure, outcome-association-blind Stage 1B signal and selection diagnostics.

No file access, weather lookup, model fitting or confirmation access occurs here.
Returned arrays and fingerprints are participant-level PRIVATE objects. Segment
outputs contain selection counts only, never HR means or fitted associations.
"""
from __future__ import annotations

import hashlib
import math
import struct

import numpy as np
from pyproj import Geod


GEO = Geod(ellps='WGS84')
FIELDS = ('timestamp', 'heart_rate', 'latitude', 'longitude', 'altitude', 'speed')
CACHE_FIELDS = dict(zip(FIELDS, ('raw_t', 'raw_hr', 'raw_lat', 'raw_lon', 'raw_alt', 'raw_speed')))
DEFAULT_SEGMENTS = {
    'minutes': [1, 2, 3, 5], 'speed_cv_max': [.10, .15], 'hr_lag_seconds': [30, 60, 90],
    'stability_modes': ['speed', 'speed_and_grade'], 'grade_absolute_max': .10,
    'grade_sd_max': .02, 'workload_history_seconds': [30, 60, 90],
    'grade_units_status': 'RAW_ALTITUDE_UNIT_UNRESOLVED_JOINT_GRADE_DIAGNOSTIC_ONLY',
    'reference_minutes': 2, 'reference_speed_cv_max': .10, 'reference_hr_lag_seconds': 60,
}


def _extract(record):
    arrays = {}
    invalid = []
    for field in FIELDS:
        value = record.get(field, record.get(CACHE_FIELDS[field], []))
        try:
            array = np.asarray([] if value is None else value, dtype=np.float64)
            if array.ndim != 1:
                raise ValueError('Expected one-dimensional signal')
            arrays[field] = array.copy()
        except (TypeError, ValueError):
            arrays[field] = np.array([], dtype=np.float64)
            invalid.append(field)
    return arrays, invalid


def _canonical(values):
    array = np.array(values, dtype='<f8', copy=True, order='C')
    array[array == 0] = 0.0  # Numerically equal signed zeros use the same encoding.
    array[np.isnan(array)] = np.nan  # Canonical missing bit pattern.
    return array


def trace_fingerprints(record):
    """Hash original numeric arrays in original order, with lengths/field tags.

    IDs, pseudonyms, outcome associations and environmental values are excluded.
    Full-trace equality is numerical array equality, including reported speed;
    event equality additionally requires the parent's runner/canonical-clock rule.
    """
    arrays, invalid = _extract(record)
    def digest(fields):
        result = hashlib.sha256(b'fitrec-stage1b-numeric-trace-v1\0')
        for field in fields:
            result.update(field.encode('ascii') + b'\0')
            result.update(struct.pack('<Q', len(arrays[field])))
            result.update(_canonical(arrays[field]).tobytes())
        return result.hexdigest()

    trajectory_fields = ('timestamp', 'latitude', 'longitude')
    return {'exact_full_trace_sha256': digest(FIELDS) if not invalid else None,
            'trajectory_timestamp_sha256': digest(trajectory_fields) if not any(field in invalid for field in trajectory_fields) else None,
            'fingerprint_status': 'INVALID_NUMERIC_ARRAY_PARTIAL_SIGNATURES_ONLY' if invalid else 'PRIVATE_ORIGINAL_ARRAY_SIGNATURES'}


def _unique_rows(matrix):
    values = _canonical(matrix)
    rows = values.view(np.dtype((np.void, values.dtype.itemsize * values.shape[1]))).ravel()
    _, first, counts = np.unique(rows, return_index=True, return_counts=True)
    return np.sort(first), counts


def _different(values):
    return len(_unique_rows(np.asarray(values).reshape(len(values), -1))[0]) > 1


def repair_raw_arrays(record, collision_thresholds=(0, .01, .05, .10, .20), primary_collision_fraction=.05):
    """Deduplicate exact points and median-collapse contiguous same-second rows.

    Collision fractions use ALL original points in repeated floor(timestamp)
    seconds, divided by all original points. Exact duplicates count toward this
    conservative threshold; a post-exact-dedup fraction is reported separately.
    Collapse preserves encounter order and never sorts timestamps to repair them.
    The representative timestamp is also a finite median, so subsecond endpoint
    changes are explicitly reported. Missing components remain missing if a group
    has no finite value. Misaligned optional altitude/speed are flagged and treated
    as unavailable for point collapse; their unmodified arrays remain fingerprinted.
    """
    thresholds = tuple(float(value) for value in collision_thresholds)
    if any(not math.isfinite(value) or not 0 <= value <= 1 for value in (*thresholds, primary_collision_fraction)):
        raise ValueError('Collision thresholds must be finite fractions between zero and one')
    arrays, invalid = _extract(record)
    n = len(arrays['timestamp'])
    required = ('heart_rate', 'latitude', 'longitude')
    mismatch = any(len(arrays[field]) != n for field in required)
    required_invalid = [field for field in invalid if field in ('timestamp', *required)]
    metrics = {
        'original_points': n, 'invalid_numeric_array_count': len(invalid),
        'invalid_required_numeric_array_count': len(required_invalid),
        'optional_altitude_length_mismatch': len(arrays['altitude']) not in (0, n),
        'optional_speed_length_mismatch': len(arrays['speed']) not in (0, n),
        'optional_altitude_invalid_numeric': 'altitude' in invalid,
        'optional_speed_invalid_numeric': 'speed' in invalid,
        'sequence_length_mismatch': bool(mismatch), 'nonfinite_clock_points': int((~np.isfinite(arrays['timestamp'])).sum()),
        'original_decreasing_edges': int((np.diff(arrays['timestamp']) < 0).sum()),
        'original_equal_timestamp_edges': int((np.diff(arrays['timestamp']) == 0).sum()),
        'exact_point_duplicate_groups': 0, 'exact_duplicate_points_removed': 0,
        'same_second_collision_groups': 0, 'same_second_affected_points': 0,
        'same_second_affected_fraction': 0.0, 'collision_groups_hr_differs': 0,
        'collision_groups_gps_differs': 0, 'collision_groups_altitude_differs': 0,
        'collision_groups_equal_hr_different_gps': 0, 'collision_groups_subsecond_times_differ': 0,
        'post_exact_dedup_collision_groups': 0, 'post_exact_dedup_affected_fraction': 0.0,
        'post_exact_dedup_decreasing_edges': 0, 'original_decreases_explained_by_exact_duplicates': False,
        'median_collapsed_points_removed': 0, 'repaired_points': n,
        'remaining_decreasing_edges': 0, 'repair_performed': False,
        'strict_original_clock_eligible': False, 'exclude_all_repaired_clock_eligible': False,
        'repaired_clock_eligible': False, 'primary_collision_clock_eligible': False,
        'collision_fraction_primary_max': float(primary_collision_fraction),
        'repair_status': 'NOT_EVALUATED', 'altitude_absent': len(arrays['altitude']) == 0,
        'reported_speed_absent': len(arrays['speed']) == 0,
        'collision_fraction_definition': 'Original points in repeated floor(timestamp) seconds / original points; includes exact duplicates.',
    }
    if required_invalid or mismatch or n < 2 or metrics['nonfinite_clock_points']:
        metrics['repair_status'] = 'REJECTED_SHAPE_OR_NONFINITE_CLOCK_OR_TOO_SHORT'
        return {'metrics': metrics, 'arrays': arrays,
                'collision_sensitivity': [{'fraction_max': threshold, 'clock_eligible': False} for threshold in thresholds]}
    for field in ('altitude', 'speed'):
        if len(arrays[field]) != n:
            arrays[field] = np.full(n, np.nan)
    matrix = np.column_stack([arrays[field] for field in FIELDS])
    seconds = np.floor(arrays['timestamp'])
    _, inverse, counts = np.unique(seconds, return_inverse=True, return_counts=True)
    colliding = np.flatnonzero(counts > 1)
    metrics['same_second_collision_groups'] = len(colliding)
    metrics['same_second_affected_points'] = int(counts[colliding].sum())
    metrics['same_second_affected_fraction'] = metrics['same_second_affected_points'] / n
    for group in colliding:
        points = matrix[inverse == group]
        hr_differs = _different(points[:, 1])
        gps_differs = _different(points[:, 2:4])
        metrics['collision_groups_hr_differs'] += int(hr_differs)
        metrics['collision_groups_gps_differs'] += int(gps_differs)
        metrics['collision_groups_altitude_differs'] += int(_different(points[:, 4]))
        metrics['collision_groups_equal_hr_different_gps'] += int(not hr_differs and gps_differs)
        metrics['collision_groups_subsecond_times_differ'] += int(_different(points[:, 0]))
    keep, identical_counts = _unique_rows(matrix)
    metrics['exact_point_duplicate_groups'] = int((identical_counts > 1).sum())
    metrics['exact_duplicate_points_removed'] = n - len(keep)
    dedup = matrix[keep]
    metrics['post_exact_dedup_decreasing_edges'] = int((np.diff(dedup[:, 0]) < 0).sum())
    metrics['original_decreases_explained_by_exact_duplicates'] = bool(metrics['original_decreasing_edges'] > 0
                                                                      and metrics['post_exact_dedup_decreasing_edges'] == 0)
    dedup_seconds = np.floor(dedup[:, 0])
    _, residual_counts = np.unique(dedup_seconds, return_counts=True)
    metrics['post_exact_dedup_collision_groups'] = int((residual_counts > 1).sum())
    metrics['post_exact_dedup_affected_fraction'] = float(residual_counts[residual_counts > 1].sum() / len(dedup))
    boundaries = np.r_[0, np.flatnonzero(np.diff(dedup_seconds) != 0) + 1, len(dedup)]
    if np.any(np.diff(boundaries) > 1):
        repaired = np.empty((len(boundaries) - 1, len(FIELDS)))
        for i, (left, right) in enumerate(zip(boundaries[:-1], boundaries[1:])):
            block = dedup[left:right]
            for j in range(len(FIELDS)):
                finite = block[:, j][np.isfinite(block[:, j])]
                repaired[i, j] = np.median(finite) if len(finite) else np.nan
    else:
        repaired = dedup.copy()
    metrics['median_collapsed_points_removed'] = len(dedup) - len(repaired)
    metrics['repaired_points'] = len(repaired)
    metrics['repair_performed'] = len(repaired) != n
    metrics['remaining_decreasing_edges'] = int((np.diff(repaired[:, 0]) < 0).sum())
    metrics['repaired_start_shift_seconds'] = float(repaired[0, 0] - matrix[0, 0])
    metrics['repaired_end_shift_seconds'] = float(repaired[-1, 0] - matrix[-1, 0])
    metrics['strict_original_clock_eligible'] = bool(np.all(np.diff(matrix[:, 0]) > 0))
    metrics['repaired_clock_eligible'] = bool(len(repaired) >= 2 and metrics['post_exact_dedup_decreasing_edges'] == 0
                                            and np.all(np.isfinite(repaired[:, 0])) and np.all(np.diff(repaired[:, 0]) > 0))
    metrics['exclude_all_repaired_clock_eligible'] = bool(metrics['repaired_clock_eligible'] and not metrics['repair_performed'])
    metrics['primary_collision_clock_eligible'] = bool(metrics['repaired_clock_eligible'] and metrics['same_second_affected_fraction'] <= primary_collision_fraction)
    metrics['repair_status'] = ('REPAIRED_CLOCK_VALID' if metrics['repair_performed'] else 'UNCHANGED_CLOCK_VALID') if metrics['repaired_clock_eligible'] else 'REJECTED_REMAINING_NONINCREASING_CLOCK'
    if metrics['post_exact_dedup_decreasing_edges']:
        metrics['repair_status'] = 'REJECTED_DECREASE_AFTER_EXACT_DUPLICATE_REMOVAL'
    return {'metrics': metrics, 'arrays': {field: repaired[:, index].copy() for index, field in enumerate(FIELDS)},
            'collision_sensitivity': [{'fraction_max': threshold,
                                      'clock_eligible': bool(metrics['repaired_clock_eligible'] and metrics['same_second_affected_fraction'] <= threshold)}
                                     for threshold in thresholds]}


def _bin(t, values, valid, bins, step, max_gap):
    index = np.floor((t - t[0]) / step).astype(np.int64)
    good = valid & np.isfinite(values) & (index >= 0) & (index < bins)
    count = np.bincount(index[good], minlength=bins)
    total = np.bincount(index[good], weights=values[good], minlength=bins)
    out = np.divide(total, count, out=np.full(bins, np.nan), where=count > 0)
    observed = count > 0
    first = np.full(bins, np.inf)
    last = np.full(bins, -np.inf)
    np.minimum.at(first, index[good], t[good])
    np.maximum.at(last, index[good], t[good])
    positions = np.flatnonzero(observed)
    interpolated = np.zeros(bins, dtype=bool)
    for left, right in zip(positions[:-1], positions[1:]):
        if right > left + 1 and first[right] - last[left] <= max_gap:
            targets = np.arange(left + 1, right)
            out[targets] = np.interp(targets, [left, right], [out[left], out[right]])
            interpolated[targets] = True
    return out, observed, interpolated


def build_signal_grid(arrays, config):
    """Return PRIVATE HR/workload grids and scalar measurement-quality metrics."""
    q = config['quality']
    step = float(config['resampling']['primary_grid_seconds'])
    if not math.isfinite(step) or step <= 0:
        raise ValueError('Grid step must be positive and finite')
    data, invalid = _extract(arrays)
    t = data['timestamp']
    metrics = {'grid_valid': False, 'session_quality_pass': False, 'grid_bins': 0,
               'grid_step_seconds': step, 'grid_rejection_reason': 'INVALID_OR_NONINCREASING_ARRAYS'}
    empty = {key: np.array([], dtype=float) for key in ('heart_rate', 'speed', 'grade', 'altitude')}
    if any(field in invalid for field in ('timestamp', 'heart_rate', 'latitude', 'longitude')) or len(t) < 2 or not np.all(np.isfinite(t)) or np.any(np.diff(t) <= 0):
        return {'metrics': metrics, 'arrays': empty}
    if any(len(data[key]) != len(t) for key in ('heart_rate', 'latitude', 'longitude')):
        return {'metrics': metrics, 'arrays': empty}
    if len(data['altitude']) != len(t):
        data['altitude'] = np.full(len(t), np.nan)
    span = t[-1] - t[0]
    if not 0 < span <= 86400:
        metrics['grid_rejection_reason'] = 'DURATION_NONPOSITIVE_OR_OVER_ONE_DAY'
        return {'metrics': metrics, 'arrays': empty}
    bins = int(span // step)
    if bins < 1:
        return {'metrics': metrics, 'arrays': empty}
    hr, lat, lon, altitude = [data[key] for key in ('heart_rate', 'latitude', 'longitude', 'altitude')]
    valid_hr = np.isfinite(hr) & (hr >= q['hr_bpm_min']) & (hr <= q['hr_bpm_max'])
    valid_gps = np.isfinite(lat) & np.isfinite(lon) & (abs(lat) <= 90) & (abs(lon) <= 180) & ~((lat == 0) & (lon == 0))
    h, ho, hi = _bin(t, hr, valid_hr, bins, step, q['interpolation_gap_seconds_max'])
    y, go, gi = _bin(t, lat, valid_gps, bins, step, q['interpolation_gap_seconds_max'])
    x, _, _ = _bin(t, lon, valid_gps, bins, step, q['interpolation_gap_seconds_max'])
    a, ao, ai = _bin(t, altitude, np.isfinite(altitude), bins, step, q['interpolation_gap_seconds_max'])
    valid = np.isfinite(h) & np.isfinite(y) & np.isfinite(x)
    interpolation_fraction = float(((hi | gi) & valid).sum() / valid.sum()) if valid.any() else 1.0
    distance = np.full(bins, np.nan)
    edge_valid = np.isfinite(y[:-1]) & np.isfinite(y[1:]) & np.isfinite(x[:-1]) & np.isfinite(x[1:])
    if edge_valid.any():
        _, _, lengths = GEO.inv(x[:-1][edge_valid], y[:-1][edge_valid], x[1:][edge_valid], y[1:][edge_valid])
        distance[np.flatnonzero(edge_valid) + 1] = lengths
    speed = distance / step
    change = np.r_[np.nan, np.diff(a)]
    grade = np.divide(change, distance, out=np.full(bins, np.nan), where=np.isfinite(change) & np.isfinite(distance) & (distance > 0))
    duration = float(span / 60)
    hr_coverage, gps_coverage = float(np.isfinite(h).mean()), float(np.isfinite(y).mean())
    metrics.update(grid_valid=True, grid_rejection_reason=None, grid_bins=bins,
                   duration_minutes=duration, valid_grid_bins=int(valid.sum()),
                   hr_grid_coverage=hr_coverage, gps_grid_coverage=gps_coverage,
                   altitude_grid_coverage=float(np.isfinite(a).mean()),
                   observed_hr_grid_fraction=float(ho.mean()), observed_gps_grid_fraction=float(go.mean()),
                   observed_altitude_grid_fraction=float(ao.mean()), grid_interpolated_fraction=interpolation_fraction,
                   altitude_interpolated_grid_fraction=float(ai.mean()),
                   session_quality_pass=bool(q['duration_minutes_min'] <= duration <= q['duration_minutes_max']
                                            and hr_coverage >= q['hr_coverage_min'] and gps_coverage >= q['gps_coverage_min']
                                            and valid.sum() >= q['valid_resampled_observations_min']
                                            and interpolation_fraction <= q['interpolated_fraction_max']))
    return {'metrics': metrics, 'arrays': {'heart_rate': h, 'speed': speed, 'grade': grade, 'altitude': a}}


def _moments(windows):
    finite = np.isfinite(windows)
    count = finite.sum(axis=1)
    safe = np.where(finite, windows, 0.0)
    mean = np.divide(safe.sum(axis=1), count, out=np.full(len(windows), np.nan), where=count > 0)
    second = np.divide((safe * safe).sum(axis=1), count, out=np.full(len(windows), np.nan), where=count > 0)
    return finite, mean, np.sqrt(np.maximum(second - mean * mean, 0.0))


def _history_quality(speed, history_bins, q, valid_fraction):
    """Workload history is [t-history, t), never current/future load."""
    n = len(speed)
    result = np.zeros(n, dtype=bool)
    if n <= history_bins:
        return result
    finite = np.isfinite(speed)
    values = np.where(finite, speed, 0.0)
    bad = finite & ((speed < q['pause_speed_m_s']) | (speed > q['running_speed_m_s_max']))
    end = np.arange(history_bins, n)
    begin = end - history_bins
    cum_count = np.r_[0, np.cumsum(finite)]
    cum_value = np.r_[0.0, np.cumsum(values)]
    cum_bad = np.r_[0, np.cumsum(bad)]
    counts = cum_count[end] - cum_count[begin]
    mean = np.divide(cum_value[end] - cum_value[begin], counts, out=np.full(len(end), np.nan), where=counts > 0)
    result[end] = ((counts / history_bins >= valid_fraction) & ((cum_bad[end] - cum_bad[begin]) == 0)
                   & (mean >= q['running_speed_m_s_min']) & (mean <= q['running_speed_m_s_max']))
    return result


def evaluate_workload_segments(repaired_arrays, config, settings=None, *, skip_variants_when_session_ineligible=False):
    """Compare prespecified windows, CV limits, HR lags and workload histories.

    Nonoverlapping windows start at the first grid bin. HR at t+lag is paired
    with workload at t; no extrapolation beyond session end is allowed. Speed
    quality is evaluated independently of HR availability, so missing HR cannot
    hide a pause or an implausible speed. Joint grade selection remains diagnostic
    while raw altitude units are unresolved. Counts are BEFORE caller-level
    clock/repair/event/session eligibility restrictions.
    """
    supplied = settings or {}
    supplied = supplied.get('segments', supplied)
    s = {**DEFAULT_SEGMENTS, **supplied}
    q = config['quality']
    step = float(config['resampling']['primary_grid_seconds'])
    valid_fraction = float(config['planned_segments']['valid_fraction_min'])
    temporal = [*(60 * float(value) for value in s['minutes']), *s['hr_lag_seconds'], *s['workload_history_seconds']]
    if any(not math.isfinite(float(value)) or value <= 0 or not math.isclose(value / step, round(value / step)) for value in temporal):
        raise ValueError('Windows, lags and histories must be positive multiples of the grid step')
    grid = build_signal_grid(repaired_arrays, config)
    values = grid['arrays']
    evaluated = not skip_variants_when_session_ineligible or grid['metrics']['session_quality_pass']
    if not evaluated:
        values = {key: np.array([], dtype=float) for key in values}
    h, speed, grade, altitude = [values[name] for name in ('heart_rate', 'speed', 'grade', 'altitude')]
    n = len(speed)
    history_quality = {seconds: _history_quality(speed, int(round(seconds / step)), q, valid_fraction)
                       for seconds in s['workload_history_seconds']}
    lagged_hr = {}
    for lag in s['hr_lag_seconds']:
        offset = int(round(lag / step))
        shifted = np.full(n, np.nan)
        if offset < n:
            shifted[:-offset] = h[offset:]
        lagged_hr[lag] = shifted
    segment_counts, history_counts = [], []
    for minutes in s['minutes']:
        width = int(round(minutes * 60 / step))
        windows = n // width
        used = windows * width
        motion = speed[:used].reshape(windows, width)
        finite_speed, mean_speed, sd_speed = _moments(motion)
        speed_fraction = finite_speed.mean(axis=1)
        motion_ok = ((speed_fraction >= valid_fraction) & (mean_speed >= q['running_speed_m_s_min'])
                     & (mean_speed <= q['running_speed_m_s_max'])
                     & ~((motion < q['pause_speed_m_s']) | (motion > q['running_speed_m_s_max'])).any(axis=1))
        cv = np.divide(sd_speed, mean_speed, out=np.full(windows, np.inf), where=mean_speed > 0)
        grade_windows = grade[:used].reshape(windows, width)
        grade_finite, _, grade_sd = _moments(grade_windows)
        altitude_fraction = np.isfinite(altitude[:used].reshape(windows, width)).mean(axis=1)
        grade_coverage = (altitude_fraction >= .8) & (grade_finite.mean(axis=1) >= valid_fraction)
        grade_ok = grade_coverage & ~(np.abs(grade_windows) > s['grade_absolute_max']).any(axis=1) & (grade_sd <= s['grade_sd_max'])
        for lag in s['hr_lag_seconds']:
            hr_available = np.isfinite(lagged_hr[lag][:used].reshape(windows, width))
            paired = finite_speed & hr_available
            paired_fraction = paired.mean(axis=1)
            pair_ok = paired_fraction >= valid_fraction
            basic = pair_ok & motion_ok
            for limit in s['speed_cv_max']:
                for mode in s['stability_modes']:
                    if mode not in ('speed', 'speed_and_grade'):
                        raise ValueError('Unrecognized stability mode')
                    selected = basic & (cv <= limit)
                    if mode == 'speed_and_grade':
                        selected &= grade_ok
                    segment_counts.append({'window_minutes': float(minutes), 'speed_cv_max': float(limit),
                                           'hr_lag_seconds': int(lag), 'stability_mode': mode,
                                           'candidate_windows': windows, 'paired_coverage_windows': int(pair_ok.sum()),
                                           'motion_quality_windows': int(basic.sum()), 'grade_coverage_windows': int((basic & grade_coverage).sum()),
                                           'selected_segments': int(selected.sum()),
                                           'mean_paired_fraction_selected': float(paired_fraction[selected].mean()) if selected.any() else None,
                                           'grade_units_status': s['grade_units_status'] if mode == 'speed_and_grade' else 'NOT_USED'})
            for history in s['workload_history_seconds']:
                history_ok = history_quality[history][:used].reshape(windows, width)
                history_pair_fraction = (paired & history_ok).mean(axis=1)
                selected = basic & (history_pair_fraction >= valid_fraction)
                history_counts.append({'window_minutes': float(minutes), 'hr_lag_seconds': int(lag),
                                       'history_seconds': int(history), 'strict_speed_cv_required': False,
                                       'candidate_windows': windows, 'selected_segments': int(selected.sum()),
                                       'mean_paired_history_fraction_selected': float(history_pair_fraction[selected].mean()) if selected.any() else None})
    reference = {'speed': 0, 'speed_and_grade': 0}
    for row in segment_counts:
        if (row['window_minutes'] == s['reference_minutes'] and row['speed_cv_max'] == s['reference_speed_cv_max']
                and row['hr_lag_seconds'] == s['reference_hr_lag_seconds']):
            reference[row['stability_mode']] = row['selected_segments']
    return {'grid_metrics': grid['metrics'], 'segment_counts': segment_counts, 'history_counts': history_counts,
            'reference_counts': reference, 'grade_units_status': s['grade_units_status'],
            'selection_evaluated': evaluated, 'skip_reason': None if evaluated else 'SESSION_QUALITY_FAILED',
            'selection_scope': 'Diagnostic selection only; no HR outcome means or heat associations; caller applies clock/repair/event/session eligibility.',
            'lag_convention': 'Current workload at t paired with HR at t+lag; history [t-history,t); no boundary extrapolation.'}


def event_priority(record, config, settings=None):
    """Private lexicographic ranking: coherent clock, sensor coverage, source row.

    This supplies an ordering only. The parent must adjudicate event classes;
    neither similar fingerprints nor this score automatically delete an event.
    """
    arrays, invalid = _extract(record)
    t, hr, lat, lon = [arrays[key] for key in ('timestamp', 'heart_rate', 'latitude', 'longitude')]
    q = config['quality']
    n = len(t)
    coherent = False
    metadata_start = record.get('metadata_start_utc')
    metadata_end = record.get('metadata_end_utc', record.get('metadata_last_utc'))
    tolerance = (settings or {}).get('clock', {}).get('primary_endpoint_tolerance_seconds', 1)
    try:
        coherent = bool(n >= 2 and np.isfinite(t).all() and np.all(np.diff(t) >= 0) and math.isfinite(float(metadata_start))
                        and math.isfinite(float(metadata_end))
                        and abs((float(metadata_end) - float(metadata_start)) - (t[-1] - t[0])) <= tolerance)
    except (TypeError, ValueError):
        pass
    if any(field in invalid for field in ('timestamp', 'heart_rate', 'latitude', 'longitude')) or not n or len(hr) != n or len(lat) != n or len(lon) != n:
        coverage = 0.0
    else:
        hv = np.isfinite(hr) & (hr >= q['hr_bpm_min']) & (hr <= q['hr_bpm_max'])
        gv = np.isfinite(lat) & np.isfinite(lon) & (abs(lat) <= 90) & (abs(lon) <= 180) & ~((lat == 0) & (lon == 0))
        coverage = min(float(hv.mean()), float(gv.mean()))
    ordinal = float(record.get('source_row_order', math.inf))
    if not math.isfinite(ordinal) or ordinal <= 0:
        raise ValueError('Positive immutable source_row_order required for deterministic event priority')
    return (0 if coherent else 1, -coverage, ordinal)


def analyze_session_signals(record, config, settings=None):
    """Convenience interface combining repair, private signatures and selection."""
    settings = settings or {}
    repair_settings = settings.get('repair', {})
    repaired = repair_raw_arrays(record,
                                 repair_settings.get('sensitivity_collision_fraction_max', (0, .01, .05, .10, .20)),
                                 repair_settings.get('primary_collision_fraction_max', .05))
    eligible_arrays = repaired['arrays'] if repaired['metrics']['repaired_clock_eligible'] else {}
    selection = evaluate_workload_segments(eligible_arrays, config, settings, skip_variants_when_session_ineligible=True)
    strict_selection = None
    if repaired['metrics']['strict_original_clock_eligible']:
        strict_selection = evaluate_workload_segments(record, config, settings, skip_variants_when_session_ineligible=True) if repaired['metrics']['repair_performed'] else selection
    return {'repair_metrics': repaired['metrics'], 'repaired_arrays': repaired['arrays'],
            'collision_sensitivity': repaired['collision_sensitivity'], 'fingerprints': trace_fingerprints(record),
            'selection': selection, 'strict_selection': strict_selection}
