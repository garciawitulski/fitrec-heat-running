"""Compare strictly prior recorded-running histories without exposure models.

A contains retained clock-valid HR-source events, independently of HR/segment
quality. B contains A plus conservative metadata-only candidates. Zero means no
qualifying recorded event in this window, never verified absence of exercise.
"""
from __future__ import annotations

import csv
from datetime import datetime, timezone
import io
import json
import math

import numpy as np
import pandas as pd

from empirical_common import write_parquet
from project_io import PROJECT, install_write_guard, sha256, utc_now, write_json, write_text


SOURCE_COLUMNS = ['session_hash', 'user_hash', 'event_start_utc', 'event_end_utc',
                  'recorded_elapsed_minutes', 'history_source', 'source_priority', 'source_order']
LOWER_CALENDAR_EPOCH = datetime(1990, 1, 1, tzinfo=timezone.utc).timestamp()
UPPER_CALENDAR_EPOCH = datetime(2027, 1, 1, tzinfo=timezone.utc).timestamp()


def _require(frame, columns, label):
    if any(name not in frame for name in columns):
        raise ValueError(label + ' is missing required history-contract columns')


def _keys_valid(frame):
    return (frame['session_hash'].map(lambda value: isinstance(value, str) and bool(value))
            & frame['user_hash'].map(lambda value: isinstance(value, str) and bool(value)))


def _cutoff(value):
    cutoff = datetime.now(timezone.utc).timestamp() if value is None else float(value)
    if not math.isfinite(cutoff):
        raise ValueError('Finite audit cutoff required')
    return min(cutoff, UPPER_CALENDAR_EPOCH)


def _eligible_span(start, end, cutoff):
    span = end - start
    return (np.isfinite(start) & np.isfinite(end) & start.ge(LOWER_CALENDAR_EPOCH)
            & start.lt(UPPER_CALENDAR_EPOCH) & end.le(cutoff) & span.gt(0) & span.le(1440 * 60))


def _source_frame(frame, *, start_column, end_column, order_column, source, cutoff):
    _require(frame, ['session_hash', 'user_hash', start_column, end_column, order_column], source)
    result = frame[['session_hash', 'user_hash']].copy()
    result['event_start_utc'] = pd.to_numeric(frame[start_column], errors='coerce')
    result['event_end_utc'] = pd.to_numeric(frame[end_column], errors='coerce')
    result['source_order'] = pd.to_numeric(frame[order_column], errors='coerce')
    valid = _keys_valid(result) & _eligible_span(result.event_start_utc, result.event_end_utc, cutoff)
    result = result.loc[valid].copy()
    if not (np.isfinite(result.source_order) & result.source_order.gt(0)).all():
        raise ValueError('Positive immutable source ordinal required for eligible history rows')
    result['recorded_elapsed_minutes'] = (result.event_end_utc - result.event_start_utc) / 60
    result['history_source'] = source
    result['source_priority'] = 0 if source == 'HR' else 1
    return result[SOURCE_COLUMNS], int((~valid).sum())


def _same_start_keep_first(frame):
    ordered = frame.sort_values(['user_hash', 'event_start_utc', 'source_priority', 'source_order'], kind='mergesort')
    return ordered.drop_duplicates(['user_hash', 'event_start_utc'], keep='first').reset_index(drop=True)


def build_history_sources(sessions, metadata_history, *, audit_cutoff_utc=None):
    """Construct A first, then B as an invariant-preserving superset of A.

    Source session IDs present anywhere in the HR table never re-enter via the
    metadata-only route, including rejected/unresolved HR events. The existing
    conservative metadata eligibility flag is respected. Additional shared-start
    collapse prefers A, then immutable source order. No input table is modified.
    """
    _require(sessions, ['session_hash', 'user_hash', 'clock_eligible', 'event_main_keep'], 'HR sessions')
    _require(metadata_history, ['session_hash', 'user_hash', 'source_line_number', 'sport', 'has_hr_record',
                                'start_utc', 'last_utc', 'eligible_recorded_running_history'], 'Metadata history')
    cutoff = _cutoff(audit_cutoff_utc)
    start_column = 'canonical_start_utc' if 'canonical_start_utc' in sessions else 'start_utc'
    end_column = 'canonical_end_utc' if 'canonical_end_utc' in sessions else 'end_utc'
    order_column = 'source_row_order' if 'source_row_order' in sessions else 'source_line_number'
    hr_selected = sessions.loc[sessions.clock_eligible.eq(True) & sessions.event_main_keep.eq(True)].copy()
    a_before, hr_invalid = _source_frame(hr_selected, start_column=start_column, end_column=end_column,
                                        order_column=order_column, source='HR', cutoff=cutoff)
    if a_before.session_hash.duplicated().any():
        raise ValueError('Nonunique retained HR session keys need event adjudication before histories')
    a = _same_start_keep_first(a_before)
    known_hr_keys = set(sessions.session_hash.dropna())
    candidate = metadata_history.eligible_recorded_running_history.eq(True) & metadata_history.sport.eq('run')
    known_hr = metadata_history.has_hr_record.eq(True) | metadata_history.session_hash.isin(known_hr_keys)
    metadata_selected = metadata_history.loc[candidate & ~known_hr].copy()
    extra, metadata_invalid = _source_frame(metadata_selected, start_column='start_utc', end_column='last_utc',
                                             order_column='source_line_number', source='METADATA_ONLY', cutoff=cutoff)
    ambiguous_keys = extra.session_hash.duplicated(keep=False)
    duplicate_metadata_key_rows = int(ambiguous_keys.sum())
    extra = extra.loc[~ambiguous_keys].copy()
    union = pd.concat([a, extra], ignore_index=True)
    b = _same_start_keep_first(union)
    if not set(a.session_hash).issubset(set(b.session_hash)):
        raise AssertionError('B must preserve every retained A event')
    audit = {
        'hr_input_records': int(len(sessions)), 'hr_clock_and_event_retained_records': int(len(hr_selected)),
        'hr_invalid_key_calendar_or_span_exclusions': hr_invalid,
        'hr_additional_same_runner_start_rows_collapsed': int(len(a_before) - len(a)),
        'history_A_records': int(len(a)), 'history_A_runners': int(a.user_hash.nunique()),
        'metadata_input_records': int(len(metadata_history)), 'metadata_eligible_running_candidates': int(candidate.sum()),
        'metadata_candidates_with_known_hr_source_excluded': int((candidate & known_hr).sum()),
        'metadata_only_candidates_before_recheck': int(len(metadata_selected)),
        'metadata_only_invalid_key_calendar_or_span_exclusions': metadata_invalid,
        'metadata_only_nonunique_session_key_rows_excluded': duplicate_metadata_key_rows,
        'metadata_only_candidates_before_union_start_collapse': int(len(extra)),
        'union_same_runner_start_rows_collapsed': int(len(union) - len(b)),
        'history_B_records': int(len(b)), 'history_B_runners': int(b.user_hash.nunique()),
        'additional_metadata_only_events_in_B': int(b.history_source.eq('METADATA_ONLY').sum()),
        'B_preserves_every_A_event': True,
        'source_rule': 'A: clock_eligible and event_main_keep, valid keys/calendar and positive elapsed span <=1440 minutes; HR quality and segment selection are not history requirements.',
        'union_rule': 'A first, then conservative metadata-only candidates; never resurrect known HR IDs; same runner/start collapses with HR preferred, then immutable source ordinal.',
        'calendar_rule': 'Start year 1990 through 2026; end no later than audit time; source clocks must already be eligible.',
        'metadata_only_interpretation': 'Recorded running-label candidates; outdoor status and active exercise duration are unverified; no thermal classification or location imputation.',
    }
    return a, b, audit


def _query_history(history, anchors, lookback_days):
    counts = np.zeros(len(anchors), dtype=np.int64)
    elapsed = np.zeros(len(anchors), dtype=float)
    overlaps = np.zeros(len(anchors), dtype=np.int64)
    earlier_record = np.zeros(len(anchors), dtype=bool)
    groups = {user: group.sort_values(['event_start_utc', 'source_order'], kind='mergesort')
              for user, group in history.groupby('user_hash', sort=False)}
    span = lookback_days * 86400
    for user, group in anchors.groupby('user_hash', sort=False):
        events = groups.get(user)
        if events is None or events.empty:
            continue
        starts = events.event_start_utc.to_numpy()
        ends = events.event_end_utc.to_numpy()
        minutes = events.recorded_elapsed_minutes.to_numpy()
        anchor_times = group.anchor_start_utc.to_numpy()
        left = np.searchsorted(starts, anchor_times - span, side='left')
        right = np.searchsorted(starts, anchor_times, side='left')
        for index, anchor, lo, hi in zip(group.index, anchor_times, left, right):
            completed = ends[lo:hi] < anchor
            counts[index] = int(completed.sum())
            elapsed[index] = float(minutes[lo:hi][completed].sum())
            overlaps[index] = int((~completed).sum())
            earlier_record[index] = bool(starts[0] <= anchor - span)
    return counts, elapsed, overlaps, earlier_record


def _quantiles(series):
    values = pd.to_numeric(pd.Series(series), errors='coerce').dropna()
    return {str(p): float(value) for p, value in values.quantile([0, .25, .5, .75, .9, .95, 1]).items()} if len(values) else {}


def compare_recorded_histories(sessions, metadata_history, *, lookback_days=14, audit_cutoff_utc=None):
    """Return private anchor-level features and public-safe aggregate diagnostics.

    Window rule fixed before computation: event starts in [anchor-14d, anchor)
    and ends STRICTLY before anchor. Boundary-touching, overlapping, current and
    future records are excluded. Entire eligible elapsed spans are summed; this
    does not measure active exercise minutes or actual heat exposure.
    """
    if not isinstance(lookback_days, (int, float)) or not math.isfinite(lookback_days) or lookback_days <= 0:
        raise ValueError('Positive finite lookback required')
    _require(sessions, ['screen_eligible'], 'Outcome anchors')
    cutoff = _cutoff(audit_cutoff_utc)
    a, b, source_audit = build_history_sources(sessions, metadata_history, audit_cutoff_utc=cutoff)
    start_column = 'canonical_start_utc' if 'canonical_start_utc' in sessions else 'start_utc'
    end_column = 'canonical_end_utc' if 'canonical_end_utc' in sessions else 'end_utc'
    selected = sessions.loc[sessions.screen_eligible.eq(True) & sessions.clock_eligible.eq(True) & sessions.event_main_keep.eq(True)].copy()
    start = pd.to_numeric(selected[start_column], errors='coerce')
    end = pd.to_numeric(selected[end_column], errors='coerce')
    valid = _keys_valid(selected) & _eligible_span(start, end, cutoff)
    anchors = selected.loc[valid, ['session_hash', 'user_hash']].copy()
    anchors['anchor_start_utc'] = start.loc[valid]
    anchors = anchors.reset_index(drop=True)
    if anchors.session_hash.duplicated().any():
        raise ValueError('Outcome anchors must have unique retained session keys')
    ac, am, ao, ah = _query_history(a, anchors, lookback_days)
    bc, bm, bo, bh = _query_history(b, anchors, lookback_days)
    if np.any(bc < ac) or np.any(bm + 1e-8 < am):
        raise AssertionError('Expanded history cannot reduce A counts or elapsed spans')
    anchors['prior_window_days'] = lookback_days
    anchors['prior_hr_recorded_sessions'] = ac
    anchors['prior_hr_recorded_elapsed_minutes'] = am
    anchors['prior_all_recorded_sessions'] = bc
    anchors['prior_all_recorded_elapsed_minutes'] = bm
    anchors['additional_metadata_only_sessions'] = bc - ac
    anchors['additional_metadata_only_elapsed_minutes'] = bm - am
    anchors['hr_overlapping_or_boundary_records_excluded'] = ao
    anchors['all_overlapping_or_boundary_records_excluded'] = bo
    anchors['hr_observed_history_begins_before_window'] = ah
    anchors['all_observed_history_begins_before_window'] = bh
    comparison = []
    support = []
    for label, counts, minutes in [('A_HR_ONLY', ac, am), ('B_ALL_ELIGIBLE_RECORDED', bc, bm)]:
        any_history = counts > 0
        comparison.append({
            'history': label, 'anchor_sessions': len(anchors), 'anchor_runners': int(anchors.user_hash.nunique()),
            'anchors_with_observed_prior_records': int(any_history.sum()),
            'runners_with_observed_prior_records': int(anchors.loc[any_history, 'user_hash'].nunique()),
            'anchors_with_no_observed_prior_records': int((~any_history).sum()),
            'mean_prior_record_count': float(counts.mean()) if len(counts) else None,
            'median_prior_record_count': float(np.median(counts)) if len(counts) else None,
            'mean_prior_recorded_elapsed_minutes': float(minutes.mean()) if len(minutes) else None,
            'median_prior_recorded_elapsed_minutes': float(np.median(minutes)) if len(minutes) else None,
        })
        for threshold in [1, 3, 5, 10]:
            supported = counts >= threshold
            support.append({'history': label, 'minimum_observed_prior_records': threshold,
                            'anchor_sessions': int(supported.sum()),
                            'runners_with_any_such_anchor': int(anchors.loc[supported, 'user_hash'].nunique())})
    increased = bc > ac
    summary = {
        'status': 'COMPLETE_RECORDED_HISTORY_CAPABILITY_COMPARISON',
        'lookback_days': lookback_days,
        'window_rule': 'Event start in [anchor_start-lookback_days, anchor_start), and event end strictly < anchor_start; exclude boundary-touching and overlapping records.',
        'volume_measure': 'Sum of recorded endpoint-to-endpoint elapsed minutes, not active exercise duration.',
        'anchor_rule': 'screen_eligible and clock_eligible and event_main_keep, with valid keys/calendar/positive span.',
        'screened_input_records': int(sessions.screen_eligible.eq(True).sum()),
        'eligible_anchor_records': int(len(anchors)), 'eligible_anchor_runners': int(anchors.user_hash.nunique()),
        'screened_rows_excluded_by_anchor_clock_event_key_calendar_span_rules': int(sessions.screen_eligible.eq(True).sum() - len(anchors)),
        'anchors_with_additional_metadata_only_records': int(increased.sum()),
        'runners_with_any_additional_metadata_only_records': int(anchors.loc[increased, 'user_hash'].nunique()),
        'prior_hr_record_count_quantiles': _quantiles(ac), 'prior_all_record_count_quantiles': _quantiles(bc),
        'additional_record_count_quantiles': _quantiles(bc - ac),
        'prior_hr_elapsed_minutes_quantiles': _quantiles(am), 'prior_all_elapsed_minutes_quantiles': _quantiles(bm),
        'additional_elapsed_minutes_quantiles': _quantiles(bm - am),
        'anchors_with_boundary_or_overlap_exclusion_A': int((ao > 0).sum()),
        'anchors_with_boundary_or_overlap_exclusion_B': int((bo > 0).sum()),
        'source_audit': source_audit, 'comparison_rows': comparison, 'support_rows': support,
        'limitations': [
            'Zero qualifying recorded events does not establish no exercise or no heat exposure on unobserved days.',
            'A uses HR-source running records with valid clocks/events regardless of HR quality or strict segment selection.',
            'B is a conservative recorded-history candidate expansion; metadata-only running labels do not establish outdoor exercise.',
            'Metadata-only records lack direct geography; no heat history, ERA5 assignment or outdoor certainty is inferred.',
            'Elapsed endpoint span includes possible pauses and is not validated active training duration.',
            'Shared-start events are collapsed without changing the parent outcome dataset; additional near-duplicate events with distinct starts may remain unrecognized.',
            'History beginning before the lookback window does not establish complete recording during that window.',
        ],
    }
    return anchors, summary


def _csv(rows):
    buffer = io.StringIO(newline='')
    writer = csv.DictWriter(buffer, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    return buffer.getvalue()


def main():
    install_write_guard()
    session_path = PROJECT / 'data/interim/stage1b_sessions.parquet'
    metadata_path = PROJECT / 'data/interim/stage1b_metadata_history.parquet'
    if not session_path.is_file() or not metadata_path.is_file():
        raise RuntimeError('Final Stage 1B sessions and metadata-history candidates must exist before comparison')
    settings = json.loads((PROJECT / 'config/stage1b.yaml').read_text(encoding='utf-8'))
    if settings['primary_adaptation_model_enabled'] or settings['confirmation_access_authorized']:
        raise RuntimeError('This diagnostic requires the primary model and confirmation to remain closed')
    sessions = pd.read_parquet(session_path)
    metadata = pd.read_parquet(metadata_path, columns=['session_hash', 'user_hash', 'source_line_number', 'sport',
                                                       'has_hr_record', 'start_utc', 'last_utc', 'eligible_recorded_running_history'])
    anchors, summary = compare_recorded_histories(sessions, metadata,
                                                  lookback_days=settings['thermal_support']['prior_window_days'])
    summary['created_at_utc'] = utc_now()
    summary['input_sha256'] = {'stage1b_sessions': sha256(session_path), 'stage1b_metadata_history': sha256(metadata_path)}
    write_parquet('data/interim/stage1b_training_history.parquet', anchors)
    write_json('outputs/audit/stage1b_training_history_summary.json', summary)
    write_text('outputs/audit/stage1b_training_history_comparison.csv', _csv(summary['comparison_rows']))
    write_text('outputs/audit/stage1b_training_history_support.csv', _csv(summary['support_rows']))
    rows = summary['comparison_rows']
    text = '# Recorded training-history comparison\n\n'
    text += 'Status: **' + summary['status'] + '**. No exposure-outcome model was estimated.\n\n'
    text += 'At each eligible outcome anchor, a prior event must start within the preceding ' + str(summary['lookback_days']) + ' days and end strictly before the anchor. Current, future, overlapping and boundary-touching events are excluded. No clock correction is performed here.\n\n'
    text += 'History A includes all retained, clock-valid HR-source running events with positive recorded spans of at most 1,440 minutes, independently of HR signal or segment quality. History B preserves A and adds conservative metadata-only candidates. Known HR records cannot re-enter through the metadata-only path; shared runner/start events retain the HR event first and then the earliest immutable source ordinal. Source dates are restricted to 1990–2026 and cannot extend beyond the audit time.\n\n'
    text += '| History | Outcome anchors | Anchors with prior recorded events | Runners with prior recorded events | Median prior events | Median recorded elapsed minutes |\n|---|---:|---:|---:|---:|---:|\n'
    for row in rows:
        text += '| ' + ' | '.join(str(row[key]) for key in ['history', 'anchor_sessions', 'anchors_with_observed_prior_records', 'runners_with_observed_prior_records', 'median_prior_record_count', 'median_prior_recorded_elapsed_minutes']) + ' |\n'
    text += '\nAdditional metadata-only history is observed at ' + str(summary['anchors_with_additional_metadata_only_records']) + ' anchors for ' + str(summary['runners_with_any_additional_metadata_only_records']) + ' runners.\n\n'
    text += '\n\n'.join(summary['limitations']) + '\n\n'
    text += 'Only counts and recorded elapsed spans are compared. Metadata-only rows have no validated direct location or thermal exposure and are never HR outcomes. Private anchor-level features remain in `data/interim/stage1b_training_history.parquet`; public CSV/JSON outputs contain aggregates only.\n'
    write_text('docs/TRAINING_HISTORY_COMPARISON.md', text)
    print(json.dumps({key: summary[key] for key in ['status', 'eligible_anchor_records', 'eligible_anchor_runners',
                                                    'anchors_with_additional_metadata_only_records', 'runners_with_any_additional_metadata_only_records']}))


if __name__ == '__main__':
    main()
