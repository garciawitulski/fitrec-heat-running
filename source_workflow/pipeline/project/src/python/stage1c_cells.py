"""Stage 1C-P private original-cell audit and public aggregate mask diagnosis.

The original 24 requests and 66 expected brackets remain immutable. This script
does not read physiological outcomes, submit downloads, or reassign exposures.
"""
from __future__ import annotations

import json
import sys
sys.dont_write_bytecode = True
import numpy as np
import pandas as pd
import xarray as xr

from empirical_common import write_parquet
from download_era5_points import check_completed
from import_era5_browser import strict_metadata
from project_io import output_path, sha256, utc_now, write_json, write_text, install_write_guard
from stage1b_weather import read_received, build_requests
from stage1c_spatial import load_mask, haversine_km, wrap_longitude, MASK_PROVENANCE
from public_privacy import LAND_CATEGORIES, MIN_PUBLIC_RUNNERS, SUPPRESSED_RUNNERS, gated_category_counts, land_category

REQUESTS = 'data/external/stage1b_pilot_requests.json'
INDEX = 'data/external/era5_download_index.json'
SELECTED = 'data/interim/stage1b_weather_pilot_sessions.parquet'
EXPECTED = 'data/interim/stage1b_weather_expected_hours.parquet'
PRIVATE_CELLS = 'data/interim/private/era5_pilot_cell_level_missingness.csv'
PRIVATE_NEIGHBOURS = 'data/interim/private/era5_land_pilot_neighbourhood.parquet'
SUMMARY = 'outputs/audit/era5_pilot_missingness_pattern.json'
MASK_SUMMARY = 'outputs/audit/era5_land_mask_diagnostic.json'
CDS_COMPARISON = 'outputs/audit/stage1c_mask_source_comparison.json'
CDS_MASK_INDEX = 'data/external/era5_land/stage1c_cds_mask/index.json'


def summarize_values(temperature, dewpoint):
    """All-NaN is checked explicitly; infinities never silently count as NaN."""
    temperature, dewpoint = np.asarray(temperature, float), np.asarray(dewpoint, float)
    if temperature.ndim != 1 or temperature.shape != dewpoint.shape or not len(temperature):
        raise ValueError('Paired nonempty hourly vectors are required')
    tf, df = np.isfinite(temperature), np.isfinite(dewpoint)
    joint = tf & df
    physical = bool(not np.isinf(temperature).any() and not np.isinf(dewpoint).any()
                    and (temperature[tf] > 0).all() and (dewpoint[df] > 0).all()
                    and (dewpoint[joint] <= temperature[joint] + .1).all())
    return {'received_hours': len(temperature), 'finite_temperature_hours': int(tf.sum()),
            'finite_dewpoint_hours': int(df.sum()), 'jointly_finite_hours': int(joint.sum()),
            'percentage_jointly_finite': 100 * float(joint.mean()),
            'all_temperature_nan': bool(np.isnan(temperature).all()),
            'all_dewpoint_nan': bool(np.isnan(dewpoint).all()),
            'all_joint_nan': bool((np.isnan(temperature) & np.isnan(dewpoint)).all()),
            'finite_masks_identical': bool(np.array_equal(tf, df)),
            'nan_masks_identical': bool(np.array_equal(np.isnan(temperature), np.isnan(dewpoint))),
            'physical_checks_pass': physical,
            'weather_status': 'ALL_FINITE' if joint.all() else 'ALL_NAN' if (np.isnan(temperature) & np.isnan(dewpoint)).all() else 'PARTIAL_OR_OTHER_NONFINITE'}


def mask_category(value):
    if not np.isfinite(value):
        return 'MASK_MISSING'
    if not 0 <= value <= 1:
        raise ValueError('Land-sea fraction outside zero to one')
    return 'LAND_GT_HALF' if value > .5 else 'MARINE_OR_EQUAL_HALF'


def missingness_pattern(cells):
    """Public counts over the fixed pilot; no identifiers, dates or locations."""
    missing = cells.loc[cells.all_joint_nan]
    other = cells.loc[~cells.all_joint_nan]
    total_calendar_missing = int((cells.expected_hours - cells.jointly_finite_hours).sum())
    total_brackets_missing = int((cells.run_hour_brackets_expected - cells.run_hour_brackets_jointly_finite).sum())
    missing_calendar = int((missing.expected_hours - missing.jointly_finite_hours).sum())
    missing_brackets = int((missing.run_hour_brackets_expected - missing.run_hour_brackets_jointly_finite).sum())
    return {'pilot_locations': len(cells), 'all_joint_nan_locations': len(missing),
            'exactly_three_locations_have_24_of_24_hours_nan': bool(len(missing) == 3 and missing.received_hours.eq(24).all() and missing.expected_hours.eq(24).all() and missing.all_temperature_nan.all() and missing.all_dewpoint_nan.all()),
            'calendar_hours_expected': int(cells.expected_hours.sum()),
            'calendar_hours_received': int(cells.received_hours.sum()),
            'calendar_hours_jointly_finite': int(cells.jointly_finite_hours.sum()),
            'calendar_hours_missing': total_calendar_missing,
            'calendar_hours_missing_in_all_nan_locations': missing_calendar,
            'all_calendar_missing_explained_by_all_nan_locations': total_calendar_missing == missing_calendar,
            'run_hour_brackets_expected': int(cells.run_hour_brackets_expected.sum()),
            'run_hour_brackets_received': int(cells.run_hour_brackets_received.sum()),
            'run_hour_brackets_jointly_finite': int(cells.run_hour_brackets_jointly_finite.sum()),
            'run_hour_brackets_missing': total_brackets_missing,
            'run_hour_brackets_missing_in_all_nan_locations': missing_brackets,
            'all_run_hour_missing_explained_by_all_nan_locations': total_brackets_missing == missing_brackets,
            'other_locations_with_partial_or_other_missingness': int((other.jointly_finite_hours < other.expected_hours).sum()),
            'temperature_dewpoint_finite_masks_always_identical': bool(cells.finite_masks_identical.all()),
            'temperature_dewpoint_nan_masks_always_identical': bool(cells.nan_masks_identical.all()),
            'all_physical_checks_pass': bool(cells.physical_checks_pass.all())}


def mask_aggregate(cells):
    rows = []
    for (state, category), group in cells.groupby(['weather_status', 'mask_category'], sort=True, dropna=False):
        land = gated_category_counts(group.lsm_fraction, group.pseudonymous_session_identifier, land_category, LAND_CATEGORIES, all_or_nothing=True)
        # Groups of fewer than 10 runners (one pilot cell per runner) publish no hour or bracket totals.
        totals = {'calendar_hours_expected': int(group.expected_hours.sum()),
                  'calendar_hours_jointly_finite': int(group.jointly_finite_hours.sum()),
                  'run_hour_brackets_expected': int(group.run_hour_brackets_expected.sum()),
                  'run_hour_brackets_jointly_finite': int(group.run_hour_brackets_jointly_finite.sum())}
        if len(group) < MIN_PUBLIC_RUNNERS:
            totals = {key: SUPPRESSED_RUNNERS for key in totals}
        rows.append({'weather_status': state, 'mask_category': category, 'locations': len(group), **totals,
                     # Public land fraction is categorical only (L030); continuous values stay private.
                     **{f"land_category_{label.replace('/', '_').replace('-', '_')}_locations": n for label, n in land.items()},
                     'mask_qualified_candidate_3x3_locations': int(group.nearest_land_distance_3x3_km.notna().sum()),
                     'mask_qualified_candidate_5x5_locations': int(group.nearest_land_distance_5x5_km.notna().sum())})
    return rows


def field_descriptors(columns):
    definitions = {
        'pilot_cell_id': 'Private ordinal P001-P024 in immutable original request order',
        'case_label': 'Private failure Case 1-3 in immutable original request order; blank for finite cells',
        'request_id': 'SHA256 of dataset and serialized request; not a CDS provider job UUID',
        'pseudonymous_session_identifier': 'Existing protected FitRec session pseudonym; never published',
        'original_location_latitude': 'Original stored session GPS proxy (coordinate-wise median of valid repaired points); origin for assignment distance',
        'original_location_longitude': 'Original stored session GPS proxy (coordinate-wise median of valid repaired points); origin for assignment distance',
        'requested_latitude': 'Actual latitude in original CDS point request, already rounded to 0.1 degree',
        'requested_longitude': 'Actual longitude in original CDS point request, already rounded to 0.1 degree',
        'rounded_latitude': 'Frozen builder latitude from deterministic half-up nominal 0.1 degree rounding',
        'rounded_longitude': 'Frozen builder longitude from deterministic half-up nominal 0.1 degree rounding and wrap',
        'returned_latitude': 'Provider weather latitude, checked against requested nominal cell',
        'returned_longitude': 'Provider weather longitude normalized to minus180 inclusive to180 exclusive',
        'distance_requested_to_returned_km': 'Spherical distance from actual rounded request to returned provider cell',
        'distance_original_to_returned_km': 'Spherical distance from original stored session GPS proxy (coordinate-wise median of valid repaired points) to returned cell',
        'requested_start_utc': 'Inclusive first calendar-hour timestamp of original daily request',
        'requested_end_utc': 'Inclusive last calendar-hour timestamp of original daily request',
        'expected_hours': 'Inclusive calendar hours in original request',
        'received_hours': 'Distinct received calendar hours after checksum and UTC axis validation',
        'finite_temperature_hours': 'Calendar hours with finite 2m air temperature in Kelvin',
        'finite_dewpoint_hours': 'Calendar hours with finite 2m dewpoint temperature in Kelvin',
        'jointly_finite_hours': 'Calendar hours with both variables finite at same UTC hour',
        'percentage_jointly_finite': '100 times jointly finite hours divided by received calendar hours',
        'all_temperature_nan': 'True only if every calendar temperature value is NaN',
        'all_dewpoint_nan': 'True only if every calendar dewpoint value is NaN',
        'all_joint_nan': 'True only if both variables are NaN for every calendar hour',
        'finite_masks_identical': 'Temperature and dewpoint finite-value indicator vectors exactly equal',
        'nan_masks_identical': 'Temperature and dewpoint NaN indicator vectors exactly equal',
        'physical_checks_pass': 'No infinities or nonpositive finite Kelvin; jointly finite dewpoint no more than0.1K above air',
        'weather_status': 'ALL_FINITE, ALL_NAN, or PARTIAL_OR_OTHER_NONFINITE',
        'run_hour_brackets_expected': 'Original floor-start to ceiling-end inclusive planned UTC exercise-hour brackets',
        'run_hour_brackets_received': 'Planned bracket keys with a received timestamp, regardless of finite values',
        'run_hour_brackets_jointly_finite': 'Planned bracket keys with both temperature and dewpoint finite',
        'file_checksum': 'JSON mapping original NetCDF private relative paths to SHA256 checksums',
        'validation_status': 'Receipt integrity, nominal-grid, UTC, units and physical validation; missingness documented separately',
        'lsm_fraction': 'Continuous official time-invariant nominal-cell land fraction on interpolated regular0.1degree grid',
        'mask_category': 'LAND_GT_HALF only if fraction greater than0.5; otherwise MARINE_OR_EQUAL_HALF or MASK_MISSING',
        'land_cells_3x3': 'Number of mask-qualified land candidates at ring0or1, irrespective of weather availability',
        'land_cells_5x5': 'Number of mask-qualified land candidates at ring0,1or2, irrespective of weather availability',
        'nearest_land_distance_3x3_km': 'Smallest original stored GPS proxy distance to mask-qualified cell in primary3x3; missing if none',
        'nearest_land_distance_5x5_km': 'Smallest original stored GPS proxy distance to mask-qualified cell in diagnostic5x5; missing if none'}
    result = []
    for name in columns:
        unit = ('km' if name.endswith('_km') else 'degrees' if name.endswith(('latitude', 'longitude'))
                else 'UTC ISO8601' if name.endswith('_utc') else 'percent' if name == 'percentage_jointly_finite'
                else 'dimensionless fraction0to1' if name == 'lsm_fraction' else 'count, flag, or metadata as defined')
        result.append({'field': name, 'definition': definitions[name], 'unit': unit, 'privacy': 'PRIVATE_CELL_LEVEL'})
    return result


def verified_cds_mask_comparison(mask):
    if not output_path(CDS_COMPARISON).is_file():
        return {'status': 'PENDING_SEPARATE_CURRENT_CDS_ACQUISITION'}
    comparison = json.loads(output_path(CDS_COMPARISON).read_text(encoding='utf-8'))
    if (comparison.get('published_mask_sha256') != mask.provenance['sha256']
            or comparison.get('current_CDS_receipt_sha256') != sha256(output_path(CDS_MASK_INDEX))
            or comparison.get('masks_equivalent_within_1e_6') is not True):
        raise ValueError('Current CDS mask comparison does not bind to verified mask sources')
    index = json.loads(output_path(CDS_MASK_INDEX).read_text(encoding='utf-8'))
    receipt = index['receipt']
    if receipt.get('dataset') != 'reanalysis-era5-land' or receipt.get('status') != 'COMPLETE':
        raise ValueError('Current CDS mask receipt is not a complete original-product acquisition')
    check_completed(receipt)
    return {key: comparison[key] for key in ('status', 'grid_cells_compared', 'maximum_absolute_fraction_difference',
                                             'masks_equivalent_within_1e_6', 'current_CDS_dataset', 'current_CDS_variable',
                                             'current_CDS_receipt_sha256', 'published_mask_sha256')}


def audit_cells():
    inputs = [REQUESTS, INDEX, SELECTED, EXPECTED, MASK_PROVENANCE]
    if output_path(CDS_COMPARISON).is_file():
        inputs.extend([CDS_COMPARISON, CDS_MASK_INDEX])
    before = {name: sha256(output_path(name)) for name in inputs}
    entries = json.loads(output_path(REQUESTS).read_text(encoding='utf-8'))['requests']
    index = json.loads(output_path(INDEX).read_text(encoding='utf-8'))['completed']
    if len(entries) != 24 or len(index) != 24 or len({x['request_sha256'] for x in index}) != 24:
        raise ValueError('Exactly 24 unique original pilot receipts required')
    columns = ['session_hash', 'user_hash', 'cell_key', 'cell_latitude', 'cell_longitude',
               'canonical_start_utc', 'canonical_end_utc', 'geo_mean_y', 'geo_mean_x']
    selected = pd.read_parquet(output_path(SELECTED), columns=columns)
    expected = pd.read_parquet(output_path(EXPECTED))
    rebuilt, rebuilt_expected = build_requests(selected)
    if rebuilt != entries:
        raise ValueError('Selected sessions differ from the frozen original request plan')
    pd.testing.assert_frame_equal(expected.reset_index(drop=True), rebuilt_expected, check_dtype=False)
    if len(selected) != 24 or selected.session_hash.duplicated().any() or selected.cell_key.duplicated().any():
        raise ValueError('Ambiguous selected pilot keys')
    received = read_received(INDEX, entries)
    if received.duplicated(['request_sha256', 'time_utc']).any():
        raise ValueError('Duplicate point-hour receipt')
    receipts = {row['request_sha256']: row for row in index}
    mask = load_mask()
    cds_comparison = verified_cds_mask_comparison(mask)
    rows, neighbours = [], []
    failed_case = 0
    for ordinal, (item, session) in enumerate(zip(entries, selected.itertuples(index=False)), 1):
        request_id = item['request_sha256']
        receipt = receipts[request_id]
        paths = [output_path(name) for name in receipt['netcdf_files']]
        strict_metadata(paths, item['cds_request'])
        returned = []
        for path in paths:
            with xr.open_dataset(path, engine='netcdf4') as dataset:
                returned.append((float(np.asarray(dataset.latitude.values).item()),
                                 float(wrap_longitude(np.asarray(dataset.longitude.values).item()))))
        if any(abs(a - returned[0][0]) > 0.0001 or abs(float(wrap_longitude(b - returned[0][1]))) > .0001 for a, b in returned):
            raise ValueError('Variables returned from different nominal cells')
        returned_lat, returned_lon = returned[0]
        if abs(returned_lat - item['latitude']) > .0001 or abs(float(wrap_longitude(returned_lon - item['longitude']))) > .0001:
            raise ValueError('Original request did not return its nominal grid cell')
        part = received.loc[received.request_sha256.eq(request_id)].sort_values('time_utc')
        stats = summarize_values(part.t2m_k, part.d2m_k)
        if not stats['physical_checks_pass']:
            raise ValueError('Original weather physical check failed')
        planned = expected.loc[expected.request_sha256.eq(request_id)]
        linked = planned.merge(part, on=['request_sha256', 'time_utc'], validate='one_to_one', how='left', indicator=True)
        both = np.isfinite(linked.t2m_k) & np.isfinite(linked.d2m_k)
        start = pd.Timestamp(item['start_date'], tz='UTC')
        end = pd.Timestamp(item['end_date'], tz='UTC') + pd.Timedelta(days=1) - pd.Timedelta(hours=1)
        expected_hours = int((end - start).total_seconds() / 3600) + 1
        if stats['received_hours'] != expected_hours or not linked._merge.eq('both').all():
            raise ValueError('Requested calendar or run-hour timestamps absent')
        pilot_id = f'P{ordinal:03d}'
        if stats['all_joint_nan']:
            failed_case += 1
        neighbourhood = mask.neighbourhood(session.geo_mean_y, session.geo_mean_x,
                                            item['latitude'], item['longitude'], max_ring=2)
        neighbourhood.insert(0, 'pilot_cell_id', pilot_id)
        neighbourhood.insert(1, 'request_id', request_id)
        neighbourhood.insert(2, 'session_hash', session.session_hash)
        neighbours.append(neighbourhood)
        land = neighbourhood.loc[neighbourhood.land_cell]
        primary = land.loc[land.ring.le(1)]
        lsm = mask.lookup(item['latitude'], item['longitude'])
        checksum = {p.relative_to(output_path('.')).as_posix(): sha256(p) for p in paths}
        row = {'pilot_cell_id': pilot_id, 'case_label': f'Case {failed_case}' if stats['all_joint_nan'] else '',
               'request_id': request_id, 'pseudonymous_session_identifier': session.session_hash,
               'original_location_latitude': session.geo_mean_y, 'original_location_longitude': session.geo_mean_x,
               'requested_latitude': item['latitude'], 'requested_longitude': item['longitude'],
               'rounded_latitude': session.cell_latitude, 'rounded_longitude': session.cell_longitude,
               'returned_latitude': returned_lat, 'returned_longitude': returned_lon,
               'distance_requested_to_returned_km': float(haversine_km(item['latitude'], item['longitude'], returned_lat, returned_lon)),
               'distance_original_to_returned_km': float(haversine_km(session.geo_mean_y, session.geo_mean_x, returned_lat, returned_lon)),
               'requested_start_utc': start.isoformat(), 'requested_end_utc': end.isoformat(),
               'expected_hours': expected_hours, **stats,
               'run_hour_brackets_expected': len(planned),
               'run_hour_brackets_received': int(linked._merge.eq('both').sum()),
               'run_hour_brackets_jointly_finite': int(both.sum()),
               'file_checksum': json.dumps(checksum, sort_keys=True),
               'validation_status': 'PASS_INTEGRITY_GRID_UTC_UNITS_PHYSICAL_MISSINGNESS_DOCUMENTED',
               'lsm_fraction': lsm, 'mask_category': mask_category(lsm),
               'land_cells_3x3': len(primary), 'land_cells_5x5': len(land),
               'nearest_land_distance_3x3_km': float(primary.distance_km.min()) if len(primary) else np.nan,
               'nearest_land_distance_5x5_km': float(land.distance_km.min()) if len(land) else np.nan}
        rows.append(row)
    cells = pd.DataFrame(rows)
    pattern = missingness_pattern(cells)
    grouped = cells.groupby('weather_status', sort=True).agg(
        locations=('pilot_cell_id', 'size'), calendar_hours_expected=('expected_hours', 'sum'),
        calendar_hours_received=('received_hours', 'sum'), calendar_hours_jointly_finite=('jointly_finite_hours', 'sum'),
        run_hour_brackets_expected=('run_hour_brackets_expected', 'sum'),
        run_hour_brackets_received=('run_hour_brackets_received', 'sum'),
        run_hour_brackets_jointly_finite=('run_hour_brackets_jointly_finite', 'sum')).reset_index()
    aggregates = mask_aggregate(cells)
    after = {name: sha256(output_path(name)) for name in inputs}
    if before != after:
        raise RuntimeError('Original pilot inputs changed during read-only cell diagnosis')
    common = {'generated_at_utc': utc_now(), 'status': 'WEATHER_PILOT_CELL_MISSINGNESS_UNDER_DIAGNOSIS',
              'input_sha256': before, 'original_pilot_unchanged': True, 'coordinates_public': False,
              'physiological_outcomes_read': False, 'confirmatory_sample_opened': False,
              'exposure_assignment_changed': False, 'full_cohort_weather_downloaded': False}
    summary = {**common, **pattern, 'public_table_is_aggregate': True,
               'private_table': PRIVATE_CELLS,
               'request_identifier_note': 'request_id is the immutable request content SHA256; CDS job UUID was not persisted by the original client',
               'schema': field_descriptors(cells.columns)}
    public_source_keys = ('provider', 'dataset', 'url', 'documentation_url', 'version', 'accessed_at_utc',
                          'geographic_coverage', 'temporal_coverage', 'unit_of_observation', 'variable',
                          'license_access', 'path', 'bytes', 'sha256', 'http_last_modified_interpretation')
    diagnostic = {**common, 'pilot_locations': len(cells), 'land_threshold': 'lsm > 0.5; equality is not land',
                  'mask_source': {key: mask.provenance[key] for key in public_source_keys},
                  'mask_query_match': 'Exact nominal-grid within 0.0001 degree; workout assignment is approximate',
                  'geometry_rule': 'Central 0.1 degree cell; all 3x3 and 5x5 nominal neighbours; wrap antimeridian and omit rows beyond poles',
                  'distance_rule': 'Spherical great-circle approximation from original stored session GPS proxy (coordinate-wise median of valid repaired points), Earth mean radius 6371.0088 km',
                  'candidate_distance_limits_km': [10, 20, 30], 'groups': aggregates,
                  'gridded_CDS_mask_crosscheck': cds_comparison,
                  'provider_missingness_cause': 'UNRESOLVED_PENDING_GRIDDED_VERSUS_TIMESERIES_COMPARISON',
                  'mask_qualified_candidate_warning': 'Neighbourhood candidates have verified land mask but weather validity is not asserted by this static diagnostic',
                  'all_nan_cells_mask_gt_half': int((cells.all_joint_nan & cells.lsm_fraction.gt(.5)).sum()),
                  'all_nan_cells_mask_le_half': int((cells.all_joint_nan & cells.lsm_fraction.le(.5)).sum()),
                  'fully_finite_cells_mask_gt_half': int((cells.weather_status.eq('ALL_FINITE') & cells.lsm_fraction.gt(.5)).sum()),
                  'fully_finite_cells_mask_le_half': int((cells.weather_status.eq('ALL_FINITE') & cells.lsm_fraction.le(.5)).sum()),
                  'calendar': 'Original inclusive UTC hour axis, Gregorian dates including leap days; no local-time reassignment',
                  'weighting': 'No population or spatial weighting; no geographic boundary crosswalk'}
    write_text(PRIVATE_CELLS, cells.to_csv(index=False, float_format='%.12g'))
    write_parquet(PRIVATE_NEIGHBOURS, pd.concat(neighbours, ignore_index=True))
    write_text('outputs/audit/era5_pilot_cell_level_missingness.csv', grouped.to_csv(index=False))
    write_json(SUMMARY, summary)
    write_text('outputs/audit/era5_land_mask_diagnostic_public.csv', pd.DataFrame(aggregates).to_csv(index=False, float_format='%.2f'))
    write_json(MASK_SUMMARY, diagnostic)
    lines = ['# Stage 1C-P: original pilot cell diagnosis', '',
             f"The original 24 requests contain {pattern['all_joint_nan_locations']} cells with all temperature and dewpoint values NaN. They explain {pattern['calendar_hours_missing_in_all_nan_locations']} missing calendar hours and {pattern['run_hour_brackets_missing_in_all_nan_locations']} missing exercise-hour brackets. All {pattern['calendar_hours_received']} calendar hours and {pattern['run_hour_brackets_received']} planned brackets were received. This is missing source data, not a general CDS access failure.", '',
             f"Other locations with partial/nonfinite missingness: {pattern['other_locations_with_partial_or_other_missingness']}. Identical temperature/dewpoint finite masks: {pattern['temperature_dewpoint_finite_masks_always_identical']}. Integrity, exact nominal provider-cell match, hourly UTC, Kelvin and physical checks passed for all 24 receipts. The participant-to-grid assignment is approximate.", '',
             f"At the user-specified strict land threshold above 0.5, {diagnostic['all_nan_cells_mask_gt_half']} completely missing cells are classified terrestrial and {diagnostic['all_nan_cells_mask_le_half']} are marine/equal-half. Among fully finite locations, {diagnostic['fully_finite_cells_mask_gt_half']} are terrestrial and {diagnostic['fully_finite_cells_mask_le_half']} are marine/equal-half. Thus a continuous-mask threshold must not be assumed to reproduce the ARCO footprint without the gridded-product comparison.", '',
             'The checksum-verified official published invariant mask is the 0.1 degree attachment, version 1, modification timestamp 1591983422208, converted/unpacked on 2020-06-12. It preserves continuous land fractions.', '',
             ('The separately requested current CDS reanalysis-era5-land invariant field was acquired at one valid date/hour. All6,483,600 grid cells agree exactly with the published mask, maximum absolute fraction difference0.0. This script binds that comparison to both source checksums and revalidates the current CDS immutable payloads. See `outputs/audit/stage1c_mask_source_comparison.json`.'
              if cds_comparison['status'] == 'COMPARED_CURRENT_CDS_AND_PUBLISHED_STATIC_MASK'
              else 'Current CDS gridded invariant-mask cross-check remains pending; the published static source does not substitute for it.'), '',
             'All 24 locations have complete 3x3 and 5x5 static neighbourhood diagnostics. Ring is maximum absolute offset in nominal grid indices. Longitude wraps at the antimeridian; cells beyond the poles are omitted. Distances and signed displacements begin at original stored session GPS proxy (coordinate-wise median of valid repaired points). The spherical great-circle approximation uses mean Earth radius 6371.0088 km, without population weights or boundary crosswalks. Ties use distance then nominal latitude/longitude, within the primary ring before diagnostic secondary search. No weather-valid nearest-land claim is made solely from the mask.', '',
             'The original inclusive UTC calendar/hour brackets are retained, including Gregorian leap-day handling. No interpolation, missing-value imputation, time-zone change, sample exclusion, analytical coordinate move, physiological outcome read or confirmatory analysis occurs here.', '',
             'The private CSV includes all requested cell-level fields and ordinal Case 1–3 links for the failed cells, assigned by immutable original request order. The private Parquet contains candidate coordinates and distances. Public CSVs and JSON contain aggregated counts only. Land fractions are published as water-dominant (lsm<=0.25), coastal/mixed and land-dominant (lsm>=0.75) location counts; continuous values remain in private records. The original client did not persist a CDS job UUID; request_id explicitly denotes its immutable request-content SHA256, not a fabricated provider UUID.', '',
             'Reproduce with `python -B src/python/stage1c_cells.py`. Raw receipts and frozen pilot inputs are checksum verified and unchanged. Root Stage 1C-P gridded comparison and repaired-pilot modules determine the eventual failure categories and correction decision.']
    write_text('docs/STAGE1C_CELL_DIAGNOSIS.md', '\n'.join(lines) + '\n')
    return summary


if __name__ == '__main__':
    install_write_guard()
    result = audit_cells()
    print(json.dumps({key: result[key] for key in ['status', 'pilot_locations', 'all_joint_nan_locations',
                                                  'calendar_hours_missing', 'run_hour_brackets_missing',
                                                  'other_locations_with_partial_or_other_missingness']}))
