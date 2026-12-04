"""Stream original FitRec HR records; export private session diagnostics and aggregates."""
from __future__ import annotations
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timezone
import gzip
import json
import math
import os
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
from pyproj import Geod
from empirical_common import parse_record, pseudonym, write_parquet
from project_io import PROJECT, write_json
from public_years import pooled_year_counts, year_sets

GEO = Geod(ellps='WGS84')
CONFIG = json.loads((PROJECT / 'config/config.yaml').read_text())
AUDIT = json.loads((PROJECT / 'config/empirical_audit.yaml').read_text())
Q = CONFIG['quality']
DIAG = AUDIT['diagnostics_only']
STEP = CONFIG['resampling']['primary_grid_seconds']


def arr(record, key):
    try:
        return np.asarray(record.get(key, []), dtype=float)
    except (ValueError, TypeError):
        return np.array([], dtype=float)


def safe_fraction(mask):
    return float(np.mean(mask)) if len(mask) else None


def longest_constant_seconds(t, hr):
    if len(t) < 2:
        return 0.0
    start = 0
    longest = 0.0
    for i in range(1, len(t)):
        if not np.isfinite(hr[i]) or not np.isfinite(hr[i-1]) or hr[i] != hr[i-1] or t[i] <= t[i-1]:
            start = i
        longest = max(longest, t[i] - t[start])
    return float(longest)


def binned_signal(t, values, valid, nbin):
    """Observed means within bins; interpolate only empty bins bracketed by short gaps."""
    index = np.floor((t - t[0]) / STEP).astype(int)
    good = valid & (index >= 0) & (index < nbin)
    counts = np.bincount(index[good], minlength=nbin)
    sums = np.bincount(index[good], weights=values[good], minlength=nbin)
    out = np.divide(sums, counts, out=np.full(nbin, np.nan), where=counts > 0)
    observed = counts > 0
    first_time = np.full(nbin, np.inf)
    last_time = np.full(nbin, -np.inf)
    np.minimum.at(first_time,index[good],t[good])
    np.maximum.at(last_time,index[good],t[good])
    positions = np.flatnonzero(observed)
    interpolated = np.zeros(nbin, dtype=bool)
    for left, right in zip(positions[:-1], positions[1:]):
        if right - left > 1 and first_time[right] - last_time[left] <= Q['interpolation_gap_seconds_max']:
            targets = np.arange(left + 1, right)
            out[targets] = np.interp(targets, [left, right], [out[left], out[right]])
            interpolated[targets] = True
    return out, observed, interpolated


def analyze(record):
    sport = str(record.get('sport', 'MISSING'))
    t, hr, lat, lon, alt, reported = [arr(record, key) for key in ['timestamp', 'heart_rate', 'latitude', 'longitude', 'altitude', 'speed']]
    n = len(t)
    base = {'session_hash': pseudonym(record.get('id'), 'session'), 'user_hash': pseudonym(record.get('userId'), 'user'),
            'sport': sport, 'gender': str(record.get('gender', 'MISSING')), 'points': n,
            'keys_present': list(record), 'field_types': [(k,type(v).__name__) for k,v in record.items()], 'sequence_length_mismatch': not (n == len(hr) == len(lat) == len(lon)),
            'is_running': sport in AUDIT['running_codes'], 'screen_eligible': False, 'stable_motion_segments': 0}
    base['valid_identifiers']=all(isinstance(record.get(k),int) and not isinstance(record.get(k),bool) for k in ['id','userId'])
    for key in ['heart_rate', 'timestamp', 'latitude', 'longitude', 'altitude', 'speed']:
        values = arr(record, key)
        base[key + '_points'] = len(values)
        base[key + '_missing_points'] = int(np.sum(~np.isfinite(values)))
    if n < 2 or not np.all(np.isfinite(t)):
        base['invalid_timestamp'] = True
        return base
    dt = np.diff(t)
    base.update(start_utc=float(t[0]), end_utc=float(t[-1]), duration_minutes=float((t[-1]-t[0])/60),
                nonmonotonic_timestamp=bool(np.any(dt < 0)), duplicate_timestamps=int(np.sum(dt == 0)),
                interval_median_seconds=float(np.median(dt)), interval_max_seconds=float(np.max(dt)),
                interval_over_30_fraction=float(np.mean(dt > Q['interpolation_gap_seconds_max'])),
                irregular_sampling=bool(np.std(dt) / np.mean(dt) > DIAG['irregular_interval_cv']) if np.mean(dt)>0 else True)
    try:
        base['start_year'] = datetime.fromtimestamp(t[0], timezone.utc).year
    except (ValueError, OSError, OverflowError):
        base['start_year'] = None
    if base['sequence_length_mismatch']:
        return base
    hr_valid = np.isfinite(hr) & (hr >= Q['hr_bpm_min']) & (hr <= Q['hr_bpm_max'])
    gps_valid = np.isfinite(lat) & np.isfinite(lon) & (abs(lat)<=90) & (abs(lon)<=180) & ~((lat==0)&(lon==0))
    base.update(hr_raw_coverage=safe_fraction(hr_valid), gps_raw_coverage=safe_fraction(gps_valid),
                hr_out_of_range_points=int(np.sum(~hr_valid)), invalid_gps_points=int(np.sum(~gps_valid)),
                constant_hr_seconds=longest_constant_seconds(t, hr), hr_mean=float(np.mean(hr[hr_valid])) if np.any(hr_valid) else None)
    if np.any(np.isfinite(hr)):
        base.update(hr_min=float(np.nanmin(hr)),hr_max=float(np.nanmax(hr)),hr_median=float(np.nanmedian(hr)))
    positive = dt > 0
    hr_jump = positive & np.isfinite(hr[:-1]) & np.isfinite(hr[1:]) & (np.abs(np.diff(hr)) > DIAG['hr_jump_bpm_per_second'] * dt)
    base['hr_jump_count'] = int(np.sum(hr_jump))
    edge_valid = gps_valid[:-1] & gps_valid[1:] & positive
    distance = np.full(n-1, np.nan)
    if np.any(edge_valid):
        _, _, distance[edge_valid] = GEO.inv(lon[:-1][edge_valid],lat[:-1][edge_valid],lon[1:][edge_valid],lat[1:][edge_valid])
    speed = np.divide(distance, dt, out=np.full(n-1,np.nan), where=positive)
    base.update(gps_distance_km=float(np.nansum(distance)/1000), gps_speed_median_m_s=float(np.nanmedian(speed)) if np.any(np.isfinite(speed)) else None,
                speed_over_running_max_fraction=safe_fraction(speed>Q['running_speed_m_s_max']),
                pause_edge_fraction=safe_fraction(speed<Q['pause_speed_m_s']),
                has_pause=bool(np.any(speed<Q['pause_speed_m_s'])))
    if len(reported)==n:
        rpt=reported[1:]*AUDIT['reported_speed_to_m_s']
        comparison=np.isfinite(rpt)&np.isfinite(speed)&(rpt>=0)&(speed<=20)
        base['reported_speed_comparable_points']=int(comparison.sum())
        base['reported_speed_mae_m_s']=float(np.mean(abs(rpt[comparison]-speed[comparison]))) if comparison.any() else None
    if not base['is_running']:
        return base
    # Coordinates and geometric route fingerprints below stay only in ignored private Parquet.
    if gps_valid.any():
        ok=np.flatnonzero(gps_valid)
        base.update(geo_start_y=float(lat[ok[0]]),geo_start_x=float(lon[ok[0]]),geo_end_y=float(lat[ok[-1]]),geo_end_x=float(lon[ok[-1]]),
                    geo_mean_y=float(np.median(lat[ok])),geo_mean_x=float(np.median(lon[ok])))
        phi=np.radians(lat[ok]); lam=np.radians(lon[ok]); scale=6371008.8/DIAG['route_cell_size_m']
        cells=np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],axis=1)*scale
        base['route_cells']=sorted(set(','.join(map(str, c)) for c in np.floor(cells).astype(np.int64)))
    if np.any(dt <= 0) or t[-1]<=t[0] or (t[-1]-t[0])>86400:
        return base
    nbin=int((t[-1]-t[0])//STEP)
    if nbin<1:
        return base
    h,ho,hi=binned_signal(t,hr,hr_valid,nbin)
    y,go,gi=binned_signal(t,lat,gps_valid,nbin)
    x,_,_=binned_signal(t,lon,gps_valid,nbin)
    usable=np.isfinite(h)&np.isfinite(x)&np.isfinite(y)
    interpolated=(hi|gi)&usable
    base.update(grid_bins=nbin,valid_grid_bins=int(usable.sum()),hr_grid_coverage=float(np.isfinite(h).mean()),
                gps_grid_coverage=float(np.isfinite(y).mean()),grid_interpolated_fraction=float(interpolated.sum()/usable.sum()) if usable.any() else 1,
                observed_hr_grid_fraction=float(ho.mean()),observed_gps_grid_fraction=float(go.mean()))
    duration=base['duration_minutes']
    base['screen_eligible']=bool(base['valid_identifiers'] and Q['duration_minutes_min']<=duration<=Q['duration_minutes_max'] and base['hr_grid_coverage']>=Q['hr_coverage_min'] and base['gps_grid_coverage']>=Q['gps_coverage_min'] and usable.sum()>=Q['valid_resampled_observations_min'] and base['grid_interpolated_fraction']<=Q['interpolated_fraction_max'])
    v=np.full(nbin,np.nan)
    good=np.isfinite(y[:-1])&np.isfinite(y[1:])&np.isfinite(x[:-1])&np.isfinite(x[1:])
    if good.any():
        _,_,d=GEO.inv(x[:-1][good],y[:-1][good],x[1:][good],y[1:][good])
        v[np.flatnonzero(good)+1]=d/STEP
    nseg=int(CONFIG['planned_segments']['primary_minutes']*60/STEP)
    stable=0
    for start in range(0,nbin-nseg+1,nseg):
        vh=v[start:start+nseg]; valid=usable[start:start+nseg]&np.isfinite(vh)
        if valid.mean()<CONFIG['planned_segments']['valid_fraction_min']:
            continue
        vh=vh[valid]; average=vh.mean()
        if Q['running_speed_m_s_min']<=average<=Q['running_speed_m_s_max'] and np.std(vh)/average<=DIAG['stable_segment_speed_cv_max'] and np.all(vh>=Q['pause_speed_m_s']) and np.all(vh<=Q['running_speed_m_s_max']):
            stable+=1
    base['stable_motion_segments']=stable
    return base


def analyze_batch(lines):
    result=[]
    for line in lines:
        try:
            result.append(analyze(parse_record(line)))
        except Exception as exc:
            result.append({'record_error_type':type(exc).__name__})
    return result


def batches(path, batch_size=200, limit=None):
    batch=[]; total=0
    with gzip.open(path,'rt',encoding='utf-8') as stream:
        for line in stream:
            if limit is not None and total>=limit:break
            total+=1;batch.append(line)
            if len(batch)==batch_size:
                yield batch;batch=[]
    if batch:yield batch


def quantiles(values):
    series=pd.Series(values,dtype='float64').dropna()
    return {str(k):float(v) for k,v in series.quantile([0,.25,.5,.75,.95,1]).items()} if len(series) else {}


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--workers',type=int,default=4)
    parser.add_argument('--limit',type=int)
    args=parser.parse_args()
    if not os.environ.get('FITREC_HASH_SECRET'):raise RuntimeError('External or ephemeral process secret required')
    path=PROJECT/AUDIT['raw_hr_file']
    started=time.time(); rows=[]; errors=Counter(); keys=Counter(); types=Counter(); last=0
    # Executor.map eagerly buffers on older Python versions; bound pending chunks explicitly.
    from concurrent.futures import wait,FIRST_COMPLETED
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        source=iter(batches(path,limit=args.limit)); pending=set()
        def fill():
            while len(pending)<2*args.workers:
                try:chunk=next(source)
                except StopIteration:break
                pending.add(pool.submit(analyze_batch,chunk))
        fill()
        while pending:
            done,pending=wait(pending,return_when=FIRST_COMPLETED)
            for future in done:
                for row in future.result():
                    if 'record_error_type' in row:errors[row['record_error_type']]+=1
                    else:
                        keys.update(row.pop('keys_present')); types.update(tuple(item) for item in row.pop('field_types')); rows.append(row)
            fill()
            if len(rows)-last>=10000:
                last=len(rows);print(json.dumps({'stage':'hr_audit','records_processed':len(rows),'elapsed_seconds':round(time.time()-started)}),flush=True)
    df=pd.DataFrame(rows)
    df['duplicate_session_key']=df.session_hash.duplicated(keep=False)
    df['screen_eligible_before_unique_key_check']=df.screen_eligible
    df.loc[df.duplicate_session_key,'screen_eligible']=False
    running=df[df.is_running].copy()
    users=df.groupby('user_hash').agg(sessions=('session_hash','size'),first=('start_utc','min'),last=('end_utc','max'))
    run_users=running.groupby('user_hash').size()
    screen=running[running.screen_eligible.fillna(False)]
    counts=screen.groupby('user_hash').size()
    stable=screen[screen.stable_motion_segments>0]
    summary={'status':'COMPLETE' if not errors and not args.limit else 'PARTIAL_OR_ERRORS','full_file':args.limit is None,'record_errors':dict(errors),
             'records':len(df),'users':int(df.user_hash.nunique()),'sports':{str(k):int(v) for k,v in df.sport.value_counts().items()},
             'observed_schema':[{'field':key,'present_records':count,'types':{dtype:n for (field,dtype),n in types.items() if field==key}} for key,count in keys.items()],
             'gender_records':{str(k):int(v) for k,v in df.gender.value_counts().items()},
             'sessions_per_user':quantiles(users.sessions),'followup_days_per_user':quantiles((users['last']-users['first'])/86400),
             'calendar_year_records':pooled_year_counts(*year_sets(df.dropna(subset=['start_year']),'start_year')),
             'duplicate_session_ids':int(df.session_hash.duplicated().sum()),'running_records':len(running),'running_users':int(running.user_hash.nunique()),
             'rows_with_nonunique_session_key':int(df.duplicate_session_key.sum()),
             'invalid_identifier_records':int((~df.valid_identifiers).sum()),
             'running_sessions_per_user':quantiles(run_users),'running_duration_minutes':quantiles(running.duration_minutes),
             'running_interval_median_seconds':quantiles(running.interval_median_seconds),'running_irregular_fraction':float(running.irregular_sampling.mean()),
             'running_nonmonotonic_records':int(running.nonmonotonic_timestamp.sum()),'running_duplicate_timestamp_records':int((running.duplicate_timestamps>0).sum()),
             'running_length_mismatch_records':int(running.sequence_length_mismatch.sum()),'running_records_with_pauses':int(running.has_pause.sum()),
             'running_hr_constant_120_seconds_records':int((running.constant_hr_seconds>=DIAG['constant_hr_run_seconds']).sum()),
             'running_hr_jump_records':int((running.hr_jump_count>0).sum()),
             'provisional_screen_sessions':len(screen),'provisional_screen_users':int(screen.user_hash.nunique()),'screen_runners_with_15_sessions':int((counts>=CONFIG['continuation']['valid_sessions_per_runner_min']).sum()),
             'screen_sessions_with_stable_motion_segment':len(stable),'screen_users_with_stable_motion_segment':int(stable.user_hash.nunique()),
             'stable_motion_segments_in_screen':int(screen.stable_motion_segments.sum()),
             'running_hr_raw_coverage':quantiles(running.hr_raw_coverage),'running_gps_raw_coverage':quantiles(running.gps_raw_coverage),
             'raw_hr_minimum_bpm':float(df.hr_min.min()),'raw_hr_maximum_bpm':float(df.hr_max.max()),
             'running_session_hr_means_bpm':quantiles(running.hr_mean),
             'running_hr_grid_coverage':quantiles(running.hr_grid_coverage),'running_gps_grid_coverage':quantiles(running.gps_grid_coverage),
             'running_grid_interpolated_fraction':quantiles(running.grid_interpolated_fraction),
             'running_reported_speed_mae_m_s':quantiles(running.reported_speed_mae_m_s) if 'reported_speed_mae_m_s' in running else {},
             'limitations':['Screen is necessary-condition eligibility, not a final sample.','Stable-motion segments omit validated grade, lag and HR artifact exclusions.','Observed workout history is not complete real-life exercise history.','No meteorological or adaptation model estimated.'],
             'elapsed_seconds':round(time.time()-started,2)}
    for col in ['route_cells']:
        if col in df:df[col]=df[col].apply(lambda x:x if isinstance(x,list) else [])
    write_parquet('data/interim/hr_session_audit.parquet',df)
    write_json('outputs/audit/hr_audit_summary.json',summary)
    print(json.dumps({key:summary[key] for key in ['status','records','running_records','running_users','provisional_screen_sessions','screen_runners_with_15_sessions','elapsed_seconds']}))


if __name__=='__main__':main()
