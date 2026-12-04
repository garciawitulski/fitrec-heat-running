"""Run prespecified repair/selection diagnostics from verified private point cache."""
from __future__ import annotations
import argparse,json,time
from concurrent.futures import ProcessPoolExecutor,as_completed
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from pyproj import Geod
from project_io import PROJECT,write_json,sha256,install_write_guard
from empirical_common import write_parquet
from stage1b_signals import analyze_session_signals,event_priority

GEO=Geod(ellps='WGS84')

def geometry(arrays):
    t,y,x=[np.asarray(arrays[k],float) for k in ['timestamp','latitude','longitude']]
    out={'route_cells':[],'gps_distance_km':None,**{k:None for k in ['geo_start_y','geo_start_x','geo_end_y','geo_end_x','geo_mean_y','geo_mean_x']}}
    if len(y)!=len(t) or len(x)!=len(t):return out
    good=np.isfinite(y)&np.isfinite(x)&(abs(y)<=90)&(abs(x)<=180)&~((y==0)&(x==0))
    ix=np.flatnonzero(good)
    if not len(ix):return out
    out.update(geo_start_y=float(y[ix[0]]),geo_start_x=float(x[ix[0]]),geo_end_y=float(y[ix[-1]]),geo_end_x=float(x[ix[-1]]),geo_mean_y=float(np.median(y[ix])),geo_mean_x=float(np.median(x[ix])))
    edge=good[:-1]&good[1:]&(np.diff(t)>0)
    if edge.any():
        lengths=GEO.inv(x[:-1][edge],y[:-1][edge],x[1:][edge],y[1:][edge])[2]
        out['gps_distance_km']=float(np.sum(lengths)/1000)
    phi,lam=np.radians(y[ix]),np.radians(x[ix])
    xyz=np.stack([np.cos(phi)*np.cos(lam),np.cos(phi)*np.sin(lam),np.sin(phi)],axis=1)*(6371008.8/100)
    out['route_cells']=[','.join(map(str,row)) for row in np.unique(np.floor(xyz).astype(np.int64),axis=0)]
    return out

def process_chunk(item):
    install_write_guard()
    config=json.loads((PROJECT/'config/config.yaml').read_text(encoding='utf-8'))
    settings=json.loads((PROJECT/'config/stage1b.yaml').read_text(encoding='utf-8'))
    source=PROJECT/item['path']
    if sha256(source)!=item['sha256']:raise ValueError('Private cache checksum mismatch')
    rows=[];variant_schema=None;history_schema=None
    for record in pq.read_table(source).to_pylist():
        result=analyze_session_signals(record,config,settings)
        select=result['selection'];strict=result['strict_selection']
        priority=event_priority(record,config,settings)
        row={k:record[k] for k in ['session_hash','user_hash','source_row_order']}
        row.update(result['repair_metrics']);row.update(result['fingerprints']);row.update(select['grid_metrics'])
        row.update(geometry(result['repaired_arrays']))
        row.update(event_rank_clock=priority[0],event_rank_negative_coverage=priority[1],
                   reference_segments=select['reference_counts']['speed'],reference_grade_segments=select['reference_counts']['speed_and_grade'],
                   strict_reference_segments=0 if strict is None else strict['reference_counts']['speed'],
                   strict_grid_quality_pass=False if strict is None else strict['grid_metrics']['session_quality_pass'],
                   segment_counts=[r['selected_segments'] for r in select['segment_counts']],
                   segment_candidates=[r['candidate_windows'] for r in select['segment_counts']],
                   segment_paired_windows=[r['paired_coverage_windows'] for r in select['segment_counts']],
                   segment_grade_coverage_windows=[r['grade_coverage_windows'] for r in select['segment_counts']],
                   history_counts=[r['selected_segments'] for r in select['history_counts']])
        if variant_schema is None:
            variant_schema=[{k:r[k] for k in ['window_minutes','speed_cv_max','hr_lag_seconds','stability_mode','grade_units_status']} for r in select['segment_counts']]
            history_schema=[{k:r[k] for k in ['window_minutes','hr_lag_seconds','history_seconds','strict_speed_cv_required']} for r in select['history_counts']]
        rows.append(row)
    relative=item['path'].replace('stage1b_raw/','stage1b_signals/')
    write_parquet(relative,rows)
    return {'path':relative,'rows':len(rows),'sha256':sha256(PROJECT/relative),'variant_schema':variant_schema,'history_schema':history_schema}

def main():
    parser=argparse.ArgumentParser();parser.add_argument('--workers',type=int,default=4);args=parser.parse_args()
    manifest=json.loads((PROJECT/'data/interim/stage1b_raw/manifest.json').read_text())
    if manifest['status']!='COMPLETE':raise ValueError('Complete raw point cache required')
    started=time.monotonic();completed=[]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures=[pool.submit(process_chunk,item) for item in manifest['chunks']]
        for future in as_completed(futures):
            completed.append(future.result())
            print(json.dumps({'signal_chunks_complete':len(completed),'of':len(futures),'elapsed_seconds':round(time.monotonic()-started)}),flush=True)
    completed.sort(key=lambda r:r['path'])
    schemas={k:completed[0][k] for k in ['variant_schema','history_schema']}
    for item in completed:
        for key in schemas:
            if item.pop(key)!=schemas[key]:raise ValueError('Variant order changed across private chunks')
    write_json('data/interim/stage1b_signals/manifest.json',{'status':'COMPLETE','chunks':completed,**schemas,
        'source_cache_manifest_sha256':sha256(PROJECT/'data/interim/stage1b_raw/manifest.json'),
        'signal_module_sha256':sha256(PROJECT/'src/python/stage1b_signals.py'),
        'base_config_sha256':sha256(PROJECT/'config/config.yaml'),
        'processor_code_sha256':sha256(PROJECT/'src/python/stage1b_process_signals.py'),
        'settings_sha256':sha256(PROJECT/'config/stage1b.yaml'),'elapsed_seconds':round(time.monotonic()-started,2)})

if __name__=='__main__':main()
