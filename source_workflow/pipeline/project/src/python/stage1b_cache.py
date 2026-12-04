"""Build private original point caches without persisting raw identifiers or changing existing pseudonyms."""
from __future__ import annotations
from collections import Counter
from datetime import datetime,timezone
import gzip,json,math,time
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import pyarrow as pa
from empirical_common import parse_record,write_parquet
from project_io import PROJECT,write_json,sha256,utc_now

RAW_FIELDS={'raw_t':'timestamp','raw_hr':'heart_rate','raw_lat':'latitude','raw_lon':'longitude','raw_alt':'altitude','raw_speed':'speed'}
SCHEMA=pa.schema([('session_hash',pa.string()),('user_hash',pa.string()),('source_row_order',pa.int64()),('source_hr_line',pa.int64()),
                 ('metadata_start_utc',pa.float64()),('metadata_end_utc',pa.float64()),
                 *[(k,pa.list_(pa.float64())) for k in [*RAW_FIELDS,'meta_t']]])

def numeric(v):
    try:return np.asarray(v if isinstance(v,(list,tuple,np.ndarray)) else [],dtype=float)
    except (ValueError,TypeError):return np.array([],dtype=float)

def iso_epoch(values):
    if not isinstance(values,list):return np.array([],dtype=float)
    if values and all(isinstance(x,str) and x.endswith('Z') for x in values):
        try:
            a=np.array([x[:-1] for x in values],dtype='datetime64[us]')
            result=a.astype(np.int64).astype(float)/1e6
            result[np.isnat(a)]=np.nan
            return result
        except (ValueError,OverflowError):pass
    result=[]
    epoch=datetime(1970,1,1,tzinfo=timezone.utc)
    for value in values:
        try:
            d=datetime.fromisoformat(value.replace('Z','+00:00'))
            result.append((d.astimezone(timezone.utc)-epoch).total_seconds() if d.tzinfo is not None else np.nan)
        except (AttributeError,TypeError,ValueError,OverflowError):result.append(np.nan)
    return np.array(result,dtype=float)

def validate_points(t,mt):
    row={'pointwise_clock_checked':True,'pointwise_clock_pass':False,'pointwise_max_abs_residual_seconds':None,
         'matched_timestamp_points':0,'unmatched_timestamp_points':int(max(len(t),len(mt))),
         'nonconstant_hr_offset_points':None,'ordered_point_count_agrees':len(t)==len(mt)}
    if len(t)<2 or len(t)!=len(mt) or not np.isfinite(t).all() or not np.isfinite(mt).all():return row
    reconstructed=mt[0]+(t-t[0])
    residual=reconstructed-mt
    absolute=abs(residual)
    row.update(pointwise_clock_pass=bool((absolute<=1).all()),
               pointwise_max_abs_residual_seconds=float(absolute.max()),
               matched_timestamp_points=int((absolute<=1).sum()),
               unmatched_timestamp_points=int((absolute>1).sum()),
               nonconstant_hr_offset_points=int((abs((t-mt)-(t[0]-mt[0]))>1).sum()))
    return row

def main():
    started=time.time()
    h=pd.read_parquet(PROJECT/'data/interim/hr_session_audit.parquet',columns=['session_hash','is_running'])
    selected=set(h.loc[h.is_running,'session_hash'])
    m=pd.read_parquet(PROJECT/'data/interim/metadata_sessions.parquet',
                      columns=['session_hash','user_hash','source_line_number','sport','start_utc','last_utc'])
    m=m[m.session_hash.isin(selected)]
    if len(m)!=len(selected) or m.source_line_number.duplicated().any():raise RuntimeError('Metadata source-line linkage is not one-to-one')
    lookup={int(r.source_line_number):r for r in m.itertuples(index=False)}
    by_raw_id={}
    with gzip.open(PROJECT/'data/raw/endomondoMeta.json.gz','rt',encoding='utf-8') as stream:
        for line_no,line in enumerate(stream,1):
            if line_no not in lookup:continue
            rec=parse_record(line); link=lookup[line_no]
            if rec.get('sport')!='run' or not isinstance(rec.get('id'),int):raise RuntimeError('Source-line contract does not match running metadata')
            if rec['id'] in by_raw_id:raise RuntimeError('Duplicate original metadata key')
            by_raw_id[rec['id']]={'session_hash':link.session_hash,'user_hash':link.user_hash,
                                 'source_row_order':line_no,'raw_user_in_memory_only':rec.get('userId'),
                                 'metadata_start_utc':float(link.start_utc),'metadata_end_utc':float(link.last_utc),
                                 'meta_t':iso_epoch(rec.get('timestamp'))}
            if len(by_raw_id)%20000==0:print(json.dumps({'stage':'metadata_point_cache','selected_records':len(by_raw_id),'elapsed_seconds':round(time.time()-started)}),flush=True)
    if len(by_raw_id)!=len(selected):raise RuntimeError('Selected metadata record count mismatch')
    print(json.dumps({'stage':'metadata_point_cache_complete','records':len(by_raw_id)}),flush=True)
    chunks=[];rows=[];checks=[];seen=set();parts=0
    def flush():
        nonlocal rows,parts
        if not rows:return
        name=f'data/interim/stage1b_raw/part-{parts:05d}.parquet'
        write_parquet(name,pa.Table.from_pylist(rows,schema=SCHEMA))
        chunks.append({'path':name,'rows':len(rows),'sha256':sha256(PROJECT/name)})
        rows=[];parts+=1
    with gzip.open(PROJECT/'data/raw/endomondoHR.json.gz','rt',encoding='utf-8') as stream:
        for line_no,line in enumerate(stream,1):
            rec=parse_record(line)
            if rec.get('sport')!='run':continue
            link=by_raw_id.get(rec.get('id'))
            if link is None or rec.get('userId')!=link['raw_user_in_memory_only']:raise RuntimeError('Raw HR-to-metadata identity contract failed')
            key=link['session_hash']
            if key in seen:raise RuntimeError('Duplicate HR source session')
            seen.add(key)
            arrays={k:numeric(rec.get(v)) for k,v in RAW_FIELDS.items()}
            row={k:v for k,v in link.items() if k not in ['raw_user_in_memory_only','meta_t']}
            row.update(source_hr_line=line_no,meta_t=link['meta_t'].tolist(),**{k:v.tolist() for k,v in arrays.items()})
            rows.append(row)
            check=validate_points(arrays['raw_t'],link['meta_t'])
            checks.append({'session_hash':key,'user_hash':link['user_hash'],'source_row_order':link['source_row_order'],**check})
            if len(rows)>=2000:flush()
            if len(seen)%10000==0:print(json.dumps({'stage':'original_point_cache','running_records':len(seen),'elapsed_seconds':round(time.time()-started)}),flush=True)
    flush()
    if seen!=selected:raise RuntimeError('Running cache completeness failed')
    write_parquet('data/interim/stage1b_pointwise_clock.parquet',checks)
    d=pd.DataFrame(checks)
    summary={'status':'COMPLETE','running_sessions':len(seen),'pointwise_pass':int(d.pointwise_clock_pass.sum()),
             'point_count_agreement':int(d.ordered_point_count_agrees.sum()),
             'comparison':'Ordered source timestamps: same-length sequences, all finite, metadata_start+HR_elapsed versus every metadata timestamp; no nearest-point assumption or uniform timezone subtraction.',
             'tolerance_seconds':1,'elapsed_seconds':round(time.time()-started,2)}
    write_json('outputs/audit/stage1b_point_cache_summary.json',summary)
    write_json('data/interim/stage1b_raw/manifest.json',{'created_utc':utc_now(),'status':'COMPLETE','chunks':chunks,'records':len(seen),
               'raw_identifiers_persisted':False,'existing_pseudonyms_preserved':True,
               'source_ordinal_basis':'Immutable original metadata line number; source identity checked in process memory only.'})
    print(json.dumps(summary),flush=True)

if __name__=='__main__':main()

