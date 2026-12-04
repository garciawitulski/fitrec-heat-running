"""Audit metadata-only records and form conservative recorded-history candidates."""
from __future__ import annotations
import csv,io,json
import numpy as np
import pandas as pd
from project_io import PROJECT,write_json,write_text,utc_now
from empirical_common import write_parquet

def csv_out(name,rows):
    b=io.StringIO();w=csv.DictWriter(b,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows);write_text(name,b.getvalue())

def weather_fields(value):
    try:
        obj=json.loads(value) if isinstance(value,str) else value
        if not isinstance(obj,dict):return (False,False,False)
        return (True, isinstance(obj.get('temperature'),(int,float)) and not isinstance(obj.get('temperature'),bool),
                isinstance(obj.get('humidity'),(int,float)) and not isinstance(obj.get('humidity'),bool))
    except (ValueError,TypeError):return (False,False,False)

def main():
    m=pd.read_parquet(PROJECT/'data/interim/metadata_sessions.parquet')
    h=pd.read_parquet(PROJECT/'data/interim/hr_session_audit.parquet',columns=['session_hash'])
    m['has_hr_record']=m.session_hash.isin(h.session_hash)
    flags=pd.DataFrame(m.weather_raw_json.map(weather_fields).tolist(),index=m.index,columns=['weather_dict','temperature_numeric','humidity_numeric'])
    m=pd.concat([m,flags],axis=1)
    m['metadata_clock_valid']=m.start_utc.notna() & m.last_utc.notna() & m.timestamp_parse_failures.eq(0) & m.timestamp_decreases.eq(0)
    m['metadata_calendar_valid']=m.timestamp_first_year.between(1990,2026) & m.last_utc.le(pd.Timestamp.now(tz='UTC').timestamp())
    m['recorded_elapsed_minutes']=(m.last_utc-m.start_utc)/60
    m['duration_candidate_numeric']=pd.to_numeric(m.duration_raw,errors='coerce')
    m['positive_recorded_span']=m.recorded_elapsed_minutes.gt(0) & m.recorded_elapsed_minutes.le(1440)
    m['history_time_candidate']=m.metadata_clock_valid & m.metadata_calendar_valid & m.positive_recorded_span
    m['running_code']=m.sport.eq('run')
    m['history_candidate_running']=m.history_time_candidate & m.running_code
    # Source contains no location fields in any metadata record; do not infer home locations.
    m['direct_geolocation_available']=False
    m['outdoor_status']='UNVERIFIED_FROM_SPORT_LABEL_ALONE'
    m['direct_era5_possible_without_hr_geography']=False
    same_start=m.duplicated(['user_hash','start_utc'],keep=False)&m.start_utc.notna()
    m['metadata_concurrent_group']=same_start
    # Exact metadata signatures, not full-sensor equality, are separately identified.
    signature=['user_hash','sport','start_utc','last_utc','timestamp_n','duration_raw','distance_raw','ascent_raw','descent_raw']
    comparable=m.dropna(subset=['user_hash','start_utc','last_utc'])
    duplicate_signature=comparable.duplicated(signature,keep=False)
    m['metadata_signature_repeated']=False
    m.loc[comparable.index,'metadata_signature_repeated']=duplicate_signature
    order=m.sort_values(['user_hash','start_utc','source_line_number'])
    exact_redundant=order.duplicated(signature,keep='first')&order.start_utc.notna()
    m['metadata_signature_redundant']=False;m.loc[order.index,'metadata_signature_redundant']=exact_redundant
    survivors=order.loc[~exact_redundant].copy()
    ambiguous=survivors.duplicated(['user_hash','start_utc'],keep=False)&survivors.start_utc.notna()
    ambiguous_keys=set(zip(survivors.loc[ambiguous,'user_hash'],survivors.loc[ambiguous,'start_utc']))
    m['metadata_nonexact_concurrent_unresolved']=[(u,t) in ambiguous_keys for u,t in zip(m.user_hash,m.start_utc)]
    m['conservative_history_keep']=~m.metadata_signature_redundant & ~m.metadata_nonexact_concurrent_unresolved
    m['eligible_recorded_running_history']=m.history_candidate_running & m.conservative_history_keep
    only=m.loc[~m.has_hr_record]
    rows=[]
    for label,group in [('all_metadata_without_hr',only),('running_metadata_without_hr',only[only.running_code])]:
        rows.append({'population':label,'records':len(group),'with_sport':int(group.sport.notna().sum()),
                     'with_numeric_positive_duration_raw':int(group.duration_candidate_numeric.gt(0).sum()),
                     'with_valid_clock_sequence':int(group.metadata_clock_valid.sum()),
                     'with_valid_calendar_and_positive_span':int(group.history_time_candidate.sum()),
                     'with_direct_location':0,'with_weather_dictionary':int(group.weather_dict.sum()),
                     'with_numeric_internal_temperature':int(group.temperature_numeric.sum()),
                     'with_numeric_internal_humidity':int(group.humidity_numeric.sum()),
                     'direct_ERA5_possible':0,'verified_outdoor':0,
                     'eligible_recorded_running_history_after_conservative_metadata_dedup':int(group.eligible_recorded_running_history.sum())})
    summary={'status':'COMPLETE_METADATA_CAPABILITY_AUDIT','metadata_records':len(m),'metadata_only_records':len(only),
             'metadata_only_running_records':int(only.running_code.sum()),'all_metadata_same_start_records':int(same_start.sum()),
             'metadata_signature_redundant_records':int(m.metadata_signature_redundant.sum()),
             'metadata_nonexact_concurrent_unresolved_records':int(m.metadata_nonexact_concurrent_unresolved.sum()),
             'all_recorded_running_history_candidates':int(m.eligible_recorded_running_history.sum()),
             'hr_recorded_running_history_candidates':int((m.eligible_recorded_running_history&m.has_hr_record).sum()),
             'metadata_only_recorded_running_history_candidates':int((m.eligible_recorded_running_history&~m.has_hr_record).sum()),
             'weather_for_heat_history':'UNRESOLVED: no coordinates on metadata-only rows; internal weather units/provenance not validated.',
             'training_volume_measure':'Recorded elapsed span, not verified active exercise duration; raw duration scale remains probable seconds only.',
             'history_deduplication':'Exact metadata signatures collapse by immutable source ordinal; remaining same-runner/start groups excluded in conservative history; not equivalent to full-trace adjudication.',
             'no_outcome_use_of_metadata_only_records':True,'outdoor_inference':'run is a label, not verified outdoor evidence; no GPS imputation from runner identity',
             'capability_rows':rows}
    cols=['session_hash','user_hash','source_line_number','sport','start_utc','last_utc','has_hr_record','recorded_elapsed_minutes',
          'history_time_candidate','eligible_recorded_running_history','metadata_signature_redundant','metadata_nonexact_concurrent_unresolved',
          'weather_dict','temperature_numeric','humidity_numeric','outdoor_status']
    write_parquet('data/interim/stage1b_metadata_history.parquet',m[cols])
    csv_out('outputs/audit/stage1b_metadata_only_capabilities.csv',rows)
    write_json('outputs/audit/stage1b_metadata_only_summary.json',summary)
    write_text('docs/METADATA_ONLY_HISTORY.md','# Metadata-only recorded histories\n\n'+json.dumps(summary,indent=2)+'\n\nMetadata-only records are never HR outcomes. Running history counts and recorded elapsed spans can be audited independently of heat classification. No unrecorded day is classified as verified zero exercise. Heat histories require legitimate, validated weather with observed location or validated internal exposure; neither is available for metadata-only records at this stage.\n')
    print(json.dumps({k:summary[k] for k in ['status','metadata_only_records','metadata_only_running_records','metadata_only_recorded_running_history_candidates']}),flush=True)

if __name__=='__main__':main()

