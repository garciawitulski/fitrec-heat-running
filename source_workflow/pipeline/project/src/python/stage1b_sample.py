"""Adjudicate coincident recorded events and aggregate Stage 1B selection flows."""
from __future__ import annotations
import json
from itertools import combinations
import numpy as np
import pandas as pd
from pyproj import Geod
from project_io import PROJECT,write_json,write_text,sha256
from empirical_common import write_parquet

GEO=Geod(ellps='WGS84')

def event_class(group,settings):
    signatures=group.exact_full_trace_sha256
    if signatures.notna().all() and signatures.nunique()==1:return 'exact duplicate event'
    probable=True;separate=True
    for (_,a),(_,b) in combinations(group.iterrows(),2):
        if pd.notna(a.exact_full_trace_sha256) and a.exact_full_trace_sha256==b.exact_full_trace_sha256:
            separate=False;continue
        geo=[a.geo_start_y,a.geo_start_x,a.geo_end_y,a.geo_end_x,b.geo_start_y,b.geo_start_x,b.geo_end_y,b.geo_end_x]
        if not np.isfinite(geo).all():return 'unresolved'
        ds=GEO.inv(a.geo_start_x,a.geo_start_y,b.geo_start_x,b.geo_start_y)[2]
        de=GEO.inv(a.geo_end_x,a.geo_end_y,b.geo_end_x,b.geo_end_y)[2]
        ca,cb=set(a.route_cells),set(b.route_cells)
        jac=len(ca&cb)/len(ca|cb) if ca|cb else 0
        da,db=a.metadata_span_seconds,b.metadata_span_seconds
        relative=abs(da-db)/max(da,db) if np.isfinite([da,db]).all() and min(da,db)>0 else np.inf
        probable &= max(ds,de)<=settings['probable_geodesic_endpoint_m_max'] and jac>=settings['probable_route_jaccard_min'] and relative<=settings['probable_duration_relative_difference_max']
        separate &= min(ds,de)>=settings['concurrent_distinguishable_endpoint_m_min']
    if probable:return 'probable duplicate with minor field differences'
    if separate:return 'concurrent but distinguishable event'
    return 'unresolved'

def adjudicate(data,settings,time_column='start_utc_meta'):
    frame=data.copy()
    frame['event_class']='singleton';frame['event_main_keep']=True
    frame['event_exclude_nonexact_sensitivity_keep']=True;frame['event_group_size']=1
    frame['event_group_order']=frame.source_row_order
    candidate=frame[frame.duplicated(['user_hash',time_column],keep=False)&frame[time_column].notna()]
    counts=[]
    for _,group in candidate.groupby(['user_hash',time_column],sort=False):
        classification=event_class(group,settings);ix=group.index
        frame.loc[ix,'event_class']=classification;frame.loc[ix,'event_main_keep']=False
        frame.loc[ix,'event_group_size']=len(group);frame.loc[ix,'event_group_order']=int(group.source_row_order.min())
        ranked=group.sort_values(['clock_eligible','event_rank_clock','event_rank_negative_coverage','source_row_order'],ascending=[False,True,True,True],kind='stable')
        if classification!='unresolved':frame.loc[ranked.index[0],'event_main_keep']=True
        frame.loc[ix,'event_exclude_nonexact_sensitivity_keep']=False
        if classification=='exact duplicate event':frame.loc[ranked.index[0],'event_exclude_nonexact_sensitivity_keep']=True
        counts.append({'classification':classification,'records':len(group),'retained_main':int(classification!='unresolved')})
    return frame,pd.DataFrame(counts,columns=['classification','records','retained_main'])

def aggregate_groups(groups):
    return [{'classification':label,'groups':len(g),'records':int(g.records.sum()),'retained_main':int(g.retained_main.sum())}
            for label,g in groups.groupby('classification',sort=True)]

def flow_row(frame,mask,label,segment_col):
    sub=frame.loc[mask];counts=sub.groupby('user_hash').size()
    segments=sub[segment_col].fillna(0)
    stable=sub.loc[segments.gt(0)]
    return {'sample':label,'sessions':len(sub),'runners':int(sub.user_hash.nunique()),'runners_with_15_sessions_descriptive_only':int(counts.ge(15).sum()),
            'reference_segments':int(segments.sum()),'sessions_with_reference_segment':len(stable),'runners_with_reference_segment':int(stable.user_hash.nunique()),
            'route_recovery_status':'MERGE_WITH_VALIDATED_ROUTE_ASSIGNMENTS_LATER','reference_window_minutes':2,'reference_speed_cv':.10,'reference_lag_seconds':60}

def main():
    settings=json.loads((PROJECT/'config/stage1b.yaml').read_text(encoding='utf-8'))
    manifest=json.loads((PROJECT/'data/interim/stage1b_signals/manifest.json').read_text())
    if manifest['status']!='COMPLETE':raise ValueError('Signal scan incomplete')
    frames=[]
    for item in manifest['chunks']:
        path=PROJECT/item['path']
        if sha256(path)!=item['sha256']:raise ValueError('Signal chunk checksum mismatch')
        frames.append(pd.read_parquet(path))
    signals=pd.concat(frames,ignore_index=True)
    if signals.session_hash.duplicated().any():raise ValueError('Duplicate session linkage keys')
    clocks=pd.read_parquet(PROJECT/'data/interim/stage1b_clock_sessions.parquet')
    cols=['session_hash','user_hash','clock_eligible','start_utc_meta','canonical_start_utc','canonical_end_utc','metadata_span_seconds','clock_resolution_reason']
    data=signals.merge(clocks[cols],on=['session_hash','user_hash'],validate='one_to_one',how='left')
    if data.clock_eligible.isna().any():raise ValueError('Clock linkage incomplete')
    old=pd.read_parquet(PROJECT/'data/interim/hr_session_audit.parquet',columns=['session_hash','is_running','screen_eligible','stable_motion_segments','start_utc'])
    old=old.loc[old.is_running].rename(columns={'screen_eligible':'old_strict_screen_eligible','stable_motion_segments':'old_lag0_stable_motion_segments','start_utc':'legacy_hr_start'})
    data=data.merge(old.drop(columns='is_running'),on='session_hash',validate='one_to_one')
    legacy=data.loc[data.old_strict_screen_eligible].copy()
    _,legacy_groups=adjudicate(legacy,settings['events'],'legacy_hr_start')
    data,groups=adjudicate(data,settings['events'])
    data['start_utc']=data.canonical_start_utc;data['end_utc']=data.canonical_end_utc
    shared=data.clock_eligible & data.event_main_keep
    data['flow_A_strict']=shared & data.old_strict_screen_eligible
    data['flow_B_repaired']=shared & data.primary_collision_clock_eligible & data.session_quality_pass
    data['flow_C_exclude_repaired']=data.flow_B_repaired & ~data.repair_performed
    data['screen_eligible']=data.flow_B_repaired
    data['nonexact_excluded_screen_eligible']=data.flow_B_repaired & data.event_exclude_nonexact_sensitivity_keep
    write_parquet('data/interim/stage1b_sessions.parquet',data)
    flow=[flow_row(data,data.flow_A_strict,'A_original_strict_clock_resolved_deduplicated','strict_reference_segments'),
          flow_row(data,data.flow_B_repaired,'B_conservative_repair_clock_resolved_deduplicated','reference_segments'),
          flow_row(data,data.flow_C_exclude_repaired,'C_exclude_all_repaired','reference_segments'),
          flow_row(data,data.nonexact_excluded_screen_eligible,'B_sensitivity_exclude_entire_nonexact_groups','reference_segments')]
    recovered=data.flow_B_repaired & ~data.flow_A_strict;lost=data.flow_A_strict & ~data.flow_B_repaired
    repair={key:int(data[key].fillna(0).sum()) for key in ['original_points','original_equal_timestamp_edges','same_second_collision_groups','same_second_affected_points','exact_duplicate_points_removed','collision_groups_hr_differs','collision_groups_gps_differs','median_collapsed_points_removed','optional_altitude_length_mismatch','optional_speed_length_mismatch']}
    repair.update(sessions_with_repeated_seconds=int(data.same_second_collision_groups.gt(0).sum()),sessions_with_original_decreases=int(data.original_decreasing_edges.gt(0).sum()),sessions_repaired=int(data.repair_performed.sum()),
                  recovered_sessions=int(recovered.sum()),recovered_runners=int(data.loc[recovered,'user_hash'].nunique()),recovered_reference_segments=int(data.loc[recovered,'reference_segments'].sum()),strict_sessions_lost_at_conservative_collision_cap=int(lost.sum()),
                  collision_fraction_quantiles_among_affected={str(q):float(data.loc[data.same_second_affected_fraction.gt(0),'same_second_affected_fraction'].quantile(q)) for q in [0,.25,.5,.75,.9,.95,1]})
    sensitivity=[]
    for cap in settings['repair']['sensitivity_collision_fraction_max']:
        mask=shared & data.repaired_clock_eligible & data.same_second_affected_fraction.le(cap)&data.session_quality_pass
        sensitivity.append({'collision_fraction_max':cap,**flow_row(data,mask,'collision_cap_sensitivity','reference_segments')})
    variants=[];histories=[]
    matrix=np.stack(data.segment_counts);candidates=np.stack(data.segment_candidates);paired=np.stack(data.segment_paired_windows);grade=np.stack(data.segment_grade_coverage_windows)
    history=np.stack(data.history_counts)
    for population,mask in [('B_conservative_repair',data.flow_B_repaired),('C_exclude_all_repaired',data.flow_C_exclude_repaired)]:
        for i,spec in enumerate(manifest['variant_schema']):
            good=mask & (matrix[:,i]>0)
            variants.append({'population':population,**spec,'sessions':int(good.sum()),'runners':int(data.loc[good,'user_hash'].nunique()),'segments':int(matrix[mask,i].sum()),'candidate_windows':int(candidates[mask,i].sum()),'paired_coverage_windows':int(paired[mask,i].sum()),'grade_coverage_windows':int(grade[mask,i].sum())})
        for i,spec in enumerate(manifest['history_schema']):
            good=mask & (history[:,i]>0)
            histories.append({'population':population,**spec,'sessions':int(good.sum()),'runners':int(data.loc[good,'user_hash'].nunique()),'segments':int(history[mask,i].sum())})
    for path,rows in [('stage1b_sample_flow',flow),('stage1b_collision_sensitivity',sensitivity),('stage1b_segment_comparison',variants),('stage1b_workload_history_segments',histories),('stage1b_event_adjudication',aggregate_groups(groups)),('stage1b_legacy_880_adjudication',aggregate_groups(legacy_groups))]:
        write_text('outputs/audit/'+path+'.csv',pd.DataFrame(rows).to_csv(index=False))
    summary={'status':'REPAIR_EVENT_AND_SEGMENT_SELECTION_COMPLETE','raw_running_sessions':len(data),'canonical_clock_eligible_sessions':int(data.clock_eligible.sum()),'flow':flow,'repair':repair,
             'same_runner_metadata_start_groups':len(groups),'event_classification':aggregate_groups(groups),'legacy_original_strict_duplicate_groups':len(legacy_groups),'legacy_group_classification':aggregate_groups(legacy_groups),
             'original_strict_screen_before_clock_and_dedup':int(data.old_strict_screen_eligible.sum()),'original_lag0_stable_sessions':int((data.old_strict_screen_eligible & data.old_lag0_stable_motion_segments.gt(0)).sum()),
             'segment_lag_reference_status':'60s is prespecified diagnostic reference, not chosen/frozen primary lag','joint_grade_status':'Diagnostic only: altitude units/measurement not independently validated',
             'event_scope':'All recorded running sessions with identical runner and metadata start. Near-start noncoincident events have not been exhaustively adjudicated.',
             'nonexact_priority':'Full canonical clock eligibility, endpoint coherence, minimum valid HR/GPS coverage, immutable source ordinal; no temperature or HR response',
             'concurrent_distinguishable_rule':'Geometrically distant concurrent records retain one best-coherence/completeness representative in main; whole group excluded in sensitivity; distinctness is not proof that both events occurred',
             'unresolved_groups_excluded':True,'no_observed_exposure_outcome_association':True,'provenance':{'signal_manifest_sha256':sha256(PROJECT/'data/interim/stage1b_signals/manifest.json'),'clock_file_sha256':sha256(PROJECT/'data/interim/stage1b_clock_sessions.parquet'),'settings_sha256':sha256(PROJECT/'config/stage1b.yaml'),'sample_code_sha256':sha256(PROJECT/'src/python/stage1b_sample.py'),'legacy_hr_sha256':sha256(PROJECT/'data/interim/hr_session_audit.parquet')}}
    write_json('outputs/audit/stage1b_sample_summary.json',summary)
    write_text('docs/EVENT_AND_SEGMENT_AUDIT.md','# Event adjudication and segment selection\n\n'+json.dumps(summary,indent=2)+'\n\nAll 48 segment variants and 36 workload-history variants are diagnostic comparisons. No alternative is selected merely because it retains more sessions. The original strict no-lag stable-motion count is retained separately; it is not the same outcome-alignment definition as the 60-second lag reference. Collision thresholds were fixed before this scan. Exact duplicates are established from all original numeric sensor arrays, not scalar summaries. Full clock reconstruction is checked before any event contributes.\n')
    print(json.dumps({'completed':'stage1b_sample','flow':flow,'repair_recovered_sessions':int(recovered.sum()),'legacy_groups':len(legacy_groups)}),flush=True)

if __name__=='__main__':main()
