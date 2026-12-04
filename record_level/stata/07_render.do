* Render tables and export the figure contrasts from freshly fitted Stata models.
if `"$HEAT_OUT"'=="" global HEAT_OUT "$HEAT_RL_OUT/reproduced"
capture mkdir "$HEAT_OUT"
capture mkdir "$HEAT_OUT/estimates"
capture mkdir "$HEAT_OUT/aggregate"
global HEAT_AGG "$HEAT_OUT/aggregate"

clear
foreach part in sessions daily lags weekly selection {
    confirm file "$HEAT_RL_OUT/estimates_`part'.dta"
    append using "$HEAT_RL_OUT/estimates_`part'.dta"
}
* Normalize Stata's decimal labels (.5) to the catalogue's numeric labels (0.5).
generate double curve_temperature=real(substr(id,strpos(id,"|curve_ref_")+11,.)) if strpos(id,"|curve_ref_")
replace id=substr(id,1,strpos(id,"|curve_ref_")+10)+regexr(trim(string(curve_temperature,"%9.1f")),"[.]0$","") if !missing(curve_temperature)
drop curve_temperature
isid id
expand 2 if strpos(id,"clock/")==1 & strpos(id,"|share_of_clock_shift_followed")>0, generate(null_one)
replace id=id+"_vs_one" if null_one
drop null_one
export delimited using "$HEAT_OUT/estimates/raw_contrasts.csv", replace

use "$HEAT_RL_OUT/spline_sessions.dta", clear
append using "$HEAT_RL_OUT/spline_daily.dta"
isid model_id bin
format mean_S1-observations_at_least %21.0g
export delimited using "$HEAT_AGG/spline_bins.csv", replace
foreach f in descriptives lee_bounds {
    use "$HEAT_RL_OUT/`f'.dta", clear
    capture format value %21.0g
    export delimited using "$HEAT_AGG/`f'.csv", replace
}

quietly do "$HEAT_REPO/scripts/stata/tools.do"
mata:
void heat_from_fitted(string scalar repo, string scalar path)
{
    external HEAT_EST, HEAT_SCALE, HEAT_INFO, HEAT_EST_INFO, HEAT_EST_VAL
    string rowvector vn
    string matrix M,R,S
    real rowvector val,info
    real scalar i,j,h0
    transmorphic raw,means
    raw=asarray_create(); means=asarray_create()
    HEAT_SCALE=asarray_create(); HEAT_INFO=asarray_create(); HEAT_EST=asarray_create()
    M=heat_read(repo+"/data/aggregate/models.csv",vn)
    for(i=1;i<=rows(M);i++) asarray(HEAT_SCALE,M[i,heat_col(vn,"model_id")],M[i,heat_col(vn,"scale")])
    R=heat_read(path+"/estimates/raw_contrasts.csv",vn)
    for(i=1;i<=rows(R);i++) {
        id=R[i,heat_col(vn,"id")]
        model=substr(id,1,strpos(id,"|")-1)
        val=strtoreal(R[i,(heat_col(vn,"estimate"),heat_col(vn,"se"),heat_col(vn,"f_statistic"),heat_col(vn,"df1"),heat_col(vn,"df_r"),heat_col(vn,"outcome_mean"))])
        asarray(raw,id,val)
        asarray(HEAT_INFO,model,(0,val[5],val[5],val[6]))
    }
    S=heat_read(repo+"/scripts/spec/contrasts.csv",vn)
    HEAT_EST_INFO=J(rows(S),5,""); HEAT_EST_VAL=J(rows(S),14,.)
    for(i=1;i<=rows(S);i++) {
        id=S[i,heat_col(vn,"id")]; model=S[i,heat_col(vn,"model_id")]
        if(!asarray_contains(raw,id)) _error(3498,"Fresh Stata contrast missing: "+id)
        val=asarray(raw,id); info=asarray(HEAT_INFO,model)
        scale=asarray(HEAT_SCALE,model); type=S[i,heat_col(vn,"type")]
        if(type=="joint") r=(.,.,.,.,.,.,.,.,Ftail(val[4],val[5],val[3]),Ftail(val[4],val[5],val[3]),val[5],val[5],val[3],val[4])
        else {
            r=heat_summ(val[1],val[2],info,scale)
            h0=strtoreal(S[i,heat_col(vn,"null_value")])
            if(!missing(h0)) r[9..10]=J(1,2,2*ttail(info[2],abs((val[1]-h0)/val[2])))
        }
        asarray(HEAT_EST,id,r)
        HEAT_EST_INFO[i,.]=(id,model,S[i,heat_col(vn,"quantity")],type,scale)
        HEAT_EST_VAL[i,.]=r
    }
}
heat_from_fitted(st_global("HEAT_REPO"),st_global("HEAT_OUT"))
heat_contrasts_to_data()
end
format estimate-numerator_df %21.0g
save "$HEAT_OUT/estimates/contrasts.dta", replace
export delimited using "$HEAT_OUT/estimates/contrasts.csv", replace
foreach step in tables text_numbers checks {
    quietly do "$HEAT_REPO/scripts/stata/`step'.do"
}
if !$HEAT_CHECKS_OK exit 9
