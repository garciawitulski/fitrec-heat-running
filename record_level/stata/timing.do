* Timing contrast: two fits on the same observations, using their joint runner scores.
mata:
void hr_timing_combine(string scalar terms)
{
    external hr_b1, hr_v1, hr_i1, hr_f1, hr_nm1, HR_INFL, HR_FACTOR, HR_NAMES
    hr_ix1=J(1,0,.); hr_ix2=J(1,0,.)
    hr_target=tokens(terms)
    for(hr_j=1;hr_j<=cols(hr_target);hr_j++) {
        hr_ix1=hr_ix1,selectindex(hr_nm1:==hr_target[hr_j])
        hr_ix2=hr_ix2,selectindex(HR_NAMES:==hr_target[hr_j])
    }
    hr_joint=sqrt(hr_f1*HR_FACTOR)*quadcross(hr_i1[,hr_ix1],HR_INFL[,hr_ix2])
    hr_v2=st_matrix("e(V)"); hr_b2=st_matrix("e(b)")
    st_matrix("__hr_tb",hr_b1[,hr_ix1]-hr_b2[,hr_ix2])
    st_matrix("__hr_tv",hr_v1[hr_ix1,hr_ix1]+hr_v2[hr_ix2,hr_ix2]-hr_joint-hr_joint')
}
end
capture program drop heat_timing
program define heat_timing, eclass
    syntax, y(varname) terms(string) touse(varname) id(string) [nuis(string) hours(string) fe spline keys(string)]
    local absorb ""
    if "`fe'"!="" local absorb "runner_id"
    heat_fit `y' `terms' `nuis' if `touse', fe(`absorb')
    mata: hr_b1=st_matrix("e(b)"); hr_v1=st_matrix("e(V)"); hr_i1=HR_INFL; hr_f1=HR_FACTOR; hr_nm1=HR_NAMES
    local count=e(N)
    local groups=e(N_clust)
    local outcome_mean=e(outcome_mean)
    heat_fit `y' `terms' `nuis' `hours' if `touse', fe(`absorb')
    mata: hr_timing_combine("`terms'")
    matrix colnames __hr_tb=`terms'
    matrix colnames __hr_tv=`terms'
    matrix rownames __hr_tv=`terms'
    ereturn post __hr_tb __hr_tv, obs(`count') dof(`=`groups'-1')
    ereturn scalar N_clust=`groups'
    ereturn scalar outcome_mean=`outcome_mean'
    if "`spline'"=="" {
        if "`keys'"=="" local keys "30plus 25_30"
        foreach k of local keys {
            heat_lc "`id'|bin_`k'" "D`k'"
        }
    }
    else {
        heat_rcs_value $HEAT_P50
        local a1=r(s1)
        local a2=r(s2)
        foreach q in P95 P90 {
            heat_rcs_value ${HEAT_`q'}
            heat_lc "`id'|spline_`q'" "(`=r(s1)-`a1'')*S1 + (`=r(s2)-`a2'')*S2"
        }
    }
end
