* The time-of-day approach: change in the share of runs that start in each part of the day, converted into degrees.
*
*   shares    share of runs that start in each part of the day (night 22:00-05:59, morning 06:00-09:59, midday 10:00-13:59,
*             afternoon 14:00-17:59, evening 18:00-21:59), regressed on the bins of the daily maximum
*   values    mean distance between the daily maximum and the temperature of the run over the runs of each part on days of 30 C
*             or more
*   degrees   each run gets the value of its part of the day; the coefficient of the top bin equals the sum over the parts of
*             the change in the share times the value. The same with the clock hour of the start (hours with fewer than 30 runs
*             on days of 30 C or more form one group).
*   days      probability that a runner-day has a run that starts in each part of the day
* Samples: all runs and the runs with a seasonal routine. Intervals also from a bootstrap of runners that estimates the values
* again in every draw.

global HEAT_PARTS "night morning midday afternoon evening"
capture program drop heat_part
program define heat_part
    args hour new
    quietly generate str9 `new' = cond(inrange(`hour', 6, 9), "morning", cond(inrange(`hour', 10, 13), "midday", ///
        cond(inrange(`hour', 14, 17), "afternoon", cond(inrange(`hour', 18, 21), "evening", "night"))))
end

* ---------------------------------------------------------------- 1. runs
use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate ///
    keepusing(gap_c t_obs avoided_season)
quietly keep if modelled & gap_c < . & day_max_c < .
quietly generate byte all = 1
quietly generate byte season = avoided_season < .
quietly generate byte mild = day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI
heat_part start_hour part
foreach p of global HEAT_PARTS {
    quietly generate double share_`p' = 100*(part == "`p'")
}
sort runner day start_minutes_local session_id

capture mata: mata drop tod_boot()
mata:
// parts, groups: indicators of the parts of the day and of the groups of clock hours; other: outcomes that need no value
void tod_boot(string scalar parts, string scalar groups, string scalar other, string scalar bins, string scalar z,
              string scalar sample, real scalar draws, string scalar id)
{
    struct he_grp scalar A
    real matrix Y, W, C, H, I, V, B, D
    real colvector gap, hot, m, o, q
    real scalar r, i, top, k, np, ng, no, n
    string rowvector names
    np = cols(tokens(parts)); ng = cols(tokens(groups)); no = cols(tokens(other))
    top = selectindex(tokens(bins) :== "D30plus")
    he_design(parts + " " + groups + " " + other, bins, z, sample, "runner_ym", Y, W)
    A = he_group(st_data(., "runner", sample))
    if (!A.sorted) _error(3498, "data must be sorted by runner")
    C = he_cross(W, Y, A); k = cols(W); n = rows(W)
    // sums over the hot runs of each runner: gap and number of runs by part and by group of hours
    I = st_data(., tokens(parts + " " + groups), sample) :> 0
    gap = st_data(., "gap_c", sample); hot = st_data(., "D30plus", sample)
    V = panelsum(I:*(gap:*hot), A.P); D = panelsum(I:*hot, A.P)
    B = J(draws, 2 + no, .)
    for (r = 1; r <= draws; r++) {
        m = he_draw(A.G)
        o = he_solve(C, m, k, H)[top,]'
        q = (V'*m):/(D'*m)
        i = sum((V'*m)[|1 \ np|])/sum((D'*m)[|1 \ np|])
        q = editmissing(q, i)                                   // a group without hot runs in this draw
        B[r, 1] = quadcross(o[|1 \ np|], q[|1 \ np|])/100       // the indicators of the parts are in percent
        B[r, 2] = quadcross(o[|np + 1 \ np + ng|], q[|np + 1 \ np + ng|])
        if (no) B[r, 3] = o[np + ng + 1]
    }
    names = ("degrees_parts", "degrees_hours")
    if (no) {
        names = names, "avoided_season", "avoided_minus_degrees_parts", "avoided_minus_degrees_hours"
        B = B, B[,3] - B[,1], B[,3] - B[,2]
    }
    for (i = 1; i <= cols(B); i++) {
        he_add(id + "/" + names[i] + "/bootstrap_percentile", (mean(B[,i]), sqrt(variance(B[,i])),
            th_quantile(B[,i], (0.025, 0.975))[1], th_quantile(B[,i], (0.025, 0.975))[2], ., n, A.G))
    }
}
end

foreach s in all season {
    local raw timeofday/`s'/raw
    quietly count if `s'
    local n = r(N)
    heat_mean `raw'/gap_c/mean_hot if `s' & D30plus, num(gap_c)
    heat_mean `raw'/gap_c/mean_ref if `s' & mild, num(gap_c)
    heat_mean `raw'/t_obs/mean_hot if `s' & D30plus, num(t_obs)
    foreach k in runs hot_runs {
        local cond = cond("`k'" == "runs", "`s'", "`s' & D30plus")
        quietly count if `cond'
        local n = r(N)
        quietly levelsof runner if `cond', local(ids)
        local g : word count `ids'
        heat_add `raw'/`k'/count, est(`n') n(`n') runners(`g')
    }
    * values of the parts and of the clock hours
    quietly generate double z_part = .
    quietly generate double z_hour = .
    foreach p of global HEAT_PARTS {
        heat_mean `raw'/share_`p'/mean_ref if `s' & mild, num(share_`p')
        heat_mean `raw'/share_`p'/mean_hot if `s' & D30plus, num(share_`p')
        heat_mean `raw'/tau_`p'/mean_gap_hot if `s' & D30plus & part == "`p'", num(gap_c)
        quietly summarize gap_c if `s' & D30plus & part == "`p'", meanonly
        scalar tau_`p' = r(mean)
        quietly replace z_part = r(mean) if part == "`p'"
    }
    quietly generate byte group = 24
    forvalues h = 0/23 {
        quietly count if `s' & D30plus & start_hour == `h'
        if r(N) >= 30 quietly replace group = `h' if start_hour == `h'
        if r(N) > 0 heat_mean `raw'/tau_hour_`h'/mean_gap_hot if `s' & D30plus & start_hour == `h', num(gap_c)
        quietly generate byte hour_`h' = 100*(start_hour == `h')
        heat_mean `raw'/share_hour_`h'/mean_ref if `s' & mild, num(hour_`h')
        heat_mean `raw'/share_hour_`h'/mean_hot if `s' & D30plus, num(hour_`h')
    }
    local groups ""
    quietly levelsof group if `s', local(codes)
    foreach h of local codes {
        quietly summarize gap_c if `s' & D30plus & group == `h', meanonly
        quietly replace z_hour = r(mean) if group == `h'
        quietly generate byte group_`h' = group == `h'
        local groups `groups' group_`h'
    }
    * regressions
    local shares ""
    foreach p of global HEAT_PARTS {
        local shares `shares' share_`p'
    }
    foreach f in runner_ym c4 {
        local id timeofday/`s'/`f'
        local y `shares' z_part z_hour gap_c
        if "`s'" == "season" local y `y' avoided_season
        heat_fit `y' if `s', x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`f'})
        foreach b of global HEAT_BINS {
            foreach v of local y {
                local name = cond("`v'" == "z_part", "degrees_parts", cond("`v'" == "z_hour", "degrees_hours", "`v'"))
                heat_lc `id'/`name'/`b', terms("`v':`b' 1")
            }
        }
        foreach p of global HEAT_PARTS {
            heat_coef share_`p':D30plus
            heat_add `id'/contribution_`p'/D30plus, est(r(b)/100*tau_`p') n(r(N)) runners(r(runners))
        }
    }
    local hours ""
    forvalues h = 0/23 {
        local hours `hours' hour_`h'
    }
    heat_fit `hours' if `s', x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym)
    forvalues h = 0/23 {
        heat_lc timeofday/`s'/runner_ym/share_hour_`h'/D30plus, terms("hour_`h':D30plus 1")
    }
    set seed 20261222
    local other = cond("`s'" == "season", "avoided_season", "")
    mata: tod_boot("`shares'", "`groups'", "`other'", "$HEAT_BINS", "$HEAT_Z4", "`s'", 199, "timeofday/`s'/runner_ym")
    drop z_part z_hour group group_* hour_*
}

* ---------------------------------------------------------------- 2. runner-days
use runner day start_hour using "$HEAT_WORK/runs.dta", clear
heat_part start_hour part
foreach p of global HEAT_PARTS {
    quietly generate byte p_`p' = 100*(part == "`p'")
}
collapse (max) p_*, by(runner day)
tempfile parts
quietly save `parts'
use "$HEAT_WORK/days.dta", clear
quietly keep if modelled
quietly merge 1:1 runner day using `parts', keep(master match) nogenerate
quietly generate double p_run = 100*run
local y p_run
foreach p of global HEAT_PARTS {
    quietly replace p_`p' = 0 if p_`p' >= .
    local y `y' p_`p'
}
quietly count
local n = r(N)
quietly levelsof runner, local(ids)
local g : word count `ids'
heat_add timeofday/runner_days/raw/runner_days/count, est(`n') n(`n') runners(`g')
foreach v of local y {
    heat_mean timeofday/runner_days/raw/`v'/rate_ref_pct if day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI, num(`v')
    heat_mean timeofday/runner_days/raw/`v'/rate_hot_pct if D30plus, num(`v')
}
foreach f in runner_ym c4 {
    heat_fit `y', x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`f'}) id(timeofday/runner_days/`f') post(D30plus)
}
heat_save time_of_day
