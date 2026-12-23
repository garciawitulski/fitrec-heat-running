* Three separate checks on the seasonal routine:
*   1. climate: heat avoided by the climate of the runner (mean daily maximum of the runner's warmest month);
*   2. balance: characteristics of the routine, fixed before the day of the run, regressed on the bins of the daily maximum;
*   3. placebo: runs of mild days, with their own start and routine, on the hourly profile of the runner's hot days.

* ---------------------------------------------------------------- 1. climate
use runner day day_max_c using "$HEAT_WORK/days.dta", clear
quietly keep if day_max_c < .
quietly generate byte month = month(day)
quietly generate byte hot = day_max_c >= 30
preserve
collapse (mean) hot_share = hot, by(runner)
tempfile share climate
quietly save `share'
restore
collapse (mean) tmax = day_max_c (count) days = day_max_c, by(runner month)
quietly keep if days >= 10
collapse (max) wmm = tmax, by(runner)
quietly merge 1:1 runner using `share', keep(match) nogenerate
quietly save `climate'

use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
quietly keep if modelled & avoided_season < .
quietly merge m:1 runner using `climate', keep(master match) nogenerate
sort runner day start_minutes_local session_id
quietly {
    bysort runner: egen byte runs_hot = max(D30plus)
    egen byte one = tag(runner)
}
quietly summarize wmm if one & runs_hot, detail
scalar cut = r(p50)
heat_add climate/climate/support/wmm_cut/median_wmm_hot_runners, est(cut) n(r(N))
quietly generate byte sel = one & runs_hot & wmm < .
mata: st_matrix("quart", th_quantile(st_data(., "wmm", "sel"), (0.25, 0.75)))
quietly generate byte warm = wmm >= cut if wmm < .
quietly generate double centred = wmm - 30
quietly bysort runner_ym: egen double mean_hot = mean(cond(wmm < ., D30plus, .))
quietly generate byte hot_var = D30plus & abs(D30plus - mean_hot) > 1e-8 & wmm < .
sort runner day start_minutes_local session_id
local id climate/climate/support
forvalues g = 0/1 {
    foreach k in runs hot_runs hot_runs_var {
        local if = cond("`k'" == "runs", "warm == `g'", cond("`k'" == "hot_runs", "warm == `g' & D30plus", "warm == `g' & hot_var"))
        quietly count if `if'
        local n = r(N)
        quietly egen byte who = tag(runner) if `if'
        quietly count if who == 1
        heat_add `id'/warm_`g'/`k', est(`n') runners(r(N))
        drop who
    }
    quietly summarize wmm if one & runs_hot & warm == `g', meanonly
    heat_add `id'/warm_`g'/wmm_mean_hot_runners, est(r(mean))
    quietly summarize hot_share if one & runs_hot & warm == `g', meanonly
    heat_add `id'/warm_`g'/hot_share_mean_hot_runners, est(r(mean))
    quietly summarize day_max_c if D30plus & warm == `g', meanonly
    heat_add `id'/warm_`g'/day_max_mean_hot_runs, est(r(mean))
}
local y avoided_season relief_season
foreach v in warm centred {
    quietly generate double top_25 = D25_30*`v'
    quietly generate double top_30 = D30plus*`v'
    foreach s in runner_ym c4 {
        heat_fit `y' if warm < ., x($HEAT_BINS top_25 top_30) z($HEAT_Z4) fe(${FE_`s'})
        foreach o of local y {
            if "`v'" == "warm" {
                local id climate/climate_binary/`s'/`o'
                heat_lc `id'/hot_effect_cooler_climate, terms("`o':D30plus 1")
                heat_lc `id'/hot_effect_warmer_climate, terms("`o':D30plus 1 `o':top_30 1")
                heat_lc `id'/difference_warmer_minus_cooler, terms("`o':top_30 1")
            }
            else if "`s'" == "runner_ym" {
                local id climate/climate_continuous/`s'/`o'
                heat_lc `id'/slope_per_degree_wmm, terms("`o':top_30 1")
                heat_lc `id'/hot_effect_at_wmm_p25, terms("`o':D30plus 1 `o':top_30 `=quart[1,1] - 30'")
                heat_lc `id'/hot_effect_at_wmm_p75, terms("`o':D30plus 1 `o':top_30 `=quart[1,2] - 30'")
            }
        }
    }
    drop top_25 top_30
}
* countries of the hot runs that identify the effect, by climate
forvalues g = 0/1 {
    preserve
    quietly keep if warm == `g' & hot_var
    contract country, freq(runs)
    gsort -runs country
    display as text "countries of the hot runs, climate group `g'"
    list country runs in 1/`=min(3, _N)', noobs
    restore
}

* ---------------------------------------------------------------- 2. balance
local traits b_nref b_med b_spread b_early b_late b_dur b_tobs b_daymax b_age
foreach v of local traits {
    quietly summarize `v'
    heat_add balance/raw/`v'/mean_sd, est(r(mean)) se(r(sd)) n(r(N))
}
foreach s in runner_ym c4 {
    heat_fit `traits', x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`s'}) id(balance/`s') post(D25_30 D30plus)
}

* ---------------------------------------------------------------- 3. placebo
use session_id runner day cell_10km start_minutes_local duration_minutes day_max_c using "$HEAT_WORK/runs.dta", clear
quietly merge 1:1 session_id using "$HEAT_WORK/run_times.dta", assert(match) nogenerate
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) keepusing(t_obs avoided_season) nogenerate
quietly egen long place = group(runner cell_10km)
sort runner day start_minutes_local session_id
quietly generate long row = _n
preserve
keep session_id row
tempfile rows
quietly save `rows'
use "$HEAT_WORK/routine.dta", clear
quietly merge m:1 session_id using `rows', keep(match) nogenerate
sort row start_ref
quietly save "$HEAT_WORK/_routine_rows.dta", replace
restore
capture mata: mata drop placebo_runs()
mata:
// mean heat avoided of each mild run, with its own start, duration and routine, on up to five days of 30 C or more on which
// the same runner ran at the same grid cell (the nearest in date; the earlier day first in a tie; one run per hot day)
void placebo_runs(string scalar work, real scalar lo, real scalar hi)
{
    struct th_series scalar S
    real matrix X, R, P, H
    real colvector m, mild, hot, place, first, last, o, c, d, w, value, a, tt
    real scalar n, i, j, k, q
    X = st_data(., ("runner", "day", "place", "start_minutes_local", "duration_minutes", "day_max_c", "noon_utc", "base_utc",
                    "block", "t_obs", "avoided_season"))
    n = rows(X)
    S = th_build(th_hours(work + "/hourly_air.dta", "t", 72))
    stata("preserve")
    stata(`"quietly use "$HEAT_WORK/_routine_rows.dta", clear"')
    R = st_data(., ("row", "start_ref"))
    stata("restore")
    P = panelsetup(R, 1)
    first = last = J(n, 1, 0)
    for (i = 1; i <= rows(P); i++) {
        first[R[P[i,1], 1]] = P[i,1]; last[R[P[i,1], 1]] = P[i,2]
    }
    mild = (X[,6] :>= lo) :& (X[,6] :< hi)
    // first run of each runner, cell and hot day, sorted by place and day
    hot = selectindex(X[,6] :>= 30 :& X[,6] :< .)
    o = order((X[hot, (3, 2)], hot), (1, 2, 3))
    hot = hot[o]
    c = selectindex(1 \ (rowsum(X[hot[|2 \ rows(hot)|], (3, 2)] :!= X[hot[|1 \ rows(hot) - 1|], (3, 2)]) :> 0))
    hot = hot[c]
    place = X[hot, 3]
    value = J(n, 1, .); w = J(n, 1, .)
    H = panelsetup(place, 1)
    a = J(max(X[,3]), 1, 0)
    for (i = 1; i <= rows(H); i++) a[place[H[i,1]]] = i
    for (j = 1; j <= n; j++) {
        if (!mild[j] | !first[j] | X[j,11] >= . | X[j,10] >= .) continue
        i = a[X[j,3]]
        if (!i) continue
        c = hot[|H[i,1] \ H[i,2]|]
        d = abs(X[c, 2] :- X[j, 2])
        o = order((d, X[c, 2]), (1, 2))
        tt = X[j,4] \ R[|first[j], 2 \ last[j], 2|]
        d = J(0, 1, .)
        for (k = 1; k <= min((5, rows(c))); k++) {
            q = c[o[k]]
            m = th_mean(S, X[q,9], X[q,7], X[q,8], tt, X[j,5])
            if (!missing(m)) d = d \ (mean(m[|2 \ rows(m)|]) - m[1])
        }
        if (rows(d)) {
            value[j] = mean(d); w[j] = rows(d)
        }
    }
    st_store(., st_addvar("double", ("placebo", "hot_days")), (value, w))
}
placebo_runs("$HEAT_WORK", $HEAT_LO, $HEAT_HI)

// means of the three groups and their differences, clustered by runner (factor of an OLS on group indicators, 1.96)
void placebo_means(real matrix D)
{
    real matrix U, V, L
    real colvector b, n, g, o
    real scalar i, G, se, e
    string colvector names
    o = order(D, 1); D = D[o,]
    U = J(rows(D), 3, 0); b = n = J(3, 1, .)
    for (i = 1; i <= 3; i++) {
        g = D[,2] :== i; n[i] = sum(g); b[i] = quadsum(D[,3]:*g)/n[i]
        U[,i] = g:*(D[,3] :- b[i])/n[i]
    }
    U = panelsum(U, panelsetup(D, 1)); G = rows(U)
    V = quadcross(U, U)*G/(G - 1)*(rows(D) - 1)/(rows(D) - 3)
    L = I(3) \ (-1, 1, 0) \ (0, -1, 1) \ (-1, 0, 1)
    names = ("mean_mild_own" \ "mean_mild_placebo" \ "mean_hot_actual" \ "profile_part_placebo_minus_mild_own" \
             "timing_part_hot_minus_placebo" \ "total_hot_minus_mild_own")
    for (i = 1; i <= 6; i++) {
        e = L[i,]*b; se = sqrt(L[i,]*V*L[i,]')
        he_add("placebo/" + names[i], (e, se, e - 1.96*se, e + 1.96*se, ., (i <= 3 ? n[i] : .), G))
    }
}
end
erase "$HEAT_WORK/_routine_rows.dta"
quietly {
    * runners and cells with at least one placebo run; mild runs with a placebo value and the hot runs
    bysort place: egen byte used = max(placebo < .)
    generate byte role = 1 if placebo < .
    replace role = 3 if used & day_max_c >= 30 & day_max_c < . & avoided_season < .
    keep if role < .
    expand 2 if role == 1, generate(copy)
    replace role = 2 if copy
    generate double value = cond(role == 2, placebo, avoided_season)
}
mata: placebo_means(st_data(., ("runner", "role", "value")))
quietly summarize hot_days if role == 1, meanonly
heat_add placebo/mean_hot_days_per_placebo_run, est(r(mean))
quietly {
    generate str12 days = cond(role == 1, "mild_own", cond(role == 2, "mild_placebo", "hot_actual"))
    generate double bin = 0.25*max(ceil((min(max(value, -6), 8) - 1e-8)/0.25) - 1, -24)
    generate byte cooler = value >= 1
    generate byte warmer = value <= -1
    bysort days: egen double mean = mean(value)
    by days: egen double share_cooler = mean(cooler)
    by days: egen double share_warmer = mean(warmer)
    generate byte n = 1
}
collapse (count) runs = n (first) mean share_cooler share_warmer, by(days bin)
capture mkdir "$HEAT_OUT/figure_data"
export delimited using "$HEAT_OUT/figure_data/placebo.csv", replace
heat_save climate_balance
