* The routine counterfactual under the seasonal definition: Tables 3 and 4 and their appendix versions.
* Central specification: bins of the daily maximum, controls of column (4) and runner x year-month effects.

use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
quietly keep if modelled
quietly generate byte season = avoided_season < .
sort runner day start_minutes_local session_id

* ---------------------------------------------------------------- 1. ladder, fixed effects and two-way clusters
local a avoided_season if season, x($HEAT_BINS) post($HEAT_BINS)
heat_fit `a' id(central/season/c1)
heat_fit `a' id(central/season/c2) z($HEAT_Z2)
heat_fit `a' id(central/season/c3) z($HEAT_Z2) fe(runner)
heat_fit `a' id(central/season/c4) z($HEAT_Z4) fe(runner)
local a avoided_season if season, x($HEAT_BINS) z($HEAT_Z4) post(D30plus)
foreach s in runner_month country_ym country_week runner_ym_country_week {
    heat_fit `a' fe(${FE_`s'}) id(central/season/`s')
}
heat_fit `a' fe(runner_ym) id(central/season/runner_ym_twoway_countryweek) cluster(runner country_week)
heat_fit `a' fe(runner_ym) id(central/season/runner_ym_twoway_date) cluster(runner day)

* ---------------------------------------------------------------- 2. the parts of the gap, by bin
local parts gap_c gap_hab_season avoided_season relief_season relief_own_season obs_minus_min
heat_fit `parts' if season, x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym) id(central/season/runner_ym) post($HEAT_BINS)
heat_ratio central/season/runner_ym/avoided_over_relief/D30plus, num(avoided_season:D30plus) den(relief_season:D30plus)
heat_ratio central/season/runner_ym/avoided_over_gap/D30plus, num(avoided_season:D30plus) den(gap_c:D30plus)
foreach y of local parts {
    heat_mean central/season/raw/`y'/mean_ref if season & day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI, num(`y')
    heat_mean central/season_hot/raw/`y'/mean if season & D30plus, num(`y')
}
foreach v in t_obs t_hab_season t_min_grid {
    heat_mean central/season_hot/raw/`v'/mean if season & D30plus, num(`v')
}
heat_mean central/season_hot/raw/ratio_of_means_grid/ratio if season & D30plus, num(avoided_season) den(relief_season)

* ---------------------------------------------------------------- 3. other definitions of the routine
foreach v in main ref1520 noday allhist modal {
    heat_fit avoided_`v', x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym) id(central/own_`v'/runner_ym) post(D30plus)
    heat_fit avoided_season if avoided_`v' < ., x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym) id(central/common_`v'/runner_ym) post(D30plus)
}

* ---------------------------------------------------------------- 4. part of the gap that comes from the hour of the start
* The gap is regressed on the bins and on indicators of the start hour (17:00 left out). The start hours of every run are then
* valued at the estimated effects and the value is regressed on the bins: first with hour effects common to all days,
* then with effects of their own on days of 30 C or more for the hours with at least 30 runs on those days.
local hours ""
local hot ""
forvalues h = 0/23 {
    if `h' == 17 continue
    quietly count if season & start_hour == `h'
    if r(N) == 0 continue
    quietly generate byte hour_`h' = start_hour == `h'
    local hours `hours' hour_`h'
    quietly count if season & start_hour == `h' & D30plus
    if r(N) < 30 continue
    quietly generate byte hot_`h' = hour_`h'*D30plus
    local hot `hot' hot_`h'
}
quietly generate double z_pool = 0
quietly generate double z_hot  = 0
heat_fit gap_c if season, x($HEAT_BINS `hours') z($HEAT_Z4) fe(runner_ym)
foreach h of local hours {
    heat_coef gap_c:`h'
    quietly replace z_pool = z_pool + r(b)*`h'
}
heat_fit gap_c if season, x($HEAT_BINS `hours' `hot') z($HEAT_Z4) fe(runner_ym)
foreach h of local hours {
    heat_coef gap_c:`h'
    quietly replace z_hot = z_hot + r(b)*`h'
}
foreach h of local hot {
    local hour = subinstr("`h'", "hot", "hour", 1)
    heat_coef gap_c:`h'
    quietly replace z_hot = z_hot + r(b)*`hour'
}
heat_fit z_pool z_hot if season, x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym)
local d central/season/runner_ym/gap_due_to_start_hour
heat_lc `d'/common_hour_effects_valued, terms("z_pool:D30plus 1")

* The effects of the hours on hot days rest on few runs, so the interval of the second version comes from resampling runners
* and estimating its two steps again in every draw.
set seed 20261209
quietly generate byte touse = season
sort runner day start_minutes_local session_id
capture mata: mata drop routine_boot()
mata:
void routine_boot(string scalar bins, string scalar hours, string scalar hot, string scalar z, real scalar draws, string scalar id)
{
    struct he_grp scalar A
    real matrix Y, W, V, C, H, E, B
    real colvector m, b, value
    real scalar r, p, q, k, h, top
    string rowvector hr, ho
    hr = tokens(hours); ho = tokens(hot)
    p = cols(tokens(bins)); q = cols(hr); top = selectindex(tokens(bins) :== "D30plus")
    // cross-products of the two regressions: gap on bins, hours, hot-day hours and controls; each hour on bins and controls
    he_design("gap_c", bins + " " + hours + " " + hot, z, "touse", "runner_ym", Y, W)
    A = he_group(st_data(., "runner", "touse"))
    C = he_cross(W, Y, A); k = cols(W)
    he_design(hours, bins, z, "touse", "runner_ym", E, V)
    B = he_cross(V, E, A)
    value = J(draws + 1, 1, .)
    for (r = 0; r <= draws; r++) {
        m = (r ? he_draw(A.G) : J(A.G, 1, 1))
        b = he_solve(C, m, k, H)
        for (h = 1; h <= cols(ho); h++) {
            top = selectindex(hr :== subinstr(ho[h], "hot", "hour", 1))
            b[p + top] = b[p + top] + b[p + q + h]
        }
        top = selectindex(tokens(bins) :== "D30plus")
        value[r + 1] = he_solve(B, m, cols(V), H)[top,]*b[|p + 1 \ p + q|]
    }
    b = th_quantile(value[|2 \ draws + 1|], (0.025, 0.975))'
    he_add(id, (value[1], sqrt(variance(value[|2 \ draws + 1|])), b', ., rows(Y), A.G, sum(st_data(., "D30plus", "touse"))))
}
routine_boot("$HEAT_BINS", "`hours'", "`hot'", "$HEAT_Z4", 199, "`d'/hot_day_hour_effects_bootstrap")
end
heat_lc `d'/hot_day_hour_effects_valued, terms("z_hot:D30plus 1")
heat_save routine

* ---------------------------------------------------------------- 5. raw means by bin of the daily maximum
quietly generate byte cooler = avoided_season >= 1 if season
quietly generate byte warmer = avoided_season <= -1 if season
foreach b in lt0 0_5 5_10 10_15 15_20 20_25 25_30 30plus {
    foreach v in t_obs t_hab_season t_min_grid avoided_season relief_season {
        heat_mean bins/`b'/mean_`v' if season & D`b' & relief_season < ., num(`v')
    }
    heat_mean bins/`b'/share_of_feasible_relief_taken if season & D`b' & relief_season < ., num(avoided_season) den(relief_season)
    heat_mean bins/`b'/share_runs_avoided_ge_1C if season & D`b' & relief_season < ., num(cooler)
    heat_mean bins/`b'/share_runs_avoided_le_minus1C if season & D`b' & relief_season < ., num(warmer)
}
heat_save routine_bins
