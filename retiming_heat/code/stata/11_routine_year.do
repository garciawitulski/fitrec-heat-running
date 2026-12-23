* The routine counterfactual with the runs of the previous 365 days: heterogeneity, checks on measurement and composition,
* adjacent days, and response of the timing to the relief on offer. Column (4) of the ladder: runner effects.

use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
quietly keep if modelled
sort runner day start_minutes_local session_id
quietly generate byte habit = avoided_main < . & gap_c < .
local outcomes avoided_main gap_c start_before_09 start_after_19
local c4 z($HEAT_Z4) fe(runner)

* ---------------------------------------------------------------- 1. weekends and flexibility of the routine
heat_fit avoided_main if habit, x($HEAT_BINS) `c4' id(model365/habit/c4) post(D30plus)
* flexible = standard deviation of the start time on days of 10 to 25 C above the median runner (at least ten such runs)
quietly {
    bysort runner: egen n_mild = total(day_max_c >= 10 & day_max_c < 25)
    by runner: egen double sd_start = sd(cond(day_max_c >= 10 & day_max_c < 25, start_minutes_local, .))
    replace sd_start = . if n_mild < 10
    by runner: egen byte in_habit = max(habit)
    egen byte one = tag(runner)
    summarize sd_start if one & in_habit, detail
    generate byte flexible = sd_start > r(p50) if sd_start < .
}
sort runner day start_minutes_local session_id
foreach g in weekend flexible {
    local cross ""
    foreach b of global HEAT_BINS {
        quietly generate byte `b'_g = `b'*`g'
        local cross `cross' `b'_g
    }
    if "`g'" == "weekend" {
        local id model365/habit/c4_weekend_interaction
        local names weekday weekend
    }
    else {
        local id model365/habit_flex/c4_flexibility_interaction
        local names rigid flexible
    }
    local no : word 1 of `names'
    local yes : word 2 of `names'
    heat_fit `outcomes' if habit & `g' < ., x($HEAT_BINS `cross') `c4'
    foreach y of local outcomes {
        heat_lc `id'/`y'/top_`no', terms("`y':D30plus 1")
        heat_lc `id'/`y'/top_`yes', terms("`y':D30plus 1 `y':D30plus_g 1")
        heat_lc `id'/`y'/top_`yes'_minus_`no', terms("`y':D30plus_g 1")
    }
    drop `cross'
}

* ---------------------------------------------------------------- 2. measurement: interpolated hours, apparent temperature, daylight
quietly generate byte ok = 0
foreach k in grid lin at day {
    local a avoided_`k'
    local r relief_`k'
    if "`k'" == "grid" local r relief_available_grid
    if inlist("`k'", "grid", "day") local a avoided_main
    quietly replace ok = habit & `a' < . & `r' < .
    heat_fit `a' `r' if ok, x($HEAT_BINS) `c4'
    if inlist("`k'", "lin", "at") heat_lc check365/habit/c4/`a'/D30plus, terms("`a':D30plus 1")
    heat_lc check365/habit/c4/`r'/D30plus, terms("`r':D30plus 1")
    heat_ratio check365/habit/c4/incremental_take_up_`k'/D30plus, num(`a':D30plus) den(`r':D30plus)
    heat_mean check365/habit_hot/raw/share_taken_`k'/levels_on_hot_runs if ok & D30plus, num(`a') den(`r')
}
heat_fit unused_day if habit, x($HEAT_BINS) `c4' id(check365/habit/c4) post(D30plus)

* ---------------------------------------------------------------- 3. composition of the sample
preserve
quietly keep if habit & D30plus & country != ""
contract country, freq(hot)
gsort -hot country
local first3 ""
forvalues i = 1/3 {
    local c`i' = country[`i']
}
restore
forvalues i = 1/3 {
    local name = subinstr("`c`i''", " ", "_", .)
    heat_fit avoided_main if habit & country != "`c`i''", x($HEAT_BINS) `c4' id(check365/without_`name'/c4) post(D30plus)
}
quietly {
    bysort runner: egen long n_habit = total(habit)
    by runner: egen long n_hot = total(habit*D30plus)
    generate double weight = 1/n_habit if habit
    egen byte first = tag(runner)
    gsort -first -n_hot runner
    generate byte most = _n <= 10
    bysort runner: egen byte top10 = max(most)
}
sort runner day start_minutes_local session_id
heat_fit avoided_main if habit [aweight = weight], x($HEAT_BINS) `c4' id(check365/equal_runner_weights/c4) post(D30plus)
heat_fit avoided_main if habit & at_usual_cell == 1, x($HEAT_BINS) `c4' id(check365/usual_cell_only/c4) post(D30plus)
heat_fit avoided_main if habit & first_of_day == 1, x($HEAT_BINS) `c4' id(check365/first_run_of_day_only/c4) post(D30plus)
heat_fit avoided_main if habit & !top10, x($HEAT_BINS) `c4' id(check365/without_10_runners_with_most_hot_runs/c4) post(D30plus)
quietly {
    generate byte rain_01_1 = a3_precip_mm >= 0.1 & a3_precip_mm < 1
    generate byte rain_1_5  = a3_precip_mm >= 1 & a3_precip_mm < 5
    generate byte rain_5_10 = a3_precip_mm >= 5 & a3_precip_mm < 10
    generate byte rain_10   = a3_precip_mm >= 10
}
heat_fit avoided_main if habit, x($HEAT_BINS) z($HEAT_SEASON $HEAT_DOW $HEAT_YEARS rain_01_1 rain_1_5 rain_5_10 rain_10) ///
    fe(runner) id(check365/habit/c4_precipitation_bins) post(D30plus)

* ---------------------------------------------------------------- 4. response to the relief on offer (duration of the routine runs)
quietly {
    generate double spread      = t_max_fd - t_min_fd
    generate double avoided_fd  = t_hab_fd - t_obs_fd
    generate double off_slot    = 1 - at_slot
    generate double left_window = start_minutes_local < q10 | start_minutes_local > q90 if q10 < .
    generate double dev_min     = abs(start_minutes_local - med)
    generate double int_25 = (day_max_c - 25)*D25_30
    generate double int_30 = (day_max_c - 30)*D30plus
    foreach v in spread t_hab_fd {
        generate double `v'_25 = `v'*D25_30
        generate double `v'_30 = `v'*D30plus
    }
}
local y avoided_fd hab_rank left_window off_slot dev_min
heat_fit `y' if habit & !missing(t_max_grid, t_min_grid, spread, t_hab_fd, avoided_fd, hab_rank, dev_min), ///
    x($HEAT_BINS spread spread_25 spread_30 int_25 int_30) z($HEAT_Z4 t_hab_fd t_hab_fd_25 t_hab_fd_30) fe(runner)
foreach v of local y {
    heat_lc takeup365/`v'/slope_30plus, terms("`v':spread 1 `v':spread_30 1")
}

* ---------------------------------------------------------------- 5. the days before and after, runs at the usual cell
preserve
use runner day tmax_lag1 tmax_lead1 using "$HEAT_WORK/days.dta", clear
tempfile near
quietly save `near'
restore
quietly keep if at_usual_cell == 1
quietly merge m:1 runner day using `near', keep(match) nogenerate
quietly keep if !missing(tmax_lag1, tmax_lead1)
sort runner day start_minutes_local session_id
quietly {
    * start times in percentage points in this section, as shares in section 1
    replace start_before_09 = 100*start_before_09
    replace start_after_19  = 100*start_after_19
    generate byte hot_prev  = tmax_lag1 >= 30
    generate byte warm_prev = tmax_lag1 >= 25 & tmax_lag1 < 30
    generate byte hot_next  = tmax_lead1 >= 30
    generate byte warm_next = tmax_lead1 >= 25 & tmax_lead1 < 30
    generate byte top_first = D30plus*(1 - hot_prev)
    generate byte top_later = D30plus*hot_prev
}
local near hot_prev warm_prev hot_next warm_next
local cooler : subinstr global HEAT_BINS "D30plus" ""
* each outcome on its own rows: the heat avoided exists only for the runs with a routine
foreach y of local outcomes {
    heat_fit `y', x($HEAT_BINS) `c4'
    heat_lc adjacent/same_day_only/`y'/top_same_day, terms("`y':D30plus 1")
    heat_fit `y', x($HEAT_BINS `near') `c4' id(adjacent/adjacent) post(D30plus `near')
    heat_fit `y', x($HEAT_BINS `near') `c4' id(adjacent/adjacent_twoway_countryweek) post(D30plus hot_prev hot_next) ///
        cluster(runner country_week)
    heat_fit `y', x(`cooler' top_first top_later) `c4'
    heat_lc adjacent/spell/`y'/top_first_day, terms("`y':top_first 1")
    heat_lc adjacent/spell/`y'/top_later_day, terms("`y':top_later 1")
    heat_lc adjacent/spell/`y'/later_minus_first, terms("`y':top_later 1 `y':top_first -1")
}
heat_save routine_year
