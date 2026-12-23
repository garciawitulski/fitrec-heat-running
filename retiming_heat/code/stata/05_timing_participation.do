* Response of timing, participation and weekly volume to the daily maximum: Table 2 and the tables of the appendix on time
* windows, participation, lags and other sports. Every model has the bins of the daily maximum and the controls of column
* (4); the five sets of fixed effects are those of Table 2.

* ---------------------------------------------------------------- runs
use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", keepusing(gap_c) assert(match) nogenerate
sort runner day start_minutes_local session_id
quietly keep if modelled
rename start_minutes_local start_minutes
rename gap_c gap
rename gps_speed_median_m_s speed
rename log_duration duration
rename log_distance distance
quietly generate double day_rank = 100*session_day_percentile
quietly replace start_before_09 = 100*start_before_09
quietly replace start_after_19  = 100*start_after_19
foreach s of global HEAT_FES {
    heat_fit start_minutes start_before_09 start_after_19 gap day_rank speed distance duration, x($HEAT_BINS) z($HEAT_Z4) ///
        fe(${FE_`s'}) id(runs/`s') post(D30plus) pct(distance duration)
}
heat_save timing_runs

* ---------------------------------------------------------------- runner-days
use "$HEAT_WORK/days.dta", clear
quietly keep if modelled
foreach s of global HEAT_FES {
    heat_fit same_day_run any_recorded_run w_before_09 w_09_12 w_12_17 w_17_19 w_19_after w_09_19 w_ends outdoor_cycling ///
        any_workout indoor_any, x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`s'}) id(days/`s') post(D30plus)
}

* distributed lags: bins of the daily maximum of days t-7 to t+3
rename same_day_run dlnm_run
local lags ""
foreach k in lead3 lead2 lead1 lag0 lag1 lag2 lag3 lag4 lag5 lag6 lag7 {
    heat_bins tmax_`k' `k'_D
    foreach b of global HEAT_BINS {
        local lags `lags' `k'_`b'
    }
}
local cumulative "dlnm_run:lag0_D30plus 1"
local later ""
forvalues k = 1/7 {
    local later "`later' dlnm_run:lag`k'_D30plus 1"
}
foreach s of global HEAT_FES {
    heat_fit dlnm_run, x(`lags') z($HEAT_Z4) fe(${FE_`s'})
    heat_lc lags/`s'/dlnm_run/day_0, terms("dlnm_run:lag0_D30plus 1")
    heat_lc lags/`s'/dlnm_run/days_1_to_7, terms("`later'")
    heat_lc lags/`s'/dlnm_run/cumulative_days_0_to_7, terms("`cumulative' `later'")
    heat_lc lags/`s'/dlnm_run/leads_1_to_3_sum, terms("dlnm_run:lead1_D30plus 1 dlnm_run:lead2_D30plus 1 dlnm_run:lead3_D30plus 1")
}
heat_save participation_days

* ---------------------------------------------------------------- runner-weeks: one more day in the top bin
use "$HEAT_WORK/weeks.dta", clear
quietly keep if modelled
local z $HEAT_SEASON a3_precip_mm $HEAT_YEARS
foreach s of global HEAT_FES {
    heat_fit weekly_minutes, x($HEAT_BINS) z(`z') fe(${FE_`s'}) id(weeks/`s') post(D30plus)
    heat_fit minutes_all minutes_run minutes_not_run minutes_cycle minutes_walk minutes_indoor minutes_other n_all, ///
        x($HEAT_BINS) z(`z') fe(${FE_`s'}) id(sports/`s') post(D30plus)
}
heat_save volume_weeks
