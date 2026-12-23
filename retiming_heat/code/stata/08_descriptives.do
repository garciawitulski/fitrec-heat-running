* Sample sizes, raw means and the data of the descriptive figures (aggregates only).

capture mkdir "$HEAT_OUT/figure_data"

* number of rows and of runners that meet a condition
capture program drop desc_count
program define desc_count
    args rows runners condition
    quietly count if `condition'
    heat_add desc/`rows', est(r(N))
    tempvar one
    quietly egen byte `one' = tag(runner) if `condition'
    quietly count if `one' == 1
    heat_add desc/`runners', est(r(N))
end

* ---------------------------------------------------------------- runs
use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate ///
    keepusing(gap_c avoided_main n_ref_main avoided_season)
desc_count runs_all runners_all "1"
quietly keep if modelled
quietly generate byte mild = day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI
quietly generate byte hot = D30plus
desc_count runs_model runners_model "1"
desc_count runs_hot runners_hot "hot"
desc_count runs_mild runners_mild "mild"
desc_count runs_habit runners_habit "avoided_main < ."
desc_count runs_habit_hot runners_habit_hot "avoided_main < . & hot"
desc_count runs_season runners_season "avoided_season < ."
desc_count runs_season_hot runners_season_hot "avoided_season < . & hot"
quietly generate byte start_09_19 = 1 - start_before_09 - start_after_19
foreach g in mild hot {
    foreach v in start_before_09 start_09_19 start_after_19 {
        quietly summarize `v' if `g', meanonly
        heat_add desc/`v'_pct_`g', est(100*r(mean))
    }
    quietly summarize gap_c if `g', meanonly
    heat_add desc/gap_mean_`g', est(r(mean))
    quietly summarize day_max_c if `g', meanonly
    heat_add desc/day_max_mean_`g', est(r(mean))
    quietly summarize gps_speed_median_m_s if `g', meanonly
    heat_add desc/speed_mean_`g', est(r(mean))
    quietly summarize duration_minutes if `g', detail
    heat_add desc/duration_median_`g', est(r(p50))
}
quietly summarize at_usual_cell, meanonly
heat_add desc/share_at_usual_cell_pct, est(100*r(mean))

* Figure 1b: start hours of the runners with runs on both types of day; each runner has the same weight
preserve
quietly {
    keep if mild | hot
    bysort runner: egen byte with_mild = max(mild)
    by runner: egen byte with_hot = max(hot)
    keep if with_mild & with_hot
    bysort runner hot: generate double share = 1/_N
}
collapse (sum) share, by(hot start_hour)
fillin hot start_hour
quietly replace share = 0 if _fillin
quietly bysort hot: egen double total = total(share)
quietly replace share = 100*share/total
generate str4 days = cond(hot, "hot", "mild")
keep days start_hour share
order days start_hour share
export delimited using "$HEAT_OUT/figure_data/start_hours.csv", replace
restore

* Figure 1c: temperature during the runs by 2 C of the daily maximum (groups of at least 100 runs and 10 runners)
preserve
quietly keep if gap_c < .
quietly generate double t_run = day_max_c - gap_c
quietly generate double bin = 2*floor(day_max_c/2)
quietly egen byte one = tag(bin runner)
collapse (mean) mean_max = day_max_c mean_run = t_run (count) runs = t_run (sum) runners = one, by(bin)
quietly keep if runs >= 100 & runners >= 10
export delimited using "$HEAT_OUT/figure_data/temperature_met.csv", replace
restore

* Distribution of the heat avoided on mild and on hot days: counts by quarter of a degree, from -6 to 8 C,
* named by their lower limit and closed on the right (many runs start at a routine hour and avoid exactly zero degrees)
preserve
quietly keep if avoided_season < . & (mild | hot)
quietly generate str4 days = cond(hot, "hot", "mild")
quietly generate double bin = 0.25*max(ceil((min(max(avoided_season, -6), 8) - 1e-8)/0.25) - 1, -24)
quietly generate byte cooler = avoided_season >= 1
quietly generate byte warmer = avoided_season <= -1
quietly bysort days: egen double mean = mean(avoided_season)
quietly by days: egen double share_cooler = mean(cooler)
quietly by days: egen double share_warmer = mean(warmer)
quietly generate byte n = 1
collapse (count) runs = n (first) mean share_cooler share_warmer, by(days bin)
export delimited using "$HEAT_OUT/figure_data/distribution.csv", replace
restore

* ---------------------------------------------------------------- runner-days and runner-weeks
use "$HEAT_WORK/days.dta", clear
quietly keep if modelled
desc_count runner_days_model runners_days_model "1"
desc_count runner_days_hot runners_days_hot "D30plus"
foreach v in same_day_run any_recorded_run {
    quietly summarize `v' if day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI, meanonly
    heat_add desc/`v'_rate_mild_pct, est(r(mean))
}
use "$HEAT_WORK/weeks.dta", clear
quietly keep if modelled
desc_count runner_weeks_model runners_weeks_model "1"
desc_count runner_weeks_allsport runners_weeks_allsport "minutes_all < ."
quietly generate byte hot = D30plus > 0
quietly summarize hot, meanonly
heat_add desc/weeks_with_hot_day_pct, est(100*r(mean))
quietly summarize weekly_minutes, meanonly
heat_add desc/weekly_minutes_mean, est(r(mean))
foreach v in minutes_all minutes_run minutes_not_run minutes_cycle {
    quietly summarize `v', meanonly
    heat_add desc/weekly_`v'_mean, est(r(mean))
}
heat_save descriptives
