* Recording of heart rate among recorded runs, the Lee-type bounds on the session outcomes and the descriptive rates by
* bin used in the text. Writes estimates_selection, lee_bounds and descriptives (.dta and .csv) to outputs/record_level_stata/.
* The bounds trim the runs of the reference bin (15-20 C) by the share of runs lost on days of 30 C or more, from the
* same-day estimate of estimates_daily (run 02_daily.do first). This script exports the pointwise bounds used in the text.

capture confirm file "$HEAT_RL_OUT/estimates_daily.dta"
if _rc {
	display as error "Run record_level/stata/02_daily.do first (the bounds use the same-day participation estimate)."
	exit 601
}

* Heart-rate recording among recorded runs (main specification).
use "$HEAT_IN/recorded_runs.dta", clear
quietly keep if !missing(day_max_c, a3_precip_mm)
heat_make_bins day_max_c D
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G outcome_mean) using "$HEAT_RL_OUT/estimates_selection.dta", replace
heat_fit has_hr_record $HEAT_BINS $HEAT_SEASON `dow' a3_precip_mm $HEAT_YEARS, fe(runner_id)
heat_post_bins "selection/hr_recorded/c4" top
postclose heat_res

* Trimming shares from the same-day estimate and the run rate on days of 15 to 20 C.
use "$HEAT_RL_OUT/estimates_daily.dta", clear
quietly keep if id == "daily/same_day_run/c4|bin_30plus"
local part = estimate[1]
local part_low = estimate[1] - invttail(df_r[1], 0.025) * se[1]
use day_max_c run using "$HEAT_IN/runner_days.dta", clear
quietly summarize run if !missing(day_max_c) & day_max_c >= 15 & day_max_c < 20, meanonly
local q_ref = r(mean)
local share_point_estimate = max(0, -`part') / `q_ref'
local share_lower_95_limit = max(0, -`part_low') / `q_ref'

* Bounds: partial residuals (residual of the main model plus the fitted bin effects), runs of the reference bin trimmed
* from below (lower bound) or above (upper bound), compared with the runs of the top bin.
use "$HEAT_IN/sessions.dta", clear
heat_make_bins day_max_c D
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
tempname lee
postfile `lee' str20 outcome_id str20 trimming_basis double(trimming_share q_reference lower_bound upper_bound) ///
	using "$HEAT_RL_OUT/lee_bounds.dta", replace
foreach o in start_minutes gap speed {
	local y = cond("`o'" == "start_minutes", "start_minutes_local", cond("`o'" == "gap", "gap_c", "gps_speed_median_m_s"))
	foreach v in touse e pr {
		capture drop `v'
	}
	quietly generate byte touse = !missing(a3_precip_mm, `y', day_max_c)
	heat_fit `y' $HEAT_BINS $HEAT_SEASON `dow' a3_precip_mm $HEAT_YEARS if touse, fe(runner_id)
	quietly generate double pr = __hr_resid
	foreach v of global HEAT_BINS {
		quietly replace pr = pr + _b[`v'] * `v'
	}
	quietly summarize pr if touse & day_max_c >= 30, meanonly
	local m95 = r(mean)
	foreach basis in point_estimate lower_95_limit {
		local share = `share_`basis''
		preserve
		quietly keep if touse & day_max_c >= 15 & day_max_c < 20
		sort pr
		local n = _N
		local k = floor(`share' * `n')
		quietly summarize pr in `=`k' + 1'/`n', meanonly
		local bottom = r(mean)
		quietly summarize pr in 1/`=`n' - `k'', meanonly
		local top = r(mean)
		restore
		post `lee' ("`o'") ("`basis'") (`share') (`q_ref') (`m95' - `bottom') (`m95' - `top')
	}
}
postclose `lee'

* Run rates and start-time shares by bin of the daily maximum.
tempname desc
postfile `desc' str20 table str20 bin str35 quantity double value using "$HEAT_RL_OUT/descriptives.dta", replace
use run day_max_c a3_precip_mm using "$HEAT_IN/runner_days.dta", clear
quietly keep if !missing(a3_precip_mm, day_max_c)
local total = _N
foreach b in lt0 0_5 5_10 10_15 15_20 20_25 25_30 30plus {
	local cond = cond("`b'" == "lt0", "day_max_c < 0", cond("`b'" == "30plus", "day_max_c >= 30", "day_max_c >= " + subinstr("`b'", "_", " & day_max_c < ", 1)))
	quietly summarize run if `cond', meanonly
	post `desc' ("runner_days") ("`b'") ("run_rate_percent") (100 * r(mean))
	post `desc' ("runner_days") ("`b'") ("share_of_runner_days") (r(N) / `total')
}
use start_before_09 start_after_19 day_max_c a3_precip_mm using "$HEAT_IN/sessions.dta", clear
quietly keep if !missing(a3_precip_mm)
local total = _N
foreach b in lt0 0_5 5_10 10_15 15_20 20_25 25_30 30plus {
	local cond = cond("`b'" == "lt0", "day_max_c < 0", cond("`b'" == "30plus", "day_max_c >= 30 & !missing(day_max_c)", "day_max_c >= " + subinstr("`b'", "_", " & day_max_c < ", 1)))
	quietly summarize start_before_09 if `cond', meanonly
	post `desc' ("sessions") ("`b'") ("share_start_before_09") (100 * r(mean))
	quietly summarize start_after_19 if `cond', meanonly
	post `desc' ("sessions") ("`b'") ("share_start_after_19") (100 * r(mean))
	post `desc' ("sessions") ("`b'") ("share_of_sessions") (r(N) / `total')
	quietly summarize day_max_c if `cond', meanonly
	post `desc' ("sessions") ("`b'") ("mean_daily_maximum") (r(mean))
}
postclose `desc'
use "$HEAT_RL_OUT/descriptives.dta", clear
append using "$HEAT_RL_OUT/descriptives_clock.dta" "$HEAT_RL_OUT/descriptives_windows.dta"
save "$HEAT_RL_OUT/descriptives.dta", replace

foreach f in estimates_selection lee_bounds descriptives {
	use "$HEAT_RL_OUT/`f'.dta", clear
	export delimited using "$HEAT_RL_OUT/`f'.csv", replace
}
display as text "  selection, bounds and descriptives written"
