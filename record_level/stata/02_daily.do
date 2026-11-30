* Runner-days: same-day participation and workout types (Tables 3 and 4, A1 panels B and D, A2 panel B, Figures 3, A1
* and A3). Writes outputs/record_level_stata/estimates_daily.dta and .csv.

use runner_id date_key year_month usual_runner year dow season_sin1 season_cos1 season_sin2 season_cos2 day_max_c ///
	a3_precip_mm a3_wind_ms a3_rad_mj day_max_dew_c sunrise_h sunset_h run run_any_recorded sport_* using "$HEAT_IN/runner_days.dta", clear
quietly keep if !missing(a3_precip_mm, day_max_c)
heat_make_bins day_max_c D
heat_make_rcs day_max_c ""
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
quietly egen long runner_ym = group(runner_id year_month)
quietly egen long date_id = group(date_key)
quietly bysort runner_id: generate double w_equal = 1 / _N
quietly generate byte touse = 1
local precip "a3_precip_mm"
local n2 "$HEAT_SEASON `dow' a3_precip_mm"
local n4 "`n2' $HEAT_YEARS"
local n4np : list n4 - precip

capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G) using "$HEAT_RL_OUT/estimates_daily.dta", replace

local sports "any_sport outdoor_running treadmill_running outdoor_cycling cycling_recreation cycling_transport indoor_cycling walking_hiking swimming indoor_training indoor_all"
local robust "same_day_run any_sport outdoor_cycling indoor_cycling indoor_all"
foreach o in same_day_run same_day_run_any_recorded `sports' {
	local y "sport_`o'"
	local fam "sports"
	if "`o'" == "same_day_run" local y "run"
	if "`o'" == "same_day_run_any_recorded" local y "run_any_recorded"
	if inlist("`o'", "same_day_run", "same_day_run_any_recorded") local fam "daily"
	display as text "  runner-days: `o'"
	forvalues c = 1/4 {
		local nuis ""
		if `c' >= 2 local nuis "`n2'"
		if `c' == 4 local nuis "`n4'"
		local fe ""
		if `c' >= 3 local fe "runner_id"
		local which "two"
		if `c' == 4 local which "all"
		heat_fit `y' $HEAT_BINS `nuis' if touse, fe(`fe')
		heat_post_bins "`fam'/`o'/c`c'" `which'
		if `c' == 4 & "`o'" == "same_day_run" heat_lc "daily/same_day_run/c4_precipitation|precipitation_per_mm" "a3_precip_mm"
	}
	heat_fit `y' $HEAT_BINS `n4np' if touse, fe(runner_id)
	heat_post_bins "`fam'/`o'/noprecip" two
	heat_fit `y' $HEAT_BINS `n4' a3_wind_ms a3_rad_mj if !missing(a3_wind_ms, a3_rad_mj), fe(runner_id)
	heat_post_bins "`fam'/`o'/weather3" two
	if `: list o in robust' {
		heat_fit `y' $HEAT_BINS `n4' day_max_dew_c if !missing(day_max_dew_c), fe(runner_id)
		heat_post_bins "`fam'/`o'/dew" top
		heat_fit `y' $HEAT_BINS `n4' sunrise_h sunset_h if !missing(sunrise_h, sunset_h), fe(runner_id)
		heat_post_bins "`fam'/`o'/sun" top
		heat_fit `y' $HEAT_BINS `dow' a3_precip_mm if touse, fe(runner_ym)
		heat_post_bins "`fam'/`o'/ym" top
		heat_fit `y' $HEAT_BINS `n4' if touse, fe(runner_id) cluster(runner_id date_id)
		heat_post_bins "`fam'/`o'/twoway" top
		heat_fit `y' $HEAT_BINS `n4' if usual_runner == 1, fe(runner_id)
		heat_post_bins "`fam'/`o'/usual" top
		heat_fit `y' $HEAT_BINS `n4' if touse [aweight = w_equal], fe(runner_id)
		heat_post_bins "`fam'/`o'/equal" top
	}
	heat_fit `y' S1 S2 `n4' if touse, fe(runner_id)
	heat_post_spline "spline/`fam'/`o'" touse day_max_c ""
}
postclose heat_res
use "$HEAT_RL_OUT/estimates_daily.dta", clear
format estimate-G %21.0g
export delimited using "$HEAT_RL_OUT/estimates_daily.csv", replace
display as text "  runner-days: " _N " contrasts"
