* Runner-days: same-day participation and workout types (Tables 2 and 3, S2 panels B and D, S3 panel B, Figures 3b, S2
* and S3b) and the daily probability of a run starting in each window of the day. Writes
* outputs/record_level_stata/estimates_daily.dta and .csv.

use runner_id date_key year_month usual_runner year dow season_sin1 season_cos1 season_sin2 season_cos2 day_max_c ///
	a3_precip_mm a3_wind_ms a3_rad_mj day_max_dew_c sunrise_h sunset_h run run_any_recorded sport_* using "$HEAT_IN/runner_days.dta", clear
quietly keep if !missing(a3_precip_mm, day_max_c)
heat_make_bins day_max_c D
heat_make_rcs day_max_c ""
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
heat_runner_south
heat_hemisphere_months south
local hmonths "`r(names)'"
quietly egen long date_id = group(date_key)
quietly bysort runner_id: generate double w_equal = 1 / _N
quietly generate byte touse = 1
local precip "a3_precip_mm"
local n2 "$HEAT_SEASON `dow' a3_precip_mm"
local n4 "`n2' $HEAT_YEARS"
local n4np : list n4 - precip

capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G outcome_mean) using "$HEAT_RL_OUT/estimates_daily.dta", replace
capture postclose heat_spline
postfile heat_spline str120 model_id str10 bin double(mean_S1 mean_S2 mean_temperature observations_at_least) using "$HEAT_RL_OUT/spline_daily.dta", replace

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
		heat_fit `y' $HEAT_BINS `hmonths' `dow' a3_precip_mm $HEAT_YEARS if touse, fe(runner_id)
		heat_post_bins "`fam'/`o'/months" top
		heat_fit `y' $HEAT_BINS `dow' a3_precip_mm $HEAT_YEARS if touse, fe(runner_id##c.($HEAT_SEASON))
		heat_post_bins "`fam'/`o'/runner_season" top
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
* Runs starting in each local window of the day (runs with heart-rate data at any location on that date), main
* specification.
display as text "  runner-days: windows of the day"
preserve
use runner_id local_date start_hour using "$HEAT_IN/sessions.dta", clear
quietly {
	generate byte window_before_09 = start_hour >= 0 & start_hour < 9
	generate byte window_09_12 = start_hour >= 9 & start_hour < 12
	generate byte window_12_17 = start_hour >= 12 & start_hour < 17
	generate byte window_17_19 = start_hour >= 17 & start_hour < 19
	generate byte window_after_19 = start_hour >= 19 & start_hour < 24
	collapse (max) window_*, by(runner_id local_date)
}
rename local_date date_key
tempfile windows
quietly save `windows'
restore
quietly merge 1:1 runner_id date_key using `windows', keep(master match) nogenerate
tempname windowdesc
postfile `windowdesc' str20 table str20 bin str35 quantity double value using "$HEAT_RL_OUT/descriptives_windows.dta", replace
foreach w in before_09 09_12 12_17 17_19 after_19 {
	quietly replace window_`w' = 0 if missing(window_`w')
	heat_fit window_`w' $HEAT_BINS `n4' if touse, fe(runner_id)
	heat_post_bins "daily/window_`w'/c4" top
    foreach b in lt0 0_5 5_10 10_15 15_20 20_25 25_30 30plus {
        local cond=cond("`b'"=="lt0","day_max_c<0",cond("`b'"=="30plus","day_max_c>=30","day_max_c>="+subinstr("`b'","_"," & day_max_c<",1)))
        quietly summarize window_`w' if `cond', meanonly
        post `windowdesc' ("runner_days") ("`b'") ("window_`w'_rate_percent") (100*r(mean))
    }
}
postclose `windowdesc'
postclose heat_spline
postclose heat_res
use "$HEAT_RL_OUT/estimates_daily.dta", clear
format estimate-G %21.0g
export delimited using "$HEAT_RL_OUT/estimates_daily.csv", replace
display as text "  runner-days: " _N " contrasts"
