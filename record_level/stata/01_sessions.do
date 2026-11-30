* Runs: Tables 2, A1 (panel A) and A2 (panel A), the weekend interaction and the spline (Figures 2, A1 and A2).
* Writes outputs/record_level_stata/estimates_sessions.dta and .csv (raw-scale contrasts, identifiers as in
* scripts/spec/contrasts.csv).

use "$HEAT_IN/sessions.dta", clear
heat_make_bins day_max_c D
heat_make_rcs day_max_c ""
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
quietly levelsof start_hour, local(hour_levels)
local hours ""
foreach h of local hour_levels {
	if `h' == 17 continue
	quietly generate byte hour_`h' = start_hour == `h'
	local hours "`hours' hour_`h'"
}
quietly egen long runner_ym = group(runner_id year_month)
quietly egen long runner_cell = group(runner_id cell_10km)
quietly egen long date_id = group(local_date)
foreach v of global HEAT_BINS {
	quietly generate byte weekend_`v' = `v' * weekend
}
local weekend_bins "weekend_Dlt0 weekend_D0_5 weekend_D5_10 weekend_D10_15 weekend_D20_25 weekend_D25_30 weekend_D30plus"
local precip "a3_precip_mm"
local n2 "$HEAT_SEASON `dow' a3_precip_mm"
local n4 "`n2' $HEAT_YEARS"
local n4np : list n4 - precip

capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G) using "$HEAT_RL_OUT/estimates_sessions.dta", replace

local outcomes "start_minutes start_before_09 start_after_19 gap day_percentile speed log_duration log_distance"
local y_start_minutes "start_minutes_local"
local y_start_before_09 "start_before_09"
local y_start_after_19 "start_after_19"
local y_gap "gap_c"
local y_day_percentile "session_day_percentile"
local y_speed "gps_speed_median_m_s"
local y_log_duration "log_duration"
local y_log_distance "log_distance"
local robust "start_minutes start_before_09 start_after_19 gap speed"

foreach o of local outcomes {
	local y "`y_`o''"
	display as text "  sessions: `o'"
	foreach v in touse w_equal {
		capture drop `v'
	}
	quietly generate byte touse = !missing(a3_precip_mm, `y', day_max_c)
	* Ladder, columns 1 to 4.
	forvalues c = 1/4 {
		local nuis ""
		if `c' >= 2 local nuis "`n2'"
		if `c' == 4 local nuis "`n4'"
		local fe ""
		if `c' >= 3 local fe "runner_id"
		local which "two"
		if `c' == 4 local which "all"
		heat_fit `y' $HEAT_BINS `nuis' if touse, fe(`fe')
		heat_post_bins "session/`o'/c`c'" `which'
		if "`o'" == "gap" {
			heat_fit `y' $HEAT_BINS `nuis' `hours' if touse, fe(`fe')
			heat_post_bins "session/gap_fixed_hour/c`c'" `which'
			local keys "30plus 25_30"
			if `c' == 4 local keys "$HEAT_KEEP"
			local stackfe ""
			if `c' >= 3 local stackfe "fe"
			heat_timing, y(`y') terms($HEAT_BINS) nuis(`nuis') hours(`hours') touse(touse) id(session/gap_timing/c`c') `stackfe' keys(`keys')
		}
	}
	* Weather variants of the main specification (Table A1).
	heat_fit `y' $HEAT_BINS `n4np' if touse, fe(runner_id)
	heat_post_bins "session/`o'/noprecip" two
	if "`o'" == "gap" {
		heat_fit `y' $HEAT_BINS `n4np' `hours' if touse, fe(runner_id)
		heat_post_bins "session/gap_fixed_hour/noprecip" two
		heat_timing, y(`y') terms($HEAT_BINS) nuis(`n4np') hours(`hours') touse(touse) id(session/gap_timing/noprecip) fe
	}
	capture drop touse3
	quietly generate byte touse3 = touse & !missing(a3_wind_ms, a3_rad_mj)
	heat_fit `y' $HEAT_BINS `n4' a3_wind_ms a3_rad_mj if touse3, fe(runner_id)
	heat_post_bins "session/`o'/weather3" two
	if "`o'" == "gap" {
		heat_fit `y' $HEAT_BINS `n4' a3_wind_ms a3_rad_mj `hours' if touse3, fe(runner_id)
		heat_post_bins "session/gap_fixed_hour/weather3" two
		heat_timing, y(`y') terms($HEAT_BINS) nuis(`n4' a3_wind_ms a3_rad_mj) hours(`hours') touse(touse3) id(session/gap_timing/weather3) fe
	}
	* Robustness checks (Table A2, panel A) and the weekend interaction.
	if `: list o in robust' {
		quietly bysort runner_id touse: generate double w_equal = 1 / _N if touse
		heat_fit `y' $HEAT_BINS `n4' day_max_dew_c if touse & !missing(day_max_dew_c), fe(runner_id)
		heat_post_bins "session/`o'/dew" top
		heat_fit `y' $HEAT_BINS `n4' sunrise_h sunset_h if touse & !missing(sunrise_h, sunset_h), fe(runner_id)
		heat_post_bins "session/`o'/sun" top
		heat_fit `y' $HEAT_BINS `dow' a3_precip_mm if touse, fe(runner_ym)
		heat_post_bins "session/`o'/ym" top
		heat_fit `y' $HEAT_BINS `n4' if touse, fe(runner_id) cluster(runner_id date_id)
		heat_post_bins "session/`o'/twoway" top
		heat_fit `y' $HEAT_BINS `n4' if touse, fe(runner_cell)
		heat_post_bins "session/`o'/cell" top
		heat_fit `y' $HEAT_BINS `n4' if touse & at_usual_cell == 1, fe(runner_id)
		heat_post_bins "session/`o'/usual" top
		heat_fit `y' $HEAT_BINS `n4' if touse [aweight = w_equal], fe(runner_id)
		heat_post_bins "session/`o'/equal" top
		heat_fit `y' $HEAT_BINS `weekend_bins' $HEAT_SEASON a3_precip_mm $HEAT_YEARS weekend if touse, fe(runner_id)
		heat_lc "session/`o'/weekend|weekday_30plus" "D30plus"
		heat_lc "session/`o'/weekend|weekend_30plus" "D30plus + weekend_D30plus"
		heat_lc "session/`o'/weekend|weekend_minus_weekday_30plus" "weekend_D30plus"
		heat_test "session/`o'/weekend|weekend_joint_test" "`weekend_bins'"
	}
	* Restricted cubic spline in place of the bins (Table A2 and Figures A1 and A2).
	heat_fit `y' S1 S2 `n4' if touse, fe(runner_id)
	heat_post_spline "spline/session/`o'" touse day_max_c ""
	if "`o'" == "gap" {
		heat_fit `y' S1 S2 `n4' `hours' if touse, fe(runner_id)
		heat_post_spline "spline/session/gap_fixed_hour" "" day_max_c ""
		heat_timing, y(`y') terms(S1 S2) nuis(`n4') hours(`hours') touse(touse) id(spline/session/gap_timing) fe spline
	}
}
postclose heat_res
use "$HEAT_RL_OUT/estimates_sessions.dta", clear
format estimate-G %21.0g
export delimited using "$HEAT_RL_OUT/estimates_sessions.csv", replace
display as text "  sessions: " _N " contrasts"
