* Weekly totals per additional day in each 5 degree C bin (Table 2 panel B, S2 panel C, S3 panel B).
* Writes outputs/record_level_stata/estimates_weekly.dta and .csv.

use "$HEAT_IN/runner_weeks.dta", clear
heat_year_dummies
heat_runner_south
heat_hemisphere_months south
local hmonths "`r(names)'"
quietly egen long week_id = group(week)
quietly generate byte touse = days_a3_precip_mm == 7 & !missing(a3_precip_mm)
quietly generate byte touse3 = days_a3_precip_mm == 7 & days_a3_wind_ms == 7 & days_a3_rad_mj == 7 & !missing(a3_precip_mm, a3_wind_ms, a3_rad_mj)
quietly bysort runner_id touse: generate double w_equal = 1 / _N if touse
local wbins "wbin_lt0 wbin_0_5 wbin_5_10 wbin_10_15 wbin_20_25 wbin_25_30 wbin_30plus"
local n2 "$HEAT_SEASON a3_precip_mm"
local n4 "`n2' $HEAT_YEARS"
local n4np "$HEAT_SEASON $HEAT_YEARS"

capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G outcome_mean) using "$HEAT_RL_OUT/estimates_weekly.dta", replace
foreach o in minutes km runs any_workouts {
	display as text "  weekly: `o'"
	forvalues c = 1/4 {
		local nuis ""
		if `c' >= 2 local nuis "`n2'"
		if `c' == 4 local nuis "`n4'"
		local fe ""
		if `c' >= 3 local fe "runner_id"
		heat_fit `o' `wbins' `nuis' if touse, fe(`fe')
		heat_lc "weekly/`o'/c`c'|one_more_day_30plus" "wbin_30plus"
	}
	heat_fit `o' `wbins' `n4np' if touse, fe(runner_id)
	heat_lc "weekly/`o'/noprecip|one_more_day_30plus" "wbin_30plus"
	heat_fit `o' `wbins' `n4' a3_wind_ms a3_rad_mj if touse3, fe(runner_id)
	heat_lc "weekly/`o'/weather3|one_more_day_30plus" "wbin_30plus"
	if inlist("`o'", "minutes", "km") {
		heat_fit `o' `wbins' `hmonths' a3_precip_mm $HEAT_YEARS if touse, fe(runner_id)
		heat_lc "weekly/`o'/months|one_more_day_30plus" "wbin_30plus"
		heat_fit `o' `wbins' a3_precip_mm $HEAT_YEARS if touse, fe(runner_id##c.($HEAT_SEASON))
		heat_lc "weekly/`o'/runner_season|one_more_day_30plus" "wbin_30plus"
		heat_fit `o' `wbins' `n4' if touse, fe(runner_id) cluster(runner_id week_id)
		heat_lc "weekly/`o'/twoway|one_more_day_30plus" "wbin_30plus"
		heat_fit `o' `wbins' `n4' if touse [aweight = w_equal], fe(runner_id)
		heat_lc "weekly/`o'/equal|one_more_day_30plus" "wbin_30plus"
		heat_fit `o' `wbins' `n4' if touse & usual_runner == 1, fe(runner_id)
		heat_lc "weekly/`o'/usual|one_more_day_30plus" "wbin_30plus"
	}
}
postclose heat_res
use "$HEAT_RL_OUT/estimates_weekly.dta", clear
format estimate-G %21.0g
export delimited using "$HEAT_RL_OUT/estimates_weekly.csv", replace
display as text "  weekly: " _N " contrasts"
