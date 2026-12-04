* Distributed lags of the daily maximum, days t-7 to t+3 (Table 2, S2 panel B, S3 panel B, Figures 3a and S3a).
* Writes outputs/record_level_stata/estimates_lags.dta and .csv.

local tmax "tmax_lead3 tmax_lead2 tmax_lead1 tmax_lag0 tmax_lag1 tmax_lag2 tmax_lag3 tmax_lag4 tmax_lag5 tmax_lag6 tmax_lag7"
local plag "precip_lead3 precip_lead2 precip_lead1 precip_lag0 precip_lag1 precip_lag2 precip_lag3 precip_lag4 precip_lag5 precip_lag6 precip_lag7"
use runner_id date_key year_month usual_runner year dow season_sin1 season_cos1 season_sin2 season_cos2 a3_precip_mm a3_wind_ms ///
	a3_rad_mj day_max_dew_c run `tmax' `plag' using "$HEAT_IN/runner_days.dta", clear
quietly keep if !missing(a3_precip_mm) & !missing(tmax_lead3, tmax_lead2, tmax_lead1, tmax_lag0, tmax_lag1, tmax_lag2, tmax_lag3, tmax_lag4, tmax_lag5, tmax_lag6, tmax_lag7)
local binvars ""
local splvars ""
local leads ""
foreach v of local tmax {
	local p = subinstr("`v'", "tmax_", "", 1) + "_"
	heat_make_bins `v' `p'D
	heat_make_rcs `v' `p'
	foreach k of global HEAT_KEEP {
		local binvars "`binvars' `p'D`k'"
		if substr("`p'", 1, 4) == "lead" local leads "`leads' `p'D`k'"
	}
	local splvars "`splvars' `p'S1 `p'S2"
}
heat_year_dummies
heat_dow_dummies
local dow "`r(names)'"
heat_runner_south
heat_hemisphere_months south
local hmonths "`r(names)'"
quietly egen long date_id = group(date_key)
local precip "a3_precip_mm"
local n2 "$HEAT_SEASON `dow' a3_precip_mm"
local n4 "`n2' $HEAT_YEARS"
local n4np : list n4 - precip

capture postclose heat_res
postfile heat_res str120 id double(estimate se p_value F_statistic df1 df_r N G outcome_mean) using "$HEAT_RL_OUT/estimates_lags.dta", replace

* Sums of lag coefficients for one bin key: lag(k) is lag<k>_D<key> for k >= 0 and lead<-k>_D<key> for k < 0.
capture program drop heat_lagsum
program define heat_lagsum, rclass
	args from to key
	local expr ""
	forvalues k = `from'/`to' {
		local term = cond(`k' >= 0, "lag`k'_D`key'", "lead`=-`k''_D`key'")
		local expr = cond("`expr'" == "", "`term'", "`expr' + `term'")
	}
	return local expr "`expr'"
end

foreach spec in c1 c2 c3 c4 noprecip weather3 dew months runner_season twoway usual equal plags spline {
	display as text "  distributed lags: `spec'"
	local nuis "`n4'"
	local fe "runner_id"
	local cond "1"
	local cluster ""
	local wgt ""
	if "`spec'" == "c1" {
		local nuis ""
		local fe ""
	}
	if "`spec'" == "c2" local fe ""
	if inlist("`spec'", "c2", "c3") local nuis "`n2'"
	if "`spec'" == "noprecip" local nuis "`n4np'"
	if "`spec'" == "weather3" {
		local nuis "`n4' a3_wind_ms a3_rad_mj"
		local cond "!missing(a3_wind_ms, a3_rad_mj)"
	}
	if "`spec'" == "dew" {
		local nuis "`n4' day_max_dew_c"
		local cond "!missing(day_max_dew_c)"
	}
	if "`spec'" == "months" local nuis "`hmonths' `dow' a3_precip_mm $HEAT_YEARS"
	if "`spec'" == "runner_season" {
		local nuis "`dow' a3_precip_mm $HEAT_YEARS"
		local fe "runner_id##c.($HEAT_SEASON)"
	}
	if "`spec'" == "twoway" local cluster "runner_id date_id"
	if "`spec'" == "usual" local cond "usual_runner == 1"
	if "`spec'" == "plags" {
		local nuis "`n4np' `plag'"
		local cond "!missing(precip_lead3, precip_lead2, precip_lead1, precip_lag0, precip_lag1, precip_lag2, precip_lag3, precip_lag4, precip_lag5, precip_lag6, precip_lag7)"
	}
	if "`spec'" == "equal" {
		capture drop w_equal
		quietly bysort runner_id: generate double w_equal = 1 / _N
		local wgt "[aweight = w_equal]"
	}
	if "`spec'" == "spline" {
		heat_fit run `splvars' `n4', fe(runner_id)
		heat_rcs_value $HEAT_P50
		local a1 = r(s1)
		local a2 = r(s2)
		heat_rcs_value $HEAT_P95
		local w1 = r(s1) - `a1'
		local w2 = r(s2) - `a2'
		forvalues k = -3/7 {
			local p = cond(`k' >= 0, "lag`k'_", "lead`=-`k''_")
			heat_lc "spline/lags/run|spline_P95_day_`k'" "(`w1')*`p'S1 + (`w2')*`p'S2"
		}
		forvalues k = 0/7 {
			local expr ""
			forvalues j = 0/`k' {
				local term "(`w1')*lag`j'_S1 + (`w2')*lag`j'_S2"
				local expr = cond("`expr'" == "", "`term'", "`expr' + `term'")
			}
			heat_lc "spline/lags/run|spline_P95_cumulative_0_to_`k'" "`expr'"
		}
		continue
	}
	heat_fit run `binvars' `nuis' if `cond' `wgt', fe(`fe') cluster(`cluster')
	local id "lags/run/`spec'"
	local keys "30plus"
	if "`spec'" == "c4" local keys "30plus 25_30"
	foreach key of local keys {
		local sfx = cond("`key'" == "30plus", "", "_25_30")
		heat_lc "`id'|day_0`sfx'" "lag0_D`key'"
		heat_lagsum 1 7 `key'
		heat_lc "`id'|days_1_to_7`sfx'" "`r(expr)'"
		heat_lagsum 0 7 `key'
		heat_lc "`id'|cumulative_days_0_to_7`sfx'" "`r(expr)'"
		heat_lagsum -3 -1 `key'
		heat_lc "`id'|leads_1_to_3_sum`sfx'" "`r(expr)'"
	}
	foreach k in -3 -2 -1 1 2 3 4 5 6 7 {
		local term = cond(`k' >= 0, "lag`k'_D30plus", "lead`=-`k''_D30plus")
		heat_lc "`id'|day_`k'" "`term'"
	}
	forvalues k = 1/6 {
		heat_lagsum 0 `k' 30plus
		heat_lc "`id'|cumulative_days_0_to_`k'" "`r(expr)'"
	}
	heat_test "`id'|leads_joint_test" "`leads'"
}
postclose heat_res
use "$HEAT_RL_OUT/estimates_lags.dta", clear
format estimate-G %21.0g
export delimited using "$HEAT_RL_OUT/estimates_lags.csv", replace
display as text "  distributed lags: " _N " contrasts"
