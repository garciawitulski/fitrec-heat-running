* Setup for Stata 15 or later. engine.do implements the registered within estimator.
version 15
set more off
set varabbrev off
if `"$HEAT_REPO"' == "" global HEAT_REPO `"`c(pwd)'"'
global HEAT_REPO = subinstr(`"$HEAT_REPO"', "\", "/", .)
if `"$HEAT_IN"' == "" global HEAT_IN "$HEAT_REPO/data/record_level"
if `"$HEAT_RL_OUT"' == "" global HEAT_RL_OUT "$HEAT_REPO/outputs/record_level_stata"
if `"$HEAT_OUT"' == "" global HEAT_OUT "$HEAT_RL_OUT/reproduced"
capture mkdir "$HEAT_REPO/outputs"
capture mkdir "$HEAT_RL_OUT"

global HEAT_BINS "Dlt0 D0_5 D5_10 D10_15 D20_25 D25_30 D30plus"
global HEAT_KEEP "lt0 0_5 5_10 10_15 20_25 25_30 30plus"
global HEAT_SEASON "season_sin1 season_cos1 season_sin2 season_cos2"
global HEAT_YEARS "year_2007 year_2008 year_2009 year_2010 year_2011 year_2012 year_2013 year_2014 year_2015 year_2016"
global HEAT_P50 15.399438476562523
global HEAT_P90 27.64072875976565
global HEAT_P95 30.50571594238283

* Indicators for 5 degree C bins of a daily maximum (reference 15 to 20 C), left-closed intervals as in the paper.
capture program drop heat_make_bins
program define heat_make_bins
	args var prefix
	quietly {
		generate byte `prefix'lt0 = `var' < 0 if !missing(`var')
		generate byte `prefix'0_5 = `var' >= 0 & `var' < 5 if !missing(`var')
		generate byte `prefix'5_10 = `var' >= 5 & `var' < 10 if !missing(`var')
		generate byte `prefix'10_15 = `var' >= 10 & `var' < 15 if !missing(`var')
		generate byte `prefix'20_25 = `var' >= 20 & `var' < 25 if !missing(`var')
		generate byte `prefix'25_30 = `var' >= 25 & `var' < 30 if !missing(`var')
		generate byte `prefix'30plus = `var' >= 30 if !missing(`var')
	}
end

* Restricted cubic spline of the paper: x = (t - 20)/10, a linear term and one natural cubic term divided by (k3 - k1)^2,
* centred at 20 C, with knots at the 10th, 50th and 90th percentiles of the daily maximum (4.06, 15.40 and 27.64 C).
capture program drop heat_rcs_value
program define heat_rcs_value, rclass
	args t
	local k1 = (4.064111328125023 - 20) / 10
	local k2 = (15.399438476562523 - 20) / 10
	local k3 = (27.64072875976565 - 20) / 10
	local z = (`t' - 20) / 10
	local h = max(`z' - (`k1'), 0)^3 - max(`z' - (`k2'), 0)^3 * ((`k3') - (`k1')) / ((`k3') - (`k2')) + max(`z' - (`k3'), 0)^3 * ((`k2') - (`k1')) / ((`k3') - (`k2'))
	local h0 = max(-(`k1'), 0)^3 - max(-(`k2'), 0)^3 * ((`k3') - (`k1')) / ((`k3') - (`k2')) + max(-(`k3'), 0)^3 * ((`k2') - (`k1')) / ((`k3') - (`k2'))
	return scalar s1 = `z'
	return scalar s2 = (`h' - `h0') / ((`k3') - (`k1'))^2
end

capture program drop heat_make_rcs
program define heat_make_rcs
	args var prefix
	local k1 = (4.064111328125023 - 20) / 10
	local k2 = (15.399438476562523 - 20) / 10
	local k3 = (27.64072875976565 - 20) / 10
	tempvar z h
	quietly {
		generate double `z' = (`var' - 20) / 10
		generate double `h' = max(`z' - (`k1'), 0)^3 - max(`z' - (`k2'), 0)^3 * ((`k3') - (`k1')) / ((`k3') - (`k2')) + ///
			max(`z' - (`k3'), 0)^3 * ((`k2') - (`k1')) / ((`k3') - (`k2')) if !missing(`z')
		local h0 = max(-(`k1'), 0)^3 - max(-(`k2'), 0)^3 * ((`k3') - (`k1')) / ((`k3') - (`k2')) + max(-(`k3'), 0)^3 * ((`k2') - (`k1')) / ((`k3') - (`k2'))
		generate double `prefix'S1 = `z'
		generate double `prefix'S2 = (`h' - (`h0')) / ((`k3') - (`k1'))^2
	}
end

capture program drop heat_year_dummies
program define heat_year_dummies
	forvalues y = 2007/2016 {
		quietly generate byte year_`y' = year == `y' if !missing(year)
	}
end

* Day-of-week indicators (the lowest code is the reference), named dow_<code>; returns their names in r(names).
capture program drop heat_dow_dummies
program define heat_dow_dummies, rclass
	quietly levelsof dow, local(levels)
	local first : word 1 of `levels'
	local names ""
	foreach d of local levels {
		if `d' == `first' continue
		quietly generate byte dow_`d' = dow == `d' if !missing(dow)
		local names "`names' dow_`d'"
	}
	return local names "`names'"
end

* Indicators for each calendar month in each hemisphere (`south' is 1 south of the equator), from year_month; the first
* level is the reference, and the indicators are missing where `south' is. Returns their names in r(names).
capture program drop heat_hemisphere_months
program define heat_hemisphere_months, rclass
	args south
	tempvar month hm
	quietly generate byte `month' = real(substr(year_month, 6, 2))
	quietly egen int `hm' = group(`south' `month')
	quietly levelsof `hm', local(levels)
	local first : word 1 of `levels'
	local names ""
	foreach l of local levels {
		if `l' == `first' continue
		quietly generate byte hm_`l' = `hm' == `l' if !missing(`hm')
		local names "`names' hm_`l'"
	}
	return local names "`names'"
end

* Hemisphere of each runner's usual location, as in the R scripts: south = 1 if the median latitude of the runner's runs at
* the usual grid cell lies south of the equator. Adds the variable south to the data in memory (missing for a runner of the
* panel without runs at the usual cell, who has no runner-day or runner-week in the estimation samples).
capture program drop heat_runner_south
program define heat_runner_south
	preserve
	use runner_id geo_mean_y at_usual_cell using "$HEAT_IN/sessions.dta", clear
	quietly keep if at_usual_cell == 1
	collapse (median) geo_mean_y, by(runner_id)
	quietly generate byte south = geo_mean_y < 0
	keep runner_id south
	tempfile hemisphere
	quietly save `hemisphere'
	restore
	quietly merge m:1 runner_id using `hemisphere', keep(master match) nogenerate
end

* Post a linear combination of the coefficients of the last model (raw scale) under identifier `id'.
capture program drop heat_lc
program define heat_lc
	args id expr
	quietly lincom `expr'
	local est = r(estimate)
	local se = r(se)
	local df = r(df)
	post heat_res ("`id'") (`est') (`se') (2 * ttail(`df', abs(`est' / `se'))) (.) (.) (`df') (e(N)) (e(N_clust)) (e(outcome_mean))
end

* Post a Wald test that several coefficients are jointly zero.
capture program drop heat_test
program define heat_test
	args id vars
	quietly test `vars'
	post heat_res ("`id'") (.) (.) (r(p)) (r(F)) (r(df)) (r(df_r)) (e(N)) (e(N_clust)) (e(outcome_mean))
end

* Post the bin coefficients of the last model: all bins (all) or the 30+ and 25-30 bins (default) or only 30+ (top).
capture program drop heat_post_bins
program define heat_post_bins
	args model which prefix
	if "`prefix'" == "" local prefix "D"
	if "`which'" == "all" local keys "$HEAT_KEEP"
	else if "`which'" == "top" local keys "30plus"
	else local keys "30plus 25_30"
	foreach k of local keys {
		heat_lc "`model'|bin_`k'" "`prefix'`k'"
	}
end

* Spline contrasts of the last model: P95 and P90 against the median, and the spline averaged over each bin of the
* sample `touse' minus its average over the reference bin (weights computed from the sample, as in the paper).
capture program drop heat_post_spline
program define heat_post_spline
	args model touse var prefix
	heat_rcs_value $HEAT_P50
	local a1 = r(s1)
	local a2 = r(s2)
	foreach q in P95 P90 {
		heat_rcs_value ${HEAT_`q'}
		heat_lc "`model'|spline_`q'" "(`=r(s1) - `a1'')*`prefix'S1 + (`=r(s2) - `a2'')*`prefix'S2"
	}
	if "`touse'" != "" {
		quietly summarize `prefix'S1 if `touse' & `var' >= 15 & `var' < 20, meanonly
		local r1 = r(mean)
		quietly summarize `prefix'S2 if `touse' & `var' >= 15 & `var' < 20, meanonly
		local r2 = r(mean)
		foreach k in lt0 0_5 5_10 10_15 15_20 20_25 25_30 30plus {
			local cond = cond("`k'" == "lt0", "`var' < 0", cond("`k'" == "30plus", "`var' >= 30", ///
				"`var' >= " + subinstr("`k'", "_", " & `var' < ", 1)))
			quietly summarize `prefix'S1 if `touse' & `cond', meanonly
			local m1 = r(mean) - `r1'
			quietly summarize `prefix'S2 if `touse' & `cond', meanonly
			local m2 = r(mean) - `r2'
            quietly summarize `var' if `touse' & `cond', meanonly
            post heat_spline ("`model'") ("`k'") (`m1'+`r1') (`m2'+`r2') (r(mean)) (floor(r(N)/10)*10)
            if "`k'"=="15_20" post heat_res ("`model'|spline_bin_`k'") (0) (0) (.) (.) (.) (e(df_r)) (e(N)) (e(N_clust)) (e(outcome_mean))
            else heat_lc "`model'|spline_bin_`k'" "(`m1')*`prefix'S1 + (`m2')*`prefix'S2"
		}
        if inlist("`model'", "spline/session/start_minutes", "spline/session/start_before_09", "spline/session/start_after_19", "spline/session/gap", "spline/session/speed", "spline/session/log_distance", "spline/daily/same_day_run", "spline/sports/outdoor_running", "spline/sports/outdoor_cycling") {
            forvalues i=-10/72 {
                local t=`i'/2
                local label=regexr(trim(string(`t',"%9.1f")),"[.]0$","")
                heat_rcs_value `t'
                heat_lc "`model'|curve_ref_`label'" "(`=r(s1)-`r1'')*`prefix'S1 + (`=r(s2)-`r2'')*`prefix'S2"
            }
        }
	}
end


quietly do "$HEAT_REPO/record_level/stata/engine.do"
quietly do "$HEAT_REPO/record_level/stata/timing.do"
