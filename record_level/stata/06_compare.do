* Comparison of the record-level Stata estimates with the paper. The paper's contrasts are recomputed from the aggregate
* moments in data/aggregate/ with the standalone Mata code (these reproduce every printed value; see run.do). Writes
* outputs/record_level_stata/validation_vs_paper.csv (all columns) and validation/record_level_stata_vs_paper.csv
* (estimates, standard errors and F statistics, without counts, degrees of freedom or p values), and prints the
* largest differences.

quietly do "$HEAT_REPO/scripts/stata/tools.do"
mata: heat_load("$HEAT_REPO/data/aggregate")
mata: heat_contrasts("$HEAT_REPO/scripts/spec/contrasts.csv")
mata: heat_contrasts_to_data()
keep id estimate se p_value F_statistic
rename (estimate se p_value F_statistic) (paper_estimate paper_se paper_p paper_F)
tempfile paper
save `paper'

capture confirm file "$HEAT_OUT/estimates/contrasts.dta"
if !_rc {
    use "$HEAT_OUT/estimates/contrasts.dta", clear
    keep id estimate se p_value F_statistic numerator_df df_min
    rename (numerator_df df_min) (df1 df_r)
}
else {
    clear
    foreach part in sessions daily lags weekly selection {
        confirm file "$HEAT_RL_OUT/estimates_`part'.dta"
        append using "$HEAT_RL_OUT/estimates_`part'.dta"
    }
}
merge 1:1 id using `paper', keep(match master)
quietly count if _merge == 1
if r(N) display as error r(N) " Stata contrasts have no counterpart in scripts/spec/contrasts.csv"
keep if _merge == 3
drop _merge
generate double diff_estimate = estimate - paper_estimate
generate double diff_estimate_in_se = abs(diff_estimate) / paper_se
generate double rel_diff_se = se / paper_se - 1
generate double diff_p = p_value - paper_p
generate double rel_diff_F = F_statistic / paper_F - 1
generate byte two_way = strpos(id, "twoway|") > 0
format estimate-rel_diff_F %21.0g
sort id
export delimited using "$HEAT_RL_OUT/validation_vs_paper.csv", replace
preserve
generate model_id = substr(id, 1, strpos(id, "|") - 1)
generate quantity = substr(id, strpos(id, "|") + 1, .)
rename (paper_estimate paper_se estimate se paper_F F_statistic df1) ///
	(estimate_paper se_paper estimate_stata se_stata F_statistic_paper F_statistic_stata numerator_df)
keep model_id quantity estimate_paper se_paper estimate_stata se_stata diff_estimate rel_diff_se F_statistic_paper ///
	F_statistic_stata numerator_df
order model_id quantity estimate_paper se_paper estimate_stata se_stata diff_estimate rel_diff_se F_statistic_paper ///
	F_statistic_stata numerator_df
format estimate_paper-numerator_df %21.0g
sort model_id quantity
capture mkdir "$HEAT_RL_OUT/validation"
export delimited using "$HEAT_RL_OUT/validation/record_level_stata_vs_paper.csv", replace
restore
display as text _n "Record-level Stata estimates against the paper (" _N " contrasts)"
foreach g in 0 1 {
	local label = cond(`g' == 0, "clustered by runner", "two-way clustered")
	quietly count if two_way == `g'
	if r(N) == 0 continue
	local n = r(N)
	quietly summarize diff_estimate_in_se if two_way == `g'
	local d1 = r(max)
	quietly generate double abs_se = abs(rel_diff_se) if two_way == `g'
	quietly summarize abs_se
	local d2 = r(max)
	drop abs_se
	display as text "  `label' (`n'): largest |difference in estimate| = " %9.2e `d1' " standard errors; largest relative difference in SE = " %9.2e `d2'
}
quietly summarize diff_p
display as text "  largest |difference in p value| = " %9.2e max(abs(r(min)), abs(r(max)))
quietly count if !missing(rel_diff_F)
if r(N) {
	local n = r(N)
	quietly generate double abs_F = abs(rel_diff_F)
	quietly summarize abs_F
	display as text "  joint tests (`n'): largest relative difference in F = " %9.2e r(max)
	drop abs_F
}

* Bounds and descriptive rates.
import delimited using "$HEAT_REPO/data/aggregate/lee_bounds.csv", clear varnames(1) encoding("utf-8") asdouble
keep outcome_id trimming_basis trimming_share lower_bound upper_bound
rename (trimming_share lower_bound upper_bound) (paper_share paper_lower paper_upper)
tempfile lee
save `lee'
use "$HEAT_RL_OUT/lee_bounds.dta", clear
merge 1:1 outcome_id trimming_basis using `lee', nogenerate
generate double diff_lower = lower_bound - paper_lower
generate double diff_upper = upper_bound - paper_upper
list outcome_id trimming_basis trimming_share paper_share diff_lower diff_upper, noobs abbreviate(16)
import delimited using "$HEAT_REPO/data/aggregate/descriptives.csv", clear varnames(1) encoding("utf-8") stringcols(1 2 3) asdouble
rename value paper_value
tempfile desc
save `desc'
use "$HEAT_RL_OUT/descriptives.dta", clear
merge 1:1 table bin quantity using `desc', nogenerate
generate double diff = value - paper_value
quietly summarize diff
display as text "  descriptive rates by bin: largest |difference| = " %9.2e max(abs(r(min)), abs(r(max)))
