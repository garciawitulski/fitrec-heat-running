* Compares the estimates of this run with those behind the published tables (data/published/estimates.csv), identifier by
* identifier. Bootstrap intervals and standard errors depend on random numbers and are reported apart.
* Output: $HEAT_REPO/output/comparison.csv and a summary by family on the screen.

local first = 1
foreach ref in 10_25 15_20 {
    local folder = cond("`ref'" == "10_25", "$HEAT_REPO/output/estimates", "$HEAT_REPO/output/comparison_days_15_20/estimates")
    local files : dir "`folder'" files "*.dta"
    foreach f of local files {
        if `first' use "`folder'/`f'", clear
        else append using "`folder'/`f'"
        if `first' quietly generate byte robust = .
        quietly replace robust = "`ref'" == "15_20" if missing(robust)
        local first = 0
    }
}
quietly replace id = "ref1520/" + id if robust == 1
drop robust
rename (estimate se ci_low ci_high p_value observations runners hot_runs hot_runs_var var_share) (=_new)
tempfile new
quietly save `new'
import delimited using "$HEAT_REPO/data/published/estimates.csv", clear varnames(1) case(preserve) asdouble
quietly merge 1:1 id using `new'
quietly generate str12 status = cond(_merge == 3, "both", cond(_merge == 1, "missing here", "not in tables"))
quietly drop if _merge == 2
quietly generate byte simulated = strpos(id, "bounds/") | strpos(id, "bootstrap") | strpos(id, "preference/")
* differences in units of the published standard error, or relative to the estimate where there is none
quietly generate double unit = cond(se < . & se > 0, se, max(abs(estimate), 1e-6))
quietly generate double d_estimate = abs(estimate_new - estimate)/unit
quietly generate double d_se       = abs(se_new - se)/unit
quietly generate double d_ci       = max(abs(ci_low_new - ci_low), abs(ci_high_new - ci_high))/unit
quietly generate double d_count    = 0
foreach v in observations runners hot_runs hot_runs_var {
    quietly replace d_count = max(d_count, abs(`v'_new - `v')) if `v' < . & `v'_new < .
}
* a published count of hot runs that this run does not produce makes the row different
quietly generate byte lost = 0
foreach v in hot_runs hot_runs_var {
    quietly replace lost = 1 if _merge == 3 & `v' < . & `v'_new >= .
}
quietly generate str40 family = substr(subinstr(id, "ref1520/", "ref1520 ", 1), 1, strpos(subinstr(id, "ref1520/", "ref1520 ", 1), "/") - 1)
quietly generate byte equal = _merge == 3 & (d_estimate < 1e-4 | estimate >= .) & d_count == 0 & !lost ///
    & (d_se < 1e-3 | d_se >= . | simulated)
display as text _n "Estimates equal to the published ones (tolerance 0.0001 standard errors; 0.001 for the standard error)"
table family, contents(n equal sum equal max d_estimate max d_se max d_count) format(%9.2g)
quietly count if _merge == 1
display as text "published estimates not produced in this run: " r(N)
gsort simulated equal id
export delimited id estimate estimate_new se se_new ci_low ci_low_new ci_high ci_high_new observations observations_new runners ///
    runners_new hot_runs hot_runs_new hot_runs_var hot_runs_var_new status simulated equal using "$HEAT_REPO/output/comparison.csv", replace
list id estimate estimate_new se se_new d_count if !equal & _merge == 3, noobs string(60) linesize(200)
