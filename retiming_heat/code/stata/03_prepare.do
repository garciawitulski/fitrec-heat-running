* Analysis files: one row per run, per runner-day and per runner-week, with bins, controls and fixed effects.
* Input: the panels described in data/README.md. Output in the private work folder: runs.dta, days.dta and
* weeks.dta. Nothing here depends on the choice of comparison days: all eight bins are kept.

* ---------------------------------------------------------------- country of every weather grid cell
import delimited "$HEAT_COUNTRY", clear varnames(1) case(preserve) stringcols(_all) encoding("utf-8")
keep cell_10km country
quietly replace country = "" if country == "NA"
tempfile cells
quietly save `cells'

* ---------------------------------------------------------------- runs
use "$HEAT_PANELS/sessions.dta", clear
quietly merge 1:1 session_id using "$HEAT_PANELS/clock_zones.dta", keep(master match) nogenerate
quietly merge m:1 cell_10km using `cells', keep(master match) nogenerate
capture confirm string variable local_date
if _rc quietly generate long day = local_date
else quietly generate long day = daily(local_date, "YMD")
format day %td
quietly generate long runner = runner_id
quietly generate byte month = month(day)
quietly generate int ym = ym(year(day), month(day))
heat_monday day monday
heat_place country cell_10km
heat_effects
heat_calendar
heat_bins day_max_c D
quietly generate byte modelled = !missing(a3_precip_mm)
quietly compress
sort runner day start_minutes_local session_id
quietly save "$HEAT_WORK/runs.dta", replace
quietly count
display as text "runs: " r(N)

* country of each runner: the most frequent country of the runs at the usual cell (the first by name in a tie)
quietly keep if at_usual_cell == 1 & country != ""
contract runner country, freq(n)
quietly generate long order = -n
quietly bysort runner (order country): keep if _n == 1
keep runner country
tempfile usual
quietly save `usual'

* time of day of the runs of each runner and day: at least one run that starts in the window
use runner day start_hour using "$HEAT_WORK/runs.dta", clear
quietly {
    generate byte w_before_09 = start_hour < 9
    generate byte w_09_12     = start_hour >= 9 & start_hour < 12
    generate byte w_12_17     = start_hour >= 12 & start_hour < 17
    generate byte w_17_19     = start_hour >= 17 & start_hour < 19
    generate byte w_19_after  = start_hour >= 19
}
collapse (max) w_*, by(runner day)
tempfile windows
quietly save `windows'

* ---------------------------------------------------------------- runner-days
use "$HEAT_PANELS/runner_days.dta", clear
capture confirm string variable date_key
if _rc quietly generate long day = date_key
else quietly generate long day = daily(date_key, "YMD")
format day %td
quietly generate long runner = runner_id
quietly merge m:1 runner using `usual', keep(master match) nogenerate
quietly merge 1:1 runner day using `windows', keep(master match) nogenerate
quietly {
    foreach w in before_09 09_12 12_17 17_19 19_after {
        replace w_`w' = 0 if missing(w_`w')
        replace w_`w' = 100*w_`w'
    }
    generate byte w_09_19 = max(w_09_12, w_12_17, w_17_19)
    generate byte w_ends  = max(w_before_09, w_19_after)
    * outcomes in percentage points
    generate byte same_day_run     = 100*run
    generate byte any_recorded_run = 100*run_any_recorded
    generate byte outdoor_cycling  = 100*sport_outdoor_cycling
    generate byte any_workout      = 100*sport_any_sport
    generate byte indoor_any       = 100*sport_indoor_all
    generate byte month = month(day)
    generate int ym = ym(year(day), month(day))
    generate str20 code = string(runner)
}
heat_monday day monday
heat_place country code
heat_effects
heat_calendar
heat_bins day_max_c D
quietly generate byte modelled = !missing(a3_precip_mm, day_max_c)
drop code
quietly compress
sort runner day
quietly save "$HEAT_WORK/days.dta", replace
quietly count
display as text "runner-days: " r(N)

* ---------------------------------------------------------------- runner-weeks (seasonal terms on the Thursday)
import delimited "$HEAT_ALLSPORT", clear varnames(1) case(preserve) stringcols(2)
rename (minutes_*) (sp_minutes_*)
tempfile sports
quietly save `sports'

use "$HEAT_PANELS/runner_weeks.dta", clear
quietly merge 1:1 runner_id week using `sports', keep(master match) nogenerate
quietly generate long runner = runner_id
quietly merge m:1 runner using `usual', keep(master match) nogenerate
rename (wbin_*) (D*)
rename minutes weekly_minutes
rename (sp_minutes_*) (minutes_*)
quietly {
    generate byte month = real(substr(year_month, 6, 2))
    generate int ym = ym(real(substr(year_month, 1, 4)), month)
    egen long monday = group(week)
    generate str20 code = string(runner)
}
heat_place country code
heat_effects
heat_calendar
quietly generate byte modelled = days_a3_precip_mm == 7 & !missing(a3_precip_mm)
drop code
quietly compress
sort runner week
quietly save "$HEAT_WORK/weeks.dta", replace
quietly count
display as text "runner-weeks: " r(N)
