* Paths, comparison days, temperature bins, controls and fixed effects shared by every do-file.
* run.do sets the globals of the inputs; the defaults below look for them in data/private.

version 15
set more off
set varabbrev off
set matsize 800

if `"$HEAT_REPO"' == "" global HEAT_REPO `"`c(pwd)'"'
global HEAT_REPO = subinstr(`"$HEAT_REPO"', "\", "/", .)
foreach g in PANELS HOURLY WBGT COUNTRY ALLSPORT WORK {
    global HEAT_`g' = subinstr(`"${HEAT_`g'}"', "\", "/", .)
}
if "$HEAT_PANELS"   == "" global HEAT_PANELS   "$HEAT_REPO/data/private"
if "$HEAT_HOURLY"   == "" global HEAT_HOURLY   "$HEAT_REPO/data/private/hourly_era5_land.npz"
if "$HEAT_WBGT"     == "" global HEAT_WBGT     "$HEAT_REPO/data/private/wbgt_inputs_hourly.npz"
if "$HEAT_COUNTRY"  == "" global HEAT_COUNTRY  "$HEAT_REPO/data/private/cell_country.csv"
if "$HEAT_ALLSPORT" == "" global HEAT_ALLSPORT "$HEAT_REPO/data/private/weekly_allsport.csv"

* Private work files (one row per run, day or week): never distributed.
if `"$HEAT_WORK"' == "" global HEAT_WORK "$HEAT_REPO/data/work"
capture mkdir "$HEAT_WORK"

* Comparison days of every regression: daily maximum of 10 to 25 C (main) or of 15 to 20 C (robustness).
if "$HEAT_REF" == "" global HEAT_REF "10_25"
if "$HEAT_REF" == "10_25" {
    global HEAT_LO 10
    global HEAT_HI 25
    global HEAT_BINS "Dlt0 D0_5 D5_10 D25_30 D30plus"
    global HEAT_OUT "$HEAT_REPO/output"
}
else if "$HEAT_REF" == "15_20" {
    global HEAT_LO 15
    global HEAT_HI 20
    global HEAT_BINS "Dlt0 D0_5 D5_10 D10_15 D20_25 D25_30 D30plus"
    global HEAT_OUT "$HEAT_REPO/output/comparison_days_15_20"
}
else {
    display as error "HEAT_REF must be 10_25 or 15_20"
    exit 198
}
global HEAT_EST "$HEAT_OUT/estimates"
capture mkdir "$HEAT_REPO/output"
capture mkdir "$HEAT_OUT"
capture mkdir "$HEAT_EST"

* Controls of the four columns of the ladder: (1) none; (2) season, weekday and precipitation; (3) as (2) with runner
* effects; (4) as (3) with calendar-year indicators. HEAT_Z4 enters every specification with other fixed effects.
global HEAT_SEASON "season_sin1 season_cos1 season_sin2 season_cos2"
global HEAT_YEARS  "year_2007 year_2008 year_2009 year_2010 year_2011 year_2012 year_2013 year_2014 year_2015 year_2016"
global HEAT_DOW    "dow_2 dow_3 dow_4 dow_5 dow_6 dow_7"
global HEAT_Z2 "$HEAT_SEASON $HEAT_DOW a3_precip_mm"
global HEAT_Z4 "$HEAT_Z2 $HEAT_YEARS"

* Fixed effects by name of the specification.
global FE_c4                  "runner"
global FE_runner_month        "runner_month"
global FE_runner_ym           "runner_ym"
global FE_country_ym          "runner country_ym"
global FE_country_week        "runner country_week"
global FE_runner_ym_country_week "runner_ym country_week"
global HEAT_FES "c4 runner_month country_ym country_week runner_ym"

* Indicators of the 5 C bins of a daily maximum, closed on the left: <prefix>lt0, 0_5, ..., 25_30, 30plus.
capture program drop heat_bins
program define heat_bins
    args t prefix
    quietly {
        generate byte `prefix'lt0 = `t' < 0 if !missing(`t')
        forvalues a = 0(5)25 {
            local b = `a' + 5
            generate byte `prefix'`a'_`b' = `t' >= `a' & `t' < `b' if !missing(`t')
        }
        generate byte `prefix'30plus = `t' >= 30 if !missing(`t')
    }
end

* Weekday indicators (the lowest code is left out; they are always named dow_2 to dow_7) and year indicators.
capture program drop heat_calendar
program define heat_calendar
    quietly {
        capture confirm variable dow
        if !_rc {
            tempvar k
            egen byte `k' = group(dow)
            forvalues d = 2/7 {
                generate byte dow_`d' = `k' == `d'
            }
        }
        forvalues y = 2007/2016 {
            generate byte year_`y' = year == `y'
        }
    }
end

* Group codes of the fixed effects. Needs runner, place (code of the country), ym (month of the calendar) and monday (first
* day of the ISO week).
capture program drop heat_effects
program define heat_effects
    quietly {
        egen long runner_month = group(runner month)
        egen long runner_ym    = group(runner ym)
        egen long country_ym   = group(place ym)
        egen long country_week = group(place monday)
    }
end

* First day (Monday) of the ISO week of a date.
capture program drop heat_monday
program define heat_monday
    args day new
    quietly generate long `new' = `day' - mod(dow(`day') + 6, 7)
end

* Code of the place used by the country-level fixed effects: the country, or a code of its own where it is unknown.
capture program drop heat_place
program define heat_place
    args country fallback
    tempvar key
    quietly {
        generate str80 `key' = cond(`country' != "", "c " + `country', "u " + `fallback')
        egen long place = group(`key')
    }
end

* Runs an R script of code/R: heat_r script.R "argument" "argument" ...
* Stata for Windows ignores shell in batch mode; the command is then displayed, to be run by hand from a terminal.
capture program drop heat_r
program define heat_r, rclass
    gettoken script arguments : 0
    local command `""$HEAT_RSCRIPT" --vanilla "$HEAT_REPO/code/R/`script'"`arguments'"'
    return scalar ran = !("`c(os)'" == "Windows" & "`c(mode)'" == "batch")
    if return(ran) shell `command'
    else display as text `"Batch mode on Windows, run this from a terminal: `command'"'
end
