* Replication files for "How much heat does retiming exercise avoid? Evidence from recreational runners".
*
* Run from the folder of this file:                do run.do
* Tables and figures from the published estimates: do run.do published      (no private data needed)
* Some of the steps, by number:                    do run.do "03 04 06"
* The full run needs the private inputs described in data/README.md. Set their location here or before calling the file.

version 15
args what
if "`what'" == "" local what all
clear all
set more off
set linesize 160

* ---------------------------------------------------------------- paths (edit if the inputs are not in data/private)
* global HEAT_PANELS   "..."      folder of sessions.dta, runner_days.dta, runner_weeks.dta, clock_zones.dta, clock_changes.dta
* global HEAT_HOURLY   "..."      hourly ERA5-Land air temperature and dew point (.npz)
* global HEAT_WBGT     "..."      hourly wind, pressure and solar radiation (.npz)
* global HEAT_COUNTRY  "..."      country of each grid cell (.csv)
* global HEAT_ALLSPORT "..."      weekly minutes by sport (.csv)
* global HEAT_WORK     "..."      folder for the private work files (default: data/work)
* global HEAT_RSCRIPT  "..."      Rscript executable, if it is not on the path; R prepares the hourly inputs and draws the figures
if `"$HEAT_REPO"' == "" global HEAT_REPO `"`c(pwd)'"'
capture confirm file "$HEAT_REPO/paths.do"
if !_rc do "$HEAT_REPO/paths.do"

local code "$HEAT_REPO/code/stata"
if "`what'" == "all" local what 01 03 04 05 06 07 08 09 10 11 12 13 14 15 16 17 18 19
global HEAT_TABLES_FROM output
if "`what'" == "published" {
    global HEAT_TABLES_FROM published
    local what 17 19
}
if `"$HEAT_RSCRIPT"' == "" global HEAT_RSCRIPT Rscript

* ---------------------------------------------------------------- hourly inputs (R)
do "`code'/00_setup.do"
if strpos(" `what' ", " 01 ") {
    file open paths using "$HEAT_WORK/paths.txt", write text replace
    file write paths "panels=$HEAT_PANELS" _n "hourly=$HEAT_HOURLY" _n "wbgt=$HEAT_WBGT" _n "work=$HEAT_WORK" _n
    file close paths
    heat_r 01_inputs.R "$HEAT_WORK/paths.txt"
    foreach file in run_times hourly_air hourly_wbgt {
        confirm file "$HEAT_WORK/`file'.dta"
    }
}

* ---------------------------------------------------------------- analyses
* The second round repeats, with days of 15 to 20 C as the comparison days, the analyses that the paper reports for them.
timer clear
foreach ref in 10_25 15_20 {
    global HEAT_REF `ref'
    do "`code'/00_setup.do"
    do "`code'/01_engine.do"
    do "`code'/02_thermal.do"
    foreach file in 03_prepare 04_counterfactual 05_timing_participation 06_routine 07_selection 08_descriptives ///
        09_time_of_day 10_take_up 11_routine_year 12_clock_changes 13_climate_balance 14_wbgt 15_choice 16_nonlinear {
        local n = substr("`file'", 1, 2)
        if !strpos(" `what' ", " `n' ") continue
        if "`ref'" == "15_20" & !inlist("`n'", "03", "05", "06", "07", "09", "14") continue
        display as text _n "---------------- `file', comparison days `ref', $S_TIME"
        timer on `=real("`n'")'
        do "`code'/`file'.do"
        timer off `=real("`n'")'
    }
}
global HEAT_REF 10_25
do "`code'/00_setup.do"

* ---------------------------------------------------------------- tables, comparison with the published estimates, figures (R)
if strpos(" `what' ", " 17 ") do "`code'/17_tables.do"
if strpos(" `what' ", " 18 ") do "`code'/18_compare.do"
if strpos(" `what' ", " 19 ") {
    heat_r 02_figures.R "$HEAT_REPO" $HEAT_TABLES_FROM
    if r(ran) confirm file "$HEAT_REPO/output/figures/figure_bounds.pdf"
}
timer list
