* Reproduce the tables and the numbers of the paper from the aggregate data in data/ (Stata 15 or later).
* From Stata: change to the folder that contains this file and type   do run.do
* or set the folder first:   global HEAT_REPO "C:/path/to/fitrec-heat-running"   and then   do "$HEAT_REPO/run.do"
* Results go to outputs/reproduced_stata/ (set global HEAT_OUT to write them elsewhere). No user-written packages needed.
* The figures are drawn in R (run.R).
args mode
version 15
clear all
set more off
set varabbrev off
if `"$HEAT_REPO"' == "" global HEAT_REPO `"`c(pwd)'"'
global HEAT_REPO = subinstr(`"$HEAT_REPO"', "\", "/", .)
if "`mode'"=="source" {
    do "$HEAT_REPO/record_level/stata/run.do"
    exit
}
if !inlist("`mode'", "", "reference") {
    display as error "Usage: do run.do [source|reference]"
    exit 198
}
global HEAT_AGG "$HEAT_REPO/data/aggregate"
capture confirm file "$HEAT_REPO/scripts/stata/tools.do"
if _rc {
	display as error "Run this file from the replication folder or set global HEAT_REPO to that folder."
	exit 601
}
if `"$HEAT_OUT"' == "" global HEAT_OUT "$HEAT_REPO/outputs/reproduced_stata"
capture mkdir "$HEAT_REPO/outputs"
capture mkdir "$HEAT_OUT"
capture log close heat
log using "$HEAT_OUT/run_log.txt", text replace name(heat)

timer clear 1
timer on 1
quietly do "$HEAT_REPO/scripts/stata/tools.do"
foreach step in estimates tables text_numbers checks {
	display as text "Running `step'.do"
	quietly do "$HEAT_REPO/scripts/stata/`step'.do"
}
timer off 1
quietly timer list 1
display as text "Completed in " %4.0f r(t1) " seconds. Tables, estimates and checks are in $HEAT_OUT"
if !$HEAT_CHECKS_OK {
	display as error "Some reproduced values differ from the paper; see $HEAT_OUT/validation"
	log close heat
	exit 9
}
log close heat
