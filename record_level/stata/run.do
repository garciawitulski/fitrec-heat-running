* Record-level models and publication tables in Stata 15 or later; no user-written packages required.
* From Stata, change to the replication folder and type
*     do record_level/stata/run.do            (all models, then tables and publication checks)
*     do record_level/stata/run.do sessions   (one part: sessions, daily, lags, weekly, selection, render or compare)
* Inputs: the Stata files sessions.dta, runner_days.dta, runner_weeks.dta and recorded_runs.dta in data/record_level/
* (global HEAT_IN to read them elsewhere; see record_level/INPUTS.md). Results: outputs/record_level_stata/ (global HEAT_RL_OUT).
args part
version 15
clear all
set more off
if `"$HEAT_REPO"' == "" global HEAT_REPO `"`c(pwd)'"'
global HEAT_REPO = subinstr(`"$HEAT_REPO"', "\", "/", .)
capture confirm file "$HEAT_REPO/record_level/stata/00_setup.do"
if _rc {
	display as error "Run this file from the replication folder or set global HEAT_REPO to that folder."
	exit 601
}
quietly do "$HEAT_REPO/record_level/stata/00_setup.do"
foreach f in sessions runner_days runner_weeks recorded_runs {
	capture confirm file "$HEAT_IN/`f'.dta"
	if _rc {
		display as error "Input not found: $HEAT_IN/`f'.dta (see record_level/INPUTS.md)"
		exit 601
	}
}
local parts "sessions daily lags weekly selection render"
if "`part'" != "" local parts "`part'"
local files "sessions 01_sessions daily 02_daily lags 03_lags weekly 04_weekly selection 05_selection compare 06_compare render 07_render"
capture log close heat_rl
log using "$HEAT_RL_OUT/run_log_`=cond("`part'" == "", "all", "`part'")'.txt", text replace name(heat_rl)
foreach p of local parts {
	local pos : list posof "`p'" in files
	if `pos' == 0 {
		display as error "Unknown part `p'"
		exit 198
	}
	local file : word `= `pos' + 1' of `files'
	display as text _n "Part `p' (`file'.do), started $S_TIME"
	timer clear 1
	timer on 1
	do "$HEAT_REPO/record_level/stata/`file'.do"
	timer off 1
	quietly timer list 1
	display as text "Part `p' finished in " %6.0f r(t1) " seconds"
}
log close heat_rl
