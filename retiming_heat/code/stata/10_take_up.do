* Does the change in timing grow with the relief on offer? Runs with a seasonal routine.
*
* Every temperature of this file uses the median duration of the routine runs, so that the profile of the day is the only
* source of variation. spread_s = warmest minus coolest start of the grid; outcomes: heat avoided, percentage of routine starts
* that would be warmer, start outside the 10th-90th percentiles of the routine starts, start more than 30 minutes away from
* every routine start, and distance to the median routine start in minutes. The slopes are allowed to differ below 25 C, from
* 25 to 30 C and from 30 C, with the distance of the maximum to the lower edge of the two top bins.

use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
quietly keep if modelled
sort runner day start_minutes_local session_id
quietly {
    generate double spread_s     = t_max_fd_s - t_min_fd_s
    generate double relief_s     = t_hab_fd_s - t_min_fd_s
    generate double avoided_fd_s = t_hab_fd_s - t_obs_fd_s
    generate double rank_s       = 100*hab_rank_s
    generate double left_s       = 100*(start_minutes_local < q10_s | start_minutes_local > q90_s) if q10_s < .
    generate double off_slot_s   = 100*(1 - at_slot_s)
    generate double dev_s        = abs(start_minutes_local - med_s)
    generate double spread_obs   = t_max_grid - t_min_grid
    generate double int_25       = (day_max_c - 25)*D25_30
    generate double int_30       = (day_max_c - 30)*D30plus
    generate double dew_30       = day_max_dew_c*D30plus
    foreach v in spread_s relief_s t_hab_fd_s {
        generate double `v'_25 = `v'*D25_30
        generate double `v'_30 = `v'*D30plus
    }
    generate byte used = !missing(avoided_season, spread_s, t_hab_fd_s, avoided_fd_s, rank_s, dev_s, left_s)
}
local outcomes avoided_fd_s rank_s left_s off_slot_s dev_s
local level t_hab_fd_s t_hab_fd_s_25 t_hab_fd_s_30

* slopes of the regressor x after a model with x, x_25 and x_30
capture program drop take_up_slopes
program define take_up_slopes
    args id outcomes x
    foreach y of local outcomes {
        heat_lc `id'/`y'/slope_below_25, terms("`y':`x' 1")
        heat_lc `id'/`y'/slope_25_30, terms("`y':`x' 1 `y':`x'_25 1")
        heat_lc `id'/`y'/slope_30plus, terms("`y':`x' 1 `y':`x'_30 1")
        heat_lc `id'/`y'/slope_30plus_minus_below_25, terms("`y':`x'_30 1")
    }
end

local x $HEAT_BINS spread_s spread_s_25 spread_s_30 int_25 int_30
heat_fit `outcomes' if used, x(`x') z($HEAT_Z4) fe(runner_ym)
take_up_slopes takeup/season_fd/fd_ry "`outcomes'" spread_s
foreach s in runner_ym c4 runner_month country_ym country_week runner_ym_country_week {
    local name = cond("`s'" == "runner_ym", "fd_thab_ry", "fd_thab_`s'")
    heat_fit `outcomes' if used, x(`x') z($HEAT_Z4 `level') fe(${FE_`s'})
    take_up_slopes takeup/season_fd/`name' "`outcomes'" spread_s
}
heat_fit `outcomes' if used & day_max_dew_c < ., x(`x') z($HEAT_Z4 `level' day_max_dew_c dew_30) fe(runner_ym)
take_up_slopes takeup/season_fd/fd_thab_ry_dew "`outcomes'" spread_s
heat_fit `outcomes' if used, x($HEAT_BINS relief_s relief_s_25 relief_s_30 int_25 int_30) z($HEAT_Z4 `level') fe(runner_ym)
take_up_slopes takeup/season_fd/relief_thab_ry "`outcomes'" relief_s
heat_fit `outcomes' if used, x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym)
foreach y of local outcomes {
    heat_lc takeup/season_fd/bins_only_ry/`y'/top_bin, terms("`y':D30plus 1")
    heat_mean takeup/season_fd/raw/`y'/mean_all if used, num(`y')
}

* one standard deviation, within runner, of the spread on days of 30 C or more; upper limit of the response to it
quietly bysort runner: egen double centre = mean(cond(used & D30plus, spread_s, .))
quietly generate double within = spread_s - centre
quietly summarize within if used & D30plus
scalar sd_spread = r(sd)
heat_add takeup/season_fd/raw/within_runner_sd_spread_hot/sd, est(sd_spread) n(r(N))
sort runner day start_minutes_local session_id
heat_fit `outcomes' if used, x(`x') z($HEAT_Z4 `level') fe(runner_ym)
foreach y of local outcomes {
    heat_coef `y':spread_s 1 `y':spread_s_30 1
    heat_add takeup/season_fd/fd_thab_ry/`y'/upper_95_one_sd, est(sd_spread*r(high))
}

* raw means by tercile and quintile of the spread (duration of the run) on days of 30 C or more
quietly generate byte hot = D30plus & !missing(avoided_season, relief_season, spread_obs)
foreach k in 3 5 {
    local label = cond(`k' == 3, "tercile", "quintile")
    quietly generate byte group = 1 if hot
    forvalues j = 1/`=`k' - 1' {
        mata: st_numscalar("cut", th_quantile(st_data(., "spread_obs", "hot"), `j'/`k'))
        quietly replace group = `j' + 1 if hot & spread_obs >= cut
    }
    forvalues j = 1/`k' {
        foreach v in spread_obs relief_season avoided_season {
            heat_mean takeup/`label'`j'/raw/`v'/mean if group == `j', num(`v')
        }
        heat_mean takeup/`label'`j'/raw/share_taken/ratio if group == `j', num(avoided_season) den(relief_season)
        heat_mean takeup/`label'`j'/raw/left_window/mean if group == `j', num(left_s)
    }
    drop group
}
heat_save take_up

* ---------------------------------------------------------------- morning or evening
* Runs that start before noon or from 16:00, of runners whose earlier runs on mild days include both windows. The choice of the
* morning is regressed on the difference between the temperatures of the two windows at the runner's usual times.
quietly keep if !missing(t_morn_fd, t_eve_fd) & (start_minutes_local < 720 | start_minutes_local >= 960)
quietly {
    generate double morning = 100*(start_minutes_local < 720)
    generate double dT      = t_eve_fd - t_morn_fd
    generate double dT_warm = dT*(day_max_c >= 25)
    generate double share_morn_ref = n_morn/(n_morn + n_eve)
}
foreach s in c4 country_week runner_ym {
    local z $HEAT_BINS $HEAT_Z4 share_morn_ref
    heat_fit morning, x(dT) z(`z') fe(${FE_`s'})
    heat_lc window/`s'/morning/slope_dT, terms("morning:dT 1")
    heat_fit morning, x(dT dT_warm) z(`z') fe(${FE_`s'})
    heat_lc window/`s'/morning/slope_dT_below25, terms("morning:dT 1")
    heat_lc window/`s'/morning/slope_dT_25plus, terms("morning:dT 1 morning:dT_warm 1")
    heat_fit morning, x(dT) z(`z' t_morn_fd) fe(${FE_`s'})
    heat_lc window/`s'/morning/slope_dT_tmorn_fixed, terms("morning:dT 1")
}
heat_save windows
