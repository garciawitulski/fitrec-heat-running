* The routine counterfactual: temperature that each run met and would have met at the runner's routine start times.
*
* Routine of a run = start times of the runner's runs on earlier days with a maximum of 10 to 25 C and the same type of day
* (weekday or weekend). At least five are needed. The main definition is seasonal: runs of any year within 45 days of the
* same day of the year. Alternatives: the previous 365 days; the same with days of 15 to 20 C; the same without the
* distinction of weekends; the runner's whole history; the most frequent hour of the previous 365 days.
* The range of 10 to 25 C belongs to the definition of the routine and does not change with the comparison days.
*
* Every temperature uses the weather of the day of the run and the duration of the run; variables ending in _fd and _fd_s use
* instead the median duration of the routine runs, the same for all start times of a run.
*
* Output in the private work folder: measures.dta (one row per run), grid.dta (temperature at the 34 starts of the grid, runs
* with a seasonal routine), routine.dta (one row per run and routine start) and eligible.dta (one row per runner-day).

use session_id runner day weekend day_max_c start_minutes_local duration_minutes sunrise_h sunset_h at_usual_cell ///
    using "$HEAT_WORK/runs.dta", clear
quietly merge 1:1 session_id using "$HEAT_WORK/run_times.dta", assert(match) nogenerate
sort runner day start_minutes_local session_id

mata:
void th_measures(string scalar work)
{
    struct th_series scalar S, A
    real matrix X, P, T, D, L, G, r, feas, mo, ev
    real colvector runner, day, weekend, tmax, start, dur, rise, set, noon, base, block, yday, mild, d, w, m, y, s, l, tm, o
    real colvector past, same, use, tt, th, tr, g, hours, count, pos
    real colvector t_obs, t_min_grid, t_max_grid, t_hab_main, t_habmin_main, n_ref_main, t_hab_ref1520, t_hab_noday
    real colvector t_hab_season, t_habmin_season, n_ref_season, t_hab_allhist, t_hab_modal
    real colvector dur_hab, t_obs_fd, t_hab_fd, t_min_fd, t_max_fd, hab_rank, at_slot, q10, med, q90
    real colvector dur_hab_s, t_obs_fd_s, t_hab_fd_s, t_min_fd_s, t_max_fd_s, hab_rank_s, at_slot_s, q10_s, med_s, q90_s
    real colvector n_morn, n_eve, t_morn_fd, t_eve_fd, t_obs_lin, t_hab_lin, t_min_lin, t_obs_at, t_hab_at, t_min_at, t_min_day
    real colvector b_nref, b_med, b_spread, b_early, b_late, b_dur, b_tobs, b_daymax, b_age, none
    pointer(real matrix) colvector R
    real scalar n, j, p, a, z, k, i, dh, to, e
    real rowvector q, hr

    X = st_data(., ("runner","day","weekend","day_max_c","start_minutes_local","duration_minutes","sunrise_h","sunset_h",
                    "noon_utc","base_utc","block"))
    runner = X[,1]; day = X[,2]; weekend = X[,3]; tmax = X[,4]; start = X[,5]; dur = X[,6]
    rise = X[,7]*60; set = X[,8]*60; noon = X[,9]; base = X[,10]; block = X[,11]
    n = rows(X); X = .
    yday = doy(day)
    mild = (tmax :>= 10) :& (tmax :< 25)

    T = th_hours(work + "/hourly_air.dta", "t", 72)
    D = th_hours(work + "/hourly_air.dta", "d", 72)
    S = th_build(T)
    // apparent temperature in the shade without wind (Steadman), from air temperature and dew point
    A = th_build(T + 0.33*6.105*exp(17.27*D:/(237.7 :+ D)) :- 4)
    D = .
    g = th_grid()

    none = J(n, 1, .)
    t_obs = t_min_grid = t_max_grid = t_hab_main = t_habmin_main = n_ref_main = t_hab_ref1520 = t_hab_noday = none
    t_hab_season = t_habmin_season = n_ref_season = t_hab_allhist = t_hab_modal = none
    dur_hab = t_obs_fd = t_hab_fd = t_min_fd = t_max_fd = hab_rank = at_slot = q10 = med = q90 = none
    dur_hab_s = t_obs_fd_s = t_hab_fd_s = t_min_fd_s = t_max_fd_s = hab_rank_s = at_slot_s = q10_s = med_s = q90_s = none
    n_morn = n_eve = t_morn_fd = t_eve_fd = t_obs_lin = t_hab_lin = t_min_lin = t_obs_at = t_hab_at = t_min_at = none
    t_min_day = b_nref = b_med = b_spread = b_early = b_late = b_dur = b_tobs = b_daymax = b_age = none
    G = J(n, 34, .)
    R = J(n, 1, NULL)

    // ---- at the observed start and over the grid of feasible starts
    for (j = 1; j <= n; j++) {
        t_obs[j] = th_mean(S, block[j], noon[j], base[j], start[j], dur[j])
        tt = th_mean(S, block[j], noon[j], base[j], g, dur[j])
        t_min_grid[j] = min(tt); t_max_grid[j] = max(tt)
        G[j,] = tt'
        // starts of the grid with the whole run between sunrise and sunset
        if (rise[j] < . & set[j] < .) {
            feas = selectindex((g :>= rise[j]) :& ((g :+ dur[j]) :<= set[j]) :& (tt :< .))
            if (length(feas)) t_min_day[j] = min(tt[feas])
        }
        // linear interpolation between hours, and apparent temperature
        hr = T[block[j],]
        t_obs_lin[j] = th_linear(hr, noon[j], base[j], start[j], dur[j])
        t_min_lin[j] = min(th_linear(hr, noon[j], base[j], g, dur[j]))
        t_obs_at[j] = th_mean(A, block[j], noon[j], base[j], start[j], dur[j])
        t_min_at[j] = min(th_mean(A, block[j], noon[j], base[j], g, dur[j]))
    }

    // ---- at the routine start times, runner by runner
    P = panelsetup(runner, 1)
    for (p = 1; p <= rows(P); p++) {
        a = P[p,1]; z = P[p,2]
        d = day[|a\z|]; w = weekend[|a\z|]; m = mild[|a\z|]; y = yday[|a\z|]; s = start[|a\z|]; l = dur[|a\z|]; tm = tmax[|a\z|]
        o = t_obs[|a\z|]
        for (j = a; j <= z; j++) {
            past = (d :< day[j]) :& m
            same = past :& (w :== weekend[j])

            // main alternative: previous 365 days, same type of day
            r = selectindex(same :& (d :>= day[j] - 365))
            if (length(r) >= 5) {
                use = s[r]
                tr = th_mean(S, block[j], noon[j], base[j], use, dur[j])
                if (!missing(tr)) {
                    t_hab_main[j] = mean(tr); t_habmin_main[j] = min(tr); n_ref_main[j] = rows(r)
                    // most frequent start hour (the earliest in a tie), at the half hour
                    hours = floor(use/60); count = J(24, 1, 0)
                    for (i = 1; i <= rows(hours); i++) count[hours[i] + 1] = count[hours[i] + 1] + 1
                    i = selectindex(count :== max(count))[1]
                    t_hab_modal[j] = th_mean(S, block[j], noon[j], base[j], (i - 1)*60 + 30, dur[j])
                    t_hab_lin[j] = th_full(th_linear(T[block[j],], noon[j], base[j], use, dur[j]))
                    t_hab_at[j] = th_full(th_mean(A, block[j], noon[j], base[j], use, dur[j]))
                    if (t_obs[j] < .) hab_rank[j] = mean(tr :> t_obs[j] + 0.05) + 0.5*mean(abs(tr :- t_obs[j]) :<= 0.05)
                }
                dh = th_median(l[r]); dur_hab[j] = dh
                t_obs_fd[j] = th_mean(S, block[j], noon[j], base[j], start[j], dh)
                th = th_mean(S, block[j], noon[j], base[j], use, dh)
                t_hab_fd[j] = th_full(th)
                tt = th_mean(S, block[j], noon[j], base[j], g, dh)
                t_min_fd[j] = min(tt); t_max_fd[j] = max(tt)
                at_slot[j] = min(abs(use :- start[j])) <= 30
                q = th_quantile(use, (0.1, 0.5, 0.9)); q10[j] = q[1]; med[j] = q[2]; q90[j] = q[3]
                // runners who use both a morning window (before 12:00) and an evening window (from 16:00)
                mo = selectindex(use :< 720); ev = selectindex(use :>= 960)
                n_morn[j] = length(mo); n_eve[j] = length(ev)
                if (length(mo) >= 2 & length(ev) >= 2) {
                    if (!missing(th[mo]) & !missing(th[ev])) {
                        t_morn_fd[j] = mean(th[mo]); t_eve_fd[j] = mean(th[ev])
                    }
                }
            }
            // the same with reference days of 15 to 20 C
            r = selectindex(same :& (d :>= day[j] - 365) :& (tm :>= 15) :& (tm :< 20))
            if (length(r) >= 5) t_hab_ref1520[j] = th_full(th_mean(S, block[j], noon[j], base[j], s[r], dur[j]))
            // weekdays and weekends together
            r = selectindex(past :& (d :>= day[j] - 365))
            if (length(r) >= 5) t_hab_noday[j] = th_full(th_mean(S, block[j], noon[j], base[j], s[r], dur[j]))
            // whole history, before and after, without the three days around the run
            r = selectindex(m :& (w :== weekend[j]) :& (abs(d :- day[j]) :> 3))
            if (length(r) >= 5) t_hab_allhist[j] = th_full(th_mean(S, block[j], noon[j], base[j], s[r], dur[j]))

            // main definition: earlier runs within 45 days of the same day of the year, any year, same type of day
            r = selectindex(same :& (th_circular(y, yday[j]) :<= 45))
            if (length(r) < 5) continue
            use = s[r]; n_ref_season[j] = rows(r)
            tr = th_mean(S, block[j], noon[j], base[j], use, dur[j])
            R[j] = &(use, tr)
            if (!missing(tr)) {
                t_hab_season[j] = mean(tr); t_habmin_season[j] = min(tr)
                if (t_obs[j] < .) hab_rank_s[j] = mean(tr :> t_obs[j] + 0.05) + 0.5*mean(abs(tr :- t_obs[j]) :<= 0.05)
            }
            dh = th_median(l[r]); dur_hab_s[j] = dh
            t_obs_fd_s[j] = th_mean(S, block[j], noon[j], base[j], start[j], dh)
            t_hab_fd_s[j] = th_full(th_mean(S, block[j], noon[j], base[j], use, dh))
            tt = th_mean(S, block[j], noon[j], base[j], g, dh)
            t_min_fd_s[j] = min(tt); t_max_fd_s[j] = max(tt)
            at_slot_s[j] = min(abs(use :- start[j])) <= 30
            q = th_quantile(use, (0.1, 0.5, 0.9)); q10_s[j] = q[1]; med_s[j] = q[2]; q90_s[j] = q[3]
            // characteristics of the routine and of the runs that define it
            b_nref[j] = rows(r); b_med[j] = q[2]; b_spread[j] = q[3] - q[1]
            b_early[j] = mean(use :< 540); b_late[j] = mean(use :>= 1140)
            b_dur[j] = dh; b_daymax[j] = mean(tm[r]); b_age[j] = mean(day[j] :- d[r])
            to = nonmissing(o[r]); if (to) b_tobs[j] = quadsum(o[r])/to
        }
    }

    st_store(., st_addvar("double", ("t_obs","t_min_grid","t_max_grid","t_hab_main","t_habmin_main","n_ref_main","t_hab_ref1520",
        "t_hab_noday","t_hab_season","t_habmin_season","n_ref_season","t_hab_allhist","t_hab_modal")),
        (t_obs, t_min_grid, t_max_grid, t_hab_main, t_habmin_main, n_ref_main, t_hab_ref1520,
        t_hab_noday, t_hab_season, t_habmin_season, n_ref_season, t_hab_allhist, t_hab_modal))
    st_store(., st_addvar("double", ("dur_hab","t_obs_fd","t_hab_fd","t_min_fd","t_max_fd","hab_rank","at_slot","q10","med","q90",
        "dur_hab_s","t_obs_fd_s","t_hab_fd_s","t_min_fd_s","t_max_fd_s","hab_rank_s","at_slot_s","q10_s","med_s","q90_s")),
        (dur_hab, t_obs_fd, t_hab_fd, t_min_fd, t_max_fd, hab_rank, at_slot, q10, med, q90,
        dur_hab_s, t_obs_fd_s, t_hab_fd_s, t_min_fd_s, t_max_fd_s, hab_rank_s, at_slot_s, q10_s, med_s, q90_s))
    st_store(., st_addvar("double", ("n_morn","n_eve","t_morn_fd","t_eve_fd","t_obs_lin","t_hab_lin","t_min_lin","t_obs_at","t_hab_at",
        "t_min_at","t_min_day","b_nref","b_med","b_spread","b_early","b_late","b_dur","b_tobs","b_daymax","b_age")),
        (n_morn, n_eve, t_morn_fd, t_eve_fd, t_obs_lin, t_hab_lin, t_min_lin, t_obs_at, t_hab_at,
        t_min_at, t_min_day, b_nref, b_med, b_spread, b_early, b_late, b_dur, b_tobs, b_daymax, b_age))

    // temperatures at the grid and at every routine start, runs with a seasonal routine
    st_store(., st_addvar("double", "g" :+ strofreal(1..34)), G)
    pos = selectindex(n_ref_season :< .)
    e = sum(n_ref_season[pos])
    L = J(e, 3, .); k = 0
    for (i = 1; i <= rows(pos); i++) {
        tt = J(rows(*R[pos[i]]), 1, pos[i])
        L[|k + 1, 1 \ k + rows(tt), 3|] = tt, *R[pos[i]]
        k = k + rows(tt)
    }
    stata("preserve")
    stata("quietly keep session_id")
    stata("quietly generate long owner = _n")
    stata(`"quietly save "$HEAT_WORK/_owner.dta", replace"')
    stata("clear")
    st_addobs(e)
    st_store(., st_addvar("double", ("owner", "start_ref", "t_ref")), L)
    stata(`"quietly merge m:1 owner using "$HEAT_WORK/_owner.dta", keep(match) nogenerate"')
    stata("drop owner")
    stata("sort session_id start_ref")
    stata(`"quietly save "$HEAT_WORK/routine.dta", replace"')
    stata("restore")
    stata(`"erase "$HEAT_WORK/_owner.dta""')
}

th_measures(st_global("HEAT_WORK"))
end

preserve
quietly keep if n_ref_season < .
keep session_id g1-g34
quietly save "$HEAT_WORK/grid.dta", replace
restore
drop g1-g34

* Heat avoided = temperature at the routine start times minus temperature met.
foreach v in main ref1520 noday season allhist modal {
    quietly generate double avoided_`v' = t_hab_`v' - t_obs
}
quietly {
    generate double gap_c = day_max_c - t_obs
    generate double gap_hab_season    = day_max_c - t_hab_season
    generate double relief_season     = t_hab_season - t_min_grid
    generate double relief_own_season = t_hab_season - t_habmin_season
    generate double obs_minus_min     = t_obs - t_min_grid
    generate double relief_available_grid = t_hab_main - t_min_grid
    foreach k in lin at {
        generate double avoided_`k' = t_hab_`k' - t_obs_`k'
        generate double relief_`k'  = t_hab_`k' - t_min_`k'
    }
    generate double relief_day = t_hab_main - t_min_day
    generate double unused_day = t_obs - t_min_day
    * first run of the runner's day, among all runs and among runs at the usual cell
    by runner day: generate byte first_of_day = _n == 1
    bysort runner day at_usual_cell (start_minutes_local session_id): generate byte first_usual = _n == 1 & at_usual_cell == 1
}
sort runner day start_minutes_local session_id
drop runner day weekend day_max_c start_minutes_local duration_minutes sunrise_h sunset_h at_usual_cell noon_utc base_utc
quietly save "$HEAT_WORK/measures.dta", replace

quietly count if t_hab_main < .
display as text "runs with a routine of the previous 365 days: " r(N)
quietly count if n_ref_season < .
display as text "runs with a seasonal routine: " r(N)
quietly count if t_hab_season < .
display as text "  and its temperature: " r(N)

* ---------------------------------------------------------------- runner-days on which the seasonal routine is observed
use runner day weekend day_max_c at_usual_cell using "$HEAT_WORK/runs.dta", clear
preserve
quietly keep if at_usual_cell == 1
quietly bysort runner day: keep if _n == 1
keep runner day
quietly generate byte run_usual = 100
tempfile usual
quietly save `usual'
restore
quietly keep if day_max_c >= 10 & day_max_c < 25
sort runner day
mata: REF = st_data(., ("runner", "day", "weekend"))
use runner day weekend using "$HEAT_WORK/days.dta", clear
sort runner day

mata:
void th_eligible(real matrix REF)
{
    real matrix X, P, Q, q
    real colvector ok, d, w, y, yday, who
    real scalar p, j
    X = st_data(., ("runner", "day", "weekend"))
    ok = J(rows(X), 1, 0); yday = doy(X[,2])
    P = panelsetup(X, 1); Q = panelsetup(REF, 1)
    who = REF[Q[,1], 1]
    for (p = 1; p <= rows(P); p++) {
        q = selectindex(who :== X[P[p,1], 1])
        if (!length(q)) continue
        d = REF[|Q[q,1], 2 \ Q[q,2], 2|]; w = REF[|Q[q,1], 3 \ Q[q,2], 3|]
        y = doy(d)
        for (j = P[p,1]; j <= P[p,2]; j++) {
            ok[j] = sum((d :< X[j,2]) :& (w :== X[j,3]) :& (th_circular(y, yday[j]) :<= 45)) >= 5
        }
    }
    st_store(., st_addvar("byte", "has_ref_season"), ok)
}
th_eligible(REF)
mata drop REF
end
drop weekend
quietly merge 1:1 runner day using `usual', keep(master match) nogenerate
quietly replace run_usual = 0 if missing(run_usual)
quietly save "$HEAT_WORK/eligible.dta", replace
quietly count if has_ref_season
display as text "runner-days with a seasonal routine: " r(N)
