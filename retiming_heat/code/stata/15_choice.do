* The choice of the start time: how many degrees weigh as much as a less frequent start.
*   1. conditional logit of the start among 34 half-hour starts, by type of day and pooled over all days;
*   2. bounds on the weight of the distance to the routine that follow from each choice (revealed preference).
* Terms: cool = minus the temperature of the alternative, near = minus the distance to the nearest routine start (hours),
* logfreq = log of the frequency of the start in the routine, and indicators of the clock hour.

run "$HEAT_REPO/code/stata/choice_functions.do"

mata:
void ch_logit(string scalar group, real colvector use)
{
    external real matrix CH_T, CH_D, CH_F, CH_X
    real matrix cool, near, freq, Z, V
    real colvector y, r, b
    real rowvector fit
    pointer(real matrix) rowvector X
    real scalar k, m
    string scalar id
    string rowvector names
    cool = -CH_T[use,]; near = -CH_D[use,]; freq = ln(CH_F[use,] :+ 1e-3)
    y = ch_chosen(CH_X[use, 3]); r = CH_X[use, 1]
    names = ("cool", "near", "logfreq"); X = (&cool, &near, &freq); V = .; fit = .
    for (m = 1; m <= 4; m++) {
        Z = (m == 4 ? ch_hours(y) : J(34, 0, .))
        b = ch_fit(X[|1 \ min((m, 3))|], Z, y, r, V, fit)
        id = "logit/" + group + "/" + strofreal(m) + "/"
        for (k = 1; k <= min((m, 3)); k++) ch_add(id + names[k], k, b, V, fit)
        he_add(id + "pseudo_r2", (fit[2], ., ., ., ., fit[3], fit[4]))
        ch_number(id + "loglik", fit[1])
        if (m > 1) he_add(id + "kappa", (b[2]/b[1], ., ch_fieller(b[2], b[1], V[2,2], V[1,1], V[2,1], invttail(fit[4] - 1, 0.025))))
    }
}

// all days: taste for a cooler start by bin of the daily maximum
void ch_pooled(real colvector use)
{
    external real matrix CH_T, CH_D, CH_F, CH_X
    pointer(real matrix) rowvector X
    real matrix near, freq, Z, V, T
    real colvector y, b, bin, d
    real rowvector fit
    real scalar k, q, se
    string rowvector names
    names = ("lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus")
    T = CH_T[use,]; d = CH_X[use, 2]
    bin = J(rows(T), 1, 1)
    for (k = 0; k <= 30; k = k + 5) bin = bin + (d :>= k)
    X = J(1, 10, NULL)
    for (k = 1; k <= 8; k++) X[k] = &(-T:*(bin :== k))
    near = -CH_D[use,]; freq = ln(CH_F[use,] :+ 1e-3); X[9] = &near; X[10] = &freq
    y = ch_chosen(CH_X[use, 3]); Z = ch_hours(y); V = .; fit = .
    b = ch_fit(X, Z, y, CH_X[use, 1], V, fit)
    for (k = 1; k <= 8; k++) ch_add("logit/pooled/5/cool_" + names[k], k, b, V, fit)
    ch_add("logit/pooled/5/near", 9, b, V, fit); ch_add("logit/pooled/5/logfreq", 10, b, V, fit)
    for (k = 6; k <= 8; k++) {
        se = sqrt(V[k,k] + V[5,5] - 2*V[k,5])
        he_add("logit/pooled/5/cool_" + names[k] + "_minus_15_20", (he_ci(b[k] - b[5], se, fit[4] - 1), fit[3], fit[4]))
    }
    q = invttail(fit[4] - 1, 0.025)
    he_add("logit/pooled/5/degrees_equal_to_halving_the_routine_frequency_hot", (b[10]*ln(2)/b[8], .,
        ch_fieller(b[10]*ln(2), b[8], V[10,10]*ln(2)^2, V[8,8], V[10,8]*ln(2), q), ., fit[3], fit[4]))
    he_add("logit/pooled/5/pseudo_r2", (fit[2], ., ., ., ., fit[3], fit[4]))
    ch_number("logit/pooled/5/loglik", fit[1]); ch_number("logit/pooled/5/runs", fit[3]); ch_number("logit/pooled/5/runners", fit[4])
}

real colvector ch_group(string scalar group)
{
    external real matrix CH_X
    real colvector t
    t = CH_X[,2]
    if (group == "hot_30plus") return((t :>= 30) :& (t :< .))
    if (group == "warm_25_30") return((t :>= 25) :& (t :< 30))
    return((t :>= 10) :& (t :< 25))
}

// first value of x (sorted) whose cumulative weight reaches the share q of the total
real scalar ch_quantile(real colvector x, real colvector w, real scalar q)
{
    real colvector c
    c = runningsum(w)
    if (!rows(c)) return(.)
    if (c[rows(c)] <= 0) return(.)
    return(x[sum(c :< q*c[rows(c)]) + 1])
}

// Statistics of the revealed-preference bounds of one type of day, with intervals from a bootstrap of runners.
void ch_bounds(string scalar group, real scalar draws)
{
    external real matrix CH_T, CH_D, CH_X
    struct he_grp scalar A
    real matrix T, D, N, W, S, B
    real colvector use, tobs, thab, dobs, lb, ub, tomin, tmin, dmin, on, off, fin, r, gap, mult, o, x, w
    real rowvector q
    real scalar n, i, j, k, G
    string rowvector names
    use = selectindex(ch_group(group) :& CH_X[,7]); n = rows(use)
    T = CH_T[use,]; D = CH_D[use,]; tobs = CH_X[use, 4]; thab = CH_X[use, 5]; dobs = CH_X[use, 6]
    // lower bound: gain in temperature per hour at starts at least one hour farther from the routine than the chosen one;
    // upper bound: the same at starts at least half an hour closer, and at the coolest routine start
    S = editvalue((D :>= dobs :+ 1), 0, .)
    lb = rowmax((rowmax((tobs :- T):/(D :- dobs):*S), J(n, 1, 0)))
    S = editvalue((D :<= dobs :- 0.5), 0, .)
    ub = rowmin((rowmin((T :- tobs):/(dobs :- D):*S), (thab - tobs):/dobs:*editvalue(dobs :>= 0.5, 0, .)))
    tmin = rowmin(T); dmin = J(n, 1, .)
    for (j = 34; j >= 1; j--) {
        o = T[,j] :== tmin
        dmin = editmissing(dmin, 0):*(o :== 0) + D[,j]:*o
    }
    tomin = editvalue(dmin :>= dobs :+ 1, 0, .):*(tobs - tmin):/(dmin - dobs)
    tomin = tomin:*(tomin :> 0)
    tmin = rowmin((tmin, tobs)); gap = tobs - tmin
    on = dobs :<= 0.5; off = 1 :- on; fin = off:*(ub :< .)
    // means as ratios of sums: numerator and denominator of each statistic
    names = ("share_on_slot", "fixed_lb_mean_on_slot", "share_on_slot_forgoing_5_or_more", "share_on_slot_at_coolest_routine",
             "hours_to_coolest_mean_on_slot", "share_off_slot_cooler_than_coolest_routine", "share_off_slot_ub_negative",
             "share_not_rationalised_by_any_kappa", "mean_relief_forgone_all",
             "fixed_lb_p25_on_slot", "fixed_lb_median_on_slot", "fixed_lb_p75_on_slot", "kappa_lb_tomin_median_on_slot")
    N = on, gap:*on, (gap :>= 5):*on, (tobs - thab :<= 0.1):*on, (dmin - dobs):*on, (thab :> tobs):*off, (ub :< 0):*fin,
        (lb :> ub), gap
    W = J(n, 1, 1), on, on, on, on, off, fin, J(n, 1, 1), J(n, 1, 1)
    A = he_group(CH_X[use, 1]); r = A.id; G = A.G
    T = panelsum(N, A.P); D = panelsum(W, A.P)
    // order of the runs by the variables with quantiles
    i = sum(on); x = selectindex(on); x = x[order(gap[x], 1)]
    o = selectindex(on :& (tomin :< .)); o = o[order(tomin[o], 1)]
    B = J(draws + 1, 13, .)
    for (k = 0; k <= draws; k++) {
        mult = (k ? he_draw(G) : J(G, 1, 1))
        B[k + 1, 1..9] = quadcross(mult, T):/quadcross(mult, D)
        w = mult[r]
        q = (0.25, 0.5, 0.75)
        for (j = 1; j <= 3; j++) B[k + 1, 9 + j] = ch_quantile(gap[x], w[x], q[j])
        B[k + 1, 13] = ch_quantile(tomin[o], w[o], 0.5)
    }
    for (j = 1; j <= 13; j++) {
        x = B[|2, j \ draws + 1, j|]
        q = th_quantile(select(x, x :< .), (0.025, 0.975))
        he_add("preference/" + group + "/" + names[j], (B[1, j], ., q, ., n, G))
    }
}

void ch_run(real scalar draws)
{
    external real matrix CH_X
    real colvector inside
    string rowvector groups
    real scalar i
    inside = CH_X[,7] :& (abs(CH_X[,3] - (270 :+ 30*ch_chosen(CH_X[,3]))) :<= 15)
    groups = ("hot_30plus", "warm_25_30", "mild_10_25")
    for (i = 1; i <= 3; i++) ch_logit(groups[i], selectindex(inside :& ch_group(groups[i])))
    ch_pooled(selectindex(inside :& (CH_X[,2] :< .)))
    for (i = 1; i <= 3; i++) ch_bounds(groups[i], draws)
}
end
set seed 20261210
mata: ch_run(999)
heat_save choice
