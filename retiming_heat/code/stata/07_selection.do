* Runs that do not take place on hot days: share of runs that heat removes, heat avoided net of the removal of the runs that
* the routine would place at the warmest hours, and bounds that need no assumption on which runs are removed.
*
* A share p of the runs is missing on days of 30 C or more. If the missing runs were those of the warmest routine hours, the
* runs that remain would show heat avoided although nobody changed the hour; if they were those of the coolest hours, the heat
* avoided would be understated. The bounds remove a share p of the routine starts of each hot run from the warm end (lower
* bound) or from the cool end (upper bound), as in Lee (2009). In the first version p is the same for every hot run; in the
* others it differs across runners in the least favourable way, given the total number of missing runs, without a limit on the
* share of one runner or with a limit of one half or one quarter; in the last it differs across runs.

* ---------------------------------------------------------------- 1. share of runs that heat removes
use "$HEAT_WORK/days.dta", clear
quietly merge 1:1 runner day using "$HEAT_WORK/eligible.dta", assert(match) nogenerate
quietly keep if modelled & has_ref_season
drop run
rename same_day_run run
keep runner day day_max_c run run_usual $HEAT_BINS $HEAT_Z4 runner_* country_*
sort runner day
local i = 0
foreach s in $HEAT_FES runner_ym_country_week {
    local ++i
    heat_fit run run_usual, x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`s'})
    foreach y in run run_usual {
        local id selection/with_season_reference/`y'/`s'
        quietly summarize `y' if day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI, meanonly
        scalar rate = r(mean)
        heat_coef `y':D30plus
        scalar share_`y'_`i'_point = max(0, -r(b))/rate
        scalar share_`y'_`i'_upper = max(0, -r(low))/rate
        local n = r(N)
        local g = r(runners)
        heat_lc `id'/effect_pp, terms("`y':D30plus 1")
        heat_add `id'/rate_ref_pct, est(rate) n(`n') runners(`g')
        heat_add `id'/share_point, est(share_`y'_`i'_point) n(`n') runners(`g')
        heat_add `id'/share_upper, est(share_`y'_`i'_upper) n(`n') runners(`g')
    }
}
quietly generate byte reference = day_max_c >= $HEAT_LO & day_max_c < $HEAT_HI
tempfile days
quietly save `days'

* ---------------------------------------------------------------- 2. heat avoided net of the missing runs
use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
quietly keep if modelled & avoided_season < .
keep session_id runner day day_max_c avoided_season first_of_day first_usual $HEAT_BINS $HEAT_Z4 runner_* country_*

* routine temperatures of the hot runs, from the warmest
preserve
quietly keep if D30plus
keep session_id
quietly merge 1:m session_id using "$HEAT_WORK/routine.dta", keep(match) nogenerate
gsort session_id -t_ref
mata: SEL_T = st_data(., "t_ref")
mata: SEL_P = panelsetup(st_data(., "session_id"), 1)
restore
quietly generate byte cold = !D30plus
sort cold session_id
quietly generate long hotrow = _n if D30plus
sort runner day session_id

capture mata: mata drop sel_*()
mata:
// Fall (row 1) and rise (row 2) of the mean of t, sorted from the warmest, when a mass q is removed from the warm or cool end.
real matrix sel_removed(real colvector t, real rowvector q)
{
    real scalar n, mu
    real rowvector k, top, bot, s
    n = rows(t); mu = mean(t); s = t'
    k = rowmin((floor(q*n :+ 1e-12)', J(cols(q), 1, n - 1)))'
    top = (0, runningsum(s))/n
    bot = (0, runningsum(s[n..1]))/n
    top = top[k :+ 1] + (q - k/n):*s[k :+ 1]
    bot = bot[k :+ 1] + (q - k/n):*s[n :- k]
    return((top - q*mu):/(1 :- q) \ (q*mu - bot):/(1 :- q))
}

// for every hot run, the fall of the routine mean when the share is removed from the warmest starts
void sel_net(string scalar newvar, real scalar share)
{
    external real colvector SEL_T
    external real matrix SEL_P
    real colvector m, r
    real scalar i
    m = J(rows(SEL_P), 1, .)
    for (i = 1; i <= rows(m); i++) m[i] = sel_removed(SEL_T[|SEL_P[i,1] \ SEL_P[i,2]|], share)[1]
    r = st_data(., "hotrow")
    st_store(., st_addvar("double", newvar), st_data(., "avoided_season") - ((r :< .) :* editmissing(m[editmissing(r, 1)], 0)))
}
end

foreach sample in all first first_usual {
    local cond ""
    if "`sample'" == "first"       local cond "if first_of_day"
    if "`sample'" == "first_usual" local cond "if first_usual"
    local y = cond("`sample'" == "first_usual", "run_usual", "run")
    local i = 0
    foreach s in $HEAT_FES runner_ym_country_week {
        local ++i
        foreach k in point upper {
            capture drop avoided_net_`k'
            mata: sel_net("avoided_net_`k'", st_numscalar("share_`y'_`i'_`k'"))
        }
        heat_fit avoided_season avoided_net_point avoided_net_upper `cond', x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`s'})
        foreach o in avoided_season avoided_net_point avoided_net_upper {
            heat_lc samples/`sample'/`s'/`o', terms("`o':D30plus 1")
        }
    }
}

* ---------------------------------------------------------------- 3. bounds
* The runners are drawn again 999 times for the heat avoided and for the share of missing runs together. Percentile intervals
* for each bound; interval of Imbens and Manski (2004) for the heat avoided.
mata:
struct sel_problem {
    real matrix C, D, Whot, Mp, Mm, dMp, dMm      // cross-products of runs and days; design of the hot runs; removed parts
    real colvector runs, days                     // runs and days of each runner on comparison days
    real colvector g, N                           // runner of each hot run; hot runs of each runner
    real rowvector q, x, dx                       // grids of the share and of x = q/(1 - q)
    real scalar k1, k2, top
}

// Units with gains dM over the steps of the grid and a cost per step: takes the steps with the largest gain per unit of cost
// until the budget is spent.
real scalar sel_greedy(real matrix dM, real matrix cost, real scalar budget)
{
    real colvector v, c, o, cc
    real scalar m, gain
    v = vec(dM); c = vec(cost)
    o = order(-v:/c, 1)
    v = v[o]; c = c[o]
    cc = runningsum(c)
    m = sum(cc :<= budget)
    gain = (m ? sum(v[|1 \ m|]) : 0)
    if (m < rows(v)) gain = gain + v[m + 1]*(budget - (m ? cc[m] : 0))/c[m + 1]
    return(gain)
}

// value at a of the piecewise linear function through (x, y)
real scalar sel_interpolate(real rowvector x, real rowvector y, real scalar a)
{
    real scalar i
    if (a <= x[1]) return(y[1])
    if (a >= x[cols(x)]) return(y[cols(x)])
    i = sum(x :<= a)
    return(y[i] + (a - x[i])/(x[i + 1] - x[i])*(y[i + 1] - y[i]))
}

// estimates when each runner is drawn mult times: beta, p, uniform bounds, bounds by runner (no cap, one half, one quarter),
// bounds by run; the uniform bounds over the grid of shares are returned in low and high
real rowvector sel_bounds(struct sel_problem scalar S, real colvector mult, real scalar byrun, real rowvector low, real rowvector high)
{
    real matrix H, Gp, Gm, cost
    real colvector b, w, om, live
    real rowvector out, a, keep, gp, gm, cap
    real scalar beta, p, budget, c
    b = he_solve(S.C, mult, S.k1, H); beta = b[S.top]; a = H[S.top,]
    b = he_solve(S.D, mult, S.k2, H)
    p = max((0, -b[S.top]))/(quadsum(mult:*S.runs)/quadsum(mult:*S.days))
    om = mult[S.g]
    w = (S.Whot*a'):*om                                  // weight of each hot run in the coefficient
    gp = w'*S.Mp; gm = w'*S.Mm
    low = beta :- gp; high = beta :+ gm
    c = min((p, max(S.q)))
    out = (beta, p, beta - sel_interpolate(S.q, gp, c), beta + sel_interpolate(S.q, gm, c), J(1, 6, beta), ., .)
    if (p == 0) return(out)
    budget = sum(om)*p/(1 - p)
    live = selectindex((mult :> 0) :& (S.N :> 0))
    Gp = sel_rowsum(w:*S.dMp, S.g, rows(mult))[live,]; Gm = sel_rowsum(w:*S.dMm, S.g, rows(mult))[live,]
    cost = (mult[live]:*S.N[live])*S.dx
    cap = (., 1, 1/3)
    for (c = 1; c <= 3; c++) {
        keep = selectindex(S.x[|2 \ cols(S.x)|] :<= cap[c] + 1e-9)
        if (cap[c] >= .) keep = (1..cols(S.dx))
        out[3 + 2*c] = beta - sel_greedy(Gp[,keep], cost[,keep], budget)
        out[4 + 2*c] = beta + sel_greedy(Gm[,keep], cost[,keep], budget)
    }
    if (byrun) {
        cost = om*S.dx
        out[11] = beta - sel_greedy(w:*S.dMp, cost, budget)
        out[12] = beta + sel_greedy(w:*S.dMm, cost, budget)
    }
    return(out)
}

real matrix sel_rowsum(real matrix X, real colvector g, real scalar G)
{
    real matrix R
    real colvector o, h
    real matrix P
    o = order(g, 1); h = g[o]
    P = panelsetup(h, 1)
    R = J(G, cols(X), 0)
    R[h[P[,1]],] = panelsum(X[o,], P)
    return(R)
}

// critical value of the interval of Imbens and Manski
real scalar sel_critical(real scalar d)
{
    real scalar a, b, c, i
    a = 0; b = 5
    for (i = 1; i <= 60; i++) {
        c = (a + b)/2
        if (normal(c + d) - normal(-c) < 0.95) a = c
        else b = c
    }
    return(c)
}

// runs in memory (variable touse marks the sample); days = name of the file of runner-days
void sel_main(string scalar id, string scalar days, string scalar y, string scalar bins, string scalar z, real scalar draws)
{
    external real colvector SEL_T
    external real matrix SEL_P
    struct sel_problem scalar S
    struct he_grp scalar A
    real matrix Y, W, V, X, Lo, Hi, R
    real colvector runner, who, hot, r, day_runner, i1, i2, ref
    real rowvector point, l, h, q, se
    real scalar i, j, n, G, c, d, v
    string rowvector name

    S.q = (0..240)*0.0025
    S.x = ((0..100)*0.005, 0.52 :+ (0..174)*0.02, 4.1 :+ (0..159)*0.1, 21..300)
    S.dx = S.x[|2 \ cols(S.x)|] - S.x[|1 \ cols(S.x) - 1|]
    S.top = selectindex(tokens(bins) :== "D30plus")

    he_design("avoided_season", bins, z, "touse", "runner_ym", Y, W)
    runner = st_data(., "runner", "touse"); r = st_data(., "hotrow", "touse"); n = rows(W)
    A = he_group(runner)
    X = he_cross(W, Y, A); S.k1 = cols(W)
    who = runner[A.P[,1]]
    hot = selectindex(r :< .)
    S.Whot = W[hot,]
    S.Mp = S.Mm = J(rows(hot), cols(S.q), .)
    S.dMp = S.dMm = J(rows(hot), cols(S.dx), .)
    for (i = 1; i <= rows(hot); i++) {
        j = r[hot[i]]
        V = sel_removed(SEL_T[|SEL_P[j,1] \ SEL_P[j,2]|], S.q)
        S.Mp[i,] = V[1,]; S.Mm[i,] = V[2,]
        V = sel_removed(SEL_T[|SEL_P[j,1] \ SEL_P[j,2]|], S.x:/(1 :+ S.x))
        S.dMp[i,] = V[|1, 2 \ 1, cols(S.x)|] - V[|1, 1 \ 1, cols(S.x) - 1|]
        S.dMm[i,] = V[|2, 2 \ 2, cols(S.x)|] - V[|2, 1 \ 2, cols(S.x) - 1|]
    }
    runner = runner[hot]

    stata("preserve")
    stata("quietly use " + `"""' + days + `"", clear"')
    stata("quietly generate byte touse = 1")
    he_design(y, bins, z, "touse", "runner_ym", Y, W)
    day_runner = st_data(., "runner"); ref = st_data(., "reference")
    A = he_group(day_runner)
    V = he_cross(W, Y, A); S.k2 = cols(W)
    Y = st_data(., y)
    R = panelsum((Y:*ref, ref), A.P)
    stata("restore")
    day_runner = day_runner[A.P[,1]]

    // runners of either file, and their columns in the two sets of cross-products
    r = uniqrows(who \ day_runner); G = rows(r)
    i1 = i2 = J(G, 1, .)
    for (i = 1; i <= rows(who); i++) i1[selectindex(r :== who[i])] = i
    for (i = 1; i <= rows(day_runner); i++) i2[selectindex(r :== day_runner[i])] = i
    S.C = J(rows(X), G, 0); S.D = J(rows(V), G, 0); S.runs = S.days = J(G, 1, 0); S.N = J(G, 1, 0)
    for (i = 1; i <= G; i++) {
        if (i1[i] < .) S.C[,i] = X[,i1[i]]
        if (i2[i] < .) {
            S.D[,i] = V[,i2[i]]; S.runs[i] = R[i2[i],1]; S.days[i] = R[i2[i],2]
        }
    }
    S.g = J(rows(runner), 1, .)
    for (i = 1; i <= rows(runner); i++) {
        S.g[i] = selectindex(r :== runner[i])
        S.N[S.g[i]] = S.N[S.g[i]] + 1
    }
    X = V = W = Y = .

    point = sel_bounds(S, J(G, 1, 1), 1, l = ., h = .)
    X = J(draws, cols(point), .); Lo = J(draws, cols(S.q), .); Hi = J(draws, cols(S.q), .)
    for (i = 1; i <= draws; i++) {
        X[i,] = sel_bounds(S, he_draw(G), 0, q = ., se = .)
        Lo[i,] = q; Hi[i,] = se
    }
    name = ("beta", "p", "lo_unif", "hi_unif", "lo_runner", "hi_runner", "lo_runner_q50", "hi_runner_q50", "lo_runner_q25",
            "hi_runner_q25", "lo_run", "hi_run")
    se = J(1, 12, .)
    for (j = 1; j <= 10; j++) {
        q = th_quantile(X[,j], (0.025, 0.975)); se[j] = sqrt(variance(X[,j]))
        he_add(id + "/" + name[j], (point[j], se[j], q, 2*ttail(rows(who) - 1, abs(point[j]/se[j])), n, rows(who), rows(hot)))
    }
    he_add(id + "/lo_run", point[11]); he_add(id + "/hi_run", point[12])
    name = ("im_unif", "im_runner", "im_runner_q50", "im_runner_q25")
    for (j = 1; j <= 4; j++) {
        i = 1 + 2*j
        d = max((point[i + 1] - point[i], 0))/max((se[i], se[i + 1])); c = sel_critical(d)
        he_add(id + "/" + name[j], (., ., point[i] - c*se[i], point[i + 1] + c*se[i + 1]))
    }
    // share of missing runs at which the uniform lower bound reaches zero
    v = .
    for (j = 2; j <= cols(l); j++) {
        if (l[j] <= 0) {
            v = S.q[j - 1] + (0 - l[j - 1])/(l[j] - l[j - 1])*(S.q[j] - S.q[j - 1])
            break
        }
    }
    he_add(id + "/breakdown_share_point", v)
    // uniform bounds over the grid of shares, for the figure
    if (id == "bounds/all") {
        R = J(cols(S.q), 7, .)
        for (j = 1; j <= cols(S.q); j++) R[j,] = (S.q[j], l[j], h[j], th_quantile(Lo[,j], (0.025, 0.975)), th_quantile(Hi[,j], (0.025, 0.975)))
        st_matrix("BOUNDS", R)
    }
}
end

foreach sample in all first first_usual {
    capture drop touse
    quietly generate byte touse = 1
    if "`sample'" == "first"       quietly replace touse = first_of_day
    if "`sample'" == "first_usual" quietly replace touse = first_usual
    local y = cond("`sample'" == "first_usual", "run_usual", "run")
    set seed 20261210
    mata: sel_main("bounds/`sample'", "`days'", "`y'", "$HEAT_BINS", "$HEAT_Z4", 999)
}
heat_save selection

matrix colnames BOUNDS = share lower upper lower_ci_low lower_ci_high upper_ci_low upper_ci_high
clear
quietly svmat double BOUNDS, names(col)
capture mkdir "$HEAT_OUT/figure_data"
quietly export delimited using "$HEAT_OUT/figure_data/bounds_curve.csv", replace
mata: mata drop SEL_T SEL_P
