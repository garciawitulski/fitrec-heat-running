* Is the cost of heat linear in the temperature that a run meets?
*   1. The choice model of 15 with a taste for cooler starts that changes with the temperature of the alternative: a
*      piecewise-linear function with knots at 10, 15, 20, 25 and 30 C, and a quadratic.
*   2. The gap, the heat cost of the routine and the relief on offer when only the degrees above a threshold count, with
*      quadratic losses, with the cost revealed by the choices, and with an indicator of runs met at c degrees or more. The cost
*      function is applied to the temperature at each routine start and then averaged.

capture mata: mata drop CH_GAMMA
run "$HEAT_REPO/code/stata/choice_functions.do"

mata:
// Part of segment k of the knots 10, 15, 20, 25, 30 that lies below T; below 10 C the term is T - 10 (negative).
real matrix ch_segment(real matrix T, real scalar k)
{
    real matrix S
    if (k == 1) return((T :- 10):*(T :< 10) + 0*T)
    S = T :- 5*k
    S = S:*(S :> 0)
    if (k == 6) return(S)
    return(5 :- (5 :- S):*(S :< 5) + 0*T)
}

void ch_wald(string scalar label, real colvector b, real matrix V, real scalar first, real scalar G)
{
    real matrix R
    real colvector d
    real scalar q, W
    q = 6 - first
    R = I(q), J(q, 1, 0)
    R = R - (J(q, 1, 0), I(q))
    d = R*b[|first \ 6|]
    W = d'*luinv(R*V[|first, first \ 6, 6|]*R')*d/q
    ch_number("logit/spline_pooled/wald_equal_slopes_" + label, W)
    ch_number("logit/spline_pooled/p_equal_slopes_" + label, Ftail(q, G - 1, W))
}

void ch_curves()
{
    external real matrix CH_T, CH_D, CH_F, CH_X
    external real colvector CH_GAMMA
    pointer(real matrix) rowvector X
    real matrix T, near, freq, Z, V, C
    real colvector use, y, runner, b, chosen
    real rowvector fit, g, at
    real scalar k, q, lo, hi, a, c, se
    string rowvector names
    string scalar id
    y = ch_chosen(CH_X[,3])
    use = selectindex(CH_X[,7] :& (abs(CH_X[,3] - (270 :+ 30*y)) :<= 15) :& (CH_X[,2] :< .))
    y = y[use]; T = CH_T[use,]; runner = CH_X[use, 1]
    near = -CH_D[use,]; freq = ln(CH_F[use,] :+ 1e-3); Z = ch_hours(y); V = .; fit = .

    // piecewise linear
    names = ("lt10", "10_15", "15_20", "20_25", "25_30", "30plus"); id = "logit/spline_pooled/"
    X = J(1, 8, NULL); X[7] = &near; X[8] = &freq
    for (k = 1; k <= 6; k++) X[k] = &(-ch_segment(T, k))
    b = ch_fit(X, Z, y, runner, V, fit)
    q = invttail(fit[4] - 1, 0.025)
    chosen = rowsum(T:*(y*J(1, 34, 1) :== (1..34)))
    for (k = 1; k <= 6; k++) {
        ch_add(id + "cool_T_" + names[k], k, b, V, fit)
        he_add(id + "degrees_equal_to_halving_the_routine_frequency_" + names[k], (b[8]*ln(2)/b[k], .,
            ch_fieller(b[8]*ln(2), b[k], V[8,8]*ln(2)^2, V[k,k], V[8,k]*ln(2), q), ., fit[3], fit[4]))
        lo = (k == 1 ? -1000 : 5*k); hi = (k == 6 ? 1000 : 5*k + 5)
        ch_number(id + "chosen_" + names[k], sum((chosen :>= lo) :& (chosen :< hi)))
    }
    ch_add(id + "near", 7, b, V, fit); ch_add(id + "logfreq", 8, b, V, fit)
    ch_wald("all_segments", b, V, 1, fit[4]); ch_wald("from_20", b, V, 4, fit[4]); ch_wald("25_30_and_30plus", b, V, 5, fit[4])
    ch_number(id + "loglik", fit[1]); ch_number(id + "pseudo_r2", fit[2]); ch_number(id + "terms", rows(b))
    // cost of a temperature in units of one halving of the frequency of the start in the routine
    CH_GAMMA = b[|1 \ 6|]/(b[8]*ln(2))

    // quadratic around 20 C; the square enters divided by 10
    id = "logit/quadratic_pooled/"
    X = X[|1 \ 4|]
    X[1] = &(20 :- T); X[2] = &(((T :- 20):^2)/(-10)); X[3] = &near; X[4] = &freq
    b = ch_fit(X, Z, y, runner, V, fit)
    a = b[1]; c = b[2]/10
    C = V[|1, 1 \ 2, 2|]:*(1, 0.1 \ 0.1, 0.01)
    ch_add(id + "linear_at_20", 1, b, V, fit)
    he_add(id + "quadratic", (he_ci(c, sqrt(C[2,2]), fit[4] - 1), fit[3], fit[4]))
    at = (10, 15, 20, 25, 30, 35)
    for (k = 1; k <= 6; k++) {
        g = (1, 2*(at[k] - 20))
        he_add(id + "taste_for_cooler_at_" + strofreal(at[k]), (he_ci(a + g[2]*c, sqrt(g*C*g'), fit[4] - 1), fit[3], fit[4]))
    }
    g = (-1/(2*c), a/(2*c^2)); se = sqrt(g*C*g')
    he_add(id + "preferred_temperature", (20 - a/(2*c), se, 20 :+ ch_fieller(-a, 2*c, C[1,1], 4*C[2,2], -2*C[1,2], q), ., fit[3], fit[4]))
    ch_add(id + "near", 3, b, V, fit); ch_add(id + "logfreq", 4, b, V, fit)
    ch_number(id + "runs", fit[3]); ch_number(id + "runners", fit[4])
    ch_number(id + "loglik", fit[1]); ch_number(id + "pseudo_r2", fit[2]); ch_number(id + "terms", rows(b))
}

// cost of the temperatures T under a functional form
real matrix ch_cost(string scalar form, real scalar c, real matrix T)
{
    external real colvector CH_GAMMA
    real matrix S
    real scalar k
    if (form == "lin") return(T)
    if (form == "above") return((T :- c):*(T :> c))
    if (form == "quad") return((T :- c):^2:*(T :> c))
    if (form == "atabove") return((T :>= c) + 0*T)
    S = 0*T
    for (k = 1; k <= 6; k++) S = S + CH_GAMMA[k]*ch_segment(T, k)
    return(S)
}

// variables of one functional form for the runs in memory: heat met, heat cost of the routine, gap and relief on offer
void ch_values(string scalar form, real scalar c)
{
    external real matrix CH_T, CH_X, CH_REF, CH_P
    real matrix V
    V = ch_cost(form, c, CH_X[,4]), panelsum(ch_cost(form, c, CH_REF[,3]), CH_P):/(CH_P[,2] - CH_P[,1] :+ 1)
    V = V, V[,2] - V[,1], V[,2] - rowmin(ch_cost(form, c, CH_T))
    st_store(., ("met", "routine", "avoided", "relief"), V)
}
ch_curves()
end

* The runs in memory are those with a seasonal routine, in the order of the matrices.
keep session_id row avoided_season relief_season
quietly merge 1:1 session_id using "$HEAT_WORK/runs.dta", keep(match) nogenerate
sort row
quietly generate byte used = modelled & avoided_season < . & relief_season < .
foreach v in met routine avoided relief {
    quietly generate double `v' = .
}
local forms lin revealed quad_5 quad_10 quad_17p5 atabove_25 atabove_28 atabove_30 atabove_32 above_17p5
forvalues c = 10/32 {
    local forms `forms' above_`c'
}
foreach f of local forms {
    local form = substr("`f'_", 1, strpos("`f'_", "_") - 1)
    local c = cond(strpos("`f'", "_"), subinstr(substr("`f'", strpos("`f'", "_") + 1, .), "p", ".", 1), "0")
    mata: ch_values("`form'", `c')
    heat_fit avoided routine relief met if used, x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym)
    heat_ratio nonlinear/season/runner_ym/takeup_`f'/D30plus, num(avoided:D30plus) den(relief:D30plus)
    heat_ratio nonlinear/season/runner_ym/offset_`f'/D30plus, num(avoided:D30plus) den(routine:D30plus)
    foreach v in routine met avoided relief {
        heat_lc nonlinear/season/runner_ym/`v'_`f'/D30plus, terms(`v':D30plus 1)
        heat_mean nonlinear/season_hot/raw/`v'_`f'/mean if used & D30plus, num(`v')
    }
    heat_mean nonlinear/season_hot/raw/takeup_`f'/ratio_of_means if used & D30plus, num(avoided) den(relief)
}
heat_save nonlinear
