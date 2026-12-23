* Data and estimator of the choice of the start time, shared by 15_choice.do and 16_nonlinear.do.
*
* Alternatives of a run: the 34 half-hour starts from 05:00 to 21:30. The chosen one is the nearest to the start of the run;
* runs that start more than 15 minutes away from the grid are left out of the logit. Sample: runs with a seasonal routine,
* daily precipitation and a temperature at every alternative, at the observed start and at every routine start.

capture mata: mata drop ch_*()
capture mata: mata drop CH_T CH_D CH_F CH_X CH_REF CH_P

use session_id runner day day_max_c start_minutes_local modelled using "$HEAT_WORK/runs.dta", clear
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate ///
    keepusing(t_obs t_habmin_season n_ref_season avoided_season relief_season)
quietly merge 1:1 session_id using "$HEAT_WORK/grid.dta", keep(match) nogenerate
sort runner day start_minutes_local session_id
quietly generate long row = _n
preserve
keep session_id row
tempfile rows
quietly save `rows'
use "$HEAT_WORK/routine.dta", clear
quietly merge m:1 session_id using `rows', keep(match) nogenerate
sort row start_ref
mata: CH_REF = st_data(., ("row", "start_ref", "t_ref"))
restore

mata:
mata set matastrict off
// CH_T, CH_D, CH_F: temperature, distance to the nearest routine start (hours) and frequency in the routine (Gaussian kernel of
// 30 minutes) of each alternative; CH_P: rows of the routine starts of each run in CH_REF; CH_X: runner, daily maximum, start,
// temperature met, coolest routine start, distance of the start to the routine, 1 if every alternative is observed.
void ch_data()
{
    external real matrix CH_T, CH_D, CH_F, CH_X, CH_REF, CH_P
    real colvector g, r, dist
    real matrix A
    real scalar i, n
    n = st_nobs(); g = th_grid()
    CH_T = st_data(., "g" :+ strofreal(1..34))
    CH_P = panelsetup(CH_REF, 1)
    if (rows(CH_P) != n) _error(3498, "runs without routine starts")
    CH_D = CH_F = J(n, 34, .); dist = J(n, 1, .)
    CH_X = st_data(., ("runner", "day_max_c", "start_minutes_local", "t_obs", "t_habmin_season", "modelled"))
    for (i = 1; i <= n; i++) {
        r = CH_REF[|CH_P[i,1], 2 \ CH_P[i,2], 2|]
        A = abs(g*J(1, rows(r), 1) :- r')
        CH_D[i,] = rowmin(A)'/60
        CH_F[i,] = (rowsum(exp(-0.5*(A/30):^2))/rows(r))'
        dist[i] = min(abs(CH_X[i,3] :- r))/60
    }
    CH_X = CH_X[,1..5], dist, CH_X[,6] :& (CH_X[,4] :< .) :& (CH_X[,5] :< .) :& (rowmissing(CH_T) :== 0)
}

// position on the grid of the alternative nearest to a start (the earlier one in a tie)
real colvector ch_chosen(real colvector start)
{
    real colvector k
    k = ceil((start :- 300)/30 :- 0.5)
    k = k:*(k :> 0)
    return(k + (k :> 33):*(33 :- k) :+ 1)
}

// Indicators of the clock hour of the alternatives: hours with fewer than ten chosen runs share one indicator and the hour
// chosen most often is left out.
real matrix ch_hours(real colvector y)
{
    real colvector hour, count, common, code
    real matrix R
    real scalar h, best
    hour = floor(th_grid()/60); count = J(24, 1, 0); R = J(34, 0, .)
    for (h = 5; h <= 21; h++) count[h] = sum(hour[y] :== h)
    common = selectindex(count :>= 10)
    best = 0
    for (h = 1; h <= rows(common); h++) if (count[common[h]] > (best ? count[best] : 0)) best = common[h]
    for (h = 1; h <= rows(common); h++) if (common[h] != best) R = R, (hour :== common[h])
    code = J(34, 1, 1)
    for (h = 1; h <= rows(common); h++) code = code:*(hour :!= common[h])
    if (any(code)) R = R, code
    return(R)
}

// Log-likelihood, scores (runs x terms) and information of the conditional logit. X: pointers to the runs x 34 matrices of the
// terms; Z: 34 x terms matrix of the indicators common to all runs; M: indicator of the chosen alternative.
void ch_moments(pointer(real matrix) rowvector X, real matrix Z, real matrix M, real colvector b,
                real scalar ll, real matrix S, real matrix H)
{
    real matrix P, E, Q
    real scalar p, h, s, t
    p = cols(X); h = cols(Z)
    P = J(rows(M), 34, 0)
    for (s = 1; s <= p; s++) P = P + b[s]*(*X[s])
    if (h) P = P :+ (Z*b[|p + 1 \ p + h|])'
    P = exp(P :- rowmax(P)); P = P:/rowsum(P)
    ll = quadsum(ln(rowsum(P:*M)))
    S = E = J(rows(M), p + h, .); H = J(p + h, p + h, 0)
    for (s = 1; s <= p; s++) {
        Q = P:*(*X[s])
        E[,s] = rowsum(Q); S[,s] = rowsum(M:*(*X[s])) - E[,s]
        for (t = 1; t <= s; t++) H[s,t] = H[t,s] = quadsum(Q:*(*X[t]))
        if (h) {
            H[|s, p + 1 \ s, p + h|] = quadcolsum(Q)*Z
            H[|p + 1, s \ p + h, s|] = H[|s, p + 1 \ s, p + h|]'
        }
    }
    if (h) {
        E[|1, p + 1 \ ., .|] = P*Z; S[|1, p + 1 \ ., .|] = (M - P)*Z
        H[|p + 1, p + 1 \ ., .|] = Z'*diag(quadcolsum(P))*Z
    }
    H = H - quadcross(E, E)
}

// Newton's method. Returns the coefficients; V = variance clustered by runner with the factor G/(G - 1).
// fit = log-likelihood, pseudo R2, runs, runners.
real colvector ch_fit(pointer(real matrix) rowvector X, real matrix Z, real colvector y, real colvector runner,
                      real matrix V, real rowvector fit)
{
    real colvector b, step
    real matrix M, S, H
    real scalar ll, old, i, G
    M = y*J(1, 34, 1) :== (1..34)
    b = J(cols(X) + cols(Z), 1, 0); old = ll = .
    for (i = 1; i <= 100; i++) {
        ch_moments(X, Z, M, b, ll, S, H)
        step = cholsolve(H + 1e-6*I(rows(b)), quadcolsum(S)')
        b = b + step
        if (old < .) if (abs(ll - old) < 1e-8 & max(abs(step)) < 1e-6) break
        old = ll
    }
    ch_moments(X, Z, M, b, ll, S, H)
    S = panelsum(S, panelsetup(runner, 1)); G = rows(S)
    H = pinv(H)                                               // the runs are sorted by runner
    V = H*quadcross(S, S)*H*G/(G - 1)
    fit = ll, 1 + ll/(rows(y)*ln(34)), rows(y), G
    return(b)
}

// interval of num/den by Fieller's method; missing when the denominator is not distinguishable from zero
real rowvector ch_fieller(real scalar num, real scalar den, real scalar vn, real scalar vd, real scalar cov, real scalar q)
{
    real scalar a, b, c, d
    a = den^2 - q^2*vd; b = -2*(num*den - q^2*cov); c = num^2 - q^2*vn; d = b^2 - 4*a*c
    if (a <= 0 | d < 0) return((., .))
    return(((-b - sqrt(d))/(2*a), (-b + sqrt(d))/(2*a)))
}

// estimate of the term in position k
void ch_add(string scalar id, real scalar k, real colvector b, real matrix V, real rowvector fit)
{
    he_add(id, (he_ci(b[k], sqrt(V[k,k]), fit[4] - 1), fit[3], fit[4]))
}
void ch_number(string scalar id, real scalar x)
{
    he_add(id, (x, ., ., ., .))
}
ch_data()
end
