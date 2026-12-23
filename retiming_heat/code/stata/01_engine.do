* Estimator of the paper, written in Mata (Stata 15 or later, no user-written packages).
*
* heat_fit runs a linear regression of one or several outcomes on temperature terms and controls:
*   - fixed effects: none, one set (demeaning) or two sets (alternating projections with conjugate gradients)
*   - standard errors clustered by runner with the factor G/(G-1) x (n-1)/(n-k), where k is the rank of the design after the
*     fixed effects have been removed (absorbed effects and the constant are not counted); t distribution with G-1 degrees of
*     freedom. With a second cluster variable the variance is V1 + V2 - V12, made positive semidefinite if needed.
*   - all outcomes of one call share sample, regressors and fixed effects, so the fixed effects are removed only once.
* reghdfe gives the same coefficients; its standard errors differ slightly because it counts part of the absorbed effects in k.
*
* Outcomes observed on different rows are estimated in separate models; the commands below then refer to the last one.
*
* After heat_fit:   heat_lc     linear combination of coefficients of one or several outcomes
*                   heat_ratio  ratio of two coefficients (delta method)
*                   heat_keep   keeps a coefficient, to combine it with those of a later model on the same runs
*                   heat_coef   returns a coefficient or a combination, its standard error, interval and sample size in r()
* heat_mean gives raw means and ratios of means clustered by runner; heat_add stores any other number.
* Every estimate goes to a store with one row per identifier; heat_save writes the store to $HEAT_EST.

version 15
capture mata: mata drop he_*()
capture mata: mata drop HE_ID
capture mata: mata drop HE_R
capture mata: mata drop HE_KEPT

mata:
mata set matastrict off

struct he_grp {
    real colvector o, id, n
    real matrix    P
    real scalar    sorted, G
}

// ---------------------------------------------------------------- the store of estimates
void he_reset()
{
    external string colvector HE_ID
    external real matrix HE_R
    external transmorphic HE_KEPT
    HE_ID = J(0, 1, ""); HE_R = J(0, 10, .); HE_KEPT = asarray_create()
}

// v = estimate, se, ci_low, ci_high, p_value, observations, runners, hot_runs, hot_runs_var, var_share
void he_add(string scalar id, real rowvector v)
{
    external string colvector HE_ID
    external real matrix HE_R
    if (cols(v) < 10) v = v, J(1, 10 - cols(v), .)
    HE_ID = HE_ID \ id
    HE_R  = HE_R \ v
}

// estimate with its t interval and p value
real rowvector he_ci(real scalar b, real scalar se, real scalar df)
{
    real scalar q
    if (se >= .) return((b, ., ., ., .))
    q = invttail(df, 0.025)
    return((b, se, b - q*se, b + q*se, (se > 0 ? 2*ttail(df, abs(b/se)) : .)))
}

void he_write()
{
    external string colvector HE_ID
    external real matrix HE_R
    real scalar n
    n = rows(HE_ID)
    st_addobs(n)
    (void) st_addvar("str120", "id")
    st_sstore(., "id", HE_ID)
    (void) st_addvar("double", ("estimate","se","ci_low","ci_high","p_value","observations","runners","hot_runs","hot_runs_var","var_share"))
    st_store(., (2..11), HE_R)
}

// ---------------------------------------------------------------- groups and the within transformation
struct he_grp scalar he_group(real colvector g)
{
    struct he_grp scalar A
    real colvector s
    real scalar n
    n = rows(g)
    A.sorted = (n > 1 ? all(g[|2\n|] :>= g[|1\n-1|]) : 1)
    A.o = (A.sorted ? J(0, 1, .) : order(g, 1))
    s = (A.sorted ? g : g[A.o])
    A.P = panelsetup(s, 1)
    A.n = A.P[,2] - A.P[,1] :+ 1
    A.G = rows(A.P)
    s = runningsum(1 \ (n > 1 ? (s[|2\n|] :!= s[|1\n-1|]) : J(0, 1, .)))
    if (A.sorted) A.id = s
    else {
        A.id = J(n, 1, .)
        A.id[A.o] = s
    }
    return(A)
}

real colvector he_means(real colvector x, struct he_grp scalar A)
{
    real colvector m
    m = panelsum((A.sorted ? x : x[A.o]), A.P) :/ A.n
    return(m[A.id])
}

// residual of x on two sets of group effects
real colvector he_two(real colvector x0, struct he_grp scalar A, struct he_grp scalar B)
{
    real colvector x, r, u, v, t
    real scalar n0, ssr, s2, a, it
    x  = x0 - he_means(x0, A)
    n0 = sqrt(quadcross(x, x))
    if (n0 == 0) return(x)
    t = x - he_means(x, B); r = x - (t - he_means(t, A))
    u = r; ssr = quadcross(r, r)
    for (it = 1; it <= 20000; it++) {
        if (sqrt(ssr) <= 1e-12*n0) break
        t = u - he_means(u, B); v = u - (t - he_means(t, A))
        a = quadcross(u, v)
        if (a <= 0) break
        a = ssr/a
        x = x - a*u
        r = r - a*v
        s2 = quadcross(r, r)
        u = r + (s2/ssr)*u
        ssr = s2
    }
    return(x - he_means(x, A))
}

// removes the fixed effects from every column of W; F holds one column per set of effects
void he_within(real matrix W, real matrix F)
{
    struct he_grp scalar A, B
    real scalar j
    real colvector x
    if (cols(F) == 0) {
        W = W :- mean(W)
        return
    }
    A = he_group(F[,1])
    if (cols(F) > 1) B = he_group(F[,2])
    for (j = 1; j <= cols(W); j++) {
        x = W[,j]
        W[,j] = (cols(F) == 1 ? x - he_means(x, A) : he_two(x, A, B))
    }
}

// sums over clusters of each column of W times e
real matrix he_scores(real matrix W, real colvector e, struct he_grp scalar A)
{
    real matrix S
    real scalar j
    if (A.sorted) return(panelsum(W, e, A.P))
    S = J(A.G, cols(W), .)
    for (j = 1; j <= cols(W); j++) S[,j] = panelsum((W[,j]:*e)[A.o], A.P)
    return(S)
}

real matrix he_inverse(real matrix A, real scalar k)
{
    real matrix Q
    real rowvector d, keep
    symeigensystem((A + A')/2, Q, d)
    keep = selectindex(d :> max(d)*1e-12)
    k = cols(keep)
    return(Q[,keep]*diag(1:/d[keep])*Q[,keep]')
}

// ---------------------------------------------------------------- the regression
void he_fit(string scalar ys, string scalar xs, string scalar zs, string scalar sample, string scalar fes,
            string scalar cls, string scalar wvar, string scalar id, string scalar post, string scalar pct)
{
    external string rowvector HE_Y, HE_X
    external real matrix HE_B
    external pointer(real matrix) rowvector HE_U, HE_V
    external real scalar HE_DF, HE_N, HE_G
    external real rowvector HE_HOT
    struct he_grp scalar A1, A2, A12
    real matrix Y, W, F, C, Gs, bread, S, Vz, Q, R
    real colvector sw, e, raw
    real rowvector dg, norm0, norm1, keep, d, px
    real scalar n, p, m, k, j, i, f1, f2, f12, hv, twoway, vs, b, se
    string rowvector xn, all, pn, pc
    real rowvector v

    HE_Y = tokens(ys); xn = tokens(xs); all = xn, tokens(zs)
    p = cols(xn); m = cols(HE_Y)
    Y = st_data(., HE_Y, sample); W = st_data(., all, sample)
    n = rows(W)
    F = (fes == "" ? J(n, 0, .) : st_data(., tokens(fes), sample))
    C = st_data(., tokens(cls), sample)
    twoway = cols(C) > 1
    A1 = he_group(C[,1])

    // runs, days or weeks in the top bin of the daily maximum, and their variation left by the fixed effects
    HE_HOT = J(1, 3, .)
    hv = 0
    for (j = 1; j <= cols(all); j++) if (all[j] == "D30plus" | all[j] == "lag0_D30plus") hv = j
    if (hv) raw = W[,hv]

    if (wvar != "") {
        sw = sqrt(st_data(., wvar, sample)); Y = Y:*sw; W = W:*sw
    }
    norm0 = sqrt(colsum(W:^2))
    he_within(W, F); he_within(Y, F)
    norm1 = sqrt(colsum(W:^2))
    if (hv & wvar == "") {
        e = raw - he_means(raw, A1)
        vs = quadcross(W[,hv], W[,hv])/quadcross(e, e)
        HE_HOT = sum(raw), sum(raw:*(abs(W[,hv]) :> 1e-8)), vs
    }
    else if (hv) HE_HOT = sum(raw :> 0), sum((raw :> 0):*(abs(W[,hv]) :> 1e-8)), .

    // controls that the fixed effects absorb are left out; an absorbed regressor of interest gets a coefficient of zero
    keep = (norm1 :> 1e-8*(norm0 + (norm0 :== 0))) :& (norm1 :> 1e-9)
    for (j = 1; j <= p; j++) if (!keep[j]) W[,j] = J(n, 1, 0)
    keep = selectindex(((1..cols(W)) :<= p) :| keep)
    W = W[,keep]
    dg = sqrt(colsum(W:^2)); dg = dg + (dg :== 0)
    W = W:/dg
    k = .
    Gs = quadcross(W, W)
    bread = he_inverse(Gs, k)
    R = bread*quadcross(W, Y)                                   // coefficients of the scaled columns
    HE_X = xn; HE_B = R[|1,1 \ p,m|]:/dg[|1\p|]'
    HE_N = n; HE_G = A1.G; HE_DF = A1.G - 1
    f1 = A1.G/(A1.G - 1)*(n - 1)/(n - k)
    if (twoway) {
        A2 = he_group(C[,2])
        A12 = he_group(he_pair(C))
        f2 = A2.G/(A2.G - 1)*(n - 1)/(n - k); f12 = A12.G/(A12.G - 1)*(n - 1)/(n - k)
        HE_DF = min((A1.G, A2.G)) - 1
    }
    HE_U = J(1, m, NULL); HE_V = J(1, m, NULL)
    pn = tokens(post); pc = tokens(pct)
    for (i = 1; i <= m; i++) {
        e = Y[,i] - W*R[,i]
        S = he_scores(W, e, A1)
        HE_U[i] = &(sqrt(f1)*(S*bread[,1..p]):/dg[|1\p|])       // influence of each runner on the coefficients
        if (twoway) {
            Vz = f1*quadcross(S, S)
            S = he_scores(W, e, A2);  Vz = Vz + f2*quadcross(S, S)
            S = he_scores(W, e, A12); Vz = Vz - f12*quadcross(S, S)
            Vz = bread*Vz*bread
            symeigensystem((Vz + Vz')/2, Q, d)
            if (min(d) < 0) Vz = Q*diag(d:*(d :> 0))*Q'
            HE_V[i] = &(Vz[|1,1 \ p,p|]:/(dg[|1\p|]'*dg[|1\p|]))
        }
        else HE_V[i] = &(quadcross(*HE_U[i], *HE_U[i]))
        for (j = 1; j <= cols(pn); j++) {
            px = selectindex(xn :== pn[j])
            if (cols(px) != 1) _error(3498, "term " + pn[j] + " is not in the model")
            b = HE_B[px, i]; se = sqrt((*HE_V[i])[px, px])
            v = he_ci(b, se, HE_DF)
            if (cols(pc)) {
                if (anyof(pc, HE_Y[i])) v = 100*(exp(b) - 1), 100*exp(b)*se, 100*(exp(v[3]) - 1), 100*(exp(v[4]) - 1), v[5]
            }
            he_add(id + "/" + HE_Y[i] + "/" + pn[j], (v, HE_N, HE_G, HE_HOT))
        }
    }
}

// ---------------------------------------------------------------- bootstrap of runners
// Resampling runners re-weights their cross-products, because every set of fixed effects used here is nested in runners.
// Outcomes and design with the fixed effects removed: the columns of xs first, then the controls that are not absorbed.
void he_design(string scalar ys, string scalar xs, string scalar zs, string scalar sample, string scalar fe,
               real matrix Y, real matrix W)
{
    real rowvector norm0, norm1, keep
    real scalar p
    real matrix F
    Y = st_data(., tokens(ys), sample); W = st_data(., (tokens(xs), tokens(zs)), sample)
    F = st_data(., tokens(fe), sample)
    p = cols(tokens(xs))
    norm0 = sqrt(colsum(W:^2))
    he_within(W, F); he_within(Y, F)
    norm1 = sqrt(colsum(W:^2))
    keep = (norm1 :> 1e-8*(norm0 + (norm0 :== 0))) :& (norm1 :> 1e-9)
    W = W:*(keep :| ((1..cols(W)) :> p))
    W = W[,selectindex(((1..cols(W)) :<= p) :| keep)]
}

// cross-products of W with (W, Y) for each cluster, one column per cluster
real matrix he_cross(real matrix W, real matrix Y, struct he_grp scalar A)
{
    real matrix Z, C, V
    real scalar g, k
    k = cols(W)
    Z = (W, Y)
    if (!A.sorted) Z = Z[A.o,]
    C = J(k*cols(Z), A.G, .)
    for (g = 1; g <= A.G; g++) {
        V = Z[|A.P[g,1], 1 \ A.P[g,2], cols(Z)|]
        C[,g] = vec(cross(V[|1, 1 \ rows(V), k|], V))
    }
    return(C)
}

// coefficients (one column per outcome) when cluster g is drawn mult[g] times; H = inverse of the weighted Gram matrix
real matrix he_solve(real matrix C, real colvector mult, real scalar k, real matrix H)
{
    real matrix M, A
    real colvector d
    real scalar r
    M = colshape(C*mult, k)'
    A = M[|1, 1 \ k, k|]
    d = sqrt(diagonal(A)); d = d + (d :== 0)
    r = .
    H = he_inverse(A:/(d*d'), r):/(d*d')
    return(H*M[|1, k + 1 \ k, cols(M)|])
}

// number of times that each of G clusters is drawn
real colvector he_draw(real scalar G)
{
    real colvector m, u
    real scalar i
    m = J(G, 1, 0); u = runiformint(G, 1, 1, G)
    for (i = 1; i <= G; i++) m[u[i]] = m[u[i]] + 1
    return(m)
}

// one code per pair of values of the two columns of C
real colvector he_pair(real matrix C)
{
    real colvector o, s
    real scalar n
    n = rows(C); o = order(C, (1, 2))
    s = J(n, 1, .)
    s[o] = runningsum(1 \ (rowsum(C[o[|2\n|],] :!= C[o[|1\n-1|],]) :> 0))
    return(s)
}

// ---------------------------------------------------------------- functions of the coefficients
real scalar he_find(string rowvector names, string scalar name)
{
    real rowvector k
    k = selectindex(names :== name)
    if (cols(k) != 1) _error(3498, "not found: " + name)
    return(k)
}

// "outcome:term" is a coefficient of the last model; any other name is a coefficient kept with heat_keep.
// Returns estimate, observations, runners, hot runs (3 numbers) and then the influence of each runner on the estimate.
real colvector he_get(string scalar ref)
{
    external string rowvector HE_Y, HE_X
    external real matrix HE_B
    external pointer(real matrix) rowvector HE_U
    external real scalar HE_N, HE_G
    external real rowvector HE_HOT
    external transmorphic HE_KEPT
    real scalar c, i, j
    c = strpos(ref, ":")
    if (!c) return(asarray(HE_KEPT, ref))
    i = he_find(HE_Y, substr(ref, 1, c - 1)); j = he_find(HE_X, substr(ref, c + 1, .))
    return(HE_B[j, i] \ HE_N \ HE_G \ HE_HOT' \ (*HE_U[i])[,j])
}

void he_keep(string scalar name, string scalar ref)
{
    external transmorphic HE_KEPT
    asarray(HE_KEPT, name, he_get(ref))
}

// terms = "ref weight ref weight ..."; returns the combination in the same format as he_get
real colvector he_combine(string scalar terms)
{
    string rowvector t
    real colvector s, z
    real scalar i, w
    t = tokens(terms)
    for (i = 1; i <= cols(t)/2; i++) {
        s = he_get(t[2*i - 1]); w = strtoreal(t[2*i])
        if (i == 1) {
            z = s
            z[1] = w*s[1]; z[|7\.|] = w*s[|7\.|]
        }
        else {
            z[1] = z[1] + w*s[1]; z[|7\.|] = z[|7\.|] + w*s[|7\.|]
        }
    }
    return(z)
}

void he_lc(string scalar id, string scalar terms, real scalar scale)
{
    real colvector z, u
    z = he_combine(terms); u = z[|7\.|]
    he_add(id, (he_ci(scale*z[1], abs(scale)*sqrt(quadcross(u, u)), z[3] - 1), z[2], z[3], z[|4\6|]'))
}

void he_return(string scalar name, string scalar terms)
{
    real colvector z, u
    z = he_combine(terms); u = z[|7\.|]
    st_matrix(name, (he_ci(z[1], sqrt(quadcross(u, u)), z[3] - 1), z[2], z[3]))
}

void he_ratio(string scalar id, string scalar num, string scalar den)
{
    real colvector a, b, u
    real scalar r
    a = he_get(num); b = he_get(den); r = a[1]/b[1]
    u = (a[|7\.|] - r*b[|7\.|])/b[1]
    he_add(id, (he_ci(r, sqrt(quadcross(u, u)), a[3] - 1), a[2], a[3], a[|4\6|]'))
}

// sum(num)/sum(den) with a linearised standard error clustered by runner
void he_mean(string scalar id, string scalar numv, string scalar denv, string scalar sample, string scalar cl, real scalar scale)
{
    real colvector x, d, u, g
    real scalar r, G, se
    struct he_grp scalar A
    x = st_data(., numv, sample); d = (denv == "" ? J(rows(x), 1, 1) : st_data(., denv, sample))
    g = st_data(., cl, sample); A = he_group(g); G = A.G
    r = quadsum(x)/quadsum(d)
    u = x - r*d
    u = panelsum((A.sorted ? u : u[A.o]), A.P)
    se = sqrt(G/(G - 1)*quadcross(u, u))/abs(quadsum(d))
    he_add(id, (he_ci(scale*r, abs(scale)*se, G - 1), rows(x), G))
    st_numscalar("r(mean)", scale*r); st_numscalar("r(se)", abs(scale)*se)
}

he_reset()
end

* ---------------------------------------------------------------- Stata commands
capture program drop heat_fit
program define heat_fit
    syntax varlist(numeric) [if] [in] [aweight], X(varlist numeric) [Z(varlist numeric) FE(varlist numeric) ///
        CLuster(varlist numeric) ID(string) POST(string) PCT(string)]
    if "`cluster'" == "" local cluster runner
    marksample touse, novarlist
    markout `touse' `x' `z' `fe' `cluster'
    local w ""
    if "`weight'" != "" {
        tempvar wv
        quietly generate double `wv' `exp'
        local w "`wv'"
    }
    local rest `varlist'
    while "`rest'" != "" {
        local first : word 1 of `rest'
        local same ""
        local other ""
        foreach y of local rest {
            quietly count if `touse' & missing(`y') != missing(`first')
            if r(N) local other `other' `y'
            else local same `same' `y'
        }
        tempvar in
        quietly generate byte `in' = `touse' & !missing(`first')
        mata: he_fit("`same'", "`x'", "`z'", "`in'", "`fe'", "`cluster'", "`w'", "`id'", "`post'", "`pct'")
        drop `in'
        local rest `other'
    }
end

capture program drop heat_keep
program define heat_keep
    args name ref
    mata: he_keep("`name'", "`ref'")
end

* heat_coef outcome:term          or a combination: heat_coef outcome:term weight outcome:term weight ...
capture program drop heat_coef
program define heat_coef, rclass
    local terms `0'
    if `: word count `terms'' == 1 local terms `terms' 1
    tempname v
    mata: he_return("`v'", "`terms'")
    return scalar b = `v'[1,1]
    return scalar se = `v'[1,2]
    return scalar low = `v'[1,3]
    return scalar high = `v'[1,4]
    return scalar p = `v'[1,5]
    return scalar N = `v'[1,6]
    return scalar runners = `v'[1,7]
end

* heat_lc id, terms(outcome:term weight ...) [scale(#)]
capture program drop heat_lc
program define heat_lc
    syntax anything(name=id), Terms(string) [Scale(real 1)]
    mata: he_lc("`id'", "`terms'", `scale')
end

capture program drop heat_ratio
program define heat_ratio
    syntax anything(name=id), NUM(string) DEN(string)
    mata: he_ratio("`id'", "`num'", "`den'")
end

* heat_mean id [if], num(variable) [den(variable) scale(#)]
capture program drop heat_mean
program define heat_mean
    syntax anything(name=id) [if], NUM(varname numeric) [DEN(varname numeric) Scale(real 1) CLuster(varname numeric)]
    if "`cluster'" == "" local cluster runner
    marksample touse
    markout `touse' `num' `den' `cluster'
    mata: he_mean("`id'", "`num'", "`den'", "`touse'", "`cluster'", `scale')
end

* heat_add id, est(exp) [se(exp) low(exp) high(exp) p(exp) n(exp) runners(exp) hot(exp)]
capture program drop heat_add
program define heat_add
    syntax anything(name=id), Est(string) [SE(string) LOw(string) HIgh(string) P(string) N(string) Runners(string) HOT(string)]
    foreach k in est se low high p n runners hot {
        if `"``k''"' == "" local `k' "."
        tempname s_`k'
        scalar `s_`k'' = ``k''
    }
    mata: he_add("`id'", (st_numscalar("`s_est'"), st_numscalar("`s_se'"), st_numscalar("`s_low'"), st_numscalar("`s_high'"), ///
        st_numscalar("`s_p'"), st_numscalar("`s_n'"), st_numscalar("`s_runners'"), st_numscalar("`s_hot'"), ., .))
end

* writes the estimates stored so far to $HEAT_EST/name.dta and empties the store
capture program drop heat_save
program define heat_save
    args name
    preserve
    clear
    mata: he_write()
    quietly compress id
    quietly duplicates report id
    if r(unique_value) != r(N) {
        display as error "repeated identifiers in `name'"
        duplicates list id
        exit 459
    }
    quietly save "$HEAT_EST/`name'.dta", replace
    display as text "  `name': " _N " estimates"
    restore
    mata: he_reset()
end
