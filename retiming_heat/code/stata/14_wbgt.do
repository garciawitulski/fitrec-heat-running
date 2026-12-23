* Heat avoided in wet-bulb globe temperature (WBGT), with the seasonal routine and the rule used for air temperature.
*
* WBGT = 0.7 Tnwb + 0.2 Tg + 0.1 Ta, where the natural wet-bulb temperature Tnwb and the globe temperature Tg solve the heat
* balances of a wetted wick and of a black globe of 5.08 cm (Liljegren et al. 2008, J. Occup. Environ. Hyg. 5(10), 645-655;
* the constants are those of the published model). Inputs of a whole hour h: air and dew-point temperature, pressure and wind
* speed at h, and the mean solar irradiance over [h - 1 h, h + 1 h]. Wind at 2 m from 10 m with the logarithmic profile over
* short grass. When the sun is up for a share f of the two hours, the WBGT is f times the value with the irradiance and the
* solar elevation of the sunlit part plus (1 - f) times the value in the shade.

capture mata: mata drop wb_*()
mata:
mata set matastrict off

real matrix wb_esat(real matrix tk)
{
    return(1.004*6.1121*exp(17.502*(tk :- 273.15):/(tk :- 32.18)))
}
real colvector wb_viscosity(real colvector tk)
{
    return(2.6693e-6*sqrt(28.97*tk):/(3.617^2*((tk/97 :- 2.9)/0.4*(-0.034) :+ 1.048)))
}
real colvector wb_evaporation(real colvector tk)
{
    return((313.15 :- tk)/30*(-71100) :+ 2.4073e6)
}

// One update of the temperature of the globe (kind = 1) or of the wick (kind = 2).
// Columns of Q: air temperature (K), pressure (hPa), wind speed (m/s), sky term, solar term of the globe, solar term of the
// wick, vapour pressure (hPa).
real colvector wb_update(real scalar kind, real matrix Q, real colvector prev)
{
    real scalar rair, cp, pr, s, d
    real colvector tref, h, re, mu, density, sc, e
    rair = 8314.34/28.97; cp = 1003.5; pr = cp/(cp + 1.25*rair); s = 5.6696e-8*0.95
    tref = 0.5*(prev + Q[,1]); mu = wb_viscosity(tref)
    density = (Q[,2]*100):/(rair*tref)
    d = (kind == 1 ? 0.0508 : 0.007)
    re = (Q[,3]:*density*d):/mu
    if (kind == 1) {
        h = (2 :+ 0.6*sqrt(re)*pr^0.3333):*((cp + 1.25*rair)*mu)/d
        e = Q[,4] - h/s:*(prev - Q[,1]) + Q[,5]
        return(sqrt(sqrt(e)))                                    // missing if the balance is negative
    }
    h = 0.281*re:^0.6*pr^0.44:*((cp + 1.25*rair)*mu)/d
    // diffusivity of water vapour in air
    e = (3.640e-4*(tref/sqrt(132*647.3)):^2.334*(36.4*218)^(1/3)*(132*647.3)^(5/12)*sqrt(1/28.97 + 1/18.015)):/(Q[,2]/1013.25)*1e-4
    sc = mu:/(density:*e)
    e = wb_esat(prev)
    return(Q[,1] - wb_evaporation(tref)/(cp*28.97/18.015):*(e - Q[,7]):/(Q[,2] - e):*(pr:/sc):^0.56 + (s*(Q[,4] - prev:^4) + Q[,6]):/h)
}

// Fixed point of the update: secant method, and the damped iteration of the published code for what it leaves unsettled.
real colvector wb_solve(real scalar kind, real matrix Q, real colvector first, real colvector second)
{
    real colvector out, xa, xb, fa, fb, den, step, xn, fn, done, prev
    real matrix id, keep
    real scalar i
    out = J(rows(Q), 1, .)
    id = (1::rows(Q)); xa = first; xb = second
    xb = xb + (abs(xb - xa) :< 1e-3):*(xa - xb :+ 0.5)
    fa = wb_update(kind, Q, xa) - xa; fb = wb_update(kind, Q, xb) - xb
    for (i = 1; i <= 60; i++) {
        den = fb - fa
        step = editmissing(fb:*(xb - xa):/(den + (abs(den) :<= 1e-14)), 0):*(abs(den) :> 1e-14)
        step = step:*(abs(step) :<= 15) + 15*sign(step):*(abs(step) :> 15)
        xn = xb - step
        fn = wb_update(kind, Q[id,], xn) - xn
        done = (abs(xn - xb) :< 1e-4) :& (abs(fn) :< 1e-3)
        keep = selectindex(done)
        if (length(keep)) out[id[keep]] = xn[keep]
        keep = selectindex((done :== 0) :& (fn :< .))
        if (!length(keep)) break
        id = id[keep]; xa = xb[keep]; fa = fb[keep]; xb = xn[keep]; fb = fn[keep]
    }
    id = selectindex(out :>= .)
    if (length(id)) {
        prev = first[id]
        for (i = 1; i <= 3000; i++) {
            fn = wb_update(kind, Q[id,], prev)
            done = abs(fn - prev) :< 1e-4
            prev = 0.9*prev + 0.1*fn
            keep = selectindex(done)
            if (length(keep)) out[id[keep]] = prev[keep]
            keep = selectindex((done :== 0) :& (prev :< .))
            if (!length(keep)) break
            id = id[keep]; prev = prev[keep]
        }
    }
    return(out)
}

// WBGT (deg C). ta, td in deg C, p in hPa, v = wind at 2 m, sun0 = irradiance (W/m2), mu = cosine of the solar zenith angle,
// dist2 = inverse squared distance to the sun; sun0 = 0 gives the value in the shade. No input may be missing.
real colvector wb_wbgt(real colvector ta, real colvector td, real colvector p, real colvector v, real colvector sun0,
                       real colvector mu, real colvector dist2)
{
    real matrix Q
    real colvector tk, tdk, e, toa, sun, norm, f, c, sky, gs, ws, tg, tw
    tk = ta :+ 273.15; tdk = rowmin((td :+ 273.15, tk)); e = wb_esat(tdk)
    toa = 1367*mu:*(mu :>= 0.00873):*dist2
    norm = editmissing(sun0:/toa, 0)
    norm = rowmin((norm, J(rows(norm), 1, 0.85)))
    sun = norm:*toa
    f = editmissing(exp(3 :- (1.34*norm + 1.65:/norm)), 0)
    f = rowmin((f, J(rows(f), 1, 0.9)))
    c = mu + (mu :<= 0):*(0.01 :- mu)
    c = rowmax((c, J(rows(c), 1, 0.00873)))
    sky = 0.5*(0.575*e:^0.143:*tk:^4 + 0.999*tk:^4)
    gs = sun/(2*5.6696e-8*0.95)*(1 - 0.05):*(f:*(1:/(2*c) :- 1) :+ 1 :+ 0.45)
    ws = (1 - 0.4)*sun:*((1 :- f)*(1 + 0.25*0.007/0.0254) + f:*(tan(acos(c))/pi() :+ 0.25*0.007/0.0254) :+ 0.45)
    Q = tk, p, rowmax((v, J(rows(v), 1, 0.13))), sky, gs, ws, e
    tg = wb_solve(1, Q, tk, tk + 0.02*sun :+ 2)
    tw = wb_solve(2, Q, tdk, 0.5*(tdk + tk) :+ 0.5)
    return(0.7*(tw :- 273.15) + 0.2*(tg :- 273.15) + 0.1*(tk :- 273.15))
}

// Cosine of the solar zenith angle and inverse squared distance to the sun at UTC seconds t (Spencer 1971).
void wb_sun(real colvector t, real colvector lat, real colvector lon, real colvector cosz, real colvector dist2)
{
    real colvector day, date, y, g, frac, decl, eqt, ha, la
    day = t/86400; date = floor(day) :+ mdy(1, 1, 1970); frac = day - floor(day); y = year(date)
    g = 2*pi()*(doy(date) :- 1 + frac):/(365 :+ (((mod(y, 4) :== 0) :& (mod(y, 100) :!= 0)) :| (mod(y, 400) :== 0)))
    decl = 0.006918 :- 0.399912*cos(g) + 0.070257*sin(g) - 0.006758*cos(2*g) + 0.000907*sin(2*g) - 0.002697*cos(3*g) + 0.00148*sin(3*g)
    eqt = 229.18*(0.000075 :+ 0.001868*cos(g) - 0.032077*sin(g) - 0.014615*cos(2*g) - 0.040849*sin(2*g))
    ha = ((frac*1440 + eqt + 4*lon)/4 :- 180)*pi()/180
    la = lat*pi()/180
    cosz = sin(la):*sin(decl) + cos(la):*cos(decl):*cos(ha)
    dist2 = 1.00011 :+ 0.034221*cos(g) + 0.00128*sin(g) + 0.000719*cos(2*g) + 0.000077*sin(2*g)
}

// Hourly WBGT of every block, in the shade and in the open, for its first `hours' hours
void wb_series(string scalar work, real colvector base, real scalar hours, real matrix shade, real matrix open)
{
    real matrix T, D, W, P, R, C, ok, lit
    real colvector row, hr, t, ta, td, p, v, sun, la, lo, acc, up, c, d2, f, mu, a, b, none
    real scalar n, from, to, i, w
    T = th_hours(work + "/hourly_air.dta", "t", 72)[|1, 1 \ ., hours|]
    D = th_hours(work + "/hourly_air.dta", "d", 72)[|1, 1 \ ., hours|]
    W = th_hours(work + "/hourly_wbgt.dta", "w", 72)[|1, 1 \ ., hours|]
    P = th_hours(work + "/hourly_wbgt.dta", "p", 72)[|1, 1 \ ., hours|]
    R = th_hours(work + "/hourly_wbgt.dta", "s", 73)[|1, 1 \ ., hours + 1|]
    stata("preserve")
    stata(`"quietly use block lat lon using "$HEAT_WORK/hourly_wbgt.dta", clear"')
    stata("sort block")
    C = st_data(., ("lat", "lon"))
    stata("restore")
    n = rows(T); shade = open = J(n, hours, .)
    for (from = 1; from <= n; from = from + 2000) {
        to = min((from + 1999, n))
        row = (from::to)#J(hours, 1, 1); hr = J(to - from + 1, 1, 1)#(0::(hours - 1))
        ta = vec(T[|from, 1 \ to, hours|]'); td = vec(D[|from, 1 \ to, hours|]'); p = vec(P[|from, 1 \ to, hours|]')
        v = vec(W[|from, 1 \ to, hours|]')*4.87/ln(67.8*10 - 5.42)
        sun = vec(0.5*(R[|from, 1 \ to, hours|] + R[|from, 2 \ to, hours + 1|])')
        la = C[row, 1]; lo = C[row, 2]; t = base[row] + 3600*hr
        // sun over [h - 1 h, h + 1 h]: trapezoidal rule with 12 steps
        acc = up = J(rows(t), 1, 0); c = d2 = .
        for (i = 0; i <= 12; i++) {
            wb_sun(t :+ (i - 6)*600, la, lo, c, d2)
            w = (i == 0 | i == 12 ? 1/24 : 1/12)
            acc = acc + w*c:*(c :> 0); up = up + w*(c :> 0)
        }
        wb_sun(t, la, lo, c, d2)
        mu = editmissing(acc:/up, 0)
        f = up:*(up :>= 0.02); f = f + (f :> 0.999):*(1 :- f)
        a = b = J(rows(t), 1, .)
        ok = selectindex((ta :< .) :& (td :< .) :& (p :< .) :& (v :< .))
        if (length(ok)) {
            none = J(rows(ok), 1, 0)
            a[ok] = wb_wbgt(ta[ok], td[ok], p[ok], v[ok], none, none, none)
        }
        b = a
        lit = selectindex((f :> 0) :& (sun :< .) :& (ta :< .) :& (td :< .) :& (p :< .) :& (v :< .))
        if (length(lit)) b[lit] = f[lit]:*wb_wbgt(ta[lit], td[lit], p[lit], v[lit], rowmax((sun[lit], J(rows(lit), 1, 0))):/f[lit],
                                                  mu[lit], d2[lit]) + (1 :- f[lit]):*a[lit]
        ok = selectindex(sun :>= .)
        if (length(ok)) b[ok] = J(length(ok), 1, .)
        shade[|from, 1 \ to, hours|] = colshape(a, hours); open[|from, 1 \ to, hours|] = colshape(b, hours)
    }
}

// Heat avoided, relief and relief at the runner's own starts in each index; runs in the order of the data
void wb_measures(string scalar work)
{
    struct th_series scalar S
    real matrix X, R, P, shade, open, Z
    real colvector base, start, stop, tt, use, one
    real scalar n, i, j, k, hours
    X = st_data(., ("block", "noon_utc", "base_utc", "start_minutes_local", "duration_minutes"))
    n = rows(X)
    start = rowmax((X[,4], J(n, 1, 1290))); stop = X[,2] - (720 :- start)*60 + X[,5]*60
    hours = min((max(ceil((stop - X[,3])/3600)) + 1, 72))
    one = J(max(X[,1]), 1, .); one[X[,1]] = X[,3]
    wb_series(work, one, hours, shade, open)
    stata("preserve")
    stata(`"quietly use "$HEAT_WORK/_routine_rows.dta", clear"')
    R = st_data(., ("row", "start_ref"))
    stata("restore")
    P = panelsetup(R, 1)
    for (k = 1; k <= 2; k++) {
        // stored in single precision, as in the published measures; unused hours are missing
        S = th_build((floatround(k == 1 ? shade : open), J(rows(shade), 72 - hours, .)))
        Z = J(n, 3, .)
        for (i = 1; i <= rows(P); i++) {
            j = R[P[i,1], 1]
            tt = th_mean(S, X[j,1], X[j,2], X[j,3], X[j,4] \ R[|P[i,1], 2 \ P[i,2], 2|] \ th_grid(), X[j,5])
            use = tt[|2 \ P[i,2] - P[i,1] + 2|]
            if (missing(use)) continue
            Z[j,1] = mean(use) - tt[1]
            Z[j,2] = mean(use) - min(tt[|P[i,2] - P[i,1] + 3 \ .|])
            Z[j,3] = mean(use) - min(use)
        }
        st_store(., st_addvar("double", ("av_", "rel_", "relown_") :+ (k == 1 ? "wbgt_shade" : "wbgt")), Z)
    }
}
end

use "$HEAT_WORK/runs.dta", clear
drop gap_c
quietly merge 1:1 session_id using "$HEAT_WORK/measures.dta", assert(match) nogenerate
* The measures do not depend on the comparison days: they are computed in the first round and read in the second.
if "$HEAT_REF" == "10_25" {
    quietly merge 1:1 session_id using "$HEAT_WORK/run_times.dta", assert(match) nogenerate
    sort runner day start_minutes_local session_id
    quietly generate long row = _n
    preserve
    keep session_id row
    tempfile rows
    quietly save `rows'
    use "$HEAT_WORK/routine.dta", clear
    quietly merge m:1 session_id using `rows', keep(match) nogenerate
    sort row start_ref
    quietly save "$HEAT_WORK/_routine_rows.dta", replace
    restore
    mata: wb_measures("$HEAT_WORK")
    erase "$HEAT_WORK/_routine_rows.dta"
    preserve
    keep session_id av_wbgt* rel_wbgt* relown_wbgt*
    quietly save "$HEAT_WORK/wbgt.dta", replace
    restore
}
else quietly merge 1:1 session_id using "$HEAT_WORK/wbgt.dta", assert(match) nogenerate
quietly generate double av_ta = avoided_season
quietly keep if modelled & !missing(avoided_season, relief_season, relief_own_season, av_wbgt_shade, rel_wbgt_shade, ///
    relown_wbgt_shade, av_wbgt, rel_wbgt, relown_wbgt)
local y av_ta av_wbgt_shade av_wbgt
heat_fit `y', x($HEAT_BINS) id(wbgt/common/c1) post(D30plus)
heat_fit `y', x($HEAT_BINS) z($HEAT_Z2) id(wbgt/common/c2) post(D30plus)
heat_fit `y', x($HEAT_BINS) z($HEAT_Z2) fe(runner) id(wbgt/common/c3) post(D30plus)
heat_fit `y', x($HEAT_BINS) z($HEAT_Z4) fe(runner) id(wbgt/common/c4) post(D30plus)
foreach s in runner_month country_ym country_week runner_ym {
    heat_fit `y', x($HEAT_BINS) z($HEAT_Z4) fe(${FE_`s'}) id(wbgt/common/`s') post(D30plus)
}
quietly generate double rel_ta = relief_season
foreach v in ta wbgt_shade wbgt {
    heat_fit av_`v' rel_`v', x($HEAT_BINS) z($HEAT_Z4) fe(runner_ym)
    heat_lc wbgt/common/runner_ym/rel_`v'/D30plus, terms("rel_`v':D30plus 1")
    heat_ratio wbgt/common/runner_ym/av_over_rel_`v'/D30plus, num(av_`v':D30plus) den(rel_`v':D30plus)
    heat_mean wbgt/common/raw/av_over_rel_`v'/mean_hot if D30plus, num(av_`v') den(rel_`v')
}
heat_save wbgt
