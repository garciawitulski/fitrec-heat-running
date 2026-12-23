* Mata functions for the thermal profile of a day: the temperature that a run would meet at any start time.
*
* The hourly series of a grid cell and a day form a block of 72 values: the UTC hours that start 14 hours before local noon
* (code/R/01_inputs.R). A run that starts at a given local minute and lasts d minutes meets the mean of the hourly values
* from the last whole hour at or before its start to the first one at or after its end. The temperature is missing if one
* of those hours is missing.

version 15
capture mata: mata drop th_*()

mata:
mata set matastrict off

struct th_series {
    real colvector cum, mis       // cumulative sums and counts of missing hours; 73 values per block, blocks stacked
}

struct th_series scalar th_build(real matrix H)
{
    struct th_series scalar S
    real matrix X
    real scalar h
    X = J(rows(H), 73, 0)
    for (h = 1; h <= 72; h++) X[,h + 1] = X[,h] + editmissing(H[,h], 0)
    S.cum = vec(X')
    for (h = 1; h <= 72; h++) X[,h + 1] = X[,h] + (H[,h] :>= .)
    S.mis = vec(X')
    return(S)
}

// Temperature met by runs of dur minutes that start at the local minutes in starts, on the day of block b.
// noon = UTC second of local noon, base = UTC second of the first hour of the block.
real colvector th_mean(struct th_series scalar S, real scalar b, real scalar noon, real scalar base,
                       real colvector starts, real scalar dur)
{
    real colvector st, i0, i1, ok, m
    real matrix bad
    real scalar o
    st = noon :- (720 :- starts)*60
    i0 = floor((st :- base)/3600)
    i1 = ceil(((st :+ dur*60) :- base)/3600)
    ok = (i0 :>= 0) :& (i1 :<= 71) :& (i1 :>= i0)
    if (!all(ok)) {
        i0 = editmissing(i0:*ok, 0)
        i1 = editmissing(i1:*ok, 0)
    }
    o = (b - 1)*73 + 1
    m = (S.cum[o :+ i1 :+ 1] - S.cum[o :+ i0]):/(i1 - i0 :+ 1)
    bad = selectindex((ok :== 0) :| (S.mis[o :+ i1 :+ 1] :!= S.mis[o :+ i0]))
    if (length(bad)) m[bad] = J(length(bad), 1, .)
    return(m)
}

// The same with the series interpolated linearly between hours: exact time average over the run.
// H is the row of 72 hourly values of the block.
real colvector th_linear(real rowvector H, real scalar noon, real scalar base, real colvector starts, real scalar dur)
{
    real colvector st, x0, x1, out, v, C
    real scalar r, k0, k1, hi, f0, f1
    v = H'
    C = 0 \ runningsum(0.5*(editmissing(v[|1\71|], 0) + editmissing(v[|2\72|], 0)))
    st = noon :- (720 :- starts)*60
    x0 = (st :- base)/3600
    x1 = ((st :+ dur*60) :- base)/3600
    out = J(rows(starts), 1, .)
    for (r = 1; r <= rows(starts); r++) {
        if (!(x0[r] >= 0 & x1[r] <= 71 & x1[r] > x0[r])) continue
        k0 = min((floor(x0[r]), 70)); k1 = min((floor(x1[r]), 70)); hi = ceil(x1[r])
        if (missing(v[|k0 + 1 \ hi + 1|])) continue
        f0 = x0[r] - k0; f1 = x1[r] - k1
        out[r] = (C[k1 + 1] + f1*v[k1 + 1] + (f1 > 0 ? 0.5*f1^2*(v[k1 + 2] - v[k1 + 1]) : 0)
                - C[k0 + 1] - f0*v[k0 + 1] - (f0 > 0 ? 0.5*f0^2*(v[k0 + 2] - v[k0 + 1]) : 0))/(x1[r] - x0[r])
    }
    return(out)
}

// Half-hour grid of feasible starts, 05:00 to 21:30, in minutes after midnight.
real colvector th_grid()
{
    return(range(300, 1290, 30))
}

// Mean, or missing if any value is missing.
real scalar th_full(real colvector x)
{
    return(missing(x) ? . : mean(x))
}

// Quantiles by linear interpolation between order statistics (definition 7 of Hyndman and Fan). The two forms of the
// interpolation avoid rounding error when both neighbours are equal, which matters for comparisons with a start time.
real rowvector th_quantile(real colvector x, real rowvector p)
{
    real colvector s
    real rowvector q
    real scalar i, h, t, a, b
    s = sort(x, 1)
    q = J(1, cols(p), .)
    for (i = 1; i <= cols(p); i++) {
        h = (rows(s) - 1)*p[i]
        t = h - floor(h)
        a = s[floor(h) + 1]; b = s[min((floor(h) + 2, rows(s)))]
        q[i] = (t >= 0.5 ? b - (b - a)*(1 - t) : a + (b - a)*t)
    }
    return(q)
}

real scalar th_median(real colvector x)
{
    real colvector s
    real scalar n
    s = sort(x, 1); n = rows(s)
    return(mod(n, 2) ? s[(n + 1)/2] : (s[n/2] + s[n/2 + 1])/2)
}

// Days between two days of the year, around the end of the year.
real colvector th_circular(real colvector a, real scalar b)
{
    real colvector d
    d = abs(a :- b)
    return(rowmin((d, 365 :- d)))
}

// Hourly values of the blocks of the runs in memory, in the order of the block numbers: columns stub0, stub1, ... of file.
real matrix th_hours(string scalar file, string scalar stub, real scalar hours)
{
    string rowvector v
    real scalar h
    real matrix H
    v = J(1, hours, "")
    for (h = 1; h <= hours; h++) v[h] = stub + strofreal(h - 1)
    stata("preserve")
    stata("quietly use block " + invtokens(v) + `" using ""' + file + `"", clear"')
    stata("sort block")
    if (st_nobs() != max(st_data(., "block"))) _error(3498, "blocks are not numbered 1, 2, ...")
    H = st_data(., v)
    stata("restore")
    return(H)
}
end
