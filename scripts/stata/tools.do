* Shared Mata functions of the standalone reproduction (Stata 15 or later): reading the aggregate files, rebuilding each
* model from its moments, contrasts with clustered standard errors and the number formats of the paper.
*
* For each model, data/aggregate/moments.csv holds A = X'X/n and b = X'y/n for the temperature terms X after the fixed
* effects and the other covariates have been partialled out, and the clustered score covariance M = f sum_g s_g s_g' / n^2
* with f = G/(G-1) (n-1)/(n-k). The coefficients are beta = A^-1 b and their covariance is V = A^-1 M A^-1. For the
* two-way clustered models the file gives V directly (runner and date, computed on the full within design).
* p values and confidence limits use t distributions at both ends of the released interval of runner counts.

capture mata: mata drop heat_*()
mata:
mata set matastrict off

// ------------------------------------------------------------------------------------------------ reading CSV files

// Read a CSV file with all columns as strings into the current dataset and return it as a string matrix.
string matrix heat_read(string scalar path, string rowvector vn)
{
	stata("import delimited using " + char(34) + path + char(34) + ", clear varnames(1) stringcols(_all) encoding(" + char(34) + "utf-8" + char(34) + ") bindquotes(strict)")
	vn = st_varname(1..st_nvar())
	return(st_sdata(., .))
}

real scalar heat_col(string rowvector vn, string scalar name)
{
	real scalar j
	for (j = 1; j <= cols(vn); j++) if (vn[j] == name) return(j)
	_error(3498, "column " + name + " not found")
}

// ------------------------------------------------------------------------------------------------ models

void heat_load(string scalar agg)
{
	external transmorphic HEAT_NAMES, HEAT_A, HEAT_M, HEAT_BETA, HEAT_V, HEAT_INFO, HEAT_SCALE, HEAT_CROSS, HEAT_IDX
	string matrix X
	string rowvector vn, nm
	string colvector id, mid
	real scalar i, j, p, start, k, r, c, val
	real matrix A, M, V, Ai, C
	real colvector b
	transmorphic idx

	HEAT_NAMES = asarray_create(); HEAT_A = asarray_create(); HEAT_M = asarray_create(); HEAT_BETA = asarray_create()
	HEAT_V = asarray_create(); HEAT_INFO = asarray_create(); HEAT_SCALE = asarray_create(); HEAT_CROSS = asarray_create()
	HEAT_IDX = asarray_create()

	X = heat_read(agg + "/models.csv", vn)
	id = X[., heat_col(vn, "model_id")]
	for (i = 1; i <= rows(X); i++) {
		nm = tokens(X[i, heat_col(vn, "terms")])
		asarray(HEAT_NAMES, id[i], nm)
		idx = asarray_create()
		for (j = 1; j <= cols(nm); j++) asarray(idx, nm[j], j)
		asarray(HEAT_IDX, id[i], idx)
		two = (X[i, heat_col(vn, "two_way")] == "True" | X[i, heat_col(vn, "two_way")] == "TRUE")
		glo = strtoreal(X[i, heat_col(vn, "runners_at_least")])
		ghi = strtoreal(X[i, heat_col(vn, "runners_at_most")])
		if (two) {
			g2 = strtoreal(X[i, heat_col(vn, "second_clusters")])
			glo = min((glo, g2))
			ghi = min((ghi, g2))
		}
		asarray(HEAT_INFO, id[i], (two, glo - 1, ghi - 1, strtoreal(X[i, heat_col(vn, "outcome_mean")])))
		asarray(HEAT_SCALE, id[i], X[i, heat_col(vn, "scale")])
	}

	X = heat_read(agg + "/moments.csv", vn)
	X = X[., (heat_col(vn, "model_id"), heat_col(vn, "matrix"), heat_col(vn, "row"), heat_col(vn, "col"), heat_col(vn, "value"))]
	X = sort(X, 1)
	mid = X[., 1]
	start = 1
	for (i = 1; i <= rows(X) + 1; i++) {
		if (i <= rows(X)) if (mid[i] == mid[start]) continue
		// rows start..i-1 belong to model mid[start]
		nm = asarray(HEAT_NAMES, mid[start])
		idx = asarray(HEAT_IDX, mid[start])
		p = cols(nm)
		A = J(p, p, .); M = J(p, p, .); V = J(p, p, .); b = J(p, 1, .)
		for (k = start; k < i; k++) {
			r = asarray(idx, X[k, 3])
			val = strtoreal(X[k, 5])
			if (X[k, 2] == "b") {
				b[r] = val
				continue
			}
			c = asarray(idx, X[k, 4])
			if (X[k, 2] == "A") {
				A[r, c] = val; A[c, r] = val
			}
			else if (X[k, 2] == "M") {
				M[r, c] = val; M[c, r] = val
			}
			else if (X[k, 2] == "V") {
				V[r, c] = val; V[c, r] = val
			}
		}
		if (missing(A) | missing(M) | missing(b)) _error(3351, "incomplete moments for " + mid[start])
		asarray(HEAT_A, mid[start], A)
		asarray(HEAT_M, mid[start], M)
		asarray(HEAT_BETA, mid[start], lusolve(A, b))
		info = asarray(HEAT_INFO, mid[start])
		if (info[1] == 0) {
			Ai = luinv(A)
			V = Ai * M * Ai
		}
		else if (missing(V)) _error(3351, "two-way covariance missing for " + mid[start])
		asarray(HEAT_V, mid[start], (V + V') / 2)
		if (i <= rows(X)) start = i
	}

	X = heat_read(agg + "/cross_moments.csv", vn)
	X = X[., (heat_col(vn, "model_1"), heat_col(vn, "model_2"), heat_col(vn, "row"), heat_col(vn, "col"), heat_col(vn, "value"))]
	for (k = 1; k <= rows(X); k++) {
		key = X[k, 1] + "|" + X[k, 2]
		if (!asarray_contains(HEAT_CROSS, key)) {
			asarray(HEAT_CROSS, key, J(cols(asarray(HEAT_NAMES, X[k, 1])), cols(asarray(HEAT_NAMES, X[k, 2])), .))
		}
		C = asarray(HEAT_CROSS, key)
		C[asarray(asarray(HEAT_IDX, X[k, 1]), X[k, 3]), asarray(asarray(HEAT_IDX, X[k, 2]), X[k, 4])] = strtoreal(X[k, 5])
		asarray(HEAT_CROSS, key, C)
	}
}

// ------------------------------------------------------------------------------------------------ contrasts

real scalar heat_display(real scalar x, string scalar scale)
{
	if (scale == "x100") return(100 * x)
	if (scale == "pct") return(100 * (exp(x) - 1))
	return(x)
}

real scalar heat_display_se(real scalar est, real scalar se, string scalar scale)
{
	if (scale == "x100") return(100 * se)
	if (scale == "pct") return(100 * exp(est) * se)
	return(se)
}

// Results of a contrast: estimate, se, display estimate, display se, ci_low, ci_high (fewer degrees of freedom),
// ci_low_narrow, ci_high_narrow (more degrees of freedom), p value (fewer df), p value (more df), df_min, df_max, F, q.
real rowvector heat_summ(real scalar est, real scalar se, real rowvector info, string scalar scale)
{
	real scalar q1, q2
	q1 = invttail(info[2], 0.025)
	q2 = invttail(info[3], 0.025)
	return((est, se, heat_display(est, scale), heat_display_se(est, se, scale),
	        heat_display(est - q1 * se, scale), heat_display(est + q1 * se, scale),
	        heat_display(est - q2 * se, scale), heat_display(est + q2 * se, scale),
	        2 * ttail(info[2], abs(est / se)), 2 * ttail(info[3], abs(est / se)), info[2], info[3], ., .))
}

real colvector heat_weights(string scalar model, string rowvector terms, real rowvector w)
{
	external transmorphic HEAT_NAMES, HEAT_IDX
	real colvector v
	real scalar j
	transmorphic idx
	v = J(cols(asarray(HEAT_NAMES, model)), 1, 0)
	idx = asarray(HEAT_IDX, model)
	for (j = 1; j <= cols(terms); j++) {
		if (!asarray_contains(idx, terms[j])) _error(3498, "term " + terms[j] + " not in " + model)
		v[asarray(idx, terms[j])] = w[j]
	}
	return(v)
}

real rowvector heat_linear(string scalar model, string rowvector terms, real rowvector w)
{
	external transmorphic HEAT_BETA, HEAT_V, HEAT_INFO, HEAT_SCALE
	real colvector v
	v = heat_weights(model, terms, w)
	return(heat_summ(v' * asarray(HEAT_BETA, model), sqrt(v' * asarray(HEAT_V, model) * v), asarray(HEAT_INFO, model),
	                asarray(HEAT_SCALE, model)))
}

// Difference between two models fitted on the same runs, with the covariance of their scores (cross moment C).
real rowvector heat_timing(string scalar m1, string scalar m2, string rowvector terms, real rowvector w)
{
	external transmorphic HEAT_BETA, HEAT_V, HEAT_A, HEAT_CROSS, HEAT_INFO, HEAT_SCALE
	real colvector v1, v2
	real matrix V12
	real scalar est, var
	v1 = heat_weights(m1, terms, w)
	v2 = heat_weights(m2, terms, w)
	V12 = luinv(asarray(HEAT_A, m1)) * asarray(HEAT_CROSS, m1 + "|" + m2) * luinv(asarray(HEAT_A, m2))
	est = v1' * asarray(HEAT_BETA, m1) - v2' * asarray(HEAT_BETA, m2)
	var = v1' * asarray(HEAT_V, m1) * v1 + v2' * asarray(HEAT_V, m2) * v2 - 2 * v1' * V12 * v2
	return(heat_summ(est, sqrt(var), asarray(HEAT_INFO, m1), asarray(HEAT_SCALE, m1)))
}

real rowvector heat_joint(string scalar model, string rowvector terms)
{
	external transmorphic HEAT_BETA, HEAT_V, HEAT_INFO, HEAT_IDX
	real colvector sel, b, beta
	real matrix V
	real scalar j, q, F
	real rowvector info
	sel = J(cols(terms), 1, .)
	for (j = 1; j <= cols(terms); j++) sel[j] = asarray(asarray(HEAT_IDX, model), terms[j])
	beta = asarray(HEAT_BETA, model)
	V = asarray(HEAT_V, model)
	b = beta[sel]
	q = cols(terms)
	F = (b' * lusolve(V[sel, sel], b)) / q
	info = asarray(HEAT_INFO, model)
	return((., ., ., ., ., ., ., ., Ftail(q, info[2], F), Ftail(q, info[3], F), info[2], info[3], F, q))
}

// Compute every contrast of scripts/spec/contrasts.csv; results are kept in HEAT_EST (id -> results) for later steps.
// A linear contrast with a value in null_value tests that value instead of zero (the share of the clock change against one).
void heat_contrasts(string scalar specfile)
{
	external transmorphic HEAT_EST, HEAT_SCALE, HEAT_INFO
	external string matrix HEAT_EST_INFO
	external real matrix HEAT_EST_VAL
	string matrix S
	string rowvector vn
	real scalar i, h0
	real rowvector r, info
	string scalar type
	HEAT_EST = asarray_create()
	S = heat_read(specfile, vn)
	HEAT_EST_INFO = J(rows(S), 5, "")
	HEAT_EST_VAL = J(rows(S), 14, .)
	for (i = 1; i <= rows(S); i++) {
		type = S[i, heat_col(vn, "type")]
		if (type == "linear") {
			r = heat_linear(S[i, heat_col(vn, "model_id")], tokens(S[i, heat_col(vn, "terms")]),
			               strtoreal(tokens(S[i, heat_col(vn, "weights")])))
			h0 = strtoreal(S[i, heat_col(vn, "null_value")])
			if (!missing(h0)) {
				info = asarray(HEAT_INFO, S[i, heat_col(vn, "model_id")])
				r[9] = 2 * ttail(info[2], abs((r[1] - h0) / r[2]))
				r[10] = 2 * ttail(info[3], abs((r[1] - h0) / r[2]))
			}
		}
		else if (type == "timing") {
			r = heat_timing(S[i, heat_col(vn, "model_id")], S[i, heat_col(vn, "model_2")], tokens(S[i, heat_col(vn, "terms")]),
			               strtoreal(tokens(S[i, heat_col(vn, "weights")])))
		}
		else if (type == "joint") {
			r = heat_joint(S[i, heat_col(vn, "model_id")], tokens(S[i, heat_col(vn, "terms")]))
		}
		else _error(3498, "unknown contrast type " + type)
		asarray(HEAT_EST, S[i, heat_col(vn, "id")], r)
		HEAT_EST_INFO[i, .] = (S[i, heat_col(vn, "id")], S[i, heat_col(vn, "model_id")], S[i, heat_col(vn, "quantity")], type,
		                      asarray(HEAT_SCALE, S[i, heat_col(vn, "model_id")]))
		HEAT_EST_VAL[i, .] = r
	}
}

// Put the contrasts into the current dataset (one observation per contrast).
void heat_contrasts_to_data()
{
	external string matrix HEAT_EST_INFO
	external real matrix HEAT_EST_VAL
	string rowvector sn, nn
	real scalar j
	stata("clear")
	st_addobs(rows(HEAT_EST_INFO))
	sn = ("id", "model_id", "quantity", "type", "scale")
	nn = ("estimate", "se", "display_estimate", "display_se", "ci_low", "ci_high", "ci_low_narrow", "ci_high_narrow",
	      "p_value", "p_value_min", "df_min", "df_max", "F_statistic", "numerator_df")
	for (j = 1; j <= cols(sn); j++) {
		(void) st_addvar("str" + strofreal(max((1, max(strlen(HEAT_EST_INFO[., j]))))), sn[j])
		st_sstore(., sn[j], HEAT_EST_INFO[., j])
	}
	for (j = 1; j <= cols(nn); j++) {
		(void) st_addvar("double", nn[j])
		st_store(., nn[j], HEAT_EST_VAL[., j])
	}
}

real rowvector heat_get(string scalar id)
{
	external transmorphic HEAT_EST
	if (!asarray_contains(HEAT_EST, id)) _error(3498, "unknown contrast " + id)
	return(asarray(HEAT_EST, id))
}

// ------------------------------------------------------------------------------------------------ formats of the paper

string scalar heat_num(real scalar x, real scalar d)
{
	string scalar s, z, f
	if (missing(x)) return("")
	f = "%32." + strofreal(d) + "fc"
	s = strtrim(strofreal(x, f))
	z = strtrim(strofreal(0, f))
	if (s == "-" + z) return(z)
	if (substr(s, 1, 1) == "-") s = uchar(8722) + substr(s, 2, .)
	return(s)
}

string scalar heat_ci(real scalar lo, real scalar hi, real scalar d)
{
	return(heat_num(lo, d) + " to " + heat_num(hi, d))
}

string scalar heat_p(real scalar p)
{
	if (p < 0.001) return("< 0.001")
	return("= " + strtrim(strofreal(p, "%9.3f")))
}

string scalar heat_stars(real scalar p)
{
	if (missing(p)) return("")
	if (p < 0.01) return("***")
	if (p < 0.05) return("**")
	if (p < 0.10) return("*")
	return("")
}

string scalar heat_html(string scalar x)
{
	return(subinstr(subinstr(subinstr(x, "&", "&amp;"), "<", "&lt;"), ">", "&gt;"))
}

void heat_write_lines(string scalar path, string colvector lines)
{
	real scalar fh, i
	if (fileexists(path)) unlink(path)
	fh = fopen(path, "w")
	for (i = 1; i <= rows(lines); i++) fput(fh, lines[i])
	fclose(fh)
}

real rowvector heat_rcs_raw(real scalar z, real rowvector k)
{
	real scalar h
	h = max((z - k[1], 0))^3 - max((z - k[2], 0))^3 * (k[3] - k[1]) / (k[3] - k[2]) + max((z - k[3], 0))^3 * (k[2] - k[1]) / (k[3] - k[2])
	return((z, h / (k[3] - k[1])^2))
}

// Restricted cubic spline of the paper: x = (t - 20)/10, linear term and one natural cubic term divided by (k3 - k1)^2.
real rowvector heat_rcs(real scalar t)
{
	real rowvector k, r0, r1
	k = ((4.064111328125023, 15.399438476562523, 27.64072875976565) :- 20) :/ 10
	r1 = heat_rcs_raw((t - 20) / 10, k)
	r0 = heat_rcs_raw(0, k)
	return(r1 - r0)
}

end
