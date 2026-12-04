* Step 4. Numbers quoted in the text, from the contrasts and the aggregate descriptive files.
* scripts/spec/text_numbers.csv defines each number as an expression. Tokens are replaced by values before evaluation:
*   {E:id} estimate, {L:id} and {H:id} confidence limits, {P:id} p value of contrast `id' (display scale);
*   {M:model} mean outcome of a model; {D:table/bin/quantity} data/aggregate/descriptives.csv;
*   {B:outcome/basis/field} data/aggregate/lee_bounds.csv; {N:macro} a descriptive number printed in the paper.
* Confidence limits and p values are evaluated at both ends of the released interval of runner counts.

capture mkdir "$HEAT_OUT/text"

mata:
void heat_text_maps(string scalar repo)
{
	external transmorphic HEAT_DESC, HEAT_LEE, HEAT_PRINTED
	string matrix X
	string rowvector vn, fields
	real scalar i, j
	HEAT_DESC = asarray_create()
	agg=st_global("HEAT_AGG")
	if (agg=="") agg=repo+"/data/aggregate"
	X = heat_read(agg + "/descriptives.csv", vn)
	for (i = 1; i <= rows(X); i++) {
		asarray(HEAT_DESC, X[i, heat_col(vn, "table")] + "/" + X[i, heat_col(vn, "bin")] + "/" + X[i, heat_col(vn, "quantity")],
		        strtoreal(X[i, heat_col(vn, "value")]))
	}
	HEAT_LEE = asarray_create()
	X = heat_read(agg + "/lee_bounds.csv", vn)
	fields = ("trimming_share", "q_reference", "lower_bound", "upper_bound", "lower_bound_2_5_percentile", "upper_bound_97_5_percentile")
	for (i = 1; i <= rows(X); i++) {
		for (j = 1; j <= cols(fields); j++) {
            if(!sum(vn:==fields[j])) continue
			asarray(HEAT_LEE, X[i, heat_col(vn, "outcome_id")] + "/" + X[i, heat_col(vn, "trimming_basis")] + "/" + fields[j],
			        strtoreal(X[i, heat_col(vn, fields[j])]))
		}
	}
	HEAT_PRINTED = asarray_create()
	X = heat_read(repo + "/data/published/numbers.csv", vn)
	for (i = 1; i <= rows(X); i++) asarray(HEAT_PRINTED, X[i, heat_col(vn, "macro")], strtoreal(X[i, heat_col(vn, "printed")]))
}

real scalar heat_token(string scalar kind, string scalar key, real scalar variant)
{
	external transmorphic HEAT_DESC, HEAT_LEE, HEAT_PRINTED, HEAT_INFO
	real rowvector r
	transmorphic A
	if (kind == "E" | kind == "L" | kind == "H" | kind == "P") {
		r = heat_get(key)
		if (kind == "E") return(r[3])
		if (kind == "L") return(variant == 1 ? r[5] : r[7])
		if (kind == "H") return(variant == 1 ? r[6] : r[8])
		return(variant == 1 ? r[9] : r[10])
	}
	if (kind == "M") {
		r = asarray(HEAT_INFO, key)
		return(r[4])
	}
	if (kind == "D") A = HEAT_DESC
	else if (kind == "B") A = HEAT_LEE
	else if (kind == "N") A = HEAT_PRINTED
	else _error(3498, "unknown token " + kind)
	if (!asarray_contains(A, key)) _error(3498, "no value for {" + kind + ":" + key + "}")
	return(asarray(A, key))
}

real scalar heat_eval(string scalar expr, real scalar variant)
{
	string scalar tok, kind, key
	real scalar v
	while (regexm(expr, "[{]([A-Z]):([^}]*)[}]")) {
		tok = regexs(0)
		kind = regexs(1)
		key = regexs(2)
		v = heat_token(kind, key, variant)
		if (missing(v)) _error(3498, "missing value for " + tok)
		expr = subinstr(expr, tok, "(" + strtrim(strofreal(v, "%21.0g")) + ")", 1)
	}
	stata("scalar __heat_v = " + expr)
	return(st_numscalar("__heat_v"))
}

string matrix heat_text(string scalar specfile)
{
	string matrix S, R
	string rowvector vn
	string scalar style
	real scalar i, d, variant
	S = heat_read(specfile, vn)
	R = J(rows(S), 3, "")
	for (i = 1; i <= rows(S); i++) {
		d = strtoreal(S[i, heat_col(vn, "digits")])
		style = S[i, heat_col(vn, "style")]
		R[i, 1] = S[i, heat_col(vn, "macro")]
		for (variant = 1; variant <= 2; variant++) {
			if (style == "num") R[i, 1 + variant] = heat_num(heat_eval(S[i, heat_col(vn, "expr")], variant), d)
			else if (style == "ci") R[i, 1 + variant] = heat_ci(heat_eval(S[i, heat_col(vn, "expr")], variant), heat_eval(S[i, heat_col(vn, "expr_high")], variant), d)
			else if (style == "pval") R[i, 1 + variant] = heat_p(heat_eval(S[i, heat_col(vn, "expr")], variant))
			else _error(3498, "unknown style " + style)
		}
	}
	return(R)
}
end

mata:
heat_text_maps(st_global("HEAT_REPO"))
HEAT_TEXT = heat_text(st_global("HEAT_REPO") + "/scripts/spec/text_numbers.csv")
stata("clear")
st_addobs(rows(HEAT_TEXT))
(void) st_addvar("str" + strofreal(max(strlen(HEAT_TEXT[., 1]))), "macro")
(void) st_addvar("str" + strofreal(max(strlen(HEAT_TEXT[., 2]))), "value")
(void) st_addvar("str" + strofreal(max(strlen(HEAT_TEXT[., 3]))), "value_alternative")
st_sstore(., ("macro", "value", "value_alternative"), HEAT_TEXT)
end
scalar drop __heat_v
export delimited using "$HEAT_OUT/text/text_numbers.csv", replace
noisily display as text "  " _N " numbers in the text"
