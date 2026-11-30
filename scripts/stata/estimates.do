* Step 1. Every contrast reported in the paper, from the aggregate moments.
* Reads data/aggregate/ and scripts/spec/contrasts.csv; writes estimates/contrasts.csv and estimates/contrasts.dta (one row
* per contrast). The contrasts stay in Mata (HEAT_EST) for the tables and the numbers of the text.

capture mkdir "$HEAT_OUT/estimates"
mata: heat_load("$HEAT_REPO/data/aggregate")
mata: heat_contrasts("$HEAT_REPO/scripts/spec/contrasts.csv")

* The spline weights in the specification equal the basis of the paper (P95 against the median).
mata:
vn = J(1, 0, "")
S = heat_read(st_global("HEAT_REPO") + "/scripts/spec/contrasts.csv", vn)
i = selectindex(S[., heat_col(vn, "id")] :== "spline/session/gap|spline_P95")
w = strtoreal(tokens(S[i, heat_col(vn, "weights")]))
d = heat_rcs(30.50571594238283) - heat_rcs(15.399438476562523)
assert(max(abs(w - d)) <= 1e-12)
end

mata: heat_contrasts_to_data()
format estimate-numerator_df %21.0g
quietly compress
save "$HEAT_OUT/estimates/contrasts.dta", replace
export delimited using "$HEAT_OUT/estimates/contrasts.csv", replace
noisily display as text "  " _N " contrasts"
