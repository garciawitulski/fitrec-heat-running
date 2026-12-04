* Step 2. Tables 1 to 3 and S1 to S4.
* Tables 1 to 3 and S2 to S4 are filled from the contrasts following scripts/spec/tables.csv: coefficient with stars and,
* below it, the standard error in parentheses; p values of tests (kind p, or plt with values below 0.001 printed as <0.001);
* and, in Table S4, the released counts and the numbers of time zones and switches from data/aggregate/descriptives.csv
* (kind desc). Table S1 reproduces the printed descriptive statistics (data/published/tableS1_cells.csv). Each table is
* written as CSV (the layout of the paper) and HTML; all cells of the regression tables are also written to
* tables/table_cells.csv, which checks.do compares with the paper.

capture mkdir "$HEAT_OUT/tables"

mata:
// Values of data/aggregate/descriptives.csv by key table/bin/quantity (the count rows of Table S4).
transmorphic heat_desc_map(string scalar path)
{
	transmorphic A
	string matrix X
	string rowvector vn
	real scalar i
	A = asarray_create()
	X = heat_read(path, vn)
	for (i = 1; i <= rows(X); i++) {
		asarray(A, X[i, heat_col(vn, "table")] + "/" + X[i, heat_col(vn, "bin")] + "/" + X[i, heat_col(vn, "quantity")],
		        strtoreal(X[i, heat_col(vn, "value")]))
	}
	return(A)
}

// p value in a table cell, with values below 0.001 printed as <0.001.
string scalar heat_plt(real scalar p, real scalar d)
{
	if (missing(p)) return("")
	if (p < 0.001) return("<0.001")
	return(heat_num(p, d))
}

// Cells of the regression tables: table, panel, row_order, row, column, kind, printed, stars, alternative printed and stars.
string matrix heat_cells(string scalar layoutfile, string scalar descfile)
{
	transmorphic D
	string matrix L, C
	string rowvector vn
	real scalar i, d, n, v
	real rowvector r
	string scalar kind, key
	D = heat_desc_map(descfile)
	L = heat_read(layoutfile, vn)
	C = J(0, 10, "")
	for (i = 1; i <= rows(L); i++) {
		d = strtoreal(L[i, heat_col(vn, "digits")])
		kind = L[i, heat_col(vn, "kind")]
		base = (L[i, heat_col(vn, "table")], L[i, heat_col(vn, "panel")], L[i, heat_col(vn, "row_order")],
		        L[i, heat_col(vn, "row")], L[i, heat_col(vn, "column")])
		if (kind == "desc") {
			key = L[i, heat_col(vn, "contrast_id")]
			if (!asarray_contains(D, key)) _error(3498, "no descriptive value for " + key)
			v = asarray(D, key)
			C = C \ (base, "estimate", heat_num(v, d), "", heat_num(v, d), "")
			continue
		}
		r = heat_get(L[i, heat_col(vn, "contrast_id")])
		if (kind == "p") {
			C = C \ (base, "estimate", heat_num(r[9], d), "", heat_num(r[10], d), "")
		}
		else if (kind == "plt") {
			C = C \ (base, "estimate", heat_plt(r[9], d), "", heat_plt(r[10], d), "")
		}
		else {
			C = C \ (base, "estimate", heat_num(r[3], d), heat_stars(r[9]), heat_num(r[3], d), heat_stars(r[10]))
			C = C \ (base, "se", "(" + heat_num(r[4], d) + ")", "", "(" + heat_num(r[4], d) + ")", "")
		}
	}
	return(C)
}

string scalar heat_csvq(string scalar x)
{
	return(char(34) + subinstr(x, char(34), char(34) + char(34)) + char(34))
}

string scalar heat_csvline(string rowvector x)
{
	real scalar j
	string scalar s
	s = heat_csvq(x[1])
	for (j = 2; j <= cols(x); j++) s = s + "," + heat_csvq(x[j])
	return(s)
}

string scalar heat_meta(string matrix M, string scalar tab, string scalar item)
{
	real scalar i
	for (i = 1; i <= rows(M); i++) if (M[i, 1] == tab & M[i, 2] == item) return(M[i, 3])
	return("")
}

string colvector heat_page(string scalar title, string colvector body, string scalar note)
{
	string colvector h
	h = ("<!DOCTYPE html>" \ "<html lang=" + char(34) + "en" + char(34) + "><head><meta charset=" + char(34) + "utf-8" + char(34) + ">" \
	     "<title>" + heat_html(title) + "</title>" \
	     "<style>body{font-family:Georgia,serif;max-width:60em;margin:2em auto;color:#191919}table{border-collapse:collapse}" \
	     "th,td{padding:2px 10px;text-align:center}td:first-child,th:first-child{text-align:left}" \
	     "thead tr{border-top:2px solid #191919;border-bottom:1px solid #191919}tbody tr.last{border-bottom:2px solid #191919}" \
	     "tr.panel td{font-style:italic;padding-top:8px;text-align:left}tr.se td{color:#444}p.note{font-size:90%}</style>" \
	     "</head><body>" \ "<h3>" + heat_html(title) + "</h3>" \ "<table>")
	return(h \ body \ "</table>" \ "<p class=" + char(34) + "note" + char(34) + ">" + heat_html(note) + "</p>" \ "</body></html>")
}

string scalar heat_tr(string scalar first, string rowvector cells, string scalar cls)
{
	real scalar j
	string scalar s
	s = "<tr" + (cls != "" ? " class=" + char(34) + cls + char(34) : "") + "><td>" + heat_html(first) + "</td>"
	for (j = 1; j <= cols(cells); j++) s = s + "<td>" + heat_html(cells[j]) + "</td>"
	return(s + "</tr>")
}

string scalar heat_th(string rowvector labels)
{
	real scalar j
	string scalar s
	s = "<tr><th></th>"
	for (j = 1; j <= cols(labels); j++) s = s + "<th>" + heat_html(labels[j]) + "</th>"
	return(s + "</tr>")
}

// Render one regression table from its cells as CSV (layout of the paper) and HTML.
void heat_render(string matrix C, string matrix M, string scalar tab, string scalar outdir)
{
	string matrix D
	string colvector body, csv, panels
	string rowvector est, se, hdr
	real colvector ro, sel
	real scalar ncol, i, j, k, o
	string scalar pn, ph, fe, name
	D = select(C, C[., 1] :== tab)
	ncol = max(strtoreal(D[., 5]))
	ro = strtoreal(D[., 3])
	body = J(0, 1, "")
	csv = heat_csvline(("row", "col" :+ strofreal(1..ncol)))
	hdr = tokens(heat_meta(M, tab, "header"), "|")
	hdr = select(hdr, hdr :!= "|")
	if (cols(hdr)) body = body \ "<thead>" \ heat_th(hdr) \ "</thead>"
	body = body \ "<tbody>"
	pn = "!"
	for (o = 1; o <= max(ro); o++) {
		sel = selectindex(ro :== o)
		if (!rows(sel)) continue
		if (D[sel[1], 2] != pn) {
			pn = D[sel[1], 2]
			if (pn != "") {
				body = body \ "<tr class=" + char(34) + "panel" + char(34) + "><td colspan=" + char(34) + strofreal(ncol + 1) + char(34) + ">" + heat_html(pn) + "</td></tr>"
				csv = csv \ heat_csvline((pn, J(1, ncol, "")))
			}
			ph = heat_meta(M, tab, "header:" + pn)
			if (ph != "") {
				hdr = tokens(ph, "|")
				hdr = select(hdr, hdr :!= "|")
				body = body \ heat_th(hdr)
				csv = csv \ heat_csvline(("", hdr))
			}
		}
		est = J(1, ncol, "")
		se = J(1, ncol, "")
		for (k = 1; k <= rows(sel); k++) {
			j = strtoreal(D[sel[k], 5])
			if (D[sel[k], 6] == "estimate") est[j] = D[sel[k], 7] + D[sel[k], 8]
			else se[j] = D[sel[k], 7]
		}
		body = body \ heat_tr(D[sel[1], 4], est, "")
		csv = csv \ heat_csvline((D[sel[1], 4], est))
		if (any(se :!= "")) {
			body = body \ heat_tr("", se, "se")
			csv = csv \ heat_csvline(("", se))
		}
	}
	for (i = 1; i <= rows(M); i++) {
		if (M[i, 1] != tab | M[i, 2] != "fe") continue
		fe = M[i, 3]
		hdr = tokens(fe, "|")
		hdr = select(hdr, hdr :!= "|")
		body = body \ heat_tr(hdr[1], hdr[2..cols(hdr)], "")
		csv = csv \ heat_csvline(hdr)
	}
	body[rows(body)] = subinstr(body[rows(body)], "<tr", "<tr class=" + char(34) + "last" + char(34), 1)
	body = body \ "</tbody>"
	name = subinstr(tab, "table", "table_", 1)
	csv[1] = uchar(65279) + csv[1]
	heat_write_lines(outdir + "/" + name + ".csv", csv)
	heat_write_lines(outdir + "/" + name + ".html", heat_page(heat_meta(M, tab, "title"), body, heat_meta(M, tab, "note")))
}

void heat_table1(string scalar cellsfile, string matrix M, string scalar outdir)
{
	string matrix T
	string rowvector vn, hdr, v
	string colvector body, csv
	real colvector ro, sel
	real scalar o
	string scalar pn
	T = heat_read(cellsfile, vn)
	hdr = tokens(heat_meta(M, "tableS1", "header"), "|")
	hdr = select(hdr, hdr :!= "|")
	body = "<thead>" \ heat_th(hdr) \ "</thead>" \ "<tbody>"
	csv = heat_csvline(("row", hdr))
	ro = strtoreal(T[., heat_col(vn, "row_order")])
	pn = "!"
	for (o = 1; o <= max(ro); o++) {
		sel = selectindex(ro :== o)
		if (!rows(sel)) continue
		if (T[sel[1], heat_col(vn, "panel")] != pn) {
			pn = T[sel[1], heat_col(vn, "panel")]
			body = body \ "<tr class=" + char(34) + "panel" + char(34) + "><td colspan=" + char(34) + "8" + char(34) + ">" + heat_html(pn) + "</td></tr>"
			csv = csv \ heat_csvline((pn, J(1, 7, "")))
		}
		v = T[sel, heat_col(vn, "printed")]'
		body = body \ heat_tr(T[sel[1], heat_col(vn, "row")], v, "")
		csv = csv \ heat_csvline((T[sel[1], heat_col(vn, "row")], v))
	}
	body[rows(body)] = subinstr(body[rows(body)], "<tr", "<tr class=" + char(34) + "last" + char(34), 1)
	body = body \ "</tbody>"
	csv[1] = uchar(65279) + csv[1]
	heat_write_lines(outdir + "/table_S1.csv", csv)
	heat_write_lines(outdir + "/table_S1.html", heat_page(heat_meta(M, "tableS1", "title"), body, heat_meta(M, "tableS1", "note")))
}

void heat_cells_to_data(string matrix C)
{
	string rowvector names
	real scalar j
	stata("clear")
	st_addobs(rows(C))
	names = ("table", "panel", "row_order", "row", "column", "kind", "printed", "stars", "printed_alternative", "stars_alternative")
	for (j = 1; j <= cols(names); j++) {
		if (names[j] == "row_order" | names[j] == "column") {
			(void) st_addvar("int", names[j])
			st_store(., names[j], strtoreal(C[., j]))
		}
		else {
			(void) st_addvar("str" + strofreal(max((1, max(strlen(C[., j]))))), names[j])
			st_sstore(., names[j], C[., j])
		}
	}
}
end

mata:
heat_agg = st_global("HEAT_AGG")
if (heat_agg=="") heat_agg=st_global("HEAT_REPO")+"/data/aggregate"
HEAT_CELLS = heat_cells(st_global("HEAT_REPO") + "/scripts/spec/tables.csv", heat_agg + "/descriptives.csv")
vn = J(1, 0, "")
META = heat_read(st_global("HEAT_REPO") + "/scripts/spec/table_meta.csv", vn)
META = META[., (heat_col(vn, "table"), heat_col(vn, "item"), heat_col(vn, "value"))]
tabs = uniqrows(HEAT_CELLS[., 1])
for (t = 1; t <= rows(tabs); t++) heat_render(HEAT_CELLS, META, tabs[t], st_global("HEAT_OUT") + "/tables")
heat_table1(st_global("HEAT_REPO") + "/data/published/tableS1_cells.csv", META, st_global("HEAT_OUT") + "/tables")
heat_cells_to_data(HEAT_CELLS)
end
sort table row_order column kind
export delimited using "$HEAT_OUT/tables/table_cells.csv", replace
noisily display as text "  tables 1-3 and S1-S4 written"
