* Fills the 29 tables of the paper and of the online appendix.
*
* The .tex files of tables/templates are the tables of the paper with <<identifier|format>> in the place of each number.
* The identifier is that of the estimate; the format is one letter, the decimals and, if needed, a factor (e2, v1*100). Letters:
*   e estimate with significance stars     v estimate           s (standard error)       c [confidence interval]
*   z [normal interval]                    t low to high        p p value                n estimate as a count
*   N observations   G runners   H hot runs   V hot runs in cells where the hot-day indicator varies   w its share of variance
* Source: the estimates of this run ($HEAT_REPO/output), or the published ones with "do run.do published".
* Output: $HEAT_REPO/output/tables

if "$HEAT_TABLES_FROM" == "published" {
    import delimited using "$HEAT_REPO/data/published/estimates.csv", clear varnames(1) case(preserve) asdouble
}
else {
    clear
    local first = 1
    foreach folder in "$HEAT_REPO/output/estimates" "$HEAT_REPO/output/comparison_days_15_20/estimates" {
        local files : dir "`folder'" files "*.dta"
        foreach f of local files {
            preserve
            use "`folder'/`f'", clear
            if strpos("`folder'", "15_20") quietly replace id = "ref1520/" + id
            tempfile part
            quietly save `part', replace
            restore
            if `first' use `part', clear
            else quietly append using `part'
            local first = 0
        }
    }
}
isid id
if "$HEAT_TABLES_FROM" != "published" {
    quietly export delimited using "$HEAT_REPO/output/estimates.csv", replace    // all estimates of this run; read by the figures
}
capture mkdir "$HEAT_REPO/output/tables"

capture mata: mata drop tb_*()
mata:
mata set matastrict off
struct tb_store {
    transmorphic row                  // identifier -> row of value
    real matrix value                 // estimate, se, ci_low, ci_high, p_value, observations, runners, hot_runs, hot_runs_var, var_share
}

// number with d decimals; the minus sign is the typographic one and a rounded zero has no sign
string scalar tb_number(real scalar x, real scalar d, | real scalar comma)
{
    string scalar s
    if (x >= .) return("??")
    s = strtrim(strofreal(abs(x), "%24." + strofreal(d) + "f" + (args() > 2 ? "c" : "")))
    if (x < 0 & strtoreal(subinstr(s, ",", "")) != 0) s = uchar(8722) + s
    return(s)
}

string scalar tb_cell(real rowvector r, string scalar format)
{
    real scalar d, k
    string scalar f, dollar
    string rowvector part
    real rowvector v
    dollar = char(36); f = substr(format, 1, 1)
    part = tokens(substr(format, 2, .), "*")
    d = strtoreal(cols(part) ? part[1] : "0")
    k = (cols(part) == 3 ? strtoreal(part[3]) : 1)
    v = r[1]*k, r[2]*abs(k), r[3]*k, r[4]*k
    if (k < 0) v = v[(1, 2, 4, 3)]
    if (f == "e") {
        if (r[5] >= 0.1) return(tb_number(v[1], d))
        return(tb_number(v[1], d) + dollar + "^{" + (r[5] < 0.01 ? "***" : (r[5] < 0.05 ? "**" : "*")) + "}" + dollar)
    }
    if (f == "v") return(tb_number(v[1], d))
    if (f == "s") return("(" + tb_number(v[2], d) + ")")
    if (f == "c") return("[" + tb_number(v[3], d) + ", " + tb_number(v[4], d) + "]")
    if (f == "z") return("[" + tb_number(v[1] - invnormal(0.975)*v[2], d) + ", " + tb_number(v[1] + invnormal(0.975)*v[2], d) + "]")
    if (f == "t") return(tb_number(v[3], d) + " to " + tb_number(v[4], d))
    if (f == "p") return(r[1] < 0.001 ? dollar + "p<0.001" + dollar : dollar + "p" + dollar + " = " + tb_number(r[1], r[1] < 0.01 ? 3 : 2))
    if (f == "w") return(tb_number(r[10], d))
    k = strpos("nNGHV", f)
    if (!k) _error(3498, "unknown format " + format)
    return(tb_number(r[(1, 6, 7, 8, 9)[k]], 0, 1))
}

// writes the table and returns the number of cells without an estimate
real scalar tb_fill(struct tb_store scalar S, string scalar source, string scalar target)
{
    string colvector lines
    string scalar line, out, token, id
    real scalar i, a, b, bar, fh, absent
    lines = cat(source); absent = 0
    if (fileexists(target)) unlink(target)
    fh = fopen(target, "w")
    for (i = 1; i <= rows(lines); i++) {
        line = lines[i]; out = ""
        while (a = strpos(line, "<<")) {
            b = strpos(line, ">>"); token = substr(line, a + 2, b - a - 2); bar = strpos(token, "|")
            id = substr(token, 1, bar - 1)
            out = out + substr(line, 1, a - 1)
            if (asarray_contains(S.row, id)) out = out + tb_cell(S.value[asarray(S.row, id),], substr(token, bar + 1, .))
            else {
                out = out + "??"; absent++
                printf("{err}%s: no estimate %s\n", pathbasename(target), id)
            }
            line = substr(line, b + 2, .)
        }
        fwrite(fh, out + line + char(10))
    }
    fclose(fh)
    return(absent)
}

void tb_main(string scalar root)
{
    struct tb_store scalar S
    string colvector id, files
    real scalar i, absent
    id = st_sdata(., "id")
    S.value = st_data(., ("estimate","se","ci_low","ci_high","p_value","observations","runners","hot_runs","hot_runs_var","var_share"))
    S.row = asarray_create()
    for (i = 1; i <= rows(id); i++) asarray(S.row, id[i], i)
    files = dir(root + "/tables/templates", "files", "*.tex"); absent = 0
    for (i = 1; i <= rows(files); i++) {
        absent = absent + tb_fill(S, root + "/tables/templates/" + files[i], root + "/output/tables/" + files[i])
    }
    printf("{txt}%g tables written; cells without an estimate: %g\n", rows(files), absent)
}
tb_main(st_global("HEAT_REPO"))
end
