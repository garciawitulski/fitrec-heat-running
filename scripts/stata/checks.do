* Step 5. Comparison with the paper.
* Every cell of Tables 1 to 3 and S2 to S4 (value, standard error and stars) and every number of the text defined in
* scripts/spec/text_numbers.csv is compared with the printed value in data/published/. A value matches when the printed text
* is reproduced at either end of the released interval of runner counts. Results are in validation/.

capture mkdir "$HEAT_OUT/validation"
local opts `"clear varnames(1) stringcols(_all) encoding("utf-8") bindquotes(strict)"'

import delimited using "$HEAT_REPO/data/published/table_cells.csv", `opts'
keep if printed != ""
destring row_order column, replace
rename (row printed stars) (row_paper printed_paper stars_paper)
keep table row_order column kind row_paper printed_paper stars_paper
tempfile paper
save `paper'
import delimited using "$HEAT_OUT/tables/table_cells.csv", `opts'
destring row_order column, replace
merge 1:1 table row_order column kind using `paper'
generate byte match = _merge == 3 & ((printed == printed_paper & stars == stars_paper) | ///
	(printed_alternative == printed_paper & stars_alternative == stars_paper))
drop _merge
sort table row_order column kind
export delimited using "$HEAT_OUT/validation/table_cells_check.csv", replace
quietly count
local n_cells = r(N)
quietly count if match
local ok_cells = r(N)
if `ok_cells' < `n_cells' noisily list table row_order column kind printed stars printed_paper stars_paper if !match, noobs

import delimited using "$HEAT_REPO/data/published/numbers.csv", `opts'
tempfile numbers
save `numbers'
* Only the macros specified for reproduction are checked; the reference also
* contains descriptive counts. Require every specified macro before comparing.
import delimited using "$HEAT_REPO/scripts/spec/text_numbers.csv", `opts'
keep macro
merge 1:1 macro using `numbers', keep(master match) assert(3) nogen
save `numbers', replace
import delimited using "$HEAT_OUT/text/text_numbers.csv", `opts'
merge 1:1 macro using `numbers'
generate byte match = _merge == 3 & (value == printed | value_alternative == printed)
drop _merge
sort macro
export delimited using "$HEAT_OUT/validation/text_numbers_check.csv", replace
quietly count
local n_text = r(N)
quietly count if match
local ok_text = r(N)
if `ok_text' < `n_text' noisily list macro value value_alternative printed if !match, noobs

clear
set obs 2
generate check = cond(_n == 1, "table cells", "numbers in the text")
generate compared = cond(_n == 1, `n_cells', `n_text')
generate matched = cond(_n == 1, `ok_cells', `ok_text')
export delimited using "$HEAT_OUT/validation/summary.csv", replace
noisily display as text "  table cells: `ok_cells' of `n_cells' match the paper"
noisily display as text "  numbers in the text: `ok_text' of `n_text' match the paper"
global HEAT_CHECKS_OK = (`ok_cells' == `n_cells') & (`ok_text' == `n_text')
