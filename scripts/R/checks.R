# Step 5. Comparison with the paper.
# Every cell of Tables 1 to 3 and S2 to S4 (value, standard error and stars) and every number of the text defined in
# scripts/spec/text_numbers.csv is compared with the printed value in data/published/. A value matches when the printed text
# is reproduced at either end of the released interval of runner counts. Results are in validation/.
local({
  out <- file.path(public_out, "validation")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  pub <- read_csv(file.path(repo, "data", "published", "table_cells.csv"),
                  colClasses = list(character = c("panel", "row", "printed", "stars")))
  pub[is.na(printed), printed := ""]
  pub[is.na(stars), stars := ""]
  pub <- pub[nzchar(printed)]
  ours <- copy(TABLE_CELLS)
  key <- c("table", "row_order", "column", "kind")
  tab <- merge(pub[, c(key, "row", "printed", "stars"), with = FALSE],
               ours[, c(key, "printed", "stars", "printed_alternative", "stars_alternative"), with = FALSE],
               by = key, all = TRUE, suffixes = c("_paper", ""))
  tab[, match := !is.na(printed_paper) & !is.na(printed) &
        ((printed == printed_paper & stars == stars_paper) | (printed_alternative == printed_paper & stars_alternative == stars_paper))]
  setorderv(tab, key)
  fwrite(tab, file.path(out, "table_cells_check.csv"))
  num <- read_csv(file.path(repo, "data", "published", "numbers.csv"), colClasses = "character")
  txt <- merge(TEXT_NUMBERS, num, by = "macro", all.x = TRUE)
  txt[, match := !is.na(printed) & (value == printed | value_alternative == printed)]
  fwrite(txt, file.path(out, "text_numbers_check.csv"))
  summary <- data.table(check = c("table cells", "numbers in the text"), compared = c(nrow(tab), nrow(txt)),
                        matched = c(sum(tab$match), sum(txt$match)))
  fwrite(summary, file.path(out, "summary.csv"))
  for (i in seq_len(nrow(summary))) message(sprintf("  %s: %d of %d match the paper", summary$check[i], summary$matched[i], summary$compared[i]))
  if (any(!tab$match)) print(tab[match == FALSE])
  if (any(!txt$match)) print(txt[match == FALSE])
  assign("CHECKS_OK", all(tab$match) && all(txt$match), envir = run_env)
})
