# Step 2. Tables 1 to 3 and S1 to S4.
# Tables 1 to 3 and S2 to S4 are filled from estimates/contrasts.csv following scripts/spec/tables.csv: coefficient with stars
# and, below it, the standard error in parentheses; p values of tests (kind p, or plt with values below 0.001 printed as
# <0.001); and, in Table S4, the released counts of sessions and runners and the numbers of time zones and switches from
# data/aggregate/descriptives.csv (kind desc). Table S1 reproduces the printed descriptive statistics
# (data/published/tableS1_cells.csv). Each table is written as CSV (the layout of the paper) and HTML; all cells of the
# regression tables are also written to tables/table_cells.csv, which scripts/R/checks.R compares with the paper.
local({
  out <- file.path(public_out, "tables")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  layout <- read_csv(file.path(repo, "scripts", "spec", "tables.csv"), colClasses = list(character = c("panel", "row")))
  layout[is.na(panel), panel := ""]
  meta <- read_csv(file.path(repo, "scripts", "spec", "table_meta.csv"))
  desc <- read_csv(file.path(repo, "data", "aggregate", "descriptives.csv"))
  desc_value <- function(key) {
    k <- strsplit(key, "/", fixed = TRUE)[[1]]
    v <- desc[table == k[1] & bin == k[2] & quantity == k[3], value]
    if (length(v) != 1L) stop("No descriptive value for ", key)
    v
  }
  est <- ESTIMATES
  x <- merge(layout, est, by.x = "contrast_id", by.y = "id", all.x = TRUE, sort = FALSE)
  if (anyNA(x$estimate) && any(is.na(x$estimate) & x$kind == "cell")) stop("Missing estimates for table cells")
  cells <- rbindlist(lapply(seq_len(nrow(x)), function(i) {
    r <- x[i]
    if (r$kind == "desc") {
      v <- fmt_num(desc_value(r$contrast_id), r$digits)
      return(data.table(table = r$table, panel = r$panel, row_order = r$row_order, row = r$row, column = r$column,
                        kind = "estimate", printed = v, stars = "", printed_alternative = v, stars_alternative = ""))
    }
    if (r$kind == "plt") {
      return(data.table(table = r$table, panel = r$panel, row_order = r$row_order, row = r$row, column = r$column,
                        kind = "estimate", printed = fmt_p_cell(r$p_value, r$digits), stars = "",
                        printed_alternative = fmt_p_cell(r$p_value_min, r$digits), stars_alternative = ""))
    }
    if (r$kind == "p") {
      return(data.table(table = r$table, panel = r$panel, row_order = r$row_order, row = r$row, column = r$column,
                        kind = "estimate", printed = fmt_num(r$p_value, r$digits), stars = "",
                        printed_alternative = fmt_num(r$p_value_min, r$digits), stars_alternative = ""))
    }
    data.table(table = r$table, panel = r$panel, row_order = r$row_order, row = r$row, column = r$column,
               kind = c("estimate", "se"),
               printed = c(fmt_num(r$display_estimate, r$digits), paste0("(", fmt_num(r$display_se, r$digits), ")")),
               stars = c(stars_of(r$p_value), ""),
               printed_alternative = c(fmt_num(r$display_estimate, r$digits), paste0("(", fmt_num(r$display_se, r$digits), ")")),
               stars_alternative = c(stars_of(r$p_value_min), ""))
  }))
  setorder(cells, table, row_order, column, kind)
  fwrite(cells, file.path(out, "table_cells.csv"))
  assign("TABLE_CELLS", cells, envir = run_env)

  item <- function(tab, what) meta[table == tab & item == what, value]
  page <- function(title, body, note) {
    c("<!DOCTYPE html>", "<html lang=\"en\"><head><meta charset=\"utf-8\">", paste0("<title>", html_escape(title), "</title>"),
      "<style>body{font-family:Georgia,serif;max-width:60em;margin:2em auto;color:#191919}table{border-collapse:collapse}",
      "th,td{padding:2px 10px;text-align:center}td:first-child,th:first-child{text-align:left}",
      "thead tr{border-top:2px solid #191919;border-bottom:1px solid #191919}tbody tr.last{border-bottom:2px solid #191919}",
      "tr.panel td{font-style:italic;padding-top:8px;text-align:left}tr.se td{color:#444}p.note{font-size:90%}</style>",
      "</head><body>", paste0("<h3>", html_escape(title), "</h3>"), "<table>", body, "</table>",
      paste0("<p class=\"note\">", html_escape(note), "</p>"), "</body></html>")
  }
  header_row <- function(labels) paste0("<tr><th></th>", paste0("<th>", html_escape(labels), "</th>", collapse = ""), "</tr>")

  for (tab in unique(layout$table)) {
    d <- cells[table == tab]
    ncol <- max(layout[table == tab, column])
    rows_csv <- list()
    body <- character(0)
    panels <- unique(d[order(row_order), panel])
    global_header <- item(tab, "header")
    if (length(global_header)) body <- c(body, "<thead>", header_row(strsplit(global_header, "|", fixed = TRUE)[[1]]), "</thead>")
    body <- c(body, "<tbody>")
    for (pn in panels) {
      ph <- item(tab, paste0("header:", pn))
      if (nzchar(pn)) {
        body <- c(body, paste0("<tr class=\"panel\"><td colspan=\"", ncol + 1, "\">", html_escape(pn), "</td></tr>"))
        rows_csv[[length(rows_csv) + 1]] <- as.list(c(pn, rep("", ncol)))
      }
      if (length(ph)) {
        labs <- strsplit(ph, "|", fixed = TRUE)[[1]]
        body <- c(body, header_row(labs))
        rows_csv[[length(rows_csv) + 1]] <- as.list(c("", labs))
      }
      for (ro in sort(unique(d[panel == pn, row_order]))) {
        e <- d[row_order == ro]
        label <- e$row[1]
        est_cells <- se_cells <- rep("", ncol)
        for (j in seq_len(ncol)) {
          a <- e[column == j & kind == "estimate"]
          s <- e[column == j & kind == "se"]
          if (nrow(a)) est_cells[j] <- paste0(a$printed, a$stars)
          if (nrow(s)) se_cells[j] <- s$printed
        }
        body <- c(body, paste0("<tr><td>", html_escape(label), "</td>", paste0("<td>", html_escape(est_cells), "</td>", collapse = ""), "</tr>"))
        rows_csv[[length(rows_csv) + 1]] <- as.list(c(label, est_cells))
        if (any(nzchar(se_cells))) {
          body <- c(body, paste0("<tr class=\"se\"><td></td>", paste0("<td>", html_escape(se_cells), "</td>", collapse = ""), "</tr>"))
          rows_csv[[length(rows_csv) + 1]] <- as.list(c("", se_cells))
        }
      }
    }
    for (fe in item(tab, "fe")) {
      v <- strsplit(fe, "|", fixed = TRUE)[[1]]
      body <- c(body, paste0("<tr><td>", html_escape(v[1]), "</td>", paste0("<td>", v[-1], "</td>", collapse = ""), "</tr>"))
      rows_csv[[length(rows_csv) + 1]] <- as.list(v)
    }
    body[length(body)] <- sub("^<tr", "<tr class=\"last\"", body[length(body)])
    body <- c(body, "</tbody>")
    csv <- rbindlist(lapply(rows_csv, function(r) as.data.table(setNames(r, c("row", paste0("col", seq_len(ncol)))))))
    name <- sub("^table", "table_", tab)
    fwrite(csv, file.path(out, paste0(name, ".csv")), bom = TRUE)
    writeLines(page(item(tab, "title"), body, item(tab, "note")), file.path(out, paste0(name, ".html")), useBytes = TRUE)
  }

  # Table S1: printed descriptive statistics.
  t1 <- read_csv(file.path(repo, "data", "published", "tableS1_cells.csv"), colClasses = list(character = c("panel", "row", "printed")))
  t1[is.na(printed), printed := ""]
  hdr <- strsplit(item("tableS1", "header"), "|", fixed = TRUE)[[1]]
  body <- c("<thead>", header_row(hdr), "</thead>", "<tbody>")
  rows_csv <- list()
  for (pn in unique(t1$panel)) {
    body <- c(body, paste0("<tr class=\"panel\"><td colspan=\"8\">", html_escape(pn), "</td></tr>"))
    rows_csv[[length(rows_csv) + 1]] <- as.list(c(pn, rep("", 7)))
    for (ro in unique(t1[panel == pn, row_order])) {
      e <- t1[panel == pn & row_order == ro][order(column)]
      body <- c(body, paste0("<tr><td>", html_escape(e$row[1]), "</td>", paste0("<td>", html_escape(e$printed), "</td>", collapse = ""), "</tr>"))
      rows_csv[[length(rows_csv) + 1]] <- as.list(c(e$row[1], e$printed))
    }
  }
  body[length(body)] <- sub("^<tr", "<tr class=\"last\"", body[length(body)])
  body <- c(body, "</tbody>")
  csv <- rbindlist(lapply(rows_csv, function(r) as.data.table(setNames(r, c("row", hdr)))))
  fwrite(csv, file.path(out, "table_S1.csv"), bom = TRUE)
  writeLines(page(item("tableS1", "title"), body, item("tableS1", "note")), file.path(out, "table_S1.html"), useBytes = TRUE)
  message("  tables 1-3 and S1-S4 written")
})
