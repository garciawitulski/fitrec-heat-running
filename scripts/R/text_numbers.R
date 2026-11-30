# Step 4. Numbers quoted in the text, from the estimates and the aggregate descriptive files.
# scripts/spec/text_numbers.csv defines each number as an expression. Tokens are replaced by values before evaluation:
#   {E:id} estimate, {L:id} and {H:id} confidence limits, {P:id} p value of contrast `id` (display scale);
#   {M:model} mean outcome of a model; {D:table/bin/quantity} data/aggregate/descriptives.csv;
#   {B:outcome/basis/field} data/aggregate/lee_bounds.csv; {N:macro} a descriptive number printed in the paper.
# Confidence limits and p values are evaluated at both ends of the released interval of runner counts.
local({
  out <- file.path(public_out, "text")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  agg <- file.path(repo, "data", "aggregate")
  spec <- read_csv(file.path(repo, "scripts", "spec", "text_numbers.csv"), colClasses = "character")
  est <- ESTIMATES
  setkey(est, id)
  models <- read_csv(file.path(agg, "models.csv"))
  desc <- read_csv(file.path(agg, "descriptives.csv"))
  lee <- read_csv(file.path(agg, "lee_bounds.csv"))
  printed <- read_csv(file.path(repo, "data", "published", "numbers.csv"), colClasses = "character")
  value_of <- function(kind, key, variant) {
    if (kind %in% c("E", "L", "H", "P")) {
      r <- est[J(key)]
      if (is.na(r$model_id)) stop("Unknown contrast ", key)
      col <- switch(kind, E = "display_estimate", L = if (variant == 1) "ci_low" else "ci_low_narrow",
                    H = if (variant == 1) "ci_high" else "ci_high_narrow", P = if (variant == 1) "p_value" else "p_value_min")
      return(r[[col]])
    }
    k <- strsplit(key, "/", fixed = TRUE)[[1]]
    v <- switch(kind,
      M = models[model_id == key, outcome_mean],
      D = desc[table == k[1] & bin == k[2] & quantity == k[3], value],
      B = lee[outcome_id == k[1] & trimming_basis == k[2]][[k[3]]],
      N = as.numeric(printed[macro == key, printed]),
      stop("Unknown token ", kind))
    if (length(v) != 1L || is.na(v)) stop("No value for {", kind, ":", key, "}")
    v
  }
  evaluate <- function(expr, variant) {
    repeat {
      m <- regmatches(expr, regexec("\\{([A-Z]):([^}]*)\\}", expr))[[1]]
      if (!length(m)) break
      v <- value_of(m[2], m[3], variant)
      expr <- sub(m[1], paste0("(", sprintf("%.17g", v), ")"), expr, fixed = TRUE)
    }
    eval(parse(text = expr), envir = baseenv())
  }
  result <- rbindlist(lapply(seq_len(nrow(spec)), function(i) {
    s <- spec[i]
    d <- as.integer(s$digits)
    text <- vapply(1:2, function(variant) switch(s$style,
      num = fmt_num(evaluate(s$expr, variant), d),
      ci = fmt_ci(evaluate(s$expr, variant), evaluate(s$expr_high, variant), d),
      pval = fmt_p(evaluate(s$expr, variant))), "")
    data.table(macro = s$macro, value = text[1], value_alternative = text[2])
  }))
  fwrite(result, file.path(out, "text_numbers.csv"))
  assign("TEXT_NUMBERS", result, envir = run_env)
  message("  ", nrow(result), " numbers in the text")
})
