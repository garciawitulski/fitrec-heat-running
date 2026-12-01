# Step 1. Every contrast reported in the paper, from the aggregate moments.
# Reads data/aggregate/ and scripts/spec/contrasts.csv; writes estimates/contrasts.csv (one row per contrast) and
# estimates/models.csv (coefficients and standard errors of every temperature term of every model).
local({
  agg <- file.path(repo, "data", "aggregate")
  out <- file.path(public_out, "estimates")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  models <- load_models(agg)
  cross <- load_cross(agg)
  spec <- read_csv(file.path(repo, "scripts", "spec", "contrasts.csv"), colClasses = "character")
  rows <- vector("list", nrow(spec))
  for (i in seq_len(nrow(spec))) {
    s <- spec[i]
    m <- models[[s$model_id]]
    if (is.null(m)) stop("Unknown model ", s$model_id)
    r <- switch(s$type,
      linear = linear_contrast(m, weights_of(s$terms, s$weights), if (is.na(s$null_value)) 0 else as.numeric(s$null_value)),
      joint = joint_test(m, strsplit(s$terms, " ", fixed = TRUE)[[1]]),
      timing = timing_contrast(m, models[[s$model_2]], cross[[paste(s$model_id, s$model_2, sep = "|")]],
                               weights_of(s$terms, s$weights)),
      stop("Unknown contrast type ", s$type))
    rows[[i]] <- cbind(data.table(id = s$id, model_id = s$model_id, quantity = s$quantity, type = s$type, scale = m$scale,
                                  null_value = if (is.na(s$null_value)) 0 else as.numeric(s$null_value)), r)
  }
  est <- rbindlist(rows, fill = TRUE)
  fwrite(est, file.path(out, "contrasts.csv"))
  coef <- rbindlist(lapply(models, function(m) data.table(model_id = m$id, term = m$names, estimate = m$beta,
                                                          se = sqrt(diag(m$V)), scale = m$scale)))
  fwrite(coef, file.path(out, "models.csv"))
  # The spline weights in the specification equal the basis of the paper.
  w <- spec[id == "spline/session/gap|spline_P95"]
  stopifnot(isTRUE(all.equal(unname(weights_of(w$terms, w$weights)), unname(drop(rcs_basis(P95) - rcs_basis(P50))),
                             tolerance = 1e-12)))
  assign("ESTIMATES", est, envir = run_env)
  message("  ", nrow(est), " contrasts from ", length(models), " models")
})
