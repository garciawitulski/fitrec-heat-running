# Setup for the record-level analysis in R: paths, temperature bins, the spline basis and the estimator.
#
# The estimator reproduces the registered engine of the paper. Fixed effects are removed by within-group demeaning, the
# nuisance terms (season, weekday, weather and calendar-year indicators) are partialled out of the temperature terms
# and the outcome (Frisch-Waugh-Lovell), and runner-clustered CR1 standard errors use the factor
# f = G/(G-1) * (n-1)/(n-k), where k is the rank of the full within design, with t critical values on G-1 degrees
# of freedom. The fixest models in 01_models.R give the same coefficients; the factor here counts the absorbed
# intercept of the pooled columns exactly as the paper did.

suppressPackageStartupMessages({
  library(data.table)
  library(fixest)
  library(arrow)
})
setFixest_nthreads(1)

repo <- local({
  arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(arg)) normalizePath(file.path(dirname(sub("^--file=", "", arg[1])), "..", ".."), winslash = "/")
  else normalizePath(getwd(), winslash = "/")
})
input_dir <- Sys.getenv("FITREC_HEAT_INPUT_DIR", file.path(repo, "data", "record_level"))
out_dir <- Sys.getenv("FITREC_HEAT_OUTPUT", file.path(repo, "outputs", "record_level"))
dir.create(file.path(out_dir, "aggregate"), recursive = TRUE, showWarnings = FALSE)

read_input <- function(name) {
  path <- file.path(input_dir, paste0(name, ".parquet"))
  if (!file.exists(path)) stop("Input not found: ", path, ". See record_level/INPUTS.md.")
  as.data.table(read_parquet(path))
}

# ---------------------------------------------------------------- temperature bins (5 degree C, reference 15-20)

BIN_CUTS <- c(0, 5, 10, 15, 20, 25, 30)
BIN_KEYS <- c("lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus")
BIN_REF <- "15_20"
BIN_KEEP <- setdiff(BIN_KEYS, BIN_REF)

# Bin of each daily maximum: 0 = below 0, ..., 7 = 30 or more; left-closed intervals as numpy.digitize(right=False).
bin_index <- function(x) findInterval(x, BIN_CUTS)

add_bins <- function(dt, var = "day_max_c", prefix = "D") {
  idx <- bin_index(dt[[var]])
  for (j in seq_along(BIN_KEYS)) {
    if (BIN_KEYS[j] == BIN_REF) next
    set(dt, j = paste0(prefix, BIN_KEYS[j]), value = as.numeric(idx == j - 1L))
  }
  invisible(paste0(prefix, BIN_KEEP))
}

# ---------------------------------------------------------------- restricted cubic spline (robustness check)

RCS_KNOTS <- c(4.064111328125023, 15.399438476562523, 27.64072875976565)  # 10th, 50th and 90th percentiles
P50 <- 15.399438476562523
P90 <- 27.64072875976565
P95 <- 30.50571594238283

rcs_basis <- function(t, knots = RCS_KNOTS) {
  # Basis of the paper: x = (t - 20)/10, linear term plus one natural cubic term divided by (k3 - k1)^2, centred at 20 C.
  k <- (knots - 20) / 10
  raw <- function(z) {
    h <- pmax(z - k[1], 0)^3 - pmax(z - k[2], 0)^3 * (k[3] - k[1]) / (k[3] - k[2]) +
      pmax(z - k[3], 0)^3 * (k[2] - k[1]) / (k[3] - k[2])
    cbind(z, h / (k[3] - k[1])^2)
  }
  x <- (t - 20) / 10
  out <- raw(x) - matrix(raw(0), nrow = length(x), ncol = 2, byrow = TRUE)
  colnames(out) <- c("S1", "S2")
  out
}

add_spline <- function(dt, var = "day_max_c", prefix = "") {
  b <- rcs_basis(dt[[var]])
  set(dt, j = paste0(prefix, "S1"), value = b[, 1])
  set(dt, j = paste0(prefix, "S2"), value = b[, 2])
  invisible(paste0(prefix, c("S1", "S2")))
}

# ---------------------------------------------------------------- design pieces

SEASON <- c("season_sin1", "season_cos1", "season_sin2", "season_cos2")

dummies <- function(dt, var, prefix, drop_first = TRUE) {
  levels <- sort(unique(dt[[var]]))
  if (drop_first) levels <- levels[-1]
  for (v in levels) set(dt, j = paste0(prefix, v), value = as.numeric(dt[[var]] == v))
  paste0(prefix, levels)
}

# Calendar-year indicators for the locked levels 2007-2016 (2006 is the reference), as in the paper's design. When the
# reference year is absent from a sample the indicators are collinear with the runner effects; the estimator works in the
# identified space, which leaves the temperature coefficients unchanged.
YEAR_LEVELS <- 2007:2016
year_dummies <- function(dt) {
  for (v in YEAR_LEVELS) set(dt, j = paste0("year_", v), value = as.numeric(dt$year == v))
  paste0("year_", YEAR_LEVELS)
}

# Nuisance terms of the four columns of the ladder (temperature terms are added by the caller).
#   (1) none; (2) season, weekday, weather; (3) as (2) with runner effects; (4) as (3) with calendar-year indicators.
ladder_terms <- function(dt, column, weather = "a3_precip_mm", weekday = TRUE) {
  if (column == 1) return(list(nuisance = character(0), fe = NULL))
  dow <- if (weekday) dummies(dt, "dow", "dow_") else character(0)
  nuis <- c(SEASON, dow, weather)
  if (column >= 4) nuis <- c(nuis, year_dummies(dt))
  list(nuisance = nuis, fe = if (column >= 3) "runner_id" else NULL)
}

# Calendar-month indicators by hemisphere (seasonal check): `south` is 1 for the Southern Hemisphere.
hemisphere_months <- function(dt, south) {
  stopifnot(!anyNA(south))
  set(dt, j = "hemi_month", value = paste0("h", south, "_m", as.integer(substr(dt$year_month, 6, 7))))
  dummies(dt, "hemi_month", "hm_")
}

# Hemisphere of each runner's usual location (median latitude of the runs at the usual grid cell), for the runner-day and
# runner-week models of the seasonal check; the session models use the hemisphere of each run.
south_of_runners <- function() {
  s <- read_input("sessions")[at_usual_cell == 1, .(south = as.integer(median(geo_mean_y) < 0)), by = runner_id]
  setNames(s$south, s$runner_id)
}

# ---------------------------------------------------------------- the estimator

# Within transformation by the fixed effects; with `slopes` (a matrix), each group also gets its own slope on every column
# of `slopes` (runner-specific seasonal cycles: a constant and the four harmonic terms within each runner).
within <- function(mat, groups, slopes = NULL) {
  if (is.null(groups)) return(sweep(mat, 2, colMeans(mat)))
  if (is.null(slopes)) return(fixest::demean(mat, groups, nthreads = 1))
  fixest::demean(mat, groups, slope.vars = slopes, slope.flag = ncol(slopes), nthreads = 1, tol = 1e-13, iter = 100000)
}

# Fit one model and return the moments needed to reproduce it: A = X'X/n and b = X'y/n for the residualised temperature
# terms X, and the clustered score covariance M = f * sum_g s_g s_g' / n^2 (with two-way components when requested).
# The temperature terms are the columns `temp` of dt, or the matrix X (columns named by `temp`) for the 77 lag bins of
# the distributed-lag models. Memory: one copy of the within-transformed temperature and nuisance terms.
ginv_sym <- function(S, tol = 1e-12) {
  e <- eigen(S, symmetric = TRUE)
  keep <- e$values > max(e$values) * tol
  e$vectors[, keep, drop = FALSE] %*% (t(e$vectors[, keep, drop = FALSE]) / e$values[keep])
}

fit_fwl <- function(dt, y, temp, nuisance = character(0), fe = NULL, cluster = "runner_id", weights = NULL,
                    cluster2 = NULL, keep_scores = FALSE, X = NULL, slopes = NULL) {
  n <- nrow(dt)
  if (is.null(X)) X <- as.matrix(dt[, ..temp])
  colnames(X) <- temp
  Y <- dt[[y]]
  Z <- if (length(nuisance)) as.matrix(dt[, ..nuisance]) else NULL
  if (!is.null(weights)) {
    sw <- sqrt(dt[[weights]])
    Y <- Y * sw
    X <- X * sw
    if (!is.null(Z)) Z <- Z * sw
  }
  groups <- if (is.null(fe)) NULL else dt[[fe]]
  SL <- if (is.null(slopes)) NULL else as.matrix(dt[, ..slopes])
  main_code <- as.integer(factor(dt[[cluster]]))
  support <- vapply(seq_len(ncol(X)), function(j) length(unique(main_code[X[, j] != 0])), 0L)   # runners with a nonzero value
  Xw <- within(X, groups, SL)
  rm(X)
  Yw <- drop(within(matrix(Y), groups, SL))
  Zw <- NULL
  if (!is.null(Z)) {
    Zw <- within(Z, groups, SL)
    rm(Z)
    Zw <- Zw[, sqrt(colSums(Zw^2)) > 1e-9, drop = FALSE]   # terms absorbed by the fixed effects
    if (!ncol(Zw)) Zw <- NULL
  }
  # Rank of the full within design (temperature and nuisance terms), from its Gram matrix scaled to unit diagonal.
  XX <- crossprod(Xw)
  if (!is.null(Zw)) {
    XZ <- crossprod(Xw, Zw)
    ZZ <- crossprod(Zw)
    Gm <- rbind(cbind(XX, XZ), cbind(t(XZ), ZZ))
  } else Gm <- XX
  dg <- sqrt(diag(Gm))
  dg[dg == 0] <- 1
  ev <- eigen(Gm / tcrossprod(dg), symmetric = TRUE, only.values = TRUE)$values
  k <- sum(ev > max(ev) * 1e-12)
  # Frisch-Waugh-Lovell: partial the nuisance terms out of the temperature terms and the outcome.
  if (!is.null(Zw)) {
    ZZi <- ginv_sym(ZZ)
    B <- ZZi %*% t(XZ)
    bz <- drop(ZZi %*% crossprod(Zw, Yw))
    A <- (XX - XZ %*% B) / n
    b <- drop(crossprod(Xw, Yw) - XZ %*% bz) / n
  } else {
    B <- NULL
    A <- XX / n
    b <- drop(crossprod(Xw, Yw)) / n
  }
  dimnames(A) <- list(temp, temp)
  names(b) <- temp
  beta <- solve(A, b)
  e <- Yw - drop(Xw %*% beta)
  if (!is.null(B)) e <- e - drop(Zw %*% (bz - drop(B %*% beta)))
  # Cluster scores of the residualised temperature terms, column by column.
  clusters <- list(main = dt[[cluster]])
  if (!is.null(cluster2)) clusters <- c(clusters, list(second = dt[[cluster2]], pair = paste(dt[[cluster]], dt[[cluster2]])))
  codes <- lapply(clusters, function(cl) as.integer(factor(cl)))
  S <- lapply(codes, function(cd) matrix(0, max(cd), length(temp)))
  for (j in seq_along(temp)) {
    xj <- Xw[, j]
    if (!is.null(B)) xj <- xj - drop(Zw %*% B[, j])
    for (c in names(codes)) S[[c]][, j] <- rowsum(xj * e, codes[[c]], reorder = TRUE)[, 1]
  }
  factor_of <- function(G) (G / (G - 1)) * ((n - 1) / (n - k))
  meat <- function(c) factor_of(nrow(S[[c]])) * crossprod(S[[c]]) / n^2
  out <- list(names = temp, n = n, k = k, G = nrow(S$main), A = A, b = b, beta = beta, M = meat("main"),
              f = factor_of(nrow(S$main)), scores = if (keep_scores) S$main else NULL, two_way = FALSE,
              support = setNames(support, temp))
  if (!is.null(cluster2)) {
    out$M2 <- meat("second")
    out$M12 <- meat("pair")
    out$G2 <- nrow(S$second)
    out$two_way <- TRUE
  }
  dimnames(out$M) <- list(temp, temp)
  out$V <- vcov_from(out)
  if (!is.null(cluster2)) {
    # Two-way clustering as in the paper: V1 + V2 - V12 for all coefficients of the within design, in column-scaled
    # coordinates, made positive semidefinite by clipping negative eigenvalues, then the block of the temperature terms.
    W_names <- c(temp, if (!is.null(Zw)) colnames(Zw))
    p_all <- length(W_names)
    Gs <- Gm / tcrossprod(dg)
    eg <- eigen(Gs, symmetric = TRUE)
    bread <- eg$vectors[, 1:k, drop = FALSE] %*% (t(eg$vectors[, 1:k, drop = FALSE]) / eg$values[1:k])
    Sf <- lapply(codes, function(cd) matrix(0, max(cd), p_all))
    for (j in seq_len(p_all)) {
      wj <- if (j <= length(temp)) Xw[, j] else Zw[, j - length(temp)]
      for (c in names(codes)) Sf[[c]][, j] <- rowsum(wj * e / dg[j], codes[[c]], reorder = TRUE)[, 1]
    }
    mz <- factor_of(nrow(Sf$main)) * crossprod(Sf$main) + factor_of(nrow(Sf$second)) * crossprod(Sf$second) -
      factor_of(nrow(Sf$pair)) * crossprod(Sf$pair)
    vz <- bread %*% mz %*% bread
    vz <- (vz + t(vz)) / 2
    ez <- eigen(vz, symmetric = TRUE)
    if (min(ez$values) < 0) vz <- ez$vectors %*% diag(pmax(ez$values, 0), p_all) %*% t(ez$vectors)
    vfull <- vz / tcrossprod(dg)
    out$V <- (vfull[seq_along(temp), seq_along(temp)] + t(vfull[seq_along(temp), seq_along(temp)])) / 2
    dimnames(out$V) <- list(temp, temp)
    out$V_two_way <- out$V
  }
  out
}

# Covariance of the temperature coefficients from the moments (two-way: V1 + V2 - V12, clipped to be p.s.d.).
vcov_from <- function(m) {
  Ai <- solve(m$A)
  V <- Ai %*% m$M %*% Ai
  if (isTRUE(m$two_way)) {
    V <- V + Ai %*% m$M2 %*% Ai - Ai %*% m$M12 %*% Ai
    V <- (V + t(V)) / 2
    e <- eigen(V, symmetric = TRUE)
    if (min(e$values) < 0) V <- e$vectors %*% diag(pmax(e$values, 0), nrow(V)) %*% t(e$vectors)
  }
  dimnames(V) <- list(m$names, m$names)
  V
}

dof <- function(m) if (isTRUE(m$two_way)) min(m$G, m$G2) - 1 else m$G - 1

# Linear contrast c'beta with its runner-clustered standard error, t-based 95% interval and p value.
contrast <- function(m, weights) {
  c <- setNames(numeric(length(m$names)), m$names)
  c[names(weights)] <- weights
  est <- sum(c * m$beta)
  se <- sqrt(drop(t(c) %*% m$V %*% c))
  df <- dof(m)
  q <- qt(0.975, df)
  data.table(estimate = est, se = se, ci_low = est - q * se, ci_high = est + q * se,
             p_value = 2 * pt(-abs(est / se), df))
}

# Wald test that several coefficients are jointly zero (F with q and G-1 degrees of freedom, as in the paper).
joint_test <- function(m, which) {
  b <- m$beta[which]
  V <- m$V[which, which, drop = FALSE]
  q <- length(which)
  F <- drop(t(b) %*% solve(V, b)) / q
  data.table(F_statistic = F, numerator_df = q, p_value = pf(F, q, dof(m), lower.tail = FALSE))
}

# Joint covariance of two fits on the same rows (observed gap and gap at a fixed start hour).
cross_meat <- function(m1, m2) {
  if (is.null(m1$scores) || is.null(m2$scores)) stop("cross_meat needs keep_scores = TRUE")
  sqrt(m1$f * m2$f) * crossprod(m1$scores, m2$scores) / m1$n^2
}

# ---------------------------------------------------------------- display scales

display <- function(x, kind) switch(kind, x100 = 100 * x, pct = 100 * expm1(x), level = x)

report <- function(m, weights, model_id, quantity, kind) {
  r <- contrast(m, weights)
  r[, `:=`(model_id = model_id, quantity = quantity, kind = kind,
           display_estimate = display(estimate, kind), display_ci_low = display(ci_low, kind),
           display_ci_high = display(ci_high, kind), runners = m$G, observations = m$n)]
  setcolorder(r, c("model_id", "quantity"))
  r[]
}

# ---------------------------------------------------------------- export of the moments (data/aggregate)

moment_rows <- function(m, model_id) {
  p <- length(m$names)
  ij <- which(upper.tri(diag(p), diag = TRUE), arr.ind = TRUE)
  mats <- list(A = m$A, M = m$M)
  if (isTRUE(m$two_way)) mats <- c(mats, list(M2 = m$M2, M12 = m$M12, V = m$V_two_way))
  long <- rbindlist(lapply(names(mats), function(nm) {
    data.table(model_id = model_id, matrix = nm, row = m$names[ij[, 1]], col = m$names[ij[, 2]], value = mats[[nm]][ij])
  }))
  vec <- data.table(model_id = model_id, matrix = "b", row = m$names, col = "", value = m$b)
  rbind(long, vec)
}

model_row <- function(m, model_id, family, outcome, spec, kind, outcome_mean, note = "") {
  data.table(model_id = model_id, family = family, outcome = outcome, specification = spec, scale = kind,
             terms = paste(m$names, collapse = " "), observations = m$n, runners = m$G,
             dates = if (isTRUE(m$two_way)) m$G2 else NA_integer_, rank = m$k, outcome_mean = outcome_mean,
             two_way = isTRUE(m$two_way), min_runners_per_term = min(m$support), note = note)
}

ESTIMATES <- new.env()
ESTIMATES$models <- list()
ESTIMATES$moments <- list()
ESTIMATES$rows <- list()
ESTIMATES$cross <- list()

store <- function(m, model_id, family, outcome, spec, kind, outcome_mean, note = "") {
  ESTIMATES$models[[model_id]] <- model_row(m, model_id, family, outcome, spec, kind, outcome_mean, note)
  ESTIMATES$moments[[model_id]] <- moment_rows(m, model_id)
  invisible(m)
}

save_part <- function(part) {
  fwrite(rbindlist(ESTIMATES$models), file.path(out_dir, "aggregate", paste0("models_", part, ".csv")))
  fwrite(rbindlist(ESTIMATES$moments), file.path(out_dir, "aggregate", paste0("moments_", part, ".csv")))
  if (length(ESTIMATES$rows)) fwrite(rbindlist(ESTIMATES$rows, fill = TRUE), file.path(out_dir, paste0("estimates_", part, ".csv")))
  if (length(ESTIMATES$cross)) fwrite(rbindlist(ESTIMATES$cross), file.path(out_dir, "aggregate", paste0("cross_", part, ".csv")))
  message("saved part ", part, ": ", length(ESTIMATES$models), " models")
}

outcome_mean_display <- function(y, kind) if (kind == "pct") mean(exp(y)) else display(mean(y), kind)
