# Shared functions of the standalone reproduction: reading the aggregate files, rebuilding each model from its moments,
# contrasts with clustered standard errors, and the number formats of the paper.
#
# For each model, data/aggregate/moments.csv holds A = X'X/n and b = X'y/n for the temperature terms X after the fixed
# effects and the other covariates have been partialled out, and the clustered score covariance M = f sum_g s_g s_g' / n^2
# with f = G/(G-1) (n-1)/(n-k). The coefficients are beta = A^-1 b and their covariance is V = A^-1 M A^-1. For the
# two-way clustered models the file gives V directly (runner and date, computed on the full within design).

read_csv <- function(path, ...) fread(path, encoding = "UTF-8", na.strings = c("", "NA"), ...)

load_models <- function(agg) {
  models <- read_csv(file.path(agg, "models.csv"))
  mom <- read_csv(file.path(agg, "moments.csv"), colClasses = c(model_id = "character", matrix = "character",
                                                                 row = "character", col = "character", value = "double"))
  split_mom <- split(mom, by = "model_id", keep.by = FALSE)
  out <- vector("list", nrow(models))
  names(out) <- models$model_id
  for (i in seq_len(nrow(models))) {
    r <- models[i]
    nm <- strsplit(r$terms, " ", fixed = TRUE)[[1]]
    p <- length(nm)
    d <- split_mom[[r$model_id]]
    if (is.null(d)) stop("No moments for ", r$model_id)
    full <- function(which) {
      x <- d[matrix == which]
      m <- matrix(NA_real_, p, p, dimnames = list(nm, nm))
      ij <- cbind(match(x$row, nm), match(x$col, nm))
      m[ij] <- x$value
      m[ij[, 2:1, drop = FALSE]] <- x$value
      if (anyNA(m)) stop("Incomplete ", which, " for ", r$model_id)
      m
    }
    A <- full("A")
    M <- full("M")
    bb <- d[matrix == "b"]
    b <- setNames(bb$value[match(nm, bb$row)], nm)
    beta <- drop(solve(A, b))
    names(beta) <- nm
    V <- if (isTRUE(r$two_way)) full("V") else {
      Ai <- solve(A)
      Ai %*% M %*% Ai
    }
    V <- (V + t(V)) / 2
    dimnames(V) <- list(nm, nm)
    G <- c(r$runners_at_least, r$runners_at_most)
    if (isTRUE(r$two_way)) G <- pmin(G, r$second_clusters)
    out[[i]] <- list(id = r$model_id, names = nm, A = A, b = b, M = M, beta = beta, V = V, two_way = isTRUE(r$two_way),
                     df = G - 1, scale = r$scale, mean = r$outcome_mean)
  }
  out
}

load_cross <- function(agg) {
  x <- read_csv(file.path(agg, "cross_moments.csv"))
  x[, key := paste(model_1, model_2, sep = "|")]
  lapply(split(x, by = "key"), function(d) {
    r <- unique(d$row)
    cc <- unique(d$col)
    m <- matrix(NA_real_, length(r), length(cc), dimnames = list(r, cc))
    m[cbind(match(d$row, r), match(d$col, cc))] <- d$value
    m
  })
}

# Display scale of the paper: percentage points (x100), percent change of a log outcome (pct) or the outcome units.
display_value <- function(x, scale) switch(scale, x100 = 100 * x, pct = 100 * expm1(x), level = x)
display_se <- function(est, se, scale) switch(scale, x100 = 100 * se, pct = 100 * exp(est) * se, level = se)

weights_of <- function(terms, weights) {
  w <- as.numeric(strsplit(weights, " ", fixed = TRUE)[[1]])
  setNames(w, strsplit(terms, " ", fixed = TRUE)[[1]])
}

aligned <- function(m, w) {
  if (!all(names(w) %in% m$names)) stop("Terms not in ", m$id, ": ", paste(setdiff(names(w), m$names), collapse = " "))
  v <- setNames(numeric(length(m$names)), m$names)
  v[names(w)] <- w
  v
}

# t-based summaries at both ends of the released interval of runner counts (df[1] fewer, df[2] more degrees of freedom).
# The p value tests the value `null` (zero except for the share of the clock change tested against one).
summarise_t <- function(est, se, df, scale, null = 0) {
  q <- qt(0.975, df)
  p <- 2 * pt(-abs((est - null) / se), df)
  data.table(estimate = est, se = se, display_estimate = display_value(est, scale), display_se = display_se(est, se, scale),
             ci_low = display_value(est - q[1] * se, scale), ci_high = display_value(est + q[1] * se, scale),
             ci_low_narrow = display_value(est - q[2] * se, scale), ci_high_narrow = display_value(est + q[2] * se, scale),
             p_value = p[1], p_value_min = p[2], df_min = df[1], df_max = df[2])
}

linear_contrast <- function(m, w, null = 0) {
  v <- aligned(m, w)
  summarise_t(sum(v * m$beta), sqrt(drop(t(v) %*% m$V %*% v)), m$df, m$scale, null)
}

timing_contrast <- function(m1, m2, C, w) {
  # Difference between two models fitted on the same runs, with the covariance of their scores (cross moment C).
  v1 <- aligned(m1, w)
  v2 <- aligned(m2, w)
  V12 <- solve(m1$A) %*% C[m1$names, m2$names] %*% solve(m2$A)
  est <- sum(v1 * m1$beta) - sum(v2 * m2$beta)
  var <- drop(t(v1) %*% m1$V %*% v1 + t(v2) %*% m2$V %*% v2 - 2 * t(v1) %*% V12 %*% v2)
  summarise_t(est, sqrt(var), m1$df, m1$scale)
}

joint_test <- function(m, terms) {
  b <- m$beta[terms]
  V <- m$V[terms, terms, drop = FALSE]
  q <- length(terms)
  F <- drop(t(b) %*% solve(V, b)) / q
  p <- pf(F, q, m$df, lower.tail = FALSE)
  data.table(F_statistic = F, numerator_df = q, p_value = p[1], p_value_min = p[2], df_min = m$df[1], df_max = m$df[2])
}

# ---------------------------------------------------------------- formats of the paper

MINUS <- "\u2212"

fmt_num <- function(x, d) {
  if (length(x) != 1L || is.na(x)) return("")
  s <- formatC(x, format = "f", digits = d, big.mark = ",")
  if (startsWith(s, "-")) s <- paste0(MINUS, substring(s, 2))
  if (s == paste0(MINUS, formatC(0, format = "f", digits = d))) s <- substring(s, 2)
  s
}

fmt_ci <- function(lo, hi, d) paste(fmt_num(lo, d), "to", fmt_num(hi, d))

fmt_p <- function(p) if (p < 0.001) "< 0.001" else paste("=", formatC(p, format = "f", digits = 3))

# p value in a table cell, with values below 0.001 printed as <0.001 (Table S4).
fmt_p_cell <- function(p, d = 3) if (is.na(p)) "" else if (p < 0.001) "<0.001" else fmt_num(p, d)

stars_of <- function(p) ifelse(is.na(p), "", ifelse(p < 0.01, "***", ifelse(p < 0.05, "**", ifelse(p < 0.10, "*", ""))))

html_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

# Restricted cubic spline of the paper (used to check the weights in scripts/spec/contrasts.csv).
RCS_KNOTS <- c(4.064111328125023, 15.399438476562523, 27.64072875976565)
P50 <- 15.399438476562523
P90 <- 27.64072875976565
P95 <- 30.50571594238283
rcs_basis <- function(t, knots = RCS_KNOTS) {
  k <- (knots - 20) / 10
  raw <- function(z) {
    h <- pmax(z - k[1], 0)^3 - pmax(z - k[2], 0)^3 * (k[3] - k[1]) / (k[3] - k[2]) +
      pmax(z - k[3], 0)^3 * (k[2] - k[1]) / (k[3] - k[2])
    cbind(z, h / (k[3] - k[1])^2)
  }
  x <- (t - 20) / 10
  raw(x) - matrix(raw(0), nrow = length(x), ncol = 2, byrow = TRUE)
}
