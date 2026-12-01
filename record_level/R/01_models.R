# Record-level models of the paper, one part per call (memory of a laptop is enough for each part).
#   sessions   Tables 1 and S2 (panel A), Table S3 (panel A), weekend interactions, Figures 2 and S2
#   daily      Tables 2 and 3 (same-day rows), S2 (panels B and D), S3 (panel B), Figures 3b, S2 and S3b
#   windows    Daily probability of a run starting in each window of the day (Section 4.3)
#   lags       Distributed lags: Tables 2, S2 and S3 and Figures 3a and S3a
#   weekly     Weekly totals: Tables 2, S2 and S3
#   clock      Switches to and from daylight saving time (Section 4.6, Supplementary Section S3, Table S4 and Figure S4)
#   selection  Heart-rate recording among recorded runs, and the Lee-type bounds
# Each part writes the moments of every model to outputs/record_level/aggregate/ and the contrasts reported in the paper
# to outputs/record_level/estimates_<part>.csv. Usage: Rscript --vanilla record_level/R/01_models.R <part>
# The environment variable FITREC_SPECS (a comma-separated list of specification names, such as months,runner_season)
# restricts a part to those specifications, to add models without refitting the whole part; the part files then carry
# the list in their names.

source(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "00_setup.R"))

TOP <- "D30plus"
NEXT <- "D25_30"
emit <- function(r) ESTIMATES$rows[[length(ESTIMATES$rows) + 1L]] <- r
SPECS <- if (nzchar(Sys.getenv("FITREC_SPECS"))) strsplit(Sys.getenv("FITREC_SPECS"), ",")[[1]] else NULL
want <- function(spec) is.null(SPECS) || spec %in% SPECS
part_tag <- function(base) if (is.null(SPECS)) base else paste0(base, "_", paste(SPECS, collapse = "_"))

spline_contrasts <- function(m, model_id, kind, sample_t) {
  # P95 and P90 against the median, and the spline averaged over each bin minus its average over the reference bin.
  b50 <- rcs_basis(P50)
  for (q in list(c("P95", P95), c("P90", P90))) {
    v <- rcs_basis(as.numeric(q[2])) - b50
    emit(report(m, setNames(drop(v), c("S1", "S2")), model_id, paste0("spline_", q[1]), kind))
  }
  idx <- bin_index(sample_t)
  B <- rcs_basis(sample_t)
  ref <- colMeans(B[idx == which(BIN_KEYS == BIN_REF) - 1L, , drop = FALSE])
  means <- rbindlist(lapply(seq_along(BIN_KEYS), function(j) {
    sel <- idx == j - 1L
    mb <- colMeans(B[sel, , drop = FALSE])
    emit(report(m, setNames(mb - ref, c("S1", "S2")), model_id, paste0("spline_bin_", BIN_KEYS[j]), kind))
    data.table(model_id = model_id, bin = BIN_KEYS[j], mean_S1 = mb[1], mean_S2 = mb[2],
               mean_temperature = mean(sample_t[sel]), observations = sum(sel))
  }))
  ESTIMATES$spline_bins[[model_id]] <- means
}
ESTIMATES$spline_bins <- list()

finite_rows <- function(dt, cols) Reduce(`&`, lapply(cols, function(c) is.finite(dt[[c]])))

# ================================================================= sessions

part_sessions <- function() {
  s0 <- read_input("sessions")
  s0[, local_date_key := local_date]
  s0[, runner_cell := paste(runner_id, cell_10km)]
  bins <- add_bins(s0)
  add_spline(s0)
  hours <- setdiff(dummies(s0, "start_hour", "hour_", drop_first = FALSE), "hour_17")   # reference hour 17:00
  outcomes <- list(start_minutes = c("start_minutes_local", "level"), start_before_09 = c("start_before_09", "x100"),
                   start_after_19 = c("start_after_19", "x100"), gap = c("gap_c", "level"),
                   day_percentile = c("session_day_percentile", "x100"), speed = c("gps_speed_median_m_s", "level"),
                   log_duration = c("log_duration", "pct"), log_distance = c("log_distance", "pct"))
  robust_set <- c("start_minutes", "start_before_09", "start_after_19", "gap", "speed")
  spline_set <- c("start_minutes", "start_before_09", "start_after_19", "gap", "speed", "log_duration", "log_distance",
                  "day_percentile")
  for (oid in names(outcomes)) {
    y <- outcomes[[oid]][1]
    kind <- outcomes[[oid]][2]
    s <- s0[finite_rows(s0, c("a3_precip_mm", y))]
    message(oid, ": ", nrow(s), " runs")
    ymean <- outcome_mean_display(s[[y]], kind)
    for (col in 1:4) {
      if (!want(paste0("c", col))) next
      tm <- ladder_terms(s, col)
      id <- sprintf("session/%s/c%d", oid, col)
      m <- fit_fwl(s, y, bins, tm$nuisance, tm$fe, keep_scores = (oid == "gap"))
      store(m, id, "session", oid, paste0("column ", col), kind, ymean)
      emit(report(m, setNames(1, TOP), id, "bin_30plus", kind))
      emit(report(m, setNames(1, NEXT), id, "bin_25_30", kind))
      if (oid == "gap") {
        fx <- fit_fwl(s, y, bins, c(tm$nuisance, hours), tm$fe, keep_scores = TRUE)
        idf <- sprintf("session/gap_fixed_hour/c%d", col)
        store(fx, idf, "session", "gap_fixed_hour", paste0("column ", col), kind, ymean, "start-hour indicators (reference 17:00)")
        emit(report(fx, setNames(1, TOP), idf, "bin_30plus", kind))
        emit(report(fx, setNames(1, NEXT), idf, "bin_25_30", kind))
        ESTIMATES$cross[[paste0(id, "|", idf)]] <- cross_rows(m, fx, id, idf)
        emit(timing_rows(m, fx, sprintf("session/gap_timing/c%d", col), kind))
      }
    }
    # Weather variants of the main specification (Supplementary Table S2).
    tm <- ladder_terms(s, 4)
    nuis_noprecip <- setdiff(tm$nuisance, "a3_precip_mm")
    if (want("noprecip")) {
      m <- fit_fwl(s, y, bins, nuis_noprecip, "runner_id", keep_scores = (oid == "gap"))
      id <- sprintf("session/%s/noprecip", oid)
      store(m, id, "session", oid, "column 4 without precipitation", kind, ymean)
      emit(report(m, setNames(1, TOP), id, "bin_30plus", kind))
      if (oid == "gap") {
        fx <- fit_fwl(s, y, bins, c(nuis_noprecip, hours), "runner_id", keep_scores = TRUE)
        store(fx, "session/gap_fixed_hour/noprecip", "session", "gap_fixed_hour", "column 4 without precipitation", kind, ymean)
        emit(report(fx, setNames(1, TOP), "session/gap_fixed_hour/noprecip", "bin_30plus", kind))
        ESTIMATES$cross[[paste0(id, "|fixed")]] <- cross_rows(m, fx, id, "session/gap_fixed_hour/noprecip")
        emit(timing_rows(m, fx, "session/gap_timing/noprecip", kind))
      }
    }
    if (want("weather3")) {
      s3 <- s[finite_rows(s, c("a3_wind_ms", "a3_rad_mj"))]
      tm3 <- ladder_terms(s3, 4)
      nuis3 <- c(tm3$nuisance, "a3_wind_ms", "a3_rad_mj")
      m <- fit_fwl(s3, y, bins, nuis3, "runner_id", keep_scores = (oid == "gap"))
      id <- sprintf("session/%s/weather3", oid)
      store(m, id, "session", oid, "column 4 with precipitation, wind and radiation", kind, outcome_mean_display(s3[[y]], kind))
      emit(report(m, setNames(1, TOP), id, "bin_30plus", kind))
      if (oid == "gap") {
        fx <- fit_fwl(s3, y, bins, c(nuis3, hours), "runner_id", keep_scores = TRUE)
        store(fx, "session/gap_fixed_hour/weather3", "session", "gap_fixed_hour", "column 4 with precipitation, wind and radiation",
              kind, outcome_mean_display(s3[[y]], kind))
        emit(report(fx, setNames(1, TOP), "session/gap_fixed_hour/weather3", "bin_30plus", kind))
        ESTIMATES$cross[[paste0(id, "|fixed")]] <- cross_rows(m, fx, id, "session/gap_fixed_hour/weather3")
        emit(timing_rows(m, fx, "session/gap_timing/weather3", kind))
      }
    }
    # Robustness checks (Supplementary Table S3, panel A) and the weekend interaction. The seasonal checks replace the two
    # pairs of harmonics by calendar-month indicators for each hemisphere (of the run), or give each runner her own
    # annual and semi-annual cycle (runner fixed effects with runner-specific slopes on the four harmonic terms).
    if (oid %in% robust_set) {
      dow <- dummies(s, "dow", "dow_")
      yrs <- year_dummies(s)
      checks <- list(
        dew = list(rows = finite_rows(s, "day_max_dew_c"), nuis = c(tm$nuisance, "day_max_dew_c"), fe = "runner_id"),
        sun = list(rows = finite_rows(s, c("sunrise_h", "sunset_h")), nuis = c(tm$nuisance, "sunrise_h", "sunset_h"), fe = "runner_id"),
        months = list(rows = rep(TRUE, nrow(s)), nuis = c(hemisphere_months(s, as.integer(s$geo_mean_y < 0)), dow, "a3_precip_mm", yrs),
                      fe = "runner_id"),
        runner_season = list(rows = rep(TRUE, nrow(s)), nuis = c(dow, "a3_precip_mm", yrs), fe = "runner_id", slopes = SEASON),
        twoway = list(rows = rep(TRUE, nrow(s)), nuis = tm$nuisance, fe = "runner_id", cluster2 = "local_date_key"),
        cell = list(rows = rep(TRUE, nrow(s)), nuis = tm$nuisance, fe = "runner_cell"),
        usual = list(rows = s$at_usual_cell == 1, nuis = tm$nuisance, fe = "runner_id"),
        equal = list(rows = rep(TRUE, nrow(s)), nuis = tm$nuisance, fe = "runner_id", weights = "w_equal"))
      s[, w_equal := 1 / .N, by = runner_id]
      for (ck in names(checks)) {
        if (!want(ck)) next
        cfg <- checks[[ck]]
        ss <- s[cfg$rows]
        if (ck == "usual") {
          tmu <- ladder_terms(ss, 4)
          cfg$nuis <- tmu$nuisance
        }
        m <- fit_fwl(ss, y, bins, cfg$nuis, cfg$fe, weights = cfg$weights, cluster2 = cfg$cluster2, slopes = cfg$slopes)
        id <- sprintf("session/%s/%s", oid, ck)
        store(m, id, "session", oid, ck, kind, outcome_mean_display(ss[[y]], kind))
        emit(report(m, setNames(1, TOP), id, "bin_30plus", kind))
      }
      # Weekend interaction: weekday indicators replaced by a weekend indicator, bins interacted with it; for the gap and
      # the early starts also with two-way clustering by runner and date.
      wk <- paste0("weekend_", bins)
      for (j in seq_along(bins)) set(s, j = wk[j], value = s[[bins[j]]] * s$weekend)
      nuis_w <- c(SEASON, "a3_precip_mm", year_dummies(s), "weekend")
      for (spec in c("weekend", "weekend_twoway")) {
        if (!want(spec) || (spec == "weekend_twoway" && !oid %in% c("start_before_09", "gap"))) next
        m <- fit_fwl(s, y, c(bins, wk), nuis_w, "runner_id", cluster2 = if (spec == "weekend_twoway") "local_date_key" else NULL)
        id <- sprintf("session/%s/%s", oid, spec)
        store(m, id, "session", oid, if (spec == "weekend") "weekend interaction" else "weekend interaction, two-way clustering",
              kind, ymean)
        emit(report(m, setNames(1, TOP), id, "weekday_30plus", kind))
        emit(report(m, setNames(c(1, 1), c(TOP, paste0("weekend_", TOP))), id, "weekend_30plus", kind))
        emit(report(m, setNames(1, paste0("weekend_", TOP)), id, "weekend_minus_weekday_30plus", kind))
        jt <- joint_test(m, wk)
        emit(jt[, `:=`(model_id = id, quantity = "weekend_interaction_joint_test")])
      }
    }
    # Restricted cubic spline in place of the bins (Table S3 and Figure S2).
    if (oid %in% spline_set && want("spline")) {
      m <- fit_fwl(s, y, c("S1", "S2"), tm$nuisance, "runner_id", keep_scores = (oid == "gap"))
      id <- sprintf("spline/session/%s", oid)
      store(m, id, "session", oid, "column 4, restricted cubic spline", kind, ymean)
      spline_contrasts(m, id, kind, s$day_max_c)
      if (oid == "gap") {
        fx <- fit_fwl(s, y, c("S1", "S2"), c(tm$nuisance, hours), "runner_id", keep_scores = TRUE)
        store(fx, "spline/session/gap_fixed_hour", "session", "gap_fixed_hour", "column 4, restricted cubic spline", kind, ymean)
        spline_contrasts(fx, "spline/session/gap_fixed_hour", kind, s$day_max_c)
        ESTIMATES$cross[["spline/session/gap|fixed"]] <- cross_rows(m, fx, id, "spline/session/gap_fixed_hour")
      }
    }
  }
  save_part(part_tag("sessions"))
  if (length(ESTIMATES$spline_bins)) fwrite(rbindlist(ESTIMATES$spline_bins), file.path(out_dir, "aggregate", "spline_bins_sessions.csv"))
}

cross_rows <- function(m1, m2, id1, id2) {
  C <- cross_meat(m1, m2)
  ij <- as.matrix(expand.grid(seq_along(m1$names), seq_along(m2$names)))
  data.table(model_1 = id1, model_2 = id2, row = m1$names[ij[, 1]], col = m2$names[ij[, 2]], value = C[ij])
}

timing_rows <- function(m1, m2, id, kind) {
  # Observed gap minus the gap at a fixed start hour, with the joint covariance of the two fits.
  C <- cross_meat(m1, m2)
  A1i <- solve(m1$A)
  A2i <- solve(m2$A)
  V12 <- A1i %*% C %*% A2i
  out <- list()
  for (lab in c("30plus", "25_30")) {
    j <- paste0("D", lab)
    est <- m1$beta[j] - m2$beta[j]
    var <- m1$V[j, j] + m2$V[j, j] - 2 * V12[which(m1$names == j), which(m2$names == j)]
    se <- sqrt(var)
    q <- qt(0.975, m1$G - 1)
    out[[lab]] <- data.table(model_id = id, quantity = paste0("bin_", lab), estimate = est, se = se,
                             ci_low = est - q * se, ci_high = est + q * se, p_value = 2 * pt(-abs(est / se), m1$G - 1),
                             kind = kind, display_estimate = est, display_ci_low = est - q * se, display_ci_high = est + q * se,
                             runners = m1$G, observations = m1$n)
  }
  rbindlist(out)
}

# ================================================================= daily panel: same day and workout types

SPORTS <- c("any_sport", "outdoor_running", "treadmill_running", "outdoor_cycling", "cycling_recreation", "cycling_transport",
            "indoor_cycling", "walking_hiking", "swimming", "indoor_training", "indoor_all")

part_daily <- function(which = NULL) {
  d0 <- read_input("runner_days")
  keep <- c("runner_id", "date_key", "year_month", "usual_runner", "year", "dow", SEASON, "day_max_c", "a3_precip_mm",
            "a3_wind_ms", "a3_rad_mj", "day_max_dew_c", "sunrise_h", "sunset_h", "run", "run_any_recorded",
            paste0("sport_", SPORTS))
  d0 <- d0[, ..keep]
  d <- d0[finite_rows(d0, c("a3_precip_mm", "day_max_c"))]
  rm(d0)
  gc()
  south <- south_of_runners()
  bins <- add_bins(d)
  add_spline(d)
  message("runner-days: ", nrow(d))
  ys <- c(same_day_run = "run", same_day_run_any_recorded = "run_any_recorded", setNames(paste0("sport_", SPORTS), SPORTS))
  if (!is.null(which)) ys <- ys[intersect(names(ys), which)]
  robust_set <- c("same_day_run", "any_sport", "outdoor_cycling", "indoor_cycling", "indoor_all")
  spline_set <- c("same_day_run", "same_day_run_any_recorded", SPORTS)
  tm4 <- ladder_terms(d, 4)
  d[, w_equal := 1 / .N, by = runner_id]
  d3 <- finite_rows(d, c("a3_wind_ms", "a3_rad_mj"))
  for (oid in names(ys)) {
    y <- ys[[oid]]
    fam <- if (oid %in% SPORTS) "sports" else "daily"
    ymean <- 100 * mean(d[[y]])
    for (col in 1:4) {
      if (!want(paste0("c", col))) next
      tm <- ladder_terms(d, col)
      id <- sprintf("%s/%s/c%d", fam, oid, col)
      m <- fit_fwl(d, y, bins, tm$nuisance, tm$fe)
      store(m, id, fam, oid, paste0("column ", col), "x100", ymean)
      emit(report(m, setNames(1, TOP), id, "bin_30plus", "x100"))
      emit(report(m, setNames(1, NEXT), id, "bin_25_30", "x100"))
    }
    if (want("noprecip")) {
      m <- fit_fwl(d, y, bins, setdiff(tm4$nuisance, "a3_precip_mm"), "runner_id")
      id <- sprintf("%s/%s/noprecip", fam, oid)
      store(m, id, fam, oid, "column 4 without precipitation", "x100", ymean)
      emit(report(m, setNames(1, TOP), id, "bin_30plus", "x100"))
    }
    if (want("weather3")) {
      s3 <- d[d3]
      m <- fit_fwl(s3, y, bins, c(ladder_terms(s3, 4)$nuisance, "a3_wind_ms", "a3_rad_mj"), "runner_id")
      id <- sprintf("%s/%s/weather3", fam, oid)
      store(m, id, fam, oid, "column 4 with precipitation, wind and radiation", "x100", 100 * mean(s3[[y]]))
      emit(report(m, setNames(1, TOP), id, "bin_30plus", "x100"))
      rm(s3)
    }
    if (oid %in% robust_set) {
      # Seasonal checks as for the runs, with the hemisphere of each runner's usual location.
      checks <- list(
        dew = list(rows = finite_rows(d, "day_max_dew_c"), extra = "day_max_dew_c", fe = "runner_id"),
        sun = list(rows = finite_rows(d, c("sunrise_h", "sunset_h")), extra = c("sunrise_h", "sunset_h"), fe = "runner_id"),
        months = list(rows = NULL, fe = "runner_id"),
        runner_season = list(rows = NULL, fe = "runner_id", slopes = SEASON),
        twoway = list(rows = NULL, fe = "runner_id", cluster2 = "date_key"),
        usual = list(rows = d$usual_runner == 1, fe = "runner_id"),
        equal = list(rows = NULL, fe = "runner_id", weights = "w_equal"))
      for (ck in names(checks)) {
        if (!want(ck)) next
        cfg <- checks[[ck]]
        ss <- if (is.null(cfg$rows)) d else d[cfg$rows]
        nuis <- switch(ck,
                       months = c(hemisphere_months(ss, south[as.character(ss$runner_id)]), dummies(ss, "dow", "dow_"),
                                  "a3_precip_mm", year_dummies(ss)),
                       runner_season = c(dummies(ss, "dow", "dow_"), "a3_precip_mm", year_dummies(ss)),
                       c(ladder_terms(ss, 4)$nuisance, cfg$extra))
        m <- fit_fwl(ss, y, bins, nuis, cfg$fe, weights = cfg$weights, cluster2 = cfg$cluster2, slopes = cfg$slopes)
        id <- sprintf("%s/%s/%s", fam, oid, ck)
        store(m, id, fam, oid, ck, "x100", 100 * mean(ss[[y]]))
        emit(report(m, setNames(1, TOP), id, "bin_30plus", "x100"))
        if (!identical(ss, d)) rm(ss)
      }
    }
    if (oid %in% spline_set && want("spline")) {
      m <- fit_fwl(d, y, c("S1", "S2"), tm4$nuisance, "runner_id")
      id <- sprintf("spline/%s/%s", fam, oid)
      store(m, id, fam, oid, "column 4, restricted cubic spline", "x100", ymean)
      spline_contrasts(m, id, "x100", d$day_max_c)
    }
    gc()
  }
  tag <- part_tag(if (is.null(which)) "daily" else paste0("daily_", paste(which, collapse = "_")))
  if ((!is.null(which) && !"extras" %in% which) || !want("extras")) {
    save_part(tag)
    if (length(ESTIMATES$spline_bins)) fwrite(rbindlist(ESTIMATES$spline_bins), file.path(out_dir, "aggregate", paste0("spline_bins_", tag, ".csv")))
    return(invisible())
  }
  # Precipitation coefficient of the main same-day model (precipitation added to the reported terms).
  m <- fit_fwl(d, "run", c(bins, "a3_precip_mm"), setdiff(tm4$nuisance, "a3_precip_mm"), "runner_id")
  store(m, "daily/same_day_run/c4_precipitation", "daily", "same_day_run", "column 4, precipitation reported", "x100", 100 * mean(d$run))
  emit(report(m, setNames(1, "a3_precip_mm"), "daily/same_day_run/c4_precipitation", "precipitation_per_mm", "x100"))
  # Run rates and observations by bin (reference rate of the text).
  idx <- bin_index(d$day_max_c)
  ESTIMATES$descriptives <- rbindlist(lapply(seq_along(BIN_KEYS), function(j) {
    sel <- idx == j - 1L
    data.table(table = "runner_days", bin = BIN_KEYS[j], quantity = c("run_rate_percent", "share_of_runner_days"),
               value = c(100 * mean(d$run[sel]), mean(sel)))
  }))
  save_part(tag)
  if (length(ESTIMATES$spline_bins)) fwrite(rbindlist(ESTIMATES$spline_bins), file.path(out_dir, "aggregate", paste0("spline_bins_", tag, ".csv")))
  fwrite(ESTIMATES$descriptives, file.path(out_dir, "aggregate", "descriptives_daily.csv"))
}

# ================================================================= daily panel: runs by window of the day

WINDOWS <- list(before_09 = c(0, 9), `09_12` = c(9, 12), `12_17` = c(12, 17), `17_19` = c(17, 19), after_19 = c(19, 24))

part_windows <- function() {
  # Indicator that the runner started a run with heart-rate data in each local window of the day, on each runner-day of
  # the panel (runs at any location on that date), and the main specification for each window.
  d <- read_input("runner_days")[, c("runner_id", "date_key", "year", "dow", SEASON, "day_max_c", "a3_precip_mm"), with = FALSE]
  d <- d[finite_rows(d, c("a3_precip_mm", "day_max_c"))]
  runs <- read_input("sessions")[, .(runner_id, date_key = local_date, start_hour)]
  for (w in names(WINDOWS)) {
    col <- paste0("window_", w)
    lim <- WINDOWS[[w]]
    hit <- unique(runs[start_hour >= lim[1] & start_hour < lim[2], .(runner_id, date_key)])[, v := 1]
    d[hit, (col) := i.v, on = .(runner_id, date_key)]
    d[is.na(get(col)), (col) := 0]
  }
  bins <- add_bins(d)
  tm <- ladder_terms(d, 4)
  idx <- bin_index(d$day_max_c)
  desc <- list()
  for (w in names(WINDOWS)) {
    col <- paste0("window_", w)
    m <- fit_fwl(d, col, bins, tm$nuisance, "runner_id")
    id <- sprintf("daily/window_%s/c4", w)
    store(m, id, "daily", paste0("window_", w), "column 4", "x100", 100 * mean(d[[col]]))
    emit(report(m, setNames(1, TOP), id, "bin_30plus", "x100"))
    desc[[w]] <- rbindlist(lapply(seq_along(BIN_KEYS), function(j) {
      data.table(table = "runner_days", bin = BIN_KEYS[j], quantity = paste0("window_", w, "_rate_percent"),
                 value = 100 * mean(d[[col]][idx == j - 1L]))
    }))
  }
  save_part("windows")
  fwrite(rbindlist(desc), file.path(out_dir, "aggregate", "descriptives_windows.csv"))
}

# ================================================================= distributed lags

DL_NAMES <- c(paste0("tmax_lead", 3:1), paste0("tmax_lag", 0:7))

bin_matrix <- function(dt, vars, prefixes) {
  # Bin indicators of several daily maxima (lags and leads) as one matrix, without adding columns to the data.
  p <- length(BIN_KEEP)
  X <- matrix(0, nrow(dt), p * length(vars))
  nm <- character(0)
  for (v in seq_along(vars)) {
    idx <- bin_index(dt[[vars[v]]])
    for (j in seq_along(BIN_KEEP)) X[, (v - 1) * p + j] <- as.numeric(idx == which(BIN_KEYS == BIN_KEEP[j]) - 1L)
    nm <- c(nm, paste0(prefixes[v], "D", BIN_KEEP))
  }
  colnames(X) <- nm
  X
}

spline_matrix <- function(dt, vars, prefixes) {
  X <- do.call(cbind, lapply(vars, function(v) rcs_basis(dt[[v]])))
  colnames(X) <- unlist(lapply(prefixes, function(p) paste0(p, c("S1", "S2"))))
  X
}

part_lags <- function(which = c("c1", "c2", "c3", "c4", "noprecip", "weather3", "dew", "months", "runner_season", "twoway",
                                "usual", "equal", "plags", "spline")) {
  cols <- c("runner_id", "date_key", "year_month", "usual_runner", "year", "dow", SEASON, "a3_precip_mm", "a3_wind_ms",
            "a3_rad_mj", "day_max_dew_c", "run", DL_NAMES, paste0("precip_lead", 3:1), paste0("precip_lag", 0:7))
  d <- read_input("runner_days")[, ..cols]
  d <- d[finite_rows(d, c(DL_NAMES, "a3_precip_mm"))]
  gc()
  prefixes <- paste0(sub("tmax_", "", DL_NAMES), "_")
  south <- if ("months" %in% which) south_of_runners() else NULL
  message("distributed-lag runner-days: ", nrow(d))
  for (spec in which) {
    spline <- spec == "spline"
    rows <- switch(spec, weather3 = finite_rows(d, c("a3_wind_ms", "a3_rad_mj")), dew = finite_rows(d, "day_max_dew_c"),
                   usual = d$usual_runner == 1, plags = finite_rows(d, c(paste0("precip_lead", 3:1), paste0("precip_lag", 0:7))),
                   NULL)
    s <- if (is.null(rows)) d else d[rows]
    if (spec == "equal") s[, w_equal := 1 / .N, by = runner_id]
    X <- if (spline) spline_matrix(s, DL_NAMES, prefixes) else bin_matrix(s, DL_NAMES, prefixes)
    temp <- colnames(X)
    col <- if (spec %in% c("c1", "c2", "c3")) as.integer(substr(spec, 2, 2)) else 4L
    tm <- ladder_terms(s, col)
    nuis <- switch(spec,
                   noprecip = setdiff(tm$nuisance, "a3_precip_mm"),
                   weather3 = c(tm$nuisance, "a3_wind_ms", "a3_rad_mj"),
                   dew = c(tm$nuisance, "day_max_dew_c"),
                   months = c(hemisphere_months(s, south[as.character(s$runner_id)]), dummies(s, "dow", "dow_"),
                              "a3_precip_mm", year_dummies(s)),
                   runner_season = c(dummies(s, "dow", "dow_"), "a3_precip_mm", year_dummies(s)),
                   plags = c(setdiff(tm$nuisance, "a3_precip_mm"), paste0("precip_lead", 3:1), paste0("precip_lag", 0:7)),
                   tm$nuisance)
    m <- fit_fwl(s, "run", temp, nuis, tm$fe, weights = if (spec == "equal") "w_equal" else NULL,
                 cluster2 = if (spec == "twoway") "date_key" else NULL, X = X,
                 slopes = if (spec == "runner_season") SEASON else NULL)
    rm(X)
    gc()
    id <- if (spline) "spline/lags/run" else sprintf("lags/run/%s", spec)
    store(m, id, "lags", "run", spec, "x100", 100 * mean(s$run))
    if (!spline) {
      lag <- function(k, key = "30plus") if (k >= 0) paste0("lag", k, "_D", key) else paste0("lead", -k, "_D", key)
      one <- function(ks) setNames(rep(1, length(ks)), vapply(ks, lag, ""))
      emit(report(m, one(0), id, "day_0", "x100"))
      emit(report(m, one(1:7), id, "days_1_to_7", "x100"))
      emit(report(m, one(0:7), id, "cumulative_days_0_to_7", "x100"))
      emit(report(m, one(-3:-1), id, "leads_1_to_3_sum", "x100"))
      for (k in c(-3:-1, 1:7)) emit(report(m, one(k), id, paste0("day_", k), "x100"))
      for (k in 1:6) emit(report(m, one(0:k), id, paste0("cumulative_days_0_to_", k), "x100"))
      leads <- grep("^lead[123]_D", m$names, value = TRUE)
      emit(joint_test(m, leads)[, `:=`(model_id = id, quantity = "leads_joint_test")])
    } else {
      v <- drop(rcs_basis(P95) - rcs_basis(P50))
      for (k in -3:7) {
        pre <- if (k >= 0) paste0("lag", k, "_") else paste0("lead", -k, "_")
        emit(report(m, setNames(v, paste0(pre, c("S1", "S2"))), id, paste0("spline_P95_day_", k), "x100"))
      }
      for (k in 0:7) {
        w <- unlist(lapply(0:k, function(j) setNames(v, paste0("lag", j, "_", c("S1", "S2")))))
        emit(report(m, w, id, paste0("spline_P95_cumulative_0_to_", k), "x100"))
      }
    }
    rm(s, m)
    gc()
  }
  save_part(paste0("lags_", paste(which, collapse = "_")))
}

# ================================================================= weekly totals

part_weekly <- function() {
  w0 <- read_input("runner_weeks")
  bins <- paste0("wbin_", BIN_KEEP)
  w <- w0[days_a3_precip_mm == 7 & is.finite(a3_precip_mm)]
  w[, w_equal := 1 / .N, by = runner_id]
  south <- south_of_runners()
  for (oid in c("minutes", "km", "runs", "any_workouts")) {
    ymean <- mean(w[[oid]])
    for (col in 1:4) {
      if (!want(paste0("c", col))) next
      tm <- ladder_terms(w, col, weekday = FALSE)
      id <- sprintf("weekly/%s/c%d", oid, col)
      m <- fit_fwl(w, oid, bins, tm$nuisance, tm$fe)
      store(m, id, "weekly", oid, paste0("column ", col), "level", ymean)
      emit(report(m, setNames(1, "wbin_30plus"), id, "one_more_day_30plus", "level"))
    }
    tm <- ladder_terms(w, 4, weekday = FALSE)
    if (want("noprecip")) {
      m <- fit_fwl(w, oid, bins, setdiff(tm$nuisance, "a3_precip_mm"), "runner_id")
      store(m, sprintf("weekly/%s/noprecip", oid), "weekly", oid, "column 4 without precipitation", "level", ymean)
      emit(report(m, setNames(1, "wbin_30plus"), sprintf("weekly/%s/noprecip", oid), "one_more_day_30plus", "level"))
    }
    if (want("weather3")) {
      s3 <- w0[days_a3_precip_mm == 7 & days_a3_wind_ms == 7 & days_a3_rad_mj == 7 &
                 is.finite(a3_precip_mm) & is.finite(a3_wind_ms) & is.finite(a3_rad_mj)]
      m <- fit_fwl(s3, oid, bins, c(ladder_terms(s3, 4, weekday = FALSE)$nuisance, "a3_wind_ms", "a3_rad_mj"), "runner_id")
      store(m, sprintf("weekly/%s/weather3", oid), "weekly", oid, "column 4 with precipitation, wind and radiation", "level", mean(s3[[oid]]))
      emit(report(m, setNames(1, "wbin_30plus"), sprintf("weekly/%s/weather3", oid), "one_more_day_30plus", "level"))
    }
    if (oid %in% c("minutes", "km")) {
      yrs <- year_dummies(w)
      cases <- list(months = list(rows = NULL, nuis = c(hemisphere_months(w, south[as.character(w$runner_id)]), "a3_precip_mm", yrs),
                                  fe = "runner_id"),
                    runner_season = list(rows = NULL, nuis = c("a3_precip_mm", yrs), fe = "runner_id", slopes = SEASON),
                    twoway = list(rows = NULL, nuis = tm$nuisance, fe = "runner_id", cluster2 = "week"),
                    equal = list(rows = NULL, nuis = tm$nuisance, fe = "runner_id", weights = "w_equal"),
                    usual = list(rows = w$usual_runner == 1, fe = "runner_id"))
      for (ck in names(cases)) {
        if (!want(ck)) next
        cfg <- cases[[ck]]
        ss <- if (is.null(cfg$rows)) w else w[cfg$rows]
        nuis <- if (ck == "usual") ladder_terms(ss, 4, weekday = FALSE)$nuisance else cfg$nuis
        m <- fit_fwl(ss, oid, bins, nuis, cfg$fe, weights = cfg$weights, cluster2 = cfg$cluster2, slopes = cfg$slopes)
        id <- sprintf("weekly/%s/%s", oid, ck)
        store(m, id, "weekly", oid, ck, "level", mean(ss[[oid]]))
        emit(report(m, setNames(1, "wbin_30plus"), id, "one_more_day_30plus", "level"))
      }
    }
  }
  save_part(part_tag("weekly"))
}

# ================================================================= clock changes (daylight saving time)

part_clock <- function() {
  # Runs from 21 days before to 20 days after each switch to or from daylight saving time in the IANA zone of the run;
  # a run in the windows of two switches goes to the most recent past switch, or to the nearer one if both lie ahead.
  # Jumps after forward and backward switches, separate linear trends before and after each type of switch, fixed effects
  # for each runner, zone and switch, errors clustered by runner. The main version holds the temperature bins, the daily
  # precipitation and weekday indicators fixed; the second drops the precipitation on the same runs; the third uses a
  # restricted cubic spline and no precipitation (Supplementary Table S4).
  s <- read_input("sessions")
  z <- read_input("clock_zones")
  ch <- read_input("clock_changes")
  s <- merge(s, z, by = "session_id")
  window <- ch[, .(days_from = -21:20), by = .(gps_iana_zone, change, forward)]
  window[, date := as.IDate(change) + days_from]
  window[, `:=`(future = days_from < 0, distance = abs(days_from))]
  setorder(window, gps_iana_zone, date, future, distance)
  window <- unique(window, by = c("gps_iana_zone", "date"))
  s[, date := as.IDate(local_date)]
  d <- merge(s, window, by = c("gps_iana_zone", "date"))
  d[, after := as.numeric(days_from >= 0)]
  d[, `:=`(forward_jump = after * forward, back_jump = after * (1 - forward),
           forward_before = days_from * forward * (1 - after), forward_after = days_from * forward * after,
           back_before = days_from * (1 - forward) * (1 - after), back_after = days_from * (1 - forward) * after)]
  d[, fe := paste(runner_id, gps_iana_zone, change)]
  add_spline(d)
  bins <- add_bins(d)
  dow <- dummies(d, "dow", "dow_")
  trends <- c("forward_before", "forward_after", "back_before", "back_after")
  versions <- list(bins_precip = list(rows = is.finite(d$a3_precip_mm), nuis = c(trends, bins, dow, "a3_precip_mm"),
                                      label = "bins of the daily maximum, precipitation and weekday indicators"),
                   bins_noprecip = list(rows = is.finite(d$a3_precip_mm), nuis = c(trends, bins, dow),
                                        label = "bins of the daily maximum and weekday indicators, no precipitation",
                                        note = "the runs of clock/start_minutes/bins_precip"),
                   spline = list(rows = rep(TRUE, nrow(d)), nuis = c(trends, "S1", "S2", dow),
                                 label = "restricted cubic spline and weekday indicators, no precipitation"))
  desc <- list()
  for (v in names(versions)) {
    if (!want(v)) next
    dv <- d[versions[[v]]$rows]
    m <- fit_fwl(dv, "start_minutes_local", c("forward_jump", "back_jump"), versions[[v]]$nuis, "fe")
    id <- sprintf("clock/start_minutes/%s", v)
    store(m, id, "clock", "start_minutes", versions[[v]]$label, "level", mean(dv$start_minutes_local),
          note = if (is.null(versions[[v]]$note)) "" else versions[[v]]$note)
    emit(report(m, c(forward_jump = 1), id, "jump_forward", "level"))
    emit(report(m, c(back_jump = 1), id, "jump_back", "level"))
    emit(report(m, c(forward_jump = 1, back_jump = -1) / 120, id, "share_of_clock_shift_followed", "level"))
    desc[[v]] <- data.table(table = "clock", bin = v, quantity = c("time_zones", "switches"),
                            value = c(uniqueN(dv$gps_iana_zone), uniqueN(dv[, paste(gps_iana_zone, change)])))
  }
  save_part(part_tag("clock"))
  fwrite(rbindlist(desc), file.path(out_dir, "aggregate", paste0("descriptives_", part_tag("clock"), ".csv")))
}

# ================================================================= selection: heart-rate recording and Lee-type bounds

trimmed_mean <- function(v, share, side) {
  v <- sort(v)
  k <- floor(share * length(v))
  if (k == 0) return(mean(v))
  if (side == "top") mean(v[seq_len(length(v) - k)]) else mean(v[(k + 1):length(v)])
}

part_selection <- function() {
  r <- read_input("recorded_runs")
  r <- r[finite_rows(r, c("day_max_c", "a3_precip_mm"))]
  bins <- add_bins(r)
  tm <- ladder_terms(r, 4)
  m <- fit_fwl(r, "has_hr_record", bins, tm$nuisance, "runner_id")
  store(m, "selection/hr_recorded/c4", "selection", "hr_recorded", "column 4", "x100", 100 * mean(r$has_hr_record))
  emit(report(m, setNames(1, TOP), "selection/hr_recorded/c4", "bin_30plus", "x100"))
  # Lee-type bounds: trimming shares from the main same-day participation estimate.
  daily <- rbindlist(lapply(list.files(out_dir, "^estimates_daily.*\\.csv$", full.names = TRUE), fread), fill = TRUE)
  part <- daily[model_id == "daily/same_day_run/c4" & quantity == "bin_30plus"]
  if (!nrow(part)) stop("Run the daily part first")
  days <- read_input("runner_days")[is.finite(day_max_c), .(day_max_c, run)]
  q_ref <- mean(days[bin_index(day_max_c) == which(BIN_KEYS == BIN_REF) - 1L, run])
  shares <- c(point_estimate = max(0, -part$estimate) / q_ref, lower_95_limit = max(0, -part$ci_low) / q_ref)
  s0 <- read_input("sessions")
  bins_s <- add_bins(s0)
  set.seed(20261130)
  out <- list()
  for (oid in c("start_minutes", "gap", "speed")) {
    y <- c(start_minutes = "start_minutes_local", gap = "gap_c", speed = "gps_speed_median_m_s")[[oid]]
    s <- s0[finite_rows(s0, c("a3_precip_mm", y))]
    tm <- ladder_terms(s, 4)
    m <- fit_fwl(s, y, bins_s, tm$nuisance, "runner_id")
    # Partial residual: residual of the full model plus the fitted bin effects (as in the paper's bounds).
    e <- residual_full(s, y, bins_s, tm$nuisance, "runner_id")
    pr <- e + drop(as.matrix(s[, ..bins_s]) %*% m$beta)
    idx <- bin_index(s$day_max_c)
    w50 <- idx == which(BIN_KEYS == BIN_REF) - 1L
    w95 <- idx == 7L
    code <- as.integer(factor(s$runner_id))
    G <- max(code)
    by50 <- split(pr[w50], factor(code[w50], levels = 1:G))
    by95 <- split(pr[w95], factor(code[w95], levels = 1:G))
    for (nm in names(shares)) {
      sh <- shares[[nm]]
      lower <- mean(pr[w95]) - trimmed_mean(pr[w50], sh, "bottom")
      upper <- mean(pr[w95]) - trimmed_mean(pr[w50], sh, "top")
      lo <- hi <- numeric(199)
      for (b in 1:199) {
        draw <- sample.int(G, G, replace = TRUE)
        a50 <- unlist(by50[draw], use.names = FALSE)
        a95 <- unlist(by95[draw], use.names = FALSE)
        lo[b] <- mean(a95) - trimmed_mean(a50, sh, "bottom")
        hi[b] <- mean(a95) - trimmed_mean(a50, sh, "top")
      }
      out[[paste(oid, nm)]] <- data.table(outcome_id = oid, trimming_basis = nm, trimming_share = sh, q_reference = q_ref,
                                          lower_bound = lower, upper_bound = upper,
                                          lower_bound_2_5_percentile = quantile(lo, 0.025, names = FALSE),
                                          upper_bound_97_5_percentile = quantile(hi, 0.975, names = FALSE),
                                          bootstrap_replicates = 199L)
    }
  }
  fwrite(rbindlist(out), file.path(out_dir, "lee_bounds.csv"))
  # Start-time shares by bin (selection bound on the shares in the text).
  s <- s0[is.finite(a3_precip_mm)]
  idx <- bin_index(s$day_max_c)
  desc <- rbindlist(lapply(seq_along(BIN_KEYS), function(j) {
    sel <- idx == j - 1L
    data.table(table = "sessions", bin = BIN_KEYS[j], quantity = c("share_start_before_09", "share_start_after_19",
                                                                   "share_of_sessions", "mean_daily_maximum"),
               value = c(100 * mean(s$start_before_09[sel]), 100 * mean(s$start_after_19[sel]), mean(sel), mean(s$day_max_c[sel])))
  }))
  fwrite(desc, file.path(out_dir, "aggregate", "descriptives_sessions.csv"))
  save_part("selection")
}

residual_full <- function(dt, y, temp, nuisance, fe) {
  W <- within(as.matrix(cbind(dt[[y]], dt[, c(temp, nuisance), with = FALSE])), dt[[fe]])
  keep <- c(TRUE, sqrt(colSums(W[, -1, drop = FALSE]^2)) > 1e-9)
  W <- W[, keep, drop = FALSE]
  q <- qr(W[, -1, drop = FALSE], tol = 1e-9)
  qr.resid(q, W[, 1])
}

# ================================================================= dispatch

args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args)) args[1] else stop("Usage: Rscript record_level/R/01_models.R sessions|daily|windows|lags|weekly|clock|selection [specs]")
switch(part,
       sessions = part_sessions(),
       daily = if (length(args) > 1) part_daily(strsplit(args[2], ",")[[1]]) else part_daily(),
       windows = part_windows(),
       lags = if (length(args) > 1) part_lags(strsplit(args[2], ",")[[1]]) else part_lags(),
       weekly = part_weekly(),
       clock = part_clock(),
       selection = part_selection(),
       stop("Unknown part: ", part))
