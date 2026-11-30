# Step 3. Figures 1 to 3 and A1 to A3 (PDF and PNG), drawn with ggplot2 and patchwork.
# Figure 1 uses the aggregate series in data/published/figures/ and the distribution of runs and runner-days across the
# 5 degree C bins (data/aggregate/descriptives.csv). The other figures plot the contrasts of step 1: the coefficients on
# the bins of the main specification, the distributed-lag profile, the workout types and the restricted cubic spline.
# Set FITREC_HEAT_FONT to change the font (default Arial; on Linux fontconfig substitutes a metric-compatible font).
local({
  suppressPackageStartupMessages({
    library(ggplot2)
    library(patchwork)
  })
  out <- file.path(public_out, "figures")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  est <- ESTIMATES
  agg <- file.path(repo, "data", "aggregate")
  sb <- read_csv(file.path(agg, "spline_bins.csv"))
  desc <- read_csv(file.path(agg, "descriptives.csv"))
  FONT <- Sys.getenv("FITREC_HEAT_FONT", "Arial")
  INK <- "#191919"
  MUTED <- "#666666"
  GRID <- "#e6e6e6"
  BLUE <- "#257de0"
  ORANGE <- "#f47230"
  AQUA <- "#00b894"
  KEYS <- c("lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus")
  TICKS <- c("<0", "0\u20135", "5\u201310", "10\u201315", "15\u201320", "20\u201325", "25\u201330", "\u226530")
  DEG <- "\u00b0C"

  theme_heat <- function() {
    theme_minimal(base_size = 8.5, base_family = FONT) +
      theme(text = element_text(colour = INK), axis.text = element_text(colour = MUTED, size = 7.2),
            axis.title = element_text(colour = INK, size = 7.8), plot.title.position = "plot",
            plot.title = element_text(face = "bold", size = 8.6, margin = margin(b = 6)),
            panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
            axis.ticks = element_line(colour = "#bdbdbd", linewidth = 0.3), axis.ticks.length = unit(2, "pt"),
            legend.title = element_blank(), legend.text = element_text(size = 7.2, colour = INK),
            legend.key.height = unit(9, "pt"), legend.key.width = unit(14, "pt"), legend.background = element_blank(),
            legend.margin = margin(0, 0, 0, 0), plot.margin = margin(4, 8, 4, 4),
            strip.text = element_text(face = "bold", size = 8.2, hjust = 0, colour = INK))
  }
  zero <- function() geom_hline(yintercept = 0, colour = "#9a9a9a", linewidth = 0.35)
  save_fig <- function(plot, name, width, height) {
    pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggsave(file.path(out, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
    ggsave(file.path(out, paste0(name, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
  }
  pick <- function(ids) {
    x <- est[match(ids, est$id)]
    if (anyNA(x$id)) stop("Missing contrasts: ", paste(ids[is.na(x$id)], collapse = ", "))
    x
  }
  bins <- function(prefix, label = prefix) {
    # Coefficients on the bins with the reference bin (15 to 20 C) at zero; x is the position of the bin.
    d <- data.table(series = label, bin = KEYS, x = seq_along(KEYS), est = 0, lo = 0, hi = 0, ref = KEYS == "15_20")
    g <- pick(paste0(prefix, "|bin_", KEYS[!d$ref]))
    d[ref == FALSE, `:=`(est = g$display_estimate, lo = g$ci_low, hi = g$ci_high)]
    d
  }
  bin_points <- function(d, colours, dodge = 0) {
    # Points with 95% intervals by bin; open marker at the reference bin; thin line joining the points of a series.
    lv <- unique(d$series)
    off <- if (length(lv) > 1) setNames(seq(-dodge, dodge, length.out = length(lv)), lv) else setNames(0, lv)
    d[, xo := x + off[series]]
    d[, series := factor(series, levels = lv)]
    list(geom_line(data = d, aes(xo, est, colour = series), linewidth = 0.35, alpha = 0.55, show.legend = FALSE),
         geom_linerange(data = d[ref == FALSE], aes(xo, ymin = lo, ymax = hi, colour = series), linewidth = 0.55,
                        show.legend = FALSE),
         geom_point(data = d[ref == FALSE], aes(xo, est, fill = series), shape = 21, colour = "white", size = 2.1, stroke = 0.35),
         geom_point(data = d[ref == TRUE], aes(xo, est, colour = series), shape = 21, fill = "white", size = 1.9, stroke = 0.7,
                    show.legend = FALSE),
         scale_colour_manual(values = setNames(colours, lv), aesthetics = c("colour", "fill")),
         scale_x_continuous(breaks = seq_along(KEYS), labels = TICKS, expand = expansion(add = 0.45)))
  }
  inside <- function(x = 0.02, y = 0.98, just = c(0, 1)) theme(legend.position = c(x, y), legend.justification = just)
  slanted <- function() theme(axis.text.x = element_text(angle = 40, hjust = 1, vjust = 1))
  pct_lab <- function(x) sub("^-", "\u2212", formatC(x, format = "f", digits = 1))

  # ---------------------------------------------------------------- Figure 1: unadjusted patterns
  fig <- file.path(repo, "data", "published", "figures")
  hourly <- read_csv(file.path(fig, "figure1_hourly.csv"))
  temp <- read_csv(file.path(fig, "figure1_session_temperature.csv"))
  runs <- read_csv(file.path(fig, "figure1_daily_runs.csv"))
  band_levels <- c("gt30", "25to30", "20to25", "10to20", "le10")
  band_labels <- c(paste("over 30", DEG), paste0("25\u201330 ", DEG), paste0("20\u201325 ", DEG), paste0("10\u201320 ", DEG),
                   paste("10", DEG, "or less"))
  band_cols <- c("#a50026", "#e8603c", "#f2a93b", "#6ea6d8", "#2c5f9e")
  hourly[, band := factor(band, levels = band_levels, labels = band_labels)]
  share <- rbind(desc[table == "sessions" & quantity == "share_of_sessions", .(bin, value = 100 * value, what = "Runs")],
                 desc[table == "runner_days" & quantity == "share_of_runner_days", .(bin, value = 100 * value, what = "Runner-days")])
  share[, x := match(bin, KEYS)]
  share[, what := factor(what, levels = c("Runs", "Runner-days"))]
  p1a <- ggplot(share, aes(x, value, fill = what)) +
    annotate("rect", xmin = 4.55, xmax = 5.45, ymin = -Inf, ymax = Inf, fill = "#f2f2f2") +
    geom_col(position = position_dodge(width = 0.78), width = 0.7, colour = "white", linewidth = 0.25) +
    scale_fill_manual(values = c(Runs = BLUE, `Runner-days` = ORANGE)) +
    scale_x_continuous(breaks = seq(1.5, 7.5, 1), labels = seq(0, 30, 5), expand = expansion(add = 0.5)) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
    labs(title = "a  Distribution across the 5 \u00b0C bins", x = paste0("Daily maximum (", DEG, ")"), y = "Share (%)") +
    theme_heat() + inside(0.02, 0.98) + theme(axis.ticks.x = element_line(colour = "#9a9a9a", linewidth = 0.3))
  p1b <- ggplot(hourly, aes(hour, temperature, colour = band)) +
    geom_line(linewidth = 0.6, lineend = "round") +
    scale_colour_manual(values = setNames(band_cols, band_labels)) +
    scale_x_continuous(breaks = c(0, 6, 12, 18), labels = c("00:00", "06:00", "12:00", "18:00"), expand = expansion(add = 0.5)) +
    labs(title = "b  Temperature through the day", x = "Local hour", y = paste0("Mean air temperature (", DEG, ")")) +
    theme_heat() + theme(legend.position = "none")
  ends <- hourly[hour == 23]
  p1b <- p1b + geom_text(data = ends, aes(x = 23.4, y = temperature, label = band), hjust = 0, size = 2.3, colour = INK,
                         family = FONT) +
    coord_cartesian(xlim = c(0, 23), clip = "off") + theme(plot.margin = margin(4, 40, 4, 4))
  p1c <- ggplot(hourly, aes(hour, 100 * share, colour = band)) +
    geom_line(linewidth = 0.6, lineend = "round") +
    scale_colour_manual(values = setNames(band_cols, band_labels)) +
    scale_x_continuous(breaks = c(0, 6, 12, 18), labels = c("00:00", "06:00", "12:00", "18:00"), expand = expansion(add = 0.5)) +
    labs(title = "c  Local start time", x = "Local hour", y = "Runs starting in the hour (%)") +
    theme_heat() + theme(legend.position = "none")
  hot <- temp[which.max(mean_daily_max_c)]
  p1d <- ggplot(temp, aes(mean_daily_max_c, mean_session_temp_c)) +
    geom_ribbon(aes(ymin = mean_session_temp_c, ymax = mean_daily_max_c), fill = ORANGE, alpha = 0.14) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = MUTED, linewidth = 0.4) +
    geom_line(colour = BLUE, linewidth = 0.45, alpha = 0.6) +
    geom_point(shape = 21, fill = BLUE, colour = "white", size = 2, stroke = 0.35) +
    annotate("text", x = 31.5, y = 36.5, label = "1:1 line", hjust = 1, size = 2.3, colour = MUTED, family = FONT) +
    annotate("segment", x = hot$mean_daily_max_c + 1.2, xend = hot$mean_daily_max_c + 1.2, y = hot$mean_session_temp_c,
             yend = hot$mean_daily_max_c, colour = ORANGE, linewidth = 0.45,
             arrow = arrow(length = unit(2.5, "pt"), ends = "both", type = "closed")) +
    annotate("text", x = hot$mean_daily_max_c + 1.8, y = (hot$mean_session_temp_c + hot$mean_daily_max_c) / 2,
             label = "gap", hjust = 0, size = 2.4, colour = INK, family = FONT) +
    scale_x_continuous(breaks = seq(-5, 35, 10)) +
    coord_cartesian(clip = "off") +
    labs(title = "d  Temperature during the run", x = paste0("Daily maximum (", DEG, ")"),
         y = paste0("Mean temperature during runs (", DEG, ")")) +
    theme_heat() + theme(plot.margin = margin(4, 22, 4, 4))
  runs[, day := factor(ifelse(as.logical(weekend), "Weekends", "Weekdays"), levels = c("Weekdays", "Weekends"))]
  runs[, x := bin_low_c + 1]
  p1e <- ggplot(runs, aes(x, 100 * run_share, colour = day)) +
    geom_line(linewidth = 0.55) +
    geom_point(aes(fill = day), shape = 21, colour = "white", size = 1.9, stroke = 0.35) +
    scale_colour_manual(values = c(Weekdays = BLUE, Weekends = ORANGE), aesthetics = c("colour", "fill")) +
    scale_x_continuous(breaks = seq(-5, 35, 10)) +
    labs(title = "e  Days with a recorded run", x = paste0("Daily maximum (", DEG, ")"), y = "Runner-days with a run (%)") +
    theme_heat() + inside(0.02, 0.98)
  f1 <- (p1a | p1b | p1c) / (p1d | p1e) + plot_layout(heights = c(1, 1.05))
  save_fig(f1, "figure_1_descriptive", 7.4, 5.4)

  # ---------------------------------------------------------------- Figure 2: timing of runs and the gap, by bin
  d <- rbind(bins("session/gap/c4", "All runs"), bins("session/gap_fixed_hour/c4", "At a fixed start hour"),
             bins("session/gap_timing/c4", "Due to the start hour"))
  p2a <- ggplot() + zero() + bin_points(d, c(BLUE, ORANGE, AQUA), dodge = 0.2) +
    labs(title = "a  Gap below the daily maximum", x = paste0("Daily maximum (", DEG, ")"),
         y = paste0("Change from 15\u201320 ", DEG, " (", DEG, ")")) + theme_heat() + inside() + slanted()
  d <- bins("session/start_minutes/c4", "Start time")
  p2b <- ggplot() + zero() + bin_points(d, BLUE) +
    labs(title = "b  Local start time", x = paste0("Daily maximum (", DEG, ")"), y = "Change from 15\u201320 \u00b0C (minutes)") +
    theme_heat() + theme(legend.position = "none") + slanted()
  d <- rbind(bins("session/start_before_09/c4", "Before 09:00"), bins("session/start_after_19/c4", "At or after 19:00"))
  p2c <- ggplot() + zero() + bin_points(d, c(BLUE, ORANGE), dodge = 0.12) +
    labs(title = "c  Early and late starts", x = paste0("Daily maximum (", DEG, ")"), y = "Change from 15\u201320 \u00b0C (pp)") +
    theme_heat() + inside() + slanted()
  save_fig(p2a | p2b | p2c, "figure_2_timing", 7.4, 2.9)

  # ---------------------------------------------------------------- Figures 3 and A3: runs around a hot day, other workouts
  acts <- c(any_sport = "Any workout", outdoor_running = "Outdoor run, any record", treadmill_running = "Treadmill run",
            outdoor_cycling = "Outdoor ride", cycling_recreation = "  logged as recreation",
            cycling_transport = "  logged as transport", indoor_cycling = "Indoor cycling", walking_hiking = "Walking or hiking",
            swimming = "Swimming", indoor_training = "Indoor training", indoor_all = "Any indoor session")
  participation <- function(single, cumulative, activities, titles, xlab_b) {
    s <- pick(single)[, .(day = -3:7, est = display_estimate, lo = ci_low, hi = ci_high, what = "Single day")]
    cu <- pick(cumulative)[, .(day = 0:7, est = display_estimate, lo = ci_low, hi = ci_high, what = "Cumulative from the hot day")]
    lv <- c("Single day", "Cumulative from the hot day")
    s[, what := factor(what, levels = lv)]
    cu[, what := factor(what, levels = lv)]
    pa <- ggplot() +
      annotate("rect", xmin = -3.5, xmax = -0.5, ymin = -Inf, ymax = Inf, fill = "#f4f4f4") +
      annotate("text", x = -2, y = Inf, label = "days before", vjust = 1.6, size = 2.3, colour = MUTED, family = FONT) +
      zero() +
      geom_ribbon(data = cu, aes(day, ymin = lo, ymax = hi), fill = ORANGE, alpha = 0.15, show.legend = FALSE) +
      geom_line(data = cu, aes(day, est, colour = what, linetype = what), linewidth = 0.6) +
      geom_linerange(data = s, aes(day, ymin = lo, ymax = hi, colour = what), linewidth = 0.55, show.legend = FALSE) +
      geom_point(data = s, aes(day, est, fill = what, colour = what, shape = what), size = 2.1, stroke = 0.35) +
      scale_colour_manual(values = setNames(c(BLUE, ORANGE), lv), drop = FALSE) +
      scale_fill_manual(values = setNames(c(BLUE, ORANGE), lv), drop = FALSE) +
      scale_shape_manual(values = setNames(c(21, NA), lv), drop = FALSE) +
      scale_linetype_manual(values = setNames(c("blank", "22"), lv), drop = FALSE) +
      scale_x_continuous(breaks = -3:7, expand = expansion(add = 0.3)) +
      labs(title = titles[1], x = "Days from the hot day", y = "Change in daily probability (pp)") +
      theme_heat() + theme(legend.position = "bottom", legend.justification = "left", legend.box.margin = margin(-4, 0, 0, 0))
    a <- pick(activities)
    a[, y := rev(seq_along(acts))]
    a[, txt := pct_lab(display_estimate)]
    span <- diff(range(c(a$ci_low, a$ci_high, 0)))
    pb <- ggplot(a, aes(y = y)) +
      geom_hline(yintercept = c(4.5, 8.5, 10.5), colour = GRID, linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = "#9a9a9a", linewidth = 0.35) +
      geom_linerange(aes(xmin = ci_low, xmax = ci_high), colour = BLUE, linewidth = 0.55) +
      geom_point(aes(x = display_estimate), shape = 21, fill = BLUE, colour = "white", size = 2.1, stroke = 0.35) +
      geom_text(aes(x = ci_high + 0.03 * span, label = txt), hjust = 0, size = 2.3, colour = MUTED, family = FONT) +
      scale_x_continuous(expand = expansion(mult = c(0.04, 0.12))) +
      scale_y_continuous(breaks = rev(seq_along(acts)), labels = unname(acts), expand = expansion(add = 0.6)) +
      labs(title = titles[2], x = xlab_b, y = NULL) +
      theme_heat() + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.3),
                          axis.text.y = element_text(colour = INK, size = 7.2, hjust = 0), axis.ticks.y = element_blank())
    (pa | pb) + plot_layout(widths = c(1, 1.1))
  }
  f3 <- participation(single = paste0("lags/run/c4|", c(paste0("day_", -3:-1), "day_0", paste0("day_", 1:7))),
                      cumulative = paste0("lags/run/c4|", c("day_0", paste0("cumulative_days_0_to_", 1:7))),
                      activities = paste0("sports/", names(acts), "/c4|bin_30plus"),
                      titles = c("a  Runs around a day of 30 \u00b0C or more", "b  Workouts logged on a day of 30 \u00b0C or more"),
                      xlab_b = "Change from a day of 15\u201320 \u00b0C (pp)")
  save_fig(f3, "figure_3_participation_activities", 7.4, 3.2)
  fa3 <- participation(single = paste0("spline/lags/run|spline_P95_day_", -3:7),
                       cumulative = paste0("spline/lags/run|spline_P95_cumulative_0_to_", 0:7),
                       activities = paste0("spline/sports/", names(acts), "|spline_P95"),
                       titles = c("a  Runs around a day at P95 (spline)", "b  Workouts logged at P95 (spline)"),
                       xlab_b = "Change at P95 relative to P50 (pp)")
  save_fig(fa3, "figure_A3_participation_spline", 7.4, 3.2)

  # ---------------------------------------------------------------- Figure A1: bins against the restricted cubic spline
  panels <- data.table(model = c("session/start_minutes", "session/start_before_09", "session/start_after_19", "session/gap",
                                 "session/speed", "session/log_distance", "daily/same_day_run", "sports/outdoor_cycling",
                                 "sports/outdoor_running"),
                       title = c("Start time (minutes)", "Start before 09:00 (pp)", "Start at or after 19:00 (pp)",
                                 paste0("Gap below the maximum (", DEG, ")"), "Median speed (m/s)", "Distance (%)",
                                 "Run with heart-rate data (pp)", "Outdoor ride (pp)", "Outdoor run, any record (pp)"))
  panels[, title := paste0(letters[seq_len(.N)], "  ", title)]
  pts <- rbindlist(lapply(seq_len(nrow(panels)), function(k) {
    b <- bins(paste0(panels$model[k], "/c4"), panels$title[k])
    b[, t := sb[model_id == paste0("spline/", panels$model[k])][match(KEYS, bin), mean_temperature]]
  }))
  cur <- rbindlist(lapply(seq_len(nrow(panels)), function(k) {
    d <- est[model_id == paste0("spline/", panels$model[k]) & type == "linear" & startsWith(quantity, "curve_ref_")]
    d[, .(series = panels$title[k], t = as.numeric(sub("curve_ref_", "", quantity)), est = display_estimate, lo = ci_low, hi = ci_high)]
  }))
  pts[, series := factor(series, levels = panels$title)]
  cur[, series := factor(series, levels = panels$title)]
  lv <- c("5 \u00b0C bins (main specification)", "Restricted cubic spline")
  fa1 <- ggplot() + zero() +
    geom_ribbon(data = cur, aes(t, ymin = lo, ymax = hi), fill = ORANGE, alpha = 0.15) +
    geom_line(data = cur, aes(t, est, colour = lv[2]), linewidth = 0.6) +
    geom_linerange(data = pts[ref == FALSE], aes(t, ymin = lo, ymax = hi, colour = lv[1]), linewidth = 0.55, show.legend = FALSE) +
    geom_point(data = pts[ref == FALSE], aes(t, est, fill = lv[1]), shape = 21, colour = "white", size = 2, stroke = 0.35) +
    geom_point(data = pts[ref == TRUE], aes(t, est), shape = 21, colour = BLUE, fill = "white", size = 1.8, stroke = 0.7) +
    facet_wrap(~series, ncol = 3, scales = "free_y") +
    scale_colour_manual(values = setNames(c(BLUE, ORANGE), lv), breaks = lv[2]) +
    scale_fill_manual(values = setNames(BLUE, lv[1])) +
    guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2)) +
    scale_x_continuous(breaks = seq(-5, 35, 10), limits = c(-6, 36)) +
    labs(x = paste0("Daily maximum (", DEG, ")"), y = NULL) +
    theme_heat() + theme(legend.position = "top", legend.justification = "left", panel.spacing = unit(10, "pt"),
                        panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3))
  save_fig(fa1, "figure_A1_bins_spline", 7.4, 6.4)

  # ---------------------------------------------------------------- Figure A2: spline relative to the median
  curve <- function(prefix, label) {
    d <- est[startsWith(id, paste0(prefix, "|curve_p50_"))]
    d[, .(series = label, t = as.numeric(sub("curve_p50_", "", quantity)), est = display_estimate, lo = ci_low, hi = ci_high)]
  }
  marks <- function(top) {
    list(geom_vline(xintercept = c(P50, P90, P95), linetype = "13", colour = "#9a9a9a", linewidth = 0.35),
         annotate("text", x = c(P50, P90, P95), y = top, label = c("P50", "P90", "P95"), size = 2.2, colour = MUTED,
                  family = FONT, vjust = -0.4, hjust = c(0.5, 1.1, -0.1)))
  }
  bands <- function(d, colours) {
    lv <- unique(d$series)
    d[, series := factor(series, levels = lv)]
    list(geom_ribbon(data = d, aes(t, ymin = lo, ymax = hi, fill = series), alpha = 0.14),
         geom_line(data = d, aes(t, est, colour = series, linetype = series), linewidth = 0.6),
         scale_colour_manual(values = setNames(colours, lv), aesthetics = c("colour", "fill")),
         scale_linetype_manual(values = setNames(c("solid", "22", "42")[seq_along(lv)], lv)))
  }
  d <- rbind(curve("spline/session/gap", "All runs"), curve("spline/session/gap_fixed_hour", "At a fixed start hour"),
             curve("spline/session/gap_timing", "Due to the start hour"))
  pa2a <- ggplot() + zero() + bands(d, c(BLUE, ORANGE, AQUA)) + marks(max(d$hi)) +
    coord_cartesian(clip = "off") + labs(title = "a  Gap below the daily maximum", x = paste0("Daily maximum (", DEG, ")"),
                                         y = paste0("Change from P50 (", DEG, ")")) + theme_heat() + inside()
  d <- curve("spline/session/start_minutes", "Start time")
  pa2b <- ggplot() + zero() + bands(d, BLUE) + marks(max(d$hi)) + coord_cartesian(clip = "off") +
    labs(title = "b  Local start time", x = paste0("Daily maximum (", DEG, ")"), y = "Change from P50 (minutes)") +
    theme_heat() + theme(legend.position = "none")
  d <- rbind(curve("spline/session/start_before_09", "Before 09:00"), curve("spline/session/start_after_19", "At or after 19:00"))
  pa2c <- ggplot() + zero() + bands(d, c(BLUE, ORANGE)) + marks(max(d$hi)) + coord_cartesian(clip = "off") +
    labs(title = "c  Early and late starts", x = paste0("Daily maximum (", DEG, ")"), y = "Change from P50 (pp)") +
    theme_heat() + inside()
  save_fig((pa2a | pa2b | pa2c) & theme(plot.margin = margin(12, 8, 4, 4)), "figure_A2_timing_spline", 7.4, 2.85)
  message("  figures 1-3 and A1-A3 written (PDF and PNG)")
})
