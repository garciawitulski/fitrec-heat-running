# Step 3. Figures 1 to 3 and S1 to S4 (PDF and PNG), drawn with ggplot2 and patchwork.
# Figure 1 uses the aggregate series in data/published/figures/ and the distribution of runs and runner-days across the
# 5 degree C bins (data/aggregate/descriptives.csv). Figures 2, 3 and S2 to S4 plot the contrasts of step 1: the coefficients
# on the bins of the main specification, the distributed-lag profile, the workout types, the restricted cubic spline and the
# jumps in start time after the clock changes. Figure S1, the map of where the runs were recorded, is built from the GPS
# positions of the individual runs and is copied as published (data/published/figures/figure_S1_map.pdf and .png).
# Colours: three categorical slots (deep blue, burnt orange, teal) that keep every pair apart under the three common
# colour-vision deficiencies (smallest simulated difference 11.5 Delta E, OKLab x 100) and a five-step heat scale for the
# bands of the daily maximum (cool blue, neutral grey, three warm steps), checked the same way for neighbouring steps.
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
  INK2 <- "#3a3a3a"
  MUTED <- "#666666"
  GRID <- "#e7e7e7"
  AXIS <- "#bdbdbd"
  SHADE <- "#f2f2f2"
  BLUE <- "#24589e"
  ORANGE <- "#e0662f"
  TEAL <- "#169b85"
  HEAT <- c("#9e1f33", "#dd5a2b", "#f0a04b", "#8d99a6", "#2f5f98")   # over 30, 25-30, 20-25, 10-20, 10 or less
  KEYS <- c("lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus")
  DEG <- "\u00b0C"
  MINUS <- "\u2212"

  # Axis labels with a typographic minus sign.
  num <- function(x) {
    s <- format(x, trim = TRUE, drop0trailing = TRUE, scientific = FALSE)
    s[is.na(x)] <- ""
    sub("^-", MINUS, s)
  }
  fmt <- function(x, d = 2) sub("^-", MINUS, formatC(x, format = "f", digits = d))
  title <- function(letter, text) bquote(bold(.(letter)) ~~ .(text))

  theme_pub <- function() {
    theme_minimal(base_size = 8, base_family = FONT) +
      theme(text = element_text(colour = INK),
            plot.title = element_text(size = 8.3, colour = INK, margin = margin(b = 7), hjust = 0),
            plot.title.position = "plot",
            axis.text = element_text(colour = MUTED, size = 6.9),
            axis.title = element_text(colour = INK2, size = 7.4),
            axis.title.x = element_text(margin = margin(t = 4)), axis.title.y = element_text(margin = margin(r = 4)),
            axis.line.x = element_line(colour = AXIS, linewidth = 0.3),
            axis.ticks.x = element_line(colour = AXIS, linewidth = 0.3), axis.ticks.y = element_blank(),
            axis.ticks.length = unit(2.2, "pt"),
            panel.grid.major.x = element_blank(), panel.grid.minor = element_blank(),
            panel.grid.major.y = element_line(colour = GRID, linewidth = 0.28),
            legend.title = element_blank(), legend.text = element_text(size = 6.9, colour = INK2, margin = margin(l = 2)),
            legend.key.height = unit(8.5, "pt"), legend.key.width = unit(13, "pt"), legend.spacing.y = unit(0, "pt"),
            legend.background = element_blank(), legend.margin = margin(0, 0, 0, 0),
            plot.margin = margin(5, 9, 5, 5),
            strip.text = element_text(size = 7.6, colour = INK, hjust = 0, margin = margin(b = 4)))
  }
  zero <- function() geom_hline(yintercept = 0, colour = "#8f8f8f", linewidth = 0.32)
  inside <- function(x = 0.02, y = 0.99, just = c(0, 1)) theme(legend.position = c(x, y), legend.justification = just)
  save_fig <- function(plot, name, width, height) {
    pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggsave(file.path(out, paste0(name, ".pdf")), plot, width = width, height = height, device = pdf_device, bg = "white")
    ggsave(file.path(out, paste0(name, ".png")), plot, width = width, height = height, dpi = 400, bg = "white")
  }
  pick <- function(ids) {
    x <- est[match(ids, est$id)]
    if (anyNA(x$id)) stop("Missing contrasts: ", paste(ids[is.na(x$id)], collapse = ", "))
    x
  }
  # Mean daily maximum of the runs in each bin (the x position of the bin coefficients) and of the runner-days.
  bin_t <- sb[model_id == "spline/session/start_minutes"][match(KEYS, bin), mean_temperature]
  bins <- function(prefix, label = prefix, t = bin_t) {
    # Coefficients on the bins with the reference bin (15 to 20 C) at zero.
    d <- data.table(series = label, bin = KEYS, t = t, est = 0, lo = 0, hi = 0, ref = KEYS == "15_20")
    g <- pick(paste0(prefix, "|bin_", KEYS[!d$ref]))
    d[ref == FALSE, `:=`(est = g$display_estimate, lo = g$ci_low, hi = g$ci_high)]
    d
  }
  ref_band <- function(label = TRUE) {
    l <- list(annotate("rect", xmin = 15, xmax = 20, ymin = -Inf, ymax = Inf, fill = SHADE))
    if (label) l <- c(l, list(annotate("text", x = 17.5, y = -Inf, label = "ref.", vjust = -0.9, size = 2.15, colour = MUTED,
                                       family = FONT)))
    l
  }
  bin_points <- function(d, colours, dodge = 0) {
    # Coefficients with 95% intervals (capped) at the mean daily maximum of each bin; open marker at the reference bin.
    lv <- unique(d$series)
    off <- if (length(lv) > 1) setNames(seq(-dodge, dodge, length.out = length(lv)), lv) else setNames(0, lv)
    d[, to := t + off[series]]
    d[, series := factor(series, levels = lv)]
    list(geom_line(data = d, aes(to, est, colour = series), linewidth = 0.4, alpha = 0.5, show.legend = FALSE),
         geom_errorbar(data = d[ref == FALSE], aes(to, ymin = lo, ymax = hi, colour = series), width = 0.9, linewidth = 0.5,
                       show.legend = FALSE),
         geom_point(data = d[ref == FALSE], aes(to, est, fill = series), shape = 21, colour = "white", size = 1.75, stroke = 0.4),
         geom_point(data = d[ref == TRUE], aes(to, est, colour = series), shape = 21, fill = "white", size = 1.55, stroke = 0.65,
                    show.legend = FALSE),
         scale_colour_manual(values = setNames(colours, lv), aesthetics = c("colour", "fill")),
         scale_x_continuous(breaks = seq(0, 30, 10), minor_breaks = NULL, labels = num, expand = expansion(add = 1.2)),
         scale_y_continuous(labels = num, expand = expansion(mult = c(0.06, 0.1))))
  }

  # ---------------------------------------------------------------- Figure 1: unadjusted patterns
  fig <- file.path(repo, "data", "published", "figures")
  hourly <- read_csv(file.path(fig, "figure1_hourly.csv"))
  temp <- read_csv(file.path(fig, "figure1_session_temperature.csv"))
  runs <- read_csv(file.path(fig, "figure1_daily_runs.csv"))
  band_levels <- c("gt30", "25to30", "20to25", "10to20", "le10")
  band_labels <- c(paste("over 30", DEG), paste0("25\u201330 ", DEG), paste0("20\u201325 ", DEG), paste0("10\u201320 ", DEG),
                   paste("10", DEG, "or less"))
  heat <- setNames(HEAT, band_labels)
  hourly[, band := factor(band, levels = band_levels, labels = band_labels)]
  share <- rbind(desc[table == "sessions" & quantity == "share_of_sessions", .(bin, value = 100 * value, what = "Runs")],
                 desc[table == "runner_days" & quantity == "share_of_runner_days", .(bin, value = 100 * value, what = "Runner-days")])
  share[, x := match(bin, KEYS)]
  share[, what := factor(what, levels = c("Runs", "Runner-days"))]
  hour_axis <- scale_x_continuous(breaks = c(0, 6, 12, 18, 24), labels = c("00:00", "06:00", "12:00", "18:00", "24:00"),
                                  expand = expansion(add = 0.4))
  p1a <- ggplot(share, aes(x, value, fill = what)) +
    annotate("rect", xmin = 4.5, xmax = 5.5, ymin = -Inf, ymax = Inf, fill = SHADE) +
    annotate("text", x = 5, y = Inf, label = "ref.", vjust = 1.5, size = 2.15, colour = MUTED, family = FONT) +
    geom_col(position = position_dodge(width = 0.74), width = 0.68, colour = "white", linewidth = 0.35) +
    scale_fill_manual(values = c(Runs = BLUE, `Runner-days` = ORANGE)) +
    scale_x_continuous(breaks = seq(1.5, 7.5, 1), labels = seq(0, 30, 5), expand = expansion(add = 0.45)) +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0, 0.12))) +
    labs(title = title("a", "Runs and runner-days by bin"), x = paste0("Daily maximum (", DEG, ")"), y = "Share (%)") +
    theme_pub() + inside(0.01, 0.99) + theme(legend.key.width = unit(8, "pt"), legend.key.height = unit(8, "pt"))
  ends <- hourly[hour == max(hour)]
  p1b <- ggplot(hourly, aes(hour, temperature, colour = band)) +
    geom_line(linewidth = 0.7, lineend = "round", linejoin = "round") +
    geom_text(data = ends, aes(x = hour + 0.6, y = temperature, label = band), hjust = 0, size = 2.2, colour = INK2,
              family = FONT) +
    scale_colour_manual(values = heat) + hour_axis +
    scale_y_continuous(labels = num) +
    coord_cartesian(xlim = c(0, 23), clip = "off") +
    labs(title = title("b", "Air temperature through the day"), x = "Local hour", y = paste0("Mean temperature (", DEG, ")")) +
    theme_pub() + theme(legend.position = "none", plot.margin = margin(5, 44, 5, 5))
  p1c <- ggplot(hourly, aes(hour, 100 * share, colour = band)) +
    geom_line(linewidth = 0.7, lineend = "round", linejoin = "round") +
    scale_colour_manual(values = heat, breaks = band_labels) + hour_axis +
    scale_y_continuous(labels = num, expand = expansion(mult = c(0.02, 0.06))) +
    labs(title = title("c", "Start times, bands as in b"), x = "Local hour", y = "Runs starting in the hour (%)") +
    theme_pub() + theme(legend.position = "none")
  hot <- temp[which.max(mean_daily_max_c)]
  p1d <- ggplot(temp, aes(mean_daily_max_c, mean_session_temp_c)) +
    geom_ribbon(aes(ymin = mean_session_temp_c, ymax = mean_daily_max_c), fill = ORANGE, alpha = 0.13) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = "#8f8f8f", linewidth = 0.35) +
    geom_line(colour = BLUE, linewidth = 0.45, alpha = 0.55) +
    geom_point(shape = 21, fill = BLUE, colour = "white", size = 1.8, stroke = 0.4) +
    annotate("text", x = 30.5, y = 35.5, label = "equality", hjust = 1, size = 2.2, colour = MUTED, family = FONT) +
    annotate("segment", x = hot$mean_daily_max_c + 1.3, xend = hot$mean_daily_max_c + 1.3, y = hot$mean_session_temp_c,
             yend = hot$mean_daily_max_c, colour = INK2, linewidth = 0.35,
             arrow = arrow(length = unit(2.2, "pt"), ends = "both", type = "closed")) +
    annotate("text", x = hot$mean_daily_max_c + 2, y = (hot$mean_session_temp_c + hot$mean_daily_max_c) / 2,
             label = "gap", hjust = 0, size = 2.3, colour = INK2, family = FONT) +
    scale_x_continuous(breaks = seq(-5, 35, 10), labels = num) +
    scale_y_continuous(labels = num) +
    coord_cartesian(clip = "off") +
    labs(title = title("d", "Temperature during the run"), x = paste0("Daily maximum (", DEG, ")"),
         y = paste0("Mean temperature during runs (", DEG, ")")) +
    theme_pub() + theme(plot.margin = margin(5, 24, 5, 5))
  runs[, day := factor(ifelse(as.logical(weekend), "Weekends", "Weekdays"), levels = c("Weekdays", "Weekends"))]
  runs[, x := bin_low_c + 1]
  p1e <- ggplot(runs, aes(x, 100 * run_share, colour = day)) +
    geom_line(linewidth = 0.6, lineend = "round") +
    geom_point(aes(fill = day), shape = 21, colour = "white", size = 1.7, stroke = 0.4) +
    scale_colour_manual(values = c(Weekdays = BLUE, Weekends = ORANGE), aesthetics = c("colour", "fill")) +
    scale_x_continuous(breaks = seq(-5, 35, 10), labels = num) +
    scale_y_continuous(labels = num) +
    labs(title = title("e", "Days with a recorded run"), x = paste0("Daily maximum (", DEG, ")"), y = "Runner-days with a run (%)") +
    theme_pub() + inside(0.01, 0.99)
  f1 <- (p1a | p1b | p1c) / (p1d | p1e) + plot_layout(heights = c(1, 1.05))
  save_fig(f1, "figure_1_descriptive", 7.4, 5.4)

  # ---------------------------------------------------------------- Figure 2: timing of runs and the gap, by bin
  xlab_t <- paste0("Mean daily maximum in the bin (", DEG, ")")
  d <- rbind(bins("session/gap/c4", "All runs"), bins("session/gap_fixed_hour/c4", "At a fixed start hour"),
             bins("session/gap_timing/c4", "Due to the start hour"))
  p2a <- ggplot() + ref_band() + zero() + bin_points(d, c(BLUE, ORANGE, TEAL), dodge = 0.75) +
    labs(title = title("a", "Gap below the daily maximum"), x = xlab_t, y = paste0("Change from 15\u201320 ", DEG, " (", DEG, ")")) +
    theme_pub() + inside(0.02, 0.97)
  d <- bins("session/start_minutes/c4", "Start time")
  p2b <- ggplot() + ref_band() + zero() + bin_points(d, BLUE) +
    labs(title = title("b", "Local start time"), x = xlab_t, y = paste0("Change from 15\u201320 ", DEG, " (minutes)")) +
    theme_pub() + theme(legend.position = "none")
  d <- rbind(bins("session/start_before_09/c4", "Before 09:00"), bins("session/start_after_19/c4", "At or after 19:00"))
  p2c <- ggplot() + ref_band() + zero() + bin_points(d, c(BLUE, ORANGE), dodge = 0.55) +
    labs(title = title("c", "Early and late starts"), x = xlab_t, y = paste0("Change from 15\u201320 ", DEG, " (pp)")) +
    theme_pub() + inside(0.02, 0.97)
  save_fig(p2a | p2b | p2c, "figure_2_timing", 7.4, 2.75)

  # ---------------------------------------------------------------- Figures 3 and S3: runs around a hot day, other workouts
  acts <- c(any_sport = "Any workout", outdoor_running = "Outdoor run, any record", treadmill_running = "Treadmill run",
            outdoor_cycling = "Outdoor ride", cycling_recreation = "Logged as recreation",
            cycling_transport = "Logged as transport", indoor_cycling = "Indoor cycling", walking_hiking = "Walking or hiking",
            swimming = "Swimming", indoor_training = "Indoor training", indoor_all = "Any indoor session")
  indent <- c("cycling_recreation", "cycling_transport")
  participation <- function(single, cumulative, activities, titles, xlab_b) {
    s <- pick(single)[, .(day = -3:7, est = display_estimate, lo = ci_low, hi = ci_high, what = "Single day")]
    cu <- pick(cumulative)[, .(day = 0:7, est = display_estimate, lo = ci_low, hi = ci_high, what = "Cumulative from the hot day")]
    lv <- c("Single day", "Cumulative from the hot day")
    s[, what := factor(what, levels = lv)]
    cu[, what := factor(what, levels = lv)]
    pa <- ggplot() +
      annotate("rect", xmin = -3.5, xmax = -0.5, ymin = -Inf, ymax = Inf, fill = SHADE) +
      annotate("text", x = -2, y = -Inf, label = "days before", vjust = -0.8, size = 2.15, colour = MUTED, family = FONT) +
      zero() +
      geom_ribbon(data = cu, aes(day, ymin = lo, ymax = hi), fill = ORANGE, alpha = 0.13) +
      geom_line(data = cu, aes(day, est, colour = what), linewidth = 0.7, lineend = "round") +
      geom_errorbar(data = s, aes(day, ymin = lo, ymax = hi, colour = what), width = 0.22, linewidth = 0.5, show.legend = FALSE) +
      geom_point(data = s, aes(day, est), shape = 16, colour = "white", size = 2.75, show.legend = FALSE) +
      geom_point(data = s, aes(day, est, colour = what), shape = 16, size = 1.9) +
      scale_colour_manual(values = setNames(c(BLUE, ORANGE), lv), drop = FALSE) +
      guides(colour = guide_legend(override.aes = list(shape = c(16, NA), linetype = c("blank", "solid"),
                                                       linewidth = c(0, 0.7), size = c(1.9, NA)))) +
      scale_x_continuous(breaks = -3:7, labels = num, expand = expansion(add = 0.3)) +
      scale_y_continuous(labels = num) +
      labs(title = titles[[1]], x = "Days from the hot day", y = "Change in daily probability (pp)") +
      theme_pub() + theme(legend.position = "bottom", legend.justification = "left", legend.box.margin = margin(-2, 0, 0, -4),
                          legend.box = "horizontal")
    a <- pick(activities)
    a[, key := names(acts)]
    a[, y := rev(seq_along(acts))]
    a[, label := unname(acts)]
    a[, txt := paste0(fmt(display_estimate), "  (", fmt(ci_low), ", ", fmt(ci_high), ")")]
    xr <- range(c(a$ci_low, a$ci_high, 0))
    xt <- xr[2] + 0.06 * diff(xr)
    pb <- ggplot(a, aes(y = y)) +
      geom_hline(yintercept = c(4.5, 8.5, 10.5), colour = GRID, linewidth = 0.28) +
      geom_vline(xintercept = 0, colour = "#8f8f8f", linewidth = 0.32) +
      geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0.28, colour = BLUE, linewidth = 0.5) +
      geom_point(aes(x = display_estimate), shape = 21, fill = BLUE, colour = "white", size = 1.9, stroke = 0.4) +
      geom_text(aes(x = xt, label = txt), hjust = 0, size = 2.2, colour = MUTED, family = FONT) +
      annotate("text", x = xt, y = length(acts) + 0.95, label = "Estimate (95% CI)", hjust = 0, size = 2.2, colour = INK2,
               family = FONT, fontface = "bold") +
      scale_x_continuous(labels = num, expand = expansion(mult = c(0.04, 0.02))) +
      scale_y_continuous(breaks = rev(seq_along(acts)), labels = ifelse(names(acts) %in% indent, paste0("   ", acts), acts),
                         expand = expansion(add = c(0.6, 1.1))) +
      coord_cartesian(xlim = xr + c(-0.02, 0.02) * diff(xr), clip = "off") +
      labs(title = titles[[2]], x = xlab_b, y = NULL) +
      theme_pub() + theme(panel.grid.major.y = element_blank(), panel.grid.major.x = element_line(colour = GRID, linewidth = 0.28),
                          axis.text.y = element_text(colour = INK2, size = 7, hjust = 0), plot.margin = margin(5, 96, 5, 5))
    (pa | pb) + plot_layout(widths = c(1, 1.05))
  }
  f3 <- participation(single = paste0("lags/run/c4|", c(paste0("day_", -3:-1), "day_0", paste0("day_", 1:7))),
                      cumulative = paste0("lags/run/c4|", c("day_0", paste0("cumulative_days_0_to_", 1:7))),
                      activities = paste0("sports/", names(acts), "/c4|bin_30plus"),
                      titles = list(title("a", paste0("Runs around a day of 30 ", DEG, " or more")),
                                    title("b", paste0("Workouts logged on a day of 30 ", DEG, " or more"))),
                      xlab_b = paste0("Change from a day of 15\u201320 ", DEG, " (pp)"))
  save_fig(f3, "figure_3_participation_activities", 7.4, 3.25)
  fs3 <- participation(single = paste0("spline/lags/run|spline_P95_day_", -3:7),
                       cumulative = paste0("spline/lags/run|spline_P95_cumulative_0_to_", 0:7),
                       activities = paste0("spline/sports/", names(acts), "|spline_P95"),
                       titles = list(title("a", "Runs around a day at the 95th percentile (spline)"),
                                     title("b", "Workouts logged at the 95th percentile (spline)")),
                       xlab_b = "Change at P95 relative to P50 (pp)")
  save_fig(fs3, "figure_S3_participation_spline", 7.4, 3.25)

  # ---------------------------------------------------------------- Figure S2: bins against the restricted cubic spline
  panels <- data.table(model = c("session/start_minutes", "session/start_before_09", "session/start_after_19", "session/gap",
                                 "session/speed", "session/log_distance", "daily/same_day_run", "sports/outdoor_cycling",
                                 "sports/outdoor_running"),
                       title = c("Start time (minutes)", "Start before 09:00 (pp)", "Start at or after 19:00 (pp)",
                                 paste0("Gap below the maximum (", DEG, ")"), "Median speed (m/s)", "Distance (%)",
                                 "Run with heart-rate data (pp)", "Outdoor ride (pp)", "Outdoor run, any record (pp)"))
  panels[, title := sprintf('bold("%s")~~"%s"', letters[seq_len(.N)], title)]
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
  fs2 <- ggplot() +
    annotate("rect", xmin = 15, xmax = 20, ymin = -Inf, ymax = Inf, fill = SHADE) +
    zero() +
    geom_ribbon(data = cur, aes(t, ymin = lo, ymax = hi), fill = ORANGE, alpha = 0.13) +
    geom_line(data = cur, aes(t, est, colour = lv[2]), linewidth = 0.65, lineend = "round") +
    geom_errorbar(data = pts[ref == FALSE], aes(t, ymin = lo, ymax = hi, colour = lv[1]), width = 1.1, linewidth = 0.45,
                  show.legend = FALSE) +
    geom_point(data = pts[ref == FALSE], aes(t, est, fill = lv[1]), shape = 21, colour = "white", size = 1.75, stroke = 0.4) +
    geom_point(data = pts[ref == TRUE], aes(t, est), shape = 21, colour = BLUE, fill = "white", size = 1.55, stroke = 0.65) +
    facet_wrap(~series, ncol = 3, scales = "free_y", labeller = label_parsed) +
    scale_colour_manual(values = setNames(c(BLUE, ORANGE), lv), breaks = lv[2]) +
    scale_fill_manual(values = setNames(BLUE, lv[1])) +
    guides(fill = guide_legend(order = 1), colour = guide_legend(order = 2)) +
    scale_x_continuous(breaks = seq(-5, 35, 10), limits = c(-6, 36), labels = num) +
    scale_y_continuous(labels = num) +
    labs(x = paste0("Daily maximum (", DEG, ")"), y = NULL) +
    theme_pub() + theme(legend.position = "top", legend.justification = "left", panel.spacing.x = unit(14, "pt"),
                        panel.spacing.y = unit(10, "pt"), legend.box.margin = margin(0, 0, 2, -4))
  save_fig(fs2, "figure_S2_bins_spline", 7.4, 6.4)

  # ---------------------------------------------------------------- Figure S4: start times around the clock changes
  versions <- c(bins_precip = "Main specification", bins_noprecip = "Without precipitation",
                spline = "Spline, without precipitation")
  vcol <- setNames(c(BLUE, ORANGE, TEAL), versions)
  vshape <- setNames(c(21, 22, 24), versions)
  jumps <- rbindlist(lapply(names(versions), function(v) {
    j <- pick(paste0("clock/start_minutes/", v, "|", c("jump_forward", "jump_back")))
    j[, .(version = versions[[v]], x = c(1, 2) + (match(v, names(versions)) - 2) * 0.16, est = display_estimate,
          lo = ci_low, hi = ci_high)]
  }))
  jumps[, version := factor(version, levels = versions)]
  ref_lab <- function(x, y, label, hjust) annotate("text", x = x, y = y, label = label, hjust = hjust, vjust = -0.45, size = 2.15,
                                                   colour = MUTED, family = FONT)
  ps4a <- ggplot(jumps) +
    geom_hline(yintercept = c(-60, 60), colour = "#8f8f8f", linewidth = 0.32, linetype = "dashed") +
    zero() +
    ref_lab(0.55, 60, "Follows the sun", 0) + ref_lab(2.45, -60, "Follows the sun", 1) + ref_lab(1.5, 0, "Follows the clock", 0.5) +
    geom_errorbar(aes(x, ymin = lo, ymax = hi, colour = version), width = 0, linewidth = 0.55, show.legend = FALSE) +
    geom_point(aes(x, est, fill = version, shape = version), colour = "white", size = 2, stroke = 0.4) +
    scale_colour_manual(values = vcol, aesthetics = c("colour", "fill")) +
    scale_shape_manual(values = vshape) +
    scale_x_continuous(breaks = c(1, 2), labels = c("Clocks go forward", "Clocks go back"), limits = c(0.5, 2.5)) +
    scale_y_continuous(breaks = seq(-60, 60, 20), labels = num, limits = c(-75, 75)) +
    labs(title = title("a", "Jumps in start time after the switch"), x = NULL, y = "Change in clock start time (minutes)") +
    theme_pub() + inside(0.99, 0.8, c(1, 1))
  share <- rbindlist(lapply(names(versions), function(v) {
    s <- pick(paste0("clock/start_minutes/", v, "|share_of_clock_shift_followed"))
    s[, .(version = versions[[v]], x = match(v, names(versions)), est = display_estimate, lo = ci_low, hi = ci_high)]
  }))
  share[, version := factor(version, levels = versions)]
  ps4b <- ggplot(share) +
    geom_hline(yintercept = 1, colour = "#8f8f8f", linewidth = 0.32, linetype = "dashed") +
    zero() +
    ref_lab(0.55, 1, "Follows the sun", 0) + ref_lab(0.55, 0, "Follows the clock", 0) +
    geom_errorbar(aes(x, ymin = lo, ymax = hi, colour = version), width = 0, linewidth = 0.55, show.legend = FALSE) +
    geom_point(aes(x, est, fill = version, shape = version), colour = "white", size = 2, stroke = 0.4, show.legend = FALSE) +
    scale_colour_manual(values = vcol, aesthetics = c("colour", "fill")) +
    scale_shape_manual(values = vshape) +
    scale_x_continuous(breaks = 1:3, labels = c("Main", "Without\nprecipitation", "Spline, without\nprecipitation"),
                       limits = c(0.5, 3.5)) +
    scale_y_continuous(breaks = seq(0, 1, 0.2), labels = num, limits = c(-0.15, 1.15)) +
    labs(title = title("b", "Share of the clock change followed"), x = NULL, y = "Share of the one-hour change") +
    theme_pub()
  save_fig((ps4a | ps4b) + plot_layout(widths = c(1.45, 1)), "figure_S4_clock_changes", 7.4, 2.9)

  # ---------------------------------------------------------------- Figure S1: map (copied as published)
  for (ext in c("pdf", "png")) {
    stopifnot(file.copy(file.path(fig, paste0("figure_S1_map.", ext)), file.path(out, paste0("figure_S1_map.", ext)), overwrite = TRUE))
  }
  message("  figures 1-3 and S1-S4 written (PDF and PNG)")
})
