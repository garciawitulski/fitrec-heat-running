# Figures of the paper and of the online appendix, drawn from estimates and aggregated data (no individual records).
#
#   Rscript --vanilla code/R/02_figures.R <folder of run.do> <output | published> [names of figures]
#
# Source "output": output/estimates.csv, output/tables/table4.tex and output/figure_data, written by the Stata do-files.
# Source "published": data/published (the estimates behind the paper) and output/tables/table4.tex.
# Output: output/figures (pdf and png).
#
# Main text        figure_construction, figure_room, figure_method1, figure_avoided, figureS_distribution, figure_nonlinear,
#                  figure_timing, figure_choice
# Online appendix  figure_placebo, figure_robust, figure_bounds (the map, figureS1, is distributed as a file in data/figures)
#
# Colours: mild days and the routine blue, hot days vermillion, heat avoided green, comparators grey.
# Packages: data.table, ggplot2, patchwork, scales. The font can be changed with the environment variable HEAT_FONT.

suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(patchwork); library(scales) })
args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[1] else "."
from <- if (length(args) >= 2) args[2] else "published"
only <- args[-(1:2)]
stopifnot(from %in% c("output", "published"))
want <- function(name) !length(only) || name %in% only
base_dir <- if (from == "output") file.path(root, "output") else file.path(root, "data", "published")
fig_dir <- file.path(root, "output", "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

EST <- fread(file.path(base_dir, "estimates.csv"), encoding = "UTF-8")
setkey(EST, id)
est <- function(ids, gaps = FALSE) {         # rows of the estimates, in the order of ids
  out <- EST[J(ids)]
  if (!gaps && anyNA(out$estimate)) stop("no estimate for ", paste(out[is.na(estimate), id], collapse = ", "))
  out
}
val <- function(id) est(id)$estimate
figure_data <- function(name) fread(file.path(base_dir, "figure_data", paste0(name, ".csv")))

FONT <- Sys.getenv("HEAT_FONT", if (.Platform$OS.type == "windows") "Arial" else "Liberation Sans")
if (.Platform$OS.type == "windows") windowsFonts(Arial = windowsFont("Arial"))
DEG <- "\u00b0C"
minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)
num <- function(x) minus(format(x, trim = TRUE, drop0trailing = TRUE))
d1 <- function(x) minus(formatC(x, format = "f", digits = 1))
MILD <- "#0072B2"; HOT <- "#D55E00"; AVOID <- "#009E73"; INK <- "#1A1A1A"
MILD_TXT <- "#005A8C"; HOT_TXT <- "#A84600"; AVOID_TXT <- "#00694D"
G1 <- "#4D4D4D"; G2 <- "#8C8C8C"; G3 <- "#BDBDBD"; G4 <- "#DEDEDE"
LO <- 10; HI <- 25                           # comparison days
MILD_LAB <- sprintf("Days of %s to %s %s", LO, HI, DEG); HOT_LAB <- sprintf("Days of 30 %s or more", DEG)
pt <- function(x) x/ggplot2::.pt
S_NOTE <- pt(8); S_TICK <- pt(7)
IND <- "        "                            # room for the panel letter before the title

theme_paper <- function() theme_classic(base_size = 9, base_family = FONT) + theme(
  text = element_text(colour = INK),
  axis.line = element_line(linewidth = 0.3, colour = INK), axis.ticks = element_line(linewidth = 0.3, colour = INK),
  axis.ticks.length = unit(2.5, "pt"), axis.text = element_text(size = 7, colour = INK),
  axis.title = element_text(size = 9), axis.title.x = element_text(margin = margin(t = 4)),
  axis.title.y = element_text(margin = margin(r = 4)),
  plot.title = element_text(size = 9, hjust = 0, lineheight = 1.12, margin = margin(b = 7)), plot.title.position = "plot",
  plot.tag = element_text(size = 10, face = "bold", hjust = 0, vjust = 1), plot.tag.position = "topleft",
  plot.tag.location = "plot",
  legend.position = "none", strip.background = element_blank(), strip.text = element_text(size = 9, hjust = 0),
  plot.background = element_blank(), panel.background = element_blank(), plot.margin = margin(4, 6, 3, 3))
save_fig <- function(p, name, w = 6.3, h = 3.6) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h, device = cairo_pdf)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 400, bg = "white")
  message("  ", name)
}
note <- function(x, y, label, col = G1, hjust = 0, ...) annotate("text", x = x, y = y, label = label, hjust = hjust,
                                                                 size = S_NOTE, colour = col, family = FONT, lineheight = 0.95, ...)
hourly <- fread(file.path(root, "data", "figures", "hourly_profile.csv"))

# ---------------------------------------------------------------- construction of the routine counterfactual
# Stylised example: a run of 40 minutes that starts at 07:00 on a day with the mean hourly profile of the days of 30 C or more,
# by a runner with five earlier runs on mild days. The profile is linear within the hour.
if (want("construction")) {
  hot_prof <- hourly[band == "gt30"][order(hour)]
  prof <- approx(c(hot_prof$hour, 24)*60, c(hot_prof$temperature, hot_prof$temperature[1]), xout = 0:1440)$y
  hm <- function(h, m = 0) 60*h + m
  run_temp <- function(start) vapply(start, function(s) mean(prof[(s:(s + 40)) + 1]), numeric(1))
  ref <- data.table(start = c(hm(18), hm(18), hm(19), hm(18), hm(7)), days_before = c(41, 33, 22, 12, 5))
  obs <- hm(7)
  ref[, temp := run_temp(start)]
  grid <- seq(hm(5), hm(21, 30), 30)
  gt <- run_temp(grid)
  q <- list(max = max(hot_prof$temperature), hab = mean(ref$temp), obs = run_temp(obs), min = min(gt), smin = grid[which.min(gt)])
  xlim <- c(hm(3), hm(24)); ylim <- c(floor(q$min) - 1.2, ceiling(q$max) + 0.9)
  xax <- scale_x_continuous(limits = xlim, breaks = hm(seq(6, 22, 4)), labels = sprintf("%02d:00", seq(6, 22, 4)),
                            expand = expansion(0))
  pa <- ggplot(ref, aes(start, days_before)) +
    geom_point(shape = 21, fill = "white", colour = MILD, size = 1.7, stroke = 0.7) +
    scale_y_continuous(limits = c(0, 47), breaks = c(1, 45), expand = expansion(0)) + xax +
    labs(tag = "a", title = paste0(IND, "The routine: start times of the runner's five earlier runs on mild days"), x = NULL,
         y = "Days\nbefore") +
    theme_paper() + theme(axis.text.x = element_blank(), axis.title.y = element_text(size = 8), plot.margin = margin(4, 0, 2, 3))
  curve <- data.table(start = seq(hm(5), hm(21, 30), 5))
  curve[, temp := run_temp(start)]
  level <- function(y, x0, col, lt = "solid", lw = 0.35, x1 = xlim[2]) annotate("segment", x = x0, xend = x1, y = y, yend = y,
                                                                               colour = col, linetype = lt, linewidth = lw)
  pb <- ggplot() +
    geom_segment(data = ref, aes(x = start, xend = start, y = ylim[2], yend = temp), colour = MILD, linewidth = 0.3, alpha = 0.6) +
    level(q$max, xlim[1], G2, "13") + level(q$hab, xlim[1], MILD, "42", 0.5) + level(q$obs, obs, HOT) + level(q$min, q$smin, G2) +
    geom_line(data = curve, aes(start, temp), colour = HOT, linewidth = 0.9, lineend = "round") +
    geom_point(data = ref, aes(start, temp), shape = 21, fill = "white", colour = MILD, size = 2.6, stroke = 0.7) +
    annotate("point", x = q$smin, y = q$min, shape = 23, fill = "white", colour = INK, size = 2, stroke = 0.7) +
    annotate("point", x = obs, y = q$obs, shape = 21, fill = HOT, colour = HOT, size = 1.5, stroke = 0.3) +
    note(hm(11, 30), q$max + 0.42, "Daily maximum", G1, 0.5) +
    note(hm(14, 45), q$hab - 0.78, "Routine timing:\nmean of the five", MILD_TXT, 0.5) +
    note(hm(18) - 14, run_temp(hm(18)) - 0.62, "18:00, three runs", MILD_TXT, 1) +
    note(hm(19) + 14, run_temp(hm(19)) + 0.5, "19:00", MILD_TXT, 0) +
    note(obs - 14, q$obs + 0.92, "07:00,\none run", MILD_TXT, 1) +
    note(hm(9), q$obs + 0.48, "The run of the hot day starts at 07:00", HOT_TXT, 0) +
    note(q$smin - 6, q$min - 0.72, "Coolest start", G1, 0.5) +
    xax + scale_y_continuous(limits = ylim, breaks = seq(22, 32, 2), expand = expansion(0)) +
    labs(tag = "b", title = paste0(IND, "The hot day: temperature the same run would meet at each start time"),
         x = "Local start time", y = paste0("Temperature during the run (", DEG, ")")) +
    theme_paper() + theme(plot.margin = margin(6, 0, 3, 3))
  x0 <- c(0.7, 1.45); bw <- 0.6; xl <- x0[2] + bw + 0.35
  bars <- data.table(col = c(1, 1, 2, 2), ymin = c(q$hab, q$obs, q$obs, q$min), ymax = c(q$max, q$hab, q$hab, q$obs),
                     fill = c(G2, AVOID, AVOID, G4))
  bars[, `:=`(xmin = x0[col], xmax = x0[col] + bw)]
  deg <- function(x) paste0(d1(x), " ", DEG)
  pc <- ggplot() +
    level(q$max, 0, G2, "13", x1 = x0[1]) + level(q$hab, 0, MILD, "42", 0.5, x1 = x0[1]) + level(q$obs, 0, HOT, x1 = x0[1]) +
    level(q$min, 0, G2, x1 = x0[2]) +
    geom_rect(data = bars, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax), fill = bars$fill, colour = "white", linewidth = 0.4) +
    note(xl, (q$hab + q$max)/2, paste0("Gap at routine\ntiming  ", deg(q$max - q$hab)), INK) +
    note(xl, (q$obs + q$hab)/2, paste0("Heat avoided  ", deg(q$hab - q$obs)), AVOID_TXT) +
    note(xl, (q$min + q$obs)/2, paste0("Relief left unused  ", deg(q$obs - q$min)), INK) +
    note(x0[1], q$max + 0.42, paste0("Gap  ", deg(q$max - q$obs)), INK) +
    note(x0[2], q$min - 0.6, paste0("Relief available  ", deg(q$hab - q$min)), INK) +
    scale_x_continuous(limits = c(0, 10), expand = expansion(0)) + scale_y_continuous(limits = ylim, expand = expansion(0)) +
    labs(tag = "c", title = paste0(IND, "What is measured"), x = NULL, y = NULL) +
    theme_paper() + theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text = element_blank(),
                          plot.margin = margin(6, 2, 3, 0))
  save_fig(pa + pb + pc + plot_layout(design = "A#\nBC", heights = c(1, 3.1), widths = c(2.55, 1.3)), "figure_construction", h = 3.9)
}

# ---------------------------------------------------------------- room for retiming
if (want("room")) {
  keys <- c("gt30", "25to30", "20to25", "10to20", "le10")
  labels <- c(paste("30", DEG, "or more"), paste0(c("25\u201330 ", "20\u201325 ", "10\u201320 "), DEG), paste("10", DEG, "or less"))
  h <- copy(hourly)[, band := factor(band, levels = keys, labels = labels)]
  ends <- h[hour == max(hour)]
  rng <- h[band == labels[1], max(temperature) - min(temperature)]
  hour_axis <- scale_x_continuous(breaks = c(0, 6, 12, 18), labels = c("00:00", "06:00", "12:00", "18:00"), expand = expansion(add = 0.4))
  pa <- ggplot(h, aes(hour, temperature, colour = band, linewidth = band)) +
    geom_line(lineend = "round") +
    geom_text(data = ends, aes(x = hour + 0.7, label = band), hjust = 0, size = S_TICK, colour = INK, family = FONT) +
    scale_colour_manual(values = setNames(c(HOT, "#5E5E5E", "#858585", "#A6A6A6", "#C4C4C4"), labels)) +
    scale_linewidth_manual(values = setNames(c(0.9, 0.5, 0.5, 0.5, 0.5), labels)) +
    hour_axis + scale_y_continuous(labels = num) + coord_cartesian(xlim = c(0, 23), clip = "off") +
    labs(tag = "a", title = sprintf("%sHot days: about %.0f %s between\ndawn and mid-afternoon", IND, rng, DEG), x = "Local hour",
         y = paste0("Mean air temperature (", DEG, ")")) +
    theme_paper() + theme(plot.margin = margin(4, 50, 3, 3))
  # start hours of the average runner with runs on both types of day
  s <- figure_data("start_hours")
  key <- data.table(x = c(0.8, 12.4), y = 15.2, days = c("hot", "mild"), lab = c(paste0("\u2265 30 ", DEG), paste0(LO, "\u2013", HI, " ", DEG)))
  pb <- ggplot(s, aes(start_hour, share, colour = days)) +
    geom_line(linewidth = 0.7) + geom_point(size = 0.9) +
    geom_point(data = key, aes(x, y), size = 1.6) +
    geom_text(data = key, aes(x + 0.9, y, label = lab), hjust = 0, size = S_NOTE, colour = INK, family = FONT) +
    scale_colour_manual(values = c(mild = MILD, hot = HOT)) + hour_axis +
    scale_y_continuous(limits = c(0, 16.2), breaks = seq(0, 12, 4), expand = expansion(mult = c(0, 0))) +
    labs(tag = "b", title = paste0(IND, "Hot-day runs leave\nthe middle of the day"), x = "Local start hour",
         y = "Share of the runner's runs (%)") + theme_paper()
  m <- figure_data("temperature_met")[order(bin)]
  hot <- m[which.max(mean_max)]
  pc <- ggplot(m, aes(mean_max, mean_run)) +
    geom_ribbon(aes(ymin = mean_run, ymax = mean_max), fill = G2, alpha = 0.22) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = G2, linewidth = 0.35) +
    geom_line(colour = G1, linewidth = 0.4) +
    geom_point(shape = 21, fill = G1, colour = "white", size = 1.5, stroke = 0.35) +
    note(hot$mean_max - 12, hot$mean_max - 1, "Daily\nmaximum", G1, 1) +
    annotate("segment", x = hot$mean_max + 1.5, xend = hot$mean_max + 1.5, y = hot$mean_run, yend = hot$mean_max,
             linewidth = 0.35, colour = INK, arrow = arrow(length = unit(2.2, "pt"), ends = "both", type = "closed")) +
    note(hot$mean_max + 2.6, (hot$mean_run + hot$mean_max)/2, "Gap", INK, 0) +
    scale_x_continuous(breaks = seq(-10, 40, 10), labels = num) + scale_y_continuous(labels = num) +
    coord_cartesian(clip = "off") +
    labs(tag = "c", title = paste0(IND, "Hotter days, larger gap to\nthe daily maximum"), x = paste0("Daily maximum (", DEG, ")"),
         y = paste0("Mean temperature during runs (", DEG, ")")) +
    theme_paper() + theme(plot.margin = margin(4, 22, 3, 3))
  save_fig(pa + pb + pc + plot_layout(widths = c(1.05, 1, 1)), "figure_room", h = 2.75)
}

# ---------------------------------------------------------------- time-of-day approach: starts converted to degrees
if (want("method1")) {
  id <- "timeofday/season/"
  sh <- est(paste0(id, "runner_ym/share_hour_", 0:23, "/D30plus"))[, hour := 0:23]
  tau <- est(paste0(id, "raw/tau_hour_", 0:23, "/mean_gap_hot"), gaps = TRUE)[, hour := 0:23]   # no hot runs in some hours
  # the names of the parts of the day go in two lines, so that neighbours do not touch
  parts <- data.table(xmin = c(0, 6, 10, 14, 18, 22), xmax = c(6, 10, 14, 18, 22, 24),
                      lab = c("Night", "Morning", "Midday", "Afternoon", "Evening", ""), line = c(0, 1, 0, 1, 0, 0),
                      shade = c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE))
  xax <- scale_x_continuous(breaks = c(0, 6, 10, 14, 18, 22), labels = c("00", "06", "10", "14", "18", "22"), limits = c(0, 24),
                            expand = expansion(0))
  bands <- function(top, step) list(
    geom_rect(data = parts[shade == TRUE], aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf), fill = G4, alpha = 0.45, inherit.aes = FALSE),
    geom_text(data = parts[lab != ""], aes(x = (xmin + xmax)/2, y = top - line*step, label = lab), size = S_TICK, colour = G1,
              family = FONT, vjust = 1, inherit.aes = FALSE))
  ya <- c(floor(min(sh$ci_low)), ceiling(max(sh$ci_high)) + 1.4)
  pa <- ggplot(sh, aes(hour + 0.5, estimate)) + bands(ya[2] - 0.15, 0.95) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.3) +
    geom_linerange(aes(ymin = ci_low, ymax = ci_high), colour = G1, linewidth = 0.4) +
    geom_point(colour = INK, size = 1.1) + xax + scale_y_continuous(labels = num, limits = ya, expand = expansion(0)) +
    labs(tag = "a", title = paste0(IND, "On hot days runs leave the afternoon"), x = "Local start hour",
         y = "Change in the share of runs\n(percentage points)") + theme_paper()
  tau <- tau[observations >= 5][, few := observations < 30]
  yb <- c(0, ceiling(max(tau$estimate)) + 2.2)
  pb <- ggplot(tau, aes(hour + 0.5, estimate)) + bands(yb[2] - 0.15, 0.85) +
    geom_line(colour = HOT, linewidth = 0.6) +
    geom_point(aes(fill = few), shape = 21, colour = HOT, size = 1.3, stroke = 0.5) +
    scale_fill_manual(values = c(`FALSE` = HOT, `TRUE` = "white")) +
    note(11.3, 0.63*yb[2], "Open circles: hours\nwith fewer than 30\nruns on hot days", G1, 0) +
    xax + scale_y_continuous(labels = num, limits = yb, expand = expansion(0)) +
    labs(tag = "b", title = paste0(IND, "Early starts lie far below the daily maximum"), x = "Local start hour",
         y = paste0("Daily maximum minus run\ntemperature on hot days (", DEG, ")")) + theme_paper()
  e <- est(paste0(id, "runner_ym/", c("degrees_parts", "degrees_hours", "avoided_season"), "/D30plus"))
  labels <- c("Time-of-day approach, five parts of the day", "Time-of-day approach, clock hours", "Routine counterfactual")
  e[, `:=`(label = factor(labels, levels = rev(labels)), kind = c("one", "one", "two"))]
  pc <- ggplot(e, aes(estimate, label, colour = kind)) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.3) +
    geom_linerange(aes(xmin = ci_low, xmax = ci_high), linewidth = 0.55) + geom_point(size = 2) +
    geom_text(aes(x = ci_high + 0.03, label = formatC(estimate, format = "f", digits = 2)), hjust = 0, size = S_NOTE, family = FONT) +
    scale_colour_manual(values = c(one = G1, two = AVOID_TXT)) +
    scale_x_continuous(limits = c(0, max(e$ci_high) + 0.2), breaks = seq(0, 1.2, 0.2), labels = num, expand = expansion(0)) +
    labs(tag = "c", title = paste0(IND, "Degrees avoided on a day of 30 ", DEG, " or more, on the same runs"),
         x = paste0("Degrees avoided (", DEG, ")"), y = NULL) +
    theme_paper() + theme(axis.text.y = element_text(size = 8, colour = INK), plot.margin = margin(8, 6, 3, 3))
  # the lower panel is left out of the alignment, so that its long labels do not narrow the upper panels
  save_fig((pa | pb)/free(pc) + plot_layout(heights = c(2.3, 1)), "figure_method1", h = 4.1)
}

# ---------------------------------------------------------------- gap, heat avoided and relief by bin of the daily maximum
if (want("avoided")) {
  bins <- c(Dlt0 = -2.5, D0_5 = 2.5, D5_10 = 7.5, D25_30 = 27.5, D30plus = 32.5)
  outs <- c("gap_c", "gap_hab_season", "avoided_season", "relief_season")
  d <- CJ(outcome = outs, bin = names(bins), sorted = FALSE)
  d <- cbind(d, est(d[, paste0("central/season/runner_ym/", outcome, "/", bin)])[, .(estimate, ci_low, ci_high)])
  d[, `:=`(x = bins[bin], isref = FALSE)]
  d <- rbind(d, data.table(outcome = outs, bin = "ref", estimate = 0, ci_low = 0, ci_high = 0, x = (LO + HI)/2, isref = TRUE))
  v <- d[bin == "D30plus", setNames(estimate, outcome)]
  wide <- dcast(d, x ~ outcome, value.var = "estimate")
  yl <- c(floor(min(d$ci_low)*2)/2, ceiling(max(d$ci_high)*2)/2)
  panel <- function(z, cols, lws) ggplot() +
    geom_hline(yintercept = 0, colour = G3, linewidth = 0.3) +
    geom_line(data = z, aes(x, estimate, colour = outcome, linewidth = outcome)) +
    geom_linerange(data = z[isref == FALSE], aes(x, ymin = ci_low, ymax = ci_high, colour = outcome), linewidth = 0.45) +
    geom_point(data = z[isref == FALSE], aes(x, estimate, colour = outcome), size = 1.3) +
    annotate("segment", x = LO, xend = HI, y = 0, yend = 0, colour = INK, linewidth = 0.9) +
    geom_point(data = z[isref == TRUE], aes(x, estimate), shape = 21, fill = "white", colour = INK, size = 1.3, stroke = 0.5) +
    scale_colour_manual(values = cols) + scale_linewidth_manual(values = lws) +
    scale_x_continuous(breaks = seq(0, 30, 5), expand = expansion(0)) +
    scale_y_continuous(labels = num, expand = expansion(0)) + coord_cartesian(xlim = c(-5, 35), ylim = yl, clip = "off") + theme_paper()
  pa <- panel(d[outcome %in% outs[1:2]], c(gap_c = INK, gap_hab_season = G2), c(gap_c = 0.6, gap_hab_season = 0.6))
  pa$layers <- c(geom_ribbon(data = wide, aes(x, ymin = gap_hab_season, ymax = gap_c), fill = AVOID, alpha = 0.3), pa$layers)
  centre <- wide[, (gap_c + gap_hab_season)/2]
  pa <- pa +
    note(34, v[["gap_c"]], "Gap", INK) + note(34, v[["gap_hab_season"]], "Gap at routine\ntiming", G1) +
    note(19, v[["gap_c"]]*0.86, "Heat avoided", AVOID_TXT, 1) +
    annotate("segment", x = 19.6, xend = 30.3, y = v[["gap_c"]]*0.85,
             yend = 0.44*centre[wide$x == 27.5] + 0.56*centre[wide$x == 32.5], linewidth = 0.3, colour = AVOID_TXT) +
    labs(tag = "a", title = paste0(IND, "The wider gap on hot days: routine timing\nand heat avoided"),
         x = paste0("Daily maximum (", DEG, "), 5 ", DEG, " bins"),
         y = paste0("Difference from days of ", LO, "\u2013", HI, " ", DEG, " (", DEG, ")")) +
    theme(plot.margin = margin(4, 62, 3, 3))
  pb <- panel(d[outcome %in% outs[3:4]], c(relief_season = G2, avoided_season = AVOID), c(relief_season = 0.6, avoided_season = 0.9)) +
    note(34, v[["relief_season"]], "Relief\navailable", G1) + note(34, v[["avoided_season"]], "Heat\navoided", AVOID_TXT) +
    labs(tag = "b", title = sprintf("%sHeat avoided rises by %s %s, the relief\non offer by %s %s", IND, d1(v[["avoided_season"]]), DEG,
                                    d1(v[["relief_season"]]), DEG), x = paste0("Daily maximum (", DEG, "), 5 ", DEG, " bins"), y = NULL) +
    theme(plot.margin = margin(4, 40, 3, 6))
  save_fig(pa + pb + plot_layout(widths = c(1, 1)), "figure_avoided", h = 3.0)
}

# ---------------------------------------------------------------- distributions of the heat avoided
# d: counts by quarter of a degree (bin = lower limit), with the mean and the shares of each group
distribution <- function(d, labels, cols) {
  d <- copy(d)[, days := factor(labels[days], levels = labels)][order(days, bin)]
  d[, density := runs/sum(runs)/0.25, by = days]
  st <- d[, .(mean = mean[1], cooler = 100*share_cooler[1], warmer = 100*share_warmer[1]), by = days]
  top <- max(d$density)
  labs_x <- num(seq(-6, 8, 2)); labs_x[1] <- paste("\u2264", labs_x[1]); labs_x[8] <- paste("\u2265", labs_x[8])
  text <- function(x, y, lab, hjust) geom_text(data = st[, .(days, lab = lab)], aes(x = x, y = y, label = lab), hjust = hjust,
                                               size = S_NOTE, colour = INK, family = FONT, inherit.aes = FALSE)
  ggplot(d, aes(fill = days)) +
    geom_rect(aes(xmin = bin, xmax = bin + 0.25, ymin = 0, ymax = density), colour = NA) +
    geom_vline(xintercept = c(-1, 1), colour = G2, linewidth = 0.3, linetype = "13") +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.3) +
    text(-6, top*0.93, st[, sprintf("At least 1 %s warmer: %.0f%%", DEG, warmer)], 0) +
    text(8, top*0.93, st[, sprintf("At least 1 %s cooler: %.0f%%", DEG, cooler)], 1) +
    text(8, top*0.70, st[, sprintf("Mean %s %s", minus(sprintf("%.2f", mean)), DEG)], 1) +
    facet_wrap(~days, ncol = 1) + scale_fill_manual(values = setNames(cols, labels)) +
    scale_x_continuous(breaks = seq(-6, 8, 2), labels = labs_x, expand = expansion(add = 0.15)) +
    scale_y_continuous(limits = c(0, top*1.04), expand = expansion(0)) +
    labs(x = paste0("Heat avoided relative to routine timing (", DEG, ")"), y = "Density") +
    theme_paper() + theme(panel.spacing = unit(8, "pt"))
}
if (want("dist"))
  save_fig(distribution(figure_data("distribution"), c(mild = MILD_LAB, hot = HOT_LAB), c(MILD, HOT)), "figureS_distribution", h = 3.7)
if (want("placebo"))
  save_fig(distribution(figure_data("placebo"),
                        c(mild_own = paste0(MILD_LAB, ", on their own thermal profile"),
                          mild_placebo = sprintf("The same runs and routine starts on the profile of a day of 30 %s or more (placebo)", DEG),
                          hot_actual = HOT_LAB), c(MILD, G2, HOT)), "figure_placebo", h = 5.0)

# ---------------------------------------------------------------- non-linear cost of heat
if (want("nonlinear")) {
  segs <- c("lt10", "10_15", "15_20", "20_25", "25_30", "30plus")
  sp <- est(paste0("logit/spline_pooled/cool_T_", segs))[, `:=`(x0 = c(0, 10, 15, 20, 25, 30), x1 = c(10, 15, 20, 25, 30, 36))]
  quad <- data.table(x = c(0, 36))
  quad[, y := val("logit/quadratic_pooled/linear_at_20") + 2*val("logit/quadratic_pooled/quadratic")*(x - 20)]
  yl <- c(-0.12, 0.40)
  pa <- ggplot() +
    annotate("rect", xmin = 10, xmax = 17.5, ymin = -Inf, ymax = Inf, fill = MILD, alpha = 0.13) +
    note(13.75, yl[2] - 0.012, "Fastest\nraces", MILD_TXT, 0.5, vjust = 1) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.3) +
    geom_rect(data = sp, aes(xmin = x0, xmax = x1, ymin = ci_low, ymax = ci_high), fill = HOT, alpha = 0.2) +
    geom_segment(data = sp, aes(x = x0, xend = x1, y = estimate, yend = estimate), colour = HOT, linewidth = 0.9) +
    geom_line(data = quad, aes(x, y), colour = G1, linewidth = 0.45, linetype = "42") +
    note(5.5, -0.1, "Quadratic", G1, 0) + note(35.7, sp[6, ci_high] + 0.024, "Piecewise linear", HOT_TXT, 1) +
    scale_x_continuous(breaks = seq(0, 35, 5), limits = c(0, 36), expand = expansion(0)) +
    scale_y_continuous(labels = num, breaks = seq(-0.1, 0.4, 0.1), expand = expansion(0)) + coord_cartesian(ylim = yl) +
    labs(tag = "a", title = paste0(IND, "A cooler start is worth more the warmer it is"),
         x = paste0("Temperature the run would meet\nat a start (", DEG, ")"),
         y = paste0("Gain in log odds when the start\nis 1 ", DEG, " cooler")) + theme_paper()
  thr <- c(10:17, 17.5, 18:32); lab <- sub(".", "p", format(thr, trim = TRUE, drop0trailing = TRUE), fixed = TRUE)
  taken <- function(f) paste0("nonlinear/season_hot/raw/takeup_", f, "/ratio_of_means")
  offset <- function(f) paste0("nonlinear/season/runner_ym/offset_", f, "/D30plus")
  d <- rbind(est(taken(paste0("above_", lab)))[, `:=`(c = thr, what = "take")], est(offset(paste0("above_", lab)))[, `:=`(c = thr, what = "off")])
  d[, `:=`(est = 100*estimate, lo = 100*ci_low, hi = 100*ci_high)]
  lin <- 100*val(taken("lin")); linoff <- 100*val(offset("lin"))
  pb <- ggplot(d, aes(c, est, colour = what, fill = what)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.16, colour = NA) + geom_line(linewidth = 0.8) +
    annotate("point", x = 10, y = lin, shape = 21, fill = "white", colour = AVOID_TXT, size = 1.7, stroke = 0.6) +
    annotate("point", x = 10, y = linoff, shape = 21, fill = "white", colour = G1, size = 1.7, stroke = 0.6) +
    note(10.6, lin + 2.9, "Relief taken", AVOID_TXT, 0) + note(10.6, linoff - 3.1, "Cost of a hot day offset", G1, 0) +
    note(10.6, 2.6, "Open circles: every degree counts the same", G1, 0) +
    scale_colour_manual(values = c(take = AVOID, off = G1)) + scale_fill_manual(values = c(take = AVOID, off = G2)) +
    scale_x_continuous(breaks = seq(10, 30, 5), expand = expansion(0)) +
    scale_y_continuous(limits = c(0, 62), breaks = seq(0, 60, 20), expand = expansion(0)) + coord_cartesian(xlim = c(10, 32), clip = "off") +
    labs(tag = "b", title = paste0(IND, "Runners take more of the relief that counts"),
         x = paste0("Only the degrees above this\ntemperature count (", DEG, ")"), y = "Share (%)") +
    theme_paper() + theme(plot.margin = margin(4, 10, 3, 6))
  save_fig(pa + pb + plot_layout(widths = c(1, 1)), "figure_nonlinear", h = 3.1)
}

# ---------------------------------------------------------------- timing and the relief on offer
if (want("timing")) {
  q <- function(v) est(paste0("takeup/quintile", 1:5, "/raw/", v, "/mean"))
  w <- data.table(x = q("relief_season")$estimate, a = q("avoided_season"), l = q("left_window"))
  xr <- c(0, ceiling(max(w$x)) + 1)
  xax <- scale_x_continuous(limits = xr, breaks = seq(0, xr[2], 2), expand = expansion(0))
  pa <- ggplot(w, aes(x, a.estimate)) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", colour = G2, linewidth = 0.35) +
    note(2.8, 2.35, "All relief taken", G1) +
    geom_linerange(aes(ymin = a.ci_low, ymax = a.ci_high), colour = AVOID, linewidth = 0.5) +
    geom_point(shape = 21, fill = AVOID, colour = "white", size = 2.2, stroke = 0.5) +
    xax + scale_y_continuous(limits = c(0, 3), breaks = 0:3, expand = expansion(0)) +
    labs(tag = "a", title = sprintf("%sRelief on offer rises from %s to %s %s;\nheat avoided stays between %s and %s %s", IND, d1(min(w$x)),
                                    d1(max(w$x)), DEG, d1(min(w$a.estimate)), d1(max(w$a.estimate)), DEG),
         x = paste0("Relief available (", DEG, ")"), y = paste0("Heat avoided (", DEG, ")")) + theme_paper()
  pb <- ggplot(w, aes(x, l.estimate)) +
    geom_linerange(aes(ymin = l.ci_low, ymax = l.ci_high), colour = G1, linewidth = 0.5) +
    geom_point(shape = 21, fill = G1, colour = "white", size = 2.2, stroke = 0.5) +
    xax + scale_y_continuous(limits = c(20, 80), breaks = seq(20, 80, 20), expand = expansion(0)) +
    labs(tag = "b", title = paste0(IND, "No more runs start outside\nthe routine window"),
         x = paste0("Relief available (", DEG, ")"), y = "Share outside the\nroutine window (%)") + theme_paper()

  sd <- val("takeup/season_fd/raw/within_runner_sd_spread_hot/sd")
  kinds <- c("Timing: changes only if the run starts at another time", "Exposure: also changes with the thermal profile of the day")
  series <- c(HOT_LAB, sprintf("One SD more spread (%s %s) at the same heat", d1(sd), DEG))
  series[1] <- sprintf("Day of 30 %s or more", DEG)
  outcome <- c("left_s", "off_slot_s", "dev_s", "avoided_fd_s", "rank_s")
  label <- c("Left the routine window", "More than 30 min from every routine start", "Distance from the median routine start",
             "Heat avoided", "Routine starts that would be warmer")
  hot <- est(paste0("takeup/season_fd/bins_only_ry/", outcome, "/top_bin"))
  slope <- est(paste0("takeup/season_fd/fd_thab_ry/", outcome, "/slope_30plus"))
  part <- function(e, k, what) data.table(label, kind = kinds[c(1, 1, 1, 2, 2)], what, est = 100*k*e$estimate/hot$estimate,
                                          lo = 100*k*e$ci_low/hot$estimate, hi = 100*k*e$ci_high/hot$estimate)
  d <- rbind(part(hot, 1, series[1]), part(slope, sd, series[2]))
  d[, `:=`(label = factor(label, levels = rev(unique(label))), kind = factor(kind, levels = kinds), what = factor(what, levels = rev(series)))]
  dodge <- position_dodge(width = 0.55)
  pc <- ggplot(d, aes(est, label, colour = what, shape = what)) +
    geom_vline(xintercept = 0, colour = INK, linewidth = 0.3) +
    geom_vline(xintercept = 100, colour = G3, linewidth = 0.3, linetype = "22") +
    geom_linerange(aes(xmin = lo, xmax = hi), position = dodge, linewidth = 0.5) +
    geom_point(position = dodge, size = 2) +
    facet_wrap(~kind, ncol = 1, scales = "free_y", space = "free_y") +
    scale_colour_manual(values = setNames(c(HOT, INK), series), breaks = series) +
    scale_shape_manual(values = setNames(c(16, 18), series), breaks = series) +
    scale_x_continuous(breaks = seq(-50, 150, 50), labels = num) +
    labs(tag = "c", title = paste0(IND, "Timing responds to the hot day, not to more relief at the same heat"),
         x = "Response, in percent of the response to the hot day", y = NULL) +
    theme_paper() + theme(legend.position = "top", legend.justification = "left", legend.title = element_blank(),
                          legend.text = element_text(size = 8), legend.margin = margin(0, 0, 0, 0), legend.box.spacing = unit(2, "pt"),
                          legend.key.height = unit(9, "pt"), strip.text = element_text(size = 8, colour = G1, margin = margin(t = 4, b = 2)),
                          panel.spacing = unit(2, "pt"))
  save_fig(wrap_elements(full = pa + pb)/pc + plot_layout(heights = c(1, 1.12)), "figure_timing", h = 5.5)
}

# ---------------------------------------------------------------- taste for cooler starts by bin of the daily maximum
if (want("choice")) {
  d <- est(paste0("logit/pooled/5/cool_", c("lt0", "0_5", "5_10", "10_15", "15_20", "20_25", "25_30", "30plus")))
  pct <- function(b) 100*(exp(b) - 1)
  d[, `:=`(x = seq(-2.5, 32.5, 5), kind = rep(c("other", "mild", "other", "hot"), c(3, 3, 1, 1)))]
  p <- ggplot(d, aes(x, pct(estimate))) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.3) +
    geom_linerange(aes(ymin = pct(ci_low), ymax = pct(ci_high), colour = kind), linewidth = 0.5) +
    geom_point(aes(colour = kind), size = 1.7) +
    scale_colour_manual(values = c(hot = HOT, mild = MILD, other = G1)) +
    scale_x_continuous(breaks = seq(0, 30, 5), expand = expansion(0)) +
    scale_y_continuous(labels = num, breaks = seq(-20, 20, 5)) +
    coord_cartesian(xlim = c(-5, 35), clip = "off") +
    labs(x = paste0("Daily maximum (", DEG, "), 5 ", DEG, " bins"), y = paste0("Change in the odds of a start\nthat is 1 ", DEG, " cooler (%)")) +
    theme_paper() + theme(plot.margin = margin(6, 8, 3, 3))
  save_fig(p, "figure_choice", w = 5.4, h = 3.0)
}

# ---------------------------------------------------------------- robustness: Table 4 as a plot of its estimates
# The numbers are read from the table, so that both show the same.
if (want("robust")) {
  tx <- readLines(file.path(root, "output", "tables", "table4.tex"), encoding = "UTF-8")
  clean <- function(z) {
    z <- gsub("$\\times$", "\u00d7", z, fixed = TRUE); z <- gsub("\\,", " ", z, fixed = TRUE); z <- gsub("\\%", "%", z, fixed = TRUE)
    gsub(" \\(seasonal: [0-9.]+\\)", "", z)
  }
  rows <- list(); panel <- NA_character_
  for (ln in tx) {
    if (grepl("multicolumn", ln, fixed = TRUE) && grepl("\\textit{", ln, fixed = TRUE)) {
      panel <- clean(sub(".*\\\\textit\\{(.*)\\}\\} \\\\\\\\.*", "\\1", ln)); next
    }
    m <- regmatches(ln, regexec("^(.*) & (\u2212?[0-9.]+)(\\$\\^\\{\\*+\\}\\$)? & \\(([0-9.]+)\\) & [0-9,]+ & ([0-9,]+) & [0-9,]+ \\\\\\\\", ln))[[1]]
    if (length(m)) rows[[length(rows) + 1L]] <- data.table(panel = panel, label = clean(m[2]),
      est = as.numeric(sub("\u2212", "-", m[3], fixed = TRUE)), se = as.numeric(m[5]), runners = as.numeric(gsub(",", "", m[6])))
  }
  r <- rbindlist(rows)
  r[, `:=`(lo = est - qt(0.975, runners - 1)*se, hi = est + qt(0.975, runners - 1)*se)]
  r[, kind := fifelse(grepl("(central)", label, fixed = TRUE), "central", fifelse(grepl("^D\\.", panel), "scenario", "other"))]
  stopifnot(nrow(r) == 26, sum(r$kind == "central") == 1)
  xr <- c(min(r$lo, 0) - 0.05, max(r$hi) + 0.05)
  names <- unique(r$panel)
  draw <- function(i) {
    d <- r[panel == names[i]]; last <- i == length(names)
    d[, label := factor(label, levels = rev(label))]
    ggplot(d, aes(est, label)) +
      geom_vline(xintercept = 0, colour = INK, linewidth = 0.3) +
      geom_vline(xintercept = r[kind == "central", est], colour = AVOID, linewidth = 0.35, linetype = "22") +
      geom_linerange(aes(xmin = lo, xmax = hi, colour = kind), linewidth = 0.5) +
      geom_point(aes(colour = kind, fill = kind), shape = 21, size = 1.7, stroke = 0.6) +
      scale_colour_manual(values = c(central = AVOID, scenario = G1, other = G1)) +
      scale_fill_manual(values = c(central = AVOID, scenario = "white", other = G1)) +
      scale_x_continuous(limits = xr, breaks = seq(0, 2, 0.5), labels = num, expand = expansion(0)) +
      labs(title = names[i], x = if (last) paste0("Heat avoided on days of 30 ", DEG, " or more (", DEG, ")") else NULL, y = NULL) +
      theme_paper() + theme(plot.title = element_text(size = 9, margin = margin(b = 3)), plot.margin = margin(5, 8, 2, 3),
                            axis.text.x = if (last) element_text(size = 7, colour = INK) else element_blank())
  }
  n <- r[, .N, by = panel]$N
  save_fig(wrap_plots(lapply(seq_along(names), draw), ncol = 1, heights = n + 0.3), "figure_robust", h = 0.165*sum(n) + 1.6)
}

# ---------------------------------------------------------------- bounds for the runs that heat removes
if (want("bounds")) {
  xmax <- 40
  share <- est("bounds/all/p"); zero <- 100*val("bounds/all/breakdown_share_point"); p <- 100*share$estimate
  d <- figure_data("bounds_curve")[share <= xmax/100 + 1e-9][, x := 100*share]
  yl <- c(floor(min(d$lower_ci_low)*2)/2, ceiling(max(d$upper_ci_high)*2)/2)
  g <- ggplot(d, aes(x)) +
    annotate("rect", xmin = 100*share$ci_low, xmax = 100*share$ci_high, ymin = yl[1], ymax = yl[2], fill = G4, alpha = 0.6) +
    geom_hline(yintercept = 0, colour = INK, linewidth = 0.3) +
    geom_vline(xintercept = p, colour = G1, linewidth = 0.35, linetype = "22") +
    geom_ribbon(aes(ymin = upper_ci_low, ymax = upper_ci_high), fill = G2, alpha = 0.25) +
    geom_ribbon(aes(ymin = lower_ci_low, ymax = lower_ci_high), fill = AVOID, alpha = 0.25) +
    geom_line(aes(y = upper), colour = G1, linewidth = 0.6) +
    geom_line(aes(y = lower), colour = AVOID, linewidth = 0.9) +
    annotate("point", x = zero, y = 0, shape = 21, fill = "white", colour = AVOID_TXT, size = 1.7, stroke = 0.6) +
    note(xmax + 0.7, d[.N, upper], "Upper bound", G1) + note(xmax + 0.7, d[.N, lower], "Lower bound", AVOID_TXT) +
    note(p + 0.7, yl[2] - 0.22, sprintf("Estimated share,\n%s%%", d1(p)), G1) +
    note(zero + 0.9, 0.17, sprintf("Zero at %s%%", d1(zero)), AVOID_TXT) +
    scale_x_continuous(breaks = seq(0, xmax, 10), expand = expansion(0)) +
    scale_y_continuous(labels = num, expand = expansion(0)) +
    coord_cartesian(xlim = c(0, xmax), ylim = yl, clip = "off") +
    labs(x = "Share of runs that heat removes (%)", y = paste0("Heat avoided on days of 30 ", DEG, " or more (", DEG, ")")) +
    theme_paper() + theme(plot.margin = margin(6, 58, 3, 3))
  save_fig(g, "figure_bounds", w = 5.4, h = 3.2)
}

# ---------------------------------------------------------------- map
invisible(file.copy(file.path(root, "data", "figures", c("figureS1.pdf", "figureS1.png")), fig_dir, overwrite = TRUE))
