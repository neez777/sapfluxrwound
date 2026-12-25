# Animations and figure for README.md, drawn from the runs saved by
# readme_runs.R.
#
# Usage, from the package root:
#   Rscript data-raw/readme_figures.R [pulse|grid|fit] [frames|join]
# With frames (such as 1:30), draws only those, as PNG files beside the runs, so
# several R processes can share the work; "join" then makes the GIF from them.
# Writes man/figures/heat-pulse.gif, heat-grid.gif and fitted-equations.png.
# Needs ggplot2, cowplot, ragg and gifski.

suppressPackageStartupMessages({library(ggplot2); library(cowplot)})
args <- commandArgs(trailingOnly = TRUE)
what <- if (length(args)) args[1] else c("pulse", "grid", "fit")
join <- identical(args[2], "join")
only <- if (length(args) > 1 && !join) eval(parse(text = args[2])) else integer()
work <- Sys.getenv("README_RUNS_DIR", tempdir())
runs <- readRDS(file.path(work, "readme_runs.rds"))
out <- "man/figures"
dir.create(out, showWarnings = FALSE, recursive = TRUE)

# Colour-blind safe (Okabe and Ito)
up_col <- "#0072B2"; down_col <- "#D55E00"
theme_set(theme_classic(base_size = 12) +
            theme(plot.title = element_text(size = 13, face = "bold"),
                  plot.subtitle = element_text(size = 11, colour = "grey30"),
                  plot.margin = margin(4, 8, 4, 4)))
minus <- function(x) sub("-", "\u2212", format(x, trim = TRUE), fixed = TRUE)
per_hour <- "cm h\u207b\u00b9"
circle <- function(x0, r = 0.65, n = 60) {
  a <- seq(0, 2 * pi, length.out = n)
  data.frame(x = x0 + r * cos(a), y = r * sin(a), id = x0)
}
hrm <- function(r, to = 100) {
  use <- r$times >= 60 & r$times <= to & r$times == round(r$times)
  3600 * r$k / r$spacing * log(mean(r$downstream[use] / r$upstream[use]))
}
# Temperatures relative to the warmest the downstream probe gets without a
# wound, in bands on a log scale (even bands also keep the GIF small)
unit <- max(runs$sound$downstream)
heat_breaks <- 10^seq(-2, 1, by = 0.25)
heat_cols <- viridisLite::inferno(length(heat_breaks) + 1)
heat_scale <- function(...) {
  scale_fill_gradientn(
    colours = heat_cols, limits = c(-2, 1), breaks = c(-2, -1, 0, 1),
    labels = c("0.01", "0.1", "1", "10"), oob = scales::squish,
    name = "Temperature increase (relative)", ...)
}
# Cells of one frame, both halves of the slice
slice <- function(r, frame, xlim, ylim, band = TRUE) {
  i <- which(r$x_mm >= xlim[1] - 1e-9 & r$x_mm <= xlim[2] + 1e-9)
  j <- which(r$y_mm <= max(abs(ylim)) + 1e-9)
  top <- data.frame(x = rep(r$x_mm[i], length(j)), y = rep(r$y_mm[j], each = length(i)),
                    temp = as.vector(r$cells[i, j, frame]))
  d <- rbind(top, transform(top[top$y > 1e-9, ], y = -y))
  d <- d[d$y >= ylim[1] - 1e-9 & d$y <= ylim[2] + 1e-9, ]
  d$heat <- log10(pmax(d$temp / unit, 1e-6))
  if (band) d$heat <- floor(d$heat / 0.125) * 0.125
  d
}
make_gif <- function(name, draw, frames, width, height, fps, hold) {
  dir <- file.path(work, name)
  dir.create(dir, showWarnings = FALSE)
  pick <- if (length(only)) intersect(frames, only) else frames
  files <- file.path(dir, sprintf("%03d.png", pick))
  if (!join) {
    for (n in seq_along(pick)) {
      ragg::agg_png(files[n], width = width, height = height, res = 96)
      print(draw(pick[n])); grDevices::dev.off()
    }
  }
  if (length(only)) return(cat(name, length(files), "frames drawn\n"))
  gifski::gifski(c(files, rep(files[length(files)], hold)), file.path(out, paste0(name, ".gif")),
                 width = width, height = height, delay = 1 / fps, progress = FALSE)
  cat(name, "MB:", round(file.size(file.path(out, paste0(name, ".gif"))) / 1e6, 2), "\n")
}

# 1. The pulse in undamaged and wounded wood -----------------------------------
xl <- c(-12, 18); yl <- c(-7.5, 7.5)
needles <- do.call(rbind, lapply(c(-7.5, 0, 7.5), circle))
map_panel <- function(r, frame, title, wound_mm) {
  # Dots that drift at the imposed velocity where the wood carries sap
  rows <- c(-6, -3.4, -0.95, 0.95, 3.4, 6)
  dots <- expand.grid(x = seq(-15, 21, by = 3), y = rows)
  moves <- abs(dots$y) > wound_mm / 2
  shift <- 10 * r$v / 3600 * r$times[frame]
  dots$x <- dots$x + ifelse(moves, shift %% 3, 0)
  dots <- dots[dots$x > xl[1] + 0.3 & dots$x < xl[2] - 0.3, ]
  p <- ggplot(slice(r, frame, xl, yl), aes(x, y)) +
    geom_raster(aes(fill = heat)) +
    geom_point(data = dots, colour = "white", size = 0.7, alpha = 0.75)
  if (wound_mm > 0) {
    p <- p + geom_hline(yintercept = c(-1, 1) * wound_mm / 2, colour = "white",
                        linetype = "dashed", linewidth = 0.4)
  }
  p + geom_polygon(data = needles, aes(group = id), fill = "grey88", colour = "black",
                   linewidth = 0.3) +
    geom_polygon(data = needles[needles$id != 0, ], aes(group = id, colour = factor(id)),
                 fill = NA, linewidth = 1) +
    annotate("text", x = c(-7.5, 0, 7.5), y = 2.1, label = c("upstream", "heater", "downstream"),
             colour = "white", size = 3.6) +
    scale_colour_manual(values = c(`-7.5` = up_col, `7.5` = down_col), guide = "none") +
    heat_scale(guide = "none") +
    scale_x_continuous(labels = minus) + scale_y_continuous(labels = minus, breaks = c(-5, 0, 5)) +
    coord_equal(expand = FALSE, xlim = xl, ylim = yl) +
    labs(title = title, x = "Distance along the stem (mm)", y = "Distance around stem (mm)")
}
trace_panel <- function(r, frame) {
  k <- seq_len(frame)
  d <- rbind(data.frame(t = c(0, r$times[k]), temp = c(0, r$upstream[k]), needle = "Upstream probe"),
             data.frame(t = c(0, r$times[k]), temp = c(0, r$downstream[k]), needle = "Downstream probe"))
  d$temp <- d$temp / unit
  now <- r$times[frame]
  text <- if (now < 60) "" else sprintf("HRM returns\n%.1f %s", hrm(r, now), per_hour)
  ggplot(d, aes(t, temp, colour = needle)) +
    annotate("rect", xmin = 60, xmax = 100, ymin = 0, ymax = 1.5, fill = "grey92") +
    geom_line(linewidth = 0.9) +
    geom_point(data = d[d$t == now, ], size = 2.2) +
    annotate("text", x = 80, y = 1.28, label = text, fontface = "bold", size = 4.4,
             lineheight = 0.95) +
    annotate("text", x = 2, y = 1.36, label = sprintf("%.0f s", now), hjust = 0, size = 4.4,
             colour = "grey30") +
    scale_colour_manual(values = c(`Upstream probe` = up_col, `Downstream probe` = down_col),
                        breaks = c("Downstream probe", "Upstream probe"), name = NULL) +
    scale_x_continuous(limits = c(0, 100), expand = expansion(c(0, 0.02))) +
    scale_y_continuous(limits = c(0, 1.5), expand = c(0, 0), breaks = c(0, 0.5, 1)) +
    labs(x = "Time from the start of the pulse (s)", y = "Temperature increase") +
    theme(legend.position = "none")
}
legend_row <- function() {
  heat <- get_plot_component(
    ggplot(data.frame(x = 1, y = 1, heat = 0), aes(x, y, fill = heat)) + geom_raster() +
      heat_scale(guide = guide_colourbar(direction = "horizontal", title.position = "left")) +
      theme(legend.position = "bottom", legend.key.width = unit(34, "pt"),
            legend.key.height = unit(9, "pt"), legend.title = element_text(size = 11, vjust = 0.9),
            legend.margin = margin(0, 0, 0, 0)),
    "guide-box-bottom")
  line <- get_plot_component(
    ggplot(data.frame(x = c(1, 2, 1, 2), y = 1, needle = rep(c("Downstream probe", "Upstream probe"), each = 2)),
           aes(x, y, colour = needle)) + geom_line(linewidth = 1) +
      scale_colour_manual(values = c(`Upstream probe` = up_col, `Downstream probe` = down_col), name = NULL) +
      theme(legend.position = "bottom", legend.text = element_text(size = 11),
            legend.margin = margin(0, 0, 0, 0)), "guide-box-bottom")
  plot_grid(heat, line, nrow = 1, rel_widths = c(1.05, 1))
}
if ("pulse" %in% what) {
  key <- legend_row()
  make_gif("heat-pulse", function(f) {
    plot_grid(
      ggdraw() + draw_label(sprintf("Imposed velocity of 20 %s in both", per_hour), size = 12,
                            colour = "grey30", x = 0.01, hjust = 0),
      plot_grid(map_panel(runs$sound, f, "Without a wound", 0),
                map_panel(runs$wounded, f, "With a 2.4 mm wound", 2.4),
                trace_panel(runs$sound, f), trace_panel(runs$wounded, f),
                nrow = 2, align = "v", axis = "lr", rel_heights = c(1.12, 1)),
      key, ncol = 1, rel_heights = c(0.06, 1, 0.09))
  }, seq_along(runs$sound$times), 880, 600, 12, 36)
}

# 2. Close-up of the grid ------------------------------------------------------
stencil_panel <- function() {
  cells <- data.frame(x = c(0, 1, -1, 0, 0), y = c(0, 0, 0, 1, -1))
  soak <- data.frame(x = c(0.78, -0.78, 0, 0), y = c(0.2, 0.2, 0.78, -0.78),
                     xend = c(0.3, -0.3, 0, 0), yend = c(0.2, 0.2, 0.3, -0.3))
  ggplot() +
    geom_tile(data = cells, aes(x, y), fill = c("grey80", rep("grey94", 4)), colour = "grey40",
              linewidth = 0.4, width = 1, height = 1) +
    geom_segment(data = soak, aes(x, y, xend = xend, yend = yend), colour = "#B2182B",
                 linewidth = 0.9, arrow = arrow(length = unit(6, "pt"), type = "closed", ends = "both")) +
    annotate("segment", x = -1.42, xend = 0.32, y = -0.22, yend = -0.22, colour = up_col,
             linewidth = 1.3, arrow = arrow(length = unit(7, "pt"), type = "closed")) +
    annotate("text", x = 0, y = -1.95, label = "Conduction between\nneighbouring squares", colour = "#B2182B",
             size = 4, lineheight = 0.95) +
    annotate("text", x = 0, y = -2.95, label = "Advection downstream,\nexcept in the wound\nand probes", colour = up_col,
             size = 4, lineheight = 0.95) +
    coord_equal(xlim = c(-1.6, 1.6), ylim = c(-3.6, 1.6), expand = FALSE) +
    labs(title = "In every 0.1 s step") + theme_void(base_size = 12) +
    theme(plot.title = element_text(size = 13, face = "bold", hjust = 0.5))
}
if ("grid" %in% what) {
  stencil <- stencil_panel()
  gx <- c(-2, 3); gy <- c(-0.8, 2.2)
  heater <- circle(0)
  heater <- heater[heater$y >= gy[1], ]
  r <- runs$close_up
  # Hotter than the temperature probes ever get, so the scale runs from 0.1 to 100
  hot <- scale_fill_gradientn(colours = viridisLite::inferno(48), limits = c(-1, 2),
                              oob = scales::squish, guide = "none")
  cat("Hottest cell, relative:", round(max(r$cells) / unit, 1), "\n")
  tag <- function(x, y, label) {
    annotate("label", x = x, y = y, label = label, hjust = 1, size = 3.9, colour = "white",
             fill = "black", border.colour = NA, alpha = 0.75)
  }
  make_gif("heat-grid", function(f) {
    now <- r$times[f]
    d <- slice(r, f, gx, gy, band = FALSE)
    d$heat <- floor(d$heat / 0.0625) * 0.0625
    map <- ggplot(d, aes(x, y)) +
      geom_tile(aes(fill = heat), colour = "grey35", linewidth = 0.12, width = 0.1, height = 0.1) +
      geom_path(data = circle(0), colour = "white", linewidth = 0.7) +
      geom_hline(yintercept = 1.2, colour = "white", linetype = "dashed", linewidth = 0.7) +
      tag(2.95, 2.0, "sapwood: conduction and advection") +
      tag(2.95, 0.98, "wound: conduction only") +
      annotate("text", x = 0, y = 0, label = "heater\nprobe", size = 3.6, lineheight = 0.9,
               colour = if (now < 1) "white" else "black") +
      hot +
      scale_x_continuous(labels = minus) + scale_y_continuous(labels = minus) +
      coord_equal(xlim = gx + c(-0.05, 0.05), ylim = gy + c(-0.05, 0.05), expand = FALSE) +
      labs(title = sprintf("%.1f s (time step %d)", now, as.integer(round(now / 0.1))),
           subtitle = "Each square is 0.1 mm wide. Brighter is hotter (log scale)",
           x = "Distance along the stem (mm)", y = "Distance around stem (mm)")
    plot_grid(map, stencil, nrow = 1, rel_widths = c(1, 0.33))
  }, which(r$times <= 10), 880, 430, 4, 12)
}

# 3. From nine runs to coefficients --------------------------------------------
if ("fit" %in% what) {
  cf <- runs$coefficients
  vh <- seq(0, 19.4, length.out = 200)
  eq <- rbind(data.frame(vh, vc = cf$B_linear * vh, eq = "Linear (B)"),
              data.frame(vh, vc = cf$b * vh + cf$c * vh^2 + cf$d * vh^3, eq = "Polynomial (b, c, d)"))
  p <- ggplot(eq, aes(vh, vc)) +
    geom_abline(slope = 1, intercept = 0, colour = "grey55", linetype = "dashed", linewidth = 0.5) +
    geom_line(aes(colour = eq), linewidth = 0.9) +
    geom_point(data = runs$fit, shape = 21, fill = "white", size = 2.8, stroke = 0.8) +
    annotate("text", x = 16.2, y = 12.6, label = "no correction (1:1)", colour = "grey40", size = 3.7) +
    scale_colour_manual(values = c(`Polynomial (b, c, d)` = up_col, `Linear (B)` = down_col), name = NULL) +
    scale_x_continuous(limits = c(0, 20), expand = expansion(c(0, 0.02))) +
    scale_y_continuous(limits = c(0, 42), expand = expansion(c(0, 0.02))) +
    labs(title = "Nine model runs and the two fitted equations",
         subtitle = "Probe spacing 7.5 mm, probe diameter 1.3 mm, wound diameter 2.4 mm",
         x = bquote("Heat pulse velocity from HRM, " * italic(V)[h] ~ "(cm" ~ h^-1 * ")"),
         y = bquote("Imposed velocity, " * italic(V)[c] ~ "(cm" ~ h^-1 * ")")) +
    theme(legend.position = "inside", legend.position.inside = c(0.19, 0.88),
          legend.text = element_text(size = 12))
  ragg::agg_png(file.path(out, "fitted-equations.png"), width = 1240, height = 800, res = 192)
  print(p); grDevices::dev.off()
}
