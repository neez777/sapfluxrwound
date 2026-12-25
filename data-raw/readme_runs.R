# Model runs behind the animations and figure in README.md.
#
# Compiles the package's own solver (src/wound_model.cpp) with a few added lines
# that also return the temperature of every cell near the needles, so the
# animations show the model itself and not a copy of it.
#
# Usage, from the package root: Rscript data-raw/readme_runs.R
# Then run readme_figures.R. Needs Rcpp and a C++ compiler.

library(Rcpp)
source("R/wound_model.R")
run_file <- file.path(Sys.getenv("README_RUNS_DIR", tempdir()), "readme_runs.rds")

# The solver, also returning the cells within -1.3 to 1.9 cm along the stem and
# 1.0 cm around it, at every sample time -------------------------------------
src <- readLines("src/wound_model.cpp")
add_after <- function(src, pattern, lines) {
  at <- which(trimws(src) == pattern)
  stopifnot(length(at) == 1L)
  append(src, lines, after = at)
}
add_before <- function(src, pattern, lines) {
  at <- which(trimws(src) == pattern)
  stopifnot(length(at) == 1L)
  append(src, lines, after = at - 1L)
}
src <- add_after(src, "std::vector<double> T_next(grid_size, 0.0);", c(
  "  const int ci = static_cast<int>(std::lround((-1.3 - x_min_cm) / dx_cm));",
  "  const int cnx = static_cast<int>(std::lround(3.2 / dx_cm)) + 1;",
  "  const int cny = static_cast<int>(std::lround(1.0 / dy_cm)) + 1;",
  "  NumericVector cells(static_cast<R_xlen_t>(cnx) * cny * n_times);"))
src <- add_before(src, "++next_sample;", c(
  "      for (int j = 0; j < cny; ++j) for (int i = 0; i < cnx; ++i) {",
  "        const std::size_t q = static_cast<std::size_t>(j) * nx + ci + i;",
  "        cells[(static_cast<R_xlen_t>(next_sample) * cny + j) * cnx + i] =",
  "            one_minus_wt * T[q] + wt * T_next[q];",
  "      }"))
last <- max(which(trimws(src) == "return out;"))
src[last] <- paste("  cells.attr(\"dim\") = IntegerVector::create(cnx, cny, n_times);",
                   "  out.attr(\"cells\") = cells;", "  return out;", sep = "\n")
cpp <- file.path(tempdir(), "wound_model_cells.cpp")
writeLines(src, cpp)
sourceCpp(cpp)

# One pulse: needles 1.3 mm in diameter, 7.5 mm from the heater, 20 cm/h -------
run <- function(wound_cm, times, v_cm_hr = 20, spacing = 0.75, needle = 0.13) {
  s <- wound_model_settings()
  kx <- s$wood_conductivity_x
  k <- s$diffusivity_cm2_s
  ky <- kx / s$anisotropy
  v <- v_cm_hr / 3600
  t_end <- max(times)
  edge <- function(d, step) step * ceiling(d / step)
  sig_x <- sqrt(2 * k * t_end)
  sig_y <- sqrt(2 * ky / kx * k * t_end)
  m <- wound_pulse_model_cpp(
    v, kx, ky, kx / k, s$needle_conductivity, s$needle_capacity, needle,
    c(-spacing, spacing), wound_cm, 2,
    -edge(max(spacing + s$n_sigma * sig_x, 1.4), s$dx_cm),
    edge(max(spacing + v * t_end + s$n_sigma * sig_x, 2.0), s$dx_cm),
    edge(max(s$n_sigma * sig_y, 1.1), s$dy_cm),
    s$dx_cm, s$dy_cm, s$dt_s, c(-spacing, spacing), times)
  list(times = times, upstream = m[, 1], downstream = m[, 2], cells = attr(m, "cells"),
       x_mm = 10 * seq(-1.3, by = s$dx_cm, length.out = dim(attr(m, "cells"))[1]),
       y_mm = 10 * seq(0, by = s$dy_cm, length.out = dim(attr(m, "cells"))[2]),
       spacing = spacing, k = k, v = v_cm_hr)
}
# What the heat ratio method reports, from the readings up to time t
hrm <- function(r, to = 100) {
  use <- r$times >= 60 & r$times <= to & r$times == round(r$times)
  3600 * r$k / r$spacing * log(mean(r$downstream[use] / r$upstream[use]))
}

pulse_times <- c(seq(0.5, 4, by = 0.5), 5:100)
step_times <- round(c(seq(0.1, 3, by = 0.1), seq(3.2, 6, by = 0.2), seq(6.5, 20, by = 0.5)), 1)
runs <- list(sound = run(0, pulse_times), wounded = run(0.24, pulse_times),
             close_up = run(0.24, step_times))
cat(sprintf("Reported velocity: no wound %.3f, 2.4 mm wound %.3f cm/h\n",
            hrm(runs$sound), hrm(runs$wounded)))
# The same runs through the package's own function
if (requireNamespace("sapfluxrwound", quietly = TRUE)) {
  f <- getFromNamespace("simulate_wound_vh", "sapfluxrwound")
  vh <- c(f(20, 0, 0.75), f(20, 0.24, 0.75))
  cat(sprintf("From the installed package:  %.3f and %.3f cm/h\n", vh[1], vh[2]))
  stopifnot(abs(vh - c(hrm(runs$sound), hrm(runs$wounded))) < 1e-6)
}

# Nine velocities for the fitted equations -----------------------------------
vc <- wound_model_settings()$fit_vc_cm_hr
runs$fit <- data.frame(vc = vc, vh = vapply(vc, function(v) hrm(run(0.24, 60:100, v)), 0))
runs$coefficients <- fit_wound_coefficients(runs$fit$vh, runs$fit$vc)
print(runs$fit); print(runs$coefficients)
saveRDS(runs, run_file)
cat("Saved", run_file, "\n")
