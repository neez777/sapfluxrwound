grid_rows <- function(spacing, needle) {
  g <- shipped_grid()
  g[abs(g$spacing_mm - spacing) < 1e-6 & abs(g$needle_diameter_mm - needle) < 1e-6, ]
}
values <- c("b", "c", "d", "B_linear")
at_wound <- function(tbl, wound_cm) {
  tbl[abs(tbl$wound_diameter_cm - wound_cm) < 1e-9, ]
}

test_that("the shipped grid is complete", {
  g <- shipped_grid()
  expect_identical(nrow(g), 2288L)
  expect_equal(sort(unique(g$spacing_mm)), seq(6.5, 10, by = 0.5))
  expect_equal(sort(unique(g$needle_diameter_mm)), seq(1, 2, by = 0.1))
  expect_gt(min(g$r_squared), 0.999)
  rises <- tapply(g$B_linear, g[c("spacing_mm", "needle_diameter_mm")],
                  function(b) all(diff(b) > 0))
  expect_true(all(rises))
})

test_that("covered probes get the shipped coefficients without a model run", {
  expect_no_message(at <- wound_coefficients(7, 1.3))
  expect_named(at, coefficient_columns())
  expect_equal(at[values], grid_rows(7, 1.3)[values], ignore_attr = TRUE)
  expect_equal(range(at$wound_diameter_cm), c(0.13, 0.40))
  expect_identical(unique(at$source),
                   paste("sapfluxrwound", utils::packageVersion("sapfluxrwound")))

  # The edges of the grid are covered too.
  expect_equal(wound_coefficients(10, 2)[values], grid_rows(10, 2)[values],
               ignore_attr = TRUE)
})

test_that("coefficients between grid points are interpolated", {
  mid <- wound_coefficients(7.25, 1.35)
  at <- function(s, n) {
    g <- grid_rows(s, n)
    g$B_linear[match(mid$wound_diameter_cm, g$wound_diameter_cm)]
  }
  expect_equal(mid$wound_diameter_cm[1], 0.14)
  expect_equal(mid$B_linear, (at(7, 1.3) + at(7, 1.4) + at(7.5, 1.3) + at(7.5, 1.4)) / 4)
})

test_that("5 and 6 mm probes get the published tables", {
  expect_no_message(five <- wound_coefficients(5))
  expect_named(five, coefficient_columns())
  expect_equal(five[names(wound_coefficients_5mm)], wound_coefficients_5mm)
  expect_identical(unique(five$source), "Burgess et al. (2001)")
  expect_equal(unique(five$diffusivity_cm2_s), 0.0025)
  six <- wound_coefficients(6)
  expect_equal(six[names(wound_coefficients_6mm)], wound_coefficients_6mm)

  # Close probes get the table's own size, which is what the numbers are for.
  close <- wound_coefficients(5.05, 1.5)
  expect_equal(close, five)
})

test_that("coefficients are adjusted to the wood's thermal diffusivity", {
  expect_identical(wound_coefficients(7, 1.3, diffusivity = 0.0025), wound_coefficients(7, 1.3))
  expect_identical(wound_coefficients(5, diffusivity = 0.0025), wound_coefficients(5))

  expect_no_message(seven <- wound_coefficients(7, 1.3, diffusivity = 0.0020))
  expect_named(seven, coefficient_columns())
  expect_equal(seven$wound_diameter_cm, wound_coefficients(7, 1.3)$wound_diameter_cm)
  expect_equal(unique(seven$diffusivity_cm2_s), 0.0020)
  expect_true(all(is.na(seven$r_squared)))
  expect_identical(unique(seven$source), paste0(
    "sapfluxrwound ", utils::packageVersion("sapfluxrwound"),
    " (diffusivity_cm2_s = 0.002, adjusted)"
  ))
  # Worked out separately from equations 7 and S9 of the wound article.
  expect_equal(unlist(at_wound(seven, 0.20)[values]),
               c(b = 1.922726, c = -0.00220650, d = 0.00052377, B_linear = 2.000395),
               tolerance = 1e-5)
  expect_equal(unlist(at_wound(wound_coefficients(7.5, 1.3, diffusivity = 0.0035), 0.24)[values]),
               c(b = 1.811097, c = -0.00173307, d = 0.00023314, B_linear = 1.873740),
               tolerance = 1e-5)
  five <- wound_coefficients(5, diffusivity = 0.0020)
  expect_equal(unlist(at_wound(five, 0.24)[values]),
               c(b = 2.288903, c = -0.00400963, d = 0.00085419, B_linear = 2.393108),
               tolerance = 1e-5)
  expect_match(five$source, "^Burgess et al\\. \\(2001\\); sapfluxrwound .*0\\.002, adjusted\\)$")
})

test_that("adjusted coefficients are close to full model runs", {
  # B_linear from model_wound_coefficients() with 1.3 mm needles, stored
  # because the model is slow (run 2026-12-24).
  runs <- data.frame(
    spacing = c(7.5, 7.5, 7.5, 7.5, 7.5, 5),
    wound = c(0.17, 0.24, 0.30, 0.24, 0.24, 0.24),
    k = c(0.0020, 0.0020, 0.0020, 0.0030, 0.0035, 0.0020),
    B = c(1.8033, 2.3101, 2.8811, 1.9639, 1.8647, 2.3760)
  )
  adjusted <- mapply(function(spacing, wound, k) {
    at_wound(wound_coefficients(spacing, 1.3, diffusivity = k), wound)$B_linear
  }, runs$spacing, runs$wound, runs$k)
  expect_lt(max(abs(adjusted / runs$B - 1)), 0.02)
})

test_that("a diffusivity in other units stops before the model runs", {
  local_mocked_bindings(model_wound_coefficients = function(...) stop("the model ran"))
  for (k in c(0.25, 0.0109, 0.0009, 2.5e-7)) {
    expect_error(wound_coefficients(7, 1.3, diffusivity = k), "must be in cm\\^2/s")
    expect_error(wound_coefficients(12, 1.3, diffusivity = k), "must be in cm\\^2/s")
  }
  expect_error(wound_coefficients(7, 1.3, diffusivity = NA), "`diffusivity`")
})

test_that("other probes and diffusivities run the model", {
  modelled <- NULL
  local_mocked_bindings(model_wound_coefficients = function(...) {
    modelled <<- list(...)
    "modelled"
  })
  expect_message(out <- wound_coefficients(12, 2.4, cores = 3), "the model will run")
  expect_identical(out, "modelled")
  expect_identical(modelled, list(12, 2.4, 2, cores = 3,
                                  model_settings = list(diffusivity_cm2_s = 0.0025)))
  suppressMessages(wound_coefficients(12, 2.4, diffusivity = 0.0020))
  expect_identical(modelled$model_settings, list(diffusivity_cm2_s = 0.0020))
  # A longer pulse isn't covered by the shipped 2 s coefficients.
  suppressMessages(wound_coefficients(8, 1.8, pulse_duration = 3))
  expect_identical(modelled[[3]], 3)
  # 5 mm needles far from 1.3 mm have no published table.
  suppressMessages(wound_coefficients(5, 1.6))
  expect_identical(modelled[[2]], 1.6)

  # A covered probe, beyond the diffusivities the adjustment was checked for.
  expect_message(wound_coefficients(7, 1.3, diffusivity = 0.0045),
                 "only adjusted to thermal diffusivities of 0.0014 to 0.0040")
  expect_identical(modelled, list(7, 1.3, 2, cores = 1,
                                  model_settings = list(diffusivity_cm2_s = 0.0045)))
  suppressMessages(wound_coefficients(5, diffusivity = 0.0013))
  expect_identical(modelled$model_settings, list(diffusivity_cm2_s = 0.0013))
  modelled <- NULL
  expect_no_message(wound_coefficients(7, 1.3, diffusivity = 0.0014))
  expect_no_message(wound_coefficients(7, 1.3, diffusivity = 0.0040))
  expect_null(modelled)
  expect_error(wound_coefficients("7mm"), "`spacing`")
})

test_that("a saved file reads back with the probe's geometry", {
  both <- rbind(wound_coefficients(7, 1.3), wound_coefficients(9, 1.27))
  path <- withr::local_tempfile(fileext = ".csv")
  expect_identical(save_wound_coefficients(both, path), path)
  expect_match(readLines(path, n = 1), "^# Wound correction coefficients")
  expect_equal(utils::read.csv(path, comment.char = "#"), both)

  expect_error(save_wound_coefficients(both, path), "already exists")
  expect_no_error(save_wound_coefficients(both, path, overwrite = TRUE))
})

test_that("a saved file keeps the thermal diffusivity", {
  path <- withr::local_tempfile(fileext = ".csv")
  low <- wound_coefficients(7, 1.3, diffusivity = 0.0020)
  save_wound_coefficients(low, path)
  expect_match(readLines(path, n = 5), "^# Thermal diffusivity of the wood: 0.002 cm\\^2/s$",
               all = FALSE)
  back <- utils::read.csv(path, comment.char = "#")
  # A column of NA is read back as logical.
  back$r_squared <- as.numeric(back$r_squared)
  expect_equal(back, low)
  # So a table read from a file can be saved again.
  expect_no_error(save_wound_coefficients(utils::read.csv(path, comment.char = "#"), path,
                                          overwrite = TRUE))

  # One diffusivity for each probe, but probes can differ.
  expect_error(save_wound_coefficients(rbind(low, wound_coefficients(7, 1.3)), path, TRUE),
               "more than one row.*different thermal diffusivities in separate files")
  save_wound_coefficients(rbind(low, wound_coefficients(5)), path, overwrite = TRUE)
  expect_match(readLines(path, n = 5), "wood: 0.002 and 0.0025 cm", all = FALSE)
})

test_that("save_wound_coefficients() checks the table and file name", {
  ok <- wound_coefficients(7, 1.3)
  path <- withr::local_tempfile(fileext = ".csv")
  expect_error(save_wound_coefficients(ok, "coefs.rds"), "\\.csv file")
  expect_error(save_wound_coefficients(list(), path), "must be a table")
  expect_error(save_wound_coefficients(ok[c("b", "c")], path), "has no spacing_mm")
  expect_error(save_wound_coefficients(rbind(ok, ok), path), "more than one row")
  ok$b[2] <- NA
  expect_error(save_wound_coefficients(ok, path), "must be numbers.*: b\\.")
  expect_false(file.exists(path))
  fit <- wound_coefficients(7, 1.3)
  fit$r_squared <- "good"
  expect_error(save_wound_coefficients(fit, path), "must be numbers.*: r_squared\\.")
})
