grid_rows <- function(spacing, needle) {
  g <- shipped_grid()
  g[abs(g$spacing_mm - spacing) < 1e-6 & abs(g$needle_diameter_mm - needle) < 1e-6, ]
}
values <- c("b", "c", "d", "B_linear")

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

test_that("other probes run the model", {
  modelled <- NULL
  local_mocked_bindings(model_wound_coefficients = function(...) {
    modelled <<- list(...)
    "modelled"
  })
  expect_message(out <- wound_coefficients(12, 2.4, cores = 3), "the model will run")
  expect_identical(out, "modelled")
  expect_identical(modelled, list(12, 2.4, 2, cores = 3))
  # A longer pulse isn't covered by the shipped 2 s coefficients.
  suppressMessages(wound_coefficients(8, 1.8, pulse_duration = 3))
  expect_identical(modelled[[3]], 3)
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
})
