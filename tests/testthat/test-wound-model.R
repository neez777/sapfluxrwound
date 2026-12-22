# A coarse grid, for speed.
coarse <- list(dx_cm = 0.04, dy_cm = 0.04, dt_s = 0.4, fit_vc_cm_hr = c(5, 15, 25, 40))

test_that("the model gives the true velocity with no wound or needles", {
  st <- wound_model_settings(list(dx_cm = 0.02, dy_cm = 0.02, dt_s = 0.5))
  vh <- simulate_wound_vh(c(0, 10, 40, -10), wound_cm = 0, spacing_cm = 0.5,
                          needle_diameter_cm = 0, settings = st)
  expect_equal(vh, c(0, 10, 40, -10), tolerance = 2e-3)
})

test_that("a wider wound makes the probes under-read more", {
  st <- wound_model_settings(list(dx_cm = 0.02, dy_cm = 0.02, dt_s = 0.5))
  vh <- vapply(c(0.17, 0.24, 0.30), function(w) {
    simulate_wound_vh(20, wound_cm = w, spacing_cm = 0.5, settings = st)
  }, numeric(1))
  expect_true(all(vh < 20))
  expect_true(all(diff(vh) < 0))
})

test_that("the model reproduces a published value at full resolution", {
  skip_on_cran()
  st <- wound_model_settings(list(fit_vc_cm_hr = c(5, 15, 25, 40)))
  tbl <- suppressMessages(model_wound_coefficients(
    5, needle_diameter = 1.3, wound_diameters = 0.20,
    model_settings = list(fit_vc_cm_hr = st$fit_vc_cm_hr)
  ))
  published <- wound_coefficients_5mm
  expect_equal(tbl$B_linear, published$B_linear[published$wound_diameter_cm == 0.20],
               tolerance = 0.02)
})

test_that("fit_wound_coefficients() recovers known coefficients", {
  vh <- c(1, 5, 10, 20, 30, 40)
  fit <- fit_wound_coefficients(vh, 1.8 * vh - 0.002 * vh^2 + 0.0003 * vh^3)
  expect_equal(c(fit$b, fit$c, fit$d), c(1.8, -0.002, 0.0003), tolerance = 1e-8)
})

test_that("model_wound_coefficients() makes a table for any symmetrical probe", {
  expect_message(
    tbl <- model_wound_coefficients(7.5, wound_diameters = c(0.24, 0.2),
                                    model_settings = coarse),
    "8 runs \\(2 wound widths x 4 velocities\\)"
  )
  expect_named(tbl, coefficient_columns())
  expect_equal(tbl$wound_diameter_cm, c(0.2, 0.24))
  expect_equal(unique(tbl$spacing_mm), 7.5)
  expect_equal(unique(tbl$needle_diameter_mm), 1.3)
  expect_lt(tbl$B_linear[1], tbl$B_linear[2])
  # Changed settings are named in every row.
  expect_match(tbl$source, "dx_cm = 0.04; dy_cm = 0.04; dt_s = 0.4; fit_vc_cm_hr = 5 15 25 40",
               fixed = TRUE)
  # Even a coarse run lands close to the shipped coefficients.
  shipped <- wound_coefficients(7.5, 1.3)
  expect_equal(tbl$B_linear[2], shipped$B_linear[shipped$wound_diameter_cm == 0.24],
               tolerance = 0.03)

  thick <- suppressMessages(model_wound_coefficients(9, needle_diameter = 3.8,
                                                     model_settings = coarse))
  expect_equal(thick$wound_diameter_cm, c(0.38, 0.39, 0.40))
})

test_that("model_wound_coefficients() checks its inputs", {
  expect_error(model_wound_coefficients(5, needle_diameter = 5), "needles overlap")
  expect_error(model_wound_coefficients(5, window = c(1, 100)), "`window`")
  expect_error(model_wound_coefficients(5, wound_diameters = 0.1),
               "at least as wide as the needles")
  expect_error(model_wound_coefficients(5, model_settings = list(grid = 1)),
               "Unknown `model_settings`: grid")
  expect_error(model_wound_coefficients(5, model_settings = list(fit_vc_cm_hr = c(5, 10))),
               "at least four")
  expect_error(model_wound_coefficients(5, cores = 0), "`cores`")
  expect_error(model_wound_coefficients(-5), "`spacing`")
})
