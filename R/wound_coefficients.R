# Coefficients ready to use: from the published tables or the shipped grid when
# they cover the probe, adjusted to the wood's thermal diffusivity, otherwise
# from the model; and the file that takes them to sapfluxr.

# Thermal diffusivities (cm^2/s) that the ready-made coefficients are adjusted
# to. Outside these the adjustment hasn't been checked, so the model runs.
adjusted_diffusivity_range <- c(0.0014, 0.0040)

# Thermal diffusivities (cm^2/s) accepted at all: anything outside is almost
# certainly in other units. sapfluxr's tree settings warn at the same limits.
accepted_diffusivity_range <- c(0.001, 0.01)

# Exponents of equation S9 of the wound article, fitted to full model runs:
# c and d are multiplied by sqrt(k0 / k) raised to these.
adjust_c_exponent <- 2.6
adjust_d_exponent <- 4.8

#' Wound correction coefficients for a probe
#'
#' Gives the coefficients that correct heat ratio method velocities for the
#' wound around the needles, in wood with a given thermal diffusivity. Two sets
#' come with the package, both for a 2 s pulse, and are returned at once:
#'
#' * for 5 and 6 mm needle spacing with 1.3 mm needles, the tables published by
#'   Burgess et al. (2001), for wounds of 1.7 to 3.0 mm;
#' * for 6.5 to 10 mm spacing with 1.0 to 2.0 mm needles, modelled
#'   coefficients, interpolated to the probe's exact size.
#'
#' For any other symmetrical probe the numerical model is run with
#' [model_wound_coefficients()], which is slow (about 30 minutes on one core
#' for 1.3 mm needles).
#'
#' Save the result with [save_wound_coefficients()] and give the file to
#' sapfluxr.
#'
#' @section Thermal diffusivity:
#' Use the `diffusivity` that the velocities were calculated with: the
#' coefficients are only right for that one.
#'
#' The coefficients that come with the package are for 0.0025 cm^2/s. For any
#' other value from 0.0014 to 0.0040 they are adjusted, without running the
#' model. With \eqn{\lambda = \sqrt{0.0025 / k}}, `B_linear` and `b` are raised
#' to the power \eqn{\lambda}, `c` is multiplied by \eqn{\lambda^{2.6}} and `d`
#' by \eqn{\lambda^{4.8}}. From 0.0020 to 0.0035, the corrected velocity is
#' within about 2% of a full model run with the linear equation, and 3% with
#' the cubic one. Outside 0.0014 to 0.0040 the model is run instead.
#'
#' @inheritParams model_wound_coefficients
#' @param diffusivity Thermal diffusivity of the wood, cm^2/s. Sapwood is
#'   usually 0.0015 to 0.0035.
#' @param cores Number of R processes used if the model has to be run.
#'
#' @return A data frame with one row per wound width. Widths run from the
#'   needle diameter (a wound no wider than the drilled hole) to 0.40 cm, or
#'   from 0.17 to 0.30 cm for the published tables:
#'   \describe{
#'     \item{spacing_mm}{Heater to sensor needle distance, mm}
#'     \item{needle_diameter_mm}{Needle diameter, mm}
#'     \item{pulse_s}{Heat pulse duration, s}
#'     \item{diffusivity_cm2_s}{Thermal diffusivity of the wood, cm^2/s}
#'     \item{wound_diameter_cm}{Wound width, cm}
#'     \item{b, c, d}{Coefficients of `Vc = b Vh + c Vh^2 + d Vh^3`}
#'     \item{B_linear}{Coefficient of `Vc = B Vh`}
#'     \item{r_squared}{Fit of the linear equation. `NA` for adjusted
#'       coefficients, which weren't fitted themselves}
#'     \item{source}{The published table or sapfluxrwound version they came
#'       from, any settings that differ from the defaults, and whether they
#'       were adjusted}
#'   }
#'
#' @references
#' Burgess S.S.O., Adams M.A., Turner N.C., Beverly C.R., Ong C.K., Khan A.A.H.
#'   & Bleby T.M. (2001) An improved heat pulse method to measure low and
#'   reverse rates of sap flow in woody plants. *Tree Physiology* 21, 589-598.
#'   \doi{10.1093/treephys/21.9.589}
#'
#' @seealso [model_wound_coefficients()], [save_wound_coefficients()]
#' @export
#'
#' @examples
#' # Covered by the shipped coefficients, so there is nothing to wait for
#' coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3)
#' head(coefs)
#'
#' # The same probe in wood with a lower thermal diffusivity
#' head(wound_coefficients(spacing = 7, needle_diameter = 1.3, diffusivity = 0.0020))
wound_coefficients <- function(spacing, needle_diameter = 1.3, pulse_duration = 2,
                               diffusivity = 0.0025, cores = 1) {
  spacing <- positive_number(spacing, "spacing")
  needle_diameter <- positive_number(needle_diameter, "needle_diameter")
  pulse_duration <- positive_number(pulse_duration, "pulse_duration")
  diffusivity <- positive_number(diffusivity, "diffusivity")
  if (!within_range(diffusivity, accepted_diffusivity_range)) {
    stop("`diffusivity` is ", format(diffusivity), ", but it must be in cm^2/s: ",
         "sapwood is usually 0.0015 to 0.0035.", call. = FALSE)
  }

  ready <- published_coefficients(spacing, needle_diameter, pulse_duration)
  if (is.null(ready)) {
    ready <- shipped_coefficients(spacing, needle_diameter, pulse_duration)
  }
  if (!is.null(ready) && within_range(diffusivity, adjusted_diffusivity_range)) {
    return(adjust_diffusivity(ready, diffusivity))
  }
  if (is.null(ready)) {
    message("The shipped coefficients don't cover this probe, so the model will run.")
  } else {
    message(sprintf(
      paste0("The shipped coefficients are only adjusted to thermal diffusivities of ",
             "%.4f to %.4f cm^2/s, so the model will run."),
      adjusted_diffusivity_range[1], adjusted_diffusivity_range[2]
    ))
  }
  model_wound_coefficients(spacing, needle_diameter, pulse_duration, cores = cores,
                           model_settings = list(diffusivity_cm2_s = diffusivity))
}

#' Save wound coefficients for sapfluxr
#'
#' Writes a CSV text file that sapfluxr reads with
#' `correct_wound(x, coefficients = "<file>")`. It can also be opened in a
#' spreadsheet. The lines at the top starting with `#` say what the file is.
#'
#' @param coefficients A data frame from [wound_coefficients()] or
#'   [model_wound_coefficients()]. Tables for several probes can go in one
#'   file: combine them with [rbind()] first. Tables for one probe at different
#'   thermal diffusivities need a file each.
#' @param file Path of the file to write, ending in `.csv`.
#' @param overwrite Whether to replace a file that already exists.
#'
#' @return `file`, invisibly.
#' @seealso [wound_coefficients()]
#' @export
#'
#' @examples
#' coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3)
#' file <- tempfile(fileext = ".csv")
#' save_wound_coefficients(coefs, file)
#' head(read.csv(file, comment.char = "#"))
save_wound_coefficients <- function(coefficients, file, overwrite = FALSE) {
  cols <- coefficient_columns()
  if (!is.data.frame(coefficients) || nrow(coefficients) == 0L) {
    stop("`coefficients` must be a table from wound_coefficients() or ",
         "model_wound_coefficients().", call. = FALSE)
  }
  missing <- setdiff(cols, names(coefficients))
  if (length(missing) > 0L) {
    stop("The `coefficients` table has no ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }
  # Adjusted coefficients have no r_squared; sapfluxr doesn't use it.
  numbers <- vapply(setdiff(cols, "source"), function(name) {
    v <- coefficients[[name]]
    if (name == "r_squared") v <- v[!is.na(v)]
    length(v) == 0L || (is.numeric(v) && all(is.finite(v)))
  }, logical(1))
  if (!all(numbers)) {
    stop("These columns of `coefficients` must be numbers with none missing: ",
         paste(names(numbers)[!numbers], collapse = ", "), ".", call. = FALSE)
  }
  key <- c("spacing_mm", "needle_diameter_mm", "pulse_s", "wound_diameter_cm")
  if (anyDuplicated(coefficients[key]) > 0L) {
    stop("`coefficients` has more than one row for the same probe and wound width. ",
         "Save coefficients for different thermal diffusivities in separate files.",
         call. = FALSE)
  }
  if (!is.character(file) || length(file) != 1L || is.na(file) ||
      !grepl("\\.csv$", file, ignore.case = TRUE)) {
    stop("`file` must be the path of a .csv file.", call. = FALSE)
  }
  if (file.exists(file) && !isTRUE(overwrite)) {
    stop("\"", file, "\" already exists. Use another name, or overwrite = TRUE.",
         call. = FALSE)
  }

  header <- c(
    "# Wound correction coefficients for heat ratio method sap flow probes",
    paste0("# Saved by sapfluxrwound ", utils::packageVersion("sapfluxrwound"),
           " on ", format(Sys.Date(), "%Y-%m-%d")),
    paste0("# Thermal diffusivity of the wood: ",
           paste(format_each(unique(coefficients$diffusivity_cm2_s)), collapse = " and "),
           " cm^2/s"),
    "# In sapfluxr: correct_wound(x, coefficients = \"<this file>\")"
  )
  con <- file(file, open = "w", encoding = "UTF-8")
  on.exit(close(con))
  writeLines(header, con)
  utils::write.csv(coefficients[cols], con, row.names = FALSE)
  invisible(file)
}

#' Columns of a coefficient table
#'
#' @return Character vector.
#' @keywords internal
#' @noRd
coefficient_columns <- function() {
  c("spacing_mm", "needle_diameter_mm", "pulse_s", "diffusivity_cm2_s",
    "wound_diameter_cm", "b", "c", "d", "B_linear", "r_squared", "source")
}

#' Whether a number is within a range, ends included
#'
#' @param v Single number.
#' @param range Smallest and largest value.
#' @return `TRUE` or `FALSE`.
#' @keywords internal
#' @noRd
within_range <- function(v, range) {
  v >= range[1] - 1e-9 && v <= range[2] + 1e-9
}

#' Format numbers one at a time, so they don't share decimal places
#'
#' @param v Numeric vector.
#' @return Character vector.
#' @keywords internal
#' @noRd
format_each <- function(v) vapply(v, format, character(1))

#' Coefficients adjusted to another thermal diffusivity
#'
#' With `lambda = sqrt(k0 / k)`, `B = B0^lambda` and `b = b0^lambda` (equation 7
#' of the wound article), `c = lambda^2.6 c0` and `d = lambda^4.8 d0` (equation
#' S9). The power goes on `B` and `b` themselves, but `c` and `d` are multiplied.
#'
#' @param tbl Coefficients for the default diffusivity, from
#'   `published_coefficients()` or `shipped_coefficients()`.
#' @param diffusivity Thermal diffusivity wanted, cm^2/s.
#' @return `tbl` for `diffusivity`. Unchanged when it is already for it.
#' @keywords internal
#' @noRd
adjust_diffusivity <- function(tbl, diffusivity) {
  k0 <- wound_model_settings()$diffusivity_cm2_s
  if (abs(diffusivity - k0) < 1e-9) return(tbl)
  lambda <- sqrt(k0 / diffusivity)
  tbl$b <- tbl$b^lambda
  tbl$c <- lambda^adjust_c_exponent * tbl$c
  tbl$d <- lambda^adjust_d_exponent * tbl$d
  tbl$B_linear <- tbl$B_linear^lambda
  # That fit was at the other diffusivity.
  tbl$r_squared <- NA_real_
  tbl$diffusivity_cm2_s <- diffusivity
  version <- coefficient_source()
  tbl$source <- paste0(ifelse(tbl$source == version, "", paste0(tbl$source, "; ")), version,
                       " (diffusivity_cm2_s = ", format(diffusivity), ", adjusted)")
  tbl
}

#' The published coefficients for a probe
#'
#' Used for the probes sapfluxr uses them for: within 0.05 mm of 5 or 6 mm
#' spacing and 0.2 mm of 1.3 mm needles.
#'
#' @param spacing_mm,needle_mm Probe geometry, mm.
#' @param pulse_s Heat pulse duration, s.
#' @return Data frame, as from [wound_coefficients()], with the geometry the
#'   table is for. `NULL` when neither table is for the probe.
#' @keywords internal
#' @noRd
published_coefficients <- function(spacing_mm, needle_mm, pulse_s) {
  near <- function(a, b, by) abs(a - b) <= by + 1e-9
  if (!near(needle_mm, 1.3, 0.2) || !near(pulse_s, 2, 0)) return(NULL)
  if (near(spacing_mm, 5, 0.05)) {
    at <- 5
    tbl <- wound_coefficients_5mm
  } else if (near(spacing_mm, 6, 0.05)) {
    at <- 6
    tbl <- wound_coefficients_6mm
  } else {
    return(NULL)
  }
  data.frame(spacing_mm = at, needle_diameter_mm = 1.3, pulse_s = 2,
             diffusivity_cm2_s = wound_model_settings()$diffusivity_cm2_s, tbl,
             source = "Burgess et al. (2001)")
}

#' The shipped coefficient grid
#'
#' Modelled at needle spacings of 6.5 to 10 mm (0.5 mm steps) and needle
#' diameters of 1.0 to 2.0 mm (0.1 mm steps) with a 2 s pulse, for wounds from
#' the needle diameter to 0.40 cm. Made by
#' `data-raw/wound_coefficients_grid.R`.
#'
#' @return Data frame.
#' @keywords internal
#' @noRd
shipped_grid <- function() {
  utils::read.csv(system.file("extdata", "wound_coefficients_grid.csv",
                              package = "sapfluxrwound", mustWork = TRUE))
}

#' Coefficients interpolated from the shipped grid
#'
#' Bilinear between the neighbouring spacings and needle diameters. The
#' corrected velocity is linear in the coefficients, so this is the same as
#' interpolating the corrected velocities.
#'
#' @param spacing_mm,needle_mm Probe geometry, mm.
#' @param pulse_s Heat pulse duration, s.
#' @return Data frame, as from [wound_coefficients()]. `NULL` when the grid
#'   doesn't cover the probe.
#' @keywords internal
#' @noRd
shipped_coefficients <- function(spacing_mm, needle_mm, pulse_s) {
  g <- shipped_grid()
  if (!within_range(spacing_mm, range(g$spacing_mm)) ||
      !within_range(needle_mm, range(g$needle_diameter_mm)) ||
      !any(abs(g$pulse_s - pulse_s) < 1e-9)) {
    return(NULL)
  }
  corners <- function(v, grid) {
    i <- findInterval(v, grid, rightmost.closed = TRUE)
    i <- min(max(i, 1L), length(grid) - 1L)
    w <- min(max((v - grid[i]) / (grid[i + 1L] - grid[i]), 0), 1)
    keep <- c(1 - w, w) > 1e-9
    list(at = grid[c(i, i + 1L)][keep], w = c(1 - w, w)[keep])
  }
  s <- corners(spacing_mm, sort(unique(g$spacing_mm)))
  n <- corners(needle_mm, sort(unique(g$needle_diameter_mm)))

  # Wounds start at the needle, rounded up to 0.1 mm: the first width that
  # every corner has.
  first <- ceiling(round(needle_mm * 10, 6)) / 100
  widths <- round(seq(first, max(g$wound_diameter_cm), by = 0.01), 2)
  values <- c("b", "c", "d", "B_linear", "r_squared")
  total <- matrix(0, length(widths), length(values), dimnames = list(NULL, values))
  for (i in seq_along(s$at)) {
    for (j in seq_along(n$at)) {
      tbl <- g[abs(g$spacing_mm - s$at[i]) < 1e-6 &
                 abs(g$needle_diameter_mm - n$at[j]) < 1e-6, ]
      row <- match(widths, round(tbl$wound_diameter_cm, 2))
      total <- total + s$w[i] * n$w[j] * as.matrix(tbl[row, values])
    }
  }
  rownames(total) <- NULL
  data.frame(spacing_mm = spacing_mm, needle_diameter_mm = needle_mm,
             pulse_s = g$pulse_s[1],
             diffusivity_cm2_s = wound_model_settings()$diffusivity_cm2_s,
             wound_diameter_cm = widths, total, source = coefficient_source())
}

#' Where coefficients came from
#'
#' @param settings Model settings used.
#' @param window HRM window used, s.
#' @return Single string: the package and version, then any settings that
#'   differ from the defaults.
#' @keywords internal
#' @noRd
coefficient_source <- function(settings = wound_model_settings(), window = c(60, 100)) {
  defaults <- wound_model_settings()
  changed <- names(defaults)[!vapply(names(defaults), function(n) {
    isTRUE(all.equal(settings[[n]], defaults[[n]]))
  }, logical(1))]
  notes <- vapply(changed, function(n) {
    paste0(n, " = ", paste(format(settings[[n]], trim = TRUE), collapse = " "))
  }, character(1))
  if (!isTRUE(all.equal(as.numeric(window), c(60, 100)))) {
    notes <- c(notes, sprintf("window = %g to %g s", window[1], window[2]))
  }
  paste0("sapfluxrwound ", utils::packageVersion("sapfluxrwound"),
         if (length(notes) > 0L) paste0(" (", paste(notes, collapse = "; "), ")"))
}
