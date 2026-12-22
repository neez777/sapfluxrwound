# Coefficients ready to use: from the shipped grid when it covers the probe,
# otherwise from the model; and the file that takes them to sapfluxr.

#' Wound correction coefficients for a probe
#'
#' Gives the coefficients that correct heat ratio method velocities for the
#' wound around the needles. Probes with 6.5 to 10 mm needle spacing, 1.0 to
#' 2.0 mm needles and a 2 s pulse are covered by coefficients shipped with the
#' package and are returned at once, interpolated to the exact geometry. For
#' any other symmetrical probe the numerical model is run with
#' [model_wound_coefficients()], which is slow (about 50 minutes on one core
#' for 1.3 mm needles).
#'
#' Save the result with [save_wound_coefficients()] and give the file to
#' sapfluxr.
#'
#' @inheritParams model_wound_coefficients
#' @param cores Number of R processes used if the model has to be run.
#'
#' @return A data frame with one row per wound width, from the needle diameter
#'   (a wound no wider than the drilled hole) to 0.40 cm:
#'   \describe{
#'     \item{spacing_mm}{Heater to sensor needle distance, mm}
#'     \item{needle_diameter_mm}{Needle diameter, mm}
#'     \item{pulse_s}{Heat pulse duration, s}
#'     \item{wound_diameter_cm}{Wound width, cm}
#'     \item{b, c, d}{Coefficients of `Vc = b Vh + c Vh^2 + d Vh^3`}
#'     \item{B_linear}{Coefficient of `Vc = B Vh`}
#'     \item{r_squared}{Fit of the linear equation}
#'     \item{source}{The sapfluxrwound version, and any settings that differ
#'       from the defaults}
#'   }
#' @seealso [model_wound_coefficients()], [save_wound_coefficients()]
#' @export
#'
#' @examples
#' # Covered by the shipped coefficients, so there is nothing to wait for
#' coefs <- wound_coefficients(spacing = 7, needle_diameter = 1.3)
#' head(coefs)
wound_coefficients <- function(spacing, needle_diameter = 1.3, pulse_duration = 2,
                               cores = 1) {
  spacing <- positive_number(spacing, "spacing")
  needle_diameter <- positive_number(needle_diameter, "needle_diameter")
  pulse_duration <- positive_number(pulse_duration, "pulse_duration")
  g <- shipped_grid()
  inside <- function(v, range) v >= range[1] - 1e-9 && v <= range[2] + 1e-9
  if (inside(spacing, range(g$spacing_mm)) &&
      inside(needle_diameter, range(g$needle_diameter_mm)) &&
      any(abs(g$pulse_s - pulse_duration) < 1e-9)) {
    return(shipped_coefficients(spacing, needle_diameter, g))
  }
  message("The shipped coefficients don't cover this probe, so the model will run.")
  model_wound_coefficients(spacing, needle_diameter, pulse_duration, cores = cores)
}

#' Save wound coefficients for sapfluxr
#'
#' Writes a CSV text file that sapfluxr reads with
#' `correct_wound(x, coefficients = "<file>")`. It can also be opened in a
#' spreadsheet. The lines at the top starting with `#` say what the file is.
#'
#' @param coefficients A data frame from [wound_coefficients()] or
#'   [model_wound_coefficients()]. Tables for several probes can go in one
#'   file: combine them with [rbind()] first.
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
  numbers <- vapply(coefficients[setdiff(cols, "source")], function(v) {
    is.numeric(v) && all(is.finite(v))
  }, logical(1))
  if (!all(numbers)) {
    stop("These columns of `coefficients` must be numbers with none missing: ",
         paste(names(numbers)[!numbers], collapse = ", "), ".", call. = FALSE)
  }
  key <- c("spacing_mm", "needle_diameter_mm", "pulse_s", "wound_diameter_cm")
  if (anyDuplicated(coefficients[key]) > 0L) {
    stop("`coefficients` has more than one row for the same probe and wound width.",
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
  c("spacing_mm", "needle_diameter_mm", "pulse_s", "wound_diameter_cm",
    "b", "c", "d", "B_linear", "r_squared", "source")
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
#' @param spacing_mm,needle_mm Probe geometry, mm, within the grid.
#' @param g The grid, from `shipped_grid()`.
#' @return Data frame, as from [wound_coefficients()].
#' @keywords internal
#' @noRd
shipped_coefficients <- function(spacing_mm, needle_mm, g = shipped_grid()) {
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
             pulse_s = g$pulse_s[1], wound_diameter_cm = widths, total,
             source = coefficient_source())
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
