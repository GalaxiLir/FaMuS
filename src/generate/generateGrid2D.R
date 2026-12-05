#' Generate a regular year-by-day grid
#'
#' Create a regular grid representing several synthetic years, with the same
#' number of days in each year. The returned rows are ordered chronologically:
#' years first, with days varying fastest within each year.
#'
#' @details
#' The `year` column stores the calendar-year label, while `year_index`
#' provides a consecutive numeric index suitable for modelling a slowly
#' varying temporal effect such as `g(year_index)`. The `day` column identifies
#' the position within each year and can be used to model seasonality, for
#' example with `f(day)` or `h(day)`.
#'
#' `absolute_day` is a continuous index across year boundaries. It is useful
#' for simulating serially dependent processes (such as ARMA, GARCH or ARFIMA)
#' without restarting the process at the beginning of each year.
#'
#' Since days vary fastest, a vector stored in the returned row order can be
#' reshaped into a matrix with years in rows and days in columns using
#' `matrix(x, nrow = n_years, ncol = n_days, byrow = TRUE)`. This convention
#' keeps the long-format and matrix representations consistent, which is
#' important for subsequent matrix-based methods such as SVD.
#'
#' This first version uses a regular calendar with the same number of days in
#' every year; leap years are not represented.
#'
#' @param n_years Positive integer giving the number of synthetic years.
#' @param n_days Positive integer giving the number of days per synthetic year.
#'   Defaults to 365.
#' @param first_year Integer label assigned to the first synthetic year.
#'
#' @return A data frame with one row per year-day combination and four columns:
#'   \describe{
#'     \item{`year`}{Calendar-year label.}
#'     \item{`year_index`}{Consecutive index of the year, from 1 to `n_years`.}
#'     \item{`day`}{Day index within each year, from 1 to `n_days`.}
#'     \item{`absolute_day`}{Consecutive day index across all years, from 1 to
#'     `n_years * n_days`.}
#'   }
#'
#' @examples
#' grid <- generateGrid2D(n_years = 3, n_days = 365, first_year = 2001)
#' head(grid)
#' tail(grid)
#'
#' # Convert a vector in grid order to a year-by-day matrix
#' values <- seq_len(nrow(grid))
#' Y <- matrix(values, nrow = 3, ncol = 365, byrow = TRUE)
#'
#' @export
generateGrid2D <- function(n_years, n_days = 365L, first_year = 1L) {

  check_integer_scalar <- function(x, arg, min_value) {
    valid <- is.numeric(x) &&
      length(x) == 1L &&
      !is.na(x) &&
      is.finite(x) &&
      x == floor(x) &&
      x >= min_value &&
      x <= .Machine$integer.max
    
    if (!valid) {
      stop(
        sprintf("`%s` must be a single finite integer >= %s.", arg, min_value),
        call. = FALSE
      )
    }
    
    as.integer(x)
  }
  
  n_years <- check_integer_scalar(n_years, "n_years", 1)
  n_days <- check_integer_scalar(n_days, "n_days", 1)
  first_year <- check_integer_scalar(first_year, "first_year", -.Machine$integer.max)
  
  last_year <- as.double(first_year) + as.double(n_years) - 1
  if (last_year > .Machine$integer.max) {
    stop("`first_year + n_years - 1` exceeds the integer range.", call. = FALSE)
  }
  
  n_total <- as.double(n_years) * as.double(n_days)
  if (n_total > .Machine$integer.max) {
    stop("The requested grid is too large for this implementation.", call. = FALSE)
  }
  
  grid <- expand.grid(
    day = seq_len(n_days),
    year_index = seq_len(n_years),
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )
  
  grid$year <- first_year + grid$year_index - 1L
  grid$absolute_day <- seq_len(as.integer(n_total))
  grid <- grid[c("year", "year_index", "day", "absolute_day")]
  rownames(grid) <- NULL
  class(grid) <- c("synthetic_grid_2d", "data.frame")
  
  grid
}
