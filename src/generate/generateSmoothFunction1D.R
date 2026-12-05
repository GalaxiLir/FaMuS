#' Generate a smooth one-dimensional function
#'
#' Generates the values of a smooth function on a numerical grid,
#' using a selected functional family.
#'
#' @param x Numeric vector defining the evaluation grid.
#' @param family Functional family: "fourier", "exponential",
#'   "spline", "localized" or "polynomial".
#' @param parameters Named list of parameters. Accepted parameters depend
#'   on the selected family:
#'   \describe{
#'     \item{Fourier}{`intercept` (scalar), `amplitude` (vector),
#'     `frequency` (vector), `phase` (vector) and `period` (scalar).
#'     The number of harmonics is determined by the parameter-vector
#'     lengths. Scalar values are reused across harmonics.}
#'     \item{Exponential}{`intercept` (scalar), `amplitude` (vector)
#'     and `rate` (vector). Each pair defines an exponential term.
#'     Scalar values are reused across terms.}
#'     \item{Spline}{`knots` and `knot_values`: numeric vectors of
#'     identical length, with at least three points.}
#'     \item{Localized}{`intercept` (scalar), `amplitude` (vector),
#'     `center` (vector) and `width` (vector). Each combination defines
#'     a Gaussian-shaped localized component. Scalar values are reused.}
#'     \item{Polynomial}{`coefficients`: numeric vector containing the
#'     coefficients in increasing order of polynomial degree.}
#'   }
#'
#' @return A list containing:
#'   \describe{
#'     \item{x}{Evaluation grid.}
#'     \item{values}{Generated function values.}
#'     \item{family}{Selected functional family.}
#'     \item{parameters}{Parameters used for generation.}
#'     \item{formula}{Theoretical expression of the function.}
#'   }
#'
#' @examples
#' x <- seq(1, 365)
#'
#' # Fourier: two harmonics
#' f_fourier <- generateSmoothFunction1D(
#'   x, family = "fourier",
#'   parameters = list(
#'     amplitude = c(2, 0.5),
#'     frequency = c(1, 2)
#'   )
#' )
#'
#' # Exponential: two exponential terms
#' f_exponential <- generateSmoothFunction1D(
#'   x, family = "exponential",
#'   parameters = list(
#'     amplitude = c(1, 0.5),
#'     rate = c(-2, 3)
#'   )
#' )
#'
#' # Natural cubic spline: four knots
#' f_spline <- generateSmoothFunction1D(
#'   x, family = "spline",
#'   parameters = list(
#'     knots = c(1, 100, 220, 365),
#'     knot_values = c(0, 1, -0.5, 0)
#'   )
#' )
#'
#' # Localized: two Gaussian-shaped components
#' f_localized <- generateSmoothFunction1D(
#'   x, family = "localized",
#'   parameters = list(
#'     amplitude = c(1, -0.5),
#'     center = c(0.3, 0.75),
#'     width = c(0.08, 0.12)
#'   )
#' )
#'
#' # Polynomial: degree three
#' f_polynomial <- generateSmoothFunction1D(
#'   x, family = "polynomial",
#'   parameters = list(
#'     coefficients = c(1, 2, -3, 0.5)
#'   )
#' )
#'
#' @export


generateSmoothFunction1D <- function(
    x,
    family = c("fourier", "exponential", "spline",
               "localized", "polynomial"),
    parameters = list(),
    normalize_x = T
){
  
  family <- match.arg(family)#accepts a partial correspondance
  
  # Check the evaluation grid
  if (!is.numeric(x) || length(x) < 2L ||
      any(!is.finite(x)) || length(unique(x)) < 2L) {
    stop("`x` must contain at least two distinct finite numeric values.",
         call. = FALSE)
  }
  
  if (!is.list(parameters)) {
    stop("`parameters` must be a named list.", call. = FALSE)
  }
  
  # Retrieve and validate numerical parameters. provide a default
  get_param <- function(name, default) {
    value <- parameters[[name]]
    if (is.null(value)) value <- default
    
    if (!is.numeric(value) || length(value) < 1L ||
        any(!is.finite(value))) {
      stop(sprintf("Invalid parameter: `%s`.", name),
           call. = FALSE)
    }
    
    as.numeric(value)
  }
  
  # Standardized grid, used by some families
  if (!is.logical(normalize_x) ||
      length(normalize_x) != 1L ||
      is.na(normalize_x)) {
    stop("`normalize_x` must be TRUE or FALSE.", call. = FALSE)
  }
  
  u <- if (normalize_x) {
    (x - min(x)) / diff(range(x))
  } else {
    x
  }
  
  # Generate function according to the selected family
  if (family == "fourier") {
    
    amplitude <- get_param("amplitude", 1)
    frequency <- get_param("frequency", 1)
    phase <- get_param("phase", 0)
    intercept <- get_param("intercept", 0)
    period <- get_param("period", diff(range(x)) + 1)
    
    n <- max(length(amplitude), length(frequency), length(phase))
    
    if (!all(c(length(amplitude), length(frequency),
               length(phase)) %in% c(1L, n)) ||
        length(intercept) != 1L || length(period) != 1L ||
        period <= 0) {
      stop("Incompatible Fourier parameters.", call. = FALSE)
    }
    
    amplitude <- rep_len(amplitude, n)
    frequency <- rep_len(frequency, n)
    phase <- rep_len(phase, n)
    
    values <- rep(intercept, length(x))
    
    for (k in seq_len(n)) {
      values <- values + amplitude[k] *
        cos(2 * pi * frequency[k] * (x - min(x)) / period +
              phase[k])
    }
    
    parameters <- list(
      intercept = intercept,
      amplitude = amplitude,
      frequency = frequency,
      phase = phase,
      period = period
    )
    
    formula <- "a + sum(A_k cos(2*pi*f_k*(x-x_min)/period + phase_k))"
    
  } else if (family == "exponential") {
    
    intercept <- get_param("intercept", 0)
    amplitude <- get_param("amplitude", 1)
    rate <- get_param("rate", 1)
    
    if (any(lengths(list(intercept, amplitude, rate)) != 1L)) {
      stop("Exponential parameters must be scalars.", call. = FALSE)
    }
    
    values <- intercept + amplitude * exp(rate * u)
    
    parameters <- list(
      intercept = intercept,
      amplitude = amplitude,
      rate = rate
    )
    
    formula <- "a + A exp(rate * u)"
    
  } else if (family == "polynomial") {
    
    coefficients <- get_param("coefficients", c(0, 1))
    
    values <- vapply(
      u,
      function(z) sum(coefficients * z^(seq_along(coefficients) - 1L)),
      numeric(1L)
    )
    
    parameters <- list(coefficients = coefficients)
    
    formula <- "sum(beta_k * u^(k-1))"
    
  } else if (family == "localized") {
    
    amplitude <- get_param("amplitude", 1)
    center <- get_param("center", 0.5)
    width <- get_param("width", 0.1)
    intercept <- get_param("intercept", 0)
    
    n <- max(length(amplitude), length(center), length(width))
    
    if (!all(c(length(amplitude), length(center),
               length(width)) %in% c(1L, n)) ||
        any(width <= 0) || length(intercept) != 1L) {
      stop("Incompatible localized-function parameters.",
           call. = FALSE)
    }
    
    amplitude <- rep_len(amplitude, n)
    center <- rep_len(center, n)
    width <- rep_len(width, n)
    
    values <- rep(intercept, length(x))
    
    for (k in seq_len(n)) {
      values <- values + amplitude[k] *
        exp(-0.5 * ((u - center[k]) / width[k])^2)
    }
    
    parameters <- list(
      intercept = intercept,
      amplitude = amplitude,
      center = center,
      width = width
    )
    
    formula <- "a + sum(A_k exp(-0.5*((u-center_k)/width_k)^2))"
    
  } else if (family == "spline") {
    
    knots <- get_param(
      "knots",
      seq(min(x), max(x), length.out = 4L)
    )
    
    knot_values <- get_param(
      "knot_values",
      c(0, 1, -0.5, 0)
    )
    
    if (length(knots) < 3L ||
        length(knots) != length(knot_values) ||
        any(diff(knots) <= 0)) {
      stop("Spline knots must be increasing and match knot_values.",
           call. = FALSE)
    }
    
    spline_function <- stats::splinefun(
      knots, knot_values, method = "natural"
    )
    
    values <- spline_function(x)
    
    parameters <- list(
      knots = knots,
      knot_values = knot_values
    )
    
    formula <- "Natural cubic spline"
    
  }
  
  list(
    x = x,
    values = as.numeric(values),
    family = family,
    parameters = parameters,
    formula = formula
  )
}