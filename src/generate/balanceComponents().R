#' Balance the variance of signal components
#'
#' Adjusts the individual variance of each component while preserving
#' its mean and shape.
#'
#' @param components Named list of numeric matrices with identical dimensions.
#' @param proportions Positive numeric vector summing to one.
#'
#' @return A list containing adjusted components, their sum,
#'   scaling factors, achieved proportions and correlations.
#'
#' @examples
#' grid <- generateGrid2D(10, 36)
#'
#' # Example components obtained from generateLowRankSignal()
#' # balanced <- balanceComponents(signal$components, c(0.7, 0.3))
#'
#' @export

balanceComponents <- function(components, proportions) {
  
  if (!is.list(components) || length(components) == 0L) {
    stop("`components` must be a non-empty list.", call. = FALSE)
  }
  
  dimensions <- dim(components[[1]])
  
  for (component in components) {
    if (!is.matrix(component) ||
        !is.numeric(component) ||
        !identical(dim(component), dimensions) ||
        any(!is.finite(component))) {
      stop("Components must be finite numeric matrices of identical dimensions.",
           call. = FALSE)
    }
  }
  
  K <- length(components)
  
  if (!is.numeric(proportions) ||
      length(proportions) != K ||
      any(!is.finite(proportions)) ||
      any(proportions <= 0) ||
      abs(sum(proportions) - 1) > 1e-8) {
    stop("`proportions` must be positive and sum to one.",
         call. = FALSE)
  }
  
  # Individual component variances
  variances <- vapply(
    components,
    function(x) stats::var(as.vector(x)),
    numeric(1L)
  )
  
  if (any(variances <= 0)) {
    stop("All components must have positive variance.",
         call. = FALSE)
  }
  
  # Scaling factors
  target_variances <- proportions * sum(variances)
  scales <- sqrt(target_variances / variances)
  
  # Balance components while preserving their means
  balanced <- lapply(seq_len(K), function(k) {
    x <- components[[k]]
    mean(x) + scales[k] * (x - mean(x))
  })
  
  names(balanced) <- names(components)
  
  # Sum of balanced components
  signal <- Reduce("+", balanced)
  
  # Achieved proportions
  achieved_variances <- vapply(
    balanced,
    function(x) stats::var(as.vector(x)),
    numeric(1L)
  )
  
  achieved_proportions <- achieved_variances /
    sum(achieved_variances)
  
  # Correlations between components
  component_vectors <- do.call(
    cbind,
    lapply(balanced, function(x) as.vector(x - mean(x)))
  )
  
  correlations <- stats::cor(component_vectors)
  
  list(
    components = balanced,
    signal = signal,
    scales = scales,
    proportions = achieved_proportions,
    correlations = correlations,
    signal_variance = stats::var(as.vector(signal))
  )
}