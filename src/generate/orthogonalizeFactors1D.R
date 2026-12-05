#' Orthogonalize one-dimensional factors
#'
#' @param factors List of numeric vectors of equal length.
#' @param center If TRUE, center each factor before orthogonalization.
#' @return A list of orthogonalized factors.
#' @export

orthogonalizeFactors1D <- function(factors, center = FALSE) {
  
  if (!is.list(factors) || length(factors) == 0L) {
    stop("`factors` must be a non-empty list.", call. = FALSE)
  }
  
  valid <- vapply(
    factors,
    function(x) is.numeric(x) && is.null(dim(x)) &&
      length(x) >= 2L && all(is.finite(x)),
    logical(1L)
  )
  
  if (!all(valid) || length(unique(lengths(factors))) != 1L) {
    stop("Factors must be finite numeric vectors of equal length.",
         call. = FALSE)
  }
  
  X <- do.call(cbind, factors)
  
  if (center) {
    X <- scale(X, center = TRUE, scale = FALSE)
  }
  
  K <- ncol(X)
  Q <- matrix(0, nrow(X), K)
  norms <- sqrt(colSums(X^2))
  
  for (k in seq_len(K)) {
    
    v <- X[, k]
    
    if (norms[k] <= .Machine$double.eps) {
      stop("A factor has zero variance or norm.", call. = FALSE)
    }
    
    if (k > 1L) {
      for (j in seq_len(k - 1L)) {
        v <- v - sum(v * Q[, j]) * Q[, j]
      }
    }
    
    residual_norm <- sqrt(sum(v^2))
    
    if (residual_norm <= sqrt(.Machine$double.eps) * norms[k]) {
      stop("Factors are linearly dependent.", call. = FALSE)
    }
    
    Q[, k] <- v / residual_norm
  }
  
  result <- lapply(seq_len(K), function(k) {
    Q[, k] * norms[k]
  })
  
  names(result) <- names(factors)
  result
}