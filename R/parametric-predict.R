# Predict in standardized coordinates to avoid cancellation after
# converting offsets and coefficients back to original units.
.parametric_predict <- function(fit, z = NULL, times = NULL, probs = NULL) {
  if (!identical(fit$status, "ok")) stop("Predictions require a regular fit.")
  problem <- fit$problem
  p <- ncol(problem$z)
  if (is.null(z)) {
    if (p) stop("Supply covariate profiles.")
    z <- matrix(numeric(), 1L, 0L)
  }
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z) || ncol(z) != p ||
      any(!is.finite(z)) || (p && !is.null(colnames(z)) &&
                            !identical(colnames(z), colnames(problem$z)))) stop("Invalid prediction design.")
  numeric_values <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x)) && !anyNA(x)
  if (!is.null(times) && (!numeric_values(times) || any(times < 0))) stop("Invalid times.")
  if (!is.null(probs) && (!numeric_values(probs) || any(probs < 0 | probs > 1))) stop("Invalid probabilities.")
  times <- as.numeric(times)
  probs <- as.numeric(probs)
  unit <- sweep(z, 2L, problem$magnitude, "/")
  x <- cbind(rep(1, nrow(z)), sweep(sweep(unit, 2L, problem$center, "-"), 2L, problem$spread, "/"))
  mu <- drop(x %*% fit$working$theta[seq_len(ncol(x))])
  if (any(!is.finite(mu))) stop("Prediction location outside numeric range.")
  if (.parametric_is_symmetric(fit$family)) {
    return(.parametric_symmetric_distribution(fit, mu, times, probs))
  }
  k <- fit$shape
  .parametric_weibull_distribution(mu, k, fit$sigma, times, probs)
}
