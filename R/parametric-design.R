# Validate interval endpoints and standardize the fixed AFT design.
.parametric_problem <- function(left, right, z = NULL) {
  numeric_vector <- function(x) is.numeric(x) && !is.complex(x) && is.null(dim(x))
  if (!numeric_vector(left) || !numeric_vector(right) ||
      !length(left) || length(left) != length(right)) {
    stop("Supply paired numeric endpoints of equal nonzero length.")
  }
  if (any(is.nan(left) | is.nan(right) | (is.na(left) & is.na(right)))) {
    stop("Invalid or jointly missing endpoints.")
  }
  left[is.na(left) | left == -Inf] <- 0
  right[is.na(right)] <- Inf
  if (any(!is.finite(left) | left < 0 | right < 0 | left > right)) {
    stop("Endpoints must be ordered in the nonnegative time domain.")
  }
  if (any(left == right)) stop("Exact events are not supported by the parametric interval model.")
  n <- length(left)
  if (is.null(z)) z <- matrix(numeric(), n, 0)
  if (!is.matrix(z) || !is.numeric(z) || is.complex(z) ||
      nrow(z) != n || any(!is.finite(z))) stop("Supply an aligned finite design matrix.")
  p <- ncol(z)
  if (is.null(colnames(z)) && p) colnames(z) <- paste0("z", seq_len(p))
  if (p && (anyNA(colnames(z)) || any(!nzchar(colnames(z))) || anyDuplicated(colnames(z)) ||
            any(colnames(z) %in% c("(Intercept)", "log_sigma")))) {
    stop("Supply unique, nonempty predictor names without reserved parameters.")
  }

  # Normalize by column magnitudes before centering to avoid overflow.
  informative <- left > 0 | is.finite(right)
  magnitude <- if (p) apply(abs(z), 2L, max) else numeric()
  magnitude[magnitude == 0] <- 1
  unit <- sweep(z, 2L, magnitude, "/")
  center <- if (any(informative)) colMeans(unit[informative, , drop = FALSE]) else rep(0, p)
  x <- sweep(unit, 2L, center, "-")
  spread <- if (any(informative)) sqrt(colMeans(x[informative, , drop = FALSE]^2)) else rep(1, p)
  spread[spread == 0] <- 1
  design <- cbind("(Intercept)" = rep(1, n), sweep(x, 2L, spread, "/"))
  colnames(design) <- c("(Intercept)", colnames(z))
  span <- if (any(informative)) svd(design[informative, , drop = FALSE], nu = 0, nv = 0)$d else numeric()
  if (length(span) != ncol(design) || min(span) <= max(span) * n * .Machine$double.eps) {
    rank_ok <- FALSE
  } else rank_ok <- TRUE

  before <- which(left > 0)
  events <- which(is.finite(right))
  both <- which(left[events] > 0)
  width <- rep(Inf, length(events))
  if (length(both)) {
    l <- left[events[both]]
    r <- right[events[both]]
    relative <- (r - l) / l
    width[both] <- ifelse(is.finite(relative), log1p(relative), log(r) - log(l))
  }
  proxy <- c(log(left[before]), log(right[events]))
  if (length(proxy)) center_time <- stats::median(proxy) else center_time <- 0
  list(left = left, right = right, z = z, x = design, rank_ok = rank_ok,
       before = before, events = events, L = log(left[before]), R = log(right[events]),
       width = width, magnitude = magnitude, center = center, spread = spread,
       start = center_time)
}

.parametric_location_jacobian <- function(problem) {
  p <- ncol(problem$x)
  J <- diag(p)
  if (p > 1L) {
    j <- seq.int(2L, p)
    J[cbind(j, j)] <- (1 / problem$spread) / problem$magnitude
    J[1L, j] <- -problem$center / problem$spread
  }
  J
}

.parametric_log_relative <- function(time, anchor) {
  delta <- (time - anchor)/anchor
  use <- is.finite(delta) & delta > -1 & abs(delta) <= .5
  result <- log(time) - log(anchor)
  result[use] <- log1p(delta[use])
  result
}

.parametric_time_problem <- function(problem) {
  # Apply an affine change to log time only when its spread makes the
  # original score and information poorly scaled. Keep raw bounds for
  # the existence checks and the exact precomputed interval widths.
  lower <- problem$left[problem$before]
  upper <- problem$right[problem$events]
  ends <- sort(c(lower, upper))
  anchor <- ends[(length(ends) + 1L) %/% 2L]
  spread <- stats::IQR(.parametric_log_relative(ends, anchor))
  problem$time_anchor <- 1
  problem$time_scale <- 1
  if (spread > 0 && (spread < .1 || spread > 10)) {
    problem$time_anchor <- anchor
    problem$time_scale <- spread
    problem$L <- .parametric_log_relative(lower, anchor)/spread
    problem$R <- .parametric_log_relative(upper, anchor)/spread
    problem$width <- problem$width/spread
    problem$start <- stats::median(c(problem$L, problem$R))
  }
  problem
}
