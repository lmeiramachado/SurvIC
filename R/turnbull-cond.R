turnbull_cond <- function(left, right = NULL, x, at, bandwidth = "silverman",
                          weights = NULL, ids = NULL, time_origin = NULL,
                          tol = 1e-8, maxit = 10000L,
                          representation = c("auto", "dense", "sparse"),
                          trace = FALSE, na.action = stats::na.omit) {
  call <- match.call()
  n <- if (inherits(left, "Surv")) NROW(left) else length(left)
  if (missing(x) || !is.numeric(x) || is.complex(x) || is.object(x) ||
      !is.null(dim(x)) || length(x) != n || any(is.nan(x) | is.infinite(x))) {
    stop("`x` must be a finite numeric vector of length n without dimensions.",
         call. = FALSE)
  }
  if (missing(at) || !.turnbull_cond_numeric(at) || !length(at)) {
    stop("`at` must be a nonempty finite numeric vector without dimensions.",
         call. = FALSE)
  }
  cases <- .survic_cases(left, right, data.frame(x = x), weights, ids, na.action,
                         time_origin = time_origin)
  if (!is.null(cases)) {
    keep <- cases$rows
    left <- if (inherits(left, "Surv")) left[keep, , drop = FALSE] else left[keep]
    right <- right[keep]
    weights <- weights[keep]
    ids <- if (is.null(ids)) keep else ids[keep]
    x <- x[keep]
  }
  data <- .ic_validate(left, right, weights, ids, time_origin)
  representation <- match.arg(representation)
  .turnbull_em_check_controls(tol, maxit, trace)
  at <- as.numeric(at)
  x <- as.numeric(x)
  positive <- which(data$weight > 0)
  bandwidth_requested <- bandwidth
  bandwidth <- .turnbull_cond_bandwidth(bandwidth_requested, x[positive])
  at_index <- seq_along(at)
  fits <- vector("list", length(at))
  diagnostics <- data.frame(
    at_index = at_index, at = at, n_active = 0L, n_eff = NA_real_,
    status = "no_local_weight", converged = NA, iterations = NA_integer_,
    kkt_residual = NA_real_, loglik = NA_real_, weight_rescaled = FALSE
  )
  for (j in at_index) {
    fit <- tryCatch(withCallingHandlers({
      local <- .turnbull_cond_weights(x, at[j], bandwidth, data$weight, positive)
      w <- local$weights
      active <- which(w > 0)
      if (length(active)) {
        turnbull(left, right, weights = w, ids = data$id,
                 time_origin = time_origin, tol = tol, maxit = maxit,
                 representation = representation, trace = trace)
      }
    }, warning = function(w) {
      if (startsWith(conditionMessage(w), "EM did not converge (")) {
        invokeRestart("muffleWarning")
      }
    }), error = function(e) {
      stop("Turnbull fit failed for at_index ", j, " (at = ", format(at[j]),
           "): ", conditionMessage(e), call. = FALSE)
    })
    if (is.null(fit)) next
    fits[[j]] <- fit
    # Only relative weights matter, and scaling avoids overflow in the squares.
    relative <- w[active] / max(w[active])
    diagnostics$n_active[j] <- length(active)
    diagnostics$n_eff[j] <- sum(relative)^2 / sum(relative^2)
    diagnostics$status[j] <- fit$status
    diagnostics$converged[j] <- fit$converged
    diagnostics$iterations[j] <- fit$iterations
    diagnostics$kkt_residual[j] <- fit$kkt_residual
    diagnostics$loglik[j] <- fit$loglik
    diagnostics$weight_rescaled[j] <- local$rescaled
  }
  available <- diagnostics$n_active > 0L
  if (!any(available)) {
    stop("No adjustable target: no positive local weights at any value of `at`.",
         call. = FALSE)
  }
  unavailable <- at_index[!available]
  nonconverged <- at_index[available & !diagnostics$converged]
  notices <- c(
    if (length(unavailable)) paste0("No positive local weights at at_index: ",
                                  paste(unavailable, collapse = ", "), "; fits retained as NULL."),
    if (length(nonconverged)) paste0("Convergence not confirmed at at_index: ",
                                   paste(nonconverged, collapse = ", "), "; local fits retained.")
  )
  if (length(notices)) warning(paste(notices, collapse = " "), call. = FALSE)
  result <- structure(list(call = call, fits = fits, diagnostics = diagnostics,
                 kernel = "epanechnikov", bandwidth = bandwidth,
                 time_origin = time_origin, control = fits[[which(available)[1L]]]$control,
                 bandwidth_requested = bandwidth_requested),
            class = "survic_turnbull_cond")
  .survic_attach_cases(result, cases)
}

.turnbull_cond_numeric <- function(x) {
  is.numeric(x) && !is.complex(x) && !is.object(x) && is.null(dim(x)) &&
    all(is.finite(x))
}

.turnbull_cond_bandwidth <- function(bandwidth, x) {
  if (.turnbull_cond_numeric(bandwidth) && length(bandwidth) == 1L && bandwidth > 0) {
    return(as.numeric(bandwidth))
  }
  if (!is.character(bandwidth) || is.object(bandwidth) ||
      !is.null(dim(bandwidth)) || length(bandwidth) != 1L ||
      !bandwidth %in% c("silverman", "dpik")) {
    stop('`bandwidth` must be one finite positive number, "silverman", or "dpik".',
         call. = FALSE)
  }
  fail <- function(reason) {
    stop("Cannot select `bandwidth` with '", bandwidth, "': ", reason,
         " Supply an explicit numeric `bandwidth`.", call. = FALSE)
  }
  if (bandwidth == "dpik" && !requireNamespace("KernSmooth", quietly = TRUE)) {
    fail("The optional package 'KernSmooth' is required.")
  }
  if (length(x) < 2L) fail("At least two observations with positive base weights are required.")
  endpoints <- range(x)
  if (endpoints[1L] == endpoints[2L]) fail("Active covariate values are all equal.")

  # Use the selectors on the original scale unless squaring deviations is
  # unreliable or the spread is small compared with a common large offset.
  variance <- stats::var(x)
  magnitude <- max(abs(endpoints))
  tight <- diff(endpoints) / magnitude <= sqrt(.Machine$double.eps)
  scale <- 1
  if (!is.finite(variance) || variance < .Machine$double.xmin || tight) {
    scale <- 2^min(floor(log2(magnitude)), .Machine$double.max.exp - 1L)
    scaled <- x / scale
    if (any(scaled * scale != x)) {
      fail("Rescaling loses precision in the active covariate values.")
    }
    if (tight) {
      scaled <- scaled - endpoints[which.min(abs(endpoints))] / scale
    }
    x <- scaled
  }
  h <- tryCatch({
    if (bandwidth == "silverman") {
      stats::bw.nrd0(x)
    } else {
      withCallingHandlers(
        KernSmooth::dpik(x, kernel = "epanech", canonical = FALSE),
        warning = function(w) {
          if (startsWith(conditionMessage(w), "Binning grid too coarse")) {
            stop(conditionMessage(w), call. = FALSE)
          }
        }
      )
    }
  },
    error = function(e) fail(paste0("Selector failed (", conditionMessage(e), ")."))
  )
  if (!.turnbull_cond_numeric(h) || length(h) != 1L || h <= 0) {
    fail("The selector returned an invalid width.")
  }
  h <- h * scale
  if (!is.finite(h) || h <= 0) fail("The width is not representable on the original scale.")
  h
}

.turnbull_cond_weights <- function(x, at, h, weights, positive) {
  w <- numeric(length(x))
  high <- pmax(x[positive], at)
  low <- -pmin(x[positive], at)
  distance <- high + low
  candidate <- which(distance <= h)
  if (!length(candidate)) return(list(weights = w, rescaled = FALSE))

  high <- high[candidate]
  low <- low[candidate]
  distance <- distance[candidate]
  # FastTwoSum recovers the rounding error of the distance. In particular a
  # rounded distance equal to h can lie strictly inside the actual boundary.
  high_first <- abs(high) >= abs(low)
  big <- ifelse(high_first, high, low)
  small <- ifelse(high_first, low, high)
  gap <- (h - distance) - (small - (distance - big))
  inside <- gap > 0
  rows <- positive[candidate[inside]]
  if (!length(rows)) return(list(weights = w, rescaled = FALSE))

  gap <- gap[inside]
  shape <- 0.75 * (1 + distance[inside] / h)
  kernel <- (gap / h) * shape
  base <- weights[rows]
  local <- base * kernel
  rescaled <- any(kernel < .Machine$double.xmin | local < .Machine$double.xmin)
  if (rescaled) {
    # Compute base * gap * shape up to a common scale. Omitting the common
    # denominator h avoids rounding a subnormal kernel or product prematurely.
    base_exp <- pmin(floor(log2(base)), 1023)
    gap_exp <- pmin(floor(log2(gap)), 1023)
    mantissa <- (base / 2^base_exp) * (gap / 2^gap_exp) * shape
    exponent <- base_exp + gap_exp
    # Leave enough exponent headroom above unity to keep ratios near the
    # subnormal limit normal until the EM performs its own normalization.
    exponent <- exponent - max(exponent) + .Machine$double.digits + 1L
    subnormal <- exponent < -1022
    local <- mantissa
    local[!subnormal] <- mantissa[!subnormal] * 2^exponent[!subnormal]
    local[subnormal] <- (mantissa[subnormal] * 2^(exponent[subnormal] + 1074)) * 2^-1074
    lost <- rows[local == 0]
    if (length(lost)) {
      stop("Positive local weights underflow after rescaling. Original observation positions: ",
           paste(lost[seq_len(min(length(lost), 10L))], collapse = ", "),
           if (length(lost) > 10L) ", ...", ".", call. = FALSE)
    }
  }
  w[rows] <- local
  list(weights = w, rescaled = rescaled)
}
