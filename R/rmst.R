rmst <- function(object, tau, type = "step", start = NULL, ...) {
  UseMethod("rmst")
}

rmst.default <- function(object, tau, type = "step", start = NULL, ...) {
  stop("`object` must be a marginal `survic_turnbull` or grouped `survic_turnbull_grouped` fit.", call. = FALSE)
}

rmst.survic_turnbull <- function(object, tau, type = "step", start = NULL, ...) {
  type <- match.arg(type, c("bounds", "step", "linear"))
  extra <- as.list(substitute(list(...)))[-1L]
  if (length(extra)) stop("Unknown RMST arguments in `...`.", call. = FALSE)
  real <- function(z) (is.double(z) || is.integer(z)) && !is.object(z) && is.null(dim(z))
  if (!real(tau) || anyNA(tau) || any(!is.finite(tau)))
    stop("`tau` must be a finite plain numeric vector.", call. = FALSE)
  known <- "Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting."
  withCallingHandlers(surv_at.survic_turnbull(object, numeric(), "bounds"), warning = function(w) {
    if (identical(conditionMessage(w), known)) invokeRestart("muffleWarning")
  })
  if (is.null(start)) start <- if (is.null(object$time_origin)) 0 else object$time_origin
  if (!real(start) || length(start) != 1L || !is.finite(start))
    stop("`start` must be NULL or a finite numeric scalar.", call. = FALSE)
  start <- as.numeric(start)
  if (any(tau < start)) stop("Every `tau` must be at or after `start`.", call. = FALSE)
  r <- object$regions; mass <- object$mass; active <- which(mass > 0)
  before <- active[r$left[active] < start]
  n <- length(tau)
  out <- data.frame(tau_index = seq_len(n), tau = as.numeric(tau), start = rep(start,n),
    lower = rep(NA_real_,n), upper = rep(NA_real_,n), lower_attainable = rep(TRUE,n),
    upper_attainable = rep(TRUE,n), identified = rep(TRUE,n), rmst = rep(NA_real_,n),
    status = rep(object$status,n), converged = rep(object$converged,n),
    value_status = rep("numerical_unresolved",n))
  issues <- list(); undefined <- vector("list",n)
  for (i in seq_len(n)) {
    t <- tau[i]; contributions <- matrix(0, length(active), 3L)
    bad <- rep(FALSE,3L); unsupported <- integer()
    for (k in seq_along(active)) {
      j <- active[k]; l <- r$left[j]; u <- r$right[j]; w <- mass[j]
      a <- max(start,min(t,l)); b <- max(start,min(t,u))
      # Constancy is decided in the time coordinates, before subtraction/products.
      constant <- t == start || u <= start || l >= t || r$point[j]
      out$identified[i] <- out$identified[i] && constant
      out$lower_attainable[i] <- out$lower_attainable[i] &&
        (constant || l < start || (is.finite(l) && r$left_closed[j]))
      out$upper_attainable[i] <- out$upper_attainable[i] &&
        (constant || u > t || (is.finite(u) && r$right_closed[j]))
      lo <- .rmst_length(w,start,a); hi <- .rmst_length(w,start,b)
      val <- NA_real_
      if (constant) val <- lo
      else if (type == "step" && is.finite(u) && r$right_closed[j]) val <- hi
      else if (type == "linear" && is.finite(l) && is.finite(u)) {
        val <- .rmst_linear_contribution(w, l, u, start, t)
      } else if (type != "bounds") unsupported <- c(unsupported,j)
      values <- c(lo,hi,if (type == "bounds") 0 else val)
      invalid <- is.na(values)
      if (j %in% unsupported) invalid[3] <- FALSE
      for (field in which(invalid)) issues[[length(issues)+1L]] <-
        data.frame(tau_index=i, region=r$region[j], field=c("lower","upper","rmst")[field], reason="numeric_range")
      bad <- bad | invalid
      contributions[k,] <- values
    }
    totals <- vapply(seq_len(3L), function(j) .rmst_sum(contributions[,j]), numeric(1))
    for (j in which(!bad & is.na(totals))) {
      if (j == 3L && length(unsupported)) next
      issues[[length(issues)+1L]] <- data.frame(tau_index=i,region=NA_integer_,
        field=c("lower","upper","rmst")[j],reason="sum_overflow")
    }
    out$lower[i] <- totals[1]; out$upper[i] <- totals[2]
    if (type == "bounds") {
      if (out$identified[i]) out$rmst[i] <- totals[1]
      out$value_status[i] <- if (anyNA(totals[1:2])) "numerical_unresolved" else
        if (out$identified[i]) "defined" else "set_valued"
    } else {
      out$rmst[i] <- if (length(unsupported)) NA_real_ else totals[3]
      out$value_status[i] <- if (length(unsupported)) "undefined_representation" else
        if (is.na(out$rmst[i])) "numerical_unresolved" else "defined"
    }
    undefined[[i]] <- r$region[unsupported]
  }
  issue_table <- if (length(issues)) do.call(rbind,issues) else
    data.frame(tau_index=integer(),region=integer(),field=character(),reason=character())
  attr(out,"type") <- type
  attr(out,"definition") <- "integral_start^tau P(T > t) dt = E[(min(T,tau)-start)_+]"
  attr(out,"interpretation") <- if(length(before)) "window_area" else "restricted_lifetime"
  attr(out,"conditioning") <- "supplied_regions_and_masses"
  attr(out,"time_origin") <- object$time_origin; attr(out,"tau_names") <- names(tau)
  attr(out,"diagnostics") <- list(mass_sum=sum(mass),mass_sum_residual=sum(mass)-1,
    mass_tolerance=64*.Machine$double.eps,positive_regions=r$region[active],
    zero_mass_regions=r$region[mass==0],before_start_regions=r$region[before],
    undefined_regions=undefined,numerical_issues=issue_table,kkt_residual=object$kkt_residual,
    mass_uniqueness="not_assessed")
  notices <- c(if(length(before)) "Positive-mass support permits failures before start: interpreting the result as window_area, without conditioning or refitting.",
    if(!object$converged) "RMST convergence has not been confirmed; supplied masses are retained.",
    if(nrow(issue_table)) "Numerically unresolved RMST components; see diagnostics$numerical_issues.")
  if(length(notices)) warning(paste(notices,collapse=" "),call.=FALSE)
  .survic_functional(out, converged = object$converged)
}

# For a bounded nonconstant region, assemble the entire unweighted integral
# as mantissa * 2^exponent before applying its mass. Exponents are ordinary
# integers held in doubles; neither large widths nor tiny ratios are materialized.
.rmst_linear_contribution <- function(weight, lower, upper, start, tau) {
  normalize <- function(m, e = 0) {
    if (m == 0) return(c(0, 0))
    shift <- min(1023, floor(log2(m)))
    m <- m / 2^shift; e <- e + shift
    while (m >= 2) { m <- m/2; e <- e+1 }
    while (m < 1) { m <- m*2; e <- e-1 }
    c(m, e)
  }
  distance <- function(a, b) {
    d <- b-a
    if (is.finite(d)) normalize(d) else normalize(b/2-a/2, 1)
  }
  add <- function(a, b) {
    if (a[1] == 0) return(b)
    if (b[1] == 0) return(a)
    e <- max(a[2], b[2])
    normalize(.rmst_sum(c(a[1]*2^(a[2]-e), b[1]*2^(b[2]-e))), e)
  }
  left <- max(start, lower); right <- min(tau, upper)
  width <- distance(lower, upper)
  span <- distance(left, right)
  heights <- add(distance(left, upper), distance(right, upper))
  trapezoid <- normalize(span[1]*heights[1]/(2*width[1]),
                         span[2]+heights[2]-width[2])
  area <- add(distance(start, max(start, min(tau, lower))), trapezoid)
  mass <- normalize(weight)
  total <- normalize(area[1]*mass[1], area[2]+mass[2])
  value <- if (total[2] < -1022)
    (total[1]*2^(total[2]+1074))*2^-1074 else total[1]*2^total[2]
  # Only final positive regional underflow/overflow is unresolved, not a
  # separately weighted rectangle, trapezoid or ratio. No mass cutoff is used.
  if (!is.finite(value) || value == 0) NA_real_ else value
}

# Nonnegative product with scaling before multiplication. No positive cutoff.
.rmst_product <- function(factors) {
  if (anyNA(factors)) return(NA_real_)
  if (any(factors == 0)) return(0)
  if (any(!is.finite(factors))) return(NA_real_)
  exponents <- pmin(1023,floor(log2(factors)))
  mantissa <- prod(factors / 2^exponents)
  exponent <- sum(exponents)
  # log2 can round a value just below a power of two up to that power.
  # Normalize by comparisons so double.xmax is not mistaken for overflow.
  while(mantissa >= 2) { mantissa <- mantissa/2; exponent <- exponent+1 }
  while(mantissa < 1) { mantissa <- mantissa*2; exponent <- exponent-1 }
  value <- if(exponent < -1022) (mantissa * 2^(exponent+1074)) * 2^-1074 else mantissa * 2^exponent
  if (!is.finite(value) || value == 0) NA_real_ else value
}
.rmst_length <- function(weight, left, right, fraction=1) {
  if (right == left || fraction == 0) return(0)
  width <- right-left
  if(is.finite(width)) .rmst_product(c(weight,width,fraction)) else
    .rmst_product(c(weight,right/2-left/2,2,fraction))
}
.rmst_sum <- function(values) {
  if(anyNA(values)) return(NA_real_)
  total <- carry <- 0
  for(v in values) {
    y <- v-carry; next_total <- total+y
    if(!is.finite(next_total)) return(NA_real_)
    carry <- (next_total-total)-y; total <- next_total
  }
  total
}
