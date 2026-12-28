#' Restricted survival area for a marginal Turnbull fit
#'
#' @param object A marginal `survic_turnbull` fit.
#' @param tau Finite numeric horizons on the original time scale, at or after
#'   `start`. Order, names, repetitions and empty vectors are preserved.
#' @param type `"bounds"` (default), `"step"`, or `"linear"`.
#' @param start Finite scalar window start. NULL uses the fitted origin or zero.
#' @param ... Unknown arguments are rejected without evaluation.
#' @return An ordinary data frame with `tau_index`, `tau`, `start`, `lower`,
#'   `upper`, `lower_attainable`, `upper_attainable`, `identified`, `rmst`,
#'   `status`, `converged` and `value_status`. Attributes retain `type`,
#'   `definition`, `interpretation`, `conditioning`, `time_origin`, `tau_names`
#'   and `diagnostics`. NULL attributes are absent in base R.
#' @details
#' Computes the integral of P(T > t) from start to tau analytically. This is
#' E[(min(T,tau)-start)_+], not survival conditional on reaching start. If any
#' positive-mass region permits times before start, the interpretation is
#' `window_area` with a warning; otherwise it is `restricted_lifetime`.
#' No support is shifted or clipped in the fitted object.
#'
#' Bounds are conditional on the supplied regions and masses, not confidence
#' intervals or bounds over every NPMLE mass vector. Attainability includes the
#' constant parts of the restricted-time function. Identification is determined
#' geometrically, not by equality of rounded sums. Step uses included finite
#' right endpoints; linear uses bounded uniforms and singleton atoms. An
#' unsupported convention is still evaluable if its regional contribution is
#' constant throughout the window. Undefined isolated endpoints do not prevent
#' integration. No mass at infinity or excluded endpoint is invented.
#'
#' Mass validation is reused from surv_at with its 64 machine-epsilon sum
#' tolerance. No normalization, positive-mass cutoff or KKT tolerance is used.
#' Scaled products and compensated summation reduce numerical loss. Overflow,
#' positive contributions rounded to zero, and unrepresentable intermediate
#' ratios are diagnosed per component; unaffected values and geometric flags
#' are preserved. Ordinary floating-point rounding remains. A nonunit stored
#' mass sum is reported, without invoking quantile cumulative-boundary rules.
#'
#' Non-convergence, window interpretation and numerical problems generate one
#' consolidated warning. No estimator is rerun. See [rmst.survic_turnbull_grouped()]
#' for grouped evaluation.
#' @examples
#' fit <- turnbull(c(0, 3), c(1, 4))
#' rmst(fit, c(0, 2, 5))
#' rmst(fit, c(2, 5), type = "linear")
#' @export
rmst <- function(object, tau, type = c("bounds", "step", "linear"), start = NULL, ...) {
  UseMethod("rmst")
}

#' @rdname rmst
#' @export
rmst.default <- function(object, tau, type = c("bounds", "step", "linear"), start = NULL, ...) {
  stop("`object` must be a marginal `survic_turnbull` or grouped `survic_turnbull_grouped` fit.", call. = FALSE)
}

#' @rdname rmst
#' @export
rmst.survic_turnbull <- function(object, tau, type = c("bounds", "step", "linear"), start = NULL, ...) {
  type <- match.arg(type)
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
        left <- max(start,l); right <- min(t,u)
        flat <- .rmst_length(w,start,max(start,min(t,l)))
        ratios <- if (is.finite(u-l)) (u-c(left,right))/(u-l) else
          (u/2-c(left,right)/2)/(u/2-l/2)
        # A positive ratio lost to underflow cannot certify this component.
        if (any(!is.finite(ratios)) || any(ratios == 0 & c(left,right) < u) ||
            (mean(ratios) == 0 && any(ratios > 0))) val <- NA_real_
        else {
          triangle <- .rmst_length(w,left,right,mean(ratios))
          val <- .rmst_sum(c(flat,triangle))
        }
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
  out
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
