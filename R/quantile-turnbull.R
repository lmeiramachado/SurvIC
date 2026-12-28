quantile.survic_turnbull <- function(x, probs = c(0.25, 0.5, 0.75),
                                    type = "step", ...) {
  type <- match.arg(type, c("bounds", "step", "linear"))
  extra <- as.list(substitute(list(...)))[-1L]
  if (length(extra)) {
    labels <- names(extra)
    if (is.null(labels)) labels <- rep("", length(extra))
    unnamed <- !nzchar(labels)
    labels[unnamed] <- paste0("<position ", which(unnamed), ">")
    stop("Unknown quantile argument(s): ", paste(labels, collapse = ", "), ".", call. = FALSE)
  }
  if (!(is.double(probs) || is.integer(probs)) || is.object(probs) ||
      !is.null(dim(probs)) || anyNA(probs) || any(!is.finite(probs)) ||
      any(probs <= 0 | probs >= 1)) {
    stop("`probs` must be a plain numeric vector with finite values strictly between 0 and 1.", call. = FALSE)
  }
  known <- "Survival is evaluated from a fit whose convergence has not been confirmed (`converged = FALSE`); supplied masses are used without refitting."
  withCallingHandlers(surv_at.survic_turnbull(x, numeric(0), "bounds"),
    warning = function(w) {
      if (identical(conditionMessage(w), known)) invokeRestart("muffleWarning")
    })
  tab <- x$regions
  active <- which(x$mass > 0)
  mass <- x$mass[active]
  n <- length(probs); m <- length(active)
  prefix <- vector("list", m)
  total <- numeric()
  for (j in seq_len(m)) {
    total <- .turnbull_quantile_add(total, mass[j])
    prefix[[j]] <- total
  }
  residual <- .turnbull_quantile_add(total, -1)
  residual_sign <- .turnbull_quantile_sign(residual)
  complete <- switch(type, bounds = NA,
    step = all(is.finite(tab$right[active]) & tab$right_closed[active]),
    linear = all(is.finite(tab$left[active]) & is.finite(tab$right[active])))
  out <- data.frame(prob_index = seq_len(n), prob = as.numeric(probs),
    lower = rep(NA_real_, n), upper = rep(NA_real_, n),
    lower_attainable = rep(NA, n), upper_attainable = rep(NA, n),
    identified = rep(NA, n), quantile = rep(NA_real_, n))
  out$regions <- I(rep(list(integer()), n))
  out$at_cumulative <- rep(NA, n)
  out$status <- rep(x$status, n)
  out$converged <- rep(x$converged, n)
  out$value_status <- rep("numerical_unresolved", n)
  reasons <- rep(NA_character_, n)
  unresolved_fields <- rep("", n)
  for (i in seq_len(n)) {
    p <- probs[i]
    j <- .turnbull_quantile_search(prefix, p)
    boundary <- if (j <= m) .turnbull_quantile_compare(prefix[[j]], p) == 0L else FALSE
    ambiguous <- j > m
    other <- j
    if (residual_sign != 0L) {
      shifted <- .turnbull_quantile_add(residual, p)
      other <- if (.turnbull_quantile_sign(shifted) <= 0L) 0L else
        .turnbull_quantile_search(prefix, shifted)
      other_boundary <- other > 0L && other <= m &&
        .turnbull_quantile_compare(prefix[[other]], shifted) == 0L
      ambiguous <- ambiguous || j != other || boundary || other_boundary
    }
    if (ambiguous) {
      target <- if (residual_sign == 0L) p else shifted
      alternatives <- .turnbull_quantile_alternatives(prefix, p, target, tab, active, type)
      for (field in names(alternatives$values)) out[[field]][i] <- alternatives$values[[field]]
      out$regions[[i]] <- alternatives$regions
      unresolved_fields[i] <- paste(alternatives$unresolved, collapse = ",")
      if (length(alternatives$unresolved)) reasons[i] <- "mass_sum_boundary"
      next
    }
    at <- active[j]
    a <- tab$left[at]; b <- tab$right[at]
    out$regions[[i]] <- tab$region[at]
    out$lower[i] <- a; out$upper[i] <- b
    out$lower_attainable[i] <- is.finite(a) && tab$left_closed[at]
    out$upper_attainable[i] <- is.finite(b) && (tab$right_closed[at] || boundary)
    out$identified[i] <- tab$point[at]
    out$at_cumulative[i] <- boundary
    if (tab$point[at]) {
      out$quantile[i] <- a
      out$value_status[i] <- "defined"
    } else if (type == "bounds") {
      out$value_status[i] <- "set_valued"
    } else if (type == "step") {
      if (is.finite(b) && tab$right_closed[at]) {
        out$quantile[i] <- b
        out$value_status[i] <- "defined"
      } else out$value_status[i] <- "undefined_representation"
    } else if (!is.finite(a) || !is.finite(b)) {
      out$value_status[i] <- "undefined_representation"
    } else if (boundary) {
      out$quantile[i] <- b
      out$value_status[i] <- "defined"
    } else {
      previous <- if (j == 1L) numeric() else prefix[[j - 1L]]
      from_left <- .turnbull_quantile_add(-previous, p)
      from_right <- .turnbull_quantile_add(prefix[[j]], -p)
      u <- sum(from_left) / mass[j]
      v <- sum(from_right) / mass[j]
      width <- b - a
      if (u <= v) {
        value <- if (is.finite(width)) a + u * width else a + (2 * u) * (b / 2 - a / 2)
      } else {
        value <- if (is.finite(width)) b - v * width else b - (2 * v) * (b / 2 - a / 2)
      }
      if (!is.finite(value) || value <= a || value >= b || u <= 0 || v <= 0) {
        reasons[i] <- "time_resolution"
        unresolved_fields[i] <- "quantile"
      } else {
        out$quantile[i] <- value
        out$value_status[i] <- "defined"
      }
    }
  }
  attr(out, "type") <- type
  attr(out, "definition") <- "inf{t: F(t) >= p}, 0 < p < 1"
  attr(out, "conditioning") <- "supplied_regions_and_masses"
  attr(out, "time_origin") <- x$time_origin
  attr(out, "prob_names") <- names(probs)
  attr(out, "diagnostics") <- list(mass_sum = sum(x$mass),
    mass_sum_residual = sum(residual), mass_sum_exactly_one = residual_sign == 0L,
    mass_tolerance = 64 * .Machine$double.eps,
    positive_regions = tab$region[active], zero_mass_regions = tab$region[x$mass == 0],
    representation_complete = complete, mass_uniqueness = "not_assessed",
    kkt_residual = x$kkt_residual,
    numerical_issues = data.frame(prob_index = which(!is.na(reasons)),
                                  reason = reasons[!is.na(reasons)],
                                  fields = unresolved_fields[!is.na(reasons)]))
  notices <- c(if (!x$converged)
    "Quantiles are evaluated from a fit whose convergence has not been confirmed; supplied masses are used without refitting.",
    if (any(!is.na(reasons))) paste0("Numerically unresolved components at probability positions: ",
      paste(which(!is.na(reasons)), collapse = ", "), ". See `diagnostics$numerical_issues`."))
  if (length(notices)) warning(paste(notices, collapse = " "), call. = FALSE)
  .survic_functional(out, converged = x$converged)
}

# Compare every region/boundary state between the exact prefix and complement
# targets. Interior states matter even if the endpoint states happen to agree.
# Consensus is componentwise; no rounded interpolation is used to certify it.
.turnbull_quantile_alternatives <- function(prefix, p, target, tab, active, type) {
  if (.turnbull_quantile_compare(p, target) <= 0L) { lo <- p; hi <- target }
  else { lo <- target; hi <- p }
  m <- length(prefix)
  first <- .turnbull_quantile_search(prefix, lo)
  last <- .turnbull_quantile_search(prefix, hi)
  states <- list()
  if (first <= m) for (j in seq.int(first, min(last, m))) {
    previous <- if (j == 1L) numeric() else prefix[[j - 1L]]
    interior <- .turnbull_quantile_compare(lo, prefix[[j]]) < 0L &&
      .turnbull_quantile_compare(hi, previous) > 0L
    boundary <- .turnbull_quantile_compare(lo, prefix[[j]]) <= 0L &&
      .turnbull_quantile_compare(hi, prefix[[j]]) >= 0L
    at <- active[j]
    for (equal in c(if (interior) FALSE, if (boundary) TRUE)) {
      a <- tab$left[at]; b <- tab$right[at]
      states[[length(states) + 1L]] <- list(region = tab$region[at], lower = a, upper = b,
        lower_attainable = is.finite(a) && tab$left_closed[at],
        upper_attainable = is.finite(b) && (tab$right_closed[at] || equal),
        identified = tab$point[at], at_cumulative = equal,
        eligible = switch(type, bounds = TRUE,
          step = is.finite(b) && tab$right_closed[at],
          linear = is.finite(a) && is.finite(b)))
    }
  }
  outside <- .turnbull_quantile_sign(lo) <= 0L ||
    .turnbull_quantile_compare(hi, prefix[[m]]) > 0L
  fields <- c("lower", "upper", "lower_attainable", "upper_attainable",
              "identified", "at_cumulative")
  values <- list(); unresolved <- character()
  for (field in fields) {
    entries <- lapply(states, `[[`, field)
    same <- !outside && length(entries) > 0L &&
      all(vapply(entries, identical, logical(1), entries[[1L]]))
    values[[field]] <- if (same) entries[[1L]] else
      if (field %in% c("lower", "upper")) NA_real_ else NA
    if (!same) unresolved <- c(unresolved, field)
  }
  region_ids <- vapply(states, `[[`, numeric(1), "region")
  regions <- tab$region[tab$region %in% region_ids]
  if (outside || length(regions) != 1L) unresolved <- c(unresolved, "regions")
  eligible <- vapply(states, `[[`, logical(1), "eligible")
  values$quantile <- NA_real_
  values$value_status <- "numerical_unresolved"
  if (!outside && length(states)) {
    if (type == "bounds") {
      if (!any(fields[fields != "at_cumulative"] %in% unresolved)) {
        values$value_status <- if (values$identified) "defined" else "set_valued"
        if (values$identified) values$quantile <- values$lower
      }
    } else if (!any(eligible)) {
      values$value_status <- "undefined_representation"
    } else if (all(eligible)) {
      if (type == "step" && !is.na(values$upper)) {
        values$quantile <- values$upper; values$value_status <- "defined"
      } else if (type == "linear") {
        constant <- vapply(states, function(s) s$identified || s$at_cumulative, logical(1))
        if (all(constant)) {
          endpoints <- vapply(states, function(s) if (s$identified) s$lower else s$upper, numeric(1))
          if (all(endpoints == endpoints[1L])) {
            values$quantile <- endpoints[1L]; values$value_status <- "defined"
          }
        }
      }
      # Any nondegenerate finite linear component varies strictly with the
      # target. Even identical rounded endpoint evaluations cannot certify it.
    }
  }
  if (values$value_status == "numerical_unresolved" && type != "bounds")
    unresolved <- c(unresolved, "quantile")
  if (type == "bounds" && isTRUE(values$identified) && is.na(values$lower))
    unresolved <- c(unresolved, "quantile")
  list(values = values, regions = regions, unresolved = unique(unresolved))
}

# Grow an exact, nonoverlapping expansion in increasing component magnitude.
# TwoSum is error-free for these finite probability sums in IEEE arithmetic.
.turnbull_quantile_add <- function(e, b) {
  h <- numeric(length(e) + 1L); used <- 0L
  q <- b
  for (a in e) {
    s <- q + a
    bv <- s - q
    err <- (q - (s - bv)) + (a - bv)
    if (err != 0) { used <- used + 1L; h[used] <- err }
    q <- s
  }
  if (q != 0) { used <- used + 1L; h[used] <- q }
  h[seq_len(used)]
}

.turnbull_quantile_sign <- function(e) {
  if (!length(e)) 0L else as.integer(sign(e[length(e)]))
}

.turnbull_quantile_compare <- function(a, b) {
  for (z in b) a <- .turnbull_quantile_add(a, -z)
  .turnbull_quantile_sign(a)
}

# First exact cumulative sum >= the target expansion. m+1 denotes no crossing.
.turnbull_quantile_search <- function(prefix, target) {
  lo <- 1L; hi <- length(prefix) + 1L
  while (lo < hi) {
    mid <- lo + (hi - lo) %/% 2L
    if (.turnbull_quantile_compare(prefix[[mid]], target) < 0L) lo <- mid + 1L else hi <- mid
  }
  lo
}
