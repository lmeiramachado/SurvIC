# Shared test fixtures used by both the installed and development suites.

cond_functional_fit <- function(origin = NULL) {
  suppressWarnings(turnbull_cond(c(NA, 2, 4, 8), c(1, 2, 6, Inf),
    x = c(0, 0, 4, 4), at = c(4, 100, 0, 4), bandwidth = 0.5,
    time_origin = origin))
}

cond_functional_compare <- function(fit, evaluate, query, query_name) {
  out <- suppressWarnings(evaluate(fit, query))
  n <- length(query)
  targets <- fit$diagnostics
  testthat::expect_identical(class(out), c("survic_functional", "data.frame"))
  testthat::expect_identical(out$at_index, rep(targets$at_index, each = n))
  testthat::expect_identical(out$at, rep(targets$at, each = n))
  testthat::expect_identical(out[[paste0(query_name, "_index")]],
                             rep(seq_len(n), times = nrow(targets)))
  testthat::expect_identical(out[[query_name]], rep(as.numeric(query), times = nrow(targets)))
  testthat::expect_identical(attr(out, paste0(query_name, "_names")), names(query))
  testthat::expect_identical(attr(out, "targets"), targets)
  testthat::expect_identical(attr(out, "time_origin"), fit$time_origin)
  testthat::expect_identical(out$status, rep(targets$status, each = n))
  testthat::expect_identical(out$converged, rep(targets$converged, each = n))
  for (j in targets$at_index) {
    rows <- out$at_index == j
    marginal <- fit$fits[[j]]
    if (is.null(marginal)) {
      testthat::expect_null(attr(out, "diagnostics")[[j]])
      testthat::expect_null(attr(out, "marginal_metadata")[[j]])
      testthat::expect_identical(out$value_status[rows], rep("unavailable_fit", n))
      for (field in intersect(c("start", "quantile", "rmst", "lower", "upper"), names(out))) {
        testthat::expect_identical(out[[field]][rows], rep(NA_real_, n))
      }
      for (field in intersect(c("identified", "lower_attainable", "upper_attainable",
                                "at_cumulative"), names(out))) {
        testthat::expect_identical(out[[field]][rows], rep(NA, n))
      }
      if ("regions" %in% names(out)) {
        testthat::expect_identical(out$regions[rows], I(rep(list(integer()), n)))
      }
    } else {
      ref <- suppressWarnings(evaluate(marginal, query))
      testthat::expect_identical(names(out), c("at_index", "at", names(ref)))
      for (field in names(ref)) testthat::expect_identical(out[[field]][rows], ref[[field]])
      testthat::expect_identical(attr(out, "diagnostics")[[j]], attr(ref, "diagnostics"))
      attrs <- attributes(ref)
      testthat::expect_identical(attr(out, "marginal_metadata")[[j]],
        attrs[!names(attrs) %in% c("names", "row.names", "class", "diagnostics")])
      for (field in c("type", "definition", "conditioning")) {
        testthat::expect_identical(attr(out, field), attr(ref, field))
      }
    }
  }
  out
}

incidence_geometry <- function(x, regions) {
  active <- which(x$weight > 0)
  A <- matrix(0, length(active), nrow(regions))
  origin <- attr(x, "time_origin", exact = TRUE)
  for (a in seq_along(active)) {
    i <- active[a]; lo <- x$left[i]; hi <- x$right[i]
    lc <- x$type[i] == "exact"; rc <- is.finite(hi)
    if (x$type[i] == "left" && !is.null(origin)) { lo <- origin; lc <- TRUE }
    for (j in seq_len(nrow(regions))) {
      b <- regions[j, ]
      inside <- (b$left > lo || (b$left == lo && (!b$left_closed || lc))) &&
        (b$right < hi || (b$right == hi && (!b$right_closed || rc)))
      il <- max(lo, b$left); ir <- min(hi, b$right)
      ilc <- (il > lo || lc) && (il > b$left || b$left_closed)
      irc <- (ir < hi || rc) && (ir < b$right || b$right_closed)
      intersects <- il < ir || (il == ir && ilc && irc)
      stopifnot(identical(inside, intersects))
      A[a, j] <- as.numeric(inside)
    }
  }
  A
}

check_incidence_geometry <- function(x, sparse = TRUE) {
  original <- x; s <- .ic_support(x); saved <- s
  expected <- incidence_geometry(x, s$intervals)
  d <- .ic_incidence(x, s, "dense")
  expect_identical(d$A, expected)
  if (sparse) {
    q <- .ic_incidence(x, s, "sparse")
    expect_identical(as.matrix(q$A), expected)
    expect_identical(q[-c(1, 6)], d[-c(1, 6)])
    expect_s4_class(q$A, "dgCMatrix")
    expect_true(isTRUE(methods::validObject(q$A)))
  }
  ix <- which(x$weight > 0)
  expect_identical(d, structure(list(A = expected, rows = ix, ids = x$id[ix],
    weights = x$weight[ix], regions = seq_len(ncol(expected)), representation = "dense",
    nnz = as.integer(sum(expected)), density = sum(expected)/length(expected)), class = "survic_incidence"))
  expect_identical(x, original)
  expect_identical(s, saved)
}

strip_provenance <- function(s) { s$provenance <- NULL; s }

.ic_support_math <- function(...) strip_provenance(.ic_support(...))

support_subset_reference <- function(x, positive_weights_only = TRUE) {
  active <- if (positive_weights_only) which(x$weight > 0) else seq_len(nrow(x))
  stopifnot(length(active) <= 7L)
  L <- x$left
  R <- x$right
  lc <- x$type == "exact"
  rc <- x$type != "right"
  origin <- attr(x, "time_origin")
  if (!is.null(origin)) {
    clipped <- L < origin
    L[clipped] <- origin
    lc[clipped] <- TRUE
  }
  sets <- regions <- list()
  for (mask in seq_len(2^length(active) - 1L)) {
    q <- active[as.logical(intToBits(mask)[seq_along(active)])]
    l <- max(L[q])
    r <- min(R[q])
    lo <- all(lc[q][L[q] == l])
    ro <- all(rc[q][R[q] == r])
    if (l < r || (l == r && lo && ro)) {
      sets[[length(sets) + 1L]] <- q
      regions[[length(regions) + 1L]] <- c(l, r, lo, ro)
    }
  }
  maximal <- vapply(seq_along(sets), function(j) {
    !any(vapply(sets, function(q) {
      length(q) > length(sets[[j]]) && all(sets[[j]] %in% q)
    }, logical(1)))
  }, logical(1))
  sets <- sets[maximal]
  regions <- regions[maximal]
  ord <- order(vapply(regions, function(r) r[1], numeric(1)),
               vapply(regions, function(r) r[2], numeric(1)))
  list(patterns = sets[ord], regions = do.call(rbind, regions[ord]))
}

support_check_reference <- function(x, positive_weights_only = TRUE) {
  s <- .ic_support(x, positive_weights_only)
  reference <- support_subset_reference(x, positive_weights_only)
  testthat::expect_identical(s$patterns, reference$patterns)
  testthat::expect_identical(unname(as.matrix(s$intervals[
    c("left", "right", "left_closed", "right_closed")])), unname(reference$regions))
  s
}

plot_device <- function() {
  grDevices::pdf(NULL)
  invisible(NULL)
}

qt_fixture <- function(left, right, mass, lc = rep(FALSE, length(mass)),
                       rc = rep(TRUE, length(mass))) {
  x <- turnbull(seq_along(mass), seq_along(mass))
  x$regions <- data.frame(region = seq_along(mass), left = left, right = right,
    left_closed = lc, right_closed = rc, point = left == right & lc & rc,
    unbounded = !is.finite(left) | !is.finite(right))
  x$mass <- mass
  x
}

sa_method <- function(name) get(name, envir = environment(surv_at))

sa_legacy_payload <- function(value) {
  # Compare the legacy marginal payload, excluding only new printing metadata.
  if (inherits(value, "survic_functional") && !"group_id" %in% names(value)) {
    value <- as.data.frame(value)
    attr(value, "type") <- NULL
    attr(value, "survic_converged") <- NULL
  }
  value
}

sa_capture <- function(fn, expr, fit = NULL, bad = NULL, compiled = TRUE) {
  # R 4.5 distinguishes getvarError/evalError for missing arguments depending
  # on byte compilation. Compare full conditions at the same compiler state.
  if (compiled) fn <- compiler::cmpfun(fn)
  warnings <- list()
  e <- new.env(parent = environment())
  e$F <- fn; e$x <- fit; e$bad <- bad
  condition <- function(z) list(class = class(z), message = conditionMessage(z), call = conditionCall(z))
  result <- tryCatch(withCallingHandlers(withVisible(eval(expr, e)), warning = function(w) {
    warnings[[length(warnings) + 1L]] <<- condition(w)
    invokeRestart("muffleWarning")
  }), error = function(e) list(error = condition(e)))
  if ("value" %in% names(result)) result$value <- sa_legacy_payload(result$value)
  list(result = result, warnings = warnings)
}

sa_snapshot <- function(x) serialize(x, NULL, refhook = function(z) if (is.environment(z)) "environment" else NULL)

sa_check_groups <- function(fit, times, type) {
  z <- suppressWarnings(surv_at(fit, times, type))
  cols <- if (type == "bounds") c("lower", "upper") else "survival"
  testthat::expect_identical(class(z), c("survic_functional", "data.frame"))
  testthat::expect_named(z, c("group_id", "time_index", "time", "status", "converged", "value_status", cols))
  testthat::expect_identical(nrow(z), as.integer(nrow(fit$groups) * length(times)))
  testthat::expect_identical(z$group_id, rep(fit$groups$group_id, each = length(times)))
  testthat::expect_identical(z$time_index, rep(seq_len(length(times)), nrow(fit$groups)))
  for (name in c("groups", "group_levels", "time_origin")) testthat::expect_identical(attr(z, name, exact = TRUE), fit[[name]])
  testthat::expect_identical(attr(z, "type"), type)
  for (g in seq_along(fit$fits)) {
    rows <- (g - 1L) * length(times) + seq_len(length(times))
    testthat::expect_identical(z$time[rows], as.numeric(times))
    testthat::expect_identical(z$status[rows], rep(fit$groups$status[g], length(times)))
    testthat::expect_identical(z$converged[rows], rep(fit$groups$converged[g], length(times)))
    if (is.null(fit$fits[[g]])) {
      for (col in cols) testthat::expect_identical(z[[col]][rows], rep(NA_real_, length(times)))
      testthat::expect_identical(z$value_status[rows], rep("unavailable_fit", length(times)))
    } else {
      ref <- suppressWarnings(surv_at(fit$fits[[g]], times, type))
      for (col in c("time", cols)) testthat::expect_identical(z[[col]][rows], ref[[col]])
      expected <- rep("defined", length(times))
      if (type != "bounds") expected[is.na(ref$survival)] <- "undefined_representation"
      testthat::expect_identical(z$value_status[rows], expected)
    }
  }
  invisible(z)
}

by_check <- function(x, d, w = d$w, id = d$id) {
  testthat::expect_identical(class(x), "survic_turnbull_grouped")
  testthat::expect_false(inherits(x, "survic_turnbull"))
  testthat::expect_named(x, c("call", "formula", "fits", "groups", "rows", "group_levels", "time_origin", "control", "diagnostics"))
  testthat::expect_identical(names(x$fits), x$groups$group_id)
  testthat::expect_identical(names(x$rows), x$groups$group_id)
  testthat::expect_identical(sort(unname(unlist(x$rows))), seq_len(nrow(d)))
  y <- survival::Surv(d$L, d$R, type = "interval2")
  for (g in seq_along(x$fits)) {
    at <- x$rows[[g]]
    testthat::expect_false(is.unsorted(at, strictly = TRUE))
    testthat::expect_equal(x$groups$n_observations[g], length(at))
    testthat::expect_equal(x$groups$n_active[g], sum(w[at] > 0))
    for (v in names(x$group_levels))
      testthat::expect_true(all(d[[v]][at] == x$groups$categories[[g]][[v]]))
    if (all(w[at] == 0)) {
      testthat::expect_null(x$fits[[g]])
      testthat::expect_identical(x$groups$status[g], "no_positive_weight")
      testthat::expect_true(is.na(x$groups$converged[g]))
    } else {
      reference <- suppressWarnings(turnbull(y[at, , drop = FALSE], weights = w[at], ids = id[at],
        time_origin = x$time_origin, tol = x$control$tol, maxit = x$control$maxit,
        representation = x$control$representation, trace = x$control$trace))
      f <- x$fits[[g]]
      testthat::expect_identical(f[setdiff(names(f), "call")], reference[setdiff(names(reference), "call")])
      testthat::expect_true(is.call(f$call))
      testthat::expect_identical(f$data$id, id[at])
      testthat::expect_identical(at[f$active_rows], at[w[at] > 0])
      testthat::expect_identical(x$groups$converged[g], f$converged)
      testthat::expect_identical(x$groups$status[g], f$status)
    }
  }
  testthat::expect_false(any(c("mass", "regions", "loglik", "converged") %in% names(x)))
}

make_em_incidence <- function(A, weights = rep(1, nrow(A))) {
  nnz <- sum(A != 0)
  structure(list(A = A, rows = seq_len(nrow(A)), ids = seq_len(nrow(A)),
                 weights = weights, regions = seq_len(ncol(A)),
                 representation = if (inherits(A, "dgCMatrix")) "sparse" else "dense",
                 nnz = nnz, density = nnz / (as.double(nrow(A)) * ncol(A))),
            class = "survic_incidence")
}

em_simulated_cases <- function() {
  set.seed(20261109)
  cases <- list()
  for (k in 1:60) {
    nr <- sample(3:9, 1); nc <- sample(2:4, 1)
    repeat {
      A <- matrix(rbinom(nr*nc, 1, .55), nr, nc)
      if (all(rowSums(A) > 0) && all(colSums(A) > 0)) break
    }
    cases[[length(cases)+1L]] <- make_em_incidence(A, runif(nr, .1, 5))
  }
  while (length(cases) < 120) {
    nr <- sample(3:8, 1); lo <- sample(0:8, nr, TRUE); hi <- lo + sample(1:4, nr, TRUE)
    kind <- sample(c("exact", "interval", "left", "right"), nr, TRUE)
    hi[kind == "exact"] <- lo[kind == "exact"]
    lo[kind == "left"] <- NA_real_; hi[kind == "right"] <- Inf
    x <- .ic_validate(lo, hi, weights = runif(nr, .1, 5)); s <- .ic_support(x)
    if (nrow(s$intervals) > 4) next
    cases[[length(cases)+1L]] <- .ic_incidence(x, s, "dense")
  }
  cases
}

public_geometric_probabilities <- function(fit) {
  r <- fit$regions
  vapply(fit$active_rows, function(i) {
    z <- fit$data[i, ]
    above <- r$left > z$left | (r$left == z$left & !r$left_closed)
    hit <- switch(z$type,
                  exact = r$point & r$left == z$left,
                  left = r$right <= z$right,
                  right = above,
                  interval = above & r$right <= z$right)
    sum(fit$mass[hit])
  }, numeric(1))
}
