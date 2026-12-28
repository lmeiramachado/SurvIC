testthat::test_that("the public conditional estimator preserves its interface and S3 registrations", {
  exported <- SurvIC::turnbull_cond
  testthat::expect_true("turnbull_cond" %in% getNamespaceExports("SurvIC"))
  testthat::expect_identical(exported, getFromNamespace("turnbull_cond", "SurvIC"))
  approved <- function(left, right = NULL, x, at, bandwidth = "silverman",
                       weights = NULL, ids = NULL, time_origin = NULL,
                       tol = 1e-8, maxit = 10000L,
                       representation = c("auto", "dense", "sparse"), trace = FALSE,
                       na.action = stats::na.omit) NULL
  testthat::expect_identical(formals(exported), formals(approved))
  methods <- c(print = "survic_turnbull_cond", summary = "survic_turnbull_cond",
               plot = "survic_turnbull_cond", surv_at = "survic_turnbull_cond",
               quantile = "survic_turnbull_cond", rmst = "survic_turnbull_cond",
               print = "summary_survic_turnbull_cond")
  for (i in seq_along(methods)) {
    generic <- names(methods)[i]
    class <- methods[[i]]
    testthat::expect_identical(
      utils::getS3method(generic, class),
      getFromNamespace(paste(generic, class, sep = "."), "SurvIC")
    )
  }
})

testthat::test_that("two disjoint regions have the analytic kernel-weighted masses", {
  f <- SurvIC::turnbull_cond(c(1, 3), c(2, 4), x = c(0, 0.5), at = 0, bandwidth = 1)
  marginal <- f$fits[[1L]]
  testthat::expect_identical(class(f), "survic_turnbull_cond")
  testthat::expect_s3_class(marginal, "survic_turnbull")
  testthat::expect_equal(marginal$mass, c(4, 3) / 7)
  testthat::expect_equal(marginal$loglik, sum(c(4, 3) / 7 * log(c(4, 3) / 7)))
  testthat::expect_equal(marginal$kkt_residual, 0, tolerance = 1e-14)
  testthat::expect_identical(f$kernel, "epanechnikov")
  testthat::expect_identical(f$bandwidth, 1)
  testthat::expect_identical(f$bandwidth_requested, 1)
  testthat::expect_equal(f$diagnostics$n_eff, 49 / 25)
  testthat::expect_identical(f$diagnostics$n_active, 2L)
  testthat::expect_identical(f$diagnostics$loglik, marginal$loglik)

  # Move atoms within each non-point region without changing observation
  # probabilities. Neither fitted region localizes the time of its atom.
  for (points in list(c(1.25, 3.5), c(2, 4))) {
    incidence <- outer(c(1, 3), points, "<") & outer(c(2, 4), points, ">=")
    q <- drop(incidence %*% marginal$mass)
    testthat::expect_equal(q, marginal$fitted_probabilities)
    testthat::expect_equal(sum(c(4, 3) / 7 * log(q)), marginal$loglik)
  }
})

testthat::test_that("targets return complete marginal fits in requested order", {
  left <- c(NA, 2, 3, 5, 7, 8)
  right <- c(1, 2, 4, Inf, 7, 10)
  x <- c(0, 0.25, 0.5, 0.5, 1, 1.25)
  w <- c(2, 1, 3, 2, 4, 1)
  ids <- paste0("row-", c(9, 1, 5, 6, 3, 2))
  targets <- c(1, 0, 1)
  before <- serialize(list(left, right, x, w, ids, targets), NULL)
  f <- turnbull_cond(left, right, x, targets, 1, w, ids, trace = TRUE,
                     representation = "dense")
  testthat::expect_identical(f$diagnostics$at_index, 1:3)
  testthat::expect_identical(f$diagnostics$at, targets)
  testthat::expect_identical(f$fits[[1L]], f$fits[[3L]])
  testthat::expect_false(identical(f$fits[[1L]]$regions, f$fits[[2L]]$regions))
  for (j in seq_along(targets)) {
    local <- w * 0.75 * pmax(0, 1 - (x - targets[j])^2)
    direct <- turnbull(left, right, weights = local, ids = ids,
                       trace = TRUE, representation = "dense")
    fit <- f$fits[[j]]
    fields <- setdiff(names(direct), "call")
    testthat::expect_identical(fit[fields], direct[fields])
    testthat::expect_identical(fit$data$id, ids)
    testthat::expect_identical(fit$active_rows, which(local > 0))
    testthat::expect_identical(f$diagnostics$status[j], fit$status)
    testthat::expect_identical(f$diagnostics$iterations[j], fit$iterations)
    testthat::expect_identical(f$diagnostics$kkt_residual[j], fit$kkt_residual)
  }
  testthat::expect_identical(serialize(list(left, right, x, w, ids, targets), NULL), before)
})

testthat::test_that("kernel zeros and base-weight zeros do not narrow the support", {
  f <- turnbull_cond(c(0, 4, 5, 6, 7), c(10, 6, 6, 8, 8),
                     x = c(0, -1, 1, 2, 0), at = 0, bandwidth = 1,
                     weights = c(1, 1, 1, 1, 0))$fits[[1L]]
  testthat::expect_identical(f$active_rows, 1L)
  testthat::expect_identical(f$data$weight, c(0.75, 0, 0, 0, 0))
  testthat::expect_identical(f$regions, turnbull(0, 10)$regions)
  testthat::expect_equal(surv_at(f, 7)$survival, 1)

  near <- 1 - .Machine$double.eps / 2
  f <- turnbull_cond(1:3, 1:3, x = c(near, 1, 1 + .Machine$double.eps),
                     at = 0, bandwidth = 1)$fits[[1L]]
  testthat::expect_identical(f$active_rows, 1L)
  # The floating-point subtraction rounds to 1 on both sides of the boundary.
  for (sign in c(-1, 1)) {
    f <- turnbull_cond(1:3, 1:3, x = c(sign, -sign, 0), at = sign * 2^-54,
                       bandwidth = 1)$fits[[1L]]
    testthat::expect_identical(f$active_rows, c(1L, 3L))
    testthat::expect_gt(f$data$weight[1L], 0)
    testthat::expect_identical(f$data$weight[2L], 0)
  }
})

testthat::test_that("unavailable targets retain their rows and have one warning", {
  warnings <- character()
  f <- withCallingHandlers(
    turnbull_cond(1:2, 1:2, x = c(0, 2), at = c(0, 9, 2, 1, 9), bandwidth = 1),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  testthat::expect_length(warnings, 1L)
  testthat::expect_match(warnings, "No positive local weights at at_index: 2, 4, 5")
  testthat::expect_identical(vapply(f$fits, is.null, logical(1)),
                             c(FALSE, TRUE, FALSE, TRUE, TRUE))
  testthat::expect_identical(f$diagnostics$status,
    c("kkt_satisfied", "no_local_weight", "kkt_satisfied", "no_local_weight", "no_local_weight"))
  testthat::expect_identical(f$diagnostics$n_active, c(1L, 0L, 1L, 0L, 0L))
  testthat::expect_true(all(is.na(f$diagnostics$n_eff[c(2, 4, 5)])))
  testthat::expect_true(all(is.na(f$diagnostics$converged[c(2, 4, 5)])))
  testthat::expect_error(turnbull_cond(1:2, 1:2, x = c(0, 2), at = c(1, 9), bandwidth = 1),
                         "No adjustable target")
  testthat::expect_error(turnbull_cond(1:2, 1:2, x = c(0, 2), at = 2, bandwidth = 1,
                                      weights = c(1, 0)), "No adjustable target")
})

testthat::test_that("all four censoring types and an explicit origin follow Turnbull", {
  left <- c(NA, 2, 3, 5)
  right <- c(1, 2, 4, Inf)
  for (origin in list(NULL, -2, 0, 1)) {
    fit <- turnbull_cond(left, right, rep(0, 4), 0, 1, time_origin = origin)$fits[[1L]]
    direct <- turnbull(left, right, weights = rep(0.75, 4), time_origin = origin)
    fields <- setdiff(names(direct), "call")
    testthat::expect_identical(fit[fields], direct[fields])
    testthat::expect_identical(fit$data$type, c("left", "exact", "interval", "right"))
    testthat::expect_identical(fit$regions$left[1L], if (is.null(origin)) -Inf else origin)
    testthat::expect_identical(fit$regions$left_closed[1L], !is.null(origin))
    testthat::expect_identical(fit$regions$right[4L], Inf)
  }

  testthat::skip_if_not_installed("survival")
  response <- survival::Surv(left, right, type = "interval2")
  for (representation in c("dense", "auto", if (requireNamespace("Matrix", quietly = TRUE)) "sparse")) {
    f <- turnbull_cond(response, x = rep(0, 4), at = 0, bandwidth = 1, time_origin = 0,
                       representation = representation)$fits[[1L]]
    direct <- turnbull(response, weights = rep(0.75, 4), time_origin = 0,
                       representation = representation)
    fields <- setdiff(names(direct), "call")
    testthat::expect_identical(f[fields], direct[fields])
  }
})

testthat::test_that("row permutations and proportional base weights preserve the estimate", {
  left <- c(0, 3, 2, 5, 8)
  right <- c(1, 4, 4, 5, Inf)
  x <- c(0, 0.25, 0.5, 1, -0.5)
  w <- c(1, 2, 3, 4, 0)
  ids <- letters[1:5]
  perm <- c(4, 3, 5, 1, 2)
  marginal <- turnbull(left, right, weights = w, ids = ids)
  original <- serialize(marginal, NULL)
  fit <- turnbull_cond(left, right, x, c(0, 0.5), 1, w, ids)
  other <- list(turnbull_cond(left[perm], right[perm], x[perm], c(0, 0.5), 1, w[perm], ids[perm]),
                turnbull_cond(left, right, x, c(0, 0.5), 1, 2^500 * w, ids))
  for (g in other) for (j in seq_along(fit$fits)) {
    a <- fit$fits[[j]]
    b <- g$fits[[j]]
    pa <- stats::setNames(a$fitted_probabilities, a$data$id[a$active_rows])
    pb <- stats::setNames(b$fitted_probabilities, b$data$id[b$active_rows])
    testthat::expect_identical(b$regions, a$regions)
    testthat::expect_equal(pb[names(pa)], pa, tolerance = 1e-14)
    testthat::expect_equal(b$mass, a$mass, tolerance = 1e-14)
    testthat::expect_equal(b$loglik, a$loglik, tolerance = 1e-14)
    testthat::expect_equal(g$diagnostics$n_eff[j], fit$diagnostics$n_eff[j], tolerance = 1e-14)
  }
  testthat::expect_identical(serialize(marginal, NULL), original)
  testthat::expect_identical(turnbull(left, right, weights = w, ids = ids), marginal)
})

testthat::test_that("extreme finite covariates and weights retain representable local ratios", {
  tiny <- .Machine$double.xmin * .Machine$double.eps
  huge <- .Machine$double.xmax
  for (w in list(c(tiny, tiny), c(huge, huge))) {
    f <- turnbull_cond(1:2, 1:2, c(0, 0.5), 0, 1, weights = w)
    testthat::expect_equal(f$fits[[1L]]$mass, c(4, 3) / 7, tolerance = 1e-14)
    testthat::expect_equal(f$diagnostics$n_eff, 49 / 25, tolerance = 1e-14)
    testthat::expect_identical(f$diagnostics$weight_rescaled, w[1L] == tiny)
  }
  f <- turnbull_cond(1:2, 1:2, c(1, 0), tiny, 1, weights = c(1, tiny))
  testthat::expect_identical(f$fits[[1L]]$active_rows, 1:2)
  testthat::expect_true(f$diagnostics$weight_rescaled)
  testthat::expect_equal(f$fits[[1L]]$mass, c(2, 1) / 3, tolerance = 1e-14)

  # Here the kernel itself would round to zero although the local ratio is large.
  f <- turnbull_cond(1:2, 1:2, c(huge, 0), tiny, huge, weights = c(huge, tiny))
  testthat::expect_identical(f$fits[[1L]]$active_rows, 1:2)
  testthat::expect_equal(f$fits[[1L]]$mass, c(2, 1) / 3, tolerance = 1e-14)
  f <- turnbull_cond(1:3, 1:3, c(-huge, 0, huge), huge, huge)
  testthat::expect_identical(f$fits[[1L]]$active_rows, 3L)

  f <- turnbull_cond(1:2, 1:2, c(0, 0), 0, 1, weights = c(1, tiny))
  testthat::expect_identical(f$fits[[1L]]$mass, c(1, tiny))
  testthat::expect_identical(f$fits[[1L]]$active_rows, 1:2)

  testthat::expect_error(turnbull_cond(1:2, 1:2, c(0, 0.5), 0, 1, weights = c(huge, tiny)),
                         "at_index 1.*Positive local weights underflow.*positions: 2")
  testthat::expect_error(turnbull_cond(1:2, 1:2, c(0, 0.5), 0, 1, weights = c(1e300, 1e-100)),
                         "at_index 1.*Positive weights underflow during normalization.*positions: 2")
})

testthat::test_that("nonconverged local fits keep KKT and issue an aggregated notice", {
  left <- c(1, 2, 0)
  right <- c(1, 2, 3)
  w <- c(1, 2, 10)
  warnings <- character()
  f <- withCallingHandlers(
    turnbull_cond(left, right, rep(0, 3), c(0, 9, 0.5), 1, w, maxit = 1L),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  testthat::expect_length(warnings, 1L)
  testthat::expect_match(warnings, "No positive local weights.*2;.*Convergence not confirmed.*1, 3")
  testthat::expect_identical(f$diagnostics$converged, c(FALSE, NA, FALSE))
  testthat::expect_identical(f$diagnostics$status, c("maxit_reached", "no_local_weight", "maxit_reached"))
  ref <- suppressWarnings(turnbull(left, right, weights = w * 0.75, maxit = 1L))
  testthat::expect_identical(f$fits[[1L]]$diagnostics, ref$diagnostics)
  testthat::expect_identical(f$fits[[1L]]$kkt_residual, ref$kkt_residual)
  testthat::expect_gt(f$fits[[1L]]$kkt_residual, f$control$tol)
})

testthat::test_that("conditional argument errors preserve the row and target contract", {
  fit <- function(x = 0:1, at = 0, bandwidth = 1, ...) {
    turnbull_cond(1:2, 1:2, x = x, at = at, bandwidth = bandwidth, ...)
  }
  for (bad in list(0, matrix(0:1), c(0, Inf), factor(0:1), c(1i, 2i))) {
    testthat::expect_error(fit(x = bad), "`x` must be a finite numeric vector")
  }
  testthat::expect_error(fit(x = c(0, NA), na.action = na.fail), "Missing values")
  for (bad in list(numeric(), matrix(0), Inf, NA_real_, "0")) {
    testthat::expect_error(fit(at = bad), "`at` must be a nonempty finite numeric vector")
  }
  for (bad in list(0, -1, c(1, 2), matrix(1), Inf, NA_real_, NA_character_,
                   NULL, "sil", "1", factor("silverman"), c("silverman", "dpik"))) {
    testthat::expect_error(fit(bandwidth = bad), "`bandwidth` must be one")
  }
  testthat::expect_error(fit(ids = c("a", "a")), "unique")
  testthat::expect_error(fit(weights = c(1, -1)), "Observations: 2")
  testthat::expect_error(fit(weights = c(0, 0)), "at least one positive")
  testthat::expect_error(fit(time_origin = 2), "time_origin.*Observations: 1")
  testthat::expect_error(fit(maxit = 0), "`maxit` must be a positive integer-valued scalar")
  testthat::expect_error(turnbull_cond(c(1, 3), c(1, 2), x = c(0, 5), at = 0, bandwidth = 1),
                         "left <= right.*Observations: 2")
})

testthat::test_that("common controls are checked when no target has local weight", {
  fit <- function(...) turnbull_cond(1:2, 1:2, x = 0:1, at = c(8, 9),
                                     bandwidth = 1, ...)
  testthat::expect_error(fit(), "No adjustable target")
  testthat::expect_error(fit(tol = 2), "`tol` must be one finite scalar")
  testthat::expect_error(fit(tol = NA_real_), "`tol` must be one finite scalar")
  testthat::expect_error(fit(maxit = 0), "`maxit` must be a positive integer-valued scalar")
  testthat::expect_error(fit(maxit = 1.5), "`maxit` must be a positive integer-valued scalar")
  testthat::expect_error(fit(maxit = .Machine$integer.max + 1),
                         "`maxit` must be a positive integer-valued scalar")
  testthat::expect_error(fit(representation = "unsupported"), "auto.*dense.*sparse")
  testthat::expect_error(fit(trace = NA), "`trace` must be TRUE or FALSE")
  testthat::expect_error(fit(trace = matrix(TRUE)), "`trace` must be TRUE or FALSE")
})

testthat::test_that("Silverman uses only the active covariates and one width for all targets", {
  x <- c(-2, -1, 0, 1, 3, 4, 5, 1e300)
  w <- c(1, 2, 3, 4, 5, 6, 7, 0)
  at <- c(4, 0, 4)
  time <- seq_along(x)
  h <- stats::bw.nrd0(x[w > 0])
  fit <- turnbull_cond(time, time, x, at, weights = w)
  explicit <- turnbull_cond(time, time, x, at, bandwidth = "silverman", weights = w)
  numeric <- turnbull_cond(time, time, x, at, bandwidth = h, weights = w)
  testthat::expect_identical(fit$bandwidth, h)
  testthat::expect_identical(fit$bandwidth_requested, "silverman")
  testthat::expect_identical(numeric$bandwidth_requested, h)
  testthat::expect_identical(fit$diagnostics$at, at)
  testthat::expect_identical(fit$diagnostics, numeric$diagnostics)
  testthat::expect_identical(fit$fits, explicit$fits)
  testthat::expect_identical(fit$fits, numeric$fits)
  testthat::expect_identical(fit$fits[[1L]], fit$fits[[3L]])
  testthat::expect_identical(turnbull_cond(time, time, x, at, weights = w^2)$bandwidth, h)
  for (j in seq_along(at)) {
    direct <- turnbull(time, time, weights = w * 0.75 * pmax(0, 1 - ((x - at[j])/h)^2))
    testthat::expect_identical(fit$fits[[j]]$regions, direct$regions)
    testthat::expect_identical(fit$fits[[j]]$active_rows, direct$active_rows)
    testthat::expect_equal(fit$fits[[j]]$mass, direct$mass, tolerance = 1e-14)
    testthat::expect_equal(fit$fits[[j]]$loglik, direct$loglik, tolerance = 1e-14)
    testthat::expect_equal(fit$fits[[j]]$fitted_probabilities, direct$fitted_probabilities,
                           tolerance = 1e-14)
  }
})

testthat::test_that("dpik supplies the Epanechnikov support radius directly", {
  testthat::skip_if_not_installed("KernSmooth")
  x <- c(-4, -2, -1, 0, 0.25, 1, 2, 4)
  h <- KernSmooth::dpik(x, kernel = "epanech", canonical = FALSE)
  canonical <- KernSmooth::dpik(x, kernel = "epanech", canonical = TRUE)
  testthat::expect_equal(h / canonical, 15^(1/5), tolerance = 1e-14)
  grid <- KernSmooth::bkde(0, kernel = "epanech", canonical = FALSE, bandwidth = h,
                         range.x = c(-1.5, 1.5) * h, gridsize = 13L)
  testthat::expect_equal(grid$y / max(grid$y), pmax(0, 1 - (grid$x/h)^2), tolerance = 1e-14)

  time <- seq_len(length(x) + 1L)
  at <- c(0, 2, 0)
  covariate <- c(x, 1e300)
  weights <- c(seq_along(x), 0)
  fit <- turnbull_cond(time, time, covariate, at, bandwidth = "dpik", weights = weights)
  numeric <- turnbull_cond(time, time, covariate, at, bandwidth = h, weights = weights)
  testthat::expect_identical(fit$bandwidth_requested, "dpik")
  testthat::expect_identical(fit$bandwidth, h)
  testthat::expect_identical(fit$fits, numeric$fits)
  testthat::expect_identical(fit$diagnostics, numeric$diagnostics)
  for (j in seq_along(at)) {
    direct <- turnbull(time, time, weights = weights * 0.75 * pmax(0, 1 - ((covariate - at[j])/h)^2))
    testthat::expect_identical(fit$fits[[j]]$regions, direct$regions)
    testthat::expect_equal(fit$fits[[j]]$mass, direct$mass, tolerance = 1e-14)
    testthat::expect_equal(fit$fits[[j]]$fitted_probabilities, direct$fitted_probabilities,
                           tolerance = 1e-14)
  }
})

testthat::test_that("bandwidths and local fits preserve the units of the covariate", {
  x <- c(-2, -1, 0, 1, 3, 4, 5)
  at <- c(0, 1, 0)
  time <- seq_along(x)
  methods <- c("silverman", if (requireNamespace("KernSmooth", quietly = TRUE)) "dpik")
  for (method in methods) {
    fit <- turnbull_cond(time, time, x, at, method)
    for (exponent in c(3, -700, 700, 448)) {
      unit <- 2^exponent
      offset <- if (exponent == 448) 2^500 else 0
      scaled <- turnbull_cond(time, time, offset + unit * x, offset + unit * at, method)
      testthat::expect_equal(scaled$bandwidth / unit, fit$bandwidth, tolerance = 1e-14)
      for (j in seq_along(at)) {
        testthat::expect_identical(scaled$fits[[j]]$active_rows, fit$fits[[j]]$active_rows)
        testthat::expect_identical(scaled$fits[[j]]$regions, fit$fits[[j]]$regions)
        testthat::expect_equal(scaled$fits[[j]]$mass, fit$fits[[j]]$mass, tolerance = 1e-14)
      }
    }
  }
})

testthat::test_that("automatic widths report degeneracy without substituting a value", {
  methods <- c("silverman", if (requireNamespace("KernSmooth", quietly = TRUE)) "dpik")
  tiny <- 2^-1074
  huge <- .Machine$double.xmax
  for (method in methods) {
    testthat::expect_error(turnbull_cond(1:2, 1:2, 0:1, 0, method, weights = c(1, 0)),
                           "At least two.*positive base weights.*explicit numeric")
    testthat::expect_error(turnbull_cond(1:2, 1:2, c(4, 4), 4, method),
                           "Active covariate values are all equal.*explicit numeric")
    testthat::expect_error(turnbull_cond(1:2, 1:2, c(0, tiny), 0, method),
                           "not representable.*explicit numeric")
    testthat::expect_error(turnbull_cond(1:3, 1:3, c(0, tiny, huge), 0, method),
                           "Rescaling loses precision.*explicit numeric")
  }
  tied <- c(rep(2, 9), 3, 4)
  fit <- turnbull_cond(seq_along(tied), seq_along(tied), tied, 2)
  testthat::expect_identical(fit$bandwidth, stats::bw.nrd0(tied))
  testthat::expect_identical(fit$fits[[1L]]$active_rows, 1:9)
  if (requireNamespace("KernSmooth", quietly = TRUE)) {
    testthat::expect_error(turnbull_cond(seq_along(tied), seq_along(tied), tied, 2, "dpik"),
                           "Selector failed.*explicit numeric")
    testthat::expect_error(turnbull_cond(1:3, 1:3, c(-huge, 0, huge), 0, "dpik"),
                           "not representable.*explicit numeric")
    clustered <- c(-1, -1, 1e-20 * c(-1, -0.5, -0.25, 0, 0.25, 0.5, 1), 1, 1)
    testthat::expect_error(turnbull_cond(seq_along(clustered), seq_along(clustered),
                                        clustered, 0, "dpik"),
                           "Binning grid too coarse.*explicit numeric")
  }
  full_range <- turnbull_cond(1:3, 1:3, c(-huge, 0, huge), 0)
  testthat::expect_equal(full_range$bandwidth / huge, stats::bw.nrd0(c(-1, 0, 1)),
                         tolerance = 1e-14)

  numeric <- turnbull_cond(1:2, 1:2, c(4, 4), 4, bandwidth = 1L, weights = c(1, 0))
  testthat::expect_identical(numeric$bandwidth_requested, 1L)
  testthat::expect_identical(numeric$bandwidth, 1)
  testthat::expect_identical(numeric$fits[[1L]]$active_rows, 1L)
})

testthat::test_that("a missing optional package affects only dpik", {
  # Mask namespace lookup for a local copy of the selector, even when the
  # recommended package is present in R's system library.
  select <- .turnbull_cond_bandwidth
  environment(select) <- list2env(list(requireNamespace = function(package, quietly) FALSE),
                                  parent = environment(select))
  testthat::expect_error(select("dpik", c(0, 1)), "optional package 'KernSmooth'.*explicit numeric")
  testthat::expect_identical(select("silverman", c(0, 1)), stats::bw.nrd0(c(0, 1)))
  testthat::expect_identical(select(1, c(0, 1)), 1)
})

testthat::test_that("invalid widths returned by an automatic selector are rejected", {
  select <- .turnbull_cond_bandwidth
  lookup <- function(pkg, name) {
    name <- as.character(substitute(name))
    if (name == "bw.nrd0") return(function(x) invalid)
    getExportedValue(as.character(substitute(pkg)), name)
  }
  environment(select) <- list2env(list(`::` = lookup), parent = environment(select))
  for (invalid in list(0, -1, NA_real_, Inf, numeric(), c(1, 2))) {
    testthat::expect_error(select("silverman", c(0, 1)),
                           "selector returned an invalid width.*explicit numeric")
  }
})
