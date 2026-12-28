time_conflict_search <- function(problem) {
  x <- .parametric_proof_design(problem$z)$x
  L <- problem$left
  R <- problem$right
  profile <- do.call(paste, lapply(seq_len(ncol(x)), function(j) sprintf("%a", x[, j])))
  bilateral <- profile %in% intersect(profile[L > 0], profile[is.finite(R)])
  bounded <- .parametric_cert_rank(unique(x[bilateral, , drop = FALSE]))
  old <- .parametric_time_conflict(x, L, R, profile, bounded)
  new <- .parametric_time_conflict_nnls(x, L, R, profile, bilateral, bounded, old)
  list(old = old, new = new, x = x)
}

test_that("a candidate basis needs exact equations and all positive weights", {
  x <- cbind(1, c(0, -1, 1, 1), c(0, 0, 2^-40, 0))
  expect_false(.parametric_time_conflict_basis(x, 1L, c(2L, 3L)))
  expect_true(.parametric_time_conflict_basis(x, 1L, c(2L, 4L)))
  x <- cbind(1, c(0, 0, 1, 2))
  expect_false(.parametric_time_conflict_basis(x, 1L, c(2L, 3L)))
  expect_false(.parametric_time_conflict_basis(x, 4L, c(2L, 3L)))
  p <- .parametric_problem(c(1, 2, 2), c(2, Inf, Inf), cbind(z = c(0, -1, 1)))
  expect_identical(time_conflict_search(p)$new, list(found = FALSE, full = FALSE))
})

test_that("two partial time conflicts can certify full rank together", {
  p <- .parametric_problem(c(1, 1, 3, 3, 6, 6), c(2, 5, Inf, Inf, Inf, Inf),
                           rbind(c(0, 0), c(0, 0), c(-1, 0), c(1, 0), c(0, -1), c(0, 1)))
  search <- time_conflict_search(p)
  expect_identical(search$old, list(found = TRUE, full = FALSE))
  expect_true(.parametric_time_conflict_basis(search$x, 1L, 3:4))
  expect_true(.parametric_time_conflict_basis(search$x, 2L, 5:6))
  expect_equal(qr(search$x[3:4, , drop = FALSE])$rank, 2L)
  expect_equal(qr(search$x[5:6, , drop = FALSE])$rank, 2L)
  expect_equal(qr(search$x[3:6, , drop = FALSE])$rank, 3L)
  expect_identical(search$new, list(found = TRUE, full = TRUE))
  for (family in c("weibull", "lognormal", "loglogistic")) {
    fit <- .parametric_fit(p, family)
    expect_identical(fit$existence$status, "finite")
    expect_identical(fit$status, "ok")
    expect_true(all(is.finite(fit$location)))
  }
})

test_that("a time conflict does not suppress verified multivariate separation", {
  p <- .parametric_problem(
    c(1, 3, 3, 1, 4, 3, 3), c(2, Inf, Inf, 2, Inf, Inf, Inf),
    rbind(c(0, 0, 0), c(-1, 0, 0), c(1, 0, 0), c(0, 1, 1),
          c(0, 1, 0), c(-1, 0, 0), c(1, 0, 0))
  )
  search <- time_conflict_search(p)
  expect_true(.parametric_time_conflict_basis(search$x, 1L, 2:3))
  expect_identical(search$new, list(found = TRUE, full = FALSE))
  # This direction improves only row 5 (right censored).
  expect_equal(drop(search$x %*% c(0, 0, 1, -1)), c(0, 0, 0, 0, 1, 0, 0),
               tolerance = 0)
  for (family in c("weibull", "lognormal", "loglogistic")) {
    fit <- .parametric_fit(p, family)
    expect_identical(fit$existence$reason, "verified_multivariate_recession")
    expect_identical(fit$status, "separation")
    expect_null(.parametric_inference(fit)$aft)
  }
})

test_that("higher-dimensional time conflict search agrees with survreg on bcSynthetic", {
  dataset <- new.env(parent = emptyenv())
  utils::data("bcSynthetic", package = "SurvIC", envir = dataset)
  d <- dataset$bcSynthetic
  d$response <- survival::Surv(replace(d$left, d$left == 0, NA_real_),
                                d$right, type = "interval2")
  formulas <- list(
    response ~ age + menopause + size + factor(grade),
    response ~ age + menopause + hormone + size + factor(grade),
    response ~ age + menopause + hormone + size + factor(grade) + prog_recp + estrg_recp
  )
  for (formula in formulas) {
    x <- stats::model.matrix(formula, d)
    p <- .parametric_problem(d$left, d$right, x[, -1L, drop = FALSE])
    search <- time_conflict_search(p)
    expect_identical(search$old, list(found = FALSE, full = FALSE))
    expect_identical(search$new, list(found = TRUE, full = FALSE))
    for (family in c("weibull", "lognormal", "loglogistic")) {
      fit <- .parametric_fit(p, family)
      reference <- survival::survreg(formula, d, dist = family)
      expect_identical(fit$existence$status, "finite")
      expect_identical(fit$status, "ok")
      expect_equal(fit$location, stats::coef(reference), tolerance = 1e-6)
      expect_equal(fit$sigma, reference$scale, tolerance = 1e-6)
      expect_equal(fit$loglik, as.numeric(stats::logLik(reference)), tolerance = 1e-8)
      eta <- drop(x %*% stats::coef(reference))
      cdf <- switch(family,
        weibull = function(t) pweibull(t, shape = 1 / reference$scale, scale = exp(eta)),
        lognormal = function(t) plnorm(t, meanlog = eta, sdlog = reference$scale),
        loglogistic = function(t) plogis(log(t), location = eta, scale = reference$scale)
      )
      expect_equal(exp(fit$log_probability), cdf(p$right) - cdf(p$left), tolerance = 1e-6)
    }
  }
})
