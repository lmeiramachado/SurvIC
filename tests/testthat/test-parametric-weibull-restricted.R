test_that("the protected Weibull restart recovers the vignette intercept LR", {
  skip_if_not_installed("survival")
  data("bcSynthetic", package = "SurvIC", envir = environment())
  d <- transform(bcSynthetic, log_nodes = log2(1 + nodes),
                 hormone_yes = as.double(hormone == "yes"))
  formula <- survival::Surv(left, right, type = "interval2") ~ log_nodes + hormone_yes
  fit <- survic_parametric(formula, d, "weibull", time_origin = 0)
  expect_identical(fit$status, "ok")

  start <- fit$working$theta
  start[1L] <- 0
  J <- .parametric_intercept_transform(fit$problem, length(start))
  kernel <- .parametric_linear_kernel(.parametric_weibull_likelihood, J)
  original <- .parametric_optimize(fit$problem, start, NULL, seq_along(start)[-1L],
                                   fit$tol, fit$maxit, kernel)
  expect_true(original$status %in% c("ok", "score_not_converged"))

  aft <- .parametric_public_lr(fit, "(Intercept)", 0, "aft")
  ph <- .parametric_public_lr(fit, "log_baseline_multiplier", 0, "ph")
  expect_identical(aft, ph)
  expect_identical(aft$status, "ok")
  expect_identical(aft$df, 1L)
  expect_lte(aft$restricted$score, fit$tol)
  if (original$status == "ok") {
    original$theta <- drop(J %*% original$theta)
    expect_identical(aft$restricted, original)
  } else {
    expect_gt(aft$restricted$evaluations, original$evaluations)
  }
  expect_lte(aft$restricted$loglik, fit$loglik)
  beta_work <- aft$restricted$theta[seq_len(ncol(fit$problem$x))]
  beta <- drop(.parametric_location_jacobian(fit$problem) %*% beta_work)
  expect_equal(beta[1L], 0, tolerance = 1e-12)
  expect_equal(aft$restricted$loglik, -2258.826982272359, tolerance = 1e-10)
  expect_equal(aft$statistic, 1716.387791231601, tolerance = 1e-10)

  d$left[d$left == 0] <- NA_real_
  r <- survival::survreg(
    survival::Surv(left, right, type = "interval2") ~ 0 + log_nodes + hormone_yes,
    data = d, dist = "weibull", init = c(5.4, 9.8, log(8.8))
  )
  expect_equal(aft$restricted$loglik, as.numeric(stats::logLik(r)), tolerance = 1e-10)
  log_p <- stats::pchisq(aft$statistic, aft$df, lower.tail = FALSE, log.p = TRUE)
  expect_equal(log_p, -862.1442573612231, tolerance = 1e-10)
  expect_lt(log_p, log(.Machine$double.xmin) + log(.Machine$double.eps))
  expect_identical(aft$p.value, 0)

  years <- transform(d, left = 2 + left / 365.25, right = 2 + right / 365.25)
  f <- survic_parametric(formula, years, "weibull", time_origin = 2)
  same <- .parametric_public_lr(f, "(Intercept)", -log(365.25), "aft")
  expect_identical(same$status, "ok")
  expect_equal(same$statistic, aft$statistic, tolerance = 1e-10)
})

test_that("the restricted retry is bounded and retains unverified results as unavailable", {
  problem <- .parametric_problem(c(1, 2), c(3, Inf))
  fit <- list(problem = problem, family = "weibull", status = "ok", loglik = -10,
              tol = 1e-8, maxit = 500L,
              existence = list(status = "finite", reason = "bounded_interior_likelihood_superlevel"))
  start <- c(0, 0)
  J <- diag(2L)
  original <- list(status = "score_not_converged", loglik = -20, theta = start,
                   evaluations = 5L)
  regular <- list(status = "ok", loglik = -15, theta = c(0, .3), evaluations = 3L)
  calls <- list()
  first <- original
  retry <- regular
  local_mocked_bindings(.parametric_optimize = function(problem, start, log_sigma, free,
                                                       tol, maxit, likelihood) {
    calls[[length(calls) + 1L]] <<- list(start = start, free = free, tol = tol, maxit = maxit)
    if (length(calls) == 1L) first else retry
  }, .package = "SurvIC")
  run <- function(value = fit, index = 1L, log_sigma = NULL,
                  kernel = .parametric_weibull_likelihood) {
    calls <<- list()
    .parametric_restricted_lr(value, if (is.null(log_sigma)) start else start[1L],
                              index, log_sigma, kernel,
                              if (is.null(log_sigma)) J else diag(1L))
  }
  result <- run()
  expect_identical(result$status, "ok")
  expect_length(calls, 2L)
  expect_identical(calls[[2L]], list(start = c(0, log(log(3))), free = 2L,
                                    tol = fit$tol, maxit = fit$maxit))
  expect_identical(result$restricted$evaluations, 8L)
  expect_equal(result$statistic, 10)

  for (attempt in list(modifyList(regular, list(status = "score_not_converged")),
                       modifyList(regular, list(theta = c(.1, .3))),
                       modifyList(regular, list(loglik = -21)),
                       modifyList(regular, list(loglik = -9)))) {
    retry <- attempt
    result <- run()
    expect_length(calls, 2L)
    expect_identical(result$status, original$status)
    expect_identical(result$restricted, original)
    expect_true(is.na(result$p.value))
  }

  first <- modifyList(original, list(status = "weak_information", score = 0,
                                    eigenvalues = c(1, 0)))
  retry <- regular
  result <- run()
  expect_length(calls, 2L)
  expect_identical(result$status, "ok")
  expect_equal(result$statistic, 10)
  expect_identical(result$restricted$evaluations, 8L)

  for (information in list(c(1, 0), c(1, 1e-10))) {
    retry <- modifyList(regular, list(status = "weak_information", score = 0,
                                     eigenvalues = information))
    result <- run()
    expect_length(calls, 2L)
    expect_identical(result$status, "weak_information")
    expect_identical(result$restricted, first)
    expect_true(is.na(result$statistic))
    expect_true(is.na(result$p.value))
  }

  retry <- regular
  first <- regular
  result <- run()
  expect_length(calls, 1L)
  expect_identical(result$restricted, regular)

  first <- original
  expect_identical(run(index = 2L)$status, original$status)
  expect_length(calls, 1L)
  expect_identical(run(kernel = .parametric_gamma_likelihood)$status, original$status)
  expect_length(calls, 1L)
  expect_identical(run(modifyList(fit, list(family = "lognormal")))$status, original$status)
  expect_length(calls, 1L)
  expect_identical(run(modifyList(fit, list(existence = list(reason = "shape_zero_not_excluded"))))$status,
                   original$status)
  expect_length(calls, 1L)
  expect_identical(run(modifyList(fit, list(problem = .parametric_problem(c(0, 2), c(1, Inf)))))$status,
                   original$status)
  expect_length(calls, 1L)

  first$theta <- 0
  expect_identical(run(log_sigma = 0)$status, original$status)
  expect_length(calls, 1L)
})
