.weibull_refinement_fixture <- function() {
  visits <- rep(c(1, 2), each = 100L)
  event <- c(seq_len(100L) <= 49L, seq_len(100L) <= 50L)
  list(problem = .parametric_problem(ifelse(event, 0, visits), ifelse(event, visits, Inf)),
       theta = c(9.4578772524580167, 3.1744572260687327),
       linux = list(reference = c(9.4578367292584087, 3.1744528569256030),
                    openblas = c(9.4578551070636028, 3.1744548259489442)),
       aft = matrix(c(4153.7252129322555, 455.38357081955406,
                      455.38357081955406, 49.997149691069082), 2L),
       ph = matrix(c(0.021190987781347834, -0.73109699079354163,
                     -0.73109699079354163, 49.997149691069082), 2L))
}

.weibull_refinement_point <- function(problem, theta) {
  value <- .parametric_weibull_likelihood(problem, theta, information = TRUE)
  list(theta = theta, status = "ok", value = value, loglik = value$loglik,
       score = max(abs(value$score)) / 200,
       eigenvalues = eigen(value$information, symmetric = TRUE, only.values = TRUE)$values,
       optimizer_code = 0L, evaluations = 1L)
}

test_that("the refinement corrects both reported endpoints and a flat-direction perturbation", {
  d <- .weibull_refinement_fixture()
  p <- d$problem
  optimum <- .weibull_refinement_point(p, d$theta)
  flat <- eigen(optimum$value$information, symmetric = TRUE)$vectors[, 2L]
  starts <- c(d$linux, list(flat = d$theta + 5e-5 * flat))
  for (theta in starts) {
    original <- .weibull_refinement_point(p, theta)
    expect_lte(original$score, 1e-8)
    result <- .parametric_refine_weibull(p, original, 1e-8)
    expect_identical(result$status, "refined")
    expect_lte(result$evaluations, 6L)
    expect_gt(result$accepted, 0L)
    fit <- result$fit
    expect_identical(fit$evaluations, original$evaluations + result$evaluations)
    expect_lte(fit$score, 1e-8)
    expect_equal(fit$loglik, -138.60943477844235, tolerance = 1e-13)
    k <- exp(-fit$theta[2L])
    expect_equal(k, 0.041816794992557376, tolerance = 1e-8)
    expect_equal(fit$theta[1L], d$theta[1L], tolerance = 1e-8)
    expect_identical(fit$value, .parametric_weibull_likelihood(p, fit$theta, information = TRUE))
    m <- list(problem = p, family = "weibull", fixed_sigma = NULL, status = "ok",
              working = fit, shape = k, sigma = exp(fit$theta[2L]), log_sigma = fit$theta[2L],
              location = setNames(fit$theta[1L], "(Intercept)"))
    expect_equal(drop(.parametric_predict(m, times = c(1, 2))$distribution),
                 c(.49, .50), tolerance = 1e-9)
    info <- .parametric_inference(m)
    J <- info$jacobian_ph_from_aft
    expect_equal(unname(info$aft$covariance), d$aft, tolerance = 1e-8)
    expect_equal(unname(info$ph$covariance), unname(J %*% d$aft %*% t(J)), tolerance = 1e-8)
    expect_equal(unname(info$ph$covariance), d$ph, tolerance = 1e-8)
  }
})

test_that("the refinement screens negligible and numerically unsafe corrections", {
  d <- .weibull_refinement_fixture()
  p <- d$problem
  optimum <- .weibull_refinement_point(p, d$theta)
  idle <- .parametric_refine_weibull(p, optimum, 1e-8)
  expect_identical(idle$status, "negligible")
  expect_identical(idle$fit, optimum)
  expect_identical(idle$evaluations, 0L)
  start <- .weibull_refinement_point(p, d$linux$reference)
  for (H in list(matrix(c(1, 1, 0, 1), 2L), diag(c(1, -1)),
                 diag(c(1, 1e-10)), diag(c(1, NA_real_)))) {
    bad <- start
    bad$value$information <- H
    bad$eigenvalues <- NULL
    result <- .parametric_refine_weibull(p, bad, 1e-8)
    expect_identical(result$status, "unsafe")
    expect_identical(result$fit, bad)
    expect_identical(result$evaluations, 0L)
  }
  bad <- start
  bad$value$score[1L] <- Inf
  expect_identical(.parametric_refine_weibull(p, bad, 1e-8)$status, "unsafe")
  bad <- start
  bad$theta <- bad$theta[-2L]
  expect_identical(.parametric_refine_weibull(p, bad, 1e-8)$status, "unsafe")
})

test_that("refinement damps a rejected full step and retains the original when every trial fails", {
  d <- .weibull_refinement_fixture()
  p <- d$problem
  start <- .weibull_refinement_point(p, d$linux$reference)
  count <- 0L
  reject_first <- function(...) {
    count <<- count + 1L
    value <- .parametric_weibull_likelihood(...)
    if (count == 1L) value$loglik <- start$loglik - 1
    value
  }
  damped <- .parametric_refine_weibull(p, start, 1e-8, likelihood = reject_first)
  expect_identical(damped$status, "refined")
  expect_gt(damped$evaluations, damped$accepted)
  expect_identical(damped$evaluations, count)
  expect_lte(damped$fit$score, 1e-8)
  reject_all <- function(...) list(status = "outside_numeric_range", loglik = -Inf)
  rejected <- .parametric_refine_weibull(p, start, 1e-8, likelihood = reject_all)
  expect_identical(rejected$status, "rejected")
  expect_identical(rejected$evaluations, 3L)
  expect_identical(rejected$accepted, 0L)
  expect_identical(rejected$fit, start)
})

test_that("unrestricted Weibull fitting refines a regular endpoint with or without gamma recovery", {
  d <- .weibull_refinement_fixture()
  p <- d$problem
  native <- .weibull_refinement_point(p, d$linux$reference)
  recovered <- .weibull_refinement_point(p, d$linux$openblas)
  runs <- native
  testthat::local_mocked_bindings(
    .parametric_optimize = function(...) runs,
    .parametric_recover_gamma = function(...) {
      list(status = "recovered", evaluations = recovered$evaluations, fit = recovered)
    },
    .package = "SurvIC"
  )
  for (via_gamma in c(FALSE, TRUE)) {
    if (via_gamma) runs$status <- "score_not_converged"
    fit <- .parametric_fit(p)
    expect_identical(fit$status, "ok")
    expect_identical(!is.null(fit$recovery), via_gamma)
    expect_equal(fit$shape, exp(-d$theta[2L]), tolerance = 1e-8)
    expect_equal(unname(fit$location), d$theta[1L], tolerance = 1e-8)
    expect_equal(unname(.parametric_inference(fit)$aft$covariance), d$aft, tolerance = 1e-8)
    expect_identical(fit$log_probability, fit$working$value$log_probability)
    expect_identical(fit$loglik, fit$working$value$loglik)
    expect_identical(fit$log_sigma, unname(fit$working$theta[2L]))
    expect_identical(fit$evaluations, 3L + fit$working$evaluations - as.integer(!via_gamma))
  }
})
