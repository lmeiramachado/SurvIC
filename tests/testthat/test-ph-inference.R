ph_inference_visit <- function(counts, later = 1) {
  data.frame(left = rep(c(-Inf, 1, -Inf, later), as.vector(t(counts))),
             right = rep(c(1, Inf, later, Inf), as.vector(t(counts))),
             group = rep(0:1, rowSums(counts)))
}

ph_inference_case <- function(d, ...) {
  .ph_inference(.ph_problem(d$left, d$right, as.matrix(d["group"]), 0), ...)
}

test_that("individual bootstrap agrees with analytic estimates and restores RNG", {
  d <- ph_inference_visit(rbind(c(8, 12), c(14, 6)))
  state <- ph_inference_case(d)
  expect_identical(.ph_inference(state$problem, state$fit)$fit, state$fit)
  wrong <- state$problem
  wrong$z <- wrong$z[nrow(wrong$z):1L, , drop = FALSE]
  wrong$scaling <- .ph_design(wrong$z)
  expect_error(.ph_inference(wrong, state$fit), "does not match")
  set.seed(133)
  indices <- replicate(20L, sample.int(nrow(d), replace = TRUE))
  previous <- .Random.seed
  boot <- .ph_bootstrap(state, 20L, seed = 133L)
  expect_identical(.Random.seed, previous)
  expect_identical(boot, .ph_bootstrap(state, 20L, seed = 133L))
  expect_equal(boot$estimates, .ph_bootstrap(state, 20L, indices = indices)$estimates)
  exact <- apply(indices, 2, function(i) {
    rate <- tapply(is.infinite(d$right[i]), d$group[i], mean)
    log(log(rate[2L]) / log(rate[1L]))
  })
  expect_equal(drop(boot$estimates), unname(exact), tolerance = 3e-7)
  expect_equal(unname(boot$covariance[1, 1]), stats::var(exact), tolerance = 3e-7)
  expect_equal(c(boot$requested, boot$attempted, boot$valid, boot$recovered, boot$failed),
               c(20, 20, 20, 0, 0))
  expect_true(is.finite(boot$mcse_se))
  expect_error(.ph_bootstrap(state, 2, indices = matrix(1, 2, 2)), "row indices")
  expect_error(.ph_bootstrap(state, 1), "integer")
  expect_error(.ph_bootstrap(state, seed = Inf), "seed")
})

test_that("failed draws remain in the denominator and conditional covariance is diagnostic", {
  d <- ph_inference_visit(rbind(c(8, 12), c(14, 6)))
  state <- ph_inference_case(d)
  indices <- cbind(1:40, c(rep(1, 20), rep(40, 20)), rep(1:20, 2), c(2:40, 40))
  boot <- .ph_bootstrap(state, 4L, indices = indices)
  expect_identical(boot$status, "conditional_on_valid")
  expect_identical(boot$diagnostics$status, c("ok", "separation_complete", "not_identified", "ok"))
  expect_equal(c(boot$requested, boot$attempted, boot$valid, boot$failed), c(4, 4, 2, 2))
  expect_true(all(is.na(boot$covariance)))
  expect_equal(boot$conditional$covariance, stats::cov(boot$estimates[c(1, 4), , drop = FALSE]))
  expect_true(all(is.na(boot$estimates[2:3, ])))
  ci <- .ph_confint(state, method = "wald", bootstrap = boot)
  expect_true(all(is.na(ci$coefficient)))
  expect_true(all(ci$endpoints == "bootstrap_unavailable"))
  limited <- .ph_inference(state$problem, state$fit, maxit = 1L)
  exhausted <- .ph_bootstrap(limited, 2L, indices = indices[, c(1, 4)])
  expect_equal(exhausted$failed, 2)
  expect_identical(exhausted$diagnostics$optimizer_status, rep("maxit", 2))
  expect_true(all(is.na(exhausted$covariance)))
  interval <- .ph_confint(limited)
  expect_true(all(is.na(interval$coefficient)))
  expect_true(all(interval$endpoints != "ok"))
})

test_that("profile LR and confidence limits agree with a one-visit binomial model", {
  d <- ph_inference_visit(rbind(c(8, 12), c(14, 6)))
  state <- ph_inference_case(d)
  d$event <- is.finite(d$right)
  fit <- stats::glm(event ~ group, d, family = stats::binomial("cloglog"))
  ll <- function(beta) {
    restricted <- stats::glm(event ~ 1, d, offset = beta * d$group,
                             family = stats::binomial("cloglog"))
    2 * as.numeric(logLik(fit) - logLik(restricted))
  }
  critical <- stats::qchisq(.95, 1)
  target <- function(beta) ll(beta) - critical
  expected <- c(stats::uniroot(target, c(-1, .5), tol = 1e-10)$root,
                stats::uniroot(target, c(1, 2), tol = 1e-10)$root)
  lr <- .ph_lr(state)
  expect_equal(lr$statistic, ll(0), tolerance = 1e-10)
  expect_equal(lr$p.value, stats::pchisq(ll(0), 1, lower.tail = FALSE))
  expect_lte(lr$restricted$kkt, state$tol)
  expect_equal(drop(.ph_confint(state)$coefficient), setNames(expected, c("lower", "upper")),
               tolerance = 2e-6)
  boot <- .ph_bootstrap(state, 20L, seed = 133L)
  tab <- .ph_inference_table(state, boot, interval = "wald")$table
  expect_equal(tab$se, unname(boot$se))
  expect_equal(tab$lower, exp(unname(state$fit$beta - stats::qnorm(.975) * boot$se)))
  expect_identical(tab$interval_method, "normal_bootstrap_wald")
  expect_identical(tab$test_method, "profile_lr_chisq")
  expect_equal(tab$p.value, lr$p.value)
  expect_identical(.ph_lr(state, 1e100)$status, "profile_unavailable")
})

test_that("nonregular original fits keep their reasons and suppress regular inference", {
  d <- ph_inference_visit(rbind(c(10, 10), c(10, 10)), later = 2)
  flat <- ph_inference_case(d)
  separated <- ph_inference_case(ph_inference_visit(rbind(c(0, 20), c(10, 10))))
  d$x <- rep(0:9, length.out = nrow(d))
  d$near <- d$x + 1e-6 * d$group
  weak <- .ph_inference(.ph_problem(d$left, d$right, as.matrix(d[c("x", "near")]), 0))
  expect_identical(flat$status, "not_identified")
  expect_identical(separated$status, "separation_partial")
  expect_identical(weak$status, "weak_identification")
  for (state in list(flat, separated, weak)) {
    expect_true(is.na(.ph_lr(state)$p.value))
    expect_true(all(is.na(.ph_confint(state)$coefficient)))
    boot <- .ph_bootstrap(state, 5L, seed = 12L)
    expect_equal(c(boot$requested, boot$attempted, boot$valid, boot$failed), c(5, 0, 0, 0))
    expect_identical(boot$original_status, state$status)
  }
})

test_that("bootstrap and profile recovery keep the full KKT tolerance", {
  replay <- function(seed, beta) {
    set.seed(seed)
    group <- stats::rbinom(120L, 1, .5)
    time <- 2 * stats::rexp(120L) * exp(-group * beta)
    cuts <- c(.25, .6, 1.1, 1.8, 3, 4)
    j <- findInterval(time, cuts)
    data.frame(left = c(-Inf, cuts)[j + 1L], right = c(cuts, Inf)[j + 1L], group = group)
  }
  d <- replay(391001L, 0)
  state <- ph_inference_case(d)
  set.seed(491001L)
  indices <- replicate(25L, sample.int(120L, replace = TRUE))
  boot <- .ph_bootstrap(state, 2L, indices = indices[, c(1, 25)])
  expect_true(boot$diagnostics$status[2L] %in% c("ok", "recovered"))
  if (boot$diagnostics$status[2L] == "recovered") {
    expect_gt(boot$diagnostics$initial_kkt[2L], state$tol)
  }
  expect_lte(boot$diagnostics$kkt[2L], state$tol)
  expect_lte(boot$diagnostics$coef_residual[2L], state$tol)
  state <- ph_inference_case(replay(401009L, .6))
  original <- serialize(state$fit, NULL)
  ci <- .ph_confint(state)
  expect_equal(ci$coefficient[1, "upper"], .962536236664076, tolerance = 2e-6)
  evaluated <- as.list(state$profiles)
  expect_true(all(vapply(evaluated, function(x) identical(x$initial_optimizer_status, "converged") ||
    identical(x$recovery, "recovered"), logical(1))))
  expect_true(all(vapply(evaluated, function(x) x$kkt <= state$tol &&
    all(x$baseline$increment >= 0) && all(diff(x$baseline$cumulative) >= 0), logical(1))))
  expect_identical(serialize(state$fit, NULL), original)
})
