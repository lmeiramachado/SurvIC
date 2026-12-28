.test_symmetric_data <- function(n, family, variables, beta, sigma, schedule, heavy) {
  data <- data.frame(x = rnorm(n), group = factor(sample(c("A", "B"), n, replace = TRUE)))
  formula <- if (length(variables)) reformulate(variables) else ~1
  design <- model.matrix(formula, data)
  generator <- if (family == "lognormal") rnorm else rlogis
  T <- exp(.2 + drop(design[, -1L, drop = FALSE] %*% beta) + sigma * generator(n))
  cuts <- if (heavy) c(.5, .8, 1.15, 1.7) else c(.22, .45, .8, 1.25, 2, 3.2, 5.5)
  ends <- vapply(seq_len(n), function(i) {
    visits <- cuts
    if (schedule == "irregular") {
      kept <- runif(length(cuts)) < if (data$group[i] == "A") .85 else .73
      visits <- sort(cuts[kept] * exp(runif(sum(kept), -.20, .20)))
      if (!length(visits)) visits <- cuts[1L]
    }
    c(max(c(0, visits[visits < T[i]])), min(c(visits[visits >= T[i]], Inf)))
  }, numeric(2L))
  data$left <- ends[1L, ]
  data$right <- ends[2L, ]
  list(data = data, z = design[, -1L, drop = FALSE],
       truth = setNames(c(.2, beta, log(sigma)), c(colnames(design), "log_sigma")))
}

test_that("analytic score and information match differences of an independent likelihood", {
  z <- cbind(x = c(-1, .2, 1, -.4, .8, -.8, .35))
  p <- .parametric_problem(c(0, .8, 2, .4, 1, 0, 0),
                                     c(.6, 1.4, Inf, .45, Inf, 2.2, Inf), z)
  h <- 2e-4
  for (family in c("lognormal", "loglogistic")) {
    F <- if (family == "lognormal") pnorm else plogis
    oracle <- function(v) {
      loc <- drop(p$x %*% v[1:2])
      S <- exp(v[3])
      sum(log(F((log(p$right) - loc)/S) - F((log(p$left) - loc)/S)))
    }
    for (theta in list(c(.1, -.15, log(.6)), c(-.3, .45, log(1.3)))) {
      e <- .parametric_symmetric_likelihood(p, theta, information = TRUE, family = family)
      delta <- h * diag(3)
      score <- vapply(1:3, function(j) {
        d <- delta[, j]
        (oracle(theta + d) - oracle(theta - d))/(2 * h)
      }, 0)
      information <- vapply(1:3, function(j) {
        vapply(1:3, function(i) {
          a <- delta[, i]
          b <- delta[, j]
          -(oracle(theta + a + b) - oracle(theta + a - b) -
              oracle(theta - a + b) + oracle(theta - a - b))/(4 * h^2)
        }, 0)
      }, numeric(3))
      expect_equal(e$loglik, oracle(theta), tolerance = 1e-13)
      expect_equal(unname(e$score), score, tolerance = 4e-7)
      expect_equal(unname(e$information), information, tolerance = 3e-6)
      expect_identical(unname(e$log_probability[7L]), 0)
      fixed <- .parametric_symmetric_likelihood(p, theta[1:2], theta[3], TRUE, family)
      expect_identical(fixed$loglik, e$loglik)
      expect_identical(fixed$information, e$information[1:2, 1:2, drop = FALSE])
    }
  }
})

test_that("tail and narrow probabilities agree with independent density integration", {
  for (family in c("lognormal", "loglogistic")) {
    density <- if (family == "lognormal") dnorm else dlogis
    for (design in list(c(0, .499), c(0, .501), c(12, .04), c(31.99, .02), c(32.01, .02),
                        c(-40, 1e-7), c(100, 1e-8), c(-80, .02), c(710, 1e-6),
                        c(1e8, 1e-9), c(1e8, 5e-8))) {
      # Use L = 1 to decouple the relative width from exp(a).
      l <- 1
      r <- 1 + design[2]
      sigma <- if (design[2] < .Machine$double.eps) .1 else 1
      p <- .parametric_problem(l, r)
      a <- design[1]
      d <- log1p(r - l)/sigma
      e <- .parametric_symmetric_likelihood(p, c(-a * sigma, log(sigma)), information = TRUE, family = family)
      shift <- density(a, log = TRUE)
      integrand <- if (family == "lognormal") {
        function(v) exp(-(v * d) * (a + v * d/2))
      } else {
        function(v) exp(density(a + v*d, log = TRUE) - shift)
      }
      result <- integrate(integrand, 0, 1, rel.tol = 1e-11)$value
      expected <- shift + log(d) + log(result)
      expect_identical(e$status, "ok")
      expect_lte(abs(e$loglik - expected), max(1e-9, 2 * .Machine$double.eps * abs(expected)))
      expect_true(all(is.finite(c(e$score, e$information))))
      moment <- function(fn) integrate(function(v) integrand(v) * fn(a + v*d),
                                        0, 1, rel.tol = 1e-10)$value/result
      first <- if (family == "lognormal") function(u) -u else function(u) 1 - 2*plogis(u)
      second <- if (family == "lognormal") function(u) rep(-1, length(u)) else {
        function(u) -2*plogis(u)*plogis(-u)
      }
      s1 <- function(u) -first(u)/sigma
      s2 <- function(u) -1 - u*first(u)
      score <- c(moment(s1), moment(s2))
      # Center the conditional scores before computing their covariance.
      imm <- -moment(function(u) second(u)/sigma^2 + (s1(u) - score[1])^2)
      imq <- -moment(function(u) (first(u) + u*second(u))/sigma +
                       (s1(u) - score[1])*(s2(u) - score[2]))
      iqq <- -moment(function(u) u*first(u) + u^2*second(u) + (s2(u) - score[2])^2)
      expect_equal(unname(e$score), score, tolerance = 1e-8)
      expect_equal(unname(e$information), matrix(c(imm, imq, imq, iqq), 2), tolerance = 1e-8)
    }
    L <- 1e250
    R <- L + 2e234
    expect_identical(log(L), log(R))
    p <- .parametric_problem(L, R)
    e <- .parametric_symmetric_likelihood(p, c(log(L), 0), information = TRUE, family = family)
    expect_equal(e$loglik, density(0, log = TRUE) + log(log1p((R-L)/L)), tolerance = 1e-13)
    expect_equal(unname(e$score[2L]), -1, tolerance = 1e-13)
  }
})

.test_symmetric_cases <- function() {
  # With a common inspection at 1, z1 + z2 separates the outcomes.
  separation <- list(left = c(0, 0, 1, 1), right = c(1, 1, Inf, Inf),
                     z = rbind(c(0, 1), c(1, 0), c(0, 2), c(2, 0)))
  collapse <- list(left = c(1, 4), right = c(2, 8), z = cbind(z = c(0, 1)))
  almost_collapse <- list(left = c(rep(1, 30), 2.001, rep(4, 30), 8.004),
                          right = c(rep(2, 30), 3, rep(8, 30), 12),
                          z = cbind(z = rep(0:1, each = 31)))
  visits <- function(time, yes, no) {
    list(left = rep(c(0, time), c(yes, no)), right = rep(c(time, Inf), c(yes, no)))
  }
  combine <- function(times, yes, no, z = NULL) {
    cases <- Map(visits, times, yes, no)
    list(left = unlist(lapply(cases, "[[", "left")), right = unlist(lapply(cases, "[[", "right")),
         z = if (is.null(z)) NULL else cbind(z = rep(z, yes + no)))
  }
  current_regular <- combine(c(.5, 2), c(5, 15), c(15, 5))
  descending <- combine(c(.5, 2), c(15, 5), c(5, 15))
  # A nonsaturated current-status design with mixed outcomes per profile.
  unresolved <- combine(rep(c(.5, 2), 3), rep(c(6, 14), 3), rep(c(14, 6), 3), rep(0:2, each = 2))
  list(separation = separation, scale_collapse = collapse, near_collapse = almost_collapse,
       no_information = list(left = 0, right = Inf),
       single_visit = visits(1, 1, 39), current_regular = current_regular,
       shape_zero = descending, inconclusive = unresolved)
}

test_that("verified directions and identification guard inference", {
  designs <- .test_symmetric_cases()
  expected <- c("separation", "scale_collapse", "ok", "no_information", "not_identified", "ok",
                "shape_zero_boundary", "existence_inconclusive")
  for (family in c("lognormal", "loglogistic")) {
    for (i in seq_along(designs)) {
      fit <- do.call(.survic_parametric, c(designs[[i]], list(family = family)))
      expect_identical(fit$status, expected[i], info = paste(family, names(designs)[i]))
      if (fit$status != "ok") {
        expect_identical(.parametric_inference(fit)$status, fit$status)
        expect_true(is.na(.parametric_lr(fit, c(log_sigma = 0))$p.value))
      }
      if (names(designs)[i] == "near_collapse") expect_lt(fit$sigma, .25)
    }
    x <- rep(c(-1, 0, 1), each = 4L)
    near <- cbind(x = x, near = x + (x == 0) * 1e-6)
    left <- rep(c(0, .5, 1.3, 1.9), 3L)
    right <- rep(c(.5, 1.3, 1.9, Inf), 3L)
    fit <- .survic_parametric(left, right, near, family)
    expect_identical(fit$existence$status, "finite")
    expect_true(fit$status %in% c("weak_information", "singular_information", "score_not_converged"))
    exact <- .survic_parametric(left, right, cbind(x = x, copy = x), family)
    expect_identical(exact$status, "rank_deficient")
  }
})

test_that("log-time scaling retains inference for a small finite scale", {
  for (family in c("lognormal", "loglogistic")) {
    counts <- c(5, 20, 20, 5)
    test_fit <- function(power) {
      cuts <- exp(power * c(-1, 0, 1))
      .survic_parametric(rep(c(0, cuts), counts), rep(c(cuts, Inf), counts), family = family)
    }
    original <- test_fit(1)
    for (power in c(1e-4, 1e-6, 1e-8)) {
      small <- test_fit(power)
      expect_identical(small$status, "ok")
      expect_equal(small$sigma/power, original$sigma, tolerance = 2e-8)
      expect_equal(small$loglik, original$loglik, tolerance = 1e-12)
      expect_equal(small$log_probability, original$log_probability, tolerance = 2e-8)
      expect_equal(.parametric_inference(small)$aft$wald["log_sigma", "se"],
                   .parametric_inference(original)$aft$wald["log_sigma", "se"], tolerance = 2e-8)
      null <- original$log_sigma + .1
      lr <- .parametric_lr(small, c(log_sigma = null + log(power)))
      original_lr <- .parametric_lr(original, c(log_sigma = null))
      expect_identical(lr$status, "ok")
      # exp(power * t) rounds the endpoints on the original time scale.
      # The induced error in their rescaled logarithms is O(eps / power).
      expect_lte(abs(lr$statistic - original_lr$statistic),
                 max(1e-8, 8 * .Machine$double.eps/power))
      predicted <- .parametric_predict(small, times = exp(power * c(-1, 0, 1)))
      expect_equal(predicted$distribution, .parametric_predict(original, times = exp(c(-1, 0, 1)))$distribution,
                   tolerance = 2e-8)
    }
  }
})

test_that("prediction endpoints, extreme tails and quantile inversion are coherent", {
  for (family in c("lognormal", "loglogistic")) {
    set.seed(72521L)
    d <- .test_symmetric_data(160, family, "x", .35, .65, "common", FALSE)
    fit <- .survic_parametric(d$data$left, d$data$right, d$z, family)
    expect_identical(fit$status, "ok")
    times <- c(0, 1e-308, .01, 1, 4, 1e308, Inf)
    q <- c(0, 1e-12, .2, .5, .95, 1 - 1e-12, 1)
    profiles <- cbind(x = c(-2, 0, 1.5))
    result <- .parametric_predict(fit, profiles, times, q)
    expect_true(all(apply(result$survival, 1L, function(v) all(diff(v) <= 0))))
    expect_true(all(apply(result$distribution, 1L, function(v) all(diff(v) >= 0))))
    expect_equal(result$survival + result$distribution, matrix(1, 3, length(times)))
    expect_true(all(result$density[, c(1L, length(times))] == 0))
    expect_true(all(result$hazard[, c(1L, length(times))] == 0))
    expect_true(all(result$hazard[, 6L] > 0))
    expect_true(all(result$quantile[, 1L] == 0 & result$quantile[, length(q)] == Inf))
    for (i in seq_len(nrow(profiles))) {
      inverse <- .parametric_predict(fit, profiles[i, , drop = FALSE], result$quantile[i, ])
      expect_equal(drop(inverse$distribution), q, tolerance = 1e-12)
      mu <- fit$location[1] + fit$location[2] * profiles[i, 1]
      use <- 3:5
      u <- (log(times[use]) - mu)/fit$sigma
      density <- if (family == "lognormal") dnorm(u) else dlogis(u)
      ref <- density/(fit$sigma * times[use])
      expect_equal(result$density[i, use], unname(ref), tolerance = 1e-12)
      expect_equal(result$hazard[i, use], unname(ref/result$survival[i, use]), tolerance = 1e-12)
    }
  }
  # Exact log-logistic shape-one and decreasing-density limits at t = 0.
  data <- .test_symmetric_cases()$current_regular
  fit <- do.call(.survic_parametric, c(data, list(family = "loglogistic")))
  fit$sigma <- 1
  expect_equal(drop(.parametric_predict(fit, times = 0)$hazard), exp(-fit$location[[1L]]))
  fit$sigma <- 2
  expect_identical(drop(.parametric_predict(fit, times = 0)$density), Inf)
})

test_that("profile inversion and restricted scale agree with survreg", {
  skip_if_not_installed("survival")
  for (family in c("lognormal", "loglogistic")) {
    set.seed(80025L)
    instance <- .test_symmetric_data(180, family, "x", .45, .64, "irregular", FALSE)
    d <- instance$data
    d$y <- survival::Surv(replace(d$left, d$left == 0, NA_real_), d$right, type = "interval2")
    f <- .survic_parametric(d$left, d$right, instance$z, family)
    s <- survival::survreg(y ~ x, d, dist = family)
    expect_identical(f$status, "ok")
    inference <- .parametric_inference(f)
    expect_equal(unname(inference$information_aft %*% inference$aft$covariance), diag(3), tolerance = 1e-12)
    for (term in c("(Intercept)", "x", "log_sigma")) {
      profile <- .parametric_profile_interval(f, term)
      expect_identical(profile$status, "ok")
      table <- .parametric_inference(f)$aft$wald
      expect_true(profile$interval[1] < table[term, "estimate"] &&
                    profile$interval[2] > table[term, "estimate"])
      for (v in profile$interval) {
        if (term == "log_sigma") {
          r <- survival::survreg(y ~ x, d, dist = family, scale = exp(v))
        } else if (term == "x") {
          r <- survival::survreg(y ~ offset(v * x), d, dist = family)
        } else {
          r <- survival::survreg(y ~ 0 + x + offset(rep(v, nrow(d))), d, dist = family)
        }
        expect_equal(2 * (s$loglik[2L] - r$loglik[2L]), qchisq(.95, 1), tolerance = 1e-5)
      }
    }
    expect_error(.parametric_lr(f, c(log_shape = 0)), "restrictions")
  }
})

test_that("the common engine enforces the symmetric-family contracts", {
  for (family in c("lognormal", "loglogistic")) {
    set.seed(85917L)
    sample <- .test_symmetric_data(180, family, c("x", "group"), c(.45, -.25),
                                   .6, "irregular", FALSE)
    d <- sample$data
    fit <- .survic_parametric(d$left, d$right, sample$z, family)
    infer <- .parametric_inference(fit)
    expect_identical(fit$status, "ok")
    expect_null(fit$shape)
    expect_null(infer$ph)
    expect_null(infer$jacobian_ph_from_aft)
    profiles <- sample$z[c(2L, 7L), , drop = FALSE]
    mu <- drop(cbind(1, profiles) %*% fit$location)
    F <- if (family == "lognormal") pnorm else plogis
    expect_equal(.parametric_predict(fit, profiles, times = c(1, 2))$distribution,
                 F(outer(mu, log(c(1, 2)), function(m, t) (t - m)/fit$sigma)),
                 tolerance = 1e-12)
    expect_error(.parametric_predict(fit, profiles[, 2:1, drop = FALSE]), "design")

    fixed <- .survic_parametric(d$left, d$right, sample$z, family, fixed_sigma = .6)
    lr <- .parametric_lr(fit, c(log_sigma = log(.6)))
    expect_identical(fixed$status, "ok")
    expect_identical(lr$status, "ok")
    expect_equal(fixed$loglik, lr$restricted$loglik, tolerance = 1e-11)
    expect_null(.parametric_inference(fixed)$sigma)

    cases <- .test_symmetric_cases()
    current <- do.call(.survic_parametric, c(cases$current_regular, list(family = family)))
    expect_identical(.parametric_lr(current, c("(Intercept)" = 0))$status,
                     "restricted_existence_inconclusive")
    inconclusive <- do.call(.survic_parametric, c(cases$inconclusive, list(family = family)))
    expect_identical(inconclusive$numerical_status, "ok")
    expect_identical(.parametric_profile_interval(inconclusive, "z")$status, "existence_inconclusive")
  }
})
