test_that("the matrix fitting entry point remains internal", {
  expect_true("survic_parametric" %in% getNamespaceExports("SurvIC"))
  expect_false(".survic_parametric" %in% getNamespaceExports("SurvIC"))
  left <- c(0, 0, 1, 2)
  right <- c(1, 2, Inf, Inf)
  expect_identical(.survic_parametric(left, right),
                   .parametric_fit(.parametric_problem(left, right)))
  expect_error(.survic_parametric(left, right, family = "gamma"), "arg")
})

test_that("bound conventions and nonregular examples are explicit", {
  p <- .parametric_problem(c(-Inf, NA, 1, 0), c(1, 2, NA, Inf))
  expect_identical(p$left, c(0, 0, 1, 0))
  expect_identical(p$right, c(1, 2, Inf, Inf))
  expect_error(.parametric_problem(1, 1), "Exact events")
  expect_error(.parametric_problem(-1, 1), "nonnegative")
  expect_error(.parametric_problem(2, 1), "ordered")
  expect_error(.parametric_problem(1:2, 1), "paired")
  expect_error(.parametric_problem(NA_real_, NA_real_), "jointly missing")
  expect_identical(.parametric_fit(.parametric_problem(0, Inf))$status, "no_information")
  expect_identical(.parametric_fit(.parametric_problem(1:2, c(Inf, Inf)))$status, "no_finite_location")
  expect_identical(.parametric_fit(.parametric_problem(c(0, .5), c(2, 3)))$status, "scale_collapse")
  p <- .parametric_problem(c(0, 0, 1, 1), c(1, 1, Inf, Inf), matrix(rep(0:1, each = 2)))
  fit <- .parametric_fit(p)
  expect_identical(fit$status, "separation")
  expect_identical(.parametric_inference(fit)$status, "separation")
  expect_true(is.na(.parametric_lr(fit, c(z1 = 0))$p.value))
  expect_error(.parametric_predict(fit), "regular fit")
  x <- c(0, 1, 0, 1)
  p <- .parametric_problem(c(0, 0, 1, 1), c(1, 1, Inf, Inf), cbind(a = x, b = x))
  expect_identical(.parametric_fit(p)$status, "rank_deficient")
  # With one common visit, scale can be absorbed into the entire AFT location.
  p <- .parametric_problem(c(0, 1, 0, 1), c(1, Inf, 1, Inf), matrix(rep(0:1, each = 2)))
  fit <- .parametric_fit(p)
  expect_identical(fit$status, "not_identified")
  expect_null(.parametric_inference(fit)$aft)
})

test_that("the eight parametric reference designs agree with survreg", {
  skip_if_not_installed("survival")
  set.seed(932886L)
  shapes <- c(1, 1, 1, 1, .65, 1, 1.65, 1.3)
  vars <- list(character(), "x", "group", c("x", "group"),
               character(), "x", "group", c("x", "y"))
  schedules <- c("regular", "irregular", "regular", "irregular",
                 "regular", "irregular", "regular", "irregular")
  heavy <- c(FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, TRUE, FALSE)
  n <- 260L
  for (j in seq_along(shapes)) {
    d <- data.frame(x = rnorm(n), y = rnorm(n),
                    group = factor(ifelse(rbinom(n, 1, .45) == 1, "B", "A")))
    full <- model.matrix(~ x + y + group, d)[, -1L, drop = FALSE]
    event <- rweibull(n, shapes[j], exp(.4 + drop(full %*% c(.3, -.25, -.38))))
    cuts <- if (heavy[j]) c(.35, .7, 1.15, 1.65) else c(.25, .6, 1.15, 2, 3.2, 5)
    ends <- vapply(seq_len(n), function(i) {
      visits <- cuts
      if (schedules[j] == "irregular") {
        keep <- runif(length(cuts)) < if (d$group[i] == "A") .8 else .65
        visits <- sort(cuts[keep] * exp(runif(sum(keep), -.25, .25)))
        if (!length(visits)) visits <- cuts[1L]
      }
      c(max(c(0, visits[visits < event[i]])), min(c(visits[visits >= event[i]], Inf)))
    }, numeric(2L))
    formula <- if (length(vars[[j]])) reformulate(vars[[j]], "response") else response ~ 1
    design <- model.matrix(delete.response(terms(formula)), d)
    family <- if (j <= 4L) "exponential" else "weibull"
    fit <- .survic_parametric(ends[1L, ], ends[2L, ], design[, -1L, drop = FALSE], family)
    d$response <- survival::Surv(replace(ends[1L, ], ends[1L, ] == 0, -Inf),
                                 ends[2L, ], type = "interval2")
    ref <- survival::survreg(formula, d, dist = family)
    ref_coef <- coef(ref)
    if (family == "weibull") ref_coef <- c(ref_coef, log_sigma = log(ref$scale))
    inference <- .parametric_inference(fit)
    expect_identical(fit$status, "ok")
    expect_identical(inference$status, "ok")
    expect_equal(unname(inference$aft$wald[, "estimate"]), unname(ref_coef), tolerance = 1e-6)
    expect_equal(inference$aft$wald[, "se"], sqrt(diag(ref$var)), tolerance = 1e-6, ignore_attr = TRUE)
    expect_equal(fit$loglik, ref$loglik[2L], tolerance = 1e-8)
    scale <- exp(drop(design %*% coef(ref)))
    expected <- pweibull(ends[1L, ], 1/ref$scale, scale, lower.tail = FALSE) -
      pweibull(ends[2L, ], 1/ref$scale, scale, lower.tail = FALSE)
    expect_equal(exp(fit$log_probability), expected, tolerance = 1e-6)
    predictions <- .parametric_predict(fit, design[1:4, -1L, drop = FALSE], c(.4, 2))
    surv <- vapply(c(.4, 2), pweibull, numeric(4L), shape = 1/ref$scale,
                   scale = scale[1:4], lower.tail = FALSE)
    expect_equal(predictions$survival, surv, tolerance = 1e-6)
  }
})

test_that("a verified joint recession direction blocks exponential inference", {
  z <- rbind(c(0, 1), c(1, 0), c(0, 2), c(2, 0), c(.5, 1), c(1, .5))
  for (proper in c(FALSE, TRUE)) {
    i <- if (proper) seq_len(6L) else seq_len(4L)
    left <- c(0, 0, 1, 1, .75, .75)[i]
    right <- c(1, 1, Inf, Inf, 1.25, 1.25)[i]
    x <- z[i, , drop = FALSE]
    for (order in list(rep(i, each = 12L), rev(rep(i, each = 12L)))) {
      p <- .parametric_problem(left[order], right[order], x[order, , drop = FALSE])
      expect_null(.parametric_boundary(p, FALSE))
      fit <- .parametric_fit(p, "exponential")
      expect_identical(fit$status, "separation")
      expect_identical(fit$existence$reason, "verified_multivariate_recession")
      d <- fit$existence$direction
      shift <- drop(cbind(1, sweep(x, 2L, fit$existence$covariate_scale, "/")) %*% d)
      expect_true(all(shift[1:2] <= 0))
      expect_true(all(shift[3:4] >= 0))
      expect_true(any(shift[1:2] < 0) || any(shift[3:4] > 0))
      if (proper) expect_equal(shift[5:6], c(0, 0), tolerance = 0)
      expect_null(.parametric_inference(fit)$aft)
      expect_true(is.na(.parametric_lr(fit, c(z1 = 0))$p.value))
    }
  }
  # Adding a single minority outcome at each of the four profiles produces
  # a finite MLE. The two binomial proportions give its exact coefficients.
  group <- rep(1:4, each = 13L)
  yes <- unlist(lapply(c(12, 12, 1, 1), function(n) seq_len(13L) <= n))
  fit <- .parametric_fit(.parametric_problem(ifelse(yes, 0, 1), ifelse(yes, 1, Inf),
                             z[group, , drop = FALSE]), "exponential")
  expect_identical(fit$status, "ok")
  expected <- c(rep(12/13, 2L), rep(1/13, 2L))
  expect_equal(drop(.parametric_predict(fit, z[1:4, , drop = FALSE], 1)$distribution),
               expected, tolerance = 1e-8)
  expect_identical(.parametric_inference(fit)$status, "ok")
})

test_that("conditional Weibull scale collapse is distinguished from a sharp finite maximum", {
  profiles <- rbind(c(0, 0), c(1, 0), c(0, 1))
  timescale <- c(1, 4, 16)
  data <- function(near) {
    if (!near) return(.parametric_problem(rep(timescale, each = 30L), rep(2 * timescale, each = 30L),
                                  profiles[rep(1:3, each = 30L), ]))
    left <- unlist(lapply(timescale, function(i) c(rep(i, 30L), 2.001 * i)))
    right <- unlist(lapply(timescale, function(i) c(rep(2 * i, 30L), 3 * i)))
    .parametric_problem(left, right, profiles[rep(1:3, each = 31L), ])
  }
  for (p in list(.parametric_problem(rep(c(1, 4), each = 30L), rep(c(2, 8), each = 30L),
                             cbind(x = rep(0:1, each = 30L))), data(FALSE))) {
    expect_null(.parametric_boundary(p, TRUE))
    fit <- .parametric_fit(p)
    expect_identical(fit$status, "scale_collapse")
    expect_identical(fit$existence$reason, "verified_conditional_scale_recession")
    d <- cbind(1, sweep(p$z, 2L, fit$existence$covariate_scale, "/"))
    location <- drop(d %*% fit$existence$direction)
    expect_true(all(log(p$left) < location & location < log(p$right)))
    expect_null(.parametric_inference(fit)$ph)
    expect_true(is.na(.parametric_lr(fit, c(log_sigma = 0))$p.value))
  }
  fit <- .parametric_fit(data(TRUE))
  expect_identical(fit$status, "ok")
  expect_equal(fit$shape, 15.380876, tolerance = 1e-6)
  expect_equal(unname(fit$location[2:3]), log(timescale[2:3]), tolerance = 1e-7)
  expect_identical(.parametric_inference(fit)$status, "ok")
})

current_status_problem <- function(times, counts, n) {
  profiles <- nrow(times)
  time <- rep(as.vector(t(times)), each = n)
  yes <- unlist(lapply(counts, function(k) seq_len(n) <= k))
  z <- if (profiles > 1L) cbind(x = rep(seq_len(profiles) - 1L, each = ncol(times) * n)) else NULL
  .parametric_problem(ifelse(yes, 0, time), ifelse(yes, time, Inf), z)
}

current_status_controls <- list(
  common = list(times = matrix(rep(c(1, 2), times = 3L), ncol = 2L, byrow = TRUE),
                counts = c(128, 192, 192, 240, 240, 255), n = 256L, rate = log(2)),
  overlapping = list(times = outer(2^-(0:3), c(1, 3)),
                     counts = rep(c(8, 14), 4L), n = 16L, rate = log(2)),
  disjoint = list(times = outer(2^-(0:4), c(1, 1.5)),
                  counts = rep(c(12, 14), 5L), n = 16L, rate = 2 * log(2))
)

test_that("a verified likelihood gap certifies non-saturated current-status fits", {
  for (case in current_status_controls) {
    times <- case$times
    counts <- case$counts
    n <- case$n
    p <- current_status_problem(times, counts, n)
    initial <- .parametric_existence(p, TRUE)
    expect_identical(initial$status, "existence_inconclusive")
    expect_identical(initial$reason, "shape_zero_not_excluded")
    fit <- .parametric_fit(p)
    expect_identical(fit$status, "ok")
    expect_identical(fit$existence$reason, "verified_likelihood_gap_at_shape_zero")
    bounds <- fit$existence$bounds
    # Each exact binomial optimum is attained simultaneously at k = 1.
    prob <- counts/n
    ll <- sum(counts * log(prob) + (n - counts) * log1p(-prob))
    pooled <- rowMeans(matrix(prob, ncol = 2L, byrow = TRUE))
    upper <- 2 * n * sum(pooled * log(pooled) + (1 - pooled) * log1p(-pooled))
    expect_lte(bounds$interior_lower, ll)
    expect_gte(bounds$shape_zero_upper, upper)
    expect_gt(bounds$interior_lower, bounds$shape_zero_upper)
    expect_equal(fit$loglik, ll, tolerance = 1e-13)
    expect_equal(fit$shape, 1, tolerance = 1e-7)
    expect_equal(unname(fit$location), c(-log(case$rate), -log(2)), tolerance = 1e-7)
    expect_identical(.parametric_inference(fit)$status, "ok")
    order <- rev(seq_along(p$left))
    reverse <- .parametric_fit(.parametric_problem(p$left[order], p$right[order], p$z[order, , drop = FALSE]))
    expect_identical(reverse$existence$reason, fit$existence$reason)
    expect_equal(reverse$loglik, fit$loglik, tolerance = 1e-13)
  }
})

test_that("without a certified gap an unsaturated fit remains inconclusive", {
  one <- matrix(c(1, 2), nrow = 1L)
  expect_identical(.parametric_fit(current_status_problem(one, c(10, 10), 20L))$status, "shape_zero_boundary")
  expect_identical(.parametric_fit(current_status_problem(one, c(12, 8), 20L))$status, "shape_zero_boundary")
  times <- current_status_controls$common$times
  # With falling rates the best shape is zero. In the increasing-rate
  # example the common optimum has k > 0 by reflection in x = 1, but
  # the upper bound relaxes the location constraint and is too high.
  for (counts in list(rep(c(60, 40), 3L), c(20, 21, 80, 81, 20, 21))) {
    fit <- .parametric_fit(current_status_problem(times, counts, 100L))
    expect_identical(fit$status, "existence_inconclusive")
    expect_identical(fit$existence$reason, "shape_zero_not_excluded")
    expect_lte(fit$existence$bounds$interior_lower, fit$existence$bounds$shape_zero_upper)
    expect_null(.parametric_inference(fit)$aft)
  }
})

test_that("a rounded probability proposal requires verified lower-bound inequalities", {
  check <- list(x = matrix(1, nrow = 2L), time = c(1, 2), event = c(TRUE, FALSE))
  hazard <- 1e-8 * check$time
  lower <- .parametric_current_status_lower(check, -log(1e-8), 1)
  exact <- log(-expm1(-hazard[1L])) - hazard[2L]
  expect_lte(lower, exact)
  expect_gt(lower, exact - 1e-5)
  # Here subtraction from one cannot verify the proposed positive rate.
  expect_null(.parametric_current_status_lower(check, -log(1e-17), 1))
})

test_that("gamma recovery retains native Weibull estimates and information", {
  time <- c(1, 2)
  counts <- c(49, 50)
  n <- c(100, 100)
  visits <- rep(time, n)
  yes <- c(seq_len(n[1]) <= counts[1], seq_len(n[2]) <= counts[2])
  p <- .parametric_problem(ifelse(yes, 0, visits), ifelse(yes, visits, Inf))
  prob <- counts/n
  u <- log(-log1p(-prob))
  k <- diff(u)/log(2)
  beta <- -u[1]/k
  fit <- .parametric_fit(p)
  expect_identical(fit$status, "ok")
  if (!is.null(fit$recovery)) {
    expect_identical(fit$recovery$status, "recovered")
    expect_gt(fit$recovery$original_score, fit$tol)
  }
  start <- c(beta * .95, -log(k * 1.04))
  previous <- .parametric_weibull_likelihood(p, start)
  recovered <- .parametric_recover_gamma(p, c(list(theta = start), previous), fit$tol, fit$maxit)
  expect_identical(recovered$status, "recovered")
  expect_equal(recovered$fit$theta, c(beta, -log(k)), tolerance = 1e-8)
  expect_lte(fit$working$score, fit$tol)
  expect_equal(fit$shape, k, tolerance = 1e-8)
  expect_equal(unname(fit$location), beta, tolerance = 1e-8)
  expect_equal(fit$loglik, sum(counts * log(prob) + (n - counts) * log1p(-prob)), tolerance = 1e-13)
  expect_equal(drop(.parametric_predict(fit, times = time)$distribution), prob, tolerance = 1e-9)
  dk <- c(-1, 1)/log(2)
  J <- rbind(c(-1/k, 0) + u[1] * dk/k^2, -dk/k)
  var_u <- prob * (1 - prob)/n / ((1 - prob) * -log1p(-prob))^2
  expected <- J %*% diag(var_u) %*% t(J)
  info <- .parametric_inference(fit)
  expect_equal(unname(info$aft$covariance), unname(expected), tolerance = 1e-8)
  ph <- info$jacobian_ph_from_aft
  expect_equal(unname(info$ph$covariance), unname(ph %*% expected %*% t(ph)), tolerance = 1e-8)
})

test_that("analytic score and information match central finite differences", {
  p <- .parametric_problem(c(0, 1, 2, 1, .2, 0, 0), c(1, 3, Inf, 1+1e-10, Inf, Inf, 1.5),
                   cbind(x = c(1, -2, 1, 3, 0, -1, 1), z = c(0, 1, 0, 0, 1, 1, 1)))
  h <- 1e-5
  for (q in c(-.4, 0, .5)) {
    theta <- c(.3, -.15, .12, q)
    e <- .parametric_weibull_likelihood(p, theta, information = TRUE)
    gradient <- vapply(seq_along(theta), function(j) {
      delta <- h * (seq_along(theta) == j)
      (.parametric_weibull_likelihood(p, theta + delta)$loglik - .parametric_weibull_likelihood(p, theta - delta)$loglik) / (2 * h)
    }, 0)
    info <- vapply(seq_along(theta), function(j) {
      delta <- h * (seq_along(theta) == j)
      -(.parametric_weibull_likelihood(p, theta + delta)$score - .parametric_weibull_likelihood(p, theta - delta)$score) / (2 * h)
    }, numeric(length(theta)))
    expect_equal(unname(e$score), gradient, tolerance = 2e-8)
    expect_equal(unname(e$information), unname(info), tolerance = 2e-8)
    expect_true(all(is.finite(e$log_probability)))
  }
  close <- .parametric_problem(1e250, 1e250 + 2e234)
  value <- .parametric_weibull_likelihood(close, c(log(1e250), 0))
  expect_true(is.finite(value$loglik))
  expect_equal(value$loglik, -1 + log((close$right - close$left) / close$left), tolerance = 1e-12)
})

test_that("the exponential model recovers the current-status binomial solution", {
  L <- rep(c(0, 1, 0, 1), c(9, 21, 21, 9))
  R <- rep(c(1, Inf, 1, Inf), c(9, 21, 21, 9))
  p <- .parametric_problem(L, R, cbind(group = rep(0:1, each = 30)))
  fit <- .parametric_fit(p, "exponential")
  fixed <- .parametric_fit(p, "weibull", fixed_sigma = 1)
  target <- -log(-log(c(.7, .3)))
  expected <- c("(Intercept)" = target[1], group = diff(target))
  expect_identical(fit$status, "ok")
  expect_equal(fit$location, expected, tolerance = 1e-7)
  expect_identical(fit$location, fixed$location)
  expect_identical(fit$log_probability, fixed$log_probability)
  expect_identical(fit$working$value$information, fixed$working$value$information)
  info <- .parametric_inference(fit)
  expect_identical(info$status, "ok")
  expect_equal(info$ph$wald[, "estimate"], setNames(-expected, c("log_baseline_multiplier", "group")))
  expect_equal(unname(info$ph$covariance), unname(info$aft$covariance))
  lr <- .parametric_lr(fit, c(group = 0))
  expected_lr <- 2 * (2 * (9 * log(.3) + 21 * log(.7)) - 60 * log(.5))
  expect_identical(lr$status, "ok")
  expect_equal(lr$statistic, expected_lr, tolerance = 1e-11)
  expect_equal(lr$p.value, stats::pchisq(expected_lr, 1, lower.tail = FALSE), tolerance = 1e-11)
})

test_that("predictions agree with base Weibull and PH, also at time endpoints", {
  L <- rep(c(0, 1, 2, 0, 1, 2), c(10, 7, 9, 14, 8, 4))
  R <- rep(c(1, 2, Inf, 1, 2, Inf), c(10, 7, 9, 14, 8, 4))
  p <- .parametric_problem(L, R, cbind(group = rep(0:1, each = 26)))
  for (sigma in c(.6, 1, 1.6)) {
    fit <- .parametric_fit(p, fixed_sigma = sigma)
    expect_identical(fit$status, "ok")
    inference <- .parametric_inference(fit)
    z <- cbind(group = c(0, 1))
    t <- c(0, .4, 1, 2, 8, Inf)
    u <- c(0, .1, .5, .99, 1)
    pred <- .parametric_predict(fit, z, t, u)
    for (j in 1:2) {
      scale <- unname(exp(fit$location[1] + z[j, 1] * fit$location[2]))
      base <- stats::pweibull(t, fit$shape, scale, lower.tail = FALSE)
      expect_equal(pred$survival[j, ], base, tolerance = 1e-12)
      expect_equal(pred$density[j, ], stats::dweibull(t, fit$shape, scale), tolerance = 1e-12)
      expect_equal(pred$quantile[j, ], stats::qweibull(u, fit$shape, scale), tolerance = 1e-12)
      eta <- inference$ph$wald["log_baseline_multiplier", "estimate"] +
        z[j, 1] * inference$ph$wald["group", "estimate"]
      expect_equal(base, exp(-exp(eta) * t^fit$shape), tolerance = 1e-12)
      expect_true(all(diff(pred$distribution[j, ]) >= 0))
      expect_true(all(diff(pred$quantile[j, ]) >= 0))
      expect_equal(pred$hazard[j, 2:5], pred$density[j, 2:5]/pred$survival[j, 2:5])
      expect_equal(pred$hazard[j, 1L], if (sigma < 1) 0 else if (sigma > 1) Inf else 1/scale)
      expect_equal(pred$hazard[j, 6L], if (sigma < 1) Inf else if (sigma > 1) 0 else 1/scale)
    }
  }
  fit <- .parametric_fit(p)
  expect_identical(fit$status, "ok")
  i <- .parametric_inference(fit)
  H <- i$jacobian_ph_from_aft
  truth <- H %*% i$aft$covariance %*% t(H)
  expect_equal(unname(i$ph$covariance), unname(truth), tolerance = 1e-12)
  expect_equal(H[2, 3], fit$shape * unname(fit$location[2]))
  lr <- .parametric_lr(fit, c(log_sigma = 0))
  expect_equal(lr$statistic, 2 * (fit$loglik - .parametric_fit(p, "exponential")$loglik), tolerance = 1e-10)
  expect_error(.parametric_predict(fit, cbind(group = 0), times = -1), "Invalid times")
})
