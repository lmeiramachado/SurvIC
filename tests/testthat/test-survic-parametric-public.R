.public_aft_data <- function() {
  counts <- list(c(9, 12, 10, 8, 7), c(5, 8, 11, 12, 10), c(3, 6, 9, 13, 15))
  cuts <- c(0, .5, 1, 1.75, 3, Inf)
  do.call(rbind, lapply(seq_along(counts), function(i) {
    data.frame(left = rep(head(cuts, -1), counts[[i]]),
               right = rep(tail(cuts, -1), counts[[i]]),
               group = factor(LETTERS[i], levels = LETTERS[1:3]))
  }))
}

.public_aft_formula <- survival::Surv(left, right, type = "interval2") ~ group

test_that("the installed public entry point and S3 methods have the intended defaults", {
  skip_if_not_installed("survival")
  expect_true("survic_parametric" %in% getNamespaceExports("SurvIC"))
  expect_identical(names(formals(SurvIC::survic_parametric)),
                   c("formula", "data", "dist", "time_origin", "control", "na.action"))
  d <- .public_aft_data()
  f <- SurvIC::survic_parametric(.public_aft_formula, d)
  expect_s3_class(f, "survic_parametric")
  expect_identical(f$family, "weibull")
  for (generic in c("print", "coef", "summary", "predict", "confint", "vcov", "plot")) {
    expect_true(is.function(getS3method(generic, class(f))))
  }
  expect_true(is.function(getS3method("print", "summary_survic_parametric")))
})

test_that("the four public fits reproduce internal outputs and independent survreg fits", {
  skip_if_not_installed("survival")
  d <- .public_aft_data()
  design <- model.matrix(~ group, d)[, -1L, drop = FALSE]
  reference_data <- transform(d, left = ifelse(left == 0, NA_real_, left))
  query <- c(.25, .6, 2.5)
  for (dist in c("exponential", "weibull", "lognormal", "loglogistic")) {
    f <- survic_parametric(.public_aft_formula, d, dist)
    engine <- .survic_parametric(d$left, d$right, design, family = dist)
    expect_identical(f$status, "ok")
    for (field in names(engine)) expect_identical(f[[field]], engine[[field]], info = field)
    reference <- survival::survreg(.public_aft_formula, reference_data, dist = dist)
    expect_equal(coef(f), coef(reference), tolerance = 2e-6)
    expect_equal(f$sigma, unname(reference$scale), tolerance = 2e-6)
    expect_equal(f$loglik, as.numeric(logLik(reference)), tolerance = 1e-10)
    expect_equal(unname(vcov(f)), unname(vcov(reference)), tolerance = 2e-6)
    newdata <- data.frame(group = c("C", "A"))
    newz <- design[c(nrow(d), 1), , drop = FALSE]
    marginal <- .parametric_predict(engine, newz, times = query, probs = c(.8, .2))
    for (type in c("survival", "distribution", "density", "hazard", "quantile")) {
      result <- if (type == "quantile") {
        predict(f, newdata, type = type, probs = c(.8, .2))
      } else predict(f, newdata, times = query, type = type)
      expect_identical(result[[type]], as.vector(t(marginal[[type]])))
    }
    mu <- drop(cbind(1, newz) %*% coef(reference))
    u <- outer(mu, log(query), function(m, t) (t - m) / reference$scale)
    cdf <- switch(dist, exponential = -expm1(-exp(u)), weibull = -expm1(-exp(u)),
                  lognormal = pnorm(u), loglogistic = plogis(u))
    expect_equal(predict(f, newdata, query, "distribution")$distribution,
                 as.vector(t(cdf)), tolerance = 2e-6)
    p <- summary(f)$coefficients
    reduced <- transform(reference_data, merged = factor(ifelse(group == "B", "A", as.character(group))))
    same_b <- survival::survreg(update(.public_aft_formula, . ~ merged), reduced, dist = dist)
    expect_equal(p["groupB", "lr"], 2 * as.numeric(logLik(reference) - logLik(same_b)), tolerance = 1e-7)
    expect_identical(p["groupB", "lr_status"], "ok")
    expect_equal(p["groupB", "time_ratio"], exp(coef(f)[["groupB"]]))
    expect_equal(p["groupB", "p.value_lr"], pchisq(p["groupB", "lr"], 1, lower.tail = FALSE))
    expect_true(all(is.finite(p$se_observed) & p$lower < p$estimate & p$estimate < p$upper))
  }
})

test_that("PH covariance is complete and profile bounds impose the physical PH constraint", {
  skip_if_not_installed("survival")
  d <- .public_aft_data()
  f <- survic_parametric(.public_aft_formula, d)
  beta <- unname(coef(f))
  shape <- 1 / f$sigma
  J <- diag(c(rep(-shape, length(beta)), -1))
  J[seq_along(beta), length(beta) + 1L] <- shape * beta
  expect_equal(unname(coef(f, "ph", TRUE)), c(-shape * beta, log(shape)))
  expect_equal(unname(vcov(f, "ph")), J %*% vcov(f) %*% t(J), tolerance = 1e-12)
  expect_equal(unname(vcov(f, "ph", FALSE)), unname(vcov(f, "ph")[1:3, 1:3]))
  expect_equal(nrow(vcov(f)), length(coef(f, include_scale = TRUE)))

  # Independent optimizations of the raw Weibull likelihood with log-HR fixed.
  z <- model.matrix(~ group, d)
  oracle <- function(value, index) {
    free <- setdiff(seq_along(beta), index)
    objective <- function(theta) {
      sigma <- exp(tail(theta, 1))
      b <- beta
      b[index] <- -value * sigma
      b[free] <- head(theta, -1)
      scale <- exp(drop(z %*% b))
      if (!is.finite(1 / sigma) || sigma == Inf || any(!is.finite(scale) | scale <= 0)) return(Inf)
      p <- pweibull(d$left, 1 / sigma, scale, lower.tail = FALSE) -
        pweibull(d$right, 1 / sigma, scale, lower.tail = FALSE)
      -sum(log(p))
    }
    max <- optim(c(beta[free], log(f$sigma)), objective, method = "BFGS",
                 control = list(reltol = 1e-12))
    expect_identical(max$convergence, 0L)
    2 * (f$loglik + max$value)
  }
  intervals <- confint(f, c("groupB", "log_baseline_multiplier"), level = .90, scale = "ph")
  expect_true(all(attr(intervals, "status") == "ok"))
  expect_identical(attr(intervals, "method"), "profile_lr_chisq")
  for (i in seq_len(nrow(intervals))) {
    lr <- vapply(intervals[i, ], oracle, 0, index = c(2L, 1L)[i])
    expect_equal(unname(lr), rep(qchisq(.90, 1), 2), tolerance = 2e-6)
  }
  e <- survic_parametric(.public_aft_formula, d, "exponential")
  expect_equal(as.numeric(confint(e, "groupB", scale = "ph")),
               -rev(as.numeric(confint(e, "groupB"))), tolerance = 1e-10)
  expect_equal(as.numeric(confint(f, "log_shape", scale = "ph")),
               -rev(as.numeric(confint(f, "log_sigma"))), tolerance = 1e-9)
  wald <- confint(f, 2L, method = "wald", scale = "ph")
  expect_equal(as.numeric(wald),
               coef(f, "ph")[["groupB"]] + c(-1, 1) * qnorm(.975) * sqrt(vcov(f, "ph")[2, 2]))
  ph <- summary(f, scale = "ph")
  expect_equal(ph$coefficients["groupB", "hazard_ratio"], exp(coef(f, "ph")[["groupB"]]))
  expect_identical(ph$inference$test, "profile_lr_chisq")
})

test_that("prediction reconstructs fitted contrasts, transformed covariates and levels", {
  skip_if_not_installed("survival")
  d <- .public_aft_data()
  d$x <- rep(seq_len(11) / 5, length.out = nrow(d))
  contrasts(d$group) <- contr.sum(3)
  f <- survic_parametric(update(.public_aft_formula, . ~ group + poly(x, 2) + scale(x)),
                         d, "exponential")
  expect_identical(f$status, "rank_deficient")
  f <- survic_parametric(update(.public_aft_formula, . ~ group * poly(x, 2)),
                         d, "exponential")
  expect_identical(f$status, "ok")
  rows <- c(93, 1, 93, 60)
  profiles <- d[rows, c("group", "x")]
  profiles$group <- as.character(profiles$group)
  times <- c(3, .7, 3)
  fitted <- predict(f, times = times)
  expected <- as.vector(t(matrix(fitted$survival, byrow = TRUE, ncol = length(times))[rows, ]))
  expect_equal(predict(f, profiles, times)$survival, expected, tolerance = 1e-13)
  f2 <- survic_parametric(update(.public_aft_formula, . ~ group + scale(x)), d, "exponential")
  expect_identical(f2$status, "ok")
  expect_equal(predict(f2, profiles[2L, , drop = FALSE], times)$survival,
               predict(f2, times = times)$survival[1:3])
  expect_error(predict(f, transform(profiles, group = "D")), "unknown factor level")
  expect_error(predict(f, transform(profiles, x = NA_real_)), "Missing predictors")
  expect_error(predict(f, transform(profiles, x = "wrong")), "type|numeric")
  expect_error(predict(f, profiles["x"]), "missing a fitted predictor")
})

test_that("elapsed time, extreme prediction queries and plotting preserve the fitted law", {
  skip_if_not_installed("survival")
  d <- .public_aft_data()
  profiles <- data.frame(group = c("B", "A"), row.names = c("Profile B", "Profile A"))
  shifted <- transform(d, left = left - 12, right = right - 12)
  f <- survic_parametric(.public_aft_formula, d, "lognormal")
  g <- survic_parametric(.public_aft_formula, shifted, "lognormal", time_origin = -12)
  expect_identical(coef(f), coef(g))
  expect_identical(f$log_probability, g$log_probability)
  times <- c(-Inf, -.5, 0, .5, 3, 1e300, Inf)
  for (type in c("survival", "distribution", "density", "hazard")) {
    expect_equal(predict(f, profiles, times, type)[[type]],
                 predict(g, profiles, times - 12, type)[[type]], tolerance = 1e-13)
  }
  s <- predict(g, profiles, times - 12)
  expect_identical(s$profile_index, rep(1:2, each = length(times)))
  expect_equal(s$survival[1:3], rep(1, 3))
  expect_equal(tail(s$survival, 1L), 0)
  expect_true(all(diff(s$survival[seq_along(times)]) <= 0))
  p <- c(1, .6, 0, .6)
  q <- predict(g, profiles, type = "quantile", probs = p)
  expect_equal(q$quantile + 12, predict(f, profiles, type = "quantile", probs = p)$quantile)
  expect_identical(q$probability, rep(p, 2L))
  expect_equal(nrow(predict(f, profiles, numeric())), 0L)
  expect_equal(nrow(predict(f, profiles, type = "quantile", probs = numeric())), 0L)

  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (type in c("survival", "distribution", "hazard")) {
    shown <- withVisible(plot(g, profiles, type, xlim = c(-14, -8), col = c("blue", "red"),
                             lty = 1:2, lwd = 2, axes = FALSE))
    expect_false(shown$visible)
    grid <- unique(shown$value$time)
    expect_equal(range(grid), c(-14, -8))
    expect_identical(shown$value, predict(g, profiles, times = grid, type = type))
  }
  baseline <- survic_parametric(update(.public_aft_formula, . ~ 1), d)
  expect_identical(unique(plot(baseline)$profile_index), 1L)
})

test_that("invalid inputs and unavailable inference are explicit", {
  skip_if_not_installed("survival")
  d <- .public_aft_data()
  f <- survic_parametric(.public_aft_formula, d, "loglogistic")
  expect_error(coef(f, "ph"), "only for exponential and Weibull")
  expect_error(summary(f, "ph"), "only for exponential and Weibull")
  expect_error(vcov(f, "ph"), "only for exponential and Weibull")
  expect_error(confint(f, scale = "ph"), "only for exponential and Weibull")
  expect_error(confint(f, "wrong"), "Unknown confidence interval")
  expect_error(confint(f, level = 1), "Invalid confidence level")
  expect_error(predict(f, times = NA_real_), "Invalid times")
  expect_error(predict(f, type = "quantile", probs = -1), "Invalid probs")
  expect_error(predict(f, type = "quantile", times = 2), "Supply probs")
  expect_error(survic_parametric(.public_aft_formula, d, control = list(tol = 0)), "Invalid optimizer")
  expect_error(survic_parametric(.public_aft_formula, d, control = list(unknown = 1)), "control must")
  expect_error(survic_parametric(.public_aft_formula, d, time_origin = 1), "Finite endpoints")
  expect_error(survic_parametric(update(.public_aft_formula, . ~ group - 1), d), "requires an intercept")
  expect_error(survic_parametric(update(.public_aft_formula, . ~ offset(left) + group), d), "offsets")
  expect_error(survic_parametric(survival::Surv(left, right, rep(1, nrow(d))) ~ group,
                               d, "weibull"), "interval")
  d$right[1] <- d$left[1]
  expect_error(survic_parametric(.public_aft_formula, d), "Exact events")
  d$right[1] <- .5
  d$group[1] <- NA
  expect_error(survic_parametric(.public_aft_formula, d, na.action = na.fail), "Missing values")

  separated <- data.frame(left = rep(c(0, 1), each = 5), right = rep(c(1, Inf), each = 5),
                         group = rep(c("A", "B"), each = 5))
  g <- survic_parametric(.public_aft_formula, separated, "exponential")
  expect_identical(g$status, "separation")
  expect_true(all(is.na(coef(g))))
  expect_true(all(is.na(vcov(g))))
  expect_identical(attr(vcov(g), "status"), g$status)
  expect_true(all(is.na(confint(g))))
  expect_true(all(is.na(summary(g)$coefficients$p.value_lr)))
  expect_output(print(g), "Results unavailable: separation")
  expect_output(print(summary(g)), "Unavailable inference: separation")
  expect_error(predict(g), "regular fit")

  fit <- survic_parametric(.public_aft_formula, .public_aft_data())
  expect_output(print(fit), "AFT coefficients")
  expect_output(print(summary(fit, interval = "wald")), "Wald (observed information)", fixed = TRUE)
})

test_that("a regular fit can have unavailable restricted likelihood inference", {
  skip_if_not_installed("survival")
  times <- rep(rep(c(1, 2), 3L), each = 256L)
  yes <- unlist(lapply(c(128, 192, 192, 240, 240, 255), function(k) seq_len(256L) <= k))
  d <- data.frame(left = ifelse(yes, NA, times), right = ifelse(yes, times, Inf),
                  x = rep(0:2, each = 512L))
  f <- survic_parametric(update(.public_aft_formula, . ~ x), d)
  expect_identical(f$status, "ok")
  expect_true(all(is.finite(vcov(f))))
  for (scale in c("aft", "ph")) {
    ci <- confint(f, "x", scale = scale)
    expect_true(all(is.na(ci)))
    expect_true(all(attr(ci, "status") == "restricted_existence_inconclusive"))
    tab <- summary(f, scale = scale, interval = "wald")$coefficients
    expect_true(is.finite(tab["x", "se_observed"]))
    expect_true(is.finite(tab["x", "lower"]))
    expect_true(is.na(tab["x", "p.value_lr"]))
    expect_identical(tab["x", "lr_status"], "restricted_existence_inconclusive")
  }
})
