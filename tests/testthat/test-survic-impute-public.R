.public_imputation_data <- function() {
  counts <- c(8, 10, 7, 5, 5, 8, 8, 9)
  data.frame(L = rep(rep(c(0, 1, 2, 4), 2), counts),
             R = rep(rep(c(1, 2, 4, Inf), 2), counts),
             group = factor(rep(c("A", "B"), each = 30)),
             score = rep(c(0, 1), each = 30))
}

.public_imputation_marginal <- survival::Surv(L, R, type = "interval2") ~ 1
.public_imputation_group <- survival::Surv(L, R, type = "interval2") ~ group

test_that("the public midpoint preserves every record and exports event status", {
  d <- data.frame(L = c(NA, 1, 2, 4), R = c(2, 1, 4, Inf),
                  "original name" = letters[1:4], check.names = FALSE,
                  row.names = c("b", "a", "d", "c"))
  f <- .public_imputation_marginal
  out <- SurvIC::survic_impute(f, d, time_origin = 0.5, ids = LETTERS[1:4])
  expect_s3_class(out, "survic_impute")
  expect_false(".survic_impute" %in% getNamespaceExports("SurvIC"))
  expect_identical(out$data, d)
  expect_identical(out$formula, f)
  expect_identical(out$outcomes$id, LETTERS[1:4])
  expect_identical(out$outcomes$time, c(1.25, 1, 3, 4))
  expect_identical(out$outcomes$status, c(1L, 1L, 1L, 0L))
  expect_identical(out$outcomes$imputed, c(TRUE, FALSE, TRUE, FALSE))
  flat <- as.data.frame(out)
  expect_identical(flat[names(d)], d)
  expect_identical(as.data.frame(out, diagnostics = TRUE)$impute_left, replace(d$L, 1, -Inf))
  expect_identical(flat$impute_time, out$outcomes$time)
  expect_s3_class(survival::Surv(flat$impute_time, flat$impute_status), "Surv")
  expect_output(print(out), "Imputed: 2.*Recorded times preserved: 2")
  expect_output(print(summary(out), details = TRUE), "Observation diagnostics")
  expect_identical(summary(out)$imputed_times[["n"]], 2)
  expect_identical(.survic_imputation_plot_window(out$outcomes, 0.5), c(0.5, 4))

  d$impute_time <- seq_len(nrow(d))
  colliding <- survic_impute(f, d)
  expect_error(as.data.frame(colliding), "impute_time")
  flat <- as.data.frame(colliding, prefix = "result_")
  expect_identical(flat[names(d)], d)
  expect_identical(flat$result_time, colliding$outcomes$time)
})

test_that("the regional interface delegates all available representations and rules", {
  d <- .public_imputation_data()
  f <- .public_imputation_marginal
  g <- .public_imputation_group
  x <- update(g, . ~ score)
  set.seed(765)
  previous <- .Random.seed
  for (method in c("turnbull", "turnbull_cond", "ph")) {
    formula <- switch(method, turnbull = f, turnbull_cond = x, ph = g)
    if (method == "turnbull_cond") {
      extra <- list(bandwidth = 1.5)
      internal <- c(extra, list(covariate = "score"))
      engine <- "conditional"
    } else {
      extra <- internal <- list()
      engine <- method
    }
    continuous <- if (method == "ph") "linear" else "uniform"
    default <- do.call(survic_impute, c(list(formula, d, method), extra))
    expect_identical(default$representation, continuous)
    expect_identical(default$rule, "median")
    expect_true(all(default$outcomes$imputed[d$R < Inf]))
    for (representation in c(continuous, "step", "bounds")) {
      rules <- if (representation == "bounds") c("mean", "median") else c("mean", "median", "random")
      for (rule in rules) {
        common <- list(formula = formula, data = d, representation = representation,
                       seed = if (rule == "random") 192 else NULL)
        out <- do.call(survic_impute, c(common, list(method = method, rule = rule), extra))
        ref <- do.call(.survic_impute, c(common, list(method = rule, engine = engine), internal))
        expect_identical(out$outcomes, ref$outcomes)
        expect_identical(out$fit_status, ref$fit_status)
      }
    }
    reused <- survic_impute(formula, d, method, fit = default$fit)
    expect_true(reused$configuration$reused_fit)
    expect_identical(reused$outcomes, default$outcomes)
    if (method == "turnbull_cond") {
      expect_identical(default$configuration$bandwidth, 1.5)
      expect_true(all(is.finite(summary(default)$local$effective)))
    }
  }
  expect_identical(.Random.seed, previous)
})

test_that("bounds are conditional identification results and failed events stay events", {
  d <- .public_imputation_data()
  f <- .public_imputation_marginal
  fit <- turnbull(d$L, d$R, time_origin = 0)
  new <- data.frame(L = c(.5, NA, 1, 4, 5), R = c(1.8, 1, 1, Inf, 6))
  b <- survic_impute(f, new, "turnbull", fit = fit, representation = "bounds", rule = "mean")
  expect_identical(b$identification, "conditional_on_fitted_masses")
  expect_false(any(b$outcomes$imputed))
  expect_true(b$outcomes$probability_may_be_zero[1])
  expect_equal(b$outcomes$conditional_lower[1], .5)
  expect_equal(b$outcomes$conditional_upper[1], 1.8)
  expect_identical(b$outcomes$lower_attained[1:2], c(NA, FALSE))
  expect_identical(b$outcomes$upper_attained[1:2], c(NA, TRUE))
  expect_true(is.na(b$outcomes$time[1]))
  expect_false("impute_time" %in% names(as.data.frame(b)))
  expect_identical(as.data.frame(b)$impute_conditional_upper, b$outcomes$conditional_upper)
  expect_output(print(summary(b)), "Identification conditional on fitted Turnbull masses")
  point <- survic_impute(f, new, "turnbull", fit = fit)
  expect_identical(tail(point$outcomes$diagnosis, 1), "undefined_uniform_region")
  expect_identical(tail(as.data.frame(point)$impute_status, 1), 1L)
  expect_true(is.na(tail(as.data.frame(point)$impute_time, 1)))

  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  on.exit(grDevices::dev.off())
  expect_identical(plot(point, rows = c(5, 3, 4, 1)), point$outcomes[c(5, 3, 4, 1), ])
  expect_identical(plot(b, rows = c(TRUE, TRUE, FALSE, FALSE, FALSE), xlim = c(0, 2)),
                   b$outcomes[1:2, ])
  expect_identical(plot(point, rows = 3), point$outcomes[3, ])
  expect_error(plot(b, rows = c(1, 1)), "unique row positions")
})

test_that("parametric imputation preserves factor coding, transformations and all AFT families", {
  d <- .public_imputation_data()
  f <- .public_imputation_group
  for (dist in c("weibull", "exponential", "lognormal", "loglogistic")) {
    for (rule in c("mean", "median", "random")) {
      seed <- if (rule == "random") 18L else NULL
      out <- survic_impute(f, d, "parametric", dist = dist, rule = rule, seed = seed)
      ref <- .survic_impute(f, d, rule, dist = dist, engine = "parametric", seed = seed)
      expect_identical(out$outcomes, ref$outcomes)
      expect_true(all(out$outcomes$imputed[d$R < Inf]))
      expect_identical(out$configuration$dist, dist)
    }
    new <- d[c(5, 8, 44), ]
    new$group <- factor(new$group, levels = rev(levels(new$group)))
    reused <- survic_impute(f, new, "parametric", fit = out$fit, rule = "random", seed = 12L)
    expect_identical(reused$data, new)
    expect_true(all(reused$outcomes$imputed))
  }
  transformed <- update(f, . ~ I(score^2))
  out <- survic_impute(transformed, d, "parametric")
  expect_true(all(out$outcomes$imputed[d$R < Inf]))
  expect_identical(survic_impute(transformed, d, "parametric", fit = out$fit)$outcomes,
                   out$outcomes)
  expect_error(survic_impute(f, d, "parametric", fit = out$fit), "RHS must match")
  altered <- d
  altered$score[1] <- NA
  expect_error(survic_impute(transformed, altered, "parametric", na.action = na.fail), "Missing predictors")
  expect_identical(survic_impute(transformed, altered, "parametric", fit = out$fit)$outcomes$diagnosis[1],
                   "missing_predictor")
})

test_that("a nonconverged fit retains both the event and the convergence diagnostics", {
  f <- .public_imputation_marginal
  d <- data.frame(L = c(1, 2, 0), R = c(1, 2, 3))
  out <- survic_impute(f, d, "turnbull",
                      control = list(maxit = 1L, tol = 1e-12, weights = c(1, 2, 10)))
  expect_false(out$fit$converged)
  expect_identical(out$outcomes$diagnosis, c("exact", "exact", "unavailable_fit"))
  expect_identical(out$outcomes$time, c(1, 2, NA_real_))
  expect_identical(out$outcomes$status, rep(1L, 3))
  expect_length(summary(out)$fitting$warnings, 1L)
  expect_output(print(summary(out)), "Fit: maxit reached")
})

test_that("conflicting configuration and incompatible designs are rejected", {
  d <- .public_imputation_data()
  f <- .public_imputation_marginal
  g <- .public_imputation_group
  expect_error(survic_impute(g, d), "Use ~ 1")
  expect_error(survic_impute(g, d, "turnbull"), "Use ~ 1")
  expect_error(survic_impute(g, d, "turnbull_cond"), "single finite numeric")
  expect_error(survic_impute(f, d, rule = "random"), "Midpoint does not use")
  expect_error(survic_impute(f, d, seed = 1), "only with rule")
  expect_error(survic_impute(f, d, dist = "weibull"), "dist only")
  expect_error(survic_impute(f, d, bandwidth = 1), "bandwidth only")
  expect_error(survic_impute(f, d, time_origin = NA_real_), "time_origin")
  expect_error(survic_impute(f, d, "turnbull", representation = "bounds", rule = "random"), "mean or median")
  expect_error(survic_impute(survival::Surv(L, R, type = "interval2") ~ ., d, "parametric"),
               "predictors explicitly")
  expect_error(survic_impute(update(g, . ~ L), d, "parametric"), "exclude the response")
  expect_identical(survic_impute(update(g, . ~ I(score^2)), d, "ph")$outcomes$time,
                   survic_impute(update(g, . ~ score), d, "ph")$outcomes$time)
  expect_error(survic_impute(g, d, "ph", fit = turnbull(d$L, d$R)), "compatible fit")
  expect_error(survic_impute(survival::Surv(L, R < Inf) ~ 1, d), "interval-censoring type")
})

test_that("XGBoost is optional and its public workflow keeps the fitted design and precision audit", {
  d <- .public_imputation_data()
  d$score[1] <- NA
  f <- update(.public_imputation_group, . ~ group + score)
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    expect_error(survic_impute(f, d, "xgboost"), "[Xx][Gg][Bb]oost")
    expect_true(all(survic_impute(.public_imputation_marginal, d)$outcomes$imputed[d$R < Inf]))
  } else {
    skip_if_not_installed("xgboost", minimum_version = "3.2.1.1")
    control <- list(nrounds = 5L)
    out <- survic_impute(f, d, "xgboost", control = control, rule = "random", seed = 19L)
    ref <- .survic_impute(f, d, "random", engine = "xgboost", control = control, seed = 19L)
    expect_identical(out$outcomes, ref$outcomes)
    expect_identical(out$data, d)
    expect_true(all(out$outcomes$imputed[d$R < Inf]))
    expect_identical(as.integer(sum(summary(out)$precision$training$status)), nrow(d))
    expect_output(print(summary(out), details = TRUE), "XGBoost training label precision")
    expect_identical(survic_impute(f, d, "xgboost", fit = out$fit, rule = "random",
                                   seed = 19L)$outcomes, out$outcomes)
  }
})
