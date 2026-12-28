.impute_xgb_fixture <- function() {
  data.frame(L = c(NA, .5, 1, 1.25, 1.5, 2, 0, 1, .5, 2),
             R = c(.5, 1, 1.5, 1.25, Inf, Inf, 1, 2, 1.5, Inf),
             x = c(-.6, .6, NA, .5, -.4, NA, -.7, .3, -.2, .8),
             group = factor(c("A", "B", "A", "B", NA, "A", "B", "A", "B", "B")),
             row.names = paste0("individual-", 10:1))
}
.impute_xgb_formula <- survival::Surv(L, R, type = "interval2") ~ x * group

test_that("the optional namespace is only needed for XGBoost targets", {
  skip_if_not_installed("survival")
  d <- .impute_xgb_fixture()
  mid <- SurvIC:::.survic_impute(.impute_xgb_formula, d)
  expect_true(any(mid$outcomes$imputed))
  no_targets <- SurvIC:::.survic_impute(.impute_xgb_formula, d[c(4, 5, 6, 10), ], "median",
                                       engine = "xgboost")
  expect_identical(no_targets$fit_status, "not_needed")
  expect_null(no_targets$fit)
  expect_false(any(no_targets$outcomes$imputed))
  expect_false(".survic_impute" %in% getNamespaceExports("SurvIC"))
  if (!requireNamespace("xgboost", quietly = TRUE)) {
    expect_error(SurvIC:::.survic_impute(.impute_xgb_formula, d, "median", engine = "xgboost"),
                 "optional package xgboost", fixed = TRUE)
  }
})

test_that("XGBoost AFT accepts exactly one or two threads", {
  expect_identical(.impute_xgb_control(list())$nthread, 1L)
  expect_identical(.impute_xgb_control(list(nthread = 1L))$nthread, 1L)
  expect_identical(.impute_xgb_control(list(nthread = 2L))$nthread, 2L)
  d <- .impute_xgb_fixture()
  for (invalid in list(3L, 0L, -1L, 1.5, Inf, NaN, NA_integer_, TRUE, "2",
                       NULL, c(1L, 2L), matrix(2L))) {
    expect_error(survic_impute(.impute_xgb_formula, d, method = "xgboost",
                               control = list(nthread = invalid)),
                 "nthread` must be 1 or 2", fixed = TRUE)
  }
})

test_that("XGBoost AFT uses the local thread limit for tuning and reused prediction", {
  skip_if_not_installed("xgboost", "3.2.1.1")
  d <- .impute_xgb_fixture()
  variables <- c("OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")
  threads <- Sys.getenv(variables, unset = NA_character_)
  global <- xgboost::xgb.get.config()
  grid <- data.frame(error = c("normal", "logistic"), scale = c(.65, 1),
                     max_depth = c(2L, 3L), nrounds = c(4L, 5L))
  fill <- survic_impute(.impute_xgb_formula, d, method = "xgboost",
                        control = list(nthread = 2L, min_child_weight = 0,
                                       tuning = list(validation_rows = c(3L, 4L, 8L), grid = grid)))
  fit <- fill$fit
  expect_identical(fit$status, "ok")
  expect_identical(fit$control$nthread, 2L)
  expect_identical(xgboost::xgb.config(fit$booster)$learner$generic_param$nthread, "2")
  expect_true(all(fit$tuning$grid$diagnosis == "ok"))
  restored <- unserialize(serialize(fit, NULL))
  reused <- survic_impute(.impute_xgb_formula, d, method = "xgboost", fit = restored)
  expect_identical(as.data.frame(reused), as.data.frame(fill))
  invalid <- fit
  invalid$control$nthread <- 3L
  expect_error(survic_impute(.impute_xgb_formula, d, method = "xgboost", fit = invalid),
               "nthread` must be 1 or 2", fixed = TRUE)
  invalid$control$nthread <- 1L
  expect_error(survic_impute(.impute_xgb_formula, d, method = "xgboost", fit = invalid),
               "booster must match the fit's nthread", fixed = TRUE)
  expect_identical(Sys.getenv(variables, unset = NA_character_), threads)
  expect_identical(xgboost::xgb.get.config(), global)
})

test_that("all three AFT laws agree with independent conditional calculations", {
  skip_if_not_installed("survival")
  skip_if_not_installed("xgboost", "3.2.1.1")
  d <- .impute_xgb_fixture()
  unchanged <- c(4, 5, 6, 10)
  for (law in c("normal", "logistic", "extreme")) {
    cdf <- switch(law, normal = pnorm, logistic = plogis, extreme = function(u) -expm1(-exp(u)))
    quantile <- switch(law, normal = qnorm, logistic = qlogis, extreme = function(p) log(-log1p(-p)))
    density <- switch(law, normal = dnorm, logistic = dlogis, extreme = function(u) exp(u - exp(u)))
    med <- SurvIC:::.survic_impute(.impute_xgb_formula, d, "median", engine = "xgboost",
                                  control = list(error = law, nrounds = 12L, min_child_weight = 0),
                                  ids = row.names(d))
    fit <- med$fit
    avg <- SurvIC:::.survic_impute(.impute_xgb_formula, d, "mean", fit = fit)
    expect_identical(fit$status, "ok")
    expect_identical(fit$error, law)
    expect_identical(fit$version, as.character(utils::packageVersion("xgboost")))
    expect_identical(med$data, d)
    expect_identical(med$outcomes$id, row.names(d))
    expect_identical(med$outcomes$time[unchanged], d$L[unchanged])
    expect_identical(avg$outcomes$status[unchanged], c(1L, 0L, 0L, 0L))
    expect_false(any(med$outcomes$imputed[unchanged]))
    expect_true(all(fit$precision$status == "ok"))
    mu <- SurvIC:::.impute_xgb_margin(fit, d)
    for (i in setdiff(seq_len(nrow(d)), unchanged)) {
      L <- max(0, d$L[i], na.rm = TRUE)
      R <- d$R[i]
      F <- cdf((log(c(L, R)) - mu[i]) / fit$scale)
      ref_med <- exp(mu[i] + fit$scale * quantile(mean(F)))
      ref_avg <- stats::integrate(function(t) density((log(t) - mu[i]) / fit$scale) / fit$scale,
                                  L, R, rel.tol = 1e-10)$value / diff(F)
      expect_equal(med$outcomes$time[i], ref_med, tolerance = 2e-8)
      expect_equal(avg$outcomes$time[i], ref_avg, tolerance = 2e-8)
      expect_equal(med$outcomes$log_interval_probability[i], log(diff(F)), tolerance = 2e-8)
      expect_true(L < avg$outcomes$time[i] && med$outcomes$time[i] <= R)
    }
  }
})

test_that("training and imputation seeds are local and target labels stay double", {
  skip_if_not_installed("survival")
  skip_if_not_installed("xgboost", "3.2.1.1")
  d <- .impute_xgb_fixture()
  f <- update(.impute_xgb_formula, . ~ group * scale(x))
  train <- function() SurvIC:::.survic_impute(f, d, "median", engine = "xgboost",
                                             control = list(nrounds = 8L, min_child_weight = 0, seed = 41L))$fit
  # scale() ignores NA while capturing training parameters.
  set.seed(18L)
  previous <- .Random.seed
  fit <- train()
  expect_identical(.Random.seed, previous)
  set.seed(43L)
  previous <- .Random.seed
  expect_identical(SurvIC:::.impute_xgb_margin(fit, d), SurvIC:::.impute_xgb_margin(train(), d))
  expect_identical(.Random.seed, previous)
  rows <- c(3, 5, 8)
  new <- d[rows, ]
  new$L[1] <- 1
  new$R[1] <- 1 + 1e-10
  new$L[3] <- 1e100
  new$R[3] <- 2e100
  new$group <- factor(new$group, levels = c("B", "A"))
  once <- SurvIC:::.survic_impute(f, new, "random", seed = 21L, fit = fit)
  expect_identical(once$outcomes, SurvIC:::.survic_impute(f, new, "random", seed = 21L, fit = fit)$outcomes)
  expect_identical(.Random.seed, previous)
  expect_identical(once$outcomes$right, new$R)
  expect_identical(once$outcomes$time[2], new$L[2])
  expect_true(all(once$outcomes$time[c(1, 3)] > new$L[c(1, 3)] &
                  once$outcomes$time[c(1, 3)] <= new$R[c(1, 3)]))
  expect_true(once$outcomes$probability_underflow[3])
  expect_error(SurvIC:::.survic_impute(f, transform(new, group = "C"), "median", fit = fit),
               "new level")
})

test_that("the actual DMatrix labels expose material displacement and collapse", {
  skip_if_not_installed("survival")
  skip_if_not_installed("xgboost", "3.2.1.1")
  d <- .impute_xgb_fixture()
  ulp <- 2^-23
  d$L[2] <- 1 + .25 * ulp
  d$R[2] <- 1 + 2.25 * ulp
  impute <- function(dat, ...) SurvIC:::.survic_impute(.impute_xgb_formula, dat, "median",
                                                      engine = "xgboost", ids = row.names(dat), ...)
  error <- tryCatch(impute(d), error = identity)
  expect_s3_class(error, "survic_xgb_precision_error")
  expect_identical(error$audit$id, row.names(d))
  expect_equal(error$audit$relative_width_error[2], 0)
  expect_equal(error$audit$relative_displacement[2], .125)
  expect_warning(out <- impute(d, control = list(precision_action = "warn")),
                 class = "survic_xgb_precision_warning")
  expect_identical(out$fit$precision, error$audit)
  expect_true(out$outcomes$time[2] > d$L[2] && out$outcomes$time[2] <= d$R[2])
  d$L[2] <- 1
  d$R[2] <- 1 + 1e-10
  error <- tryCatch(impute(d, control = list(precision_action = "warn")), error = identity)
  expect_s3_class(error, "survic_xgb_precision_error")
  expect_identical(error$audit$status[2], "interval_collapsed")
  d$L[2] <- 1e-48
  d$R[2] <- Inf
  error <- tryCatch(impute(d), error = identity)
  expect_identical(error$audit$status[2], "censoring_type_changed")
})

test_that("optional tuning uses validation rows and refits the winner", {
  skip_if_not_installed("survival")
  skip_if_not_installed("xgboost", "3.2.1.1")
  d <- .impute_xgb_fixture()
  grid <- data.frame(error = c("normal", "logistic", "extreme"), scale = c(.4, .65, 1),
                     max_depth = c(2, 4, 2), nrounds = c(6, 7, 8))
  settings <- list(tuning = list(validation_rows = c(3L, 4L, 8L), grid = grid), min_child_weight = 0)
  result <- SurvIC:::.survic_impute(.impute_xgb_formula, d, "median", engine = "xgboost",
                                    control = settings, ids = row.names(d))
  tuning <- result$fit$tuning
  expect_identical(tuning$precision$training$id, row.names(d)[-settings$tuning$validation_rows])
  expect_identical(tuning$precision$validation$id, row.names(d)[settings$tuning$validation_rows])
  expect_identical(result$fit$precision$id, row.names(d))
  expect_true(all(tuning$grid$diagnosis == "ok"))
  expect_identical(which(tuning$grid$selected), which.min(tuning$grid$validation_loss))
  row <- tuning$grid[tuning$grid$selected, ]
  fixed <- c(list(error = row$error, scale = row$scale, nrounds = row$best_round, max_depth = row$max_depth),
             list(min_child_weight = 0))
  expect_identical(result$outcomes,
                   SurvIC:::.survic_impute(.impute_xgb_formula, d, "median", engine = "xgboost",
                                           control = fixed, ids = row.names(d))$outcomes)
  for (bad in list(c(3L, 3L), nrow(d) + 1L, seq_len(nrow(d)))) {
    settings$tuning$validation_rows <- bad
    expect_error(SurvIC:::.survic_impute(.impute_xgb_formula, d, "median", engine = "xgboost",
                                         control = settings), "unique, nonempty validation_rows")
  }
  expect_error(SurvIC:::.survic_impute(update(.impute_xgb_formula, . ~ x + L), d, "median",
                                       engine = "xgboost"), "exclude the response")
})
