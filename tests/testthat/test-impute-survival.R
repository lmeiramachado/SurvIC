# Analytic and independent numerical oracles from the experimental adapter.
.impute_test_regions <- function(a, b, closed = a == b) {
  data.frame(left = a, right = b, left_closed = closed, right_closed = is.finite(b))
}

test_that("an exact half-mass tie keeps the lower median before a gap", {
  r <- .impute_test_regions(c(1, 3, 8), c(2, 4, 9))
  for (mass in list(c(5, 11, 16) / 32, c(11, 5, 16) / 32, c(17, 47, 64) / 128)) {
    point <- .imp_region_turnbull(r, mass, 0, 9, "median", "uniform")
    step <- .imp_region_turnbull(r, mass, 0, 9, "median", "step")
    bounds <- .imp_region_turnbull(r, mass, 0, 9, "median", "bounds")
    expect_identical(point$time, 4)
    expect_identical(step$time, 4)
    expect_identical(c(bounds$lower, bounds$upper), c(3, 4))
  }
  # The first region can retain all its mass below the window's upper cut.
  # Such a witness reaches exactly half without including the last region.
  r <- .impute_test_regions(c(0, 3, 8), c(2, 4, 9))
  result <- .imp_region_turnbull(r, c(5, 11, 16) / 32, 1, 9, "median", "bounds")
  expect_identical(c(result$lower, result$upper), c(3, 9))
  r <- .impute_test_regions(c(0, 3, 8, 10), c(2, 4, 9, 11))
  clipped <- .imp_region_turnbull(r, c(10, 11, 16, 27) / 64, 1, 9, "median", "uniform")
  expect_identical(clipped$time, 4)
})

test_that("a degenerate piece gives its stored endpoint exactly", {
  r <- .impute_test_regions(c(1, 2.5), c(2.5, 4.5))
  median <- .imp_region_turnbull(r, c(0.36275214726555471, 0.40118309059230950),
                                  2.4466117227450015, 4.5, "median", "step")
  expect_identical(median$time, 4.5)
  atom <- .Machine$double.xmin * .Machine$double.eps
  mean <- .imp_region_turnbull(.impute_test_regions(atom, atom), 1, 0, atom)
  expect_identical(mean$time, atom)
})

testthat::test_that("the two-region example separates conventional summaries and identification", {
  regions <- .impute_test_regions(c(3, 6), c(5, 8))
  w <- c(3, 4) / 7
  run <- function(method, representation) .imp_region_turnbull(regions, w, 2, 8, method, representation)
  testthat::expect_equal(run("mean", "step")$time, 47/7)
  testthat::expect_equal(run("mean", "uniform")$time, 40/7)
  testthat::expect_equal(run("median", "step")$time, 8)
  testthat::expect_equal(run("median", "uniform")$time, 6.25)
  testthat::expect_equal(.imp_region_turnbull(regions, w, 2, 8, "random", p = .2)$time, 3 + .4 * 7/3)
  testthat::expect_equal(.imp_region_turnbull(regions, w, 2, 8, "random", p = .9)$time, 7.65)
  testthat::expect_equal(.imp_region_turnbull(regions, w, 2, 8, "random", "step", p = .2)$time, 5)
  bounds <- run("mean", "bounds")
  testthat::expect_equal(c(bounds$lower, bounds$upper), c(33, 47) / 7)
  testthat::expect_false(bounds$lower_attained)
  testthat::expect_true(bounds$upper_attained)
  testthat::expect_true(is.na(bounds$time))
  testthat::expect_equal(run("mean", "uniform")$time, (bounds$lower + bounds$upper) / 2)
  median <- run("median", "bounds")
  testthat::expect_equal(c(median$lower, median$upper), c(6, 8))
  testthat::expect_false(median$lower_attained)
})

.impute_survival_formula <- survival::Surv(L, R, type = "interval2") ~ x

test_that("the marginal adapter reuses a fit and preserves the data contract", {
  skip_if_not_installed("survival")
  f <- .impute_survival_formula
  train <- data.frame(L = c(0, 0, 2, 2, 5), R = c(2, 2, 4, 4, Inf), x = 1:5)
  reference <- turnbull(train$L, train$R, time_origin = 0)
  direct <- .survic_impute(f, train, "mean", engine = "turnbull")
  expect_identical(direct$fit$mass, reference$mass)
  expect_identical(direct$fit$regions, reference$regions)
  expect_equal(exp(direct$outcomes$log_interval_probability[1:4]), reference$fitted_probabilities[1:4])
  expect_identical(direct$outcomes$time, .survic_impute(f, train)$outcomes$time)

  test <- data.frame(L = c(1, NA, 4, 1, 5, 6), R = c(3, 2, 4, 1, Inf, 7), x = 6:1,
                      row.names = paste0("row-", 6:1))
  ids <- letters[1:6]
  mean <- .survic_impute(f, test, "mean", fit = reference, ids = ids)
  expect_identical(mean$data, test)
  expect_identical(mean$outcomes$id, ids)
  expect_identical(row.names(mean$outcomes), row.names(test))
  expect_identical(mean$outcomes$left, replace(test$L, 2, -Inf))
  expect_identical(mean$outcomes$right, test$R)
  expect_identical(mean$outcomes$time[2:5], c(1, 4, 1, 5))
  expect_identical(mean$outcomes$status, c(1L, 1L, 1L, 1L, 0L, 1L))
  expect_identical(mean$outcomes$imputed, c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE))
  expect_equal(mean$outcomes$time[1], 2)
  expect_equal(exp(mean$outcomes$log_interval_probability[1]), sum(reference$mass[1:2]) / 2)
  expect_identical(mean$outcomes$diagnosis[6], "undefined_uniform_region")
  bounds <- .survic_impute(f, test, "mean", fit = reference, representation = "bounds")
  expect_true(all(is.na(bounds$outcomes$time[c(1, 2, 6)])))
  expect_false(any(bounds$outcomes$imputed))
  expect_equal(bounds$outcomes$conditional_lower[1], 1)
  expect_equal(bounds$outcomes$conditional_upper[1], 3)
  expect_true(bounds$outcomes$probability_may_be_zero[1])
  expect_true(is.na(bounds$outcomes$log_interval_probability[1]))
  expect_false(bounds$outcomes$lower_attained[2])
  expect_true(bounds$outcomes$upper_attained[2])
  expect_error(.survic_impute(f, test, "random", fit = reference, representation = "bounds"), "mean or median")
  expect_error(.survic_impute(f, test, "minimax_squared", fit = reference), "arg")
  expect_error(.survic_impute(f, test, "mean", fit = reference, time_origin = 1), "compatible survival fit")

  set.seed(412)
  initial <- .Random.seed
  a <- .survic_impute(f, test, "random", fit = reference, seed = 193)
  b <- .survic_impute(f, test, "random", fit = reference, seed = 193)
  expect_identical(a, b)
  expect_identical(.Random.seed, initial)
  expect_true(all(a$outcomes$time[1:2] > c(1, 0) & a$outcomes$time[1:2] <= c(3, 2)))

  hard <- data.frame(L = c(1, 2, 0), R = c(1, 2, 3), x = 0)
  bad <- .survic_impute(f, hard, "mean", engine = "turnbull",
                        control = list(maxit = 1L, tol = 1e-12, weights = c(1, 2, 10)))
  expect_false(bad$fit$converged)
  expect_identical(bad$outcomes$diagnosis, c("exact", "exact", "unavailable_fit"))
  expect_length(bad$fit_warnings, 1L)
})

test_that("conditional Turnbull keeps the local fit, KKT and zero versus absent mass separate", {
  skip_if_not_installed("survival")
  f <- .impute_survival_formula
  data <- data.frame(L = c(0, 2, 4, 0, 2), R = c(2, 4, 4, 2, 4), x = c(0, 1, 0, .05, .06))
  small <- .survic_impute(f, data, "mean", engine = "conditional", covariate = "x", bandwidth = .075)
  wide <- .survic_impute(f, data, "mean", engine = "conditional", covariate = "x", bandwidth = 1.1)
  expect_identical(small$fit$bandwidth, .075)
  expect_identical(wide$fit$bandwidth, 1.1)
  expect_lt(small$outcomes$n_eff[1], wide$outcomes$n_eff[1])
  expect_true(all(small$outcomes$fit_converged[small$outcomes$imputed]))
  expect_true(all(is.finite(wide$outcomes$kkt_residual[wide$outcomes$imputed])))
  near <- data.frame(L = c(2, 0, 0), R = c(3, 2, 2), x = c(0, 3, 99))
  fit <- suppressWarnings(turnbull_cond(data$L, data$R, x = data$x, at = c(0, 3),
                                         bandwidth = .01, time_origin = 0))
  result <- .survic_impute(f, near, "mean", covariate = "x", fit = fit)
  expect_identical(result$outcomes$diagnosis,
                   c("zero_interval_probability", "no_local_weight", "unfitted_profile"))
  expect_equal(result$outcomes$n_local, c(2, 0, NA))
  expect_true(all(is.na(result$outcomes$time)))
})

test_that("PH uses the approved prediction scale and keeps a residual tail explicit", {
  skip_if_not_installed("survival")
  f <- .impute_survival_formula
  set.seed(812041L)
  x <- runif(100, -1, 1)
  t <- 2.3 * (rexp(100) * exp(-.85*x))^(1/1.5)
  cut <- c(1, 2.5, 4.5)
  idx <- findInterval(t, cut)
  train <- data.frame(L = c(0, cut)[idx + 1L], R = c(cut, Inf)[idx + 1L], x)
  fit <- survic_ph(f, train, time_origin = 0)
  expect_true(fit$converged)
  fit_again <- .survic_impute(f, train, "mean", engine = "ph")
  expect_identical(fit_again$fit$baseline, fit$baseline)
  new <- data.frame(L = c(1, 2.5, 4.5, 2, 4.5), R = c(2.5, 4.5, 6, 2, Inf),
                     x = c(-.3, .7, .1, .2, .3))
  med <- .survic_impute(f, new, "median", fit = fit)
  expect_identical(med$outcomes$representation[1:3], rep("linear", 3))
  expect_identical(med$outcomes$diagnosis[3:5], c("undefined_ph_tail", "exact", "right_censored"))
  expect_identical(med$outcomes$time[4:5], c(2, 4.5))
  for (i in 1:2) {
    endpoints <- predict(fit, new[i, ], c(new$L[i], new$R[i]), type = "step")$survival
    evaluated <- predict(fit, new[i, ], med$outcomes$time[i], type = "linear")$survival
    expect_equal(exp(med$outcomes$log_interval_probability[i]), -diff(endpoints))
    expect_equal(evaluated, mean(endpoints), tolerance = 1e-12)
  }
  bounds <- .survic_impute(f, new, "mean", fit = fit, representation = "bounds")
  expect_equal(c(bounds$outcomes$conditional_lower[3], bounds$outcomes$conditional_upper[3]), c(4.5, 6))
  expect_true(bounds$outcomes$probability_may_be_zero[3])
  expect_false(any(bounds$outcomes$imputed))
  expect_identical(.survic_impute(f, new, "mean", engine = "ph")$fit_status, "fit_required_for_exact")
})

testthat::test_that("partial overlap respects point masses and admits variable mass for bounds", {
  regions <- .impute_test_regions(c(0, 3, 5, 7), c(2, 3, 9, 7))
  regions <- regions[c(1, 2, 3), ]
  w <- c(2, 4, 2) / 8
  uniform <- .imp_region_turnbull(regions, w, 1, 7)
  testthat::expect_equal(exp(uniform$log_probability), 6/8)
  testthat::expect_equal(uniform$time, (1.5 + 4 * 3 + 6) / 6)
  step <- .imp_region_turnbull(regions, w, 1, 7, representation = "step")
  testthat::expect_equal(exp(step$log_probability), 6/8)
  testthat::expect_equal(step$time, 16/6)
  selection <- expand.grid(first = c(0, 2), third = c(0, 2))
  for (method in c("mean", "median")) {
    evaluate <- if (method == "mean") mean else function(x) sort(x)[ceiling(length(x)/2)]
    lo <- apply(selection, 1, function(n) evaluate(rep(c(1, 3, 5), c(n[1], 4, n[2]))))
    hi <- apply(selection, 1, function(n) evaluate(rep(c(2, 3, 7), c(n[1], 4, n[2]))))
    result <- .imp_region_turnbull(regions, w, 1, 7, method, "bounds")
    testthat::expect_equal(c(result$lower, result$upper), c(min(lo), max(hi)))
    testthat::expect_true(is.na(result$log_probability))
    testthat::expect_false(result$probability_may_be_zero)
  }
  only_partial <- .imp_region_turnbull(regions[1, ], 1, 1, 1.5, representation = "bounds")
  testthat::expect_true(only_partial$probability_may_be_zero)
  testthat::expect_equal(c(only_partial$lower, only_partial$upper), c(1, 1.5))
  ignored <- .imp_region_turnbull(.impute_test_regions(c(1, 6), c(1, Inf)), c(1, 0), 0, 10)
  testthat::expect_equal(ignored$time, 1)
  testthat::expect_identical(.imp_region_turnbull(regions, w, 11, 12)$status, "zero_interval_probability")
  testthat::expect_identical(.imp_region_turnbull(.impute_test_regions(3, Inf), 1, 4, 5)$status,
                             "undefined_uniform_region")
  # A non-point region contributes zero under a continuous representation
  # when intersected only at its closed endpoint from the left-hand side.
  touch <- .imp_region_turnbull(.impute_test_regions(c(3, 4), c(3, 5), c(TRUE, TRUE)), c(.5, .5), 2, 4)
  testthat::expect_equal(touch$time, 3)
  testthat::expect_equal(exp(touch$log_probability), .5)
  subnormal <- .Machine$double.xmin * .Machine$double.eps
  thin <- .imp_region_turnbull(.impute_test_regions(0, 2), subnormal, 0, .5)
  testthat::expect_equal(thin$time, .25)
  testthat::expect_true(is.finite(thin$log_probability) && exp(thin$log_probability) == 0)
})


testthat::test_that("identification conditional on a supplied mass vector cannot resolve a ridge", {
  # This example identifies p1 + p2, and splits one observational
  # equivalence class into two pieces. It is not a reduced Turnbull support.
  regions <- .impute_test_regions(c(1, 3, 5), c(2, 4, 6))
  A <- rbind(c(1, 1, 0), c(0, 0, 1))
  p <- c(.25, .25, .5)
  q <- c(.125, .375, .5)
  testthat::expect_identical(drop(A %*% p), drop(A %*% q))
  first <- .imp_region_turnbull(regions, p, 0, 4, representation = "bounds")
  second <- .imp_region_turnbull(regions, q, 0, 4, representation = "bounds")
  testthat::expect_equal(c(first$lower, first$upper), c(2, 3))
  testthat::expect_equal(c(second$lower, second$upper), c(2.5, 3.5))
})

testthat::test_that("linear PH agrees with quadrature and inversion of the PH law", {
  base <- data.frame(time = c(2, 5, 6), increment = c(.4, .8, .6),
                     cumulative = c(.4, 1.2, 1.8), absorbing = FALSE)
  for (rr in c(.5, 2, 5)) {
    for (limits in list(c(.7, 4.2), c(2, 5), c(1, 5.7))) {
      L <- limits[1]; R <- limits[2]
      H <- stats::approxfun(c(0, base$time), rr * c(0, base$cumulative))
      S <- function(t) exp(-H(t))
      q <- S(L) - S(R)
      cdf <- function(t) (S(L) - S(t)) / q
      cuts <- sort(c(L, base$time[base$time > L & base$time < R], R))
      mean <- L + sum(vapply(seq_len(length(cuts) - 1L), function(i) {
        stats::integrate(function(t) 1 - cdf(t), cuts[i], cuts[i + 1L],
                         rel.tol = 1e-12)$value
      }, 0))
      fit <- .imp_region_ph_window(base, log(rr), 0, L, R)
      testthat::expect_equal(fit$time, mean, tolerance = 1e-12)
      testthat::expect_equal(exp(fit$log_probability), q, tolerance = 1e-12)
      for (p in c(.1, .5, .95)) {
        value <- .imp_region_ph_window(base, log(rr), 0, L, R, "random", p = p)
        testthat::expect_equal(cdf(value$time), p, tolerance = 1e-12)
      }
    }
  }
  med <- .imp_region_ph_window(base, log(5), 0, 2, 5, "median")
  testthat::expect_lt(med$time, 3.5)
  step <- .imp_region_ph_window(base, log(5), 0, 2, 5, "median", "step")
  testthat::expect_equal(step$time, 5)
  bounds <- .imp_region_ph_window(base, log(5), 0, 2, 5, "median", "bounds")
  testthat::expect_equal(c(bounds$lower, bounds$upper), c(2, 5))
  testthat::expect_false(bounds$lower_attained)
  testthat::expect_identical(.imp_region_ph_window(base, 0, 0, 5, 7)$status, "undefined_ph_tail")
  tail <- .imp_region_ph_window(base, 0, 0, 6, 7, representation = "bounds")
  testthat::expect_equal(c(tail$lower, tail$upper), c(6, 7))
  testthat::expect_true(tail$probability_may_be_zero)
  base$increment[3] <- base$cumulative[3] <- Inf
  base$absorbing[3] <- TRUE
  testthat::expect_identical(.imp_region_ph_window(base, 0, 0, 5, 6)$status, "undefined_linear_hazard")
  testthat::expect_equal(.imp_region_ph_window(base, 0, 0, 5, 8, representation = "step")$time, 6)
  testthat::expect_identical(.imp_region_ph_window(base, 0, NULL, -Inf, 1)$status, "undefined_linear_hazard")
  testthat::expect_equal(.imp_region_exp_mean_fraction(c(0, 1e-15, 1)), c(.5, .5, 1 - 1/expm1(1)))
  rare_base <- data.frame(time = c(1, 2), increment = c(800, 1),
                          cumulative = c(800, 801), absorbing = FALSE)
  rare <- .imp_region_ph_window(rare_base, 0, 0, 1, 2)
  testthat::expect_equal(rare$log_probability, -800 + log1p(-exp(-1)), tolerance = 1e-13)
  testthat::expect_identical(exp(rare$log_probability), 0)
  testthat::expect_equal(rare$time, 2 - 1/expm1(1), tolerance = 1e-13)
})
