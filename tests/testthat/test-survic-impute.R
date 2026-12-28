skip_if_not_installed("survival")

.imputation_fixture <- function() {
  visits <- c(0, 1, 2, 4, Inf)
  counts <- c(8, 10, 7, 5, 5, 8, 8, 9)
  data.frame(L = rep(rep(visits[1:4], 2), counts), R = rep(rep(visits[2:5], 2), counts),
             group = factor(rep(c("A", "B"), each = 30)), row.names = paste0("p", 1:60))
}

.imputation_formula <- survival::Surv(L, R, type = "interval2") ~ group

.imputation_reference_law <- function(dist, mu, sigma) {
  switch(dist,
    exponential = list(p = function(t) pexp(t, exp(-mu)), q = function(p) qexp(p, exp(-mu)),
                       d = function(t) dexp(t, exp(-mu), log = TRUE)),
    weibull = list(p = function(t) pweibull(t, 1 / sigma, exp(mu)),
                   q = function(p) qweibull(p, 1 / sigma, exp(mu)),
                   d = function(t) dweibull(t, 1 / sigma, exp(mu), log = TRUE)),
    lognormal = list(p = function(t) plnorm(t, mu, sigma), q = function(p) qlnorm(p, mu, sigma),
                     d = function(t) dlnorm(t, mu, sigma, log = TRUE)),
    loglogistic = list(p = function(t) plogis(log(t), mu, sigma),
                       q = function(p) exp(qlogis(p, mu, sigma)),
                       d = function(t) dlogis(log(t), mu, sigma, log = TRUE) - log(t)))
}

.imputation_test_conditional <- function(l, r, mu, sigma, dist, method, p = .5) {
  .imp_aft_conditional(l, r, 0, (log(l) - mu) / sigma, (log(r) - mu) / sigma,
                        sigma, dist, method, p)
}

test_that("midpoints, exact events, and right censoring preserve row alignment", {
  d <- data.frame(L = c(NA_real_, 1, 3, 5, 1, NA_real_),
                  R = c(2, 1, 7, Inf, 1 + .Machine$double.eps, 0),
                  group = factor(c("B", "A", "B", "A", NA, "B")),
                  other = c("b", "c", "a", "f", "e", "d"),
                  row.names = c("b", "c", "a", "f", "e", "d"))
  res <- .survic_impute(.imputation_formula, d)
  x <- res$outcomes
  expect_identical(res$data, d)
  expect_identical(row.names(x), row.names(d))
  expect_identical(x$id, 1:6)
  expect_identical(x$left, c(-Inf, 1, 3, 5, 1, -Inf))
  expect_identical(x$right, d$R)
  expect_identical(x$time, c(1, 1, 5, 5, d$R[5], NA_real_))
  expect_identical(x$imputed, c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_identical(x$status, c(1L, 1L, 1L, 0L, 1L, 1L))
  expect_identical(x$diagnosis[5:6], c("midpoint_rounded_to_upper", "empty_interval_at_origin"))
  expect_s3_class(survival::Surv(x$time, x$status), "Surv")
  expect_null(res$fit)
  expect_error(.survic_impute(.imputation_formula, d, seed = 12), "random method")
  expect_error(.survic_impute(.imputation_formula, transform(d, L = -1)), "time_origin")
})

test_that("parametric fits and truncated medians and means match independent calculations", {
  d <- .imputation_fixture()
  given <- c(NA_real_, 1, 2, 4)
  probe <- data.frame(L = rep(given, 2), R = rep(c(1, 2, 4, Inf), 2),
                      group = factor(rep(c("A", "B"), each = 4)))
  for (dist in c("exponential", "weibull", "lognormal", "loglogistic")) {
    result <- .survic_impute(.imputation_formula, d, method = "median", dist = dist)
    fit <- SurvIC::survic_parametric(.imputation_formula, d, dist)
    fields <- setdiff(names(fit), "call")
    expect_identical(result$fit[fields], fit[fields])
    expect_identical(result$fit_status, "ok")
    med <- .survic_impute(.imputation_formula, probe, method = "median", fit = fit)
    mean <- .survic_impute(.imputation_formula, probe, method = "mean", fit = fit)
    expect_identical(med$data, probe)
    expect_identical(mean$data, probe)
    beta <- coef(fit)
    for (i in seq_len(nrow(probe))) {
      R <- probe$R[i]
      if (!is.finite(R)) {
        expect_identical(med$outcomes$time[i], probe$L[i])
        expect_identical(mean$outcomes$time[i], probe$L[i])
        expect_identical(mean$outcomes$status[i], 0L)
        next
      }
      L <- if (is.na(probe$L[i])) 0 else probe$L[i]
      law <- .imputation_reference_law(dist, beta[1L] + beta[2L] * (probe$group[i] == "B"), fit$sigma)
      F <- law$p(c(L, R))
      mass <- diff(F)
      expected <- law$q(mean(F))
      average <- integrate(function(t) t * exp(law$d(t)), L, R, rel.tol = 1e-10)$value / mass
      expect_equal(med$outcomes$time[i], expected, tolerance = 5e-9)
      expect_equal(mean$outcomes$time[i], average, tolerance = 5e-9)
      expect_equal(mean$outcomes$log_interval_probability[i], log(mass), tolerance = 5e-9)
      expect_true(mean$outcomes$time[i] > L && mean$outcomes$time[i] <= R)
      expect_true(med$outcomes$time[i] > L && med$outcomes$time[i] <= R)
    }
  }
})

test_that("the supplied fit supports mixed exact and interval responses without refitting", {
  d <- .imputation_fixture()
  fit <- SurvIC::survic_parametric(.imputation_formula, d, "exponential", time_origin = 0)
  d$R[1] <- d$L[1]
  d$R[2] <- 0
  d$L[2] <- NA_real_
  x <- .survic_impute(.imputation_formula, d, "median", fit = fit)
  expect_identical(x$fit, fit)
  expect_identical(x$outcomes$time[1:2], c(0, NA_real_))
  expect_identical(x$outcomes$diagnosis[1:2], c("exact", "empty_interval_at_origin"))
  expect_true(all(x$outcomes$imputed[3:8]))
  y <- .survic_impute(.imputation_formula, d[-2, ], "median", dist = "exponential")
  expect_identical(y$fit_status, "fit_required_for_exact")
  expect_true(all(is.na(y$outcomes$time[y$outcomes$diagnosis == "fit_required_for_exact"])))
  expect_null(y$fit)
  expect_error(SurvIC::survic_parametric(.imputation_formula, d[-2, ], "exponential"), "Exact")

  shifted <- transform(d, L = L - 8, R = R - 8)
  training <- transform(.imputation_fixture(), L = L - 8, R = R - 8)
  other <- SurvIC::survic_parametric(.imputation_formula, training, "exponential", time_origin = -8)
  z <- .survic_impute(.imputation_formula, shifted, "median", fit = other)
  expect_equal(z$outcomes$time + 8, x$outcomes$time, tolerance = 1e-12)
  expect_identical(z$outcomes$diagnosis, x$outcomes$diagnosis)
  expect_error(.survic_impute(.imputation_formula, d, "median", dist = "weibull", fit = fit),
               "compatible")
  expect_error(.survic_impute(.imputation_formula, d, "median", fit = fit,
                                           time_origin = -8), "compatible")
})

test_that("small probabilities, narrow windows and extremely skewed moments are retained", {
  a <- 800
  b <- 801
  e <- .imputation_test_conditional(a, b, 0, 1, "exponential", "median")
  m <- .imputation_test_conditional(a, b, 0, 1, "exponential", "mean")
  expect_identical(e$status, "ok")
  expect_identical(m$status, "ok")
  expect_equal(e$time - a, -log1p(.5 * expm1(-1)), tolerance = 1e-10)
  expect_equal(m$time - a, 1 - 1 / expm1(1), tolerance = 1e-10)
  expect_equal(m$log_probability, -a + log(-expm1(-1)), tolerance = 1e-12)
  expect_identical(exp(m$log_probability), 0)

  for (family in c("weibull", "lognormal", "loglogistic")) {
    tail_location <- if (family == "weibull") -3 else -40
    for (design in list(c(1, exp(.1), tail_location, 1), c(1, 1 + 1e-10, -5, .8),
                        c(1, 1 + 1e-12, 39, 1))) {
      l <- design[1L]; r <- design[2L]; mu <- design[3L]; sigma <- design[4L]
      law <- .imputation_reference_law(family, mu, sigma)
      peak <- max(law$d(c(l, r)))
      # Integrate in a unit window with the density rescaled before exponentiation.
      f <- function(x) exp(law$d(l + x * (r - l)) - peak)
      mass <- integrate(f, 0, 1, rel.tol = 1e-7)$value
      expect_true(is.finite(mass) && mass > 0)
      mean <- integrate(function(x) x * f(x), 0, 1, rel.tol = 1e-7)$value / mass
      median <- uniroot(function(x) integrate(f, 0, x, rel.tol = 1e-7)$value / mass - .5,
                       c(0.01, .99), tol = 1e-8)$root
      for (method in c("mean", "median")) {
        z <- .imputation_test_conditional(l, r, mu, sigma, family, method)
        expect_identical(z$status, "ok")
        # Compare absolute times at the attainable precision of the endpoints.
        target <- l + (r - l) * if (method == "mean") mean else median
        expect_lte(abs(z$time - target), max(16 * .Machine$double.eps, 1e-8 * (r - l)))
      }
    }
  }
  right <- 1e300
  m <- .imputation_test_conditional(0, right, 0, 1, "loglogistic", "mean")
  expect_identical(m$status, "ok")
  expect_equal(m$time, log1p(right) / plogis(log(right)) - 1, tolerance = 2e-8)
  q <- .imputation_test_conditional(1e-305, 1e300, -690, .4, "lognormal", "median")
  expect_identical(q$status, "ok")
  expect_equal(q$time / exp(-690), 1, tolerance = 1e-9)
  reject <- .imputation_test_conditional(1, 2, -1e200, 1, "lognormal", "median")
  expect_identical(reject$status, "interval_probability_unresolved")
  expect_true(is.na(reject$time))
  reject <- .imputation_test_conditional(1, 1 + .Machine$double.eps, 0, 1, "exponential", "median")
  expect_true(reject$status %in% c("open_lower_endpoint_unresolved", "ok"))
  expect_true(is.na(reject$time) || reject$time > 1)
})

test_that("random imputations recover the conditional law and seeded RNG state", {
  training <- .imputation_fixture()
  n <- 1800L
  set.seed(1934)
  before <- .Random.seed
  for (dist in c("exponential", "weibull", "lognormal", "loglogistic")) {
    fit <- SurvIC::survic_parametric(.imputation_formula, training, dist)
    d <- data.frame(L = rep(c(0, 1), each = n / 2L), R = rep(c(1, 3), each = n / 2L),
                    group = rep("B", n))
    result <- .survic_impute(.imputation_formula, d, "random", fit = fit, seed = 332L)
    expect_identical(.Random.seed, before)
    expect_true(all(result$outcomes$imputed))
    expect_true(all(d$L < result$outcomes$time & result$outcomes$time <= d$R))
    mu <- sum(coef(fit))
    law <- .imputation_reference_law(dist, mu, fit$sigma)
    v <- (law$p(result$outcomes$time) - law$p(d$L)) / (law$p(d$R) - law$p(d$L))
    expect_lt(max(abs(v - .imp_uniform(n, 332L))), 2e-8)
    expect_lt(max(abs(sort(v) - seq_len(n) / n)), .04)
    next_result <- .survic_impute(.imputation_formula, d, "random", fit = fit, seed = 332L)
    expect_identical(result$outcomes, next_result$outcomes)
  }
  had_seed <- .Random.seed
  on.exit(assign(".Random.seed", had_seed, .GlobalEnv))
  rm(".Random.seed", envir = .GlobalEnv)
  .imp_uniform(3L, 77L)
  expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})

test_that("separation blocks imputation and a fitted formula keeps its factor coding", {
  d <- data.frame(L = rep(c(0, 1), each = 5), R = rep(c(1, Inf), each = 5),
                  group = rep(c("A", "B"), each = 5))
  result <- .survic_impute(.imputation_formula, d, "mean", "exponential")
  expect_identical(result$fit_status, "separation")
  expect_true(all(result$outcomes$diagnosis[1:5] == "fit_unavailable"))
  expect_true(all(is.na(result$outcomes$time[1:5])))
  expect_equal(result$outcomes$time[6:10], rep(1, 5))

  d <- .imputation_fixture()
  d$x <- rep(1:10, 6)
  contrasts(d$group) <- contr.sum(2)
  formula <- update(.imputation_formula, . ~ group + scale(x))
  fit <- SurvIC::survic_parametric(formula, d, "exponential")
  profiles <- d[c(36, 1, 36, 22), ]
  profiles$group <- as.character(profiles$group)
  x <- .survic_impute(formula, d, "mean", fit = fit)
  y <- .survic_impute(formula, profiles, "mean", fit = fit)
  expect_equal(y$outcomes$time, x$outcomes$time[c(36, 1, 36, 22)])
  expect_identical(y$data, profiles)
  expect_error(.survic_impute(formula, transform(profiles, group = "C"),
                                           "mean", fit = fit), "unknown factor level")
})

test_that("unverified existence and weak information cannot supply imputations", {
  visits <- rep(rep(c(.5, 2), 3L), each = 20L)
  yes <- rep(c(rep(TRUE, 6), rep(FALSE, 14), rep(TRUE, 14), rep(FALSE, 6)), 3L)
  d <- data.frame(L = ifelse(yes, 0, visits), R = ifelse(yes, visits, Inf),
                  z = rep(0:2, each = 40L))
  formula <- update(.imputation_formula, . ~ z)
  f <- .survic_impute(formula, d, "median", "lognormal")
  expect_identical(f$fit_status, "existence_inconclusive")
  expect_true(all(f$outcomes$diagnosis[yes] == "fit_unavailable"))
  expect_true(all(is.na(f$outcomes$time[yes])))

  x <- rep(c(-1, 0, 1), each = 4L)
  d <- data.frame(L = rep(c(0, .5, 1.3, 1.9), 3L),
                  R = rep(c(.5, 1.3, 1.9, Inf), 3L),
                  x = x, near = x + (x == 0) * 1e-6)
  fit <- .survic_impute(update(.imputation_formula, . ~ x + near), d, "mean", "lognormal")
  expect_true(fit$fit_status %in% c("weak_information", "singular_information", "score_not_converged"))
  expect_false(any(fit$outcomes$imputed))
  expect_identical(fit$outcomes$time[is.infinite(d$R)], d$L[is.infinite(d$R)])
})

test_that("a rounded zero probability does not invalidate a normalized conditional law", {
  fit <- SurvIC::survic_parametric(.imputation_formula, .imputation_fixture(), "exponential")
  d <- data.frame(L = c(5000, 5100), R = c(5001, Inf), group = "B")
  x <- .survic_impute(.imputation_formula, d, "median", fit = fit)$outcomes
  expect_identical(x$diagnosis, c("ok", "right_censored"))
  expect_identical(x$probability_underflow, c(TRUE, NA))
  expect_lt(x$log_interval_probability[1L], -745)
  expect_gt(x$time[1L], d$L[1L])
  expect_lte(x$time[1L], d$R[1L])
})

test_that("the internal engine keeps identifiers aligned with its original input", {
  expect_false(".survic_impute" %in% getNamespaceExports("SurvIC"))
  d <- .imputation_fixture()[c(60L, 3L, 16L, 33L, 1L, 20L), ]
  d$participant <- paste0("individual-", c(20, 1, 21, 11, 12, 9))
  fit <- survic_parametric(.imputation_formula, .imputation_fixture(), "weibull")
  ans <- .survic_impute(.imputation_formula, d, "median", fit = fit, ids = d$participant)
  expect_identical(ans$data, d)
  expect_identical(ans$outcomes$id, d$participant)
  expect_identical(row.names(ans$outcomes), row.names(d))
  expect_identical(ans$outcomes$left, d$L)
  expect_identical(ans$outcomes$right, d$R)
  expect_identical(ans$outcomes$time[is.infinite(d$R)], d$L[is.infinite(d$R)])
  expect_true(all(ans$outcomes$time[ans$outcomes$imputed] > d$L[ans$outcomes$imputed]))
  expect_true(all(ans$outcomes$time[ans$outcomes$imputed] <= d$R[ans$outcomes$imputed]))
  expect_error(.survic_impute(.imputation_formula, d, ids = rep("repeated", nrow(d))), "must be unique")
})

test_that("unusable parameters are diagnosed and observations without targets need no fit", {
  fit <- survic_parametric(.imputation_formula, .imputation_fixture(), "exponential")
  d <- data.frame(L = c(1, 3, 5), R = c(2, 3, Inf), group = "B")
  fit$working$theta[1L] <- Inf
  ans <- .survic_impute(.imputation_formula, d, "mean", fit = fit)
  expect_identical(ans$fit_status, "fit_parameters_unavailable")
  expect_identical(ans$outcomes$time, c(NA_real_, 3, 5))
  expect_identical(ans$outcomes$diagnosis, c("fit_unavailable", "exact", "right_censored"))
  expect_false(any(ans$outcomes$imputed))
  no_targets <- .survic_impute(.imputation_formula, d[-1L, c("L", "R")], "random", seed = 12L)
  expect_identical(no_targets$outcomes$time, c(3, 5))
  expect_identical(no_targets$outcomes$status, c(1L, 0L))
  expect_identical(no_targets$fit_status, "not_needed")
  expect_null(no_targets$fit)
})
