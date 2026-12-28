regression_accessors_data <- function() {
  visits <- c(0, .5, 1, 1.75, 3, Inf)
  counts <- list(c(9, 12, 10, 8, 7), c(5, 8, 11, 12, 10), c(3, 6, 9, 13, 15))
  data <- do.call(rbind, lapply(seq_along(counts), function(i) {
    data.frame(left = rep(head(visits, -1), counts[[i]]),
               right = rep(tail(visits, -1), counts[[i]]),
               group = factor(LETTERS[i], levels = LETTERS[1:3]))
  }))
  data$left[data$left == 0] <- NA_real_
  data$x <- rep(c(-1, .2, 1), length.out = nrow(data))
  data
}

test_that("parametric likelihood and information criteria match survreg", {
  skip_if_not_installed("survival")
  data <- regression_accessors_data()
  families <- c("exponential", "weibull", "lognormal", "loglogistic")
  fits <- list()
  references <- list()
  for (formula in list(survival::Surv(left, right, type = "interval2") ~ 1,
                      survival::Surv(left, right, type = "interval2") ~ x + group)) {
    for (family in families) {
      fit <- survic_parametric(formula, data, family)
      reference <- survival::survreg(formula, data, dist = family)
      likelihood <- stats::logLik(fit)
      df <- length(stats::coef(reference)) + as.integer(family != "exponential")
      expect_s3_class(likelihood, "logLik")
      expect_identical(attr(likelihood, "status"), "ok")
      expect_equal(attr(likelihood, "df"), df)
      expect_identical(attr(likelihood, "nobs"), nrow(data))
      expect_identical(stats::nobs(fit), nrow(data))
      expect_identical(as.numeric(likelihood), fit$loglik)
      expect_equal(as.numeric(likelihood), as.numeric(stats::logLik(reference)), tolerance = 1e-10)
      expect_equal(stats::AIC(fit), stats::AIC(reference), tolerance = 1e-10)
      expect_equal(stats::BIC(fit), stats::BIC(reference), tolerance = 1e-10)
      fits[[family]] <- fit
      references[[family]] <- reference
    }
  }
  compare <- function(generic, x) {
    generic(x$exponential, x$weibull, x$lognormal, x$loglogistic)
  }
  expect_equal(compare(stats::AIC, fits), compare(stats::AIC, references), tolerance = 1e-10)
  expect_equal(compare(stats::BIC, fits), compare(stats::BIC, references), tolerance = 1e-10)

  for (family in families[-1L]) {
    fixed <- survic_parametric(formula, data, family, control = list(fixed_sigma = .8))
    reference <- survival::survreg(formula, data, dist = family, scale = .8)
    expect_equal(attr(stats::logLik(fixed), "df"), length(stats::coef(reference)))
    expect_equal(as.numeric(stats::logLik(fixed)), as.numeric(stats::logLik(reference)),
                 tolerance = 1e-10)
    expect_equal(stats::AIC(fixed), stats::AIC(reference), tolerance = 1e-10)
    expect_equal(stats::BIC(fixed), stats::BIC(reference), tolerance = 1e-10)
  }

  s <- summary(fits$weibull, interval = "wald")
  expect_identical(s$n, stats::nobs(fits$weibull))
  expect_identical(s$loglik, as.numeric(stats::logLik(fits$weibull)))
  expect_identical(s$aic, stats::AIC(fits$weibull))
  expect_identical(s$bic, stats::BIC(fits$weibull))
  expect_output(print(s), "AIC:.*BIC:")
})

test_that("observation counts describe accepted rows and PH criteria are unavailable", {
  skip_if_not_installed("survival")
  data <- data.frame(left = rep(c(NA, 1, NA, 1), c(8, 12, 14, 6)),
                     right = rep(c(1, Inf, 1, Inf), c(8, 12, 14, 6)),
                     group = rep(0:1, each = 20), weight = 0)
  formula <- survival::Surv(left, right, type = "interval2") ~ group
  # Exclude two rows before fitting. Unused columns have no effect.
  used <- data[-c(1, 21), ]
  ph <- survic_ph(formula, used, time_origin = 0)
  baseline <- survic_ph(update(formula, . ~ 1), used, time_origin = 0)
  parametric <- survic_parametric(formula, used, dist = "exponential")
  for (fit in list(ph, baseline, parametric)) {
    expect_identical(stats::nobs(fit), nrow(used))
    expect_identical(attr(stats::logLik(fit), "nobs"), nrow(used))
  }
  for (fit in list(ph, baseline)) {
    likelihood <- stats::logLik(fit)
    expect_true(fit$converged)
    expect_s3_class(likelihood, "logLik")
    expect_identical(as.numeric(likelihood), fit$loglik)
    expect_equal(as.numeric(likelihood), sum(fit$log_probability), tolerance = 1e-12)
    expect_identical(attr(likelihood, "df"), NA_integer_)
    expect_true(is.na(stats::AIC(fit)))
    expect_true(is.na(stats::BIC(fit)))
  }
  for (generic in list(stats::AIC, stats::BIC)) {
    mixed <- generic(parametric, ph, baseline)
    expect_identical(mixed[1L, 2L], generic(parametric))
    expect_true(all(is.na(mixed[-1L, 2L])))
    expect_true(all(is.na(generic(ph, parametric)[1L, ])))
  }
  for (fit in list(survic_ph, survic_parametric)) {
    expect_error(fit(formula, transform(used, group = NA_real_)), "missing values")
    expect_error(fit(formula, used, weights = used$weight), "unused argument")
  }
})

test_that("a nonregular fit exposes its status without a usable maximized likelihood", {
  skip_if_not_installed("survival")
  separated <- data.frame(left = rep(c(NA, 1), each = 12),
                          right = rep(c(1, Inf), each = 12), group = rep(0:1, each = 12))
  formula <- survival::Surv(left, right, type = "interval2") ~ group
  failures <- list(survic_parametric(formula, separated, dist = "exponential"),
                   survic_ph(formula, separated, time_origin = 0))
  data <- regression_accessors_data()
  short <- survic_parametric(
    survival::Surv(left, right, type = "interval2") ~ x + group, data,
    dist = "exponential", control = list(maxit = 1L, tol = 1e-30)
  )
  expect_identical(short$status, "score_not_converged")
  expect_true(is.finite(short$loglik))
  for (fit in c(failures, list(short))) {
    likelihood <- stats::logLik(fit)
    expect_s3_class(likelihood, "logLik")
    expect_identical(attr(likelihood, "status"), fit$status)
    expect_identical(as.numeric(likelihood), NA_real_)
    expect_gt(stats::nobs(fit), 0)
    expect_true(is.na(stats::AIC(fit)))
    expect_true(is.na(stats::BIC(fit)))
  }
  s <- summary(short, interval = "wald")
  expect_identical(s$loglik, short$loglik)
  expect_true(is.na(s$aic) && is.na(s$bic))
})

test_that("explicit frequency replication counts each independent observation", {
  skip_if_not_installed("survival")
  data <- regression_accessors_data()
  frequency <- rep(c(0L, 1L, 2L, 3L), length.out = nrow(data))
  formula <- survival::Surv(left, right, type = "interval2") ~ x + group
  fit <- survic_parametric(formula, data[rep(seq_len(nrow(data)), frequency), ],
                           dist = "exponential")
  reference <- survival::survreg(formula, data, dist = "exponential", weights = frequency + 0L,
                                 subset = frequency > 0L)
  expect_equal(as.numeric(stats::logLik(fit)), as.numeric(stats::logLik(reference)),
               tolerance = 1e-10)
  expect_identical(stats::nobs(fit), sum(frequency))
  expect_equal(stats::AIC(fit), stats::AIC(reference), tolerance = 1e-10)
  expect_equal(stats::BIC(fit), -2 * as.numeric(stats::logLik(reference)) +
                 log(sum(frequency)) * attr(stats::logLik(reference), "df"), tolerance = 1e-10)
})

test_that("regression prints distinguish a positive underflowed tail from a missing result", {
  skip_if_not_installed("survival")
  utils::data("bcSynthetic", package = "SurvIC", envir = environment())
  data <- transform(bcSynthetic, log_nodes = log2(1 + nodes))
  fit <- survic_parametric(survival::Surv(left, right, type = "interval2") ~ log_nodes + hormone,
                           data, time_origin = 0)
  s <- summary(fit, interval = "wald")
  expect_identical(s$coefficients["(Intercept)", "p.value_lr"], 0)
  expect_identical(s$coefficients["(Intercept)", "lr_status"], "ok")
  before <- s
  expect_false(any(grepl("exp(", capture.output(print(s)), fixed = TRUE)))
  printed <- capture.output(print(s, details = TRUE))
  expect_true(any(grepl("exp\\(-862[.]14[0-9]*\\)", printed)))
  expect_true(any(grepl("positive and underflow", printed, fixed = TRUE)))
  expect_identical(s, before)

  current <- data.frame(left = rep(c(NA, 1, NA, 1), c(8, 12, 14, 6)),
                        right = rep(c(1, Inf, 1, Inf), c(8, 12, 14, 6)),
                        group = rep(0:1, each = 20))
  ph <- survic_ph(survival::Surv(left, right, type = "interval2") ~ group, current, 0)
  ph_summary <- summary(ph)
  ph_summary$table <- ph_summary$table[c(1L, 1L), ]
  ph_summary$table$statistic <- c(1716, NA_real_)
  ph_summary$table$p.value <- c(0, NA_real_)
  ph_summary$table$test_status <- c("ok", "profile_unavailable")
  before <- ph_summary
  printed <- capture.output(print(ph_summary))
  expect_true(any(grepl("exp(-", printed, fixed = TRUE)))
  expect_true(any(grepl("NA", printed, fixed = TRUE)))
  expect_true(any(grepl("Unavailable results: profile_unavailable", printed, fixed = TRUE)))
  expect_identical(ph_summary, before)
})
