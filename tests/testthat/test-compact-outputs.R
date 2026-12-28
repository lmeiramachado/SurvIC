test_that("conditional and marginal summaries omit structural columns only on display", {
  x <- turnbull(2, 4)
  for (result in list(stats::quantile(x, .5, type = "bounds"), rmst(x, 3, type = "bounds"))) {
    point <- intersect(c("quantile", "rmst"), names(result))
    expect_length(point, 1)
    expect_false(grepl(point, capture.output(print(result))[2L], fixed = TRUE))
    expect_true(any(grepl(point, capture.output(print(result, details = TRUE)), fixed = TRUE)))
    expect_true(all(is.na(result[[point]])))
  }
  local <- turnbull_cond(1:3, 1:3, x = 1:3, at = c(1, 2), bandwidth = 2)
  overview <- capture.output(print(local))
  expect_false(any(grepl("at_index", overview)))
  expect_true(any(grepl("n_eff", overview)))
  expect_true(any(grepl("at_index", capture.output(print(local, details = TRUE)))))
})

test_that("confidence matrices keep dimensions, diagnostics and full-precision values", {
  raw <- matrix(c(pi, NA, 4, NA), 2L, dimnames = list(c("x","y"), c("lower","upper")))
  out <- .survic_confint(structure(raw, status = matrix(c("ok","weak_information"), 2, 2),
    method = "profile_lr_chisq", level = .95, scale = "aft"))
  expect_true(is.matrix(out))
  expect_identical(as.numeric(out), as.numeric(raw))
  expect_output(print(out), "95% confidence intervals.*profile likelihood ratio")
  expect_output(print(out), "Some limits are unavailable: weak information")
  expect_output(print(out, details = TRUE), "weak_information")
  expect_identical(out[1,1], pi)
})

test_that("PH bounds print the limits and preserve real prediction failures", {
  tab <- .survic_prediction(structure(data.frame(profile_index = 1:2, time = 3,
    survival = NA_real_, lower = c(.2, NA), upper = c(.7, NA), identified = NA,
    time_index = 1L, status = "weak_identification", identification_status = "weak_identification",
    value_status = c("conditional_bounds", "numerical_unresolved")),
    fit_status = "weak_identification", type = "bounds"))
  concise <- capture.output(print(tab))
  expect_false(any(grepl("survival|value_status", concise)))
  expect_true(any(grepl("weak identification", concise)))
  expect_true(any(grepl("numerical unresolved", concise)))
  expect_output(print(tab, details = TRUE), "survival")
  expect_true(all(is.na(tab$survival)))
})

test_that("compact imputation retains every row and diagnoses unavailable times", {
  d <- data.frame(L = c(1,NA,3), R = c(2,NA,Inf), id = letters[1:3],
                  row.names = c("c","b","a"))
  fit <- survic_impute(survival::Surv(L,R,type="interval2") ~ 1, d)
  short <- as.data.frame(fit)
  full <- as.data.frame(fit, diagnostics = TRUE)
  expect_identical(short[names(d)], d)
  expect_identical(full[names(short)], short)
  expect_identical(short$impute_status, c(1L, NA_integer_, 0L))
  expect_identical(short$impute_imputed, c(TRUE,FALSE,FALSE))
  expect_identical(short$impute_diagnosis[2L], "missing_response")
  expect_false("impute_method" %in% names(short))
  expect_true("impute_method" %in% names(full))
  expect_error(as.data.frame(fit, diagnostics = NA), "diagnostics")
  expect_output(print(summary(fit)), "Unavailable imputations: 1")
  expect_output(print(summary(fit)), "missing response")
  expect_output(print(summary(fit), details = TRUE), "Finite original interval widths")
})

test_that("regression views preserve tests and errors outside the compact printout", {
  d <- data.frame(L = rep(rep(c(NA_real_, 1, 2, 4), 2), c(8,10,7,5,5,8,8,9)),
                  R = rep(rep(c(1,2,4,Inf), 2), c(8,10,7,5,5,8,8,9)),
                  group = factor(rep(LETTERS[1:2], each = 30)))
  f <- survival::Surv(L, R, type = "interval2") ~ group
  aft <- summary(survic_parametric(f, d, "exponential"), interval = "wald")
  intercept <- aft$coefficients["(Intercept)", ]
  expect_true(is.finite(intercept$estimate))
  expect_true(is.finite(intercept$upper))
  expect_true(is.finite(intercept$lr))
  # A distinctive printed value also checks that the stored test is untouched.
  aft$coefficients["(Intercept)", "lr"] <- 123.987654
  expect_false(any(grepl("123.98765", capture.output(print(aft)), fixed = TRUE)))
  expect_output(print(aft, details = TRUE), "123[.]98765")
  expect_identical(aft$coefficients["(Intercept)", "lr"], 123.987654)
  ph <- summary(survic_ph(f, d))
  expect_true("se" %in% names(ph$table))
  expect_false(any(grepl("s.e.", capture.output(print(ph)), fixed = TRUE)))
  expect_output(print(ph, details = TRUE), "s[.]e[.]")
})
