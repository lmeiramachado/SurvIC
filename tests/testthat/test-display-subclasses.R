test_that("PH prediction prints ordinary data-frame selections", {
  d <- data.frame(profile_index = 1:3, time_index = 1L, time = 2,
    survival = NA_real_, lower = c(.2, .4, NA), upper = c(.3, .7, NA),
    identified = FALSE, status = "converged", identification_status = "finite_stationary",
    value_status = c("conditional_bounds", "conditional_bounds", "numerical_unresolved"))
  out <- .survic_prediction(structure(d, type = "bounds", fit_status = "converged"))
  expect_identical(as.data.frame(out)[names(d)], d)
  expect_identical(head(out, 1)$lower, .2)
  expect_identical(out[2, "lower"], .4)
  expect_identical(out$lower, d$lower)
  for (part in list(out[1:2, ], out[, c("time", "value_status")],
                    out[, "lower", drop = FALSE], out[, FALSE], head(out, 0))) {
    expect_no_error(capture.output(print(part)))
    expect_no_error(capture.output(print(part, details = TRUE)))
  }
  expect_output(print(transform(out, adjusted = upper - lower)), "adjusted")
  expect_output(print(out[3, ]), "numerical unresolved")
})

test_that("confidence matrices keep matrix behavior without stale diagnostics", {
  x <- matrix(c(-1, NA, 1, 2), 2L, dimnames = list(c("x","y"),c("lower","upper")))
  ci <- .survic_confint(structure(x, status = matrix("ok",2,2), level = 0.95,
    method = "profile_lr_chisq", scale = "coefficient"))
  expect_identical(head(ci, 1L), head(x, 1L))
  expect_identical(ci[, 1, drop = FALSE], x[, 1, drop = FALSE])
  expect_identical(ci[1, 1], x[1, 1])
  expect_identical(as.data.frame(ci), as.data.frame(x))
  expect_identical(exp(ci), exp(x))
  expect_identical(round(ci, 2), round(x, 2))
  expect_identical(ci + 2, x + 2)
  expect_identical(2 - ci, 2 - x)
  expect_identical(ci + ci, x + x)
  expect_identical(-ci, -x)
  expect_identical(t(ci), t(x))
  expect_no_error(capture.output(print(exp(ci))))
  expect_identical(attr(ci, "scale"), "coefficient")
})

test_that("selection for a post-imputation Surv response handles missing rows", {
  d <- data.frame(impute_time = c(2, 4, NA, NA), impute_status = c(1L, 0L, 1L, NA_integer_))
  unavailable <- with(d, impute_status %in% 1L & is.na(impute_time))
  usable <- with(d, !is.na(impute_status) & is.finite(impute_time))
  expect_identical(which(unavailable), 3L)
  expect_identical(which(usable), 1:2)
  expect_identical(nrow(d[usable, ]), 2L)
})
