testthat::test_that("the public test and its registered S3 methods retain the full result", {
  testthat::skip_if_not_installed("survival")
  testthat::expect_identical(SurvIC::survic_test, getFromNamespace("survic_test", "SurvIC"))
  for (method in list(c("summary", "survic_test"), c("print", "survic_test"),
                      c("print", "summary_survic_test"))) {
    registered <- utils::getS3method(method[1L], method[2L])
    testthat::expect_identical(environment(registered), asNamespace("SurvIC"))
  }
  d <- data.frame(L = c(-Inf, -Inf, 1, 2), R = c(1, 1, 2, Inf),
                  group = c("A", "A", "B", "B"))
  f <- survival::Surv(L, R, type = "interval2") ~ group
  x <- SurvIC::survic_test(f, d, calibration = "exact")
  testthat::expect_s3_class(x, "survic_test")
  testthat::expect_true(is.list(x) && inherits(x, "list"))
  testthat::expect_true(all(c("scores", "regions", "fit", "diagnostics") %in% names(x)))
  before <- serialize(x, NULL)
  s <- summary(x)
  testthat::expect_s3_class(s, "summary_survic_test")
  testthat::expect_identical(s$groups, x$groups)
  testthat::expect_identical(s$statistic, x$statistic)
  testthat::expect_identical(s$p.value, 1/3)
  testthat::expect_identical(s$certification$status, "certified")
  testthat::expect_false(any(c("scores", "regions", "fit", "diagnostics") %in% names(s)))
  p <- utils::capture.output(a <- withVisible(print(x)))
  q <- utils::capture.output(b <- withVisible(print(s)))
  testthat::expect_identical(a, list(value = x, visible = FALSE))
  testthat::expect_identical(b, list(value = s, visible = FALSE))
  testthat::expect_identical(p, q)
  testthat::expect_identical(serialize(x, NULL), before)
  testthat::expect_match(p, "Sun interval-censored log-rank test", all = FALSE, fixed = TRUE)
  testthat::expect_match(p, paste("Formula:", paste(deparse(f), collapse = " ")),
                         all = FALSE, fixed = TRUE)
  testthat::expect_match(p, "Observations: 4   Groups: 2", all = FALSE, fixed = TRUE)
  testthat::expect_match(p, "Statistic: 2", all = FALSE, fixed = TRUE)
  testthat::expect_match(p, "Permutations: 6", all = FALSE, fixed = TRUE)
  testthat::expect_match(p, "Score sum", all = FALSE, fixed = TRUE)
  testthat::expect_match(p, "p-value: 0.33333 (certified exact)", all = FALSE, fixed = TRUE)
  testthat::expect_error(summary(x, extra = stop("unexpected evaluation")), "Unknown summary argument")
  testthat::expect_error(print(x, digits = 0), "digits")
  testthat::expect_error(print(s, extra = TRUE), "Unknown summary argument")
  testthat::expect_error(SurvIC::survic_test(f, d, method = "unknown"), "must be 'logrank'")
})

testthat::test_that("partial certification prints the inclusive limits and preserves the missing p-value", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not(.sun_bound_machine())
  d <- data.frame(L = c(1, 2, 3, 0, 1), R = c(1, 2, 3, 2, 3),
                  group = c("A", "B", "A", "B", "A"))
  x <- SurvIC::survic_test(survival::Surv(L, R, type = "interval2") ~ group,
                           d, calibration = "exact")
  s <- summary(x)
  testthat::expect_identical(s$certification$status, "certified_bounds")
  testthat::expect_identical(x$p.value, NA_real_)
  testthat::expect_identical(s$p.value, NA_real_)
  testthat::expect_identical(s$certification$p.lower, x$certification$p.lower)
  testthat::expect_identical(s$certification$p.upper, x$certification$p.upper)
  text <- utils::capture.output(print(s, digits = 1L))
  testthat::expect_match(text, "p-value: unavailable as a point estimate", all = FALSE, fixed = TRUE)
  testthat::expect_match(text, "Certified p-value bounds: [6/10, 7/10]", all = FALSE, fixed = TRUE)
  testthat::expect_false(any(grepl("Monte Carlo|certified exact|uncertified approximation", text)))
})

testthat::test_that("Monte Carlo and unavailable results have distinct displays", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 0, 1, 3), R = c(1, 2, 3, 3),
                  group = c("A", "B", "A", "B"))
  f <- survival::Surv(L, R, type = "interval2") ~ group
  x <- SurvIC::survic_test(f, d, n_perm = 25L, seed = 25L)
  s <- summary(x)
  text <- utils::capture.output(print(s))
  testthat::expect_identical(s$monte_carlo, x$monte_carlo)
  testthat::expect_match(text, "Calibration: Monte Carlo permutation", all = FALSE, fixed = TRUE)
  testthat::expect_match(text, "Permutations: 25", all = FALSE, fixed = TRUE)
  testthat::expect_match(text, "(Monte Carlo approximation)", all = FALSE, fixed = TRUE)
  testthat::expect_match(text, "95% Monte Carlo interval:", all = FALSE, fixed = TRUE)
  testthat::expect_false(any(grepl("Certified|certified exact", text)))
  missing <- SurvIC::survic_test(f, d, maxit = 1L)
  text <- utils::capture.output(print(missing))
  testthat::expect_identical(summary(missing)$p.value, NA_real_)
  testthat::expect_match(text, "p-value: unavailable", all = FALSE, fixed = TRUE)
  testthat::expect_match(text,
    "Pooled Turnbull fit did not meet the EM stopping criterion (maxit = 1). No p-value is available.",
    all = FALSE, fixed = TRUE)
  testthat::expect_match(text, "Increase `maxit` in `survic_test()`", all = FALSE, fixed = TRUE)
  testthat::expect_false(any(grepl("Score sum|Monte Carlo interval|Monte Carlo approximation", text)))
})

testthat::test_that("uncertified enumeration and no contrast are not presented as Monte Carlo draws", {
  testthat::skip_if_not_installed("survival")
  f <- survival::Surv(L, R, type = "interval2") ~ group
  d <- data.frame(L = 1:25, R = 1:25, group = c("A", rep("B", 24L)))
  x <- SurvIC::survic_test(f, d, calibration = "exact")
  text <- utils::capture.output(print(x))
  testthat::expect_match(text, "(uncertified approximation)", all = FALSE, fixed = TRUE)
  testthat::expect_false(any(grepl("Monte Carlo|certified exact", text)))
  x <- SurvIC::survic_test(f, transform(d, R = Inf))
  text <- utils::capture.output(print(x))
  testthat::expect_match(text, "p-value: 1 (no contrast)", all = FALSE, fixed = TRUE)
  testthat::expect_false(any(grepl("Permutations:|Monte Carlo approximation", text)))
})
