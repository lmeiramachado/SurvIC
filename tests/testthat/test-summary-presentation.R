testthat::test_that("region filtering uses the same decimal rounding as printing", {
  fit <- turnbull(1:5, 1:5)
  tiny <- .Machine$double.xmin * .Machine$double.eps
  # Decimal ties at three places, plus a positive subnormal and an exact zero.
  fit$mass <- c(0.0005, 0.0015, tiny, 0, 0.998)
  original <- serialize(fit, NULL)
  ordinary <- summary(fit)
  out <- capture.output(summary(fit))
  testthat::expect_true(any(grepl("0[.]0005$", out)))
  testthat::expect_true(any(grepl("1 rounded to zero; 1 exactly zero", out, fixed = TRUE)))
  styled <- summary(fit, digits = 3)
  testthat::expect_identical(styled$regions, ordinary$regions)
  testthat::expect_identical(styled$diagnostics, ordinary$diagnostics)
  out <- capture.output(print(styled))
  shown <- round(fit$mass, 3) != 0
  rows <- grep("^ *[0-9]+ +\\[", out, value = TRUE)
  testthat::expect_identical(as.integer(sub("^ *([0-9]+).*", "\\1", rows)), which(shown))
  testthat::expect_identical(sub(".* +", "", rows), .survic_number(round(fit$mass[shown], 3), 3))
  all <- capture.output(summary(fit, show_all = TRUE))
  testthat::expect_equal(sum(grepl(" +0$", all)), 1)
  testthat::expect_true(any(grepl("rounded to zero +4[.]94066e-324$", all)))
  testthat::expect_true(any(grepl("exactly zero +0$", all)))
  testthat::expect_false(any(grepl("omitted", all, fixed = TRUE)))
  testthat::expect_true(any(grepl("0[.]0005$", capture.output(print(styled, digits = 5)))))
  testthat::expect_true(any(grepl("KKT residual", capture.output(summary(fit, details = TRUE)))))
  testthat::expect_true(any(grepl("No regions", capture.output(summary(turnbull(1:3, 1:3), digits = 0)))))
  testthat::expect_identical(ordinary$regions$mass, fit$mass)
  testthat::expect_identical(sum(ordinary$regions$mass), sum(fit$mass))
  testthat::expect_identical(serialize(fit, NULL), original)
  for (bad in list(NA, 1, c(TRUE, FALSE), matrix(TRUE))) {
    testthat::expect_error(summary(fit, show_all = bad), "show_all")
    testthat::expect_error(print(ordinary, details = bad), "details")
  }
})

testthat::test_that("grouped display shares the marginal presentation rules", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:5, R = 1:5, arm = c("Rad", "Rad", "RadChem", "RadChem", "Control"))
  g <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm,
    d, weights = c(1, 1e-8, 1, 3, 0)))
  snapshot <- function(x) {
    environment(x$formula) <- baseenv()
    serialize(x, NULL)
  }
  before <- snapshot(g)
  s <- summary(g)
  out <- capture.output(print(g))
  testthat::expect_true(any(grepl("RadChem", out, fixed = TRUE)))
  testthat::expect_true(any(grepl("Control.*unavailable", out)))
  testthat::expect_false(any(grepl("KKT|EM iterations|probability masses", out)))
  testthat::expect_true(any(grepl("1 rounded to zero; 0 exactly zero", capture.output(print(s)))))
  styled <- summary(g, digits = 6, show_all = TRUE, details = TRUE)
  testthat::expect_identical(styled$summaries, s$summaries)
  testthat::expect_identical(styled$table, s$table)
  out <- capture.output(print(styled))
  testthat::expect_true(any(grepl("1e-08$", out)))
  testthat::expect_equal(sum(grepl("KKT residual", out)), 2)
  testthat::expect_false(any(grepl("omitted", out, fixed = TRUE)))
  testthat::expect_true(any(grepl("omitted", capture.output(print(styled, show_all = FALSE)))))
  testthat::expect_identical(snapshot(g), before)
})

testthat::test_that("marginal printers show each recorded numerical problem once", {
  fit <- suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3),
    maxit = 1, tol = 1e-12))
  for (decrease in c(FALSE, TRUE)) for (nonfinite in c(FALSE, TRUE)) {
    x <- fit
    x$diagnostics$em$loglik_monotonicity_warning <- decrease
    if (nonfinite) {
      x$gradient[1L] <- Inf
      x$kkt_residual <- Inf
      x$diagnostics$em$gradient_finite <- FALSE
    }
    s <- suppressWarnings(summary(x))
    testthat::expect_identical(s$diagnostics, x$diagnostics)
    for (object in list(x, s)) for (details in c(FALSE, TRUE)) {
      before <- serialize(object, NULL)
      testthat::expect_no_warning(out <- capture.output(print(object, details = details)))
      testthat::expect_true(any(grepl("NOT CONVERGED", out, fixed = TRUE)))
      testthat::expect_equal(sum(grepl("log-likelihood decrease was detected", out)), as.integer(decrease))
      testthat::expect_equal(sum(grepl("final gradient is not finite", out)), as.integer(nonfinite))
      testthat::expect_equal(sum(startsWith(out, "Note: ")), as.integer(decrease || nonfinite))
      testthat::expect_identical(serialize(object, NULL), before)
    }
  }
})

testthat::test_that("grouped printers identify affected categories without new warnings", {
  testthat::skip_if_not_installed("survival")
  arms <- c("Rad", "RadChem", "Control", "Neither")
  d <- data.frame(L = rep(c(1, 0, 1, 3), 4), R = rep(c(1, 2, 3, 3), 4),
    arm = factor(rep(arms, each = 4), levels = arms))
  x <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm,
    d, maxit = 1, tol = 1e-12))
  for (i in c(1L, 3L)) x$fits[[i]]$diagnostics$em$loglik_monotonicity_warning <- TRUE
  for (i in c(2L, 3L)) {
    x$fits[[i]]$gradient[1L] <- Inf
    x$fits[[i]]$kkt_residual <- Inf
    x$fits[[i]]$diagnostics$em$gradient_finite <- FALSE
  }
  s <- suppressWarnings(summary(x))
  testthat::expect_identical(lapply(s$summaries, "[[", "diagnostics"),
                            lapply(x$fits, "[[", "diagnostics"))
  expected <- c(
    "Note for group Rad: A log-likelihood decrease was detected.",
    "Note for group RadChem: The final gradient is not finite.",
    "Note for group Control: A log-likelihood decrease was detected. The final gradient is not finite."
  )
  snapshot <- function(x) serialize(x, NULL, refhook = function(z) {
    if (is.environment(z)) "environment" else NULL
  })
  for (object in list(x, s)) for (details in c(FALSE, TRUE)) {
    before <- snapshot(object)
    testthat::expect_no_warning(out <- capture.output(print(object, details = details)))
    testthat::expect_identical(out[startsWith(out, "Note for group ")], expected)
    testthat::expect_equal(sum(grepl("log-likelihood decrease was detected", out)), 2L)
    testthat::expect_equal(sum(grepl("final gradient is not finite", out)), 2L)
    testthat::expect_equal(sum(grepl("NOT CONVERGED", out, fixed = TRUE)), 4L)
    testthat::expect_identical(snapshot(object), before)
  }
})
