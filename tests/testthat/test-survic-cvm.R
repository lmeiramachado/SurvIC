.cvm_test_fit <- function(left, right, group, ...) {
  data <- data.frame(left, right, group = factor(group))
  SurvIC::survic_test(survival::Surv(left, right, type = "interval2") ~ group,
                      data, method = "omnibus", ...)
}

.cvm_test_overlap <- list(left = c(1, 2, 3, 0, 1), right = c(1, 2, 3, 2, 3))

testthat::test_that("regional CvM reduces to the empirical multi-group statistic", {
  testthat::skip_if_not_installed("survival")
  counts <- rbind(c(10, 30, 6, 18), c(22, 2, 26, 14))
  left <- rep(0:3, colSums(counts))
  group <- unlist(lapply(seq_len(ncol(counts)), function(j) rep(1:2, counts[, j])))
  fit <- .cvm_test_fit(left, left + 1, group, n_perm = 11L, seed = 12L)
  testthat::expect_equal(fit$statistic, 13 / 16, tolerance = 1e-14)
  testthat::expect_s3_class(fit, "survic_test")
  testthat::expect_s3_class(summary(fit), "summary_survic_test")
  testthat::expect_true(all(is.na(fit$groups$score_sum)))
  testthat::expect_identical(fit$scores$regions, 1:4)
  testthat::expect_identical(fit$scores$probabilities, rep(list(1), 4))
  testthat::expect_match(paste(capture.output(print(fit)), collapse = "\n"),
                        "Monte Carlo approximation")
})

testthat::test_that("rational calibration includes ties and preserves small masses", {
  testthat::skip_if_not_installed("survival")
  for (k in c(5, 250)) {
    counts <- c(k, if (k == 5) 1 else k + 1, if (k == 5) 1 else k + 1, k)
    left <- rep(c(1, 0, 1, 3), counts)
    right <- rep(c(1, 2, 3, 3), counts)
    group <- if (k == 5) 1L + !(seq_along(left) %in% c(1:5, 7L)) else 1L + (seq_along(left) > 1L)
    fit <- .cvm_test_fit(left, right, group, calibration = "exact")
    cert <- fit$certification
    testthat::expect_identical(cert$method, "rational")
    testthat::expect_identical(cert$status, "certified")
    testthat::expect_equal(cert$fraction, if (k == 5) c(74, 924) else c(250, 1002))
    testthat::expect_equal(cert$mass$num[2L] / cert$mass$den, if (k == 5) 0 else 1 / 501)
    testthat::expect_equal(cert$n_more_extreme + cert$n_equal, fit$exceedances)
    if (k == 5) testthat::expect_equal(c(cert$n_more_extreme, cert$n_equal), c(2, 72))
  }
})

testthat::test_that("irrational optima can give either point certificates or inclusive bounds", {
  testthat::skip_if_not_installed("survival")
  left <- .cvm_test_overlap$left
  right <- .cvm_test_overlap$right
  for (g in 2:3) {
    group <- if (g == 2) c(1, 2, 1, 2, 1) else c(1, 2, 3, 1, 2)
    fit <- .cvm_test_fit(left, right, group, calibration = "exact")
    cert <- fit$certification
    testthat::expect_identical(cert$method, "verified_enclosure")
    testthat::expect_equal(cert$fraction, if (g == 2) c(6, 10) else c(2, 30))
    if (g == 2) testthat::expect_gt(cert$diagnostics$algebraic_tables, 0)
    testthat::expect_equal(cert$n_unresolved, 0)
  }
  cases <- list(
    list(left = c(left, 11, 10, 11, 13, 21, 22), right = c(right, 11, 12, 13, 13, 21, 22),
         group = c(1, 2, 3, 1, 3, 2, rep(3, 5)), counts = c(124, 126), total = 1980),
    list(left = c(left, 21:29), right = c(right, 21:29),
         group = 1L + !(1:14 %in% c(1L, 8L)), counts = c(44, 45), total = 91)
  )
  for (case in cases) {
    fit <- .cvm_test_fit(case$left, case$right, case$group, calibration = "exact")
    cert <- fit$certification
    testthat::expect_identical(cert$status, "certified_bounds")
    testthat::expect_identical(fit$p.value, NA_real_)
    testthat::expect_equal(cert$tail_counts, case$counts)
    testthat::expect_lte(cert$p.lower, case$counts[1L] / case$total)
    testthat::expect_gte(cert$p.upper, case$counts[2L] / case$total)
    testthat::expect_equal(cert$n_more_extreme + cert$n_equal + cert$n_less_extreme +
                            cert$n_unresolved, case$total)
    output <- paste(capture.output(print(summary(fit))), collapse = "\n")
    testthat::expect_match(output, "Certified p-value bounds")
    testthat::expect_false(grepl("Score sum|Monte Carlo interval", output))
  }
})

testthat::test_that("CvM agrees with direct conditional probability and permutation calculations", {
  testthat::skip_if_not_installed("survival")
  left <- c(1, 2, 3, 0, 1, 4)
  right <- c(1, 2, 3, 2, 3, Inf)
  group <- c(1, 1, 2, 1, 2, 2)
  set.seed(199)
  saved <- .Random.seed
  fit <- .cvm_test_fit(left, right, group, seed = 20L, n_perm = 121L)
  testthat::expect_identical(.Random.seed, saved)
  mass <- fit$fit$mass
  expected <- rbind(c(1, 0, 0, 0), c(0, 1, 0, 0), c(0, 0, 1, 0),
                    c(1, 1, 0, 0), c(0, 1, 1, 0), c(0, 0, 0, 1))
  weighted <- sweep(expected, 2, mass, "*")
  posterior <- weighted / rowSums(weighted)
  for (i in seq_along(left)) {
    scores <- fit$scores
    pattern <- scores$pattern[i]
    regions <- scores$regions[scores$spans[[pattern]]]
    testthat::expect_identical(posterior[i, regions], scores$probabilities[[pattern]])
  }
  cumulative <- t(apply(posterior, 1L, cumsum))[, -length(mass), drop = FALSE]
  direct <- function(g) {
    sum(vapply(unique(g), function(id) {
      sum(g == id) * sum(head(mass, -1L) * (colMeans(cumulative[g == id, ]) -
                                             colMeans(cumulative))^2)
    }, numeric(1)))
  }
  testthat::expect_equal(fit$statistic, direct(group))
  set.seed(20)
  expected_tail <- sum(replicate(121, direct(sample(group)) >= direct(group) - 1e-14))
  testthat::expect_equal(fit$exceedances, expected_tail)
  testthat::expect_equal(fit$p.value, (expected_tail + 1) / 122)
  testthat::expect_identical(fit$certification$status, "not_certified")
  if (requireNamespace("Matrix", quietly = TRUE)) {
    perm <- c(4, 1, 6, 2, 3, 5)
    dense <- .cvm_test_fit(left, right, group, calibration = "exact", representation = "dense")
    sparse <- .cvm_test_fit(left[perm], right[perm], 3 - group[perm],
                            calibration = "exact", representation = "sparse")
    testthat::expect_equal(sparse$statistic, dense$statistic)
    testthat::expect_identical(sparse$certification$fraction, dense$certification$fraction)
    testthat::expect_equal(sparse$certification$tail_counts, dense$certification$tail_counts)
  }
})

testthat::test_that("uncertifiable tests do not return approximate exact p-values", {
  testthat::skip_if_not_installed("survival")
  left <- c(.cvm_test_overlap$left, 21:37)
  right <- c(.cvm_test_overlap$right, 21:37)
  fit <- .cvm_test_fit(left, right, 1L + (seq_along(left) > 1L), calibration = "exact")
  testthat::expect_identical(fit$status, "certification_unavailable")
  testthat::expect_identical(fit$certification$reason, "bounds_dimension_budget")
  testthat::expect_identical(fit$p.value, NA_real_)
  testthat::expect_true(is.finite(fit$statistic))
  testthat::expect_output(print(fit), "Certification unavailable")
  fit <- .cvm_test_fit(1:30, 1:30, rep(1:2, each = 15), calibration = "exact")
  testthat::expect_identical(fit$certification$reason, "enumeration_budget")
  testthat::expect_identical(fit$p.value, NA_real_)
  flat <- .cvm_test_fit(rep(1, 4), rep(Inf, 4), c(1, 1, 2, 2))
  testthat::expect_identical(flat$status, "no_contrast")
  testthat::expect_equal(c(flat$statistic, flat$p.value), c(0, 1))
  partial <- .cvm_test_fit(.cvm_test_overlap$left, .cvm_test_overlap$right,
                          c(1, 2, 1, 2, 1), maxit = 1L)
  testthat::expect_identical(partial$status, "fit_not_converged")
  testthat::expect_identical(partial$p.value, NA_real_)
})
