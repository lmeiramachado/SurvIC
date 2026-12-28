# Independent finite enumeration from analytic scores on an integer scale.
wmw_count <- function(scores, labels) {
  group <- as.integer(factor(labels))
  sizes <- tabulate(group)
  k <- length(sizes)
  key <- function(z) {
    totals <- vapply(seq_len(k), function(j) sum(scores[z == j]), numeric(1L))
    sum(prod(sizes) / sizes * totals^2)
  }
  grid <- as.matrix(expand.grid(rep(list(seq_len(k)), length(group))))
  keep <- apply(grid, 1L, function(z) identical(tabulate(z, k), sizes))
  tail <- apply(grid[keep, , drop = FALSE], 1L, key) - key(group)
  as.double(c(sum(tail > 0), sum(tail == 0), length(tail)))
}

testthat::test_that("the standalone Wilcoxon evaluator preserves tiny tails and diagnoses invalid incidences", {
  A <- diag(2)
  x <- list(A = A, rows = c(4L, 7L))
  tiny <- .Machine$double.xmin
  scored <- .survic_wilcoxon_scores(x, c(1, tiny))
  testthat::expect_identical(scored$scores, c(tiny, -1))
  testthat::expect_null(scored$issue)
  scored <- .survic_wilcoxon_scores(x, c(1, 0))
  testthat::expect_identical(scored$reason, "nonpositive_observation_probability")
  testthat::expect_identical(scored$bad_rows, 7L)
  testthat::expect_identical(.survic_wilcoxon_scores(x, c(2, 0))$reason, "invalid_regional_masses")

  x$A <- rbind(c(1, 0, 1), c(0, 0, 0))
  scored <- .survic_wilcoxon_scores(x, c(0.5, 0, 0.5))
  testthat::expect_identical(scored$reason, "invalid_wilcoxon_incidence")
  testthat::expect_identical(scored$bad_rows, x$rows)
  x$A <- rbind(c(0, 1, 0), c(0, 1, 1))
  scored <- .survic_wilcoxon_scores(x, c(0.5, 0.5, tiny))
  testthat::expect_identical(scored$reason, "unresolved_wilcoxon_variance")

  testthat::skip_if_not_installed("Matrix")
  dense <- list(A = rbind(c(1, 0, 0), c(0, 0, 1)), rows = x$rows)
  sparse <- list(A = Matrix::sparseMatrix(i = 1:2, j = c(1, 3), x = 1,
                                         dims = c(2L, 3L)), rows = x$rows)
  testthat::expect_identical(.survic_wilcoxon_scores(dense, c(0.5, 0, 0.5)),
                             .survic_wilcoxon_scores(sparse, c(0.5, 0, 0.5)))
})

testthat::test_that("exact observations reproduce Wilcoxon and tie-corrected Kruskal-Wallis", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 1, 2, 3), R = c(1, 1, 2, 3),
                  group = c("A", "A", "B", "B"))
  fit <- wmw_test(d)
  midranks <- rank(d$L)
  testthat::expect_s3_class(fit, "survic_test")
  testthat::expect_identical(fit$scores, (nrow(d) + 1 - 2 * midranks) / nrow(d))
  testthat::expect_equal(fit$groups$score_sum, c(1, -1), tolerance = 1e-14)
  testthat::expect_equal(fit$statistic, 8/3, tolerance = 1e-14)
  testthat::expect_identical(fit$p.value, 2/6)
  testthat::expect_identical(fit$certification$status, "certified")
  testthat::expect_identical(wmw_count(c(2, 2, -1, -3), d$group), c(0, 2, 6))
  testthat::expect_output(print(fit), "Generalized Wilcoxon-Mann-Whitney")
  testthat::expect_output(print(summary(fit)), "certified exact")

  d$group <- c("A", "A", "B", "C")
  testthat::expect_equal(wmw_test(d)$statistic, unname(stats::kruskal.test(L ~ group, d)$statistic),
                         tolerance = 1e-14)
})

testthat::test_that("all censoring types, row order and sparse storage preserve certified results", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(-Inf, -Inf, 1, 2), R = c(1, 1, 2, Inf),
                  group = c("A", "A", "B", "C"))
  fit <- wmw_test(d, representation = "dense")
  testthat::expect_identical(fit$scores, c(0.5, 0.5, -0.25, -0.75))
  testthat::expect_equal(fit$statistic, 3, tolerance = 1e-14)
  testthat::expect_identical(fit$p.value, 2/12)
  testthat::expect_identical(wmw_count(c(2, 2, -1, -3), d$group), c(0, 2, 12))

  # Include only right-censored observations in a separate no-contrast fit.
  flat <- wmw_test(transform(d, L = 1:4, R = Inf), calibration = "permutation", seed = 25L)
  testthat::expect_identical(flat$status, "no_contrast")
  testthat::expect_identical(flat$p.value, 1)
  testthat::expect_identical(flat$permutations, 0)
  testthat::skip_if_not_installed("Matrix")
  order <- c(3, 1, 4, 2)
  permuted <- wmw_test(d[order, ], representation = "sparse")
  testthat::expect_identical(permuted$scores, fit$scores[order])
  testthat::expect_identical(permuted$groups, fit$groups)
  testthat::expect_identical(permuted$p.value, fit$p.value)
  testthat::expect_identical(permuted$certification$n_equal, fit$certification$n_equal)
})

testthat::test_that("integer Wilcoxon scores preserve exact ties at zero and positive masses", {
  testthat::skip_if_not_installed("survival")
  boundary <- function(k, r, group) {
    data.frame(L = c(rep(1, k), rep(0, r), rep(1, r), rep(3, k)),
               R = c(rep(1, k), rep(2, r), rep(3, r), rep(3, k)), group = group)
  }
  d <- boundary(5L, 1L, ifelse(1:12 %in% c(1:5, 7L), "A", "B"))
  fit <- wmw_test(d)
  testthat::expect_gt(fit$fit$mass[2L], 0)
  testthat::expect_identical(fit$certification$mass, list(num = c(1, 0, 1), den = 2))
  testthat::expect_identical(fit$certification$n_more_extreme, 2)
  testthat::expect_identical(fit$certification$n_equal, 72)
  testthat::expect_identical(fit$permutations, 924)
  testthat::expect_identical(fit$p.value, 74/924)
  testthat::expect_identical(wmw_count(rep(c(1, -1), each = 6), d$group), c(2, 72, 924))

  # Equal active and inactive KKT gradients do not preclude a verified zero.
  weak <- wmw_test(boundary(1L, 1L, c("A", "B", "A", "B")), maxit = 1L)
  testthat::expect_identical(weak$certification$status, "certified")
  testthat::expect_identical(weak$certification$mass, list(num = c(1, 0, 1), den = 2))

  small <- wmw_test(boundary(25L, 26L, c("A", rep("B", 101L))))
  testthat::expect_identical(small$certification$mass, list(num = c(25, 1, 25), den = 51))
  testthat::expect_identical(small$certification$n_more_extreme, 0)
  testthat::expect_identical(small$certification$n_equal, 50)
  testthat::expect_identical(small$p.value, 50/102)
})

testthat::test_that("nonrational fits, Monte Carlo and enumeration budgets carry distinct diagnostics", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 2, 3, 0, 1), R = c(1, 2, 3, 2, 3),
                  group = c("A", "B", "A", "B", "A"))
  fit <- wmw_test(d)
  b <- (5 - sqrt(5)) / 10
  testthat::expect_equal(fit$scores, c(1-b, 0, b-1, b, -b), tolerance = 1e-7)
  # (1-b) > 2*b gives the same pairwise tail order as scores (3,0,-3,1,-1).
  testthat::expect_gt(1-b, 2*b)
  testthat::expect_identical(wmw_count(c(3, 0, -3, 1, -1), d$group), c(6, 2, 10))
  testthat::expect_identical(fit$p.value, 0.8)
  testthat::expect_identical(fit$certification$tail_status, "approximate")
  testthat::expect_identical(fit$certification$bounds_reason, "wilcoxon_bounds_unavailable")
  testthat::expect_null(fit$certification$p.lower)
  testthat::expect_output(print(fit), "uncertified approximation")
  mc <- wmw_test(d, n_perm = 199L, seed = 64L, calibration = "permutation")
  repeat_mc <- wmw_test(d, n_perm = 199L, seed = 64L, calibration = "permutation")
  testthat::expect_identical(mc$p.value, repeat_mc$p.value)
  testthat::expect_identical(mc$scores, fit$scores)
  testthat::expect_identical(mc$p.value, (mc$exceedances + 1)/200)
  testthat::expect_identical(mc$certification$reason, "monte_carlo")
  testthat::expect_output(print(summary(mc)), "95% Monte Carlo interval")
  testthat::expect_error(wmw_test(d[rep(1:5, 5), ]), "Exact enumeration exceeds")
})

testthat::test_that("an exact integer comparison above budget retains only an uncertified approximation", {
  testthat::skip_if_not_installed("survival")
  testthat::local_mocked_bindings(.sun_integer_statistic = function(...) .sun_exact_limit(),
                                  .package = "SurvIC")
  d <- data.frame(L = 1:4, R = 1:4, group = c("A", "A", "B", "B"))
  fit <- wmw_test(d)
  testthat::expect_identical(fit$certification$reason, "permutation_integer_budget")
  testthat::expect_identical(fit$certification$status, "numerical_failure")
  testthat::expect_identical(fit$certification$tail_status, "approximate")
  testthat::expect_identical(fit$certification$n_equal, NA_real_)
  testthat::expect_identical(fit$p.value, 2/6)
})
