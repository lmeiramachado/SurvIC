testthat::test_that("EM diagnostics distinguish unavailable and certified p-values", {
  d <- data.frame(L = c(1, 0, 1, 3, 5), R = c(1, 2, 3, 3, 5),
                  group = c("A", "B", "A", "B", "C"))
  formula <- survival::Surv(L, R, type = "interval2") ~ group
  limit <- 1L
  for (method in c("logrank", "wilcoxon", "omnibus")) {
    for (calibration in c("permutation", "exact")) {
      global <- survic_test(formula, d[1:4, ], method = method, calibration = calibration,
                            n_perm = 9L, seed = 19L, maxit = limit)
      pairwise <- survic_pairwise(formula, d, method = method, calibration = calibration,
                                 n_perm = 9L, seed = 19L, maxit = limit)
      testthat::expect_false(global$fit$converged)
      testthat::expect_identical(pairwise$table$converged, c(FALSE, TRUE, TRUE))
      testthat::expect_identical(pairwise$table$p.value[1L], global$p.value)
      testthat::expect_identical(pairwise$table$p.adjusted,
        stats::p.adjust(pairwise$table$p.value, "holm", n = 3L))
      testthat::expect_true(all(is.finite(pairwise$table$p.value[-1L])))
      global_text <- capture.output(print(summary(global)))
      pairwise_text <- capture.output(print(summary(pairwise)))
      testthat::expect_match(global_text, "(maxit = 1)", fixed = TRUE, all = FALSE)
      testthat::expect_match(pairwise_text,
        'Pooled Turnbull fit for "A" vs "B" did not meet the EM stopping criterion (maxit = 1).',
        fixed = TRUE, all = FALSE)
      testthat::expect_equal(sum(grepl("did not meet the EM stopping criterion", pairwise_text)), 1L)
      if (calibration == "permutation") {
        testthat::expect_match(global_text, "No p-value is available", fixed = TRUE, all = FALSE)
        testthat::expect_match(pairwise_text, "No p-value is available", fixed = TRUE, all = FALSE)
        testthat::expect_match(pairwise_text, "Increase `maxit` in `survic_pairwise()`",
          fixed = TRUE, all = FALSE)
        testthat::expect_match(pairwise_text, "full family size", fixed = TRUE, all = FALSE)
        testthat::expect_true(all(pairwise$table$certification[-1L] == "monte_carlo"))
      } else {
        testthat::expect_match(global_text, "A p-value remains available", fixed = TRUE, all = FALSE)
        testthat::expect_match(pairwise_text, "A p-value remains available", fixed = TRUE, all = FALSE)
        testthat::expect_false(any(grepl("Increase|No p-value is available", pairwise_text)))
        testthat::expect_true(all(pairwise$table$certification == "certified"))
      }
      testthat::expect_false(any(grepl("uncertified or missing inputs", pairwise_text, fixed = TRUE)))
    }
  }
})

testthat::test_that("Monte Carlo pairs and uncertified enumeration have distinct messages", {
  d <- data.frame(L = 1:27, R = 1:27, group = c("A", rep("B", 24L), "C", "C"))
  formula <- survival::Surv(L, R, type = "interval2") ~ group
  mc <- survic_pairwise(formula, d, n_perm = 9L, seed = 19L)
  text <- capture.output(print(mc))
  testthat::expect_true(all(mc$table$certification == "monte_carlo"))
  testthat::expect_match(text, "Monte Carlo permutation", fixed = TRUE, all = FALSE)
  testthat::expect_false(any(grepl("uncertified|No p-value is available|EM stopping criterion", text)))
  exact <- survic_pairwise(formula, d, calibration = "exact")
  text <- capture.output(print(exact))
  testthat::expect_true(any(exact$table$certification == "uncertified_enumeration"))
  testthat::expect_match(text, "permutation enumeration without a numerical certificate",
    fixed = TRUE, all = FALSE)
  testthat::expect_false(any(grepl("Monte Carlo permutation|No p-value is available", text)))
})

testthat::test_that("printed EM context preserves certified bounds and names unavailable pairs", {
  d <- data.frame(L = c(1, 2, 3, 0, 1, 5), R = c(1, 2, 3, 2, 3, 5),
                  group = c("A", "B", "A", "B", "A", "C"))
  formula <- survival::Surv(L, R, type = "interval2") ~ group
  pairwise <- survic_pairwise(formula, d, calibration = "exact", maxit = 1L)
  testthat::expect_identical(pairwise$table$certification[1L], "certified_bounds")
  text <- capture.output(print(pairwise))
  testthat::expect_match(text,
    'Pooled Turnbull fit for "A" vs "B" did not meet the EM stopping criterion (maxit = 1). Certified p-value bounds remain available.',
    fixed = TRUE, all = FALSE)
  testthat::expect_false(any(grepl("Increase", text)))
  d <- data.frame(L = 1:31, R = 1:31, group = rep(c("A", "B", "C"), c(15L, 15L, 1L)))
  budget <- survic_pairwise(formula, d, calibration = "exact")
  text <- capture.output(print(budget))
  testthat::expect_match(text, 'No p-value is available for "A" vs "B".', fixed = TRUE, all = FALSE)
  testthat::expect_false(any(grepl("EM stopping criterion|Increase", text)))
})
