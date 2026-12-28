.pairwise_formula <- survival::Surv(L, R, type = "interval2") ~ group

testthat::test_that("a single pair reproduces complete results from all three tests", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(-Inf, -Inf, 1, 2), R = c(1, 1, 2, Inf), group = c("A", "A", "B", "B"))
  for (method in c("logrank", "wilcoxon", "omnibus")) {
    for (calibration in c("exact", "permutation")) {
      common <- list(formula = .pairwise_formula, data = d, method = method, calibration = calibration,
                     n_perm = 19L, seed = 25L, time_origin = 0, representation = "dense")
      direct <- do.call(SurvIC::survic_test, common)
      pair <- do.call(SurvIC::survic_pairwise, common)
      actual <- pair$tests[[1L]]
      testthat::expect_identical(actual$method, direct$method)
      for (field in setdiff(names(direct), "call")) {
        testthat::expect_identical(actual[[field]], direct[[field]], info = field)
      }
      testthat::expect_identical(pair$table$p.value, direct$p.value)
      testthat::expect_identical(pair$table$p.adjusted, direct$p.value)
      testthat::expect_identical(pair$table$certification,
                                 if (calibration == "exact") "certified" else "monte_carlo")
    }
  }
})

testthat::test_that("observed pairs refit their own supports and adjust the full family", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 3, 5, 6, 8, 9), R = c(1, 3, 5, 6, 8, Inf),
                  group = factor(c("A", "B", "A", "C", "A", "B"),
                                 levels = c("C", "unused", "A", "B")))
  labels <- c("C", "A", "B")
  for (adjust in c("holm", "bonferroni", "BH", "none")) {
    result <- SurvIC::survic_pairwise(.pairwise_formula, d, p.adjust.method = adjust,
                                     calibration = "exact")
    tab <- result$table
    testthat::expect_identical(result$groups, labels)
    testthat::expect_identical(tab$group1, c("C", "C", "A"))
    testthat::expect_identical(tab$group2, c("A", "B", "B"))
    testthat::expect_identical(tab$n1, c(1L, 1L, 3L))
    testthat::expect_identical(tab$n2, c(3L, 2L, 2L))
    testthat::expect_identical(result$rows, list(c(1L, 3L, 4L, 5L), c(2L, 4L, 6L), c(1:3, 5:6)))

    reference <- vapply(result$rows, function(ix) {
      SurvIC::survic_test(.pairwise_formula, d[ix, ], calibration = "exact")$p.value
    }, numeric(1L))
    testthat::expect_identical(tab$p.value, reference)
    testthat::expect_identical(tab$p.adjusted, stats::p.adjust(reference, method = adjust))
    testthat::expect_true(all(tab$adjustment_basis == "certified_points"))
    if (adjust == "BH") {
      testthat::expect_true(all(is.na(tab$p.adjusted.lower) & is.na(tab$p.adjusted.upper)))
    } else {
      testthat::expect_true(all(tab$p.adjusted.lower <= tab$p.adjusted &
                                tab$p.adjusted <= tab$p.adjusted.upper))
    }
    testthat::expect_true(all(vapply(seq_len(3L), function(i) {
      t <- result$tests[[i]]
      identical(t$regions, turnbull(d$L[result$rows[[i]]], d$R[result$rows[[i]]])$regions)
    }, logical(1L))))
  }
})

testthat::test_that("Holm encloses adjusted tails even when ranks change or inputs are missing", {
  testthat::skip_if_not(.sun_bound_machine())
  lo <- c(1 / 8, 1 / 4, NA, 1 / 2)
  hi <- c(3 / 8, 1 / 4, NA, 3 / 4)
  known <- !is.na(lo)
  family <- length(lo)
  holm <- .survic_pairwise_bounds(lo, hi, "holm")
  bonf <- .survic_pairwise_bounds(lo, hi, "bonferroni")
  points <- expand.grid(Map(c, replace(lo, !known, 0), replace(hi, !known, 1)))
  subsets <- do.call(c, lapply(seq_len(family), function(k) {
    utils::combn(seq_len(family), k, simplify = FALSE)
  }))
  # Independent expression for Holm, evaluated on every vertex of the
  # dyadic box, including tied values and changed orders.
  for (j in which(known)) {
    contains <- Filter(function(s) j %in% s, subsets)
    h <- apply(points, 1L, function(p) {
      min(1, max(vapply(contains, function(s) length(s) * min(p[s]), numeric(1L))))
    })
    testthat::expect_true(all(holm[j, 1L] <= h & h <= holm[j, 2L]))
    testthat::expect_equal(as.numeric(holm[j, ]), range(h))
    testthat::expect_equal(as.numeric(bonf[j, ]), pmin(1, family * c(lo[j], hi[j])))
  }
  testthat::expect_true(all(is.na(holm[!known, ])))
  testthat::expect_true(all(is.na(bonf[!known, ])))
  testthat::expect_identical(.survic_pairwise_bounds(lo, hi, "none"), cbind(lower = lo, upper = hi))
  testthat::expect_true(all(is.na(.survic_pairwise_bounds(lo, hi, "BH"))))
})

testthat::test_that("partial and uncertified results retain their original semantics", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not(.sun_bound_machine())
  d <- data.frame(L = c(1, 2, 3, 0, 1, 4), R = c(1, 2, 3, 2, 3, 4),
                  group = c("A", "B", "A", "B", "A", "C"))
  holm <- SurvIC::survic_pairwise(.pairwise_formula, d, calibration = "exact")
  tab <- holm$table
  testthat::expect_identical(tab$certification[1L], "certified_bounds")
  testthat::expect_identical(holm$tests[[1L]]$certification$status, "certified_bounds")
  testthat::expect_identical(tab$p.value[1L], NA_real_)
  testthat::expect_identical(tab$p.adjusted[1L], NA_real_)
  testthat::expect_lte(tab$p.lower[1L], 6 / 10)
  testthat::expect_gte(tab$p.upper[1L], 7 / 10)
  testthat::expect_true(all(is.finite(tab$p.adjusted.lower) & is.finite(tab$p.adjusted.upper)))
  testthat::expect_identical(tab$p.adjusted, stats::p.adjust(tab$p.value, "holm", n = 3))
  testthat::expect_true(all(tab$adjustment_basis[-1L] == "uncertified_or_missing"))
  testthat::expect_output(print(holm), "Numerical certificate bounds")

  wmw <- SurvIC::survic_pairwise(.pairwise_formula, d, method = "wilcoxon", calibration = "exact")
  testthat::expect_identical(wmw$table$certification[1L], "uncertified_enumeration")
  testthat::expect_true(is.finite(wmw$table$p.value[1L]))
  testthat::expect_true(all(is.na(wmw$table[1L, c("p.lower", "p.upper", "p.adjusted.lower", "p.adjusted.upper")])))
})

testthat::test_that("unavailable comparisons remain in the family without hiding input errors", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:31, R = 1:31, group = rep(c("A", "B", "C"), c(15L, 15L, 1L)))
  for (method in c("logrank", "wilcoxon", "omnibus")) {
    result <- SurvIC::survic_pairwise(.pairwise_formula, d, method = method, calibration = "exact")
    tab <- result$table
    testthat::expect_equal(nrow(tab), 3L)
    testthat::expect_identical(tab$p.value[1L], NA_real_)
    testthat::expect_identical(tab$p.adjusted[1L], NA_real_)
    testthat::expect_identical(tab$certification[1L], "unavailable")
    testthat::expect_identical(tab$p.adjusted, stats::p.adjust(tab$p.value, "holm", n = 3))
    if (method == "omnibus") {
      testthat::expect_identical(result$tests[[1L]]$certification$reason, "enumeration_budget")
    } else {
      testthat::expect_s3_class(result$tests[[1L]], "survic_permutation_budget")
      testthat::expect_error(SurvIC::survic_test(.pairwise_formula, d[d$group != "C", ],
                                                method = method, calibration = "exact"), "100,000 assignments")
    }
    testthat::expect_true(all(is.finite(tab$p.value[-1L])))
  }
  m <- data.frame(L = c(1, 0, 1, 3, 5), R = c(1, 2, 3, 3, 5),
                  group = c("A", "B", "A", "B", "C"))
  short <- SurvIC::survic_pairwise(.pairwise_formula, m, maxit = 1L, n_perm = 5L)
  testthat::expect_false(short$tests[[1L]]$fit$converged)
  testthat::expect_identical(short$table$certification[1L], "unavailable")
  testthat::expect_identical(short$table$p.value[1L], NA_real_)
  testthat::expect_output(print(short), 'Pooled Turnbull fit for "A" vs "B"', fixed = TRUE)
  testthat::expect_error(SurvIC::survic_pairwise(.pairwise_formula, d, method = "unknown"), "must be 'logrank'")
  testthat::expect_error(SurvIC::survic_pairwise(.pairwise_formula, d[1:2, ]), "At least two observed groups")
  testthat::expect_error(SurvIC::survic_pairwise(.pairwise_formula, transform(d, group = NA_character_)), "Missing categories")
  testthat::expect_error(SurvIC::survic_pairwise(1 ~ group, d), "exactly nrow")
})

testthat::test_that("pairwise seeds restore caller state and preserve evaluation alignment", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:6, R = 1:6, group = rep(c("A", "B", "C"), each = 2))
  calls <- 0L
  response <- function(left, right) {
    calls <<- calls + 1L
    # Full-data centering changes the time scale if evaluated after subsetting.
    survival::Surv(left - mean(left), right - mean(left), type = "interval2")
  }
  f <- response(L, R) ~ group
  set.seed(166)
  saved <- .Random.seed
  result <- SurvIC::survic_pairwise(f, d, n_perm = 23L, seed = 19L)
  testthat::expect_identical(calls, 1L)
  testthat::expect_identical(.Random.seed, saved)
  testthat::expect_identical(result$table$seed, rep(19L, 3L))
  testthat::expect_equal(result$table$permutations, rep(23, 3L))
  testthat::expect_identical(result$table$certification, rep("monte_carlo", 3L))
  testthat::expect_identical(result$table, SurvIC::survic_pairwise(f, d, n_perm = 23L, seed = 19L)$table)
  centered <- transform(d, L = L - mean(L), R = R - mean(L))
  for (i in seq_along(result$rows)) {
    ref <- SurvIC::survic_test(.pairwise_formula, centered[result$rows[[i]], ], n_perm = 23L, seed = 19L)
    testthat::expect_identical(ref$regions, result$tests[[i]]$regions)
    testthat::expect_identical(ref$monte_carlo, result$tests[[i]]$monte_carlo)
    testthat::expect_identical(ref$p.value, result$table$p.value[i])
  }
  rm(".Random.seed", envir = .GlobalEnv)
  on.exit(assign(".Random.seed", saved, envir = .GlobalEnv), add = TRUE)
  invisible(SurvIC::survic_pairwise(f, d, n_perm = 5L, seed = 19L))
  testthat::expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  invisible(SurvIC::survic_pairwise(f, d, n_perm = 5L))
  testthat::expect_true(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
})

testthat::test_that("pairwise print and summary dispatch in the installed namespace", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:3, R = 1:3, group = letters[1:3])
  x <- SurvIC::survic_pairwise(.pairwise_formula, d, calibration = "exact")
  s <- summary(x)
  testthat::expect_s3_class(x, "survic_pairwise")
  testthat::expect_s3_class(s, "summary_survic_pairwise")
  testthat::expect_identical(s$n_comparisons, 3L)
  testthat::expect_identical(s$table, x$table)
  testthat::expect_null(s$tests)
  testthat::expect_identical(utils::capture.output(a <- withVisible(print(x))),
                             utils::capture.output(b <- withVisible(print(s))))
  testthat::expect_identical(a, list(value = x, visible = FALSE))
  testthat::expect_identical(b, list(value = s, visible = FALSE))
  testthat::expect_error(print(x, digits = 0), "digits")
  testthat::expect_error(summary(x, extra = TRUE), "Unknown summary argument")
})
