sun_overlap_data <- function(k, r, group) {
  data.frame(L = c(rep(1, k), rep(0, r), rep(1, r), rep(3, k)),
             R = c(rep(1, k), rep(2, r), rep(3, r), rep(3, k)), group = group)
}

sun_exact_fit <- function(d, ...) {
  survic_test(survival::Surv(L, R, type = "interval2") ~ group, d,
              calibration = "exact", ...)
}

# Recreate the previous floating-point calibration from the stored EM fit.
sun_approximate_exact_tail <- function(d, p) {
  x <- .ic_validate(d$L, d$R)
  incidence <- .ic_incidence(x, .ic_support(x), "dense")
  s <- .survic_sun_scores(incidence, p)$scores
  z <- s - min(s)
  z <- z / max(z)
  z <- z - mean(z)
  z <- z / sqrt(sum(z * z))
  labels <- as.integer(factor(d$group))
  .survic_sun_permute(z, labels, tabulate(labels), "exact", 0L, NULL)
}

testthat::test_that("a certified boundary fit recovers every structural tie at the default tol", {
  testthat::skip_if_not_installed("survival")
  d <- sun_overlap_data(5L, 1L, ifelse(1:12 %in% c(1:5, 7L), "A", "B"))
  z <- sun_exact_fit(d, representation = "dense")
  cert <- z$certification
  testthat::expect_true(z$fit$converged)
  testthat::expect_gt(z$fit$mass[2L], 0)
  testthat::expect_identical(cert$status, "certified")
  testthat::expect_identical(cert$mass, list(num = c(1, 0, 1), den = 2))
  testthat::expect_identical(cert$scores, list(num = rep(c(1, -1), each = 6), den = 2))
  testthat::expect_equal(z$statistic, 44/9, tolerance = 1e-15)
  testthat::expect_identical(z$permutations, 924)
  testthat::expect_identical(cert$n_more_extreme, 2)
  testthat::expect_identical(cert$n_equal, 72)
  testthat::expect_identical(z$p.value, 74/924)
  old <- sun_approximate_exact_tail(d, z$fit$mass)
  testthat::expect_identical(old$p.value, 14/924)
  x <- .ic_validate(d$L, d$R)
  A <- .ic_incidence(x, .ic_support(x), "dense")
  testthat::expect_identical(z$fit, .turnbull_em(A))

  at <- c(3, 7, 9, 10, 1, 6, 8, 2, 12, 4, 5, 11)
  reordered <- sun_exact_fit(d[at, ], representation = "dense")
  testthat::expect_identical(reordered$certification$mass, cert$mass)
  testthat::expect_identical(reordered$certification$scores$num, cert$scores$num[at])
  testthat::expect_identical(reordered$certification$n_equal, cert$n_equal)
  testthat::expect_identical(reordered$p.value, z$p.value)
})

testthat::test_that("a boundary mass can be proved zero with equality in its KKT inequality", {
  testthat::skip_if_not_installed("survival")
  d <- sun_overlap_data(1L, 1L, c("A", "B", "A", "B"))
  z <- sun_exact_fit(d)
  testthat::expect_gt(z$fit$mass[2L], 0)
  testthat::expect_identical(z$certification$status, "certified")
  testthat::expect_identical(z$certification$mass, list(num = c(1, 0, 1), den = 2))
  testthat::expect_identical(z$certification$n_equal, 4)
  testthat::expect_identical(z$certification$n_more_extreme, 2)
})

testthat::test_that("KKT rejects an incorrect zero and verifies a small genuinely positive mass", {
  testthat::skip_if_not_installed("survival")
  d <- sun_overlap_data(25L, 26L, c("A", rep("B", 101L)))
  x <- .ic_validate(d$L, d$R)
  s <- .ic_support(x)
  ranges <- .sun_observation_ranges(s$patterns, nrow(x))
  testthat::expect_false(.sun_rational_kkt(c(1, 0, 1), 2, s$patterns, ranges))
  testthat::expect_false(.sun_rational_kkt(c(0, 1, 0), 1, s$patterns, ranges))
  z <- sun_exact_fit(d)
  testthat::expect_identical(z$certification$status, "certified")
  testthat::expect_identical(z$certification$mass, list(num = c(25, 1, 25), den = 51))
  testthat::expect_identical(z$certification$n_more_extreme, 25)
  testthat::expect_identical(z$certification$n_equal, 25)
  testthat::expect_identical(z$p.value, 50/102)

  small <- sun_overlap_data(2000L, 2001L, "A")
  x <- .ic_validate(small$L, small$R)
  s <- .ic_support(x)
  ranges <- .sun_observation_ranges(s$patterns, nrow(x))
  testthat::expect_false(.sun_rational_kkt(c(1, 0, 1), 2, s$patterns, ranges))
  testthat::expect_true(.sun_rational_kkt(c(2000, 1, 2000), 4001, s$patterns, ranges))
})

testthat::test_that("an irrational optimum retains the approximate fit and bounds its tail", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 2, 3, 0, 1), R = c(1, 2, 3, 2, 3),
                  group = c("A", "B", "A", "B", "A"))
  z <- sun_exact_fit(d)
  x <- (5 - sqrt(5))/10
  testthat::expect_equal(z$fit$mass, c(x, 1/sqrt(5), x), tolerance = 1e-7)
  testthat::skip_if_not(.sun_bound_machine())
  testthat::expect_identical(z$certification$status, "certified_bounds")
  testthat::expect_identical(z$certification$initial_reason, "no_verified_rational_optimum")
  testthat::expect_null(z$certification$mass)
  testthat::expect_identical(z$certification$n_more_extreme, 5)
  testthat::expect_identical(z$certification$n_equal, 1)
  testthat::expect_identical(z$certification$n_less_extreme, 3)
  testthat::expect_identical(z$certification$n_unresolved, 1)
  testthat::expect_identical(z$certification$n_total, 10)
  testthat::expect_lte(z$certification$p.lower, 6/10)
  testthat::expect_gte(z$certification$p.upper, 7/10)
  old <- sun_approximate_exact_tail(d, z$fit$mass)
  testthat::expect_identical(z$statistic, old$statistic)
  testthat::expect_identical(z$exceedances, NA_real_)
  testthat::expect_identical(z$p.value, NA_real_)
  testthat::expect_identical(z$certification$p.approximate, old$p.value)
})

testthat::test_that("counts with three groups agree with independent allocation enumeration", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not_installed("Matrix")
  d <- data.frame(L = c(-Inf, -Inf, 1, 2), R = c(1, 1, 2, Inf),
                  group = factor(c("A", "A", "B", "C")))
  a <- sun_exact_fit(d, representation = "dense")
  b <- sun_exact_fit(d, representation = "sparse")
  testthat::expect_identical(a$certification, b$certification)
  testthat::expect_identical(a$p.value, b$p.value)
  testthat::expect_identical(a$certification$n_equal, 2)
  testthat::expect_identical(a$certification$n_more_extreme, 0)
  testthat::expect_identical(a$certification$status, "certified")
  testthat::expect_identical(a$p.value, 2/12)
  grid <- expand.grid(rep(list(1:3), 4))
  keep <- apply(grid, 1, function(k) identical(tabulate(k, 3L), c(2L, 1L, 1L)))
  key <- function(k) {
    s <- c(1, 1, 0, -2)
    sum(s[k == 1])^2 + 2 * sum(s[k == 2])^2 + 2 * sum(s[k == 3])^2
  }
  keys <- apply(grid[keep, ], 1, key)
  observed_key <- key(as.integer(d$group))
  testthat::expect_identical(a$exceedances, as.double(sum(keys >= observed_key)))
  testthat::expect_identical(a$certification$n_equal, as.double(sum(keys == observed_key)))
})

testthat::test_that("exact scores include failures and tied right censoring without a tail time", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not_installed("Matrix")
  time <- c(1, 1, 2, 3, 3, 4, 5, 6)
  event <- c(TRUE, FALSE, TRUE, rep(FALSE, 5L))
  d <- data.frame(L = time, R = ifelse(event, time, Inf), group = rep(c("B", "A"), 4L))
  a <- sun_exact_fit(d, representation = "dense")
  b <- sun_exact_fit(d, representation = "sparse")
  testthat::expect_identical(a$certification$status, "certified")
  testthat::expect_identical(a$certification$mass, list(num = c(6, 7, 35), den = 48))
  testthat::expect_identical(a$certification$scores,
                             list(num = c(21, -3, 17, rep(-7, 5L)), den = 24))
  testthat::expect_identical(a$certification, b$certification)
  testthat::expect_identical(a$p.value, b$p.value)
})

testthat::test_that("the checked integer budget cannot silently break ties", {
  testthat::skip_if_not_installed("survival")
  cap <- .sun_integer_limit
  testthat::expect_identical(.sun_gcd(cap, 3), 3)
  testthat::expect_identical(.sun_gcd(cap, (cap-1)/2), 1)
  testthat::expect_identical(.sun_lcm(c(2^26-1, 2^26+1)), cap)
  testthat::expect_error(.sun_lcm(c(2^26+1, 2^26+2)), class = "survic_sun_exact_limit")
  testthat::expect_identical(.sun_assignment_count(c(6L, 6L)), 924)
  testthat::expect_identical(.sun_assignment_count(c(2L, 1L, 1L)), 12)
  d <- data.frame(L = 1:25, R = 1:25, group = c("A", rep("B", 24L)))
  z <- sun_exact_fit(d)
  testthat::expect_identical(z$certification$status, "numerical_failure")
  testthat::expect_identical(z$certification$reason, "permutation_integer_budget")
  testthat::expect_identical(z$certification$mass, list(num = rep(1, 25L), den = 25))
  testthat::expect_identical(z$certification$n_equal, NA_real_)
  testthat::expect_identical(z$certification$tail_status, "approximate")
  if (.sun_bound_machine()) {
    testthat::expect_identical(z$certification$bounds_reason, "bounds_dimension_budget")
  }
  testthat::expect_identical(z$p.value, sun_approximate_exact_tail(d, z$fit$mass)$p.value)
})

testthat::test_that("no-contrast, iteration-limit and Monte Carlo diagnostics remain distinct", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:4, R = Inf, group = c("A", "B", "A", "B"))
  z <- sun_exact_fit(d)
  testthat::expect_identical(z$status, "no_contrast")
  testthat::expect_identical(z$certification$status, "certified")
  testthat::expect_identical(z$certification$n_equal, 6)
  testthat::expect_identical(z$p.value, 1)

  d <- sun_overlap_data(1L, 1L, c("A", "B", "A", "B"))
  z <- sun_exact_fit(d, maxit = 1L)
  testthat::expect_false(z$fit$converged)
  testthat::expect_identical(z$certification$status, "certified")
  testthat::expect_identical(z$certification$mass, list(num = c(1, 0, 1), den = 2))
  testthat::expect_identical(z$p.value, 1)
  mc <- survic_test(survival::Surv(L, R, type = "interval2") ~ group,
                   d, n_perm = 11L, seed = 19L)
  testthat::expect_identical(mc$certification$reason, "monte_carlo")
  testthat::expect_identical(mc$p.value, (mc$exceedances + 1)/12)
})
