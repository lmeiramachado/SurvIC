testthat::test_that("outward bounds handle zero, gradual underflow and arithmetic failure", {
  testthat::skip_if_not(.sun_bound_machine())
  testthat::expect_identical(.sun_bound_add(c(0, 0), c(-1, 2)), c(-1, 2))
  testthat::expect_identical(.sun_bound_mul(c(-1, 2), c(0, 0)), c(0, 0))
  ratio <- .sun_bound_div(c(1, 1), c(3, 3))
  testthat::expect_lt(ratio[1L], 1/3)
  testthat::expect_gt(ratio[2L], 1/3)
  tiny <- .Machine$double.xmin * .Machine$double.eps
  subnormal <- .sun_bound_mul(c(tiny, tiny), c(0.5, 0.5))
  testthat::expect_lte(subnormal[1L], 0)
  testthat::expect_gte(subnormal[2L], tiny)
  testthat::expect_error(.sun_bound_div(c(1, 1), c(0, 1)), class = "survic_sun_exact_limit")
  huge <- rep(.Machine$double.xmax, 2L)
  testthat::expect_error(.sun_bound_add(huge, huge), class = "survic_sun_exact_limit")
})

testthat::test_that("support geometry is verified and proofs retain genuinely positive masses", {
  testthat::skip_if_not(.sun_bound_machine())
  patterns <- list(c(1L, 3L), c(3L, 4L), c(2L, 4L))
  ranges <- .sun_observation_ranges(patterns, 4L)
  geometry <- .sun_bound_geometry(ranges, patterns)
  testthat::expect_false(is.null(geometry))
  # Observation one would span columns one and three with a hole in column two.
  broken <- list(patterns[[1L]], patterns[[2L]], c(1L, 2L, 4L))
  testthat::expect_null(.sun_bound_geometry(.sun_observation_ranges(broken, 4L), broken))
  # A strictly positive exact mass close to the boundary.
  k <- 250L
  positive <- list(c(seq_len(k), 2L * k + seq_len(k + 1L)),
                   2L * k + seq_len(2L * (k + 1L)),
                   c(k + seq_len(k), 3L * k + 1L + seq_len(k + 1L)))
  n <- 4L * k + 2L
  ranges <- .sun_observation_ranges(positive, n)
  geometry <- .sun_bound_geometry(ranges, positive)
  mass <- list(num = c(k, 1, k), den = 2 * k + 1)
  testthat::expect_true(.sun_rational_kkt(mass$num, mass$den, positive, ranges))
  box <- .sun_bound_box(geometry, mass)
  testthat::expect_false(any(box$zero))
  center <- box$subset(2L)
  testthat::expect_gt(center[1L], 0)
  testthat::expect_lte(center[1L], 1/501)
  testthat::expect_gte(center[2L], 1/501)
})

testthat::test_that("a nonrational NPMLE permits exact classification for three groups", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not_installed("Matrix")
  testthat::skip_if_not(.sun_bound_machine())
  # Cohort case 1. The complete reference classification is algebraic.
  d <- data.frame(L = c(1, 0, -Inf, 2, 2, 1),
                  R = c(3, 2, 3, Inf, 2, 1), group = factor(c(1, 1, 2, 3, 2, 3)))
  run <- function(data, storage) {
    survic_test(survival::Surv(L, R, type = "interval2") ~ group, data,
                calibration = "exact", representation = storage)
  }
  expected <- run(d, "dense")
  testthat::expect_identical(expected$certification$tail_status, "exact")
  testthat::expect_identical(expected$certification$n_more_extreme, 84)
  testthat::expect_identical(expected$certification$n_equal, 6)
  testthat::expect_identical(expected$certification$n_total, 90)
  testthat::expect_identical(expected$p.value, 1)
  reordered <- run(d[c(6, 2, 3, 5, 1, 4), ], "sparse")
  testthat::expect_identical(reordered$certification, expected$certification)
  testthat::expect_identical(reordered$p.value, expected$p.value)
})
