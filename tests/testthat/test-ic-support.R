# Regression tests and independent mathematical checks for the reference support.
# Assumes `R/ic-validate.R` and `R/ic-support.R` have been sourced.
check_intervals <- function(left, right, expected_left, expected_right,
                            expected_lc, expected_rc, weights = NULL,
                            time_origin = NULL) {
  x <- .ic_validate(left, right, weights = weights, time_origin = time_origin)
  ans <- .ic_support(x)
  testthat::expect_equal(ans$intervals$left, expected_left)
  testthat::expect_equal(ans$intervals$right, expected_right)
  testthat::expect_identical(ans$intervals$left_closed, expected_lc)
  testthat::expect_identical(ans$intervals$right_closed, expected_rc)
  testthat::expect_equal(length(ans$patterns), nrow(ans$intervals))
  ans
}

testthat::test_that("exact times are singleton support", {
  s <- check_intervals(c(2, 5), c(2, 5), c(2, 5), c(2, 5),
                       c(TRUE, TRUE), c(TRUE, TRUE))
  testthat::expect_equal(s$patterns, list(1L, 2L))
})

testthat::test_that("overlap identifies maximal intersection", {
  s <- check_intervals(c(1, 2), c(3, 4), 2, 3, FALSE, TRUE)
  testthat::expect_equal(s$patterns, list(1:2))
})

testthat::test_that("disjoint intervals remain distinct", {
  check_intervals(c(1, 4), c(2, 5), c(1, 4), c(2, 5),
                  c(FALSE, FALSE), c(TRUE, TRUE))
})

testthat::test_that("exact event dominates overlapping interval", {
  s <- check_intervals(c(3, 1), c(3, 5), 3, 3, TRUE, TRUE)
  testthat::expect_equal(s$patterns, list(1:2))
})

testthat::test_that("left and interval censored give partial intersection", {
  check_intervals(c(NA_real_, 2), c(3, 5), 2, 3, FALSE, TRUE)
})

testthat::test_that("right-censored observations support open infinite tail", {
  check_intervals(c(2, 5), c(Inf, Inf), 5, Inf, FALSE, FALSE)
})

testthat::test_that("zero-weight observations do not split maximal support", {
  s <- check_intervals(c(1, 2, 3), c(5, 4, 3), 1, 5, FALSE, TRUE,
                       weights = c(1, 0, 0))
  testthat::expect_equal(s$patterns, list(1L))
})

testthat::test_that("a finite origin is respected", {
  check_intervals(NA_real_, 3, 0, 3, TRUE, TRUE, time_origin = 0)
  check_intervals(c(0, NA_real_), c(0, 0), 0, 0, TRUE, TRUE,
                  time_origin = 0)
})

testthat::test_that("equal endpoints respect open/closed status", {
  check_intervals(c(1, 2), c(2, 3), c(1, 2), c(2, 3),
                  c(FALSE, FALSE), c(TRUE, TRUE))
})

testthat::test_that("weighted and unweighted support coincide for positive weights", {
  x <- .ic_validate(c(1, 2, 4), c(3, 5, 6), weights = c(1e-8, 10, 3))
  a <- .ic_support(x)
  b <- .ic_support(.ic_validate(c(1, 2, 4), c(3, 5, 6)))
  testthat::expect_equal(a$intervals, b$intervals)
})

# Bypass data.frame replacement/recycling only to construct invalid test inputs.
support_bad_column <- function(x, column, value) {
  y <- unclass(x)
  y[[column]] <- value
  class(y) <- class(x)
  y
}

testthat::test_that("every input column must have the required shape and length", {
  x <- .ic_validate(1:2, 2:3)
  for (column in names(x)) {
    for (value in list(matrix(x[[column]], ncol = 1),
                       array(x[[column]], c(1, 1, 2)),
                       array(x[[column]], 2), x[[column]][1],
                       x[[column]][FALSE], rep(x[[column]], 2))) {
      testthat::expect_error(.ic_support(support_bad_column(x, column, value)),
                             paste0("Column `", column, "`.*length n"))
    }
  }
  # The audit's inputs previously returned patterns containing NA.
  bad <- support_bad_column(x, "left", matrix(1:4, 2))
  bad <- support_bad_column(bad, "right", matrix(2:5, 2))
  testthat::expect_error(.ic_support(bad), "Column `left`.*dimensions")
  testthat::expect_error(.ic_support(support_bad_column(x, "type",
    matrix(rep("interval", 4), 2))), "Column `type`.*dimensions")
  testthat::expect_error(.ic_support(support_bad_column(x, "weight",
    matrix(rep(1, 4), 2))), "Column `weight`.*dimensions")
  testthat::expect_error(.ic_support(unclass(x)), "normalized")
  testthat::expect_error(.ic_support(x[, -1]), "normalized")
  testthat::expect_error(.ic_support(x[, rev(names(x))]), "normalized")
  testthat::expect_error(.ic_support(x[FALSE, ]), "at least one observation")
})

testthat::test_that("invalid column types and identifiers are rejected explicitly", {
  x <- .ic_validate(1:2, 2:3)
  for (column in c("left", "right", "weight")) {
    for (value in list(c("1", "2"), c(TRUE, FALSE), c(1 + 1i, 2 + 1i),
                       factor(1:2), list(1, 2), as.Date(c("2020-01-01", "2020-01-02")),
                       as.difftime(1:2, units = "days"))) {
      testthat::expect_error(.ic_support(support_bad_column(x, column, value)),
                             paste0("Column `", column, "` must be real numeric"))
    }
  }
  for (value in list(1:2, c(TRUE, FALSE), factor(c("interval", "interval")),
                     list("interval", "interval"))) {
    testthat::expect_error(.ic_support(support_bad_column(x, "type", value)),
                           "Column `type` must be character")
  }
  for (value in list(c(TRUE, FALSE), c(1 + 1i, 2 + 1i), factor(c("a", "b")),
                     list("a", "b"))) {
    testthat::expect_error(.ic_support(support_bad_column(x, "id", value)),
                           "Column `id` must be real numeric or character")
  }
  for (column in names(x)) {
    value <- x[[column]]
    value[2] <- NA
    testthat::expect_error(.ic_support(support_bad_column(x, column, value)),
                           paste0("Column `", column, "`.*missing.*Observations: 2"))
  }
  testthat::expect_error(.ic_support(support_bad_column(x, "id", c("a", "a"))),
                         "repeated identifiers.*Observations: 2")
  testthat::expect_error(.ic_support(support_bad_column(x, "type", c("interval", "bad"))),
                         "unknown censoring type.*Observations: 2")
  # Numeric IDs need not be finite under the validated data contract.
  a <- .ic_support(.ic_validate(1:2, 2:3, ids = c(Inf, -Inf)))
  b <- .ic_support(x)
  a$provenance <- b$provenance <- NULL
  testthat::expect_identical(a, b)
})

testthat::test_that("all rows retain coherent censoring bounds and weights", {
  cases <- list(
    list(type = "exact", left = 1, right = 2),
    list(type = "exact", left = Inf, right = Inf),
    list(type = "interval", left = 2, right = 2),
    list(type = "interval", left = 3, right = 2),
    list(type = "interval", left = -Inf, right = 2),
    list(type = "interval", left = 1, right = Inf),
    list(type = "left", left = 0, right = 2),
    list(type = "left", left = -Inf, right = Inf),
    list(type = "right", left = 1, right = 2),
    list(type = "right", left = -Inf, right = Inf))
  for (case in cases) for (w in c(0, 1)) {
    x <- .ic_validate(1:2, 2:3, weights = c(1, w))
    for (column in names(case)) x[[column]][2] <- case[[column]]
    testthat::expect_error(.ic_support(x), "Incoherent.*Observations: 2")
  }
  x <- .ic_validate(1:2, 2:3)
  for (w in list(c(1, -1), c(1, Inf), c(1, -Inf))) {
    testthat::expect_error(.ic_support(support_bad_column(x, "weight", w)),
                           "finite nonnegative.*Observations: 2")
  }
  testthat::expect_error(.ic_support(support_bad_column(x, "weight", c(0, 0))),
                         "at least one positive")
  x <- .ic_validate(rep(1, 12), rep(2, 12))
  x$right <- rep(0, 12)
  testthat::expect_error(.ic_support(x),
    "Observations: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, \\.\\.\\.")
})

testthat::test_that("the flag and origin are dimensionless scalars", {
  x <- .ic_validate(1:2, 2:3)
  for (flag in list(NA, logical(), c(TRUE, FALSE), 1, "TRUE", matrix(TRUE),
                    array(TRUE, c(1, 1, 1)), array(TRUE, 1))) {
    testthat::expect_error(.ic_support(x, flag), "positive_weights_only")
  }
  for (origin in list(NA_real_, NaN, Inf, -Inf, numeric(), c(0, 1), "0", TRUE,
                      0 + 1i, matrix(0), array(0, c(1, 1, 1)),
                      as.Date("2020-01-01"), as.difftime(0, units = "days"))) {
    y <- x
    attr(y, "time_origin") <- origin
    testthat::expect_error(.ic_support(y), "time_origin.*finite real numeric")
  }
  x <- .ic_validate(c(-1, 1), c(0, 2), weights = c(0, 1))
  attr(x, "time_origin") <- 1
  for (flag in c(TRUE, FALSE)) {
    testthat::expect_error(.ic_support(x, flag), "time_origin.*Observations: 1")
  }
})

testthat::test_that("origins, singleton events and tails preserve endpoint closure", {
  check_intervals(NA, 3, -Inf, 3, FALSE, TRUE)
  s <- check_intervals(c(NA, 0), c(0, Inf), c(0, 0), c(0, Inf),
                       c(TRUE, FALSE), c(TRUE, FALSE), time_origin = 0)
  testthat::expect_identical(s$patterns, list(1L, 2L))
  testthat::expect_identical(s$intervals$point, c(TRUE, FALSE))
  testthat::expect_identical(s$intervals$unbounded, c(FALSE, TRUE))
  s <- check_intervals(c(2, 2, 2), c(2, 2, Inf), c(2, 2), c(2, Inf),
                       c(TRUE, FALSE), c(TRUE, FALSE))
  testthat::expect_identical(s$patterns, list(1:2, 3L))
  a <- .ic_support(.ic_validate(c(NA, -1), c(0, Inf), time_origin = -2))
  b <- .ic_support(.ic_validate(c(NA, 9), c(10, Inf), time_origin = 8))
  testthat::expect_identical(a$intervals$left + 10, b$intervals$left)
  testthat::expect_identical(a$intervals$right + 10, b$intervals$right)
  testthat::expect_identical(a$patterns, b$patterns)
  testthat::expect_identical(a$intervals$left_closed, b$intervals$left_closed)
  testthat::expect_identical(a$intervals$right_closed, b$intervals$right_closed)
})

testthat::test_that("zero weights affect support only in the explicit all-row mode", {
  x <- .ic_validate(c(1, 3), c(5, 3), weights = c(1, 0), ids = c("active", "zero"))
  original <- x
  a <- .ic_support(x)
  b <- .ic_support(x, FALSE)
  testthat::expect_identical(x, original)
  testthat::expect_identical(a$patterns, list(1L))
  testthat::expect_identical(a$intervals$left, 1)
  testthat::expect_identical(a$intervals$right, 5)
  testthat::expect_identical(b$patterns, list(1:2))
  testthat::expect_identical(b$intervals$left, 3)
  testthat::expect_identical(b$intervals$right, 3)
  testthat::expect_identical(a$diagnostics$n_active, 1L)
  testthat::expect_identical(b$diagnostics$n_active, 2L)
  x <- .ic_validate(c(100, 1, 3), c(100, 5, 6), weights = c(0, 1, 2),
                    ids = c("zero", "b", "c"))
  testthat::expect_identical(.ic_support(x)$patterns, list(2:3))
  for (w in list(c(.Machine$double.xmin * .Machine$double.eps, .Machine$double.xmax),
                 rep(.Machine$double.xmax, 2))) {
    testthat::expect_identical(.ic_support(.ic_validate(c(0, 3), c(1, 4), weights = w))$patterns,
                               list(1L, 2L))
  }
})

testthat::test_that("dominated repeated patterns and source-cell indices are consistent", {
  s <- .ic_support(.ic_validate(c(0, 2), c(4, 2)))
  # Pattern {1} occurs on both sides of {2}, but is dominated by {1,2}.
  testthat::expect_identical(s$patterns, list(1:2))
  testthat::expect_identical(s$intervals$left, 2)
  testthat::expect_identical(s$intervals$right, 2)
  testthat::expect_identical(s$source_cells, list(4L))
  testthat::expect_identical(s$diagnostics$n_dominated, 3L)
  s <- .ic_support(.ic_validate(c(1, 2), c(3, 4)))
  testthat::expect_identical(s$source_cells, list(5:6))
  testthat::expect_identical(s$diagnostics$n_elementary, 9L)
  testthat::expect_identical(s$diagnostics$n_dominated, 4L)
  testthat::expect_identical(.ic_support(.ic_validate(NA, 3))$source_cells, list(1:2))
  testthat::expect_identical(.ic_support(.ic_validate(NA, 3, time_origin = 0))$source_cells,
                             list(1:3))
})

testthat::test_that("extreme endpoints do not require a representable midpoint", {
  for (lr in list(c(-.Machine$double.xmax, .Machine$double.xmax),
                   c(1, 1 + .Machine$double.eps),
                   c(0, .Machine$double.xmin * .Machine$double.eps),
                   c(-.Machine$double.xmin * .Machine$double.eps, 0),
                   c(.Machine$double.xmax / 2, .Machine$double.xmax))) {
    s <- check_intervals(lr[1], lr[2], lr[1], lr[2], FALSE, TRUE)
    testthat::expect_identical(s$patterns, list(1L))
    s <- check_intervals(c(lr[1], lr[2]), c(lr[2], lr[2]), lr[2], lr[2], TRUE, TRUE)
    testthat::expect_identical(s$patterns, list(1:2))
  }
})

testthat::test_that("support needs only base functions in its enclosing environment", {
  isolated <- new.env(parent = baseenv())
  isolated$.ic_support <- .ic_support
  environment(isolated$.ic_support) <- isolated
  for (name in c(".ic_check_intervals", ".ic_support_provenance")) {
    f <- get(name, envir = environment(.ic_support))
    environment(f) <- isolated
    assign(name, f, envir = isolated)
  }
  for (x in list(.ic_validate(1, 2), .ic_validate(c(2, 5), c(Inf, Inf)),
                 .ic_validate(c(NA, 0), c(0, Inf), time_origin = 0))) {
    testthat::expect_identical(isolated$.ic_support(x), .ic_support(x))
  }
})

# Independent reference: enumerate feasible subsets of observations, compute
# their intersections directly, and retain maximal feasible subsets. No atoms,
# representative times, or implementation helpers are used. Only small n.

testthat::test_that("exhaustive small datasets agree with subset intersections", {
  L <- c(0, 1, 2, 0, 0, 1, rep(-Inf, 3), 0, 1, 2)
  R <- c(0, 1, 2, 1, 2, 2, 0, 1, 2, rep(Inf, 3))
  for (n in 1L) {
    combinations <- expand.grid(rep(list(seq_along(L)), n))
    for (i in seq_len(nrow(combinations))) {
      ix <- as.integer(combinations[i, ])
      support_check_reference(.ic_validate(L[ix], R[ix]))
    }
  }
})

testthat::test_that("validated Surv input retains the same support", {
  testthat::skip_if_not_installed("survival")
  L <- c(2, 4, NA, 7, -Inf)
  R <- c(2, 9, 6, NA, 3)
  for (origin in list(NULL, 0)) for (positive in c(TRUE, FALSE)) {
    a <- .ic_validate(L, R, weights = c(1, 2, 0, 3, 4), time_origin = origin)
    b <- .ic_validate(survival::Surv(L, R, type = "interval2"),
                      weights = a$weight, time_origin = origin)
    testthat::expect_identical(.ic_support(a, positive), .ic_support(b, positive))
  }
})

test_that("support provenance records ordered observations and construction mode", {
  x <- .ic_validate(c(1, 1, 3), c(2, 2, 4), weights = c(1, 2, 0),
                    ids = c("a", "b", "c"), time_origin = 0)
  s <- .ic_support(x)
  expect_identical(names(s), c("intervals", "patterns", "source_cells",
                               "time_origin", "diagnostics", "provenance"))
  expect_identical(s$provenance, list(version = 1L, id = x$id, left = x$left,
                                     right = x$right, type = x$type,
                                     positive = c(TRUE, TRUE, FALSE), time_origin = 0,
                                     positive_weights_only = TRUE))
  expect_identical(.ic_support(x, FALSE)$provenance$positive_weights_only, FALSE)
  expect_identical(.ic_support(x, c(mode = TRUE))$provenance, s$provenance)
  original <- s$provenance
  x$left[1] <- 0.5
  x$id[1] <- "changed"
  x$weight[3] <- 1
  expect_identical(s$provenance, original)
  expect_false(identical(.ic_support(x)$provenance, original))
})
