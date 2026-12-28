# These tests must be executed within the SurvIC package or from the
# development source tree after sourcing R/ic-validate.R.

testthat::test_that("mixed censoring types are normalized correctly", {
  z <- .ic_validate(
    left = c(2, 4, NA, 7, -Inf),
    right = c(2, 9, 6, NA, 3),
    weights = c(1, 2, 0, 3, 4))
  testthat::expect_s3_class(z, "survic_intervals")
  testthat::expect_identical(z$type,
    c("exact", "interval", "left", "right", "left"))
  testthat::expect_equal(z$left, c(2, 4, -Inf, 7, -Inf))
  testthat::expect_equal(z$right, c(2, 9, 6, Inf, 3))
  testthat::expect_equal(sum(z$weight), 10)
})

testthat::test_that("survival Surv interval2 agrees with numeric bounds", {
  testthat::skip_if_not_installed("survival")
  L <- c(2, 4, NA, 7, -Inf)
  R <- c(2, 9, 6, NA, 3)
  # The two equivalent left-censoring conventions are accepted.
  a <- .ic_validate(L, R)
  s <- survival::Surv(L, R, type = "interval2")
  b <- .ic_validate(s)
  testthat::expect_equal(b$left, a$left)
  testthat::expect_equal(b$right, a$right)
  testthat::expect_identical(b$type, a$type)
})

testthat::test_that("invalid intervals and ambiguous missingness are rejected", {
  testthat::expect_error(.ic_validate(c(3), c(2)), "left <= right")
  testthat::expect_error(.ic_validate(NA_real_, NA_real_), "both endpoints")
  testthat::expect_error(.ic_validate(-Inf, Inf), "uninformative")
  testthat::expect_error(.ic_validate(Inf, Inf), "lower bound")
  testthat::expect_error(.ic_validate(-Inf, -Inf), "upper bound")
  testthat::expect_error(.ic_validate(NaN, 2), "NaN")
  testthat::expect_error(.ic_validate(1:2, 2), "equal length")
})

testthat::test_that("weights, identifiers and time origin are checked", {
  testthat::expect_error(.ic_validate(1, 2, weights = -1), "weights")
  testthat::expect_error(.ic_validate(1:2, 2:3, weights = c(0, 0)), "weights")
  testthat::expect_error(.ic_validate(1, 2, weights = Inf), "weights")
  testthat::expect_error(.ic_validate(1:2, 2:3, ids = c("a", "a")), "ids")
  testthat::expect_error(.ic_validate(-1, 2, time_origin = 0), "time_origin")
  testthat::expect_equal(.ic_validate(NA_real_, 3, time_origin = 0)$left, -Inf)
  testthat::expect_equal(.ic_validate(1, 2, weights = 0.5)$weight, 0.5)
})

testthat::test_that("Surv type and malformed statuses are rejected", {
  testthat::skip_if_not_installed("survival")
  testthat::expect_error(
    .ic_validate(survival::Surv(c(1, 2), c(1, 0))),
    "Only Surv")
  s <- survival::Surv(c(1, NA), c(1, 3), type = "interval2")
  s[1, 3] <- NA_real_
  testthat::expect_error(.ic_validate(s), "invalid censoring statuses")
})

testthat::test_that("matrices and arrays cannot masquerade as vectors", {
  for (x in list(matrix(1:4, 2), array(1:4, c(2, 1, 2)),
                 array(1:4, 4))) {
    testthat::expect_error(.ic_validate(x, 2:5), "without dimensions")
    testthat::expect_error(.ic_validate(1:4, x), "without dimensions")
    testthat::expect_error(.ic_validate(x, x), "without dimensions")
    testthat::expect_error(.ic_validate(1:4, 2:5, weights = x), "weights")
    testthat::expect_error(.ic_validate(1:4, 2:5, ids = x), "ids")
  }
  testthat::expect_error(
    .ic_validate(1:4, 2:5, ids = matrix(letters[1:4], 2)), "ids")
  testthat::expect_error(.ic_validate(matrix(NA, 1), 2), "dimensions")
  testthat::expect_error(.ic_validate(1, matrix(NA, 1)), "dimensions")
  testthat::expect_error(.ic_validate(1, 2, time_origin = matrix(0)),
                         "time_origin")
})

testthat::test_that("output schema and row associations are preserved", {
  L <- c(2, 4, NA, 7, -Inf)
  R <- c(2, 9, 6, NA, 3)
  w <- c(1, 2, 0, 3, 4)
  ids <- c("e", "i", "l0", "r", "l")
  z <- .ic_validate(L, R, weights = w, ids = ids, time_origin = 0)
  testthat::expect_identical(names(z), c("id", "left", "right", "type", "weight"))
  testthat::expect_identical(class(z), c("survic_intervals", "data.frame"))
  testthat::expect_identical(nrow(z), 5L)
  testthat::expect_true(all(vapply(z, length, integer(1)) == 5L))
  testthat::expect_true(all(vapply(z, function(x) is.null(dim(x)), logical(1))))
  testthat::expect_identical(z$id, ids)
  testthat::expect_identical(z$weight, w)
  testthat::expect_identical(attr(z, "time_origin"), 0)
  testthat::expect_identical(.ic_validate(L, R)$id, seq_along(L))
  testthat::expect_identical(.ic_validate(L, R)$weight, rep(1, 5))
  testthat::expect_null(attr(.ic_validate(L, R), "time_origin"))
  p <- c(3, 5, 1, 4, 2)
  permuted <- .ic_validate(L[p], R[p], weights = w[p], ids = ids[p])
  for (column in names(z)) {
    testthat::expect_identical(permuted[[column]], z[[column]][p])
  }
  testthat::expect_identical(.ic_validate(1:2, 2:3, ids = 9:8)$id, 9:8)
})

testthat::test_that("Surv types must agree with their observed bounds", {
  testthat::skip_if_not_installed("survival")
  for (bounds in list(c(2, 2), c(-Inf, 2), c(2, Inf))) {
    s <- survival::Surv(bounds[1], bounds[2], 3, type = "interval")
    testthat::expect_error(.ic_validate(s), "Incoherent Surv.*code 3")
  }
  # Mutated objects also need validation; the constructor normally flags L>R.
  for (status in 0:3) {
    for (bound in c(NA_real_, NaN, -Inf, Inf)) {
      s <- survival::Surv(1, 2, 3, type = "interval")
      s[1, 3] <- status
      s[1, 1] <- bound
      testthat::expect_error(.ic_validate(s), "Incoherent Surv.*Observations: 1")
    }
  }
  for (bound in c(NA_real_, NaN, -Inf, Inf, 0, 1)) {
    s <- survival::Surv(1, 2, 3, type = "interval")
    s[1, 2] <- bound
    testthat::expect_error(.ic_validate(s), "Incoherent Surv")
  }
})

testthat::test_that("valid Surv codes use only their informative columns", {
  testthat::skip_if_not_installed("survival")
  s <- survival::Surv(c(4, 2, 5, 1), c(99, 99, 99, 3), 0:3,
                      type = "interval")
  expected <- .ic_validate(c(4, 2, NA, 1), c(NA, 2, 5, 3))
  testthat::expect_identical(.ic_validate(s), expected)
  for (unused in c(NA_real_, NaN, -Inf, Inf, 999)) {
    altered <- s
    altered[1:3, 2] <- unused
    testthat::expect_identical(.ic_validate(altered), expected)
  }
  testthat::expect_error(.ic_validate(s, right = 1:4), "Do not supply")
  for (status in c(-1, 4, 1.5, Inf, NaN, NA_real_)) {
    altered <- s
    altered[2, 3] <- status
    testthat::expect_error(.ic_validate(altered), "invalid censoring statuses.*2")
  }
  testthat::expect_error(.ic_validate(structure(matrix(1:4, 2),
    class = "Surv", type = "interval")), "Malformed Surv")
  testthat::expect_error(.ic_validate(structure(matrix("a", 1, 3),
    class = "Surv", type = "interval")), "Malformed Surv")
})

testthat::test_that("logical NA bounds are unambiguous but logical times are rejected", {
  testthat::expect_identical(.ic_validate(NA, 2), .ic_validate(NA_real_, 2))
  testthat::expect_identical(.ic_validate(2, NA), .ic_validate(2, NA_real_))
  testthat::expect_identical(.ic_validate(rep(NA, 2), 1:2)$type, rep("left", 2))
  testthat::expect_identical(.ic_validate(1:2, rep(NA, 2))$type, rep("right", 2))
  testthat::expect_error(.ic_validate(NA, NA), "both endpoints")
  for (x in list(TRUE, FALSE, c(NA, TRUE))) {
    testthat::expect_error(.ic_validate(x, rep(2, length(x))), "numeric vectors")
    testthat::expect_error(.ic_validate(rep(1, length(x)), x), "numeric vectors")
  }
  testthat::expect_error(.ic_validate(NA, 1:2), "equal length")
})

testthat::test_that("weights remain finite individually without summation overflow", {
  for (w in list(c(0, 0.5), c(.Machine$double.xmax, .Machine$double.xmax),
                 c(0, .Machine$double.xmin * .Machine$double.eps),
                 c(.Machine$double.xmin, .Machine$double.xmax))) {
    z <- .ic_validate(1:2, 2:3, weights = w, ids = c("a", "b"))
    testthat::expect_identical(z$weight, w)
    testthat::expect_identical(z$id, c("a", "b"))
    testthat::expect_identical(z$left, c(1, 2))
  }
  for (w in list(NA_real_, NaN, Inf, -Inf, -1, 0, numeric(),
                 c(1, 2), "1", TRUE, 1 + 1i)) {
    testthat::expect_error(.ic_validate(1, 2, weights = w), "weights")
  }
  testthat::expect_error(.ic_validate(1:3, 2:4, weights = c(1, NA, -1)),
                         "Observations: 2, 3")
  # A zero weight does not waive endpoint validation.
  testthat::expect_error(.ic_validate(c(-Inf, 1), c(Inf, 2), weights = c(0, 1)),
                         "uninformative")
})

testthat::test_that("identifiers are validated without changing row identities", {
  for (ids in list(c("a", "a"), c("a", NA), 1, character(),
                   list("a", "b"), factor(c("a", "b")), c(TRUE, FALSE),
                   c(1 + 1i, 2 + 1i))) {
    testthat::expect_error(.ic_validate(1:2, 2:3, ids = ids), "ids")
  }
  testthat::expect_error(.ic_validate(1:3, 2:4, ids = c("a", "b", "a")),
                         "repeated identifiers.*Observations: 3")
  testthat::expect_error(.ic_validate(1:2, 2:3, ids = c("a", NA)),
                         "nonmissing.*Observations: 2")
})

testthat::test_that("time origin preserves the distinction between boundary sets", {
  z <- .ic_validate(c(0, NA, 0, 0), c(0, 0, 1, Inf), time_origin = 0)
  testthat::expect_identical(z$type, c("exact", "left", "interval", "right"))
  testthat::expect_identical(z$left, c(0, -Inf, 0, 0))
  testthat::expect_identical(z$right, c(0, 0, 1, Inf))
  testthat::expect_identical(attr(z, "time_origin"), 0)
  testthat::expect_identical(.ic_validate(-2, -1)$type, "interval")
  testthat::expect_error(.ic_validate(NA, -1, time_origin = 0), "time_origin")
  testthat::expect_error(.ic_validate(-1, Inf, time_origin = 0), "time_origin")
  for (origin in list(NA_real_, NaN, Inf, -Inf, numeric(), c(0, 1), "0",
                      TRUE, 0 + 1i)) {
    testthat::expect_error(.ic_validate(1, 2, time_origin = origin), "time_origin")
  }
  L <- c(-2, NA, -1, 0)
  R <- c(-2, 0, Inf, 1)
  a <- .ic_validate(L, R, time_origin = -2)
  b <- .ic_validate(L + 10, R + 10, time_origin = 8)
  testthat::expect_identical(a$type, b$type)
  testthat::expect_identical(a$left + 10, b$left)
  testthat::expect_identical(a$right + 10, b$right)
})

testthat::test_that("unsupported endpoints and empty samples are rejected", {
  for (x in list(as.Date("2020-01-01"), as.difftime(1, units = "days"),
                 "1", factor("1"), list(1), 1 + 1i)) {
    testthat::expect_error(.ic_validate(x, 2), "numeric vectors")
    testthat::expect_error(.ic_validate(1, x), "numeric vectors")
  }
  testthat::expect_error(.ic_validate(numeric(), numeric()), "At least one")
  testthat::expect_error(.ic_validate(1), "numeric vectors")
  testthat::expect_error(.ic_validate(c(1, 4, 3), c(2, 3, 2)),
                         "left <= right.*Observations: 2, 3")
  testthat::expect_error(.ic_validate(rep(2, 12), rep(1, 12)),
                         "Observations: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, \\.\\.\\.")
  testthat::expect_identical(.ic_validate(1, 1 + .Machine$double.eps)$type,
                             "interval")
  testthat::skip_if_not_installed("survival")
  testthat::expect_error(.ic_validate(survival::Surv(numeric(), numeric(),
    type = "interval2")), "At least one")
})

testthat::test_that("endpoint grid agrees with an independent decision table and Surv", {
  testthat::skip_if_not_installed("survival")
  values <- c(-Inf, -2, 0, 2, Inf, NA_real_, NaN)
  for (l in values) for (r in values) {
    expected <- NULL
    if (!is.nan(l) && !is.nan(r)) {
      if (is.finite(l) && is.finite(r) && l <= r)
        expected <- if (l == r) "exact" else "interval"
      if ((is.na(l) || identical(l, -Inf)) && is.finite(r)) expected <- "left"
      if (is.finite(l) && (is.na(r) || identical(r, Inf))) expected <- "right"
    }
    if (is.null(expected)) {
      testthat::expect_error(.ic_validate(l, r))
    } else {
      z <- .ic_validate(l, r)
      testthat::expect_identical(z$type, expected)
      testthat::expect_identical(z,
        .ic_validate(survival::Surv(l, r, type = "interval2")))
    }
  }
})

testthat::test_that("simulated mixed observations retain analytic event sets", {
  testthat::skip_if_not_installed("survival")
  set.seed(20261106)
  n <- 10000L
  kind <- sample(rep(c("exact", "interval", "left", "right"), each = n / 4))
  lower <- runif(n, -100, 100)
  upper <- lower + runif(n, 0.01, 10)
  L <- lower
  R <- upper
  R[kind == "exact"] <- lower[kind == "exact"]
  L[kind == "left"] <- -Inf
  R[kind == "right"] <- Inf
  weights <- sample(c(0, 0.25, 1, 10), n, replace = TRUE)
  ids <- paste0("id", seq_len(n))
  z <- .ic_validate(L, R, weights = weights, ids = ids)
  testthat::expect_identical(z$type, kind)
  testthat::expect_identical(z$left, L)
  testthat::expect_identical(z$right, R)
  testthat::expect_identical(z$weight, weights)
  testthat::expect_identical(z$id, ids)
  testthat::expect_identical(z, .ic_validate(
    survival::Surv(L, R, type = "interval2"), weights = weights, ids = ids))
  # Independent analytic sets, including equality at each interval boundary.
  for (t in list(lower, upper, lower - 0.001, lower + 0.001,
                 upper - 0.001, upper + 0.001)) {
    truth <- (kind == "exact" & t == lower) |
      (kind == "interval" & t > lower & t <= upper) |
      (kind == "left" & t <= upper) | (kind == "right" & t > lower)
    observed <- (z$type == "exact" & t == z$left) |
      (z$type != "exact" & t > z$left & t <= z$right)
    testthat::expect_identical(observed, truth)
  }
})
