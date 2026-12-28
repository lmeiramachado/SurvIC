# Geometry fixtures use the real public schema. They deliberately replace the
# geometry for endpoint configurations not necessarily produced by a fitted model.
# Separate tests below exercise unmodified turnbull() objects end to end.
make_surv_at_fixture <- function(left, right, mass,
                                 left_closed = rep(FALSE, length(mass)),
                                 right_closed = rep(TRUE, length(mass))) {
  point <- (left == right) & left_closed & right_closed
  x <- turnbull(seq_along(mass), seq_along(mass))
  x$regions <- data.frame(
      region = seq_along(mass), left = left, right = right,
      left_closed = left_closed, right_closed = right_closed,
      point = point, unbounded = !is.finite(left) | !is.finite(right)
    )
  x$mass <- mass
  x
}

testthat::test_that("bounds are sharp, finite and preserve input times", {
  fit <- make_surv_at_fixture(c(1, 4, 7), c(3, 6, 9), c(.3, .5, .2))
  t <- c(2, 3, 5, 8, 0, 2)
  z <- surv_at(fit, t, "bounds")
  testthat::expect_identical(z$time, as.numeric(t))
  testthat::expect_equal(z$lower, c(.7, .7, .2, 0, 1, .7))
  testthat::expect_equal(z$upper, c(1, .7, .7, .2, 1, 1))
  testthat::expect_true(all(z$lower <= z$upper))
})

testthat::test_that("step and linear are distinguishable representatives", {
  fit <- make_surv_at_fixture(c(1, 4, 7), c(3, 6, 9), c(.3, .5, .2))
  testthat::expect_equal(surv_at(fit, 2, "step")$survival, 1)
  testthat::expect_equal(surv_at(fit, 2, "linear")$survival, .85)
  testthat::expect_equal(surv_at(fit, 3, "step")$survival, .7)
  testthat::expect_equal(surv_at(fit, 3, "linear")$survival, .7)
})

testthat::test_that("exact masses obey strict S(t) = P(T > t)", {
  fit <- make_surv_at_fixture(2, 2, 1, TRUE, TRUE)
  for (type in c("step", "linear", "bounds")) {
    z <- surv_at(fit, c(1, 2, 3), type)
    if (type == "bounds") {
      testthat::expect_equal(z$lower, c(1, 0, 0))
      testthat::expect_equal(z$upper, c(1, 0, 0))
    } else testthat::expect_equal(z$survival, c(1, 0, 0))
  }
})

testthat::test_that("right-open finite endpoints do not create false step atoms", {
  fit <- make_surv_at_fixture(1, 3, 1, FALSE, FALSE)
  testthat::expect_equal(surv_at(fit, c(0, 1, 2, 3, 4), "step")$survival,
                         c(1, 1, NA, 0, 0))
  testthat::expect_equal(surv_at(fit, c(0, 1, 2, 3, 4), "linear")$survival,
                         c(1, 1, .5, 0, 0))
  testthat::expect_equal(surv_at(fit, c(1, 2, 3), "bounds")$lower,
                         c(1, 0, 0))
  testthat::expect_equal(surv_at(fit, c(1, 2, 3), "bounds")$upper,
                         c(1, 1, 0))
})

testthat::test_that("positive-infinite tail remains unidentified after its start", {
  fit <- make_surv_at_fixture(c(1, 8), c(2, Inf), c(.8, .2),
                              c(FALSE, FALSE), c(TRUE, FALSE))
  for (type in c("step", "linear")) {
    z <- surv_at(fit, c(0, 2, 8, 9, 20), type)
    testthat::expect_equal(z$survival[1:3], c(1, .2, .2))
    testthat::expect_true(all(is.na(z$survival[4:5])))
  }
  b <- surv_at(fit, c(8, 9), "bounds")
  testthat::expect_equal(b$lower, c(.2, 0))
  testthat::expect_equal(b$upper, c(.2, .2))
})

testthat::test_that("left-unbounded region permits step but not uniform linear", {
  fit <- make_surv_at_fixture(-Inf, 2, 1, FALSE, TRUE)
  testthat::expect_equal(surv_at(fit, c(1, 2), "step")$survival, c(1, 0))
  testthat::expect_true(is.na(surv_at(fit, 1, "linear")$survival))
  testthat::expect_equal(surv_at(fit, 2, "linear")$survival, 0)
})

testthat::test_that("zero-mass regions cannot cause missing conventional values", {
  fit <- make_surv_at_fixture(c(1, 8), c(2, Inf), c(1, 0),
                              c(FALSE, FALSE), c(TRUE, FALSE))
  testthat::expect_equal(surv_at(fit, 10, "step")$survival, 0)
  testthat::expect_equal(surv_at(fit, 10, "linear")$survival, 0)
})

testthat::test_that("malformed inputs are rejected", {
  fit <- make_surv_at_fixture(1, 3, 1)
  testthat::expect_error(surv_at(list(), 2), "survic_turnbull")
  testthat::expect_error(surv_at(fit, NA_real_), "times")
  testthat::expect_error(surv_at(fit, Inf), "times")
  fit$mass <- -1
  testthat::expect_error(surv_at(fit, 2), "mass")
})

testthat::test_that("real public fits work without a synthetic support field", {
  cases <- list(
    exact = list(left = c(1, 1, 3), right = c(1, 1, 3)),
    interval = list(left = c(1, 4), right = c(3, 7)),
    left = list(left = c(-Inf, 2), right = c(1, 3)),
    right = list(left = c(1, 3), right = c(1, Inf)),
    mixed = list(left = c(NA, 1, 2, 5), right = c(2, 1, 4, Inf)),
    zero_weight = list(left = c(1, 4, 100), right = c(3, 7, Inf), weights = c(2, 3, 0)),
    zero_mass = list(left = c(1, 0, 1, 3), right = c(1, 2, 3, 3), init = c(.5, 0, .5)),
    origin = list(left = c(-Inf, 0, 2), right = c(0, Inf, 2), time_origin = 0))
  modes <- c("dense", "auto")
  if (requireNamespace("Matrix", quietly = TRUE)) modes <- c(modes, "sparse")
  t <- c(0, 1, 2, 3, 4, 5, 7, 101)
  for (args in cases) {
    reference <- NULL
    for (mode in modes) {
      f <- do.call(turnbull, c(args, list(representation = mode)))
      before <- serialize(f, NULL)
      testthat::expect_false("support" %in% names(f))
      b <- surv_at(f, t, "bounds")
      for (type in c("step", "linear", "bounds")) {
        z <- surv_at(f, t, type)
        perm <- c(rev(seq_along(t)), 2L, 2L)
        zz <- surv_at(f, t[perm], type)
        testthat::expect_identical(zz$time, t[perm])
        testthat::expect_identical(nrow(surv_at(f, numeric(), type)), 0L)
        for (col in setdiff(names(z), "time")) {
          testthat::expect_equal(zz[[col]], z[[col]][perm], tolerance = 1e-14)
          v <- z[[col]]; v <- v[!is.na(v)]
          testthat::expect_true(all(v >= 0 & v <= 1 + 1e-14))
          testthat::expect_true(all(diff(v) <= 1e-14))
        }
        if (type != "bounds") {
          good <- !is.na(z$survival)
          testthat::expect_true(all(z$survival[good] >= b$lower[good] - 1e-14 &
                                     z$survival[good] <= b$upper[good] + 1e-14))
        }
      }
      if (is.null(reference)) reference <- b else testthat::expect_equal(b, reference)
      testthat::expect_identical(serialize(f, NULL), before)
    }
  }
  f <- do.call(turnbull, cases$zero_weight)
  testthat::expect_equal(surv_at(f, c(0, 3, 7, 101))$survival, c(1, .6, 0, 0))
  f <- do.call(turnbull, cases$zero_mass)
  testthat::expect_identical(f$mass, c(.5, 0, .5))
  testthat::expect_equal(surv_at(f, 2)$survival, .5)
  testthat::expect_equal(surv_at(turnbull(-Inf, 0, time_origin = 0), c(-1, 0, 1))$survival,
                         c(1, 0, 0))
})

testthat::test_that("Surv input and survival conventions agree on identified times", {
  testthat::skip_if_not_installed("survival")
  f <- turnbull(survival::Surv(c(1, 4), c(3, 7), type = "interval2"))
  testthat::expect_equal(surv_at(f, c(0, 3, 7))$survival, c(1, .5, 0))
  time <- c(1, 2, 3, 5); status <- c(1, 0, 1, 0)
  R <- time; R[status == 0] <- Inf
  f <- turnbull(time, R, tol = 1e-11)
  km <- survival::survfit(survival::Surv(time, status) ~ 1)
  t <- c(0, 1, 2, 3, 5, 6)
  ref <- summary(km, times = t, extend = TRUE)$surv
  for (type in c("step", "linear")) {
    z <- surv_at(f, t, type)$survival
    testthat::expect_equal(z[1:5], ref[1:5], tolerance = 1e-10)
    testthat::expect_true(is.na(z[6]))
  }
})

testthat::test_that("nonconverged fits warn once and retain the supplied iterate", {
  testthat::expect_warning(f <- turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3),
                                        maxit = 1L, tol = 1e-12), "did not converge")
  before <- serialize(f, NULL)
  for (type in c("step", "linear", "bounds")) {
    warnings <- character()
    z <- withCallingHandlers(surv_at(f, c(0, 2, 4), type), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
    })
    testthat::expect_length(warnings, 1L)
    testthat::expect_match(warnings, "convergence has not been confirmed")
    testthat::expect_equal(z[[2]][1], sum(f$mass))
    testthat::expect_identical(serialize(f, NULL), before)
  }
  testthat::expect_warning(surv_at(f, numeric()), "convergence has not been confirmed")
  testthat::expect_warning(s <- surv_at(f, 2), "convergence has not been confirmed")
  testthat::expect_equal(s$survival, sum(f$mass[f$regions$right > 2]))
  testthat::expect_identical(f$iterations, 1L)
})

testthat::test_that("region geometry and field dimensions are validated explicitly", {
  f <- turnbull(c(1, 4), c(3, 6))
  for (column in names(f$regions)) {
    for (value in list(matrix(f$regions[[column]], ncol = 1),
                       array(f$regions[[column]], dim = 2L), rep(NA, 2))) {
      bad <- f; bad$regions[[column]] <- value
      testthat::expect_error(surv_at(bad, 2), "region column")
    }
  }
  for (value in list(c("1", "4"), c(TRUE, FALSE), c(1+1i, 4), as.Date(c(1, 4)))) {
    bad <- f; bad$regions$left <- value
    testthat::expect_error(surv_at(bad, 2), "region column")
  }
  bad <- f; bad$regions$region <- c(1L, 1L)
  testthat::expect_error(surv_at(bad, 2), "Duplicated region identifiers.*2")
  bad <- f; bad$regions$region <- c(1.5, 2)
  testthat::expect_error(surv_at(bad, 2), "integer sequence")
  bad <- f; bad$regions$left[2] <- 1; bad$regions$right[2] <- 3
  testthat::expect_error(surv_at(bad, 2), "Duplicated support regions.*2")
  bad <- f; bad$regions$left[2] <- 2
  testthat::expect_error(surv_at(bad, 2), "ordered and disjoint")
  bad <- f; bad$regions <- bad$regions[2:1, ]; bad$regions$region <- 1:2
  testthat::expect_error(surv_at(bad, 2), "ordered and disjoint")
  bad <- f; bad$regions$left[2] <- 3; bad$regions$left_closed[2] <- TRUE
  testthat::expect_error(surv_at(bad, 2), "shared endpoints")
  bad <- f; bad$regions$right[1] <- 0
  testthat::expect_error(surv_at(bad, 2), "endpoints.*1")
  bad <- f; bad$regions$right[1] <- 1
  testthat::expect_error(surv_at(bad, 2), "Empty region.*1")
  bad <- f; bad$regions$point[1] <- TRUE
  testthat::expect_error(surv_at(bad, 2), "point.*1")
  bad <- f; bad$regions$unbounded[1] <- TRUE
  testthat::expect_error(surv_at(bad, 2), "unbounded.*1")
  bad <- turnbull(1, Inf); bad$regions$right_closed <- TRUE
  testthat::expect_error(surv_at(bad, 2), "Infinite endpoints must be open")
  bad <- f; names(bad$regions)[2] <- "right"
  testthat::expect_error(surv_at(bad, 2), "seven Turnbull region columns")
  bad <- f; bad$regions <- bad$regions[FALSE, ]
  testthat::expect_error(surv_at(bad, 2), "nonempty")
})

testthat::test_that("region metadata and convergence declarations must be coherent", {
  f <- turnbull(c(1, 4), c(3, 6))
  for (value in list(NULL, c(n_regions = 2), matrix(f$dimensions),
                     c(n_observations = 2, n_active = 3, n_regions = 2),
                     c(n_observations = 2, n_active = 2, n_regions = 3))) {
    bad <- f; bad["dimensions"] <- list(value)
    testthat::expect_error(surv_at(bad, 2), "dimensions")
  }
  for (field in c("n_observations", "n_active", "n_regions")) {
    bad <- f; bad$diagnostics$support[[field]] <- 99
    testthat::expect_error(surv_at(bad, 2), "metadata")
  }
  for (field in c("n_observations", "n_regions", "tolerance")) {
    bad <- f; bad$diagnostics$em[[field]] <- 99
    testthat::expect_error(surv_at(bad, 2), "metadata")
  }
  for (value in list(NA, 1, c(TRUE, FALSE), matrix(TRUE))) {
    bad <- f; bad$converged <- value
    testthat::expect_error(surv_at(bad, 2), "converged")
  }
  for (value in list(-1, NA_real_, Inf, matrix(0), c(0, 0))) {
    bad <- f; bad$kkt_residual <- value
    testthat::expect_error(surv_at(bad, 2), "convergence metadata")
  }
  bad <- f; bad$status <- "maxit_reached"
  testthat::expect_error(surv_at(bad, 2), "convergence metadata")
  bad <- f; bad$time_origin <- 2
  testthat::expect_error(surv_at(bad, 2), "below.*time_origin")
  bad <- f; bad$time_origin <- Inf
  testthat::expect_error(surv_at(bad, 2), "finite numeric scalar")
  bad <- f; bad$control$tol <- NA_real_
  testthat::expect_error(surv_at(bad, 2), "control\\$tol")
  bad <- f; bad$regions <- NULL; bad$support <- list(intervals = f$regions)
  testthat::expect_error(surv_at(bad, 2), "missing or duplicated fields")
  bad <- f; names(bad)[2] <- "regions"
  testthat::expect_error(surv_at(bad, 2), "missing or duplicated fields")
})

testthat::test_that("mass tolerance permits roundoff without clipping or normalization", {
  f <- turnbull(1, 3); tol <- 64 * .Machine$double.eps
  for (value in list(-1, NA_real_, NaN, Inf, -Inf, 0, .9, 1+1e-8,
                     1-5e-9, 1+2*tol, 1-2*tol, matrix(1), c(.5, .5), "1", 1+0i)) {
    bad <- f; bad$mass <- value
    testthat::expect_error(surv_at(bad, 2), "[Mm]ass")
  }
  for (delta in c(-tol, -8*.Machine$double.eps, 0, 8*.Machine$double.eps, tol)) {
    f$mass <- 1+delta; before <- serialize(f, NULL)
    for (type in c("step", "linear", "bounds")) {
      z <- surv_at(f, 0, type)
      testthat::expect_identical(z[[2]], f$mass)
      testthat::expect_identical(serialize(f, NULL), before)
    }
  }
  f <- make_surv_at_fixture(1:2000, 1:2000, rep(1/2000, 2000),
                           rep(TRUE, 2000), rep(TRUE, 2000))
  for (type in c("step", "linear", "bounds")) {
    # The exact sum of the 2,000 represented weights is 1 + 3 / 2^57.
    testthat::expect_equal(surv_at(f, 0, type)[[2]], 1, tolerance = 2e-16)
  }
  for (times in list(NA_real_, Inf, NaN, matrix(2), array(2, dim = 1),
                     list(2), TRUE, "2", 2+1i, as.Date(2))) {
    testthat::expect_error(surv_at(f, times), "times")
  }
})

testthat::test_that("extreme finite intervals preserve analytic uniform survival", {
  tiny <- .Machine$double.xmin * .Machine$double.eps
  eps <- .Machine$double.eps
  cases <- list(
    list(L = -1e308, R = 1e308, t = c(-1e308,-5e307,0,5e307,1e308), s = c(1,.75,.5,.25,0)),
    list(L = -.Machine$double.xmax, R = .Machine$double.xmax, t = 0, s = .5),
    list(L = 0, R = 2*tiny, t = c(0,tiny,2*tiny), s = c(1,.5,0)),
    list(L = 1, R = 1+2*eps, t = c(1,1+eps,1+2*eps), s = c(1,.5,0)),
    list(L = 1, R = 1+eps, t = c(1,1+eps), s = c(1,0)),
    list(L = 2^1023, R = 2^1023+2^972,
         t = c(2^1023,2^1023+2^971,2^1023+2^972), s = c(1,.5,0)))
  for (case in cases) {
    f <- turnbull(case$L, case$R)
    testthat::expect_equal(surv_at(f, case$t, "linear")$survival, case$s, tolerance = 1e-15)
    b <- surv_at(f, case$t, "bounds")
    testthat::expect_true(all(case$s >= b$lower & case$s <= b$upper))
  }
})

testthat::test_that("all endpoint conventions have independently attainable pointwise bounds", {
  # Half-unit endpoints and quarter-unit query times: a finer grid contains
  # witnesses on both sides of every query whenever such a witness exists.
  grid <- seq(-4, 4, .125); times <- seq(-3, 3, .25)
  for (L in c(-Inf, -2, 0, 2)) for (R in c(-2, 0, 2, Inf)) {
    for (lc in c(FALSE, TRUE)) for (rc in c(FALSE, TRUE)) {
      if (L > R || (L == R && !(lc && rc)) ||
          (is.infinite(L) && lc) || (is.infinite(R) && rc)) next
      f <- make_surv_at_fixture(L, R, 1, lc, rc)
      witnesses <- grid[(grid > L | (grid == L & lc)) & (grid < R | (grid == R & rc))]
      lower <- vapply(times, function(t) min(as.numeric(witnesses > t)), numeric(1))
      upper <- vapply(times, function(t) max(as.numeric(witnesses > t)), numeric(1))
      b <- surv_at(f, times, "bounds")
      testthat::expect_identical(b$lower, lower)
      testthat::expect_identical(b$upper, upper)
      for (type in c("step", "linear")) {
        z <- surv_at(f, times, type)$survival
        good <- !is.na(z)
        testthat::expect_true(all(z[good] >= lower[good] & z[good] <= upper[good]))
        testthat::expect_true(all(diff(z[good]) <= 0))
        expected_na <- if (L == R || (type == "step" && is.finite(R) && rc) ||
                            (type == "linear" && is.finite(L) && is.finite(R)))
          rep(FALSE, length(times)) else lower != upper
        testthat::expect_identical(is.na(z), expected_na)
        if (type == "linear" && is.finite(L) && is.finite(R) && L < R) {
          testthat::expect_equal(z, stats::punif(times, L, R, lower.tail = FALSE))
        }
      }
    }
  }
})
