# Only the newly authorized metadata is omitted in frozen comparisons.

# Load the approved, byte-preserved implementation into a private environment.
# It remains independent of the production implementation and uses only base R.
fast_reference_env <- new.env(parent = baseenv())
sys.source(testthat::test_path("fixtures", "ic-support-reference.R"),
           envir = fast_reference_env)
fast_reference <- fast_reference_env$.ic_support

testthat::test_that("the frozen reference and production interface are preserved", {
  testthat::expect_identical(formals(.ic_support), formals(fast_reference))
  testthat::expect_identical(
    unname(tools::md5sum(testthat::test_path("fixtures", "ic-support-reference.R"))),
    "90c32983f306e099e65cf025773d17a1")
  testthat::expect_false(identical(body(.ic_support), body(fast_reference)))
  testthat::expect_identical(environment(fast_reference), fast_reference_env)
})

testthat::test_that("the sweep is identical on every small ordered dataset", {
  L <- c(0, 1, 2, 0, 0, 1, rep(-Inf, 3), 0, 1, 2)
  R <- c(0, 1, 2, 1, 2, 2, 0, 1, 2, rep(Inf, 3))
  for (n in 1L) {
    combinations <- expand.grid(rep(list(seq_along(L)), n))
    for (i in seq_len(nrow(combinations))) {
      ix <- as.integer(combinations[i, ])
      x <- .ic_validate(L[ix], R[ix])
      testthat::expect_identical(.ic_support_math(x), fast_reference(x))
    }
  }
})

testthat::test_that("separated nested crossing and repeated intervals agree", {
  for (n in c(1L, 2L, 5L, 20L, 100L, 200L)) {
    i <- seq_len(n)
    cases <- list(.ic_validate(3 * i, 3 * i + 1),
                  .ic_validate(i, 2 * n + 1 - i),
                  .ic_validate(i, i + n / 2),
                  .ic_validate(rep(0, n), rep(1, n)))
    for (x in cases) {
      testthat::expect_identical(.ic_support_math(x), fast_reference(x))
      if (n > 1) x$weight[seq.int(2L, n, 2L)] <- 0
      for (positive in c(TRUE, FALSE)) {
        testthat::expect_identical(.ic_support_math(x, positive), fast_reference(x, positive))
      }
    }
  }
})

testthat::test_that("the sweep preserves extremes and origin boundaries", {
  for (lr in list(c(-.Machine$double.xmax, .Machine$double.xmax),
                   c(1, 1 + .Machine$double.eps),
                   c(0, .Machine$double.xmin * .Machine$double.eps),
                   c(.Machine$double.xmax / 2, .Machine$double.xmax))) {
    for (origin in list(NULL, lr[1])) {
      x <- .ic_validate(c(lr[1], lr[2], NA, lr[2]),
                        c(lr[2], lr[2], lr[1], Inf), time_origin = origin)
      testthat::expect_identical(.ic_support_math(x), fast_reference(x))
    }
  }
  x <- .ic_validate(c(NA, 0), c(0, Inf), time_origin = 0)
  isolated <- new.env(parent = baseenv())
  isolated$.ic_support <- .ic_support
  environment(isolated$.ic_support) <- isolated
  for (name in c(".ic_check_intervals", ".ic_support_provenance")) {
    f <- get(name, envir = environment(.ic_support))
    environment(f) <- isolated
    assign(name, f, envir = isolated)
  }
  testthat::expect_identical(strip_provenance(isolated$.ic_support(x)), fast_reference(x))
})

testthat::test_that("large crossing supports match a closed-form result", {
  # The slow reference is time-limited at these benchmark sizes. Independently,
  # I_i=(i,i+n/2] has maximal regions (k,k+1], k=n/2,...,n,
  # each incident to rows k-n/2+1,...,k. All partition diagnostics are analytic.
  for (n in c(1600L, 3200L)) {
    h <- n %/% 2L
    k <- seq.int(h, n)
    expected <- list(
      intervals = data.frame(region = seq_along(k), left = as.numeric(k),
                              right = as.numeric(k + 1L), left_closed = FALSE,
                              right_closed = TRUE, point = FALSE, unbounded = FALSE),
      patterns = lapply(k, function(j) seq.int(j - h + 1L, j)),
      source_cells = lapply(k, function(j) seq.int(2L * j + 1L, 2L * j + 2L)),
      time_origin = NULL,
      diagnostics = list(n_observations = n, n_active = n,
                         n_elementary = 3L * n + 1L, n_regions = length(k),
                         n_dominated = 2L * n - 4L)
    )
    class(expected) <- "survic_support"
    x <- .ic_validate(seq_len(n), seq_len(n) + h)
    testthat::expect_identical(.ic_support_math(x), expected)
  }
})
