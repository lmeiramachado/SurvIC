# These tests are intended to run in the SurvIC repository, with
# .ic_validate() and .ic_support() already loaded.

test_that("incidence matches analytical overlapping example", {
  x <- .ic_validate(c(1, 2, 4), c(3, 5, 6))
  s <- .ic_support(x)
  ans <- .ic_incidence(x, s, "dense")
  expect_identical(unname(ans$A), matrix(c(1, 1, 0, 0, 1, 1), 3, 2))
  expect_identical(ans$rows, 1:3)
  expect_identical(ans$weights, rep(1, 3))
  expect_identical(ans$representation, "dense")
})

test_that("zero weight observations excluded and original IDs preserved", {
  x <- .ic_validate(c(1, 7, 3), c(4, 7, 5),
                    weights = c(1, 0, 2), ids = c("a", "b", "c"))
  s <- .ic_support(x)
  z <- .ic_incidence(x, s, "dense")
  expect_identical(z$rows, c(1L, 3L))
  expect_identical(z$ids, c("a", "c"))
  expect_identical(z$weights, c(1, 2))
  expect_true(all(rowSums(z$A) >= 1))
})

test_that("incidence can be constructed from maximal support patterns", {
  x <- .ic_validate(c(1, 2, 4, 5), c(3, 5, 6, Inf))
  s <- .ic_support(x)
  ans <- .ic_incidence(x, s, "dense")
  for (j in seq_along(s$patterns)) {
    expect_identical(which(ans$A[, j] == 1), match(s$patterns[[j]], ans$rows))
  }
})

test_that("sparse and dense coincide when Matrix is available", {
  skip_if_not_installed("Matrix")
  x <- .ic_validate(c(1, 2, 4), c(3, 5, 6))
  s <- .ic_support(x)
  dense <- .ic_incidence(x, s, "dense")
  sparse <- .ic_incidence(x, s, "sparse")
  expect_equal(as.matrix(sparse$A), dense$A)
  expect_identical(sparse$weights, dense$weights)
  expect_identical(sparse$rows, dense$rows)
})

test_that("malformed patterns and mismatched support fail", {
  x <- .ic_validate(c(1, 2), c(3, 4))
  s <- .ic_support(x)
  bad <- s
  bad$patterns[[1]] <- NA_integer_
  expect_error(.ic_incidence(x, bad), "Invalid")
  bad <- s
  bad$diagnostics$n_observations <- 999L
  expect_error(.ic_incidence(x, bad), "do not match")
  expect_error(.ic_incidence(x, s, "invalid"))
})

# Replace columns without data.frame recycling so malformed lengths are tested.
incidence_bad_column <- function(x, name, value) {
  result <- unclass(x)
  result[[name]] <- value
  structure(result, class = class(x))
}

test_that("all input columns and origins are defensively validated", {
  x <- .ic_validate(c(1, 4), c(2, 5))
  s <- .ic_support(x)
  for (name in names(x)) {
    for (v in list(matrix(x[[name]], ncol = 1), array(x[[name]], dim = 2L),
                    x[[name]][1], list(x[[name]][1], x[[name]][2]))) {
      expect_error(.ic_incidence(incidence_bad_column(x, name, v), s), "Column")
    }
    v <- x[[name]]; v[2] <- NA
    expect_error(.ic_incidence(incidence_bad_column(x, name, v), s), "missing.*2")
  }
  for (ids in list(c("a", "a"), c(1, 1))) {
    expect_error(.ic_incidence(incidence_bad_column(x, "id", ids), s), "unique")
  }
  for (v in list(c(-1, 1), c(Inf, 1), c(0, 0), c(1+1i, 1))) {
    expect_error(.ic_incidence(incidence_bad_column(x, "weight", v), s), "weight")
  }
  expect_error(.ic_incidence(incidence_bad_column(x, "right", c(0, 5)), s), "Incoherent")
  expect_error(.ic_incidence(incidence_bad_column(x, "type", c("bad", "interval")), s), "unknown")
  for (origin in list(NA_real_, Inf, matrix(0), c(0, 1), "0", 2)) {
    y <- x; attr(y, "time_origin") <- origin
    expect_error(.ic_incidence(y, s), "time_origin")
  }
  expect_error(.ic_incidence(x[FALSE, ], s), "at least one")
  expect_error(.ic_incidence(x[, rev(names(x))], s), "normalized")
})

test_that("stale provenance detects permutations edits and zero-row changes", {
  x <- .ic_validate(c(1, 1, 4), c(3, 3, 5), weights = c(1, 2, 0), ids = c("a", "b", "c"))
  s <- .ic_support(x)
  expect_error(.ic_incidence(x[c(2, 1, 3), ], s), "provenance")
  expect_identical(.ic_incidence(x, .ic_support(x, c(mode = TRUE))), .ic_incidence(x, s))
  for (name in c("id", "left", "right", "type", "weight")) {
    y <- x
    if (name == "id") y$id[1] <- "new"
    if (name == "left") y$left[1] <- 0
    if (name == "right") y$right[3] <- 6 # Inactive observations also belong to the snapshot.
    if (name == "type") { y$type[1] <- "exact"; y$right[1] <- y$left[1] }
    if (name == "weight") y$weight[3] <- 1
    expect_error(.ic_incidence(y, s), "provenance")
  }
  y <- x; attr(y, "time_origin") <- 0
  expect_error(.ic_incidence(y, s), "provenance")
  y <- x; y$weight <- c(.Machine$double.xmax, .Machine$double.xmin * .Machine$double.eps, 0)
  result <- .ic_incidence(y, s, "dense")
  expect_identical(result$A, .ic_incidence(x, s, "dense")$A)
  expect_identical(result$weights, y$weight[1:2])
  expect_identical(s$provenance$positive, c(TRUE, TRUE, FALSE))
  expect_error(.ic_incidence(x, .ic_support(x, FALSE)), "positive_weights_only")
  y <- .ic_validate(1:2, 3:4)
  expect_error(.ic_incidence(y, .ic_support(y, FALSE)), "positive_weights_only")
  old <- s; old$provenance <- NULL
  expect_error(.ic_incidence(x, old), "rebuild")
  for (name in names(s$provenance)) {
    bad <- s; bad$provenance[name] <- list(NULL)
    # NULL is already the valid origin in this example.
    if (name != "time_origin") expect_error(.ic_incidence(x, bad), "provenance")
  }
})

test_that("support structure flags diagnostics patterns and source cells are checked", {
  x <- .ic_validate(c(1, 4), c(2, 5)); s <- .ic_support(x)
  for (name in names(s)) {
    bad <- s; bad[name] <- list(NULL)
    if (name != "time_origin") expect_error(.ic_incidence(x, bad))
  }
  bad <- s; bad$time_origin <- 0
  expect_error(.ic_incidence(x, bad), "time_origin")
  for (name in names(s$intervals)) {
    for (v in list(matrix(s$intervals[[name]], ncol = 1), s$intervals[[name]][1],
                    rep(NA, 2), as.character(s$intervals[[name]]))) {
      bad <- s; bad$intervals <- incidence_bad_column(s$intervals, name, v)
      expect_error(.ic_incidence(x, bad), "support column")
    }
  }
  for (name in names(s$diagnostics)) {
    for (v in list(NA, Inf, -1, 1.5, "2", matrix(2L), c(1L, 2L))) {
      bad <- s; bad$diagnostics[[name]] <- v
      expect_error(.ic_incidence(x, bad), "diagnostic")
    }
    bad <- s; bad$diagnostics[[name]] <- s$diagnostics[[name]] + 1L
    expect_error(.ic_incidence(x, bad), "do not match")
  }
  bad <- s; bad$diagnostics <- 1
  expect_error(.ic_incidence(x, bad), "diagnostics")
  for (v in list(integer(), NA_integer_, 0L, -1L, 3L, c(1L, 1L), 2:1,
                  1, matrix(1L), array(1L, dim = 1L))) {
    bad <- s; bad$patterns[[1]] <- v
    expect_error(.ic_incidence(x, bad), "Invalid")
  }
  for (v in list(2L, 1:2)) {
    bad <- s; bad$patterns[[1]] <- v
    expect_error(.ic_incidence(x, bad), "incompatible incidence")
  }
  for (v in list(integer(), NA_integer_, 0L, c(3L, 3L), c(3L, 5L), matrix(3:4), c(3, 4))) {
    bad <- s; bad$source_cells[[1]] <- v
    expect_error(.ic_incidence(x, bad), "source_cells")
  }
  for (name in c("left_closed", "right_closed", "point", "unbounded")) {
    bad <- s; bad$intervals[[name]][1] <- !bad$intervals[[name]][1]
    expect_error(.ic_incidence(x, bad), "Incoherent|geometry")
  }
  bad <- s; bad$intervals$left[1] <- 10
  expect_error(.ic_incidence(x, bad), "Incoherent")
  bad <- s; bad$intervals$left[1] <- 1.5
  expect_error(.ic_incidence(x, bad), "geometry")
  bad <- s; bad$intervals <- bad$intervals[2:1, ]; bad$intervals$region <- 1:2
  expect_error(.ic_incidence(x, bad), "geometry")
  bad <- s; bad$intervals <- data.frame(region = 1:2)
  expect_error(.ic_incidence(x, bad), "region table")
  # Even matching provenance cannot conceal a deleted maximal region.
  y <- .ic_validate(c(0, 1, 3), c(5, 2, 4)); bad <- .ic_support(y)
  bad$intervals <- bad$intervals[1, ]; bad$patterns <- bad$patterns[1]
  bad$source_cells <- bad$source_cells[1]; bad$diagnostics$n_regions <- 1L
  expect_error(.ic_incidence(y, bad), "maximal regions")
})

incidence_common <- function(n, m) {
  k <- seq_len(m)
  .ic_validate(c(rep(0, n-m), 2*k-1), c(rep(2*m+1, n-m), 2*k))
}

test_that("auto compares estimated storage and respects allocation limits", {
  skip_if_not_installed("Matrix")
  for (nm in list(c(2000, 500), c(2001, 500), c(3000, 400))) {
    x <- incidence_common(nm[1], nm[2]); s <- .ic_support(x)
    a <- .ic_incidence(x, s); d <- .ic_incidence(x, s, "dense")
    q <- .ic_incidence(x, s, "sparse")
    expect_identical(a, d)
    expect_identical(as.matrix(q$A), d$A)
    expect_lt(as.numeric(object.size(d$A)), as.numeric(object.size(q$A)))
  }
  x <- .ic_validate(1:200, 1:200); s <- .ic_support(x)
  expect_identical(.ic_incidence(x, s)$representation, "sparse")
  expect_identical(.ic_incidence_format(1, 1, 1, "auto", TRUE), "dense")
  expect_identical(.ic_incidence_format(5000, 10000, 1, "dense"), "dense")
  expect_error(.ic_incidence_format(5001, 10000, 1, "dense"), "too large")
  expect_identical(.ic_incidence_format(5001, 10000, 1, "auto", TRUE), "sparse")
  expect_error(.ic_incidence_format(5001, 10000, 1, "auto", FALSE), "no usable sparse")
  expect_error(.ic_incidence_format(1, 1, as.double(.Machine$integer.max)+1, "sparse", TRUE), "nnz")
  expect_error(.ic_incidence_format(as.double(.Machine$integer.max)+1, 1, 1, "sparse", TRUE), "index range")
})

test_that("Matrix unavailability is handled without installing or removing it", {
  isolated <- new.env(parent = environment(.ic_incidence))
  isolated$requireNamespace <- function(package, quietly = FALSE) FALSE
  isolated$.ic_incidence_format <- .ic_incidence_format
  environment(isolated$.ic_incidence_format) <- isolated
  f <- .ic_incidence; environment(f) <- isolated
  x <- .ic_validate(1:200, 1:200); s <- .ic_support(x)
  expect_identical(f(x, s), .ic_incidence(x, s, "dense"))
  expect_error(f(x, s, "sparse"), "optional.*Matrix")
  i <- seq_len(7072L); x <- .ic_validate(i, i); s <- .ic_support(x)
  expect_error(f(x, s), "too large")
  expect_error(f(x, s, "dense"), "too large")
})

test_that("dense choices do not load the optional Matrix namespace", {
  isolated <- new.env(parent = environment(.ic_incidence_format))
  isolated$requireNamespace <- function(...) stop("unexpected namespace lookup")
  f <- .ic_incidence_format; environment(f) <- isolated
  expect_identical(f(1, 1, 1, "auto"), "dense")
  expect_identical(f(3000, 400, 1040400, "auto"), "dense")
  expect_identical(f(200, 200, 200, "dense"), "dense")
})

# Independent geometry oracle: no patterns, cell numbering or production helpers.

test_that("dense incidence agrees with independent geometry exhaustively", {
  L <- c(0, 1, 2, 0, 0, 1, rep(-Inf, 3), 0, 1, 2)
  R <- c(0, 1, 2, 1, 2, 2, 0, 1, 2, rep(Inf, 3))
  for (n in 1L) {
    combinations <- expand.grid(rep(list(seq_along(L)), n))
    for (i in seq_len(nrow(combinations))) {
      ix <- as.integer(combinations[i, ])
      for (origin in list(NULL, 0)) {
        check_incidence_geometry(.ic_validate(L[ix], R[ix], time_origin = origin), FALSE)
      }
    }
  }
})

test_that("sparse incidence also agrees with independent geometry exhaustively", {
  skip_if_not_installed("Matrix")
  L <- c(0, 1, 2, 0, 0, 1, rep(-Inf, 3), 0, 1, 2)
  R <- c(0, 1, 2, 1, 2, 2, 0, 1, 2, rep(Inf, 3))
  for (n in 1L) {
    combinations <- expand.grid(rep(list(seq_along(L)), n))
    for (i in seq_len(nrow(combinations))) {
      ix <- as.integer(combinations[i, ])
      for (origin in list(NULL, 0)) {
        x <- .ic_validate(L[ix], R[ix], time_origin = origin); s <- .ic_support(x)
        expect_identical(as.matrix(.ic_incidence(x, s, "sparse")$A), incidence_geometry(x, s$intervals))
      }
    }
  }
})

test_that("fixed-seed mixtures permutations and numerical extremes agree", {
  skip_if_not_installed("Matrix")
  set.seed(20261108)
  for (iteration in 1:10) {
    n <- sample.int(30, 1); lo <- sample(0:15, n, TRUE); hi <- lo + sample(1:8, n, TRUE)
    kind <- sample(c("exact", "interval", "left", "right"), n, TRUE)
    hi[kind == "exact"] <- lo[kind == "exact"]
    lo[kind == "left"] <- NA_real_; hi[kind == "right"] <- Inf
    w <- sample(c(0, 0.25, 1, 10), n, TRUE); w[1] <- 1
    x <- .ic_validate(lo, hi, weights = w, ids = paste0("subject-", seq_len(n)),
                      time_origin = if (iteration %% 2) NULL else 0)
    check_incidence_geometry(x)
    check_incidence_geometry(x[sample.int(n), , drop = FALSE])
  }
  for (lr in list(c(-.Machine$double.xmax, .Machine$double.xmax),
                   c(1, 1+.Machine$double.eps), c(0, .Machine$double.xmin*.Machine$double.eps))) {
    for (origin in list(NULL, lr[1])) {
      check_incidence_geometry(.ic_validate(c(lr[1], lr[2], NA, lr[2]),
        c(lr[2], lr[2], lr[1], Inf), time_origin = origin))
    }
  }
  check_incidence_geometry(.ic_validate(c(1, 2, 3), c(4, 5, 6),
    weights = c(.Machine$double.xmax, 0, .Machine$double.xmin*.Machine$double.eps),
    ids = c(Inf, 2, -Inf)))
})
