# Complete incidence contract for small synthetic likelihood problems.

testthat::test_that("one region has unit mass and immediate KKT convergence", {
  x <- make_em_incidence(matrix(1, 3, 1), c(1, 2, 4))
  fit <- .turnbull_em(x)
  testthat::expect_identical(fit$mass, 1)
  testthat::expect_true(fit$converged)
  testthat::expect_equal(fit$loglik, 0, tolerance = 1e-12)
  testthat::expect_equal(fit$kkt_residual, 0, tolerance = 1e-12)
})

testthat::test_that("exact disjoint observations recover weighted proportions", {
  x <- make_em_incidence(diag(3), c(2, 3, 5))
  fit <- .turnbull_em(x, trace = TRUE)
  testthat::expect_true(fit$converged)
  testthat::expect_equal(fit$mass, c(.2, .3, .5), tolerance = 1e-7)
  testthat::expect_equal(fit$loglik, sum(c(.2, .3, .5) * log(c(.2, .3, .5))),
                         tolerance = 1e-8)
  testthat::expect_true(all(diff(fit$history$loglik) >= -1e-12))
})

testthat::test_that("boundary optimum can be approached from positive initialization", {
  x <- make_em_incidence(rbind(c(1, 0), c(1, 1)), c(3, 1))
  fit <- .turnbull_em(x, tol = 1e-7, maxit = 5000L)
  testthat::expect_true(fit$converged)
  testthat::expect_gt(fit$mass[1], 1 - 1e-6)
  testthat::expect_lte(fit$kkt_residual, 1e-7)
})

testthat::test_that("weight scale invariance and finite huge weights", {
  A <- rbind(c(1, 0), c(0, 1), c(1, 1))
  fit1 <- .turnbull_em(make_em_incidence(A, c(2, 3, 5)))
  fit2 <- .turnbull_em(make_em_incidence(A, c(2e200, 3e200, 5e200)))
  testthat::expect_equal(fit1$mass, fit2$mass, tolerance = 1e-12)
  testthat::expect_equal(fit1$loglik, fit2$loglik, tolerance = 1e-12)
})

testthat::test_that("independent one-dimensional likelihood optimization", {
  A <- rbind(c(1, 0), c(0, 1), c(1, 1), c(1, 0))
  w <- c(2.3, 3.8, 1.7, 0.2)
  fit <- .turnbull_em(make_em_incidence(A, w))
  wn <- w / sum(w)
  f <- function(t) -sum(wn * log(as.vector(A %*% c(t, 1 - t))))
  opt <- stats::optimize(f, interval = c(1e-9, 1 - 1e-9))
  testthat::expect_true(fit$converged)
  testthat::expect_equal(fit$mass[1], opt$minimum, tolerance = 1e-4)
  testthat::expect_equal(fit$loglik, -opt$objective, tolerance = 1e-8)
})

testthat::test_that("invalid starts and input matrices are rejected", {
  x <- make_em_incidence(diag(2))
  testthat::expect_error(.turnbull_em(x, init = c(1, 0)), "zero probability")
  testthat::expect_error(.turnbull_em(x, maxit = 0), "maxit")
  testthat::expect_error(.turnbull_em(x, tol = NA_real_), "tol")
  testthat::expect_error(.turnbull_em(make_em_incidence(matrix(c(2, 0), 2, 1))),
                         "zeros and ones")
})

testthat::test_that("dense and sparse inputs agree when Matrix is available", {
  testthat::skip_if_not_installed("Matrix")
  A <- rbind(c(1, 0, 0), c(0, 1, 0), c(0, 0, 1), c(1, 1, 0))
  w <- c(3, 2, 1, 4)
  dense <- .turnbull_em(make_em_incidence(A, w))
  sparse <- .turnbull_em(make_em_incidence(Matrix::Matrix(A, sparse = TRUE), w))
  testthat::expect_equal(dense$mass, sparse$mass, tolerance = 1e-10)
  testthat::expect_equal(dense$loglik, sparse$loglik, tolerance = 1e-10)
  testthat::expect_equal(dense$kkt_residual, sparse$kkt_residual, tolerance = 1e-10)
})

testthat::test_that("complete pipeline preserves active rows in all representations", {
  testthat::skip_if_not_installed("Matrix")
  cases <- list(
    .ic_validate(c(NA, 0, 2), c(0, Inf, 2), weights = c(2, 3, 0),
                 ids = c("left", "right", "unused"), time_origin = 0),
    .ic_validate(c(NA, 1, 2, 5), c(2, 1, 4, Inf), weights = c(1, 2, 3, 4)),
    .ic_validate(1:200, 1:200, weights = seq_len(200)),
    .ic_validate(c(1, 2), c(1, 2), ids = c(-Inf, Inf)),
    .ic_validate(c(1, 2), c(1, 2), ids = I(c("a", "b")))
  )
  for (x in cases) {
    s <- .ic_support(x)
    fits <- lapply(c("dense", "sparse", "auto"), function(fmt) {
      a <- .ic_incidence(x, s, fmt)
      testthat::expect_identical(a$rows, which(x$weight > 0))
      testthat::expect_identical(a$ids, x$id[a$rows])
      .turnbull_em(a, trace = TRUE)
    })
    testthat::expect_equal(fits[[1]], fits[[2]], tolerance = 1e-11)
    testthat::expect_equal(fits[[1]], fits[[3]], tolerance = 1e-11)
    testthat::expect_true(fits[[1]]$converged)
  }
  testthat::expect_equal(.turnbull_em(.ic_incidence(cases[[1]], .ic_support(cases[[1]])))$mass,
                         c(.4, .6), tolerance = 1e-12)
})

testthat::test_that("sparse validation rejects corrupt slots and unsupported classes", {
  testthat::skip_if_not_installed("Matrix")
  A <- Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, dims = c(2, 2))
  x <- make_em_incidence(A)
  bad <- x; bad$A <- structure(diag(2), class = "dgCMatrix")
  testthat::expect_error(.turnbull_em(bad), "structural integrity")
  for (slot in c("i", "p", "Dim", "x")) {
    bad <- x
    if (slot == "i") bad$A@i[1] <- 2L
    if (slot == "p") bad$A@p[1] <- 1L
    if (slot == "Dim") bad$A@Dim[2] <- 3L
    if (slot == "x") bad$A@x <- 1
    testthat::expect_error(.turnbull_em(bad), "structural integrity")
  }
  for (value in c(NA_real_, NaN, Inf, -1, .5)) {
    bad <- x; bad$A@x[1] <- value
    testthat::expect_error(.turnbull_em(bad), "finite zeros and ones")
  }
  B <- Matrix::sparseMatrix(i = c(1, 2, 2), j = c(1, 1, 2), x = 1)
  for (indices in list(c(0L, 0L, 1L), c(1L, 0L, 1L), c(NA_integer_, 1L, 1L))) {
    bad <- make_em_incidence(B); bad$A@i <- indices
    testthat::expect_error(.turnbull_em(bad), "structural integrity")
  }
  for (A in list(Matrix::sparseMatrix(i = 1:2, j = 1:2, x = 1, repr = "T"),
                 Matrix::sparseMatrix(i = 1:2, j = 1:2, x = TRUE),
                 Matrix::sparseMatrix(i = 1:2, j = 1:2))) {
    bad <- x; bad$A <- A
    testthat::expect_error(.turnbull_em(bad), "base numeric matrix or a valid dgCMatrix")
  }
  # Stored zeros are harmless and must not inflate nnz or enter fallback sums.
  A <- Matrix::sparseMatrix(i = c(1, 2, 2), j = c(1, 1, 2), x = c(1, 0, 1))
  testthat::expect_equal(.turnbull_em(make_em_incidence(A), init = c(1e-320, 1))$mass,
                         c(.5, .5), tolerance = 1e-14)
})

testthat::test_that("complete metadata are checked without coercion", {
  x <- make_em_incidence(diag(2))
  for (name in names(x)) {
    bad <- x; bad[[name]] <- NULL
    testthat::expect_error(.turnbull_em(bad), "complete structure")
  }
  bad <- x; bad$extra <- 1
  testthat::expect_error(.turnbull_em(bad), "complete structure")
  bad <- x; dim(bad) <- c(2, 4)
  testthat::expect_error(.turnbull_em(bad), "complete structure")
  for (v in list(c(1.9, 2.9), c("1", "2"), c(1, 2), matrix(1:2),
                 c(1L, 1L), c(NA_integer_, 2L), 2:1)) {
    bad <- x; bad$regions <- v
    testthat::expect_error(.turnbull_em(bad), "regions")
  }
  for (v in list(c(1, 2), c(1L, 1L), c(0L, 2L), 2:1, matrix(1:2),
                 c(NA_integer_, 2L), 1L, c("a", "b"))) {
    bad <- x; bad$rows <- v
    testthat::expect_error(.turnbull_em(bad), "rows")
  }
  for (v in list(c("a", "a"), c(NA, "b"), matrix(c("a", "b")),
                 c(TRUE, FALSE), factor(c("a", "b")), 1+1i, "a")) {
    bad <- x; bad$ids <- v
    testthat::expect_error(.turnbull_em(bad), "ids")
  }
  for (v in list(c(1, 0), c(1, -1), c(1, Inf), c(1, NA), matrix(c(1, 2)),
                 c(1+1i, 2), c("1", "2"), 1, as.Date(c("2020-01-01", "2020-01-02")))) {
    bad <- x; bad$weights <- v
    testthat::expect_error(.turnbull_em(bad), "weights")
  }
  for (field in c("nnz", "density")) for (v in list(NA, Inf, -1, 99, "2", matrix(2))) {
    bad <- x; bad[[field]] <- v
    testthat::expect_error(.turnbull_em(bad), field)
  }
  bad <- x; bad$representation <- "sparse"
  testthat::expect_error(.turnbull_em(bad), "representation")
  for (A in list(matrix(TRUE, 2, 2), matrix(1+1i, 2, 2), array(1, c(2, 2, 1)))) {
    bad <- x; bad$A <- A
    testthat::expect_error(.turnbull_em(bad), "base numeric matrix")
  }
  testthat::expect_error(.turnbull_em(make_em_incidence(rbind(c(1, 1), c(0, 0)))), "Every incidence row")
  testthat::expect_error(.turnbull_em(make_em_incidence(cbind(c(1, 1), c(0, 0)))), "Every incidence column")
  testthat::expect_error(.turnbull_em(make_em_incidence(matrix(numeric(), 0, 1))), "positive dimensions")
})

testthat::test_that("dense execution is independent of optional Matrix and sparse stays sparse", {
  isolated <- new.env(parent = baseenv())
  for (name in c(".turnbull_em", ".turnbull_em_check_controls", ".turnbull_em_real_vector")) {
    helper <- asNamespace("SurvIC")[[name]]
    environment(helper) <- isolated
    isolated[[name]] <- helper
  }
  f <- isolated$.turnbull_em
  isolated$requireNamespace <- function(...) stop("Unexpected optional dependency")
  testthat::expect_equal(f(make_em_incidence(diag(2)))$mass, c(.5, .5))
  testthat::skip_if_not_installed("Matrix")
  A <- Matrix::sparseMatrix(i = 1:2000, j = 1:2000, x = 1, dims = c(2000, 2000))
  testthat::expect_error(f(make_em_incidence(A)), "Unexpected optional dependency")
  isolated$requireNamespace <- function(...) FALSE
  testthat::expect_error(f(make_em_incidence(A)), "optional.*Matrix")
  isolated$requireNamespace <- base::requireNamespace
  isolated$as.matrix <- isolated$as.vector <- function(...) stop("Sparse densification")
  testthat::expect_equal(f(make_em_incidence(A))$mass, rep(1/2000, 2000))
})

testthat::test_that("invalid scalar controls and initial vectors are rejected", {
  x <- make_em_incidence(diag(2))
  for (v in list(NULL, NA, NaN, Inf, 0, -1, 1, 1+1i, "0.1", c(.1, .2), matrix(.1))) {
    testthat::expect_error(.turnbull_em(x, tol = v), "tol")
  }
  for (v in list(NULL, NA, Inf, 0, -1, .5, 1+1i, "2", c(1, 2), matrix(2), 2^31)) {
    testthat::expect_error(.turnbull_em(x, maxit = v), "maxit")
  }
  for (v in list(NULL, NA, 1, "TRUE", c(TRUE, FALSE), matrix(TRUE))) {
    testthat::expect_error(.turnbull_em(x, trace = v), "trace")
  }
  for (v in list(c(0, 0), c(-1, 1), c(NA, 1), c(Inf, 1), c(1+1i, 1),
                 matrix(c(1, 1)), 1, c("1", "1"))) {
    testthat::expect_error(.turnbull_em(x, init = v), "init")
  }
})

testthat::test_that("positive weight loss is rejected with original positions", {
  for (w in list(c(1e308, 1e-308), c(1, 1, .Machine$double.xmin * .Machine$double.eps))) {
    x <- make_em_incidence(diag(length(w)), w)
    x$rows <- as.integer(seq_along(w) * 3)
    testthat::expect_error(.turnbull_em(x), paste0("weights underflow.*positions: ", 3*length(w)))
  }
  f <- .turnbull_em(make_em_incidence(diag(3), rep(.Machine$double.xmax, 3)))
  testthat::expect_equal(f$mass, rep(1/3, 3))
  testthat::expect_identical(f$diagnostics$n_weights_underflowed, 0L)
  # Representable, extremely small positive weights are retained.
  f <- .turnbull_em(make_em_incidence(diag(2), c(1, 1e-300)))
  testthat::expect_gt(f$mass[2], 0)
  testthat::expect_equal(f$mass[2] / 1e-300, 1, tolerance = 1e-12)
  testthat::expect_true(f$converged)
})

testthat::test_that("positive initial mass loss is distinct from deliberate zeros", {
  A <- rbind(c(1, 0, 0), c(1, 1, 0), c(0, 1, 1), c(0, 0, 1))
  x <- make_em_incidence(A, c(1, 9, 9, 1))
  for (init in list(c(1e308, 1e-308, 1e308),
                    c(1, .Machine$double.xmin * .Machine$double.eps, 1))) {
    testthat::expect_error(.turnbull_em(x, init = init), "initial masses underflow.*Regions: 2")
  }
  f <- .turnbull_em(x, init = c(.5, 0, .5), maxit = 5)
  testthat::expect_identical(f$mass, c(.5, 0, .5))
  testthat::expect_equal(f$kkt_residual, .8)
  testthat::expect_false(f$converged)
  testthat::expect_identical(f$status, "maxit_reached")
  testthat::expect_equal(.turnbull_em(x)$mass, c(.1, .8, .1), tolerance = 1e-7)
})

testthat::test_that("posterior update handles both ratio and summed score overflow", {
  testthat::skip_if_not_installed("Matrix")
  cases <- list(list(A = diag(2), init = c(1e-320, 1), target = c(.5, .5)),
                list(A = rbind(c(1, 0), c(1, 0), c(0, 1)),
                     init = c(3e-309, 1), target = c(2/3, 1/3)))
  for (z in cases) for (sparse in c(FALSE, TRUE)) {
    A <- z$A
    if (sparse) {
      ij <- which(A == 1, arr.ind = TRUE)
      A <- Matrix::sparseMatrix(i = ij[, 1], j = ij[, 2], x = 1, dims = dim(A))
    }
    f <- .turnbull_em(make_em_incidence(A), init = z$init, trace = TRUE)
    testthat::expect_equal(f$mass, z$target, tolerance = 1e-14)
    testthat::expect_true(f$converged)
    testthat::expect_identical(f$iterations, 1L)
    testthat::expect_identical(f$history$kkt_residual[1], Inf)
    testthat::expect_identical(f$diagnostics$n_score_overflows, 1L)
    testthat::expect_identical(f$diagnostics$n_posterior_updates, 1L)
    testthat::expect_true(f$diagnostics$gradient_finite)
    testthat::expect_false(anyNA(f$gradient))
    testthat::expect_false(f$diagnostics$loglik_monotonicity_warning)
  }
})

testthat::test_that("slow boundary sequence and history growth match analytic formulas", {
  x <- .ic_validate(c(1, 0, 1, 3), c(1, 2, 3, 3))
  a <- .ic_incidence(x, .ic_support(x), "dense")
  k <- 2200L # crosses two history capacity boundaries
  f <- .turnbull_em(a, tol = 1e-12, maxit = k, trace = TRUE)
  g <- .turnbull_em(a, tol = 1e-12, maxit = k, trace = FALSE)
  testthat::expect_equal(f$mass[2], 1/(k+3), tolerance = 1e-12)
  # max(g)-1 subtracts numbers near one: use an absolute error bound.
  testthat::expect_lt(abs(f$kkt_residual - 1/((k+3)^2-1)), 1e-12)
  testthat::expect_false(f$converged)
  testthat::expect_identical(f$status, "maxit_reached")
  testthat::expect_identical(f$iterations, k)
  testthat::expect_identical(f$history$iteration, 0:k)
  testthat::expect_true(all(diff(f$history$loglik) >= -1e-12))
  testthat::expect_equal(f$history$loglik[k+1], f$loglik)
  testthat::expect_equal(f$history$kkt_residual[k+1], f$kkt_residual)
  testthat::expect_equal(f$history$mass_change[k+1], f$mass_change)
  testthat::expect_equal(f$history$loglik_change[k+1], f$loglik_change)
  testthat::expect_null(g$history)
  testthat::expect_identical(f$diagnostics, g$diagnostics)
  testthat::expect_false(g$diagnostics$loglik_monotonicity_warning)
  f$history <- NULL; g$history <- NULL
  testthat::expect_identical(f, g)
  f <- .turnbull_em(make_em_incidence(matrix(1, 2, 1)), trace = TRUE)
  testthat::expect_identical(f$iterations, 0L)
  testthat::expect_identical(f$history$iteration, 0L)
  testthat::expect_true(is.na(f$loglik_change) && is.na(f$mass_change))
})

# Numerical maximization on every simplex face, independent of the EM score.

testthat::test_that("40 independent E steps and weight rescalings agree", {
  set.seed(20261110)
  for (k in 1:40) {
    n <- sample(3:10, 1); m <- sample(2:5, 1)
    repeat {
      A <- matrix(rbinom(n*m, 1, .6), n, m)
      if (all(rowSums(A) > 0) && all(colSums(A) > 0)) break
    }
    w <- runif(n, .1, 5); p <- runif(m, .1, 5); p <- p/sum(p)
    expected <- numeric(m)
    for (i in seq_len(n)) {
      posterior <- A[i, ]*p; posterior <- posterior/sum(posterior)
      expected <- expected + w[i]/sum(w)*posterior
    }
    f <- .turnbull_em(make_em_incidence(A, w), init = p, maxit = 1, tol = 1e-14)
    testthat::expect_equal(f$mass, expected, tolerance = 1e-13)
    f <- .turnbull_em(make_em_incidence(A, w), tol = 1e-9, maxit = 5000)
    for (scale in c(1e-200, 1e200)) {
      g <- .turnbull_em(make_em_incidence(A, w*scale), tol = 1e-9, maxit = 5000)
      testthat::expect_equal(f$mass, g$mass, tolerance = 1e-10)
      # The normalized likelihood can be near zero under both scalings.
      absolute_error_bound <- 1e-14 + 1e-12 * max(abs(f$loglik), abs(g$loglik))
      testthat::expect_lte(abs(f$loglik - g$loglik), absolute_error_bound)
    }
    testthat::expect_identical(f$converged, f$kkt_residual <= 1e-9)
    if (!f$converged) testthat::expect_identical(f$status, "maxit_reached")
  }
})

testthat::test_that("random dense and sparse trajectories agree", {
  testthat::skip_if_not_installed("Matrix")
  for (a in em_simulated_cases()[1:40]) {
    ij <- which(a$A == 1, arr.ind = TRUE)
    S <- Matrix::sparseMatrix(i = ij[, 1], j = ij[, 2], x = 1, dims = dim(a$A))
    f <- .turnbull_em(a, tol = 1e-9, maxit = 5000)
    g <- .turnbull_em(make_em_incidence(S, a$weights), tol = 1e-9, maxit = 5000)
    testthat::expect_equal(f$mass, g$mass, tolerance = 1e-10)
    testthat::expect_equal(f$loglik, g$loglik, tolerance = 1e-12)
    testthat::expect_equal(f$gradient, g$gradient, tolerance = 1e-10)
    testthat::expect_identical(f$converged, g$converged)
  }
})

# Compare observation probabilities, not arbitrary representatives of intervals.
em_survival_reference <- function(L, R, w) {
  x <- .ic_validate(L, R, weights = w)
  x <- x[x$weight > 0, , drop = FALSE]
  a <- .ic_incidence(x, .ic_support(x), "dense")
  f <- .turnbull_em(a, tol = 1e-8, maxit = 20000L)
  y <- if (all(x$type %in% c("exact", "right"))) {
    survival::Surv(x$left, x$type == "exact")
  } else survival::Surv(x$left, x$right, type = "interval2")
  weights <- x$weight
  sf <- survival::survfit(y ~ 1, weights = weights, conf.type = "none",
                          se.fit = FALSE, timefix = FALSE)
  jumps <- -diff(c(1, sf$surv)); tail_mass <- sf$surv[length(sf$surv)]
  q <- numeric(nrow(x))
  for (i in seq_len(nrow(x))) {
    hit <- switch(x$type[i], exact = sf$time == x$left[i], left = sf$time <= x$right[i],
                  interval = sf$time > x$left[i] & sf$time <= x$right[i],
                  right = sf$time > x$left[i])
    q[i] <- sum(jumps[hit]) + if (x$type[i] == "right") tail_mass else 0
  }
  list(fit = f, q_reference = q, q_em = as.numeric(a$A %*% f$mass),
       reference_loglik = sum(weights/sum(weights)*log(q)))
}

testthat::test_that("13 compatible survival fits give consistent likelihoods", {
  testthat::skip_if_not_installed("survival")
  cases <- list(
    exact = list(L = c(1, 1, 2, 3), R = c(1, 1, 2, 3)),
    right = list(L = c(1, 2, 3, 4), R = c(1, Inf, 3, Inf)),
    overlap = list(L = c(1, 2, 4), R = c(3, 5, 6)),
    mixed = list(L = c(NA, 1, 2, 5), R = c(2, 1, 4, Inf)),
    left_interval = list(L = c(NA, NA, 2), R = c(1, 3, 4)))
  for (name in names(cases)) for (weighted in c(FALSE, TRUE)) {
    z <- cases[[name]]; w <- if (weighted) seq_along(z$L) else rep(1, length(z$L))
    r <- em_survival_reference(z$L, z$R, w)
    testthat::expect_true(r$fit$converged)
    testthat::expect_true(all(r$q_reference > 0))
    testthat::expect_gte(r$fit$loglik - r$reference_loglik, -1e-7)
    # Interval survfit uses a different convergence criterion: no false demand
    # for tight equality of masses, especially at slowly approached boundaries.
    if (name %in% c("exact", "right")) {
      testthat::expect_lt(max(abs(r$q_reference - r$q_em)), 1e-7)
    }
  }
  for (z in list(list(L = c(1, 0, 1, 3), R = c(1, 2, 3, 3), w = rep(1, 4)),
                 list(L = c(1, 2, 3), R = c(1, 2, Inf), w = c(1, 0, 1)),
                 list(L = c(1, 2, 3), R = rep(Inf, 3), w = rep(1, 3)))) {
    r <- em_survival_reference(z$L, z$R, z$w)
    testthat::expect_true(r$fit$converged)
    testthat::expect_true(all(r$q_reference > 0))
    testthat::expect_gte(r$fit$loglik - r$reference_loglik, -1e-7)
  }
})
