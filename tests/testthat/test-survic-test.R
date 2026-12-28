sun_four <- function() {
  data.frame(L = c(-Inf, -Inf, 1, 2), R = c(1, 1, 2, Inf),
             group = c("A", "A", "B", "B"))
}

testthat::test_that("Sun reproduces the four-observation exact result", {
  testthat::skip_if_not_installed("survival")
  d <- sun_four()
  z <- sun_fit(d, representation = "dense")
  testthat::expect_identical(z$status, "ok")
  testthat::expect_identical(z$fit$mass, c(0.5, 0.25, 0.25))
  testthat::expect_identical(z$scores, c(0.5, 0.5, 0, -1))
  testthat::expect_identical(z$regions$unbounded, c(TRUE, FALSE, TRUE))
  testthat::expect_equal(z$groups$score_sum, c(1, -1), tolerance = 1e-15)
  testthat::expect_equal(z$statistic, 2, tolerance = 1e-15)
  testthat::expect_identical(z$exceedances, 2)
  testthat::expect_identical(z$permutations, 6)
  testthat::expect_identical(z$p.value, 1/3)
  testthat::expect_identical(z$fit$iterations, 1L)
  testthat::expect_identical(z$fit$kkt_residual, 0)
  at_zero <- sun_fit(d, time_origin = 0)
  testthat::expect_identical(at_zero$scores, z$scores)
  testthat::expect_identical(at_zero$regions$left[1L], 0)
  testthat::expect_true(at_zero$regions$left_closed[1L])
  testthat::expect_true("survic_test" %in% getNamespaceExports("SurvIC"))
})

testthat::test_that("global test covers unequal sizes, k samples and label invariance", {
  testthat::skip_if_not_installed("survival")
  d <- sun_four()
  d$group <- factor(c("A", "A", "B", "C"), levels = c("unused", "B", "A", "C"))
  z <- sun_fit(d)
  testthat::expect_identical(z$groups$group, c("B", "A", "C"))
  testthat::expect_identical(z$groups$n, c(1L, 2L, 1L))
  testthat::expect_equal(z$statistic, 3, tolerance = 1e-15)
  testthat::expect_identical(z$permutations, 12)
  testthat::expect_identical(z$exceedances, 2)
  testthat::expect_identical(z$p.value, 1/6)
  at <- c(4L, 1L, 3L, 2L)
  swapped <- d[at, ]
  swapped$group <- c(A = "last", B = "first", C = "middle")[as.character(swapped$group)]
  z2 <- sun_fit(swapped)
  testthat::expect_identical(z2$scores, z$scores[at])
  testthat::expect_equal(z2$statistic, z$statistic, tolerance = 1e-15)
  testthat::expect_identical(z2$p.value, z$p.value)

  balanced <- data.frame(L = rep(1:3, each = 2), R = rep(1:3, each = 2),
                         group = rep(c("A", "B", "C"), each = 2))
  z3 <- sun_fit(balanced)
  testthat::expect_equal(z3$scores, rep(c(2/3, 1/6, -5/6), each = 2), tolerance = 1e-15)
  testthat::expect_equal(z3$statistic, 5, tolerance = 1e-15)
  testthat::expect_identical(z3$permutations, 90)
  testthat::expect_identical(z3$p.value, 6/90)
})

testthat::test_that("rational scores and tied exact tails match independent enumeration", {
  testthat::skip_if_not_installed("survival")
  d <- sun_rational()
  z <- sun_fit(d)
  numerator <- c(50, 22, 36, 36, -48, -13, -83)
  possible <- utils::combn(7L, 3L, function(i) sum(numerator[i]))
  observed <- sum(numerator[d$group == 1])
  testthat::expect_equal(z$fit$mass, c(2/7, 2/7, 3/14, 3/14), tolerance = 1e-15)
  testthat::expect_equal(z$scores, numerator/70, tolerance = 1e-15)
  testthat::expect_identical(sum(possible == observed), 2L)
  testthat::expect_identical(z$p.value, mean(abs(possible) >= abs(observed)))
  testthat::expect_identical(z$p.value, 16/35)
  testthat::expect_identical(z$diagnostics$tie_tolerance, 0)
  testthat::expect_identical(z$certification$status, "certified")
  testthat::expect_identical(z$certification$mass, list(num = c(4, 4, 3, 3), den = 14))
  testthat::expect_identical(z$certification$scores, list(num = numerator, den = 70))
  x <- .ic_validate(d$L, d$R)
  support <- .ic_support(x)
  A <- .ic_incidence(x, support, "dense")$A
  testthat::expect_identical(qr(A)$rank, ncol(A))
})

testthat::test_that("right censoring tied to events uses the inclusive risk set", {
  testthat::skip_if_not_installed("survival")
  time <- c(1, 1, 1, 2, 3, 3, 4)
  event <- c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE)
  g <- factor(c("A", "B", "B", "A", "B", "B", "A"))
  d <- data.frame(L = time, R = ifelse(event, time, Inf), group = g)
  z <- sun_fit(d, tol = 1e-14)
  # Independent counts at each observed failure, including censors tied there.
  failure <- sort(unique(time[event]))
  observed <- vapply(failure, function(t) sum(event & time == t), integer(1))
  risk <- vapply(failure, function(t) sum(time >= t), integer(1))
  reference_scores <- as.numeric(event) - vapply(time, function(t)
    sum((observed/risk)[failure <= t]), numeric(1))
  reference <- survival::survdiff(survival::Surv(time, event) ~ g)
  testthat::expect_equal(z$scores, reference_scores, tolerance = 1e-13)
  testthat::expect_equal(z$groups$score_sum, unname(reference$obs - reference$exp),
                         tolerance = 1e-13)
  testthat::expect_true(any(is.infinite(z$regions$right)))
  testthat::expect_equal(sum(z$scores), 0, tolerance = 1e-13)

  # Everyone remaining fails at the last finite time, so there is no tail mass.
  take <- time < 3 | event
  finite <- sun_fit(d[take, ], tol = 1e-14)
  testthat::expect_false(any(is.infinite(finite$regions$right)))
  testthat::expect_true(all(is.finite(finite$scores)))
})

testthat::test_that("zero, subnormal and mixed masses are handled without unsafe products", {
  testthat::skip_if_not_installed("Matrix")
  x <- .ic_validate(c(1, 0, 1, 3), c(1, 2, 3, 3))
  support <- .ic_support(x)
  dense <- .ic_incidence(x, support, "dense")
  sparse <- .ic_incidence(x, support, "sparse")
  for (p in list(c(.5, 0, .5), c(.4, .2, .4))) {
    a <- .survic_sun_scores(dense, p)
    b <- .survic_sun_scores(sparse, p)
    s <- c(1, 1 - cumsum(p))
    H <- c(0, cumsum(p/s[-length(s)]))
    # Equation (7) using the two boundaries of each contiguous compatible set.
    ref <- apply(dense$A, 1, function(row) {
      j <- which(row != 0)
      lo <- min(j)
      hi <- max(j) + 1L
      (-s[lo]*H[lo] + s[hi]*H[hi]) / (s[lo] - s[hi])
    })
    testthat::expect_null(a$issue)
    testthat::expect_identical(a, b)
    testthat::expect_equal(a$scores, ref, tolerance = 1e-14)
  }
  z <- .survic_sun_scores(dense, c(0, 1, 0))
  testthat::expect_match(z$issue, "observation probability")
  testthat::expect_identical(z$bad_rows, c(1L, 4L))
  testthat::expect_true(all(is.na(z$scores)))
  testthat::expect_match(.survic_sun_scores(dense, c(.5, -.1, .6))$issue, "Invalid regional")
  tiny <- .Machine$double.xmin * .Machine$double.eps
  points <- .ic_validate(1:3, 1:3)
  ps <- .ic_support(points)
  for (format in c("dense", "sparse")) {
    incidence <- .ic_incidence(points, ps, format)
    z <- .survic_sun_scores(incidence, c(1, tiny, tiny))
    testthat::expect_identical(z$scores, c(2 * tiny, -.5, -1.5))
    z <- .survic_sun_scores(incidence, c(tiny, .5, .5))
    testthat::expect_identical(z$scores, c(1, .5, -.5))
  }
})

testthat::test_that("dense and sparse pipeline results agree with all censoring types", {
  testthat::skip_if_not_installed("survival")
  testthat::skip_if_not_installed("Matrix")
  d <- data.frame(L = c(-Inf, -Inf, 1, 0, 2, 4), R = c(1, 3, 3, 4, 2, Inf),
                  group = c("A", "B", "C", "B", "C", "A"))
  fit_d <- sun_fit(d, representation = "dense")
  fit_s <- sun_fit(d, representation = "sparse")
  testthat::expect_identical(fit_d$status, "ok")
  testthat::expect_identical(fit_s$diagnostics$representation, "sparse")
  testthat::expect_identical(fit_d$regions, fit_s$regions)
  testthat::expect_equal(fit_d$fit$mass, fit_s$fit$mass, tolerance = 1e-13)
  testthat::expect_equal(fit_d$scores, fit_s$scores, tolerance = 1e-13)
  testthat::expect_equal(fit_d$statistic, fit_s$statistic, tolerance = 1e-13)
  testthat::expect_identical(fit_d$p.value, fit_s$p.value)
})

testthat::test_that("degenerate data and nonconvergence have different statuses", {
  testthat::skip_if_not_installed("survival")
  all_right <- data.frame(L = 1:4, R = Inf, group = c(TRUE, TRUE, FALSE, FALSE))
  z <- sun_fit(all_right)
  testthat::expect_identical(z$status, "no_contrast")
  testthat::expect_identical(z$p.value, 1)
  testthat::expect_identical(z$statistic, 0)
  testthat::expect_identical(z$permutations, 0)
  testthat::expect_identical(z$scores, rep(0, 4))

  d <- data.frame(L = c(1, 0, 1, 3), R = c(1, 2, 3, 3),
                  group = c("A", "B", "A", "B"))
  incomplete <- sun_fit(d, maxit = 1L, calibration = "permutation", seed = 3L)
  testthat::expect_identical(incomplete$status, "fit_not_converged")
  testthat::expect_false(incomplete$fit$converged)
  testthat::expect_gt(incomplete$fit$kkt_residual, 1e-8)
  testthat::expect_identical(incomplete$p.value, NA_real_)
  testthat::expect_identical(incomplete$permutations, 0)
})

testthat::test_that("Monte Carlo uses the add-one tail, reproducible draws and RNG scope", {
  testthat::skip_if_not_installed("survival")
  d <- sun_four()
  check_rng <- function() {
    saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if (had_seed) on.exit(assign(".Random.seed", saved, envir = .GlobalEnv))
    else on.exit(rm(list = intersect(ls(.GlobalEnv, all.names = TRUE), ".Random.seed"),
                    envir = .GlobalEnv))
    set.seed(65L)
    before <- get(".Random.seed", envir = .GlobalEnv)
    a <- sun_fit(d, calibration = "permutation", n_perm = 240L, seed = 81L)
    testthat::expect_identical(get(".Random.seed", envir = .GlobalEnv), before)
    b <- sun_fit(d, calibration = "permutation", n_perm = 240L, seed = 81L)
    enumerated <- sun_fit(d)
    testthat::expect_identical(a$fit, enumerated$fit)
    testthat::expect_identical(a$scores, enumerated$scores)
    testthat::expect_identical(a$exceedances, b$exceedances)
    testthat::expect_identical(a$p.value, (1 + a$exceedances) / 241)
    testthat::expect_identical(a$permutations, 240)
    testthat::expect_identical(a$monte_carlo$confidence_level, 0.95)
    testthat::expect_equal(a$monte_carlo$conf.int,
      as.numeric(stats::binom.test(a$exceedances, 240L)$conf.int), tolerance = 1e-14)
    set.seed(81L)
    ref <- replicate(240L, {
      idx <- sample.int(4L)[1:2]
      abs(sum(c(.5, .5, 0, -1)[idx])) >= 1
    })
    testthat::expect_identical(a$exceedances, as.double(sum(ref)))
    rm(".Random.seed", envir = .GlobalEnv)
    invisible(sun_fit(d, calibration = "permutation", n_perm = 2L, seed = 28L))
    testthat::expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  }
  check_rng()
})

testthat::test_that("invalid inputs and excessive enumeration are rejected", {
  testthat::skip_if_not_installed("survival")
  d <- sun_four()
  testthat::expect_error(sun_fit(d, method = "unknown"), "must be 'logrank'")
  testthat::expect_error(sun_fit(d, calibration = "asymptotic"), "arg")
  testthat::expect_error(sun_fit(d, calibration = "permutation", n_perm = 0), "positive integer")
  testthat::expect_error(sun_fit(d, seed = 1.5), "one integer")
  testthat::expect_error(sun_fit(d, maxit = 0), "maxit")
  testthat::expect_error(sun_fit(transform(d, group = 1:4)), "convert numeric")
  testthat::expect_error(sun_fit(transform(d, group = c("A", NA, "A", "B")), na.action = na.fail),
                         "Missing categories")
  testthat::expect_error(sun_fit(transform(d, group = "A")), "At least two observed groups")
  testthat::expect_error(survic_test(L ~ group, d), "Surv matrix")
  testthat::expect_error(survic_test(L ~ factor(group), d), "Surv matrix")
  big <- d[rep(1:4, 15), ]
  testthat::expect_error(sun_fit(big), "Exact enumeration exceeds")
  large_n <- data.frame(L = rep(1, 4000), R = rep(2, 4000),
                        group = c("A", rep("B", 3999)))
  testthat::expect_error(sun_fit(large_n), "10,000,000 row assignments")
})
