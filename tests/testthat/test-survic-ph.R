ph_test_visits <- function(counts, cuts = list(c(1, 2), c(1, 2))) {
  do.call(rbind, lapply(seq_len(nrow(counts)), function(g) {
    data.frame(left = rep(c(-Inf, cuts[[g]]), counts[g, ]),
               right = rep(c(cuts[[g]], Inf), counts[g, ]),
               group = g - 1L)
  }))
}

test_that("PH prepares aligned interval data and removes the intercept only", {
  d <- ph_test_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  d$treatment <- factor(ifelse(d$group == 0, "A", "B"), levels = c("A", "B", "unused"))
  p <- .ph_problem(d$left, d$right, as.matrix(d["group"]), time_origin = 0)
  expect_identical(sort(unique(p$data$type)), c("interval", "left", "right"))
  expect_identical(p$knots, c(1, 2))
  expect_identical(p$data$id, seq_len(nrow(d)))
  expect_error(.ph_problem(1, 1, matrix(0, 1L)), "Exact events")
  expect_error(.ph_problem(d$left, d$right, matrix(1, nrow(d))), "constant")
  z <- as.matrix(d["group"])
  expect_error(.ph_problem(d$left, d$right, cbind(a = z[, 1], b = 1 - z[, 1])), "constant")
  expect_error(.ph_problem(d$left, d$right, z[-1, , drop = FALSE]), "aligned")
  expect_error(.ph_problem(d$left, d$right, cbind(z, z)), "unique")
  expect_error(.ph_problem(d$left, d$right, cbind(a = z[, 1], b = z[, 1])), "rank deficient")
  expect_error(.ph_fit(p, increments = c(0, 0)), "zero_interval_probability")
  expect_false(".survic_ph" %in% getNamespaceExports("SurvIC"))
  expect_true("survic_ph" %in% getNamespaceExports("SurvIC"))
})

test_that("the internal formula path keeps coding and refuses omitted rows", {
  skip_if_not_installed("survival")
  d <- ph_test_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  d$treatment <- factor(ifelse(d$group == 0, "A", "B"), levels = c("A", "B", "unused"))
  y <- survival::Surv(d$left, d$right, type = "interval2")
  d$response <- y
  f <- .survic_ph(response ~ treatment, d, 0)
  direct <- .ph_fit(.ph_problem(d$left, d$right, as.matrix(d["group"]), 0))
  expect_s3_class(f, "survic_ph")
  expect_identical(names(f$beta), "treatmentB")
  expect_identical(f$model$levels$treatment, c("A", "B"))
  expect_identical(unname(f$beta), unname(direct$beta))
  expect_identical(unname(f$log_probability), unname(direct$log_probability))
  expect_error(.survic_ph(response ~ 0 + treatment, d), "constant")
  d$log_group <- log(d$group + 1)
  expect_identical(.survic_ph(response ~ log(group + 1), d)$log_probability,
                   .survic_ph(response ~ log_group, d)$log_probability)
  expect_error(.survic_ph(response ~ ., d), "explicitly")
  expect_error(.survic_ph(response ~ stats::offset(group), d), "Offsets")
  d$treatment[1L] <- NA
  expect_error(.survic_ph(response ~ treatment, d), "[Mm]issing")
  expect_error(.ph_problem(survival::Surv(1:3, 2:4, c(0, 1, 1)), z = matrix(1:3)),
               "Only Surv")
})

test_that("PH likelihood and gradients match standalone probability calculations", {
  left <- c(-Inf, 1, 2, 1, 2, 3)
  right <- c(1, 2, 3, 3, Inf, Inf)
  z <- cbind(x = c(-1, -0.5, 0, 1, 2, 0.3), group = c(0, 0, 1, 1, 0, 1))
  p <- .ph_problem(left, right, z)
  pars <- c(.3, .2, .5, .25, -.45)
  probability <- function(b) {
    times <- c(-Inf, 1:3, Inf)
    H <- c(0, cumsum(b[1:3]), Inf)
    risk <- drop(exp(z %*% b[4:5]))
    exp(-risk * H[match(left, times)]) - exp(-risk * H[match(right, times)])
  }
  ev <- .ph_likelihood(p, pars[1:3], pars[4:5])
  expect_equal(exp(ev$log_probability), probability(pars), tolerance = 1e-14)
  expect_equal(ev$loglik, sum(log(probability(pars))), tolerance = 1e-14)
  finite_difference <- vapply(seq_along(pars), function(j) {
    e <- 1e-6 * diag(length(pars))[, j]
    (sum(log(probability(pars + e))) - sum(log(probability(pars - e)))) / 2e-6
  }, 0)
  expect_equal(c(ev$gradient_base, unname(ev$gradient_beta)), finite_difference, tolerance = 1e-8)

  # Reference from the validated refined prototype on a regular dataset.
  d <- ph_test_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  f <- .ph_fit(.ph_problem(d$left, d$right, as.matrix(d["group"]), time_origin = 0))
  expect_equal(unname(f$beta), 0.69155317104, tolerance = 3e-7)
  expect_equal(f$loglik, -41.9381635834, tolerance = 1e-11)
  expect_true(f$converged)
  expect_lt(f$kkt_residual, 1e-6)
  expect_lt(f$beta_residual, 1e-6)
  expect_true(all(diff(f$history$loglik) >= 0))
  expect_identical(f$diagnostics$optimizer_status, "converged")
  stopped <- .ph_fit(p, maxit = 1L)
  expect_false(stopped$converged)
  expect_identical(stopped$diagnostics$optimizer_status, "maxit")
})

test_that("PH stable probabilities handle subnormal increments and certified gains", {
  p <- .ph_problem(c(1, 2), c(2, Inf), matrix(numeric(), 2L, 0L))
  tiny <- .Machine$double.xmin * .Machine$double.eps
  ev <- .ph_likelihood(p, c(1, tiny), numeric(), gradient = FALSE)
  expect_equal(ev$log_probability, c(log(tiny) - 1, -1))
  expect_identical(.ph_likelihood(p, c(1, tiny), numeric())$status, "nonfinite_gradient")
  expect_identical(.ph_likelihood(p, c(1, 0), numeric())$status, "zero_interval_probability")
  p <- .ph_problem(c(-Inf, 1), c(1, Inf), matrix(numeric(), 2L, 0L))
  bound <- .ph_base_gain_bound(p, 0.3, 0.4, numeric())
  expect_gt(bound, 0)
  ll <- function(h) log(-expm1(-h)) - h
  expect_lte(bound, ll(0.4) - ll(0.3))
  expect_lt(.ph_base_gain_bound(p, 0.4, 0.3, numeric()), 0)
  expect_true(is.na(.ph_base_gain_bound(p, 0.4, 0, numeric())))
})

test_that("PH reverses both the coefficients and the cumulative baseline", {
  d <- ph_test_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  unit <- as.matrix(d["group"])
  scale <- 1e-9
  x <- (3 + unit) * scale
  reference <- .ph_fit(.ph_problem(d$left, d$right, unit, 0))
  p <- .ph_problem(d$left, d$right, x, 0)
  f <- .ph_fit(p)
  expect_true(f$converged)
  expect_equal(unname(f$scaling$center), 3.5 * scale)
  expect_equal(unname(f$beta) * scale, unname(reference$beta), tolerance = 5e-7)
  expect_equal(f$baseline$cumulative * exp(3 * scale * f$beta[1L]),
               reference$baseline$cumulative, tolerance = 5e-7)
  check <- .ph_likelihood(p, f$baseline$increment, f$beta)
  expect_equal(check$log_probability, f$log_probability, tolerance = 1e-14)
  expect_equal(check$loglik, f$loglik, tolerance = 1e-14)
  q <- .ph_survival(f, c(1, 2), matrix(c(3, 4) * scale, ncol = 1L))
  r <- .ph_survival(reference, c(1, 2), matrix(c(0, 1), ncol = 1L))
  expect_equal(q$survival, r$survival, tolerance = 5e-7)
  expect_true(is.list(f$original_gradient))
})

test_that("internal PH survival distinguishes anchors, gaps and tails", {
  p <- .ph_problem(c(-Inf, 1, 1), c(1, 2, 3), matrix(numeric(), 3L, 0L), 0)
  f <- .ph_fit(p)
  t <- c(2, -1, 0, 1, 1.5, 1, 10)
  z <- matrix(numeric(), 1L, 0L)
  s <- .ph_survival(f, t, z)
  expect_identical(s$time, t)
  expect_identical(s$identified, c(TRUE, TRUE, FALSE, TRUE, FALSE, TRUE, TRUE))
  expect_equal(s$survival, c(0, 1, NA, 2/3, NA, 2/3, 0), tolerance = 1e-6)
  expect_equal(s$lower, c(0, 1, 2/3, 2/3, 0, 2/3, 0), tolerance = 1e-6)
  expect_equal(s$upper, c(0, 1, 1, 2/3, 2/3, 2/3, 0), tolerance = 1e-6)
  expect_identical(attr(s, "fit_status"), f$status)
  expect_equal(nrow(.ph_survival(f, numeric(), z)), 0L)
  expect_error(.ph_survival(f, Inf, z), "finite numeric vector")
  f <- .ph_fit(.ph_problem(c(-Inf, 1), c(1, Inf), matrix(numeric(), 2L, 0L)))
  s <- .ph_survival(f, 2, z)
  expect_false(s$identified)
  expect_equal(s$lower, 0)
  expect_equal(s$upper, 0.5, tolerance = 1e-6)
})

test_that("separation requires evidence beyond the numerical score rank", {
  x <- rbind(c(2, -1), c(-1, 2), c(-2, 1), c(1, -2))
  for (partial in c(FALSE, TRUE)) {
    z <- if (partial) rbind(x, c(0, 0), c(0, 0)) else x
    event <- c(TRUE, TRUE, FALSE, FALSE, if (partial) c(TRUE, FALSE))
    p <- .ph_problem(ifelse(event, -Inf, 1), ifelse(event, 1, Inf), z)
    f <- .ph_fit(p)
    expect_identical(f$status, if (partial) "separation_partial" else "separation_complete")
    expect_false(f$converged)
    expect_identical(f$diagnostics$identification$direction, c(1, 1))
    expect_identical(f$diagnostics$identification$evidence, "monotone_likelihood_direction")
  }
  # Real window at (1,2], with an invariant risk while the two-dimensional
  # contrast strictly improves the other observations.
  z <- rbind(x, c(1, -1), c(0, 0), c(0, 0))
  p <- .ph_problem(c(-Inf, -Inf, 1, 1, 1, 2, -Inf),
                   c(1, 1, Inf, Inf, 2, Inf, 1), z)
  expect_true(any(p$data$type == "interval" & !p$closed))
  f <- .ph_fit(p)
  expect_identical(f$status, "separation_unclassified")
  expect_false(f$converged)
  a <- .ph_likelihood(p, c(.5, .5), c(1, 1))
  b <- .ph_likelihood(p, c(.5, .5), c(2, 2))
  expect_gt(b$loglik, a$loglik)
  expect_equal(b$log_probability[5:7], a$log_probability[5:7])

  # One informative interval and only right censoring otherwise.
  p <- .ph_problem(c(1, rep(2, 4)), c(2, rep(Inf, 4)),
                   rbind(c(0, 0), c(-1, 2), c(2, -1), c(3, 0), c(0, 3)))
  f <- .ph_fit(p)
  expect_identical(f$status, "separation_unclassified")
  expect_false(f$converged)
  empty_events <- .ph_fit(.ph_problem(1:4, rep(Inf, 4), x))
  expect_identical(empty_events$status, "not_identified")
  expect_identical(empty_events$diagnostics$optimizer_status, "converged")
})

test_that("disjoint and partially overlapping inspection calendars differ", {
  counts <- rbind(c(6, 5, 9), c(14, 2, 4))
  disjoint <- ph_test_visits(counts, list(c(1, 2), c(3, 4)))
  p <- .ph_problem(disjoint$left, disjoint$right, as.matrix(disjoint["group"]))
  f <- .ph_fit(p)
  expect_identical(f$status, "not_identified")
  expect_identical(f$diagnostics$identification$evidence, "invariant_knotwise_hazard_rescaling")
  expect_false(f$converged)
  cumulative <- f$baseline$cumulative
  for (b in c(-0.2, 0.15)) {
    shifted <- diff(c(0, cumulative * exp(-c(0, 0, b, b))))
    expect_true(all(shifted > 0))
    ev <- .ph_likelihood(p, shifted, f$beta + b)
    expect_equal(ev$log_probability, f$log_probability, tolerance = 1e-14)
  }
  shared <- ph_test_visits(counts, list(c(1, 2), c(2, 4)))
  f <- .ph_fit(.ph_problem(shared$left, shared$right, as.matrix(shared["group"])))
  expect_true(f$converged)
  expect_equal(unname(f$beta), log(log(0.3) / log(0.45)), tolerance = 5e-7)
})

test_that("limited overlaps and near-collinearity retain conservative diagnostics", {
  counts <- 10 * rbind(c(6, 5, 9), c(14, 2, 4))
  d <- rbind(ph_test_visits(counts, list(c(1, 2), c(3, 4))),
             data.frame(left = c(-Inf, 1), right = c(1, Inf), group = 1))
  p <- .ph_problem(d$left, d$right, as.matrix(d["group"]))
  at_zero <- .ph_fit(p, beta = 0, fixed_beta = TRUE)
  at_point_one <- .ph_fit(p, beta = 0.1, fixed_beta = TRUE)
  expect_true(at_zero$converged && at_point_one$converged)
  profile <- function(beta) {
    risk <- exp(beta)
    # In the relevant range the group-1 later cuts and the conditional
    # second cut in group 0 can be set to their multinomial maxima.
    first <- stats::optimize(function(h) {
      60 * log(-expm1(-h)) - 140 * h + log(-expm1(-risk * h)) - risk * h
    }, c(0.01, 1), maximum = TRUE)
    expect_lt(first$maximum + log(14 / 9), -log(0.3) / risk)
    first$objective + 50 * log(5 / 14) + 90 * log(9 / 14) +
      sum(c(140, 20, 40) * log(c(0.7, 0.1, 0.2)))
  }
  expect_equal(at_zero$loglik, profile(0), tolerance = 1e-8)
  expect_equal(at_point_one$loglik, profile(0.1), tolerance = 1e-8)
  expect_lt(abs(at_zero$loglik - at_point_one$loglik), 0.1)
  expect_gt(abs(at_zero$loglik - at_point_one$loglik), 1e-4)
  f <- .ph_fit(p, maxit = 20L)
  expect_false(f$status %in% c("not_identified", "separation_complete", "separation_partial"))
  expect_true(all(is.finite(f$diagnostics$information$singular_values)))

  d <- ph_test_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  x <- rep(c(0, 1, -1, 2, -2), length.out = nrow(d))
  z <- cbind(x = x, near = x + 1e-6 * d$group)
  f <- .ph_fit(.ph_problem(d$left, d$right, z))
  expect_true(f$diagnostics$optimizer_converged)
  expect_identical(f$diagnostics$identification$status, "weak_identification")
  expect_false(f$converged)
})
