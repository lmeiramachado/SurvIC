ph_prediction_visits <- function(counts, cuts = seq_len(ncol(counts) - 1L)) {
  do.call(rbind, lapply(seq_len(nrow(counts)), function(g) {
    data.frame(left = rep(c(-Inf, cuts), counts[g, ]),
               right = rep(c(cuts, Inf), counts[g, ]), x = g - 1)
  }))
}

ph_prediction_fit <- function(d, time_origin = 0, ...) {
  .survic_ph(survival::Surv(left, right, type = "interval2") ~ x, d,
             time_origin = time_origin, ...)
}

test_that("PH prediction evaluates anchors and interpolates cumulative hazard", {
  d <- ph_prediction_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  fit <- ph_prediction_fit(d)
  what <- data.frame(x = c(1, 0, 0.5))
  times <- c(2, 0.5, 1, 1.5, 1, -1, 0, 5)
  step <- .ph_predict(fit, what, times)
  linear <- .ph_predict(fit, what, times, "linear")
  bounds <- .ph_predict(fit, what, times, "bounds")
  expect_identical(attr(step, "type"), "step")
  expect_identical(step$time, rep(times, 3L))
  expect_identical(step$time_index, rep(seq_along(times), 3L))
  expect_identical(step$profile_index, rep(1:3, each = length(times)))
  expect_identical(step$lower, linear$lower)
  expect_identical(step$upper, bounds$upper)
  expect_identical(step$identified, rep(c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE, FALSE, FALSE), 3L))
  expect_identical(attr(step, "diagnostics"), fit$diagnostics)
  expect_identical(which(!is.na(bounds$survival)), which(bounds$identified))
  expect_true(all(is.na(step$survival[step$time == 5])))
  expect_true(all(step$lower[step$time == 5] == 0))
  H <- fit$baseline$cumulative
  for (j in seq_len(nrow(what))) {
    i <- step$profile_index == j
    u <- exp(what$x[j] * fit$beta)
    expect_equal(step$survival[i], exp(-u * c(H[2], 0, H[1], H[1], H[1], 0, 0, NA)),
                 ignore_attr = TRUE, tolerance = 1e-14)
    expect_equal(linear$survival[i], exp(-u * c(H[2], H[1] / 2, H[1], mean(H), H[1], 0, 0, NA)),
                 ignore_attr = TRUE, tolerance = 1e-14)
    ordered <- order(times)
    for (field in c("survival", "lower", "upper")) {
      v <- linear[[field]][i][ordered]
      expect_true(all(diff(v[!is.na(v)]) <= 0))
      expect_true(all(v >= 0 & v <= 1, na.rm = TRUE))
    }
  }
  expect_true(all(linear$lower <= linear$survival & linear$survival <= linear$upper, na.rm = TRUE))
  expect_equal(nrow(.ph_predict(fit, what, numeric())), 0L)
  expect_equal(nrow(.ph_predict(fit, what[FALSE, , drop = FALSE], times)), 0L)
})

test_that("PH prediction respects unknown first gaps and absorbing cuts", {
  d <- data.frame(left = c(-Inf, 1, 1), right = c(1, 2, 3))
  f <- .survic_ph(survival::Surv(left, right, type = "interval2") ~ 1, d)
  q <- data.frame(row.names = "new")
  t <- c(-20, 1, 1.5, 2, 3, 10)
  step <- .ph_predict(f, q, t)
  linear <- .ph_predict(f, q, t, "linear")
  expect_equal(step$survival, c(1, 2 / 3, 2 / 3, 0, 0, 0), tolerance = 1e-6)
  expect_equal(linear$survival, c(NA, 2 / 3, NA, 0, 0, 0), tolerance = 1e-6)
  expect_equal(linear$lower, c(2 / 3, 2 / 3, 0, 0, 0, 0), tolerance = 1e-6)
  expect_identical(linear$value_status, c("undefined_representation", "evaluated",
    "undefined_representation", rep("evaluated", 3L)))
  expect_identical(linear$identified, c(FALSE, TRUE, FALSE, TRUE, TRUE, TRUE))

  huge <- .Machine$double.xmax
  expect_equal(.ph_time_fraction(c(-huge / 2, 0, huge / 2), rep(-huge, 3), rep(huge, 3)),
               c(0.25, 0.5, 0.75))
})

test_that("PH newdata reuses fitted contrasts and preserves training probabilities", {
  d <- ph_prediction_visits(rbind(c(8, 12), c(14, 6), c(11, 9)))
  d$treatment <- factor(c("Alpha", "Beta", "Gamma")[d$x + 1], levels = c("Beta", "Gamma", "Alpha"))
  contrasts(d$treatment) <- stats::contr.sum(3L)
  f <- .survic_ph(survival::Surv(left, right, type = "interval2") ~ treatment, d, 0)
  design <- model.matrix(~ treatment, d)[, -1L, drop = FALSE]
  new <- data.frame(treatment = factor(c("Gamma", "Alpha", "Beta")))
  contrasts(new$treatment) <- stats::contr.helmert(3L)
  p <- .ph_predict(f, new, 1)
  rows <- match(new$treatment, d$treatment)
  expected <- exp(-f$baseline$cumulative[1] * exp(drop(design[rows, , drop = FALSE] %*% f$beta)))
  expect_equal(p$survival, unname(expected), tolerance = 1e-14)
  trained <- .ph_predict(f, d, 1)
  expect_equal(ifelse(d$left == -Inf, 1 - trained$survival, trained$survival),
               unname(exp(f$log_probability)), tolerance = 1e-14)
  expect_error(.ph_predict(f, data.frame(treatment = "Other"), 1), "unknown factor level")
  expect_error(.ph_predict(f, data.frame(treatment = NA_character_), 1), "Profile rows: 1")
  expect_error(.ph_predict(f, data.frame(treatment = 1), 1), "category labels")
  expect_error(.ph_predict(f, data.frame(category = "Beta"), 1), "missing a fitted predictor")
  expect_error(.ph_predict(f, new, Inf), "finite numeric vector")

  g <- ph_prediction_fit(d)
  expect_error(.ph_predict(g, data.frame(x = "1"), 1), "fitted with type")
  expect_error(.ph_predict(g, data.frame(x = Inf), 1), "infinite values in newdata")
})

test_that("PH prediction is stable in extreme original covariate units", {
  d <- ph_prediction_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  q <- data.frame(x = c(0, 0.25, 1, 1.5))
  times <- c(1, 1.5, 2)
  reference <- .ph_predict(ph_prediction_fit(d), q, times, "linear")
  for (scale in c(1e-290, 1e290)) {
    scaled <- transform(d, x = (x + 3) * scale)
    f <- ph_prediction_fit(scaled)
    got <- .ph_predict(f, transform(q, x = (x + 3) * scale), times, "linear")
    expect_equal(got$survival, reference$survival, tolerance = 5e-7)
    expect_equal(f$beta * scale, c(x = 0.691553207219), tolerance = 5e-7)
    eta <- drop(as.matrix(transform(q, x = (x + 3) * scale)) %*% f$beta)
    expect_equal(got$survival[got$time == 2], exp(-f$baseline$cumulative[2] * exp(eta)),
                 tolerance = 1e-13)
  }
})

test_that("PH predictions retain nonregular fit and numerical diagnostics", {
  separated <- ph_prediction_visits(rbind(c(5, 0), c(0, 5)))
  f <- ph_prediction_fit(separated)
  q <- data.frame(x = c(0, 1))
  p <- .ph_predict(f, q, 1)
  expect_identical(p$status, rep("separation_complete", 2))
  expect_identical(p$value_status, rep("unavailable_fit", 2))
  expect_true(all(is.na(p[c("survival", "lower", "upper", "identified")])))
  expect_identical(attr(p, "diagnostics"), f$diagnostics)

  d <- ph_prediction_visits(rbind(c(6, 5, 9), c(10, 6, 4)))
  d$x <- rep(c(0, 1, -1, 2, -2), length.out = nrow(d))
  d$near <- d$x + 1e-6 * rep(0:1, each = 20)
  fit <- .survic_ph(survival::Surv(left, right, type = "interval2") ~ x + near, d, 0)
  got <- .ph_predict(fit, d[1:2, ], 1)
  expect_identical(got$identification_status, rep("weak_identification", 2))
  expect_true(all(is.finite(got$survival)))
  eta <- drop(as.matrix(d[1:2, c("x", "near")]) %*% fit$beta)
  expect_equal(got$survival, unname(exp(-fit$baseline$cumulative[1] * exp(eta))), tolerance = 1e-9)
  failed <- .ph_predict(fit, data.frame(x = .Machine$double.xmax, near = 0), 1)
  expect_identical(failed$value_status, "numerical_unresolved")
  expect_true(is.na(failed$identified))

  difficult <- data.frame(left = c(-Inf, 1, 2, 1, 2, 3), right = c(1, 2, 3, 3, Inf, Inf),
                         x = c(-1, -0.5, 0, 1, 2, 0.3))
  stopped <- ph_prediction_fit(difficult, maxit = 1L)
  expect_identical(stopped$diagnostics$optimizer_status, "maxit")
  expect_identical(.ph_predict(stopped, q, 1)$value_status, rep("unavailable_fit", 2))

  unidentified <- ph_prediction_fit(data.frame(left = 1:4, right = Inf, x = c(0, 1, 0, 1)))
  p <- .ph_predict(unidentified, q, 1)
  expect_identical(p$identification_status, rep("not_identified", 2))
  expect_true(all(is.na(p$survival)))
})
