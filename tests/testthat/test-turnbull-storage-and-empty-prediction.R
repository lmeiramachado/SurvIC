test_that("weighted Turnbull fits and functionals agree across storage formats", {
  skip_if_not_installed("Matrix")
  d <- data.frame(left = rep(c(NA_real_, 2, 3, 5), 2),
                  right = rep(c(1, 2, 4, Inf), 2),
                  group = rep(c("A", "B"), each = 4),
                  weight = c(1, 2, 3.5, 4, 5, 6, 2.5, 8))
  formats <- c("dense", "sparse", "auto")
  fits <- lapply(formats, function(fmt) {
    list(marginal = list(turnbull(d$left, d$right, weights = d$weight,
                                  representation = fmt, time_origin = 0)),
         grouped = turnbull_by(survival::Surv(left, right, type = "interval2") ~ group,
                               d, weights = d$weight, representation = fmt,
                               time_origin = 0)$fits,
         conditional = turnbull_cond(d$left, d$right, x = rep(c(0, 1), each = 4),
                                     at = c(0, 1), bandwidth = 2, weights = d$weight,
                                     representation = fmt, time_origin = 0)$fits)
  })

  expected <- colSums(matrix(d$weight, nrow = 2, byrow = TRUE)) / sum(d$weight)
  expect_equal(fits[[1]]$marginal[[1]]$mass, expected, tolerance = 1e-12)
  fields <- c("regions", "mass", "fitted_probabilities", "loglik", "converged",
              "iterations", "status", "kkt_residual", "gradient", "diagnostics")
  quantile_bounds <- function(fit) {
    q <- quantile(fit, c(.25, .6), type = "bounds")
    diagnostics <- attr(q, "diagnostics")
    m <- fit$mass
    # Each mass in this fixture is a multiple of 2^-56. Split the scaled
    # integers into two limbs so the intermediate sums are exact in binary64.
    stopifnot(length(m) <= 4L, all(m >= 1/16 & m <= 1))
    scaled <- m * 2^26
    high <- floor(scaled)
    low <- sum((scaled - high) * 2^30)
    exactly_one <- low %% 2^30 == 0 && sum(high) + low / 2^30 == 2^26
    expect_identical(diagnostics$mass_sum_exactly_one, exactly_one)
    diagnostics$mass_sum_exactly_one <- NULL
    attr(q, "diagnostics") <- diagnostics
    q
  }
  for (model in names(fits[[1]])) {
    reference <- fits[[1]][[model]]
    for (j in seq_along(reference)) {
      f <- reference[[j]]
      expect_true(f$converged)
      expect_identical(fits[[2]][[model]][[j]]$representation, "sparse")
      reference_quantiles <- quantile_bounds(f)
      for (k in 2:3) {
        g <- fits[[k]][[model]][[j]]
        expect_equal(g[fields], f[fields], tolerance = 1e-12)
        expect_equal(surv_at(g, c(0, 2, 3.5, 6), type = "bounds"),
                     surv_at(f, c(0, 2, 3.5, 6), type = "bounds"), tolerance = 1e-12)
        expect_equal(quantile_bounds(g), reference_quantiles, tolerance = 1e-12)
        expect_equal(rmst(g, 6, type = "bounds"), rmst(f, 6, type = "bounds"),
                     tolerance = 1e-12)
      }
    }
  }
})

test_that("auto retains compressed sparse incidence when it is more efficient", {
  skip_if_not_installed("Matrix")
  t <- seq_len(80)
  d <- .ic_validate(t, t, weights = t)
  a <- .ic_incidence(d, .ic_support(d), representation = "auto")
  expect_identical(a$representation, "sparse")
  expect_s4_class(a$A, "dgCMatrix")
  expect_equal(length(a$A@x), length(t))
  expect_lt(as.numeric(object.size(a$A)), as.numeric(object.size(diag(length(t)))))
  f <- turnbull(t, t, weights = t, representation = "auto")
  expect_identical(f$representation, "sparse")
  expect_equal(f$mass, t / sum(t), tolerance = 1e-12)
})

test_that("empty parametric time queries retain the prediction table schema", {
  counts <- list(c(9, 12, 10, 8, 7), c(5, 8, 11, 12, 10))
  cuts <- c(0, .5, 1, 1.75, 3, Inf)
  d <- do.call(rbind, lapply(seq_along(counts), function(i) {
    data.frame(left = rep(head(cuts, -1), counts[[i]]) + 2,
               right = rep(tail(cuts, -1), counts[[i]]) + 2,
               group = factor(LETTERS[i], levels = LETTERS[1:2]))
  }))
  formula <- survival::Surv(left, right, type = "interval2") ~ group
  for (dist in c("exponential", "weibull", "lognormal", "loglogistic")) {
    fit <- survic_parametric(formula, d, dist, time_origin = 2)
    expect_identical(fit$status, "ok")
    profiles <- data.frame(group = c("B", "A"))
    for (p in list(profiles[1L, , drop = FALSE], profiles)) {
      for (type in c("survival", "distribution", "density", "hazard")) {
        empty <- data.frame(profile_index = integer(), time = double())
        empty[[type]] <- double()
        class(empty) <- c("survic_prediction", "data.frame")
        times <- c(-Inf, 2, 3, 3, Inf)
        full <- predict(fit, p, times, type = type)
        one <- predict(fit, p, 3, type = type)
        expect_identical(predict(fit, p, numeric(), type = type), empty)
        expect_identical(full[FALSE, , drop = FALSE], empty)
        expect_identical(full$time, rep(times, nrow(p)))
        expect_identical(full$profile_index, rep(seq_len(nrow(p)), each = length(times)))
        expect_identical(one[[type]], full[[type]][full$time == 3][seq(1, by = 2, length.out = nrow(p))])
        expect_identical(full[[type]][full$time == -Inf],
                         rep(if (type == "survival") 1 else 0, nrow(p)))
      }
    }
    expect_error(predict(fit, profiles[0L, , drop = FALSE], numeric()), "nonempty data frame")
    expect_error(predict(fit, data.frame(group = "C"), numeric()), "unknown factor level")
    expect_error(predict(fit, profiles, NA_real_), "Invalid times")
    expect_error(predict(fit, profiles, numeric(), probs = .5), "Supply times")
    expect_error(predict(fit, profiles, numeric(), type = "quantile"), "Supply probs")
    empty_quantiles <- data.frame(profile_index = integer(),
                                  probability = double(), quantile = double())
    class(empty_quantiles) <- c("survic_prediction", "data.frame")
    expect_identical(predict(fit, profiles, type = "quantile", probs = numeric()),
                     empty_quantiles)
  }
})
