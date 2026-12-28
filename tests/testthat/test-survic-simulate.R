testthat::test_that("fixed visits give open-left and closed-right intervals", {
  time <- c(1, 2, 3, 4, 5)
  no_baseline <- .survic_sim_observe(time, c(2, 4))
  testthat::expect_identical(no_baseline$left, c(-Inf, -Inf, 2, 2, 4))
  testthat::expect_identical(no_baseline$right, c(2, 2, 4, 4, Inf))
  testthat::expect_identical(no_baseline$type,
                             c("left", "left", "interval", "interval", "right"))
  baseline <- .survic_sim_observe(time, c(0, 2, 4))
  testthat::expect_identical(baseline$left, c(0, 0, 2, 2, 4))
  testthat::expect_identical(baseline$right, no_baseline$right)
  testthat::expect_identical(baseline$type, c(rep("interval", 4), "right"))
})

testthat::test_that("observed and true events align without exposing true times", {
  sizes <- c(B = 7L, A = 3L, C = 5L)
  fit <- survic_simulate(sizes, visit_times = c(0, 1, 3), seed = 304L)
  valid <- .ic_validate(fit$observed$left, fit$observed$right,
                        ids = fit$observed$id, time_origin = 0)
  testthat::expect_s3_class(fit, "survic_simulation")
  testthat::expect_named(fit, c("observed", "truth", "visits", "scenario"))
  testthat::expect_named(fit$observed, c("id", "left", "right", "type", "group"))
  testthat::expect_identical(fit$observed$id, seq_len(sum(sizes)))
  testthat::expect_identical(fit$observed$id, fit$truth$events$id)
  testthat::expect_identical(fit$observed$group, fit$truth$events$group)
  testthat::expect_identical(levels(fit$observed$group), names(sizes))
  testthat::expect_identical(as.integer(table(fit$observed$group)), unname(sizes))
  testthat::expect_identical(fit$visits, c(0, 1, 3))
  testthat::expect_identical(fit$scenario$time_origin, 0)
  testthat::expect_identical(fit$scenario$observation_end, 3)
  testthat::expect_identical(fit$scenario$group_sizes, sizes)
  testthat::expect_identical(fit$scenario$event_dist, fit$truth$event_dist)
  testthat::expect_identical(fit$scenario$event_par, fit$truth$event_par)
  testthat::expect_identical(valid$type, fit$observed$type)
  testthat::expect_true(all(fit$observed$left < fit$truth$events$time &
                              fit$truth$events$time <= fit$observed$right))
  testthat::expect_false(any(fit$observed$type == "left"))
  testthat::expect_false("survic_simulate" %in% getNamespaceExports("SurvIC"))
})

testthat::test_that("a baseline-only calendar retains observations without detected events", {
  fit <- survic_simulate(8L, visit_times = 0, seed = 76L)
  testthat::expect_identical(fit$scenario$group_sizes, c(group1 = 8L))
  testthat::expect_identical(fit$observed$type, rep("right", 8L))
  testthat::expect_identical(fit$observed$left, rep(0, 8L))
  testthat::expect_identical(fit$observed$right, rep(Inf, 8L))
  testthat::expect_true(all(fit$truth$events$time > 0))
  testthat::expect_identical(turnbull(fit$observed$left, fit$observed$right,
                                    time_origin = 0)$mass, 1)
})

testthat::test_that("empirical event and censoring probabilities agree with both reference laws", {
  visits <- c(1, 3, 6)
  scenarios <- list(
    list(
      size = c(A = 5000L, B = 5000L), dist = "exponential", par = list(rate = .25),
      F = list(A = function(t) stats::pexp(t, .25), B = function(t) stats::pexp(t, .25))
    ),
    list(
      size = c(B = 7000L, A = 4000L), dist = "weibull",
      par = list(A = list(shape = 1.8, scale = 5), B = list(shape = 1.2, scale = 3)),
      F = list(B = function(t) stats::pweibull(t, 1.2, 3),
               A = function(t) stats::pweibull(t, 1.8, 5))
    )
  )
  for (s in scenarios) {
    fit <- survic_simulate(s$size, s$dist, s$par, visits, seed = 605L)
    for (g in names(s$size)) {
      rows <- fit$observed$group == g
      total <- s$size[[g]]
      expected_cdf <- s$F[[g]](visits)
      expected_bins <- diff(c(0, expected_cdf, 1))
      mc_margin <- function(p) 7 * sqrt(p * (1 - p) / total) + 1 / total
      actual_cdf <- vapply(visits, function(t) mean(fit$truth$events$time[rows] <= t),
                           numeric(1))
      bins <- match(fit$observed$right[rows], c(visits, Inf))
      actual_bins <- tabulate(bins, length(visits) + 1L) / total
      testthat::expect_true(all(abs(actual_cdf - expected_cdf) <= mc_margin(expected_cdf)))
      testthat::expect_true(all(abs(actual_bins - expected_bins) <= mc_margin(expected_bins)))
      testthat::expect_identical(sum(rows), total)
      testthat::expect_true(all(c("left", "interval", "right") %in% fit$observed$type[rows]))
    }
  }
})

testthat::test_that("different families and parameter lists are matched by group name", {
  fit <- survic_simulate(c(B = 10L, A = 6L),
    event_dist = c(A = "exponential", B = "weibull"),
    event_par = list(A = list(rate = .2), B = list(scale = 4, shape = 1.5)),
    visit_times = c(2, 4), seed = 72L)
  testthat::expect_identical(fit$scenario$event_dist, c(B = "weibull", A = "exponential"))
  testthat::expect_identical(fit$scenario$event_par,
    list(B = list(shape = 1.5, scale = 4), A = list(rate = .2)))
  # With seed scope, the first group's draws agree with the same single-group call.
  b <- survic_simulate(10L, "weibull", list(shape = 1.5, scale = 4),
                       visit_times = 4, seed = 72L)
  testthat::expect_identical(fit$truth$events$time[fit$observed$group == "B"],
                             b$truth$events$time)
})

testthat::test_that("ambiguous groups, calendars and distribution parameters are rejected", {
  for (n in list(0, 1.5, Inf, NA_real_, numeric(), matrix(2), c(A = .Machine$integer.max, B = 1))) {
    testthat::expect_error(survic_simulate(n, visit_times = 1), "group sizes")
  }
  for (n in list(c(2, 3), c(A = 2, A = 3), c(A = 2, 3), setNames(2L, NA_character_))) {
    testthat::expect_error(survic_simulate(n, visit_times = 1), "group names")
  }
  for (visits in list(NULL, numeric(), c(0, 2, 2), c(2, 1), -1, NA_real_, Inf,
                      matrix(1), "2", structure(1, class = "Date"))) {
    testthat::expect_error(survic_simulate(3L, visit_times = visits), "strictly increasing")
  }
  testthat::expect_error(survic_simulate(3L), "visit_times")
  for (par in list(list(), list(rate = 0), list(rate = -1), list(rate = c(1, 2)),
                   list(rate = Inf), list(rate = matrix(1)), list(rate = NA_real_),
                   list(scale = 1), list(rate = 1, shape = 1))) {
    testthat::expect_error(survic_simulate(3L, event_par = par, visit_times = 1),
                           'Parameters for group "group1"')
  }
  testthat::expect_error(survic_simulate(3L, "weibull", visit_times = 1), "shape and scale")
  testthat::expect_error(survic_simulate(3L, "weibull", list(shape = 1, scale = 0),
                                        visit_times = 1), "shape and scale")
  testthat::expect_error(survic_simulate(3L, "lognormal", visit_times = 1), "event_dist")
  testthat::expect_error(survic_simulate(c(A = 2L, B = 2L), c("exponential", "weibull"),
                                        visit_times = 1), "name each group")
  testthat::expect_error(survic_simulate(c(A = 2L, B = 2L),
    event_par = list(A = list(rate = 1), C = list(rate = 2)), visit_times = 1),
    "name each group")
  for (seed in list(c(1, 2), NA, .5, 2^31, -(2^31), Inf, matrix(1), "1")) {
    testthat::expect_error(survic_simulate(3L, visit_times = 1, seed = seed),
                           "one representable integer")
  }
})

with_sim_test_rng <- function(code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) assign(".Random.seed", saved_seed, envir = .GlobalEnv)
    else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  force(code)
}

testthat::test_that("explicit seeds preserve the caller stream even after numerical failure", {
  with_sim_test_rng({
    RNGkind("L'Ecuyer-CMRG", "Inversion")
    set.seed(99L)
    saved <- get(".Random.seed", envir = .GlobalEnv)
    fit <- survic_simulate(12L, visit_times = c(1, 2), seed = 31L)
    testthat::expect_identical(fit, survic_simulate(12L, visit_times = c(1, 2), seed = 31L))
    testthat::expect_false(identical(fit$truth$events$time,
      survic_simulate(12L, visit_times = c(1, 2), seed = 32L)$truth$events$time))
    testthat::expect_identical(get(".Random.seed", envir = .GlobalEnv), saved)
    testthat::expect_identical(fit$scenario$rng$kind, RNGkind())
    tiny <- .Machine$double.xmin * .Machine$double.eps
    fail <- function() suppressWarnings(survic_simulate(12L,
      event_par = list(rate = tiny), visit_times = 1, seed = 31L))
    testthat::expect_error(fail(), "Simulated event times.*IDs: 1")
    testthat::expect_identical(get(".Random.seed", envir = .GlobalEnv), saved)
    rm(".Random.seed", envir = .GlobalEnv)
    invisible(survic_simulate(12L, visit_times = 1, seed = 31L))
    testthat::expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    testthat::expect_error(fail(), "Simulated event times")
    testthat::expect_false(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
  })
})

testthat::test_that("without a local seed the simulator consumes the ordinary R stream", {
  with_sim_test_rng({
    RNGkind("Mersenne-Twister", "Inversion")
    set.seed(731L)
    expected <- stats::rexp(9L, rate = 2)
    after <- get(".Random.seed", envir = .GlobalEnv)
    set.seed(731L)
    fit <- survic_simulate(9L, event_par = list(rate = 2), visit_times = 1)
    testthat::expect_identical(fit$truth$events$time, expected)
    testthat::expect_identical(get(".Random.seed", envir = .GlobalEnv), after)
    testthat::expect_null(fit$scenario$rng$seed)
    RNGkind(normal.kind = "Box-Muller")
    before <- get(".Random.seed", envir = .GlobalEnv)
    testthat::expect_error(survic_simulate(9L, visit_times = 1, seed = 1L),
                           "cannot preserve this RNG's full state")
    testthat::expect_identical(get(".Random.seed", envir = .GlobalEnv), before)
  })
})

testthat::test_that("the observed data feed numeric and Surv Turnbull interfaces", {
  testthat::skip_if_not_installed("survival")
  fit <- survic_simulate(c(A = 30L, B = 40L), "weibull",
                        list(A = list(shape = 1.3, scale = 3),
                             B = list(shape = 1.3, scale = 5)),
                        visit_times = c(1, 2, 4, 8), seed = 243L)
  d <- fit$observed
  y <- survival::Surv(d$left, d$right, type = "interval2")
  pooled <- turnbull(d$left, d$right, ids = d$id, time_origin = 0)
  pooled_surv <- turnbull(y, ids = d$id, time_origin = 0)
  testthat::expect_identical(pooled$data, pooled_surv$data)
  testthat::expect_identical(pooled$mass, pooled_surv$mass)
  testthat::expect_true(pooled$converged)
  grouped <- turnbull_by(survival::Surv(left, right, type = "interval2") ~ group,
                         data = d, ids = id, time_origin = 0)
  # Numeric codes with disjoint kernel windows exercise row alignment only.
  conditional <- turnbull_cond(y, x = as.integer(d$group), at = 1:2, bandwidth = .5,
                               ids = d$id, time_origin = 0)
  for (j in 1:2) {
    g <- grouped$fits[[j]]
    cfit <- conditional$fits[[j]]
    testthat::expect_true(g$converged && cfit$converged)
    testthat::expect_identical(g$regions, cfit$regions)
    testthat::expect_identical(g$data$id[g$active_rows], cfit$data$id[cfit$active_rows])
    testthat::expect_equal(g$mass, cfit$mass, tolerance = 1e-14)
  }
})
