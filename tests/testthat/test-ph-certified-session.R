# Reuse of the reference enclosures within one block update.
# The session must reproduce .ph_certified_step() bit for bit and must not
# carry state outside the closure that update() creates.

session_problem <- function() {
  data("bcSynthetic", package = "SurvIC", envir = environment())
  set.seed(701L)
  d <- bcSynthetic[sample(nrow(bcSynthetic), 120L), ]
  p <- SurvIC:::.ph_problem(d$left, d$right, scale(cbind(d$nodes, d$hormone)), 0)
  m <- p$finite_count
  a <- rep(1 / m, m)
  b <- c(0.1, -0.2)
  list(p = p, a = a, b = b, value = SurvIC:::.ph_likelihood(p, a, b))
}
bits <- function(x, y) identical(x, y, num.eq = FALSE)

test_that("a session reproduces the stateless certificate bit for bit", {
  s <- session_problem()
  step <- SurvIC:::.ph_certified_step
  certify <- SurvIC:::.ph_certified_step_session()
  d <- s$value$gradient_base
  d[s$a == 0 & d < 0] <- 0
  for (t in 2^-(0:40)) {
    new_a <- pmax(0, s$a + t * d / max(abs(d)))
    expect_true(bits(certify(s$p, s$a, s$b, new_a, s$b), step(s$p, s$a, s$b, new_a, s$b)))
  }
  g <- s$value$gradient_beta
  for (t in 2^-(0:40)) {
    new_b <- s$b + t * g / max(abs(g))
    expect_true(bits(certify(s$p, s$a, s$b, s$a, new_b), step(s$p, s$a, s$b, s$a, new_b)))
  }
  expect_true(bits(environment(certify)$key, list(s$p, s$a, s$b)))
})

test_that("the six-observation counterexample keeps its enclosure", {
  p <- SurvIC:::.ph_problem(c(-Inf, 1, 1, 1, 1, 2), c(1, Inf, Inf, Inf, 2, Inf),
                            matrix(numeric(), nrow = 6L, ncol = 0L), 0)
  old <- c(0x1.7565011e49676p-3, 0.25)
  new <- c(0x1.7565011e49677p-3, 0.25)
  certify <- SurvIC:::.ph_certified_step_session()
  r <- certify(p, old, numeric(), new, numeric())
  expect_true(bits(r, SurvIC:::.ph_certified_step(p, old, numeric(), new, numeric())))
  expect_true(r[["lower"]] <= 0 && r[["upper"]] >= 0)
})

test_that("the cache follows the reference iterate and never stores failures", {
  s <- session_problem()
  step <- SurvIC:::.ph_certified_step
  certify <- SurvIC:::.ph_certified_step_session()
  expect_null(environment(certify)$key)
  # proposals rejected before any enclosure leave the session empty
  expect_true(all(is.na(certify(s$p, s$a, s$b, s$a + 1e-3, s$b + 1e-3))))
  expect_true(bits(certify(s$p, s$a, s$b, s$a, s$b), c(lower = 0, upper = 0)))
  expect_null(environment(certify)$key)
  # a new reference replaces the key
  a1 <- s$a * (1 + 1e-6)
  r <- certify(s$p, a1, s$b, a1 * (1 + 1e-9), s$b)
  expect_true(bits(r, step(s$p, a1, s$b, a1 * (1 + 1e-9), s$b)))
  expect_true(bits(environment(certify)$key, list(s$p, a1, s$b)))
  # signed zero is a different key
  az <- s$a
  az[1L] <- -0
  az0 <- s$a
  az0[1L] <- 0
  certify(s$p, az0, s$b, az0, s$b + 1e-9)
  certify(s$p, az, s$b, az, s$b + 1e-9)
  expect_true(bits(environment(certify)$key, list(s$p, az, s$b)))
  # a failed reference computation is not stored
  big <- c(200, 200)
  expect_true(all(is.na(certify(s$p, s$a, big, s$a, big + 1e-6))))
  expect_null(environment(certify)$key)
  expect_true(bits(certify(s$p, s$a, s$b, s$a, s$b + 1e-9), step(s$p, s$a, s$b, s$a, s$b + 1e-9)))
})

test_that("sessions are independent and the engine keeps no state", {
  s <- session_problem()
  engine <- environment(environment(SurvIC:::.ph_certified_step)$certify)
  before <- sort(ls(engine, all.names = TRUE))
  x <- SurvIC:::.ph_certified_step_session()
  y <- SurvIC:::.ph_certified_step_session()
  rx <- x(s$p, s$a, s$b, s$a, s$b + 1e-8)
  expect_null(environment(y)$key)
  expect_true(bits(rx, y(s$p, s$a, s$b, s$a, s$b + 1e-8)))
  SurvIC:::.ph_certified_step(s$p, s$a, s$b, s$a, s$b + 2e-8)
  expect_identical(before, sort(ls(engine, all.names = TRUE)))
  expect_false(any(c("key", "value") %in% before))
})

test_that("the fit with sessions equals the fit with stateless certificates", {
  skip_on_cran()
  data("bcSynthetic", package = "SurvIC", envir = environment())
  set.seed(701L)
  d <- bcSynthetic[sample(nrow(bcSynthetic), 300L), ]
  f <- survival::Surv(left, right, type = "interval2") ~ nodes + hormone
  calls <- 0L
  step <- SurvIC:::.ph_certified_step
  with_session <- survic_ph(f, data = d, time_origin = 0)
  local_mocked_bindings(.ph_certified_step_session = function() {
    function(...) { calls <<- calls + 1L; step(...) }
  })
  stateless <- survic_ph(f, data = d, time_origin = 0)
  expect_gt(calls, 0L)
  keep <- c("beta", "loglik", "kkt_residual", "beta_residual", "iterations", "evaluations",
            "status", "history", "baseline", "log_probability", "gradient_beta", "gradient_base")
  for (k in keep) expect_true(bits(with_session[[k]], stateless[[k]]), info = k)
})
