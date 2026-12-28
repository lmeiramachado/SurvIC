functional_base_table <- function(x) {
  attributes(x) <- attributes(x)[c("names", "row.names")]
  class(x) <- "data.frame"
  x
}

testthat::test_that("default step, base data-frame operations and metadata work for all methods", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 3, 5, 7), R = c(1, 4, 6, 8), arm = rep(c("Rad", "RadChem"), each = 2))
  fits <- list(turnbull(d$L, d$R),
    turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm, d))
  queries <- list(c(9, 2, 9), c(.8, .2, .8), c(9, 2, 9))
  methods <- list(surv_at, stats::quantile, rmst)
  for (fit in fits) for (j in seq_along(methods)) {
    f <- methods[[j]]
    input <- queries[[j]]
    z <- f(fit, input)
    testthat::expect_identical(z, f(fit, input, type = "step"))
    testthat::expect_identical(f(fit, numeric()), f(fit, numeric(), type = "step"))
    value <- c("survival", "quantile", "rmst")[j]
    query <- c("time", "prob", "tau")[j]
    plain <- as.data.frame(z)
    testthat::expect_true(is.data.frame(z))
    testthat::expect_identical(class(plain), "data.frame")
    testthat::expect_identical(z[[query]], rep(input, nrow(z) / length(input)))
    testthat::expect_identical(z[[value]], plain[[value]])
    testthat::expect_identical(z[2:1, value], plain[2:1, value])
    table <- functional_base_table(plain)
    testthat::expect_identical(z[2:1, ], table[2:1, ])
    testthat::expect_identical(rbind(z, z), rbind(table, table))
    testthat::expect_identical(attr(plain, "type"), "step")
    if (j != 1L) {
      cols <- c("lower", "upper", "lower_attainable", "upper_attainable", "identified")
      for (type in c("linear", "bounds")) {
        other <- f(fit, input, type = type)
        for (column in cols) testthat::expect_identical(other[[column]], z[[column]])
      }
    }
    before <- serialize(z, NULL)
    out <- capture.output(ret <- withVisible(print(z)))
    testthat::expect_false(ret$visible)
    testthat::expect_identical(ret$value, z)
    testthat::expect_identical(serialize(z, NULL), before)
    testthat::expect_true(any(grepl("step", out, fixed = TRUE)))
    testthat::expect_false(any(grepl("prob_index|tau_index|time_index|value_status", out)))
    if (inherits(fit, "survic_turnbull_grouped"))
      testthat::expect_true(any(grepl("RadChem", out, fixed = TRUE)))
    if (j != 1L)
      testthat::expect_true(any(grepl("value_status", capture.output(print(z, details = TRUE)))))
  }
})

testthat::test_that("transformations keep base indexing and preserve metadata only for identity selections", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 2), R = c(1, 2), arm = c("Rad", "RadChem"))
  grouped <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm, d)
  marginal <- turnbull(1:3, 1:3)
  fit <- suppressWarnings(stats::quantile(marginal, c(marginal$mass[1L], .25, .75)))
  grouped_fit <- rmst(grouped, c(0, 3), type = "bounds")
  testthat::expect_gt(nrow(attr(fit, "diagnostics")$numerical_issues), 0L)
  for (z in list(fit, grouped_fit)) {
    table <- functional_base_table(z)
    metadata <- attributes(z)
    testthat::expect_identical(head(z, nrow(z)), z)
    testthat::expect_identical(z[], z)
    testthat::expect_identical(z[names(z)], z)
    testthat::expect_identical(z[seq_len(nrow(z)), names(z), drop = FALSE], z)
    testthat::expect_identical(subset(z, rep(TRUE, nrow(z))), z)
    testthat::expect_identical(head(z, 1L), head(table, 1L))
    testthat::expect_identical(subset(z, seq_len(nrow(z)) == 2L),
                              subset(table, seq_len(nrow(table)) == 2L))
    testthat::expect_identical(subset(z, select = -identified), subset(table, select = -identified))
    testthat::expect_identical(z[c(2L, 1L, 2L), , drop = FALSE],
                              table[c(2L, 1L, 2L), , drop = FALSE])
    testthat::expect_identical(z[c(1L, NA_integer_, 2L), ], table[c(1L, NA_integer_, 2L), ])
    testthat::expect_identical(z[integer(), , drop = FALSE], table[integer(), , drop = FALSE])
    testthat::expect_identical(z[, rev(names(z)), drop = FALSE],
                              table[, rev(names(table)), drop = FALSE])
    testthat::expect_identical(z[, c("lower", "upper"), drop = FALSE], table[c("lower", "upper")])
    testthat::expect_identical(z[1L, , drop = TRUE], table[1L, , drop = TRUE])
    testthat::expect_identical(z[, "lower"], table[, "lower"])
    testthat::expect_identical(attributes(z), metadata)
    metadata$class <- "data.frame"
    testthat::expect_identical(attributes(as.data.frame(z)), metadata)
  }
  # Distinct original rows can have equal values. Base row name repair can
  # make a repetition look like an identity selection by name alone.
  z <- surv_at(marginal, c(1, 1))
  row.names(z) <- c("query", "query.1")
  testthat::expect_identical(z[c(1L, 1L), ], functional_base_table(z)[c(1L, 1L), ])
})

testthat::test_that("binding never inherits representation or diagnostics from the first result", {
  f <- turnbull(0, 10)
  step <- surv_at(f, 5)
  linear <- surv_at(f, 5, type = "linear")
  result <- rbind(step, linear)
  testthat::expect_identical(result, data.frame(time = c(5, 5), survival = c(1, .5)))
  testthat::expect_false(any(grepl("Survival (step", capture.output(print(result)), fixed = TRUE)))
  testthat::expect_identical(rbind(first = step, second = linear),
    rbind(first = functional_base_table(step), second = functional_base_table(linear)))
  testthat::expect_identical(rbind(surv_at(f, numeric()), linear), functional_base_table(linear))
  testthat::expect_identical(rbind(functional_base_table(step), linear), result)

  f <- turnbull(1:3, 1:3)
  q1 <- suppressWarnings(stats::quantile(f, f$mass[1L]))
  q2 <- stats::quantile(turnbull(10, 20), .25, type = "linear")
  testthat::expect_gt(nrow(attr(q1, "diagnostics")$numerical_issues), 0L)
  testthat::expect_equal(nrow(attr(q2, "diagnostics")$numerical_issues), 0L)
  testthat::expect_identical(q1$prob_index, q2$prob_index)
  result <- rbind(q1, q2)
  testthat::expect_identical(result, rbind(functional_base_table(q1), functional_base_table(q2)))
  testthat::expect_identical(result$quantile, c(1, 12.5))
  testthat::expect_null(attr(result, "diagnostics"))
  testthat::expect_false(any(grepl("unresolved numerical component", capture.output(print(result)))))
  if ("SurvIC" %in% loadedNamespaces()) {
    for (generic in c("[", "rbind"))
      testthat::expect_identical(environment(utils::getS3method(generic, "survic_functional")),
                                asNamespace("SurvIC"))
  }
})

testthat::test_that("binding independent groups does not relabel reused group IDs", {
  testthat::skip_if_not_installed("survival")
  fit <- function(t, arm) {
    d <- data.frame(t = t, arm = arm)
    turnbull_by(survival::Surv(t, t, type = "interval2") ~ arm, d)
  }
  rad <- fit(2, "Rad")
  chem <- fit(4, "RadChem")
  for (evaluate in list(function(f) surv_at(f, 3), function(f) stats::quantile(f, .25),
                        function(f) rmst(f, 5, type = "bounds"))) {
    a <- evaluate(rad)
    b <- evaluate(chem)
    testthat::expect_identical(a$group_id, b$group_id)
    result <- rbind(a, b)
    testthat::expect_identical(result, rbind(functional_base_table(a), functional_base_table(b)))
    testthat::expect_null(attr(result, "groups"))
    testthat::expect_false(any(grepl("Rad", capture.output(print(result)), fixed = TRUE)))
    testthat::expect_true(any(grepl("RadChem", capture.output(print(b)), fixed = TRUE)))
  }
})

testthat::test_that("compact views distinguish identification and undefined values", {
  x <- turnbull(2, 4)
  q <- stats::quantile(x, .123456789)
  a <- rmst(x, 3.123456789)
  testthat::expect_false(q$identified)
  testthat::expect_false(a$identified)
  testthat::expect_identical(q$quantile, 4)
  testthat::expect_output(print(q), "0[.]12346 +4 ")
  testthat::expect_output(print(q, digits = 2), "0[.]12 +4 ")
  testthat::expect_output(print(a), "3[.]12346 +3[.]12346")
  testthat::expect_output(print(a), "partial")
  testthat::expect_output(print(stats::quantile(turnbull(2, 2), .5)), "point")
  testthat::expect_no_warning(print(q))
  # Same fit geometry except the right endpoint is excluded; no substitution.
  x$regions$right_closed <- FALSE
  for (z in list(surv_at(x, 3), stats::quantile(x, .25), rmst(x, 3))) {
    testthat::expect_output(print(z), "undefined representation")
  }
  tail_fit <- turnbull(2, Inf)
  testthat::expect_identical(stats::quantile(tail_fit, .25)$upper, Inf)
  testthat::expect_output(print(stats::quantile(tail_fit, .25, type = "bounds")), "Inf")
  testthat::expect_output(print(surv_at(tail_fit, 3, type = "bounds")), "Identification limits")
})

testthat::test_that("compact views preserve warnings, unavailable groups and numerical diagnostics", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 0, 1, 3, 5), R = c(1, 2, 3, 3, 5),
    arm = c(rep("Active", 4), "Zero"), w = c(rep(1, 4), 0))
  g <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm,
    d, weights = d$w, maxit = 1, tol = 1e-12))
  for (f in list(surv_at, stats::quantile, rmst)) {
    testthat::expect_warning(z <- f(g, .25), "convergence has not been confirmed")
    testthat::expect_no_warning(out <- capture.output(print(z)))
    testthat::expect_equal(sum(grepl("convergence has not been confirmed for Active", out)), 1)
    testthat::expect_true(any(grepl("Zero.*fit unavailable", out)))
    empty <- suppressWarnings(f(g, numeric()))
    testthat::expect_output(print(empty), "convergence has not been confirmed for Active")
    marginal <- suppressWarnings(f(g$fits[[1L]], numeric()))
    testthat::expect_output(print(marginal), "convergence has not been confirmed")
  }
  fit <- turnbull(1:3, 1:3)
  q <- suppressWarnings(stats::quantile(fit, fit$mass[1L]))
  testthat::expect_identical(q$value_status, "defined")
  testthat::expect_output(print(q), "unresolved numerical component")
  fit <- turnbull(1:2, 1:2)
  fit$mass <- c(.Machine$double.xmin * .Machine$double.eps, 1)
  a <- suppressWarnings(rmst(fit, .5))
  testthat::expect_identical(a$value_status, "numerical_unresolved")
  testthat::expect_output(print(a), "numerically unresolved")
})
