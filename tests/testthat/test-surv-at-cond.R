conditional_survival_fixture <- function(origin = NULL) {
  suppressWarnings(turnbull_cond(c(NA, 2, 4, 8), c(1, 2, 6, Inf),
    x = c(0, 0, 4, 4), at = c(4, 100, 0, 4), bandwidth = 0.5,
    time_origin = origin))
}

testthat::test_that("conditional evaluation preserves each marginal value and both orderings", {
  for (origin in list(NULL, 0)) {
    fit <- conditional_survival_fixture(origin)
    before <- serialize(fit, NULL)
    testthat::expect_false(identical(fit$fits[[1L]]$regions, fit$fits[[3L]]$regions))
    for (times in list(c(9, -1, 5, 5, 2, .Machine$double.xmax), c(first = 2L, second = 1L), numeric())) {
      for (type in c("step", "linear", "bounds")) {
        testthat::expect_silent(out <- surv_at(fit, times, type))
        cols <- if (type == "bounds") c("lower", "upper") else "survival"
        testthat::expect_identical(class(out), c("survic_functional", "data.frame"))
        testthat::expect_identical(names(out),
          c("at_index", "at", "time_index", "time", "status", "converged", "value_status", cols))
        testthat::expect_identical(out$at_index, rep(1:4, each = length(times)))
        testthat::expect_identical(out$at, rep(fit$diagnostics$at, each = length(times)))
        testthat::expect_identical(out$time_index, rep(seq_along(times), times = 4L))
        testthat::expect_identical(out$time, rep(as.numeric(times), times = 4L))
        testthat::expect_identical(out$status, rep(fit$diagnostics$status, each = length(times)))
        testthat::expect_identical(out$converged, rep(fit$diagnostics$converged, each = length(times)))
        testthat::expect_identical(attr(out, "type"), type)
        testthat::expect_identical(attr(out, "time_origin"), origin)
        testthat::expect_identical(attr(out, "targets"), fit$diagnostics)
        testthat::expect_identical(attr(out, "diagnostics"), lapply(fit$fits, function(f) f$diagnostics))
        for (j in c(1L, 3L, 4L)) {
          ref <- surv_at(fit$fits[[j]], times, type)
          rows <- out$at_index == j
          for (column in names(ref)) {
            testthat::expect_identical(out[[column]][rows], ref[[column]])
          }
          expected <- rep("defined", length(times))
          if (type != "bounds") expected[is.na(ref$survival)] <- "undefined_representation"
          testthat::expect_identical(out$value_status[rows], expected)
        }
        unavailable <- out$at_index == 2L
        for (column in cols) {
          testthat::expect_identical(out[[column]][unavailable], rep(NA_real_, length(times)))
        }
        testthat::expect_identical(out$value_status[unavailable], rep("unavailable_fit", length(times)))
      }
    }
    testthat::expect_identical(serialize(fit, NULL), before)
  }
})

testthat::test_that("interval and tail evaluations distinguish bounds from conventional values", {
  fit <- conditional_survival_fixture()
  step <- surv_at(fit, c(5, 9, -1))
  linear <- surv_at(fit, c(5, 9, -1), "linear")
  bounds <- surv_at(fit, c(5, 9, -1), "bounds")
  testthat::expect_identical(step$survival[1:3], c(1, NA_real_, 1))
  testthat::expect_identical(linear$survival[1:3], c(0.75, NA_real_, 1))
  testthat::expect_identical(bounds$lower[1:3], c(0.5, 0, 1))
  testthat::expect_identical(bounds$upper[1:3], c(1, 0.5, 1))
  testthat::expect_identical(bounds$lower[9L], 0.5)
  testthat::expect_identical(surv_at(conditional_survival_fixture(0), -1, "bounds")$lower,
                             c(1, NA_real_, 1, 1))
  testthat::expect_identical(step, surv_at(fit, c(5, 9, -1), "step"))

  # Consistent support fixtures can also have an open right endpoint or a
  # zero tail mass. They are evaluated under the same marginal conventions.
  fit$fits[[1L]]$regions$right_closed[1L] <- FALSE
  fit$fits[[1L]]$mass <- c(1, 0)
  modified <- surv_at(fit, c(5, 9))
  testthat::expect_identical(modified$value_status[1:2], c("undefined_representation", "defined"))
  testthat::expect_identical(modified$survival[1:2], surv_at(fit$fits[[1L]], c(5, 9))$survival)
})

testthat::test_that("one target retains the marginal precision and installed S3 dispatch", {
  fit <- turnbull_cond(c(0, 5), c(1, 6), x = c(42, 42), at = 42,
                       bandwidth = 1, weights = c(1, 2^-70))
  times <- c(3, 5.125, 6, 3)
  for (type in c("step", "linear", "bounds")) {
    out <- surv_at(fit, times, type)
    ref <- surv_at(fit$fits[[1L]], times, type)
    for (column in names(ref)) testthat::expect_identical(out[[column]], ref[[column]])
    testthat::expect_identical(out$at_index, rep(1L, length(times)))
    testthat::expect_identical(out$at, rep(42, length(times)))
  }
  testthat::expect_gt(surv_at(fit, 3)$survival, 0)
  registered <- utils::getS3method("surv_at", "survic_turnbull_cond")
  testthat::expect_identical(environment(registered), asNamespace("SurvIC"))
  testthat::expect_identical(registered(fit, times), surv_at(fit, times))
})

testthat::test_that("conditional nonconvergence is signalled once including for empty queries", {
  fit <- suppressWarnings(turnbull_cond(c(1, 2, 0), c(1, 2, 3),
    x = rep(0, 3L), at = c(0, 8, 0.5), bandwidth = 1,
    weights = c(1, 2, 10), maxit = 1L))
  for (times in list(c(1, 2), numeric())) {
    for (type in c("step", "linear", "bounds")) {
      warnings <- character()
      out <- withCallingHandlers(surv_at(fit, times, type), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
      testthat::expect_length(warnings, 1L)
      testthat::expect_match(warnings, "convergence has not been confirmed for targets at_index 1, 3")
      testthat::expect_identical(out$converged, rep(c(FALSE, NA, FALSE), each = length(times)))
      testthat::expect_identical(attr(out, "targets"), fit$diagnostics)
      for (j in c(1L, 3L)) {
        ref <- suppressWarnings(surv_at(fit$fits[[j]], times, type))
        for (column in names(ref)) {
          testthat::expect_identical(out[[column]][out$at_index == j], ref[[column]])
        }
      }
      testthat::expect_silent(printed <- capture.output(print(out)))
      testthat::expect_equal(sum(grepl("convergence has not been confirmed for targets at_index 1, 3",
                                       printed, fixed = TRUE)), 1)
    }
  }
})

testthat::test_that("the conditional print view and table operations retain honest metadata", {
  fit <- conditional_survival_fixture()
  step <- surv_at(fit, c(5, 9))
  linear <- surv_at(fit, c(5, 9), "linear")
  printed <- capture.output(print(step))
  testthat::expect_true(any(grepl("at_index +at +time +survival", printed)))
  testthat::expect_true(any(grepl("undefined representation", printed, fixed = TRUE)))
  testthat::expect_true(any(grepl("fit unavailable", printed, fixed = TRUE)))
  testthat::expect_false(any(grepl("time_index", printed, fixed = TRUE)))
  testthat::expect_output(print(step, details = TRUE), "time_index")
  testthat::expect_identical(step[, , drop = FALSE], step)
  testthat::expect_identical(attr(as.data.frame(step), "targets"), attr(step, "targets"))
  plain <- data.frame(as.list(step))
  testthat::expect_identical(step[c(5, 1, 5), , drop = FALSE], plain[c(5, 1, 5), , drop = FALSE])
  testthat::expect_identical(head(step, 2), head(plain, 2))
  testthat::expect_identical(subset(step, at_index == 3), subset(plain, at_index == 3))
  testthat::expect_identical(step[, c("at", "time", "survival")], plain[, c("at", "time", "survival")])
  bound <- rbind(step, linear)
  testthat::expect_identical(bound, rbind(plain, data.frame(as.list(linear))))
  testthat::expect_null(attr(bound, "targets"))
  testthat::expect_null(attr(bound, "diagnostics"))
  testthat::expect_null(attr(bound, "type"))
})

testthat::test_that("conditional input errors are not replaced by unavailable estimates", {
  fit <- conditional_survival_fixture()
  for (times in list(NA_real_, c(1, Inf), matrix(1), TRUE, as.Date(1))) {
    testthat::expect_error(surv_at(fit, times), "times.*finite numeric vector")
  }
  testthat::expect_error(surv_at(fit, 1, "other"), "arg")
  testthat::expect_error(surv_at(fit, 1, newdata = 1), "unused argument")
  bad <- fit
  bad$fits[1L] <- list(NULL)
  testthat::expect_error(surv_at(bad, 1), "target availability")
  bad <- fit
  bad$fits[[1L]]$mass[1L] <- -1
  error <- tryCatch(surv_at(bad, 1), error = identity)
  testthat::expect_match(conditionMessage(error), "Target at_index 1: Invalid mass")
  testthat::expect_identical(error$at_index, 1L)
})
