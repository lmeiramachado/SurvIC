gs_fit <- function() {
  d <- data.frame(L = c(1, 3, 2, 5, 8), R = c(2, 3, 4, Inf, 8),
    g = factor(c("A", "A", "B", "B", "zero"), levels = c("B", "unused", "A", "zero")),
    w = c(1, 3, 2, 4, 0), id = paste0("subject-", 1:5))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w, ids = id))
}
gs_nonconverged <- function() {
  d <- data.frame(L = rep(c(1, 0, 1, 3), 2), R = rep(c(1, 2, 3, 3), 2), g = rep(c("A", "B"), each = 4))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, maxit = 1, tol = 1e-12))
}
gs_capture <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(force(expr), warning = function(w) {
    messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  list(value = value, warnings = messages)
}
# Formula environments retain the live caller/test frame. Compare the object
# payload without serializing unrelated changes in that frame; check the
# environment reference itself separately.
gs_snapshot <- function(x) serialize(x, NULL, refhook = function(z) {
  if (is.environment(z)) "environment" else NULL
})
# Test-only environment: no namespace bindings or files change.
gs_isolated <- function() {
  original <- environment(summary.survic_turnbull_grouped)
  isolated <- new.env(parent = original)
  names <- c("print.survic_turnbull_grouped", "summary.survic_turnbull_grouped", "print.summary_survic_turnbull_grouped",
    ".turnbull_group_check", ".turnbull_group_table", ".turnbull_group_prepare", ".turnbull_print_args", ".turnbull_group_print_table",
    "summary.survic_turnbull", ".turnbull_summary_data", ".turnbull_summary_check",
    ".turnbull_summary_dots", ".turnbull_print_header", ".ic_check_intervals")
  for (name in names) { f <- get(name, envir = original); environment(f) <- isolated; assign(name, f, isolated) }
  for (name in c("turnbull", "turnbull_by", "surv_at", ".ic_validate", ".ic_support", ".ic_incidence", ".turnbull_em"))
    assign(name, function(...) stop("Forbidden estimation/evaluation call"), isolated)
  isolated
}

testthat::test_that("grouped summaries preserve marginal summaries and original fits", {
  testthat::skip_if_not_installed("survival")
  x <- gs_fit(); before <- gs_snapshot(x); formula_env <- environment(x$formula)
  out <- withVisible(summary(x)); s <- out$value
  testthat::expect_true(out$visible)
  testthat::expect_identical(class(s), "summary_survic_turnbull_grouped")
  testthat::expect_named(s, c("call", "formula", "groups", "group_levels", "table", "summaries", "time_origin", "control", "diagnostics"))
  testthat::expect_false(any(c("fits", "rows", "data", "history", "loglik") %in% names(s)))
  for (name in c("call", "formula", "groups", "group_levels", "time_origin", "control", "diagnostics"))
    testthat::expect_identical(s[[name]], x[[name]])
  testthat::expect_identical(names(s$summaries), names(x$fits))
  for (g in which(x$groups$n_active > 0)) {
    ref <- summary(x$fits[[g]])
    testthat::expect_identical(s$summaries[[g]], ref)
    testthat::expect_identical(s$table$loglik[g], ref$loglik)
    testthat::expect_identical(s$table$kkt_residual[g], ref$kkt_residual)
    testthat::expect_identical(s$table$weight_sum[g], ref$weight_summary$sum)
    testthat::expect_equal(s$table$n_regions[g], nrow(ref$regions))
    testthat::expect_identical(s$table$categories[[g]], x$groups$categories[[g]])
  }
  printed <- NULL; text <- capture.output(printed <- withVisible(print(x)))
  testthat::expect_false(printed$visible); testthat::expect_identical(printed$value, x)
  testthat::expect_false(any(grepl("Support regions and probability masses", text, fixed = TRUE)))
  testthat::expect_false(any(grepl("normalized weighted log-likelihood", text, fixed = TRUE)))
  testthat::expect_identical(gs_snapshot(x), before)
  testthat::expect_identical(environment(x$formula), formula_env)
})

testthat::test_that("unavailable groups contain no fabricated estimates", {
  testthat::skip_if_not_installed("survival")
  x <- gs_fit(); s <- summary(x); at <- which(x$groups$n_active == 0)
  testthat::expect_null(s$summaries[[at]])
  testthat::expect_identical(s$table$status[at], "no_positive_weight")
  testthat::expect_equal(s$table$weight_sum[at], 0); testthat::expect_true(s$table$sum_finite[at])
  for (name in c("min_positive", "max_positive", "all_positive_equal", "all_positive_unit", "n_regions", "iterations", "loglik",
    "kkt_residual", "tolerance", "representation", "converged", "gradient_finite", "loglik_monotonicity_warning", "loglik_change", "mass_change"))
    testthat::expect_true(is.na(s$table[[name]][at]))
  testthat::expect_identical(s$table$n_zero[at], x$groups$n_zero[at])
  text <- capture.output(print(s))
  testthat::expect_true(any(grepl("Unavailable: all observation weights are zero", text, fixed = TRUE)))
  testthat::expect_output(print(s, details = TRUE), "Unused levels")
})

testthat::test_that("summary warns once and print never repeats convergence or historical warnings", {
  testthat::skip_if_not_installed("survival")
  x <- gs_nonconverged(); before <- gs_snapshot(x); formula_env <- environment(x$formula)
  got <- gs_capture(summary(x)); s <- got$value
  testthat::expect_length(got$warnings, 1); testthat::expect_match(got$warnings, "groups g1, g2")
  for (g in seq_along(x$fits)) testthat::expect_identical(s$summaries[[g]], suppressWarnings(summary(x$fits[[g]])))
  for (z in list(x, s)) {
    got <- gs_capture(capture.output(print(z)))
    testthat::expect_length(got$warnings, 0)
    testthat::expect_true(any(grepl("NOT CONVERGED", got$value, fixed = TRUE)))
  }
  testthat::expect_identical(gs_snapshot(x), before)
  testthat::expect_identical(environment(x$formula), formula_env)
  x$diagnostics$warnings[[1]] <- c(x$diagnostics$warnings[[1]], "HISTORICAL MESSAGE ONLY")
  got <- gs_capture(capture.output(print(x)))
  testthat::expect_length(got$warnings, 0)
  testthat::expect_false(any(grepl("HISTORICAL MESSAGE ONLY", got$value, fixed = TRUE)))
})

testthat::test_that("only known warnings are intercepted and estimation is never called", {
  testthat::skip_if_not_installed("survival")
  x <- gs_nonconverged(); e <- gs_isolated()
  x$formula[[2L]] <- quote(stop("Formula must never be evaluated")); x$call <- quote(stop("Call must never be evaluated"))
  got <- gs_capture(e$summary.survic_turnbull_grouped(x))
  testthat::expect_length(got$warnings, 1); testthat::expect_s3_class(got$value, "summary_survic_turnbull_grouped")
  testthat::expect_length(gs_capture(capture.output(e$print.survic_turnbull_grouped(x)))$warnings, 0)
  testthat::expect_length(gs_capture(capture.output(e$print.summary_survic_turnbull_grouped(got$value)))$warnings, 0)
  original_summary <- e$summary.survic_turnbull
  e$summary.survic_turnbull <- function(object, ...) {
    result <- original_summary(object, ...); warning("Additional warning must remain visible", call. = FALSE); result
  }
  got <- gs_capture(e$summary.survic_turnbull_grouped(x))
  testthat::expect_equal(sum(grepl("Additional warning", got$warnings)), 2)
  testthat::expect_equal(sum(grepl("groups g1, g2", got$warnings)), 1)
  testthat::expect_equal(length(gs_capture(capture.output(e$print.survic_turnbull_grouped(x)))$warnings), 2)
})

testthat::test_that("printing limits regions per group without rounding stored values", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:50, R = 1:50, g = rep(c("A", "B"), each = 25), w = 1:50)
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w)
  s <- summary(x); before <- gs_snapshot(s); formula_env <- environment(s$formula)
  text <- capture.output(ans <- withVisible(print(s, digits = 3)))
  testthat::expect_false(any(grepl("omitted", text, fixed = TRUE)))
  testthat::expect_false(ans$visible); testthat::expect_identical(ans$value, s)
  for (digits in c(1, 6, 22)) {
    text <- capture.output(print(s, digits = digits, max_regions = 1, show_all = TRUE))
    testthat::expect_equal(sum(grepl("1 of 25 regions shown", text, fixed = TRUE)), 2)
    testthat::expect_identical(gs_snapshot(s), before)
  }
  text <- capture.output(print(s, max_regions = Inf))
  testthat::expect_false(any(grepl("regions omitted", text, fixed = TRUE)))
  testthat::expect_true(all(vapply(s$summaries, function(z) nrow(z$regions) == 25, logical(1))))
  testthat::expect_identical(gs_snapshot(s), before)
  testthat::expect_identical(environment(s$formula), formula_env)
})

testthat::test_that("multiple covariates and ambiguous labels retain exact keys", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:4, R = 1:4, group_id = c("A; sex=F", "A", "A; sex=F", "A"),
    sex = c("M", "F\";\nM", "M", "F\";\nM"), categories = c(TRUE, FALSE, TRUE, FALSE))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ group_id + sex + categories, d)
  s <- summary(x); text <- capture.output(print(x))
  testthat::expect_identical(s$table$categories, x$groups$categories)
  for (g in seq_len(nrow(x$groups))) {
    testthat::expect_false(any(startsWith(text, paste0(x$groups$group_id[g], ": "))))
    for (v in c("group_id", "sex")) testthat::expect_true(any(grepl(
      encodeString(as.character(x$groups$categories[[g]][[v]]), quote = '"'), text, fixed = TRUE)))
  }
  testthat::expect_true(any(grepl('"categories"=FALSE', text, fixed = TRUE)))
  testthat::expect_equal(nrow(s$table), 2)
})

testthat::test_that("extreme weights unlimited regions and zero masses are preserved", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 2, 4, 6), R = c(1, 2, Inf, 6), g = c("A", "A", "B", "zero"),
    w = c(.Machine$double.xmax, .Machine$double.xmax, 1, 0))
  x <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w)); s <- summary(x)
  testthat::expect_identical(s$table$weight_sum[1], Inf); testthat::expect_false(s$table$sum_finite[1])
  testthat::expect_identical(s$summaries$g2$regions$right, Inf)
  testthat::expect_identical(s$summaries$g1, summary(x$fits$g1))
  testthat::expect_true(any(grepl("Inf (not representable as a finite double)", capture.output(print(s, details = TRUE)), fixed = TRUE)))
  # Structural fixture: likelihood/KKT are deliberately not re-authenticated.
  x$fits$g1$mass <- c(1, 0); s <- summary(x)
  testthat::expect_identical(s$summaries$g1$regions$mass, c(1, 0)); testthat::expect_equal(s$table$n_regions[1], 2)
})

testthat::test_that("malformed grouped structures fail before any printing", {
  testthat::skip_if_not_installed("survival")
  x <- gs_fit()
  mutations <- list(
    function(z) { z$groups$group_id[2] <- "g1"; z },
    function(z) { z$groups$n_active <- matrix(z$groups$n_active); z },
    function(z) { z$groups$n_zero[1] <- 20L; z },
    function(z) { z$groups$converged[1] <- NA; z },
    function(z) { z$groups$status[3] <- "maxit_reached"; z },
    function(z) { z$fits[3] <- list(z$fits[[1]]); z },
    function(z) { z$fits[1] <- list(NULL); z },
    function(z) { names(z$fits) <- rev(names(z$fits)); z },
    function(z) { z$rows[[1]] <- rev(z$rows[[1]]); z },
    function(z) { z$rows[[2]][1] <- z$rows[[1]][1]; z },
    function(z) { z$rows[[1]][1] <- 1.5; z },
    function(z) { z$groups$categories[[2]] <- z$groups$categories[[1]]; z },
    function(z) { z$group_levels$g$unused <- character(); z },
    function(z) { z$group_levels$g$levels <- rev(z$group_levels$g$levels); z },
    function(z) { z$diagnostics$n_fitted <- 3L; z },
    function(z) { z$diagnostics$nonconverged_groups <- "g1"; z },
    function(z) { z$diagnostics$warnings[[1]] <- NA_character_; z },
    function(z) { z$diagnostics$warnings[[3]] <- "unexpected"; z },
    function(z) { z$control$trace <- NA; z },
    function(z) { z$control$tol <- z$control$tol / 2; z },
    function(z) { z$time_origin <- -1; z },
    function(z) { z$fits[[1]]$mass <- c(-1, 2); z },
    function(z) { z$fits[[1]]$regions$right[1] <- -Inf; z },
    function(z) { z$fits[[1]]$data$id[1] <- z$fits[[2]]$data$id[1]; z })
  for (change in mutations) {
    bad <- change(x); testthat::expect_error(summary(bad), "Invalid grouped")
    output <- character()
    testthat::expect_error(output <- capture.output(print(bad)), "Invalid grouped")
    testthat::expect_length(output, 0)
  }
})

testthat::test_that("summary tables must agree exactly with stored marginal summaries", {
  testthat::skip_if_not_installed("survival")
  s <- summary(gs_fit())
  for (nm in setdiff(names(s$table), "categories")) {
    bad <- s
    if (is.logical(bad$table[[nm]])) bad$table[[nm]][1] <- !bad$table[[nm]][1]
    else if (is.character(bad$table[[nm]])) bad$table[[nm]][1] <- "corrupt"
    else bad$table[[nm]][1] <- bad$table[[nm]][1] + 1
    testthat::expect_error(print(bad), "table disagrees")
  }
  bad <- s; bad$table$categories[[1]] <- bad$table$categories[[2]]
  testthat::expect_error(print(bad), "table disagrees")
  bad <- s; bad$summaries[3] <- list(bad$summaries[[1]])
  testthat::expect_error(print(bad), "NULL")
  bad <- s; bad$summaries[[1]]$regions$mass[1] <- -1
  testthat::expect_error(print(bad), "g1.*mass")
  bad <- s; bad$summaries[[1]]$censoring_counts$n[1] <- 100
  testthat::expect_error(print(bad), "censoring_counts")
})

testthat::test_that("print arguments and unknown promises are rejected", {
  testthat::skip_if_not_installed("survival")
  x <- gs_fit(); s <- summary(x)
  for (digits in list(-1, 23, 1.5, NA, Inf, TRUE, matrix(3))) {
    testthat::expect_error(print(x, digits = digits), "digits"); testthat::expect_error(print(s, digits = digits), "digits")
  }
  for (limit in list(0, -1, NA, 1.5, TRUE, matrix(3))) testthat::expect_error(print(s, max_regions = limit), "max_regions")
  testthat::expect_error(summary(x, times = stop("must not evaluate")), "Unknown summary")
  testthat::expect_error(print(x, max_regions = 3), "Unknown summary")
  testthat::expect_error(print(s, unknown = stop("must not evaluate")), "Unknown summary")
  testthat::expect_error(summary(x, stop("must not evaluate")), "position")
})

testthat::test_that("seeded and single-group summaries agree with marginal methods", {
  testthat::skip_if_not_installed("survival")
  set.seed(20261115)
  for (i in 1:20) {
    d <- data.frame(L = 1:12, R = 1:12, g = factor(sample(rep(c("A", "B", "C"), each = 4))), w = sample(0:5, 12, replace = TRUE))
    d$w[match(levels(d$g), d$g)] <- 1
    x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w); s <- summary(x)
    for (g in seq_along(x$fits)) {
      ref <- summary(x$fits[[g]])
      testthat::expect_identical(s$summaries[[g]], ref)
      testthat::expect_identical(s$table$loglik[g], x$fits[[g]]$loglik)
      testthat::expect_identical(s$table$n_active[g], sum(x$fits[[g]]$data$weight > 0))
      testthat::expect_identical(s$table$weight_sum[g], ref$weight_summary$sum)
    }
    testthat::expect_silent(capture.output(print(s, max_regions = 1)))
  }
  d <- data.frame(L = c(1, 2), R = c(1, Inf), g = TRUE)
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  testthat::expect_identical(summary(x)$summaries[[1]], summary(x$fits[[1]]))
})

testthat::test_that("origin censoring storage and tiny weights retain marginal contracts", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(NA, 1, 2, 3, NA, 1, 2, 3),
    R = c(1, 1, 3, Inf, 1, 1, 3, Inf),
    g = ordered(rep(c("B", "A"), each = 4), levels = c("A", "unused", "B")),
    w = rep(c(1, 2, 0, 1) * .Machine$double.xmin, 2))
  for (mode in c("dense", "auto", if (requireNamespace("Matrix", quietly = TRUE)) "sparse")) {
    x <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g,
      d, weights = w, time_origin = 0, representation = mode))
    s <- gs_capture(summary(x))$value
    testthat::expect_identical(s$time_origin, 0)
    testthat::expect_identical(s$group_levels$g$type, "ordered")
    for (g in seq_along(x$fits)) {
      testthat::expect_identical(s$summaries[[g]], suppressWarnings(summary(x$fits[[g]])))
      testthat::expect_identical(s$table$representation[g], x$fits[[g]]$representation)
      testthat::expect_identical(s$summaries[[g]]$censoring_counts$n, c(1L, 1L, 1L, 1L))
      testthat::expect_equal(s$table$weight_sum[g], sum(d$w[x$rows[[g]]]), tolerance = 0)
    }
    testthat::expect_silent(capture.output(print(s)))
  }
})

testthat::test_that("factor subclasses accepted by grouped estimation remain supported", {
  testthat::skip_if_not_installed("survival")
  for (ordered in c(FALSE, TRUE)) {
    d <- data.frame(L = 1:4, R = 1:4,
      g = factor(c("A", "B", "A", "B"), levels = c("B", "unused", "A"), ordered = ordered))
    class(d$g) <- c("custom_factor", class(d$g))
    x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
    s <- summary(x)
    testthat::expect_identical(s$groups, x$groups)
    testthat::expect_identical(s$group_levels, x$group_levels)
    for (g in seq_along(x$fits)) testthat::expect_identical(s$summaries[[g]], summary(x$fits[[g]]))
    testthat::expect_silent(capture.output(print(s)))
  }
})
