# Independent geometric probabilities: no support patterns or incidence matrix.

testthat::test_that("public fields are aligned with all four internal contracts", {
  L <- c(NA, 1, 2, 5, 3); R <- c(2, 1, 4, Inf, 3)
  w <- c(1, 2, 3, 4, 0); ids <- c("a", "b", "c", "d", "unused")
  x <- .ic_validate(L, R, w, ids, time_origin = 0)
  s <- .ic_support(x, positive_weights_only = TRUE)
  a <- .ic_incidence(x, s, "dense")
  em <- .turnbull_em(a, tol = 1e-9, trace = TRUE)
  f <- turnbull(L, R, weights = w, ids = ids, time_origin = 0,
                representation = "dense", tol = 1e-9, trace = TRUE)
  testthat::expect_s3_class(f, "survic_turnbull")
  testthat::expect_named(f, c("call", "data", "regions", "mass", "active_rows",
    "fitted_probabilities", "loglik", "converged", "iterations", "status",
    "kkt_residual", "gradient", "loglik_change", "mass_change", "dimensions",
    "time_origin", "representation", "control", "diagnostics", "history"))
  testthat::expect_identical(f$data, x)
  testthat::expect_identical(f$regions, s$intervals)
  for (name in setdiff(names(em), "diagnostics")) testthat::expect_identical(f[[name]], em[[name]])
  testthat::expect_identical(f$active_rows, a$rows)
  testthat::expect_identical(f$fitted_probabilities, as.numeric(a$A %*% em$mass))
  testthat::expect_equal(f$fitted_probabilities, public_geometric_probabilities(f), tolerance = 1e-14)
  testthat::expect_identical(f$diagnostics$support, s$diagnostics)
  testthat::expect_identical(f$diagnostics$incidence, a[c("nnz", "density")])
  testthat::expect_identical(f$diagnostics$em, em$diagnostics)
  testthat::expect_identical(f$dimensions, c(n_observations = 5L, n_active = 4L, n_regions = ncol(a$A)))
  testthat::expect_identical(f$control, list(init = NULL, tol = 1e-9, maxit = 10000L,
                                           representation = "dense", trace = TRUE))
  testthat::expect_false(any(c("A", "patterns", "support", "incidence") %in% names(f)))
  testthat::expect_identical(f$call[[1]], as.name("turnbull"))
})

testthat::test_that("Surv interval2 and numeric inputs have identical mathematical results", {
  testthat::skip_if_not_installed("survival")
  L <- c(NA, 1, 2, 5); R <- c(2, 1, 4, Inf)
  y <- survival::Surv(L, R, type = "interval2")
  before <- y
  f <- turnbull(y, weights = c(1, 2, 3, 4), time_origin = 0)
  g <- turnbull(L, R, weights = c(1, 2, 3, 4), time_origin = 0)
  f$call <- g$call <- NULL
  testthat::expect_identical(f, g)
  testthat::expect_identical(y, before)
  testthat::expect_error(turnbull(y, right = R), "Do not supply")
  testthat::expect_error(turnbull(survival::Surv(1:3, c(1, 0, 1))), "interval-censoring type")
})

testthat::test_that("zero-weight data are retained without artificial within-region probabilities", {
  f <- turnbull(c(1, 3), c(5, 3), weights = c(1, 0), ids = c("active", "zero"))
  testthat::expect_identical(f$active_rows, 1L)
  testthat::expect_identical(f$data$id, c("active", "zero"))
  testthat::expect_identical(f$data$weight, c(1, 0))
  testthat::expect_identical(f$fitted_probabilities, 1)
  testthat::expect_identical(f$mass, 1)
  testthat::expect_identical(f$regions$left, 1)
  testthat::expect_identical(f$regions$right, 5)
  testthat::expect_false(f$regions$point)
  testthat::expect_false(f$regions$left_closed)
  testthat::expect_true(f$regions$right_closed)
  testthat::expect_identical(f$iterations, 0L)
  testthat::expect_true(is.na(f$loglik_change) && is.na(f$mass_change))
  testthat::expect_null(f$history)
  testthat::expect_error(turnbull(c(1, 5), c(2, 3), weights = c(1, 0)), "left <= right")
  testthat::expect_error(turnbull(1:2, 1:2, weights = c(0, 0)), "positive")
})

testthat::test_that("origin, closure, exact observations and tails remain explicit", {
  f <- turnbull(c(NA, 0, 2), c(0, Inf, 2), weights = c(2, 3, 0), time_origin = 0)
  testthat::expect_equal(f$mass, c(.4, .6), tolerance = 1e-12)
  testthat::expect_identical(f$regions$left, c(0, 0))
  testthat::expect_identical(f$regions$right, c(0, Inf))
  testthat::expect_identical(f$regions$left_closed, c(TRUE, FALSE))
  testthat::expect_identical(f$regions$right_closed, c(TRUE, FALSE))
  testthat::expect_identical(f$regions$point, c(TRUE, FALSE))
  testthat::expect_identical(f$time_origin, 0)
  testthat::expect_equal(f$fitted_probabilities, public_geometric_probabilities(f))
  f <- turnbull(c(-2, 1), c(-2, 1), weights = c(1, 3))
  testthat::expect_equal(f$mass, c(.25, .75))
  testthat::expect_identical(f$regions$left, c(-2, 1))
  testthat::expect_error(turnbull(-2, -2, time_origin = 0), "time_origin")
  f <- turnbull(1:3, rep(Inf, 3))
  testthat::expect_identical(f$regions$left, 3)
  testthat::expect_identical(f$regions$right, Inf)
  testthat::expect_false(f$regions$left_closed || f$regions$right_closed)
})

testthat::test_that("nonconvergence warns while retaining usable diagnostics", {
  L <- c(1, 0, 1, 3); R <- c(1, 2, 3, 3)
  testthat::expect_warning(f <- turnbull(L, R, maxit = 2, tol = 1e-12, trace = TRUE),
                           "EM did not converge.*maxit_reached")
  testthat::expect_false(f$converged)
  testthat::expect_identical(f$status, "maxit_reached")
  testthat::expect_identical(f$iterations, 2L)
  testthat::expect_gt(f$kkt_residual, f$control$tol)
  testthat::expect_equal(sum(f$mass), 1)
  testthat::expect_identical(nrow(f$history), 3L)
  testthat::expect_output(print(f), "NOT CONVERGED")
  testthat::expect_warning(s <- summary(f), "convergence has not been confirmed")
  testthat::expect_output(print(s), "NOT CONVERGED")
  # An exact boundary solution retains its zero-mass middle region.
  g <- turnbull(L, R, init = c(.5, 0, .5))
  testthat::expect_true(g$converged)
  testthat::expect_identical(g$mass, c(.5, 0, .5))
  testthat::expect_identical(summary(g)$regions$mass, g$mass)
  testthat::expect_identical(nrow(summary(g)$regions), 3L)
})

testthat::test_that("summary and print dispatch preserve the fit and return values", {
  f <- turnbull(c(1, 4), c(3, Inf), weights = c(2, 1))
  before <- f
  s <- summary(f)
  testthat::expect_s3_class(s, "summary_survic_turnbull")
  testthat::expect_identical(s$regions[names(f$regions)], f$regions)
  testthat::expect_identical(s$regions$mass, f$mass)
  testthat::expect_identical(s$diagnostics, f$diagnostics)
  testthat::expect_identical(s$converged, f$converged)
  testthat::expect_identical(s$loglik, f$loglik)
  testthat::expect_false(any(c("data", "history", "fitted_probabilities") %in% names(s)))
  out <- capture.output(ret <- withVisible(print(f)))
  testthat::expect_false(ret$visible)
  testthat::expect_identical(ret$value, f)
  testthat::expect_false(any(grepl("weighted log-likelihood", out, fixed = TRUE)))
  out <- capture.output(ret <- withVisible(print(s)))
  testthat::expect_false(ret$visible)
  testthat::expect_identical(ret$value, s)
  testthat::expect_true(any(grepl("interval +mass", out)))
  testthat::expect_identical(f, before)
  for (d in list(NA, Inf, -1, 23, 1.5, "4", c(3, 4), matrix(4))) {
    testthat::expect_error(print(f, digits = d), "digits")
    testthat::expect_error(print(s, digits = d), "digits")
  }
  # Displaying a recorded diagnostic does not recompute or hide it.
  f$diagnostics$em$loglik_monotonicity_warning <- TRUE
  testthat::expect_output(print(f, details = TRUE), "likelihood decrease")
  testthat::expect_output(print(summary(f, details = TRUE)), "likelihood decrease")
})

testthat::test_that("consolidated summaries preserve fields and count censoring and weights", {
  f <- turnbull(c(1,2,NA,5,9), c(1,4,3,Inf,9), weights = c(2,0,3,4,0), trace = TRUE)
  before <- serialize(f, NULL)
  s <- summary(f)
  existing <- c("call", "regions", "loglik", "converged", "iterations", "status",
    "kkt_residual", "gradient", "loglik_change", "mass_change", "dimensions",
    "time_origin", "representation", "control", "diagnostics")
  testthat::expect_named(s, c(existing, "censoring_counts", "weight_summary"))
  for (field in setdiff(existing, "regions")) testthat::expect_identical(s[[field]], f[[field]])
  testthat::expect_identical(s$regions[names(f$regions)], f$regions)
  testthat::expect_identical(s$regions$mass, f$mass)
  testthat::expect_identical(s$censoring_counts,
    data.frame(type = c("exact","interval","left","right"), n = c(2L,1L,1L,1L),
               n_active = c(1L,0L,1L,1L)))
  testthat::expect_identical(s$weight_summary, list(n_positive = 3L, n_zero = 2L,
    min_positive = 2, max_positive = 4, sum = 9, sum_finite = TRUE,
    all_positive_equal = FALSE, all_positive_unit = FALSE))
  testthat::expect_identical(serialize(f, NULL), before)
  testthat::expect_false(any(c("data","history","fitted_probabilities","mass") %in% names(s)))
  returned <- withVisible(summary(f))
  testthat::expect_true(returned$visible)
  testthat::expect_s3_class(returned$value, "summary_survic_turnbull")
  for (w in list(c(1,1), c(2,2), c(1,0))) {
    z <- summary(turnbull(1:2, 1:2, weights = w))$weight_summary
    testthat::expect_true(z$all_positive_equal)
    testthat::expect_identical(z$all_positive_unit, all(w[w>0] == 1))
    testthat::expect_equal(z$n_zero, sum(w==0))
  }
})

testthat::test_that("weight totals and printing remain honest at numerical extremes", {
  for (weights in list(c(1e308,1e308), c(1e308,1),
                       rep(.Machine$double.xmin*.Machine$double.eps, 2))) {
    f <- turnbull(1:2, 1:2, weights = weights)
    s <- summary(f); before <- serialize(s, NULL)
    testthat::expect_identical(s$weight_summary$sum, sum(weights))
    testthat::expect_identical(s$weight_summary$sum_finite, is.finite(sum(weights)))
    text <- capture.output(print(s, digits = 17, details = TRUE))
    testthat::expect_identical(serialize(s, NULL), before)
    testthat::expect_true(any(grepl("Weights:", text, fixed = TRUE)))
    if (!is.finite(sum(weights))) {
      testthat::expect_true(any(grepl("not representable as a finite double", text, fixed = TRUE)))
    }
  }
  f <- turnbull(c(1,4,7), c(3,6,9), weights = c(1,2,7))
  s <- summary(f); before <- serialize(s, NULL)
  capture.output(print(s, digits = 1))
  capture.output(print(s, digits = 22))
  testthat::expect_identical(serialize(s, NULL), before)
  testthat::expect_identical(s$regions$mass, f$mass)
})

testthat::test_that("summary printing limits only displayed regions", {
  f <- turnbull(1:25, 1:25)
  s <- summary(f); before <- serialize(s, NULL)
  printed_rows <- function(text) sum(grepl("^ *[0-9]+ +\\[", text))
  text <- capture.output(vis <- withVisible(print(s)))
  testthat::expect_false(any(grepl("omitted", text, fixed = TRUE)))
  testthat::expect_equal(printed_rows(text), 25L)
  testthat::expect_false(vis$visible)
  testthat::expect_identical(vis$value, s)
  text <- capture.output(print(s, max_regions = 1))
  testthat::expect_true(any(grepl("1 of 25 regions shown; 24 omitted", text, fixed = TRUE)))
  testthat::expect_equal(printed_rows(text), 1L)
  for (limit in c(25, Inf)) {
    text <- capture.output(print(s, max_regions = limit))
    testthat::expect_false(any(grepl("omitted", text, fixed = TRUE)))
    testthat::expect_equal(printed_rows(text), 25L)
  }
  testthat::expect_identical(nrow(s$regions), 25L)
  testthat::expect_identical(serialize(s, NULL), before)
  for (limit in list(0, -1, -Inf, NA_real_, NaN, 1.5, TRUE, "20", c(1,2), matrix(1), 1+1i)) {
    testthat::expect_error(print(s, max_regions = limit), "max_regions")
  }
})

testthat::test_that("summary warns once and print never emits a second warning", {
  f <- suppressWarnings(turnbull(c(1,0,1,3), c(1,2,3,3), maxit = 1L, tol = 1e-12))
  before <- serialize(f, NULL); warnings <- character()
  s <- withCallingHandlers(summary(f), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  testthat::expect_length(warnings, 1L)
  testthat::expect_match(warnings, "convergence has not been confirmed")
  warnings <- character()
  text <- withCallingHandlers(capture.output(print(s)), warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning")
  })
  testthat::expect_length(warnings, 0L)
  testthat::expect_true(any(grepl("NOT CONVERGED", text, fixed = TRUE)))
  testthat::expect_identical(serialize(f, NULL), before)
  testthat::expect_identical(s$regions$mass, f$mass)
  # A consistent synthetic diagnostic exercises unrepresentable scores without
  # pretending to recompute a KKT certificate from the original observations.
  f$gradient[1] <- Inf; f$kkt_residual <- Inf; f$diagnostics$em$gradient_finite <- FALSE
  f$diagnostics$em$loglik_monotonicity_warning <- TRUE
  testthat::expect_warning(s <- summary(f), "convergence has not been confirmed")
  testthat::expect_identical(s$kkt_residual, Inf)
  text <- capture.output(print(s, details = TRUE))
  testthat::expect_true(any(grepl("gradient is not finite", text, fixed = TRUE)))
  testthat::expect_true(any(grepl("likelihood decrease", text, fixed = TRUE)))
  z <- summary(turnbull(c(1,8), c(2,Inf)))
  testthat::expect_identical(z$regions$right[2], Inf)
  testthat::expect_output(print(z), "Inf")
  z <- summary(turnbull(c(1,0,1,3), c(1,2,3,3), init = c(.5,0,.5)))
  testthat::expect_identical(z$regions$mass, c(.5,0,.5))
  testthat::expect_output(print(z), "1 exactly zero")
})

testthat::test_that("summary methods reject unused promises without evaluating them", {
  f <- turnbull(1,2); s <- summary(f)
  testthat::expect_error(summary(f, times = stop("evaluated")), "Unknown summary argument.*times")
  testthat::expect_error(summary(f, stop("evaluated")), "Unknown summary argument.*position 1")
  testthat::expect_error(print(s, times = stop("evaluated")), "Unknown summary argument.*times")
  testthat::expect_equal(attr(summary(f, digits = 3), "print_options")$digits, 3)
  testthat::expect_error(print(s, unexpected = TRUE), "Unknown summary argument.*unexpected")
})

testthat::test_that("summary and summary print validate the fields they consume", {
  f <- turnbull(c(1,4), c(3,6))
  for (method in c("summary", "print")) {
    base <- if (method == "summary") f else summary(f)
    invoke <- if (method == "summary") summary else print
    for (field in c("regions","loglik","dimensions","diagnostics","gradient","control")) {
      bad <- base; bad[[field]] <- NULL
      testthat::expect_error(invoke(bad), "Invalid summary input")
    }
    bad <- base; bad$regions$left <- matrix(c(1,4))
    testthat::expect_error(invoke(bad), "regions\\$left")
    bad <- base; bad$regions$region <- c(1L,1L)
    testthat::expect_error(invoke(bad), "regions\\$region")
    bad <- base; bad$regions$left[2] <- 2
    testthat::expect_error(invoke(bad), "disjointness")
    bad <- base; bad$regions$point[1] <- TRUE
    testthat::expect_error(invoke(bad), "endpoints/flags")
    bad <- base; bad$dimensions["n_regions"] <- 9L
    testthat::expect_error(invoke(bad), "dimensions")
    bad <- base; bad$converged <- FALSE
    testthat::expect_error(invoke(bad), "convergence metadata")
    bad <- base; bad$iterations <- 1.5
    testthat::expect_error(invoke(bad), "iterations")
    bad <- base; bad$diagnostics$em$n_regions <- 9
    testthat::expect_error(invoke(bad), "diagnostics\\$em\\$n_regions")
    bad <- base; bad$diagnostics$em$loglik_monotonicity_warning <- NA
    testthat::expect_error(invoke(bad), "diagnostics\\$em flags")
  }
  for (mass in list(c(1,1), c(-1,2), c(NA_real_,1), matrix(c(.5,.5)))) {
    bad <- f; bad$mass <- mass
    testthat::expect_error(summary(bad), "mass")
  }
  bad <- f; bad$data$weight[1] <- -1
  testthat::expect_error(summary(bad), "weight")
  bad <- f; bad$data$type[1] <- "unknown"
  testthat::expect_error(summary(bad), "type")
  bad <- f; bad$active_rows <- 2:1
  testthat::expect_error(summary(bad), "active_rows")
  bad <- f; names(bad)[2] <- "regions"
  testthat::expect_error(summary(bad), "object")
  s <- summary(f)
  for (field in c("n", "n_active")) {
    bad <- s; bad$censoring_counts[[field]][1] <- 9L
    testthat::expect_error(print(bad), "censoring_counts")
  }
  for (field in c("n_positive","n_zero","min_positive","max_positive","sum")) {
    bad <- s; bad$weight_summary[[field]] <- -1
    testthat::expect_error(print(bad), "weight_summary")
  }
  bad <- s; bad$weight_summary$sum <- Inf; bad$weight_summary$sum_finite <- FALSE
  testthat::expect_error(print(bad), "weight_summary\\$sum")
  bad <- s; bad$weight_summary$sum <- .1
  testthat::expect_error(print(bad), "weight_summary\\$sum")
  bad <- s; bad$regions$mass <- c(0,0)
  testthat::expect_error(print(bad), "mass")
})

testthat::test_that("summary paths never call estimators or survival evaluation", {
  f <- turnbull(c(1,4), c(3,6))
  method <- getS3method("summary", "survic_turnbull")
  printer <- getS3method("print", "summary_survic_turnbull")
  e <- new.env(parent = environment(method))
  checker <- get(".turnbull_summary_check", envir = environment(method))
  environment(checker) <- e; e$.turnbull_summary_check <- checker
  environment(method) <- e; environment(printer) <- e
  for (name in c("turnbull", ".ic_validate", ".ic_support", ".ic_incidence", ".turnbull_em", "surv_at")) {
    e[[name]] <- function(...) stop("unexpected estimator/evaluation call")
  }
  s <- method(f)
  testthat::expect_s3_class(s, "summary_survic_turnbull")
  testthat::expect_identical(s$kkt_residual, f$kkt_residual)
  testthat::expect_identical(s$loglik, f$loglik)
  text <- capture.output(printer(s))
  testthat::expect_true(any(grepl("Support regions", text, fixed = TRUE)))
})

testthat::test_that("seeded summaries agree with direct counting and preserve precision", {
  set.seed(20261116)
  for (i in 1:30) {
    n <- sample(3:15, 1); L <- sample(0:8, n, TRUE); R <- L+sample(0:3, n, TRUE)
    kind <- sample(1:4, n, TRUE); L[kind==3] <- -Inf; R[kind==4] <- Inf
    w <- sample(c(0,.25,1,5), n, TRUE); w[1] <- 1
    f <- suppressWarnings(turnbull(L,R,weights=w,maxit=100L))
    before <- serialize(f,NULL); s <- suppressWarnings(summary(f))
    for (j in seq_len(nrow(s$censoring_counts))) {
      code <- s$censoring_counts$type[j]
      testthat::expect_equal(s$censoring_counts$n[j], sum(f$data$type==code))
      testthat::expect_equal(s$censoring_counts$n_active[j], sum(f$data$type==code & w>0))
    }
    testthat::expect_identical(s$regions$mass, f$mass)
    testthat::expect_identical(s$loglik, f$loglik)
    testthat::expect_identical(s$kkt_residual, f$kkt_residual)
    testthat::expect_identical(s$weight_summary$sum, sum(w))
    testthat::expect_identical(serialize(f,NULL), before)
  }
})

testthat::test_that("public errors and extreme starts are delegated to validated modules", {
  testthat::expect_error(turnbull(matrix(1), 1), "without dimensions")
  testthat::expect_error(turnbull(1:2, 1:2, ids = c("a", "a")), "unique")
  testthat::expect_error(turnbull(1:2, 1:2, tol = NA), "tol")
  testthat::expect_error(turnbull(1:2, 1:2, maxit = 0), "maxit")
  testthat::expect_error(turnbull(1:2, 1:2, representation = "other"), "arg")
  testthat::expect_error(turnbull(1:2, 1:2, weights = c(1e308, 1e-308)), "weights underflow")
  testthat::expect_error(turnbull(1:3, 1:3, init = c(1e308, 1e-308, 1e308)), "initial masses underflow")
  f <- turnbull(1:2, 1:2, init = c(1e-320, 1), trace = TRUE)
  testthat::expect_equal(f$mass, c(.5, .5))
  testthat::expect_identical(f$diagnostics$em$n_posterior_updates, 1L)
  testthat::expect_identical(f$history$kkt_residual[1], Inf)
  testthat::expect_true(f$converged)
})

testthat::test_that("public dense sparse and auto choices preserve the estimator", {
  testthat::skip_if_not_installed("Matrix")
  for (z in list(list(L = 1:200, R = 1:200), list(L = rep(1, 10), R = rep(4, 10)))) {
    fits <- lapply(c("dense", "sparse", "auto"), function(fmt) turnbull(z$L, z$R, representation = fmt))
    for (f in fits[-1]) {
      testthat::expect_identical(f$regions, fits[[1]]$regions)
      testthat::expect_equal(f$mass, fits[[1]]$mass, tolerance = 1e-12)
      testthat::expect_equal(f$fitted_probabilities, fits[[1]]$fitted_probabilities, tolerance = 1e-12)
      testthat::expect_equal(f$loglik, fits[[1]]$loglik, tolerance = 1e-12)
    }
    testthat::expect_identical(fits[[3]]$control$representation, "auto")
    testthat::expect_identical(fits[[3]]$representation, if (length(z$L) == 200) "sparse" else "dense")
  }
})

# Use the external distribution's jump masses to calculate observation likelihoods.
public_survival_comparison <- function(fit) {
  x <- fit$data[fit$active_rows, , drop = FALSE]
  y <- if (all(x$type %in% c("exact", "right"))) {
    survival::Surv(x$left, x$type == "exact")
  } else survival::Surv(x$left, x$right, type = "interval2")
  weights <- x$weight
  sf <- survival::survfit(y ~ 1, weights = weights, conf.type = "none", se.fit = FALSE, timefix = FALSE)
  jumps <- -diff(c(1, sf$surv)); tail_mass <- sf$surv[length(sf$surv)]
  q <- vapply(seq_len(nrow(x)), function(i) {
    hit <- switch(x$type[i], exact = sf$time == x$left[i], left = sf$time <= x$right[i],
                  interval = sf$time > x$left[i] & sf$time <= x$right[i], right = sf$time > x$left[i])
    sum(jumps[hit]) + if (x$type[i] == "right") tail_mass else 0
  }, numeric(1))
  r <- fit$regions
  geometry <- t(matrix(vapply(seq_len(nrow(x)), function(i) {
    above <- r$left > x$left[i] | (r$left == x$left[i] & !r$left_closed)
    switch(x$type[i], exact = r$point & r$left == x$left[i], left = r$right <= x$right[i],
           right = above, interval = above & r$right <= x$right[i])
  }, logical(nrow(r))), nrow = nrow(r), ncol = nrow(x)))
  projected <- numeric(nrow(r)); off_support <- 0; comparable <- TRUE
  for (k in which(jumps > 0)) {
    tt <- sf$time[k]
    region <- which((tt > r$left | (tt == r$left & r$left_closed)) &
                    (tt < r$right | (tt == r$right & r$right_closed)))
    if (!length(region)) {
      off_support <- off_support + jumps[k]
      # survfit may stop with tiny mass in a dominated elementary cell.
      # Its transfer to a containing incidence pattern cannot reduce likelihood.
      hit <- vapply(seq_len(nrow(x)), function(i) switch(x$type[i],
        exact = tt == x$left[i], left = tt <= x$right[i],
        right = tt > x$left[i], interval = tt > x$left[i] && tt <= x$right[i]), logical(1))
      region <- which(vapply(seq_len(nrow(r)), function(j)
        all(!hit | geometry[, j]) && any(!hit & geometry[, j]), logical(1)))
    }
    if (!length(region)) comparable <- FALSE else projected[region[1]] <- projected[region[1]] + jumps[k]
  }
  if (tail_mass > 0) {
    region <- which(r$right == Inf)
    if (!length(region)) comparable <- FALSE else projected[region[1]] <- projected[region[1]] + tail_mass
  }
  projected_q <- as.numeric(geometry %*% projected)
  list(q = q, loglik = sum(weights/sum(weights)*log(q)),
       regions_comparable = comparable, off_support_mass = off_support,
       projected_q = projected_q, projected_mass = projected,
       projected_loglik = sum(weights/sum(weights)*log(projected_q)))
}

testthat::test_that("13 external survival fits respect support regions and likelihoods", {
  testthat::skip_if_not_installed("survival")
  cases <- list(exact = list(L = c(1, 1, 2, 3), R = c(1, 1, 2, 3)),
                right = list(L = 1:4, R = c(1, Inf, 3, Inf)),
                overlap = list(L = c(1, 2, 4), R = c(3, 5, 6)),
                mixed = list(L = c(NA, 1, 2, 5), R = c(2, 1, 4, Inf)),
                left_interval = list(L = c(NA, NA, 2), R = c(1, 3, 4)))
  for (name in names(cases)) for (weighted in c(FALSE, TRUE)) {
    z <- cases[[name]]; w <- if (weighted) seq_along(z$L) else rep(1, length(z$L))
    f <- turnbull(z$L, z$R, weights = w, maxit = 20000)
    ref <- public_survival_comparison(f)
    testthat::expect_true(f$converged)
    testthat::expect_true(ref$regions_comparable)
    testthat::expect_lt(ref$off_support_mass, 1e-4)
    testthat::expect_equal(sum(ref$projected_mass), 1, tolerance = 1e-12)
    testthat::expect_gte(ref$projected_loglik - ref$loglik, -1e-12)
    testthat::expect_true(all(ref$q > 0))
    testthat::expect_gte(f$loglik - ref$loglik, -1e-7)
    if (name %in% c("exact", "right")) testthat::expect_lt(max(abs(f$fitted_probabilities-ref$q)), 1e-7)
  }
  for (z in list(list(L = c(1, 0, 1, 3), R = c(1, 2, 3, 3), w = rep(1, 4)),
                 list(L = 1:3, R = c(1, 2, Inf), w = c(1, 0, 1)),
                 list(L = 1:3, R = rep(Inf, 3), w = rep(1, 3)))) {
    f <- turnbull(z$L, z$R, weights = z$w, maxit = 20000)
    ref <- public_survival_comparison(f)
    testthat::expect_true(f$converged)
    testthat::expect_true(ref$regions_comparable)
    testthat::expect_lt(ref$off_support_mass, 1e-4)
    testthat::expect_equal(sum(ref$projected_mass), 1, tolerance = 1e-12)
    testthat::expect_gte(ref$projected_loglik - ref$loglik, -1e-12)
    testthat::expect_true(all(ref$q > 0))
    testthat::expect_gte(f$loglik - ref$loglik, -1e-7)
  }
})
