sa_reference_env <- new.env(parent = baseenv())
sys.source(testthat::test_path("fixtures", "surv-at-reference.R"), sa_reference_env)
sa_reference <- sa_reference_env$surv_at

sa_compiled_capture <- function(fn) {
  compiled_fn <- compiler::cmpfun(fn)
  function(expr, fit = NULL, bad = NULL) {
    sa_capture(compiled_fn, expr, fit, bad, compiled = FALSE)
  }
}

sa_grouped <- function() {
  d <- data.frame(L = c(1, 3, NA, 5, 8, 9), R = c(1, 4, 2, Inf, 8, 9),
    g = factor(c("A", "A", "B", "C", "zero", "A"), levels = c("C", "unused", "A", "B", "zero")),
    w = c(1, 2, 1, 1, 0, 0), id = paste0("id-", 6:1))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w, ids = id))
}
sa_nonconverged <- function() {
  d <- data.frame(L = rep(c(1, 0, 1, 3), 2), R = rep(c(1, 2, 3, 3), 2), g = rep(c("A", "B"), each = 4))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, maxit = 1, tol = 1e-12))
}

testthat::test_that("marginal body signature and S3 registrations preserve the frozen engine", {
  marginal <- sa_method("surv_at.survic_turnbull")
  engine <- body(marginal)
  last <- length(engine)
  testthat::expect_identical(engine[[last]], quote(.survic_functional(out, type, converged)))
  engine[[last]] <- quote(out)
  bounds <- which(vapply(as.list(engine), function(e) {
    is.call(e) && identical(e[[1L]], quote(`if`)) && identical(e[[2L]], quote(type == "bounds"))
  }, logical(1L)))
  branch <- engine[[bounds]][[3L]]
  testthat::expect_identical(branch[[length(branch)]], quote(return(.survic_functional(out, type, converged))))
  branch[[length(branch)]] <- quote(return(out))
  engine[[bounds]][[3L]] <- branch
  # The exact normalization check is tested separately. The rest of the
  # engine must still match the frozen reference.
  without_mass_comparison <- function(code) {
    statements <- as.list(code)
    from <- which(vapply(statements, identical, logical(1),
                         quote(total_mass <- sum(mass))))
    to <- which(vapply(statements, identical, logical(1),
                       quote(L <- tab$left)))
    stopifnot(length(from) == 1L, length(to) == 1L, from < to)
    as.call(statements[-seq.int(from + 1L, to - 1L)])
  }
  testthat::expect_identical(without_mass_comparison(engine),
                             without_mass_comparison(body(sa_reference)))
  for (fn in list(surv_at, marginal, sa_method("surv_at.default"), sa_method("surv_at.survic_turnbull_grouped")))
    testthat::expect_identical(formals(fn), formals(sa_reference))
  for (cls in c("survic_turnbull", "survic_turnbull_grouped", "default")) {
    registered <- utils::getS3method("surv_at", cls)
    testthat::expect_identical(registered, sa_method(paste0("surv_at.", cls)))
  }
  testthat::expect_false(any(grepl("reference", ls(environment(surv_at), all.names = TRUE))))
  x <- turnbull(1, 3); class(x) <- c("custom_turnbull", class(x))
  capture_reference <- sa_compiled_capture(sa_reference)
  capture_generic <- sa_compiled_capture(surv_at)
  capture_default <- sa_compiled_capture(sa_method("surv_at.default"))
  for (kind in c("step", "linear", "bounds")) {
    expr <- substitute(F(x, c(2, 1, 2), K), list(K = kind))
    testthat::expect_identical(capture_generic(expr, x), capture_reference(expr, x))
  }
  for (expr in list(quote(F(list(), 1)), quote(F(list(), 1, "wrong"))))
    testthat::expect_identical(capture_default(expr), capture_reference(expr))
})

testthat::test_that("marginal values attributes and warning conditions agree exactly", {
  fits <- list(turnbull(c(1, 4), c(3, 7)), turnbull(c(1, 3), c(1, Inf)),
    turnbull(c(NA, 3), c(2, 4)), turnbull(c(-1e308, 1e308), c(1e308, 1e308)),
    suppressWarnings(turnbull(c(1, 0, 1, 3), c(1, 2, 3, 3), maxit = 1, tol = 1e-12)))
  capture_reference <- sa_compiled_capture(sa_reference)
  capture_generic <- sa_compiled_capture(surv_at)
  capture_marginal <- sa_compiled_capture(sa_method("surv_at.survic_turnbull"))
  for (fit in fits[c(1L, 5L)]) {
    before <- sa_snapshot(fit)
    for (times in list(c(7, 0, 3, 3, -1, 1e308), numeric(), c(a = 2L, b = 1L))) {
      for (kind in c("step", "linear", "bounds")) {
        expr <- substitute(F(x, T, K), list(T = times, K = kind))
        ref <- capture_reference(expr, fit)
        testthat::expect_identical(capture_generic(expr, fit), ref)
        testthat::expect_identical(capture_marginal(expr, fit), ref)
      }
    }
    testthat::expect_identical(sa_snapshot(fit), before)
  }
})

testthat::test_that("marginal argument matching missing values and validation order are unchanged", {
  x <- turnbull(c(1, 3), c(2, 4))
  capture_reference <- sa_compiled_capture(sa_reference)
  capture_generic <- sa_compiled_capture(surv_at)
  capture_marginal <- sa_compiled_capture(sa_method("surv_at.survic_turnbull"))
  expressions <- list(quote(F()), quote(F(times = 1)), quote(F(x)), quote(F(object = x, times = )),
    quote(F(type = "wrong")), quote(F(x, 1)), quote(F(x, c(2, 1, 2), "l")),
    quote(F(type = "bounds", times = 1:3, object = x)), quote(F(o = x, ti = 1, ty = "s")),
    quote(F(x, 1, NULL)), quote(F(x, 1, c("step", "linear", "bounds"))),
    quote(F(x, 1, character())), quote(F(x, 1, c("linear", "step"))), quote(F(x, 1, NA_character_)),
    quote(F(x, 1, TRUE)), quote(F(x, 1, "bad")), quote(F(x, 1, extra = stop("unused"))),
    quote(F(x, 1, "step", stop("unused"))), quote(F(x, object = x, times = 1)),
    quote(F(list(), stop("times forced"))), quote(F(list(), NA_real_, "bad")),
    quote(F(stop("object forced"), stop("times forced"), "bad")),
    quote(F(x, stop("times forced"))), quote(F(x, NA_real_)), quote(F(x, Inf)),
    quote(F(x, matrix(1))), quote(F(x, as.Date(1))), quote(F(x, list(1))), quote(F(x, TRUE)))
  for (expr in expressions) {
    ref <- capture_reference(expr, x)
    testthat::expect_identical(capture_generic(expr, x), ref)
    testthat::expect_identical(capture_marginal(expr, x), ref)
  }
  malformed <- list(NULL, list(), 1, structure(1, class = "survic_turnbull"),
    structure(matrix(list(1)), class = c("survic_turnbull", "matrix")), structure(list(), class = "survic_turnbull"))
  bad <- x; bad$mass[1] <- -1; malformed[[length(malformed) + 1L]] <- bad
  bad <- x; bad$regions$right[1] <- -Inf; malformed[[length(malformed) + 1L]] <- bad
  for (bad in malformed) for (expr in list(quote(F(bad)), quote(F(bad, NA_real_)), quote(F(bad, 2)), quote(F(bad, 2, "bad")))) {
    testthat::expect_identical(capture_generic(expr, x, bad), capture_reference(expr, x, bad))
  }
})

testthat::test_that("marginal promises are evaluated once in the original order", {
  x <- turnbull(1, 3)
  observe <- function(fn, invalid = FALSE) {
    events <- character()
    type <- function() { events <<- c(events, "type"); "linear" }
    object <- function() { events <<- c(events, "object"); if (invalid) list() else x }
    times <- function() { events <<- c(events, "times"); c(2, 1) }
    value <- tryCatch(fn(object(), times(), type()), error = function(e) conditionMessage(e))
    list(value = sa_legacy_payload(value), events = events)
  }
  for (invalid in c(FALSE, TRUE)) testthat::expect_identical(observe(surv_at, invalid), observe(sa_reference, invalid))
  forwarding <- function(fn, what) {
    wrapper <- function(arg) if (what == "object") fn(arg, 1) else fn(x, arg)
    tryCatch(wrapper(), error = function(e) list(message = conditionMessage(e), call = conditionCall(e)))
  }
  for (what in c("object", "times")) testthat::expect_identical(forwarding(surv_at, what), forwarding(sa_reference, what))
})

testthat::test_that("marginal interpreted missing-argument conditions also match", {
  previous <- compiler::enableJIT(0)
  on.exit(compiler::enableJIT(previous), add = TRUE)
  functions <- list(sa_reference, surv_at, sa_method("surv_at.survic_turnbull"))
  functions <- lapply(functions, function(f) { body(f) <- body(f); f })
  x <- turnbull(1, 3)
  for (expr in list(quote(F()), quote(F(x)), quote(F(times = 1)), quote(F(x, times = )))) {
    ref <- sa_capture(functions[[1]], expr, x, compiled = FALSE)
    for (f in functions[-1]) testthat::expect_identical(sa_capture(f, expr, x, compiled = FALSE), ref)
  }
})

testthat::test_that("marginal fixed seed data and numerical fixtures retain bitwise results", {
  x <- turnbull(1, 3)
  capture_reference <- sa_compiled_capture(sa_reference)
  capture_generic <- sa_compiled_capture(surv_at)
  for (lr in list(c(-1e308, 1e308), c(1, 1 + .Machine$double.eps), c(0, .Machine$double.xmin * .Machine$double.eps), c(-Inf, 1), c(1, Inf))) {
    x$regions$left <- lr[1]; x$regions$right <- lr[2]
    x$regions$right_closed <- is.finite(lr[2]); x$regions$unbounded <- any(!is.finite(lr))
    for (kind in c("step", "linear", "bounds")) {
      expr <- substitute(F(x, c(-1e308, 0, 1, 1e308), K), list(K = kind))
      testthat::expect_identical(capture_generic(expr, x), capture_reference(expr, x))
    }
  }
})

testthat::test_that("grouped output preserves keys times states and all three marginal evaluations", {
  testthat::skip_if_not_installed("survival")
  x <- sa_grouped(); before <- sa_snapshot(x); fenv <- environment(x$formula)
  for (times in list(c(9, 1, 3, 0, 3, 6), c(first = 1L, second = 2L), numeric())) {
    for (kind in c("step", "linear", "bounds")) sa_check_groups(x, times, kind)
  }
  testthat::expect_identical(sa_snapshot(x), before)
  testthat::expect_identical(environment(x$formula), fenv)
  z <- surv_at(x, 10)
  testthat::expect_true(any(z$value_status == "undefined_representation" & z$status == "kkt_satisfied"))
  testthat::expect_true(any(z$value_status == "unavailable_fit" & z$status == "no_positive_weight"))
  testthat::expect_identical(sa_capture(surv_at, quote(F(x, numeric())), x)$warnings, list())
})

testthat::test_that("grouped warnings aggregate nonconvergence including empty times", {
  testthat::skip_if_not_installed("survival")
  x <- sa_nonconverged(); before <- sa_snapshot(x)
  capture_generic <- sa_compiled_capture(surv_at)
  for (kind in c("step", "linear", "bounds")) for (times in list(c(0, 2, 4), numeric())) {
    got <- capture_generic(substitute(F(x, T, K), list(T = times, K = kind)), x)
    testthat::expect_length(got$warnings, 1)
    testthat::expect_match(got$warnings[[1]]$message, "groups g1, g2")
    testthat::expect_true(all(!got$result$value$converged))
    sa_check_groups(x, times, kind)
  }
  x$diagnostics$warnings[[1]] <- "Historical warning should not be replayed"
  got <- capture_generic(quote(F(x, 1)), x)
  testthat::expect_length(got$warnings, 1)
  testthat::expect_false(grepl("Historical", got$warnings[[1]]$message))
  x$diagnostics$warnings[[1]] <- sa_nonconverged()$diagnostics$warnings[[1]]
  testthat::expect_identical(sa_snapshot(x), before)
})

testthat::test_that("grouped factor subclasses ambiguous categories origins and weights are preserved", {
  testthat::skip_if_not_installed("survival")
  for (ordered in c(FALSE, TRUE)) {
    d <- data.frame(L = c(1, 2, 3, 4, 5), R = c(2, 2, 4, Inf, 5),
      group_id = factor(c("a:b", "a:b", "a", "a", "zero"), levels = c("a", "unused", "a:b", "zero"), ordered = ordered),
      extra = c("x", "x", "b:x", "b:x", "z"), w = c(rep(.Machine$double.xmax, 2), rep(.Machine$double.xmin * .Machine$double.eps, 2), 0))
    class(d$group_id) <- c("custom_factor", class(d$group_id))
    x <- suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ group_id + extra,
      d, weights = w, time_origin = 0))
    for (kind in c("step", "linear", "bounds")) sa_check_groups(x, c(-1, 0, 3, 5, 5), kind)
  }
})

testthat::test_that("grouped zero masses and right-open regions retain marginal conventions", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, 3, 5), R = c(2, Inf, 6), g = c("A", "A", "B"))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  # Geometry/mass fixtures do not claim a fresh maximum-likelihood solution.
  x$fits$g1$mass <- c(1, 0)
  x$fits$g2$regions$right_closed <- FALSE
  for (kind in c("step", "linear", "bounds")) sa_check_groups(x, c(0, 2, 5, 5.5, 6, 10), kind)
  z <- surv_at(x, c(5.5, 10))
  testthat::expect_identical(z$value_status[1:2], c("defined", "defined"))
  testthat::expect_identical(z$value_status[3:4], c("undefined_representation", "defined"))
})

testthat::test_that("grouped malformed objects and invalid times fail without synthetic results", {
  testthat::skip_if_not_installed("survival")
  x <- sa_grouped()
  changes <- list(function(z) { z$fits[1] <- list(NULL); z },
    function(z) { names(z$fits) <- rev(names(z$fits)); z },
    function(z) { z$groups$group_id[2] <- "g1"; z },
    function(z) { z$rows[[1]] <- 0L; z },
    function(z) { z$groups$n_active[1] <- 0; z },
    function(z) { z$groups$converged[1] <- FALSE; z },
    function(z) { z$fits[[1]]$mass <- -1; z },
    function(z) { z$diagnostics$n_unavailable <- 0L; z },
    function(z) { z$group_levels$g$unused <- character(); z },
    function(z) { z$fits[[1]]$regions$right_closed <- TRUE; z })
  for (change in changes) testthat::expect_error(surv_at(change(x), 1), "Invalid grouped")
  for (t in list(NA_real_, Inf, NaN, matrix(1), array(1, 1), TRUE, list(1), as.Date(1), as.difftime(1, units = "days")))
    testthat::expect_error(surv_at(x, t), "times")
  testthat::expect_error(surv_at(x, 1, extra = 1), "unused argument")
  testthat::expect_error(surv_at(x, 1, "bad"), "arg")
})

testthat::test_that("grouped evaluation traps estimation and preserves unrelated conditions with context", {
  testthat::skip_if_not_installed("survival")
  original <- environment(surv_at)
  e <- new.env(parent = original)
  for (name in c("surv_at.survic_turnbull_grouped", "surv_at.survic_turnbull", ".turnbull_group_check",
    ".turnbull_summary_check", ".ic_check_intervals")) {
    f <- get(name, original); environment(f) <- e; assign(name, f, e)
  }
  for (name in c("turnbull", "turnbull_by", "summary.survic_turnbull", ".ic_validate", ".ic_support", ".ic_incidence", ".turnbull_em"))
    assign(name, function(...) stop("Forbidden estimation or summary call"), e)
  x <- sa_nonconverged()
  x$formula[[2]] <- quote(stop("Do not evaluate formula")); x$call <- quote(stop("Do not evaluate call"))
  testthat::expect_warning(e$surv_at.survic_turnbull_grouped(x, 1), "groups g1, g2")
  marginal <- e$surv_at.survic_turnbull
  e$surv_at.survic_turnbull <- function(object, times, type) {
    z <- marginal(object, times, type)
    warning(structure(list(message = "Independent warning", call = NULL, marker = 42L),
                      class = c("sa_test_warning", "warning", "condition")))
    z
  }
  got <- list()
  z <- withCallingHandlers(e$surv_at.survic_turnbull_grouped(x, 1), warning = function(w) {
    got[[length(got) + 1L]] <<- w; invokeRestart("muffleWarning")
  })
  testthat::expect_length(got, 3)
  for (g in 1:2) {
    testthat::expect_s3_class(got[[g]], "sa_test_warning")
    testthat::expect_identical(got[[g]]$group_id, paste0("g", g))
    testthat::expect_identical(got[[g]]$marker, 42L)
    testthat::expect_match(conditionMessage(got[[g]]), paste0("Group g", g, ": Independent warning"))
  }
  e$surv_at.survic_turnbull <- function(...) stop("Injected failure", call. = FALSE)
  testthat::expect_error(e$surv_at.survic_turnbull_grouped(x, 1), "Group g1: Injected failure")
  e$surv_at.survic_turnbull <- function(...) data.frame(time = 1, survival = Inf)
  testthat::expect_error(e$surv_at.survic_turnbull_grouped(x, 1), "Group g1: invalid marginal")
})
