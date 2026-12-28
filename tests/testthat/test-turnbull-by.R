by_example <- function() data.frame(
  L = c(NA, 2, 4, 10, 12, 15, 99), R = c(1, 2, 6, 11, 14, Inf, 99),
  treatment = factor(c("A", "A", "A", "B", "B", "B", "B"), levels = c("B", "unused", "A")),
  sex = c("F", "M", "F", "M", "F", "M", "M"),
  w = c(1, 2, 3, 2, 1, 3, 0), id = paste0("person-", c(9, 1, 5, 2, 7, 8, 3)))

testthat::test_that("one and multiple categorical variables delegate complete fits", {
  testthat::skip_if_not_installed("survival")
  d <- by_example()
  original <- serialize(d, NULL)
  for (form in list(survival::Surv(L, R, type = "interval2") ~ treatment,
                   survival::Surv(L, R, type = "interval2") ~ treatment + sex)) {
    for (storage in c("dense", "auto", "sparse")) {
      x <- turnbull_by(form, d, weights = w, ids = id, representation = storage, trace = TRUE, time_origin = 0)
      by_check(x, d)
      testthat::expect_identical(x$formula, form)
      testthat::expect_identical(serialize(d, NULL), original)
      testthat::expect_identical(x$group_levels$treatment$levels, levels(d$treatment))
      testthat::expect_identical(x$group_levels$treatment$unused, "unused")
      testthat::expect_false(identical(x$fits[[1]]$regions, x$fits[[length(x$fits)]]$regions))
    }
  }
})

testthat::test_that("row permutations preserve tuple IDs and original mapping", {
  testthat::skip_if_not_installed("survival")
  d <- by_example(); form <- survival::Surv(L, R, type = "interval2") ~ treatment + sex
  x <- turnbull_by(form, d, weights = w, ids = id)
  perm <- c(7, 3, 1, 5, 2, 6, 4); p <- d[perm, ]
  z <- turnbull_by(form, p, weights = w, ids = id)
  by_check(z, p)
  testthat::expect_identical(x$groups$categories, z$groups$categories)
  for (g in names(x$fits)) {
    testthat::expect_setequal(d$id[x$rows[[g]]], p$id[z$rows[[g]]])
    testthat::expect_identical(x$fits[[g]]$regions, z$fits[[g]]$regions)
    testthat::expect_equal(x$fits[[g]]$mass, z$fits[[g]]$mass, tolerance = 1e-14)
  }
})

testthat::test_that("tuple keys cannot collide with labels or metadata names", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = 1:6, R = 1:6, w = rep(1, 6), id = 11:16,
    group_id = c("a:b", "a", "", "a:b", "a", ""),
    categories = c("c", "b:c", "g1", "c", "b:c", "g1"),
    n_active = c(TRUE, TRUE, FALSE, TRUE, TRUE, FALSE))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ group_id + categories + n_active, d)
  testthat::expect_equal(length(x$fits), 3)
  by_check(x, d, rep(1, 6), seq_len(6))
  testthat::expect_identical(x$group_levels$n_active$levels, c(FALSE, TRUE))
  d$group_id <- ordered(d$group_id, levels = c("a:b", "", "a", "unused"))
  z <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ group_id, d)
  testthat::expect_identical(z$group_levels$group_id$type, "ordered")
  testthat::expect_identical(levels(z$groups$categories[[1]]$group_id), levels(d$group_id))
})

testthat::test_that("zero-weight groups and unused levels retain honest states", {
  testthat::skip_if_not_installed("survival")
  d <- by_example(); d$w[d$treatment == "B"] <- 0
  testthat::expect_warning(x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ treatment, d, weights = w, ids = id), "No positive weights.*g1")
  by_check(x, d)
  testthat::expect_identical(names(x$fits), c("g1", "g2"))
  testthat::expect_equal(x$diagnostics$n_unavailable, 1)
  testthat::expect_equal(x$diagnostics$n_fitted, 1)
  testthat::expect_identical(x$diagnostics$unavailable_groups, "g1")
  testthat::expect_error(turnbull_by(survival::Surv(L, R, type = "interval2") ~ treatment, d, weights = rep(0, nrow(d))), "No adjustable group")
})

testthat::test_that("single observations and one-sided censoring are valid groups", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = c(1, NA, 3), R = c(1, 2, Inf), g = c("exact", "left", "right"), w = 1, id = 1:3)
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  by_check(x, d)
  testthat::expect_true(all(x$groups$converged))
  testthat::expect_identical(x$fits$g3$regions$right, Inf)
  d$g <- rep(TRUE, 3)
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
  testthat::expect_identical(class(x), "survic_turnbull_grouped")
  testthat::expect_length(x$fits, 1)
})

testthat::test_that("nonconvergence is retained and warnings identify groups", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = rep(c(1, 0, 1, 3), 2), R = rep(c(1, 2, 3, 3), 2),
                  g = rep(c("A", "B"), each = 4), w = 1, id = 1:8)
  messages <- character()
  x <- withCallingHandlers(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, maxit = 1, tol = 1e-12),
    warning = function(w) { messages <<- c(messages, conditionMessage(w)); invokeRestart("muffleWarning") })
  testthat::expect_length(messages, 1)
  testthat::expect_match(messages, "Convergence not confirmed.*g1, g2")
  testthat::expect_false(any(x$groups$converged))
  testthat::expect_equal(x$diagnostics$n_nonconverged, 2)
  testthat::expect_true(all(lengths(x$diagnostics$warnings) == 1L))
  by_check(x, d)
})

testthat::test_that("evaluation preserves rows and separates formula and caller environments", {
  testthat::skip_if_not_installed("survival")
  old_options <- options(na.action = "na.omit")
  on.exit(options(old_options))
  d <- by_example(); d$unrelated <- NA_real_
  make_formula <- function() { delta <- 0; survival::Surv(L + delta, R, type = "interval2") ~ treatment }
  form <- make_formula()
  external_weights <- d$w; external_ids <- d$id
  x <- turnbull_by(form, d, weights = external_weights, ids = external_ids)
  by_check(x, d)
  w <- rep(-1, nrow(d)); id <- rep("bad", nrow(d))
  z <- turnbull_by(form, d, weights = w, ids = id)
  testthat::expect_identical(x$fits, z$fits)
  testthat::expect_equal(sum(z$groups$n_observations), nrow(d))
  f <- function(dat, values) turnbull_by(form, dat, weights = values)
  q <- f(d, d$w)
  by_check(q, d, d$w, seq_len(nrow(d)))
})

testthat::test_that("invalid formulas and grouping objects fail without evaluating RHS calls", {
  testthat::skip_if_not_installed("survival")
  d <- by_example()
  for (f in list(~treatment, L ~ 1, L ~ treatment * sex, L ~ treatment:sex,
                 L ~ ., L ~ treatment + treatment, L ~ factor(treatment),
                 L ~ stop("should not evaluate"), L ~ absent))
    testthat::expect_error(turnbull_by(f, d))
  testthat::expect_error(turnbull_by("L ~ treatment", d), "two-sided")
  form <- survival::Surv(L, R, type = "interval2") ~ treatment
  for (v in list(1:nrow(d), matrix(rep("A", nrow(d))), rep(NA_character_, nrow(d)),
                 rep(NA, nrow(d)), as.Date(rep("2020-01-01", nrow(d))), rep(list("A"), nrow(d)))) {
    bad <- d; bad$treatment <- v
    testthat::expect_error(turnbull_by(form, bad), "Grouping column|Missing categories")
  }
  bad <- d; levels(bad$treatment) <- c("A", "unused", "B")
  attr(bad$treatment, "levels") <- c("A", "A", "B")
  testthat::expect_error(turnbull_by(form, bad), "Malformed factor")
  testthat::expect_error(turnbull_by(form, d[FALSE, ]), "nonempty")
  bad <- d; names(bad)[2] <- names(bad)[1]
  testthat::expect_error(turnbull_by(form, bad), "unique")
  testthat::expect_error(turnbull_by(L ~ treatment, d), "Surv matrix")
  testthat::expect_error(turnbull_by(survival::Surv(L[1:2], R[1:2], type = "interval2") ~ treatment, d), "nrow")
})

testthat::test_that("invalid observations and vectors cannot hide in zero-weight groups", {
  testthat::skip_if_not_installed("survival")
  d <- by_example(); form <- survival::Surv(L, R, type = "interval2") ~ treatment
  for (v in list(1, c(d$w, 1), matrix(d$w), rep(NA_real_, nrow(d)), -d$w, rep(Inf, nrow(d)), rep(TRUE, nrow(d))))
    testthat::expect_error(turnbull_by(form, d, weights = v), "weights")
  for (v in list(1, matrix(d$id), rep("same", nrow(d)), rep(NA_character_, nrow(d)), rep(TRUE, nrow(d))))
    testthat::expect_error(turnbull_by(form, d, ids = v), "ids")
  bad <- d; bad$w[bad$treatment == "B"] <- 0; bad$treatment[4] <- NA
  testthat::expect_error(turnbull_by(form, bad, weights = w, na.action = na.fail), "Missing categories.*4")
  bad <- d; bad$R[4] <- NA; bad$L[4] <- NA; bad$w[4] <- 0
  testthat::expect_error(turnbull_by(form, bad, weights = w, na.action = na.fail), "Missing values.*4")
  testthat::expect_error(turnbull_by(form, d, time_origin = 3), "original row positions")
  testthat::expect_error(turnbull_by(form, d, tol = -1), "group g1.*tol")
  testthat::expect_error(turnbull_by(form, d, maxit = 0), "group g1.*maxit")
  testthat::expect_error(turnbull_by(form, d, trace = NA), "group g1.*trace")
  testthat::expect_error(turnbull_by(form, d, representation = "invalid"), "arg")
  testthat::expect_error(turnbull_by(form, d, init = 1), "unused")
})

testthat::test_that("weight extremes use only within-group normalization", {
  testthat::skip_if_not_installed("survival")
  tiny <- .Machine$double.xmin * .Machine$double.eps
  huge <- .Machine$double.xmax
  d <- data.frame(L = 1:4, R = 1:4, g = c("A", "A", "B", "B"), w = c(tiny, tiny, huge, huge), id = 1:4)
  form <- survival::Surv(L, R, type = "interval2") ~ g
  x <- turnbull_by(form, d, weights = w)
  by_check(x, d)
  testthat::expect_equal(x$fits$g1$mass, c(.5, .5))
  testthat::expect_equal(x$fits$g2$mass, c(.5, .5))
  d$w <- c(tiny, huge, 1, 1)
  testthat::expect_error(turnbull_by(form, d, weights = w), "group g1.*[Uu]nderflow|group g1.*positive")
})
