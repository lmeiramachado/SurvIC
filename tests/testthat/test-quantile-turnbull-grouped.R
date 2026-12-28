qg_fixture <- function() {
  d <- data.frame(L = c(0, 3, 5, 10, 15, 20, 8), R = c(1, 4, 5, 12, 18, Inf, 8),
    g = factor(c(rep("A", 3), rep("B", 3), "zero"), levels = c("B", "unused", "A", "zero")),
    w = c(1, 1, 2, 1, 1, 2, 0))
  suppressWarnings(turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = w))
}
qg_capture <- function(expr) {
  warnings <- list()
  result <- withCallingHandlers(expr, warning = function(w) {
    warnings[[length(warnings) + 1L]] <<- w; invokeRestart("muffleWarning")
  })
  list(result = result, warnings = warnings)
}
qg_snapshot <- function(x) serialize(x, NULL, refhook = function(z) if (is.environment(z)) "environment" else NULL)
qg_compare <- function(x, p, kind) {
  z <- qg_capture(stats::quantile(x, p, kind))$result
  for (g in seq_along(x$fits)) {
    if (is.null(x$fits[[g]])) next
    expected <- qg_capture(stats::quantile(x$fits[[g]], p, kind))$result
    rows <- which(z$group_id == x$groups$group_id[g])
    for (column in names(expected)) testthat::expect_identical(z[[column]][rows], expected[[column]])
    testthat::expect_identical(attr(z, "diagnostics")[[g]], attr(expected, "diagnostics"))
  }
  z
}

testthat::test_that("grouped dispatch preserves every marginal column and diagnostic exactly", {
  testthat::skip_if_not_installed("survival")
  x <- qg_fixture(); before <- qg_snapshot(x); env <- environment(x$formula)
  p <- c(high = .75, low = .25, mid = .5, repeat_low = .25)
  for (kind in c("bounds", "step", "linear")) {
    z <- qg_compare(x, p, kind)
    testthat::expect_identical(class(z), c("survic_functional", "data.frame"))
    testthat::expect_identical(z$group_id, rep(x$groups$group_id, each = 4))
    testthat::expect_identical(z$prob_index, rep(1:4, 3))
    testthat::expect_identical(z$prob, rep(unname(p), 3))
    testthat::expect_identical(attr(z, "groups"), x$groups)
    testthat::expect_identical(attr(z, "group_levels"), x$group_levels)
    testthat::expect_identical(attr(z, "prob_names"), names(p))
    testthat::expect_identical(attr(z, "type"), kind)
    testthat::expect_identical(names(attr(z, "diagnostics")), x$groups$group_id)
  }
  testthat::expect_identical(qg_snapshot(x), before)
  testthat::expect_identical(environment(x$formula), env)
  testthat::expect_identical(stats::quantile(x), stats::quantile(x, type = "step"))
  if ("SurvIC" %in% loadedNamespaces())
    testthat::expect_identical(environment(utils::getS3method("quantile", "survic_turnbull_grouped")), asNamespace("SurvIC"))
})

testthat::test_that("unavailable fits and empty queries have explicit typed results", {
  testthat::skip_if_not_installed("survival")
  x <- qg_fixture()
  for (kind in c("bounds", "step", "linear")) {
    cap <- qg_capture(stats::quantile(x, c(.25, .75), kind)); z <- cap$result
    testthat::expect_length(cap$warnings, 0)
    rows <- which(z$group_id == "g3")
    testthat::expect_true(all(is.na(z[rows, c("lower", "upper", "quantile", "identified", "lower_attainable", "upper_attainable", "at_cumulative", "converged")])))
    testthat::expect_identical(z$value_status[rows], rep("unavailable_fit", 2))
    testthat::expect_identical(z$status[rows], rep("no_positive_weight", 2))
    testthat::expect_identical(z$regions[rows], I(list(integer(), integer())))
    testthat::expect_null(attr(z, "diagnostics")$g3)
    empty <- qg_compare(x, numeric(), kind)
    testthat::expect_identical(nrow(empty), 0L)
    testthat::expect_identical(names(empty), names(z))
    testthat::expect_identical(empty$prob_index, integer())
    testthat::expect_identical(empty$lower, numeric())
    testthat::expect_identical(empty$regions, I(list()))
    testthat::expect_identical(attr(empty, "groups"), x$groups)
  }
  z <- stats::quantile(x, .75, "linear")
  testthat::expect_identical(z$value_status, c("undefined_representation", "defined", "unavailable_fit"))
})

testthat::test_that("known numerical warnings aggregate without discarding partial identification", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = rep(1:3, 2), R = rep(1:3, 2), g = rep(c("A", "B"), each = 3))
  x <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d, weights = c(1,1,1,1,1,1e-10))
  p <- c(x$fits[[1]]$mass[1], x$fits[[2]]$mass[1])
  for (kind in c("bounds", "step", "linear")) {
    cap <- qg_capture(stats::quantile(x, p, kind)); z <- cap$result
    testthat::expect_length(cap$warnings, 1)
    testthat::expect_match(conditionMessage(cap$warnings[[1]]), "g1.*g2")
    testthat::expect_match(conditionMessage(cap$warnings[[1]]), "probability positions")
    testthat::expect_identical(z$value_status, rep("defined", 4))
    testthat::expect_true(all(z$quantile[c(1,4)] == 1))
    testthat::expect_true(all(is.na(z$at_cumulative[c(1,4)])))
    testthat::expect_identical(attr(z, "diagnostics")$g1$numerical_issues$fields, "at_cumulative")
    qg_compare(x, p, kind)
  }
})

testthat::test_that("nonconverged groups warn once, including empty queries", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L = rep(c(1,0,1,3),2), R = rep(c(1,2,3,3),2), g = rep(c("A","B"),each=4))
  x <- suppressWarnings(turnbull_by(survival::Surv(L,R,type="interval2") ~ g, d, maxit=1, tol=1e-12))
  for (p in list(c(.25,.5,.75), numeric())) for (kind in c("bounds","step","linear")) {
    cap <- qg_capture(stats::quantile(x,p,kind))
    testthat::expect_length(cap$warnings,1)
    testthat::expect_match(conditionMessage(cap$warnings[[1]]),"convergence.*g1, g2")
    testthat::expect_true(all(!cap$result$converged))
    qg_compare(x,p,kind)
  }
})

testthat::test_that("open regions, tiny or zero masses and numerical ambiguity are delegated", {
  testthat::skip_if_not_installed("survival")
  d <- data.frame(L=rep(1:3,2),R=rep(1:3,2),g=rep(c("A","B"),each=3))
  x <- turnbull_by(survival::Surv(L,R,type="interval2")~g,d)
  # Synthetic geometry preserves the real schema and exercises rare endpoint states.
  x$fits[[1]]$regions <- data.frame(region=1:3,left=c(0,1,3),right=c(1,1,Inf),
    left_closed=c(FALSE,TRUE,FALSE),right_closed=c(FALSE,TRUE,FALSE),
    point=c(FALSE,TRUE,FALSE),unbounded=c(FALSE,FALSE,TRUE))
  x$fits[[1]]$mass <- c(.5,2^-54,.5)
  x$fits[[2]]$regions <- data.frame(region=1:3,left=c(-Inf,2,4),right=c(1,3,4),
    left_closed=c(FALSE,FALSE,TRUE),right_closed=rep(TRUE,3),point=c(FALSE,FALSE,TRUE),unbounded=c(TRUE,FALSE,FALSE))
  x$fits[[2]]$mass <- c(.5,0,.5)
  for (kind in c("bounds","step","linear")) {
    z <- qg_compare(x,c(.25,.5,.75),kind)
    testthat::expect_true(anyNA(z$quantile))
    testthat::expect_true(nrow(attr(z,"diagnostics")$g1$numerical_issues)>0)
    testthat::expect_identical(attr(z,"diagnostics")$g2$zero_mass_regions,2L)
  }
  z <- qg_capture(stats::quantile(x,.5,"linear"))$result
  testthat::expect_identical(z$quantile[1],1)
  testthat::expect_true(is.na(z$identified[1]))
})

testthat::test_that("category labels, subclasses, unused levels and extreme weights are retained", {
  testthat::skip_if_not_installed("survival")
  f <- factor(c("a:b","a:b","a","a"),levels=c("a","a:b","unused")); class(f)<-c("special_factor",class(f))
  d <- data.frame(L=c(0,3,10,13),R=c(1,4,11,14),g=f,h=c("c","c","b:c","b:c"),w=c(1e-300,1e-300,1e300,1e300))
  x <- turnbull_by(survival::Surv(L,R,type="interval2")~g+h,d,weights=w,time_origin=0)
  for (kind in c("bounds","step","linear")) {
    z<-qg_compare(x,c(.75,.25,.75),kind)
    testthat::expect_identical(attr(z,"group_levels"),x$group_levels)
    testthat::expect_identical(attr(z,"time_origin"),0)
    testthat::expect_identical(attr(z,"groups")$categories,x$groups$categories)
  }
})

testthat::test_that("invalid inputs fail without evaluation, recycling or replacement fits", {
  testthat::skip_if_not_installed("survival")
  x<-qg_fixture()
  for(p in list(0,1,-.1,NA_real_,Inf,NaN,TRUE,"0.5",matrix(.5),as.Date("2000-01-01")))
    testthat::expect_error(stats::quantile(x,p),"probs")
  testthat::expect_error(stats::quantile(x,.5,type=1))
  testthat::expect_error(stats::quantile(x,times=stop("must not evaluate")),"Unknown quantile.*times")
  for(field in c("groups","fits","rows","control","diagnostics")) {
    y<-x; y[[field]]<-NULL
    testthat::expect_error(stats::quantile(y),"Invalid grouped")
  }
  y<-x; y$fits[[1]]$mass[1]<- -1
  testthat::expect_error(stats::quantile(y))
  y<-x; y$fits[3]<-list(x$fits[[1]])
  testthat::expect_error(stats::quantile(y),"unavailable marginal")
})

testthat::test_that("delegation calls each available marginal once and never estimates", {
  testthat::skip_if_not_installed("survival")
  x<-qg_fixture(); original<-environment(quantile.survic_turnbull_grouped)
  isolated<-new.env(parent=original)
  f<-quantile.survic_turnbull_grouped; environment(f)<-isolated
  calls<-0L
  isolated$quantile.survic_turnbull<-function(...) { calls<<-calls+1L; get("quantile.survic_turnbull",original)(...) }
  for(nm in c("turnbull","turnbull_by",".ic_validate",".ic_support",".ic_incidence",".turnbull_em"))
    assign(nm,function(...) stop("Forbidden estimation call"),isolated)
  testthat::expect_identical(f(x),stats::quantile(x))
  testthat::expect_identical(calls,2L)
  calls<-0L; f(x,numeric()); testthat::expect_identical(calls,2L)
  isolated$quantile.survic_turnbull<-function(...) {
    warning(structure(list(message="extra warning",call=NULL,token=42L),class=c("extra_warning","warning","condition")))
    get("quantile.survic_turnbull",original)(...)
  }
  cap<-qg_capture(f(x))
  testthat::expect_length(cap$warnings,2)
  testthat::expect_s3_class(cap$warnings[[1]],"extra_warning")
  testthat::expect_identical(cap$warnings[[1]]$token,42L)
  testthat::expect_identical(cap$warnings[[1]]$group_id,"g1")
  isolated$quantile.survic_turnbull<-function(...) stop("numeric failure")
  testthat::expect_error(f(x),"Group g1: numeric failure")
  isolated$quantile.survic_turnbull<-function(...) data.frame(prob=.5)
  testthat::expect_error(f(x),"Group g1: invalid marginal")
})

testthat::test_that("warning recognition is restricted to the known marginal forms", {
  nc <- "Quantiles are evaluated from a fit whose convergence has not been confirmed; supplied masses are used without refitting."
  numeric_warning <- "Numerically unresolved components at probability positions: 1, 3. See `diagnostics$numerical_issues`."
  for (message in c(nc, numeric_warning, paste(nc, numeric_warning)))
    testthat::expect_true(.turnbull_group_quantile_known_warning(message))
  for (message in c(paste0(nc, " Extra information"), sub("1, 3", "0", numeric_warning),
                    sub("1, 3", "NA", numeric_warning), paste0(numeric_warning, " Additional warning")))
    testthat::expect_false(.turnbull_group_quantile_known_warning(message))
})
