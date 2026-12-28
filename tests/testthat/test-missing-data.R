missing_data_fixture <- function() {
  counts <- c(8, 10, 7, 5, 5, 8, 8, 9)
  data.frame(L = rep(rep(c(NA_real_, 1, 2, 4), 2), counts),
    R = rep(rep(c(1, 2, 4, NA_real_), 2), counts),
    group = factor(rep(c("A", "B"), each = 30)),
    score = rep(c(0, 1), each = 30),
    nodes = rep(1:10, 6), unrelated = NA_real_,
    row.names = paste0("person-", 60:1))
}

test_that("Turnbull complete cases preserve one-sided censoring, weights and original IDs", {
  left <- c(NA_real_, 1, NA_real_, 2, 3)
  right <- c(1, NA_real_, NA_real_, 3, 4)
  w <- c(1, 0, 2, NA_real_, 2)
  id <- letters[1:5]
  used <- c(1L, 2L, 5L)
  fit <- turnbull(left, right, weights = w, ids = id)
  manual <- turnbull(left[used], right[used], weights = w[used], ids = id[used])
  expect_identical(fit$data, manual$data)
  expect_identical(fit$mass, manual$mass)
  expect_identical(fit$data$type, c("left", "right", "interval"))
  expect_identical(fit$data$weight, c(1, 0, 2))
  expect_identical(attr(fit, "analysis_sample")$ids_omitted, c("c", "d"))
  expect_identical(as.integer(attr(fit, "analysis_sample")$omitted), c(3L, 4L))
  expect_identical(as.integer(stats::na.action(fit)), c(3L, 4L))
  expect_identical(turnbull(left, right, weights = w)$data$id, used)
  expect_output(print(summary(fit)), "2 observations deleted due to missing values")
  expect_error(turnbull(left, right, weights = w, na.action = "na.fail"), "Original rows: 3, 4")
  expect_error(turnbull(left, right, weights = w, na.action = na.exclude), "na.omit or na.fail")
  expect_error(turnbull(left, right, weights = replace(w, 3L, Inf)), "finite nonnegative")
  expect_error(turnbull(c(-1, 1), c(0, 2), weights = c(NA_real_, 1), time_origin = 0),
               "time_origin.*Observations: 1")
  expect_error(turnbull(c(-Inf, 1), c(Inf, 2)), "uninformative")
  expect_error(turnbull(c(NaN, 1), c(2, 2)), "NaN endpoints")
  bad <- suppressWarnings(survival::Surv(c(3, 1), c(2, 2), type = "interval2"))
  expect_error(turnbull(bad), "missing or invalid censoring statuses")
  y <- survival::Surv(c(-Inf, 1, NA), c(1, Inf, NA), type = "interval2")
  y[1:2, 2L] <- NA_real_
  expect_identical(turnbull(y)$data$type, c("left", "right"))
})

test_that("grouped and conditional Turnbull fits align every retained row", {
  d <- missing_data_fixture()
  d$group[2] <- NA
  d$score[3] <- NA
  d[4, c("L", "R")] <- NA_real_
  d$w <- replace(rep(1, nrow(d)), 5, NA_real_)
  f <- survival::Surv(L, R, type = "interval2") ~ group
  group_keep <- setdiff(seq_len(nrow(d)), c(2, 4, 5))
  g <- turnbull_by(f, d, weights = w)
  group_ref <- turnbull_by(f, d[group_keep, ], weights = w, ids = group_keep)
  expect_identical(sort(unlist(g$rows, use.names = FALSE)), group_keep)
  expect_identical(lapply(g$fits, "[[", "mass"), lapply(group_ref$fits, "[[", "mass"))
  expect_identical(lapply(g$fits, "[[", "data"), lapply(group_ref$fits, "[[", "data"))
  expect_output(print(summary(g)), "3 observations deleted")
  local_keep <- setdiff(seq_len(nrow(d)), c(3, 4, 5))
  local <- turnbull_cond(d$L, d$R, d$score, c(0, 1), .25, weights = d$w)
  ref <- turnbull_cond(d$L[local_keep], d$R[local_keep], d$score[local_keep],
                       c(0, 1), .25, weights = d$w[local_keep], ids = local_keep)
  expect_identical(local$diagnostics, ref$diagnostics)
  expect_identical(lapply(local$fits, "[[", "data"), lapply(ref$fits, "[[", "data"))
  expect_output(print(summary(local)), "3 observations deleted")
  expect_error(turnbull_cond(d$L, d$R, replace(d$score, 4L, Inf), c(0, 1)), "finite")
  expect_error(turnbull_cond(d$L, d$R, d$score, c(0, NA)), "`at`")
})

test_that("global and pairwise tests use the same eligible rows before forming groups", {
  d <- missing_data_fixture()
  d$group <- factor(as.character(d$group), c("A", "B", "C"))
  d$group[1:2] <- "C"
  d[1:2, c("L", "R")] <- NA_real_
  d$group[3] <- NA
  keep <- 4:nrow(d)
  f <- survival::Surv(L, R, type = "interval2") ~ group
  for (method in c("logrank", "wilcoxon", "omnibus")) {
    fit <- survic_test(f, d, method = method, n_perm = 11L, seed = 41L)
    ref <- survic_test(f, d[keep, ], method = method, n_perm = 11L, seed = 41L)
    p <- survic_pairwise(f, d, method = method, n_perm = 11L, seed = 41L)
    expect_identical(fit$p.value, ref$p.value)
    expect_identical(fit$statistic, ref$statistic)
    expect_identical(fit$permutations, ref$permutations)
    expect_identical(p$table$p.value, fit$p.value)
    expect_identical(p$rows[[1L]], keep)
    expect_identical(attr(p, "analysis_sample")$empty_groups, "C")
    expect_output(print(summary(p)), "Groups with no eligible observations: C")
    expect_output(print(summary(fit)), "3 observations deleted")
  }
  expect_error(survic_test(f, d, na.action = na.fail), "Missing")
  expect_error(survic_pairwise(f, d[d$group %in% c("A", "C"), ]), "no eligible observations: C")
  grouped <- turnbull_by(f, d)
  expect_identical(attr(grouped, "analysis_sample")$empty_groups, "C")
  expect_identical(sort(unlist(grouped$rows, use.names = FALSE)), keep)
})

test_that("regression evaluates only model terms and keeps observation counts coherent", {
  d <- missing_data_fixture()
  d$nodes[2L] <- NA_integer_
  d$group[3L] <- NA
  d[4L, c("L", "R")] <- NA_real_
  kept <- c(1L, 5:nrow(d))
  aft_formula <- survival::Surv(L, R, type = "interval2") ~ log(nodes) * group
  aft <- survic_parametric(aft_formula, d, "exponential")
  reference <- survic_parametric(aft_formula, d[kept, ], "exponential", na.action = na.fail)
  expect_identical(aft$problem$x, reference$problem$x)
  expect_identical(aft$loglik, reference$loglik)
  expect_identical(nobs(aft), length(kept))
  expect_identical(attr(logLik(aft), "nobs"), nobs(aft))
  expect_output(print(aft), "3 observations deleted")
  expect_output(print(summary(aft, interval = "wald")), "3 observations deleted")
  f <- survival::Surv(L, R, type = "interval2") ~ group
  ph <- survic_ph(f, d, 0)
  ph_ref <- survic_ph(f, d[-c(3L, 4L), ], 0, na.action = "na.fail")
  expect_identical(coef(ph), coef(ph_ref))
  expect_identical(ph$loglik, ph_ref$loglik)
  expect_identical(nobs(ph), 58L)
  expect_output(print(summary(ph)), "2 observations deleted")
  expect_error(survic_parametric(aft_formula, d, "exponential", na.action = na.fail),
               "Original rows: 2, 3, 4")
  expect_error(survic_parametric(aft_formula, transform(d, nodes = replace(nodes, 3L, 0)),
                                 "exponential"), "infinite")
  expect_error(survic_ph(f, transform(d, group = replace(score, 4L, Inf)), 0), "infinite")
})

test_that("prediction rejects incomplete profiles with their original positions", {
  d <- missing_data_fixture()
  f <- survival::Surv(L, R, type = "interval2") ~ group
  profiles <- d[c(5, 34, 30), c("group", "unrelated")]
  bad <- profiles
  bad$group[2] <- NA
  for (fit in list(survic_ph(f, d, 0), survic_parametric(f, d, "exponential"))) {
    expect_no_error(predict(fit, profiles, times = 1))
    expect_error(predict(fit, bad, times = 1), "Profile rows: 2")
  }
})

test_that("imputation retains incomplete records, exact events and right censoring", {
  d <- missing_data_fixture()
  f <- survival::Surv(L, R, type = "interval2") ~ group
  train <- survic_parametric(f, d, "exponential")
  ph <- survic_ph(f, d, 0)
  probe <- d[c(2L, 26L, 3L, 35L, 1L), ]
  probe$group[1:3] <- NA
  probe[3L, c("L", "R")] <- 2
  probe[4L, c("L", "R")] <- NA_real_
  for (model in list(train, ph)) {
    engine <- if (inherits(model, "survic_ph")) "ph" else "parametric"
    args <- list(formula = f, data = probe, method = engine, fit = model,
                 ids = letters[1:5])
    if (engine == "ph") args$representation <- "step"
    imputed <- do.call(survic_impute, args)
    expect_identical(imputed$data, probe)
    expect_identical(imputed$outcomes$id, letters[1:5])
    expect_identical(imputed$outcomes$diagnosis[1:4],
                     c("missing_predictor", "right_censored", "exact", "missing_response"))
    expect_identical(imputed$outcomes$time[2:3], c(4, 2))
    expect_identical(imputed$outcomes$status[4], NA_integer_)
    expect_true(imputed$outcomes$imputed[5])
    expect_identical(as.data.frame(imputed)[names(probe)], probe)
    expect_output(print(summary(imputed)), "missing response: 1")
  }
  expect_error(survic_impute(f, probe, method = "parametric", fit = train,
                              na.action = na.fail), "missing|invalid")
  middle <- survic_impute(update(f, . ~ 1), probe)
  expect_true(middle$outcomes$imputed[1])
  expect_identical(middle$outcomes$diagnosis[4], "missing_response")
  expect_identical(summary(middle)$counts[["observations"]], nrow(probe))
  grDevices::pdf(tempfile(fileext = ".pdf"))
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_identical(plot(middle, rows = 4L, xlim = c(0, 5))$diagnosis, "missing_response")
  d$group[2] <- NA
  d[3, c("L", "R")] <- NA_real_
  new <- survic_impute(f, d, method = "parametric", dist = "exponential")
  expect_identical(new$outcomes$diagnosis[2:3], c("missing_predictor", "missing_response"))
  expect_identical(nobs(new$fit), nrow(d) - 2L)
  expect_identical(attr(new, "imputation_sample")$training_rows, c(1L, 4:nrow(d)))
  expect_identical(as.data.frame(new)[names(d)], d)
})

test_that("imputation distinguishes missing training weights and native XGBoost predictors", {
  d <- missing_data_fixture()
  f <- survival::Surv(L, R, type = "interval2") ~ 1
  weighted <- survic_impute(f, d, "turnbull",
                            control = list(weights = replace(rep(1, nrow(d)), 2, NA_real_)))
  expect_true(weighted$outcomes$imputed[2L])
  expect_identical(attr(weighted, "imputation_sample")$missing_weight, 2L)
  expect_false(2L %in% attr(weighted, "imputation_sample")$training_rows)
  skip_if_not_installed("xgboost", minimum_version = "3.2.1.1")
  xgb <- update(f, . ~ score)
  d$score[2L] <- NA
  fit <- survic_impute(xgb, d, "xgboost", control = list(nrounds = 5L, nthread = 1L))
  expect_true(fit$outcomes$imputed[2L])
  expect_error(survic_impute(xgb, d, "xgboost", na.action = "na.fail"), "Missing predictors")
})
