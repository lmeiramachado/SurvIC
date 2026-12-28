# SurvIC 1.0.0: breast cancer examples
# Start with the synthetic example. The later clinical examples need MLEcens.
# Optional comparisons: icenReg and interval. Optional imputation: xgboost.

# 1. Installation and loading
# Windows binary (select SurvIC_1.0.0.zip):
# install.packages(file.choose(), repos = NULL, type = "win.binary")
# Source package (select SurvIC_1.0.0.tar.gz):
# install.packages(file.choose(), repos = NULL, type = "source")
library(SurvIC)
library(survival)

# First regression fits on the synthetic recurrence cohort
# This block uses only SurvIC and its required dependencies.
data("bcSynthetic", package = "SurvIC")
synthetic_form <- survival::Surv(left, right, type = "interval2") ~
  nodes + hormone
synthetic_ph <- survic_ph(synthetic_form, data = bcSynthetic, time_origin = 0)
synthetic_aft <- survic_parametric(
  synthetic_form, data = bcSynthetic, dist = "weibull", time_origin = 0
)

# Effects of one additional positive node at fixed hormone allocation.
print(c(hazard_ratio = exp(coef(synthetic_ph)[["nodes"]]),
        time_ratio = exp(coef(synthetic_aft)[["nodes"]])))

# Compare the two node counts at the same hormone allocation.
synthetic_profiles <- data.frame(
  nodes = c(1L, 3L),
  hormone = factor(rep("no", 2L), levels = levels(bcSynthetic$hormone))
)
synthetic_times <- c(365, 730, 1095)
print(predict(synthetic_ph, newdata = synthetic_profiles,
              times = synthetic_times, type = "bounds"))
print(predict(synthetic_aft, newdata = synthetic_profiles,
              times = synthetic_times, type = "survival"))

# Group by an explicitly categorical tumour grade and shade the limits.
by_grade <- survival::Surv(left, right, type = "interval2") ~ factor(grade)
grades <- turnbull_by(by_grade, bcSynthetic, time_origin = 0)
plot(grades, type = "bounds", shade = TRUE, xlim = c(0, 1800),
     legend = "bottomleft")
pooled <- with(bcSynthetic, turnbull(left, right, time_origin = 0))
plot(pooled, add = TRUE, col = "#23272F", lwd = 2)
graphics::legend("bottomright", "Pooled step curve",
                 col = "#23272F", lty = 1, lwd = 2, bty = "n")

# An incomplete predictor and an unrelated column illustrate case selection.
incomplete <- bcSynthetic
incomplete$nodes[1L] <- NA
incomplete$unused_note <- NA_character_
incomplete_aft <- survic_parametric(synthetic_form, incomplete, time_origin = 0)
print(incomplete_aft, digits = 3)
print(na.action(incomplete_aft))
print(confint(incomplete_aft, parm = "nodes", method = "wald"),
      digits = 3, details = TRUE)

midpoint_form <- survival::Surv(left, right, type = "interval2") ~ 1
example_rows <- bcSynthetic[seq_len(5L), ]
example_rows[1L, c("left", "right")] <- NA
example_imputation <- survic_impute(midpoint_form, example_rows)
completed <- as.data.frame(example_imputation)
print(completed[c("id", "impute_time", "impute_status", "impute_imputed")])
print(as.data.frame(example_imputation, diagnostics = TRUE)$impute_diagnosis)
usable <- with(completed, !is.na(impute_status) & is.finite(impute_time))
print(with(completed[usable, ], survival::Surv(impute_time, impute_status)))

have_icenreg <- requireNamespace("icenReg", quietly = TRUE)
have_interval <- requireNamespace("interval", quietly = TRUE)
if (!have_icenreg) message("Skipping optional icenReg comparisons.")
if (!have_interval) message("Skipping optional interval comparisons.")

# 2. Breast cosmesis data (Finkelstein and Wolfe, 1985)
data("cosmesis", package = "MLEcens")
breast <- data.frame(
  left = cosmesis[, "x1"],
  right = ifelse(cosmesis[, "x2"] == 100, Inf, cosmesis[, "x2"]),
  treatment = factor(cosmesis[, "tr"], levels = c(0, 1),
                     labels = c("RT", "RT+CT"))
)
head(breast)
table(breast$treatment)
f0 <- Surv(left, right, type = "interval2") ~ 1
f1 <- Surv(left, right, type = "interval2") ~ treatment

# 3. Estimation of survival using the Turnbull estimator
fit <- turnbull(breast$left, breast$right, time_origin = 0)
fit
summary(fit)
plot(fit, type = "step", xlab = "Months", ylab = "Survival probability")
plot(fit, type = "linear", xlab = "Months")
plot(fit, type = "bounds", show_points = TRUE, xlab = "Months")

# Survival probabilities, quantiles and restricted mean survival time
surv_at(fit, times = c(12, 24, 36), type = "bounds")
quantile(fit, probs = c(.25, .50, .75), type = "bounds")
rmst(fit, tau = 24, type = "step")
rmst(fit, tau = 24, type = "bounds")

# Compare interval-censored estimates on the same observations.
# Within-region representations and confidence intervals may differ.
fit_surv <- survival::survfit(f0, data = breast)
plot(fit_surv, xlab = "Months", conf.int = FALSE)
summary(fit_surv, times = c(12, 24, 36))
# Give both icenReg plots a finite viewing window.
breast_limits <- c(0, max(breast$left, breast$right[is.finite(breast$right)],
                         na.rm = TRUE))
if (have_icenreg) {
  fit_ic <- icenReg::ic_np(as.matrix(breast[c("left", "right")]))
  plot(fit_ic, xlim = breast_limits, xlab = "Months")
}
# The placement of mass within Turnbull intervals may differ.

# 4. Turnbull estimation by a categorical covariate
fit_group <- turnbull_by(f1, data = breast, time_origin = 0)
summary(fit_group)
plot(fit_group, col = c("navy", "firebrick"), lty = 1:2, lwd = 2,
     legend = "bottomleft", xlab = "Months")
surv_at(fit_group, times = c(12, 24, 36), type = "bounds")
quantile(fit_group, probs = c(.25, .50), type = "bounds")
rmst(fit_group, tau = 24, type = "bounds")

# Compare interval-censored estimates on the same observations.
# Within-region representations and confidence intervals may differ.
fit_group_surv <- survival::survfit(f1, data = breast)
plot(fit_group_surv, col = c("navy", "firebrick"), lty = 1:2,
     conf.int = FALSE, xlab = "Months")
legend("bottomleft", levels(breast$treatment),
       col = c("navy", "firebrick"), lty = 1:2, bty = "n")
if (have_icenreg) {
  fit_group_ic <- icenReg::ic_np(f1, data = breast)
  plot(fit_group_ic, xlim = breast_limits, xlab = "Months")
}

# 5. Tests for equality of interval-censored survival distributions
test_sun <- survic_test(f1, breast, method = "logrank",
                        n_perm = 999, seed = 123, time_origin = 0)
summary(test_sun)
test_wmw <- survic_test(f1, breast, method = "wilcoxon",
                        n_perm = 999, seed = 123, time_origin = 0)
summary(test_wmw)
test_cvm <- survic_test(f1, breast, method = "omnibus",
                        n_perm = 999, seed = 123, time_origin = 0)
summary(test_cvm)

# Optional comparison: interval (legacy comparator, if already available).
# This compares calibration for the corresponding score families.
# The asymptotic and Monte Carlo p-values need not agree.
# interval also depends on Icens; it is NOT required by SurvIC.
if (have_interval) {
  print(interval::ictest(f1, data = breast, scores = "logrank1", exact = FALSE))
  print(interval::ictest(f1, data = breast, scores = "wmw", exact = FALSE))
}
# Permutation calibration requires exchangeability under the null.

# 6. Semiparametric proportional hazards regression
ph <- survic_ph(f1, data = breast, time_origin = 0)
ph
summary(ph)
coef(ph)
exp(coef(ph))
logLik(ph)
nobs(ph)
profiles <- data.frame(treatment = factor(levels(breast$treatment),
                                           levels = levels(breast$treatment)))
predict(ph, newdata = profiles, times = c(12, 24, 36), type = "bounds")
plot(ph, newdata = profiles, col = c("navy", "firebrick"), xlab = "Months")
# Optional bootstrap inference:
# v <- vcov(ph, B = 199, seed = 123)
# confint(ph, method = "wald", bootstrap = v, scale = "hazard_ratio")
# AIC and BIC are undefined for this semiparametric fit.

# Compare semiparametric PH fits on the same intervals and covariates.
# Baseline step representations may differ.
if (have_icenreg) {
  ph_ic <- icenReg::ic_sp(f1, data = breast, model = "ph", bs_samples = 0)
  print(ph_ic)
  plot(ph_ic, newdata = profiles)
  print(icenReg::getSCurves(ph_ic, newdata = profiles))
}

# 7. Parametric accelerated failure time models
exp_fit <- survic_parametric(f1, breast, dist = "exponential", time_origin = 0)
wei_fit <- survic_parametric(f1, breast, dist = "weibull", time_origin = 0)
ln_fit <- survic_parametric(f1, breast, dist = "lognormal", time_origin = 0)
ll_fit <- survic_parametric(f1, breast, dist = "loglogistic", time_origin = 0)
summary(wei_fit)
coef(wei_fit)
coef(wei_fit, scale = "ph")
vcov(wei_fit)
confint(wei_fit, method = "wald")
AIC(exp_fit, wei_fit, ln_fit, ll_fit)
BIC(exp_fit, wei_fit, ln_fit, ll_fit)
predict(wei_fit, newdata = profiles, times = c(12, 24, 36))
predict(wei_fit, newdata = profiles, type = "quantile", probs = .5)
plot(wei_fit, newdata = profiles, type = "survival", xlab = "Months")
plot(wei_fit, newdata = profiles, type = "hazard", xlab = "Months")

# Comparison with survival::survreg, on the same observations.
# With positive event times, (0,R] is equivalent to left censoring at R.
breast_ref <- transform(breast, left = ifelse(left == 0 & is.finite(right),
                                              NA_real_, left))
exp_ref <- survival::survreg(f1, breast_ref, dist = "exponential")
wei_ref <- survival::survreg(f1, breast_ref, dist = "weibull")
ln_ref <- survival::survreg(f1, breast_ref, dist = "lognormal")
ll_ref <- survival::survreg(f1, breast_ref, dist = "loglogistic")
cbind(SurvIC = coef(wei_fit), survival = coef(wei_ref))
c(SurvIC = as.numeric(logLik(wei_fit)), survival = as.numeric(logLik(wei_ref)))
AIC(exp_ref, wei_ref, ln_ref, ll_ref)
BIC(exp_ref, wei_ref, ln_ref, ll_ref)
predict(wei_ref, newdata = profiles, type = "quantile", p = .5)

# Comparison with icenReg
if (have_icenreg) {
  wei_ic <- icenReg::ic_par(f1, data = breast, model = "aft", dist = "weibull")
  print(summary(wei_ic))
  print(icenReg::getFitEsts(wei_ic, newdata = profiles, p = .5))
}

# 8. Synthetic breast cancer data (time in days)
# Fictional subjects, with continuous and categorical covariates.
data("bcSynthetic", package = "SurvIC")
bc <- transform(bcSynthetic, grade = factor(grade),
                hormone = factor(hormone, levels = c("no", "yes")),
                log_nodes = log2(1 + nodes))
head(bc)
fg <- Surv(left, right, type = "interval2") ~ grade
fa <- Surv(left, right, type = "interval2") ~ age
fr <- Surv(left, right, type = "interval2") ~ log_nodes + hormone

# Conditional Turnbull estimation given age
ages <- as.numeric(quantile(bc$age, c(.25, .50, .75)))
fit_age <- with(bc, turnbull_cond(left, right, x = age, at = ages,
                                  bandwidth = 8, time_origin = 0))
summary(fit_age)
plot(fit_age, type = "step", xlim = c(0, 1500), xlab = "Days")
surv_at(fit_age, times = 900, type = "bounds")
rmst(fit_age, tau = 1200, type = "bounds")

# 9. Global and pairwise tests by tumour grade (three groups)
fit_grade <- turnbull_by(fg, bc, time_origin = 0)
plot(fit_grade, col = c("navy", "firebrick", "darkgreen"),
     legend = "bottomleft", xlab = "Days")
survic_test(fg, bc, method = "logrank", n_perm = 999,
            seed = 123, time_origin = 0)
pw <- survic_pairwise(fg, bc, method = "logrank", p.adjust.method = "holm",
                      n_perm = 999, seed = 123, time_origin = 0)
summary(pw)
pw$table
# Verify the multiplicity adjustment with base R:
p.adjust(pw$table$p.value, method = "holm")

# Optional pairwise comparison with interval: fit each pair separately,
# using asymptotic calibration, then apply Holm's adjustment.
if (have_interval) {
  p12 <- interval::ictest(fg, droplevels(subset(bc, grade %in% c("1", "2"))),
                          scores = "logrank1", exact = FALSE)
  p13 <- interval::ictest(fg, droplevels(subset(bc, grade %in% c("1", "3"))),
                          scores = "logrank1", exact = FALSE)
  p23 <- interval::ictest(fg, droplevels(subset(bc, grade %in% c("2", "3"))),
                          scores = "logrank1", exact = FALSE)
  print(p.adjust(c(p12$p.value, p13$p.value, p23$p.value), method = "holm"))
}

# 10. Regression with two covariates
ph_bc <- survic_ph(fr, bc, time_origin = 0)
aft_bc <- survic_parametric(fr, bc, dist = "weibull", time_origin = 0)
# The large synthetic-data example reports the fit directly.
# Profile LR intervals are illustrated on the smaller cosmesis fit above.
print(ph_bc)
coef(ph_bc)
summary(aft_bc)
node_counts <- c(0, 1, 4)
profiles_bc <- data.frame(log_nodes = log2(1 + node_counts),
                          hormone = factor(rep("no", 3),
                                           levels = levels(bc$hormone)),
                          row.names = paste(node_counts, "nodes; no hormone"))
plot(ph_bc, newdata = profiles_bc, xlab = "Days")
plot(aft_bc, newdata = profiles_bc, type = "survival", xlab = "Days")
predict(aft_bc, newdata = profiles_bc, times = c(365, 1095, 1825))

# 11. Imputation of interval-censored event times
# Descriptive examples; right-censored records stay censored.
# Midpoint, marginal Turnbull, PH and parametric AFT (real data):
mid <- survic_impute(f0, breast, method = "midpoint", time_origin = 0)
tb_med <- survic_impute(f0, breast, method = "turnbull", fit = fit)
tb_mean <- survic_impute(f0, breast, method = "turnbull", rule = "mean",
                         fit = fit)
# The PH step convention places event mass at the fitted right anchors.
# With the default linear convention, the window (16, 60] meets an absorbing
# final anchor and its imputation is unavailable in this version.
ph_imp <- survic_impute(f1, breast, method = "ph", representation = "step",
                        fit = ph)
aft_imp <- survic_impute(f1, breast, method = "parametric", fit = wei_fit)
aft_random <- survic_impute(f1, breast, method = "parametric",
                            rule = "random", seed = 123, fit = wei_fit)
summary(mid)
summary(tb_med)
summary(ph_imp)
summary(aft_imp)
# Display individual windows only for the fictional cohort.
bc_plot <- bc[1:10, ]
bc_mid <- survic_impute(f0, bc_plot, method = "midpoint", time_origin = 0)
bc_tb <- survic_impute(f0, bc_plot, method = "turnbull",
                       fit = with(bc, turnbull(left, right, time_origin = 0)))
bc_aft <- survic_impute(fr, bc_plot, method = "parametric", fit = aft_bc)
head(as.data.frame(bc_aft))
plot(bc_mid, rows = 1:10, xlab = "Days")
plot(bc_tb, rows = 1:10, xlab = "Days")
plot(bc_aft, rows = 1:10, xlab = "Days")

# Conditional Turnbull imputation given age (synthetic data).
# Fit on all observed intervals; display imputations for 20 subjects.
bc20 <- bc[1:20, ]
fit_local <- with(bc, turnbull_cond(left, right, x = age,
                    at = unique(bc20$age), bandwidth = 8, time_origin = 0))
cond_imp <- survic_impute(fa, bc20, method = "turnbull_cond", fit = fit_local)
summary(cond_imp)
plot(cond_imp, rows = 1:10, xlab = "Days")

# XGBoost AFT (optional, requires xgboost >= 3.2.1.1).
if (requireNamespace("xgboost", quietly = TRUE) &&
    packageVersion("xgboost") >= "3.2.1.1") {
  xgb_imp <- survic_impute(fr, bc, method = "xgboost", time_origin = 0,
    control = list(error = "normal", scale = 0.65, nrounds = 60L,
                   max_depth = 2L, eta = 0.07, nthread = 1L, seed = 902L))
  print(summary(xgb_imp))
  plot(xgb_imp, rows = 1:10, xlab = "Days")
} else {
  message("Skipping XGBoost imputation (requires xgboost >= 3.2.1.1).")
}

# 12. Survival analysis after midpoint imputation
# An illustrative comparison, not equivalent to direct interval analysis.
complete <- as.data.frame(mid)
km <- survival::survfit(Surv(impute_time, impute_status) ~ treatment,
                        data = complete)
plot(km, col = c("navy", "firebrick"), lty = 1:2, xlab = "Months")
cox <- survival::coxph(Surv(impute_time, impute_status) ~ treatment,
                       data = complete)
summary(cox)
cbind(Interval_PH = coef(ph), Midpoint_Cox = coef(cox))
# Single imputation may underestimate uncertainty.

# sessionInfo()
# browseVignettes("SurvIC")
