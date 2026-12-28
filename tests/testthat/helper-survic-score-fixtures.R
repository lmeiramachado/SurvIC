sun_fit <- function(d, ..., calibration = "exact") {
  survic_test(survival::Surv(L, R, type = "interval2") ~ group,
              data = d, calibration = calibration, ...)
}

# Fay and Shaw (2010), Section 6.3, with a known tie among distinct allocations.
sun_rational <- function() {
  data.frame(L = c(2, 5, 1, 1, 9, 8, 10), R = c(3, 6, 7, 7, 12, 10, 13),
             group = factor(c(0, 0, 1, 1, 0, 1, 0)))
}

wmw_test <- function(d, ..., calibration = "exact") {
  SurvIC::survic_test(survival::Surv(L, R, type = "interval2") ~ group, d,
                     method = "wilcoxon", calibration = calibration, ...)
}
