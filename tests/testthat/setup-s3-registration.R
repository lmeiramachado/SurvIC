local({
  ns <- asNamespace("SurvIC")
  exports <- c("rmst", "surv_at", "survic_impute", "survic_pairwise",
               "survic_parametric", "survic_ph", "survic_test", "turnbull",
               "turnbull_by", "turnbull_cond")
  stopifnot(setequal(getNamespaceExports(ns), exports))

  registrations <- getNamespaceInfo(ns, "S3methods")
  expected <- list(
    survic_turnbull = c("print", "summary", "plot", "surv_at", "quantile", "rmst"),
    survic_turnbull_grouped = c("print", "summary", "plot", "surv_at", "quantile", "rmst"),
    survic_turnbull_cond = c("print", "summary", "plot", "surv_at", "quantile", "rmst"),
    survic_functional = c("print", "[", "rbind"),
    survic_test = c("print", "summary"),
    survic_pairwise = c("print", "summary"),
    survic_ph = c("print", "summary", "coef", "predict", "confint", "vcov", "plot",
                  "logLik", "nobs"),
    survic_parametric = c("print", "summary", "coef", "predict", "confint", "vcov", "plot",
                          "logLik", "nobs"),
    survic_impute = c("print", "summary", "as.data.frame", "plot"),
    summary_survic_turnbull = "print",
    summary_survic_turnbull_grouped = "print",
    summary_survic_turnbull_cond = "print",
    summary_survic_test = "print",
    summary_survic_pairwise = "print",
    summary_survic_ph = "print",
    survic_ph_vcov = "print",
    survic_prediction = "print",
    survic_confint = c("print", "Math", "Ops", "t"),
    summary_survic_parametric = "print",
    summary_survic_impute = "print",
    default = c("surv_at", "rmst")
  )
  registered_names <- paste(registrations[, 1L], registrations[, 2L], sep = ".")
  expected_names <- paste(unlist(expected, use.names = FALSE),
                          rep(names(expected), lengths(expected)), sep = ".")
  stopifnot(setequal(registered_names, expected_names), !anyDuplicated(registered_names))
  for (i in seq_len(nrow(registrations))) {
    generic <- registrations[i, 1L]
    class <- registrations[i, 2L]
    method <- registrations[i, 3L]
    expected_method <- paste(generic, class, sep = ".")
    if (!identical(method, expected_method) ||
        !identical(utils::getS3method(generic, class, envir = ns),
                   get(expected_method, envir = ns, inherits = FALSE))) {
      stop("Incorrect SurvIC S3 registration for ", expected_method,
           ": found ", method, call. = FALSE)
    }
  }
})
