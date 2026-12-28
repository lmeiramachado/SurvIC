# Format only temporary display values. A nonzero value is never printed as 0.
.survic_number <- function(x, digits) {
  if (!is.numeric(x)) return(x)
  out <- as.character(x)
  finite <- is.finite(x)
  decimal <- finite & abs(x) < 1e12 & (x == 0 | round(x, digits) != 0)
  out[decimal] <- sprintf("%.*f", digits, x[decimal])
  if (digits > 0) out[decimal] <- sub("[.]$", "", sub("0+$", "", out[decimal]))
  scientific <- finite & !decimal
  out[scientific] <- sprintf("%.*e", digits, x[scientific])
  out[scientific] <- sub("[.]e", "e", sub("([.][0-9]*?)0+e", "\\1e", out[scientific], perl = TRUE))
  out[x %in% 0] <- "0"
  out[is.na(x) & !is.nan(x)] <- NA_character_
  out
}

.survic_distinct <- function(x, digits) {
  out <- .survic_number(x, digits)
  labels <- out[!duplicated(x)]
  use <- is.finite(x) & out %in% labels[duplicated(labels)]
  out[use] <- sprintf("%.16e", x[use])
  out
}

.survic_bound_display <- function(lower, upper, digits) {
  lo <- .survic_number(lower, digits)
  hi <- .survic_number(upper, digits)
  same <- which(is.finite(lower) & is.finite(upper) & lower != upper & lo == hi)
  lo[same] <- sprintf("%.16e", lower[same])
  hi[same] <- sprintf("%.16e", upper[same])
  list(lower = lo, upper = hi)
}

.survic_display_table <- function(x, digits, limits = list()) {
  out <- lapply(x, .survic_number, digits = digits)
  for (pair in limits) {
    if (all(pair %in% names(x))) out[pair] <- .survic_bound_display(x[[pair[1L]]], x[[pair[2L]]], digits)
  }
  as.data.frame(out, row.names = row.names(x), optional = TRUE)
}

.survic_display_matrix <- function(x, digits) {
  matrix(.survic_number(as.numeric(x), digits), nrow(x), ncol(x), dimnames = dimnames(x))
}

.survic_prediction <- function(x) {
  class(x) <- c("survic_prediction", "data.frame")
  x
}

print.survic_prediction <- function(x, ..., digits = 5L, row.names = FALSE,
                                    right = TRUE, details = FALSE) {
  .turnbull_print_args(digits, details = details)
  plain <- .survic_plain_table(x)
  type <- attr(x, "type", exact = TRUE)
  ph_columns <- c("profile_index", "time_index", "time", "survival", "lower", "upper",
                  "identified", "status", "identification_status", "value_status")
  if (!details && setequal(names(plain), ph_columns)) {
    values <- if (identical(type, "bounds")) c("lower", "upper", "identified") else "survival"
    plain <- plain[c("profile_index", "time", values)]
    status <- x$value_status
    status[status %in% c("evaluated", "conditional_bounds")] <- ""
    if (any(nzchar(status))) plain$note <- .survic_readable_status(status)
    state <- attr(x, "fit_status", exact = TRUE)
    if (length(state) && state != "converged") cat("Fit:", .survic_readable_status(state), "\n")
    if (identical(type, "bounds")) cat("Identification limits conditional on the fitted model\n")
  }
  view <- .survic_display_table(plain, digits, list(c("lower", "upper")))
  for (name in intersect(c("time", "probability"), names(x))) {
    view[[name]] <- .survic_distinct(x[[name]], digits)
  }
  print(view, ..., row.names = row.names, right = right)
  invisible(x)
}

.survic_readable_status <- function(x) {
  labels <- c(finite_stationary = "finite stationary solution",
              finite_identified = "finite identified solution",
              existence_inconclusive = "existence of a finite maximum has not been established",
              finite = "finite maximum established",
              weak_information = "weak information",
              weak_identification = "weak identification",
              baseline_only = "baseline only",
              undefined_representation = "representation undefined",
              unavailable_fit = "fit unavailable")
  out <- gsub("_", " ", x, fixed = TRUE)
  known <- x %in% names(labels)
  out[known] <- labels[x[known]]
  out
}

.survic_confint <- function(x) {
  class(x) <- c("survic_confint", "matrix", "array")
  x
}

# Arithmetic and transposition change the interpretation of the interval
# metadata. Return the base result, with its dimensions and names.
.survic_confint_values <- function(x) {
  attributes(x) <- attributes(x)[intersect(names(attributes(x)), c("dim", "dimnames", "names"))]
  x
}

Math.survic_confint <- function(x, ...) {
  .survic_confint_values(NextMethod())
}

Ops.survic_confint <- function(e1, e2) {
  .survic_confint_values(NextMethod())
}

t.survic_confint <- function(x) {
  t(.survic_confint_values(x))
}

print.survic_confint <- function(x, ..., digits = 5L, details = FALSE) {
  .turnbull_summary_dots(...)
  .turnbull_print_args(digits, details = details)
  level <- .survic_number(100 * attr(x, "level", exact = TRUE), digits)
  method <- attr(x, "method", exact = TRUE)
  method <- if (identical(method, "profile_lr_chisq")) "profile likelihood ratio" else
    if (identical(method, "normal_bootstrap_wald")) "Wald (bootstrap)" else "Wald (observed information)"
  cat(level, "% confidence intervals | ", method, " | ", .survic_readable_status(attr(x, "scale")),
      "\n", sep = "")
  shown <- .survic_display_matrix(x, digits)
  ends <- .survic_bound_display(x[, 1L], x[, 2L], digits)
  shown[, 1L] <- ends$lower
  shown[, 2L] <- ends$upper
  print(shown, quote = FALSE, right = TRUE)
  status <- attr(x, "status", exact = TRUE)
  if (details) {
    for (name in intersect(c("status", "fit_status", "inference_status", "identification", "bootstrap"),
                           names(attributes(x)))) {
      cat(name, "\n", sep = "")
      print(attr(x, name, exact = TRUE))
    }
  } else if (anyNA(x)) {
    reason <- unique(status[is.na(x)])
    reason <- reason[!is.na(reason) & reason != "ok"]
    cat("Some limits are unavailable")
    if (length(reason)) cat(": ", paste(.survic_readable_status(reason), collapse = ", "), sep = "")
    cat(".\n")
  }
  invisible(x)
}
