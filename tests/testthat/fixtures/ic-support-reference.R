# Reference implementation; no third-party code copied.
# Internal construction of maximal incidence regions for interval-censored NPMLE.
#' Construct Turnbull support regions
#'
#' @param x A validated `survic_intervals` data frame from `.ic_validate()`.
#' @param positive_weights_only If TRUE, only positive-weight observations
#'   determine the support. Zero-weight rows are retained in `x` but ignored
#'   for the incidence-maximality calculation. FALSE uses all rows, so a
#'   zero-weight observation can restrict the support without supplying
#'   information to the positive-weight likelihood.
#' @return A `survic_support` list with `intervals`, `patterns`,
#'   `source_cells`, `time_origin`, and `diagnostics`. No masses are estimated.
#'   Patterns contain original one-based row positions, not subject IDs.
#'   Source cells index the complete ordered partition before reduction.
#'   The diagnostic `n_dominated` counts nonempty cells discarded by strict
#'   pattern inclusion, not distinct patterns or empty cells.
#' @keywords internal
.ic_support <- function(x, positive_weights_only = TRUE) {
  if (!inherits(x, "survic_intervals") || !is.data.frame(x) ||
      !identical(names(x), c("id", "left", "right", "type", "weight"))) {
    stop("`x` must be a normalized `survic_intervals` object.", call. = FALSE)
  }
  if (!is.logical(positive_weights_only) ||
      !is.null(dim(positive_weights_only)) || length(positive_weights_only) != 1L ||
      is.na(positive_weights_only)) {
    stop("`positive_weights_only` must be a single TRUE or FALSE without dimensions.",
         call. = FALSE)
  }
  # Check shape and storage types before comparisons or row subsetting. An
  # existing class label does not ensure that an object has remained valid.
  n <- nrow(x)
  if (n < 1L) stop("`x` must contain at least one observation.", call. = FALSE)
  real_vector <- function(v) {
    is.numeric(v) && !is.complex(v) && is.null(dim(v))
  }
  reject_rows <- function(bad, message) {
    rows <- which(bad)
    if (length(rows)) {
      shown <- paste(rows[seq_len(min(length(rows), 10L))], collapse = ", ")
      if (length(rows) > 10L) shown <- paste0(shown, ", ...")
      stop(message, " Observations: ", shown, ".", call. = FALSE)
    }
  }
  for (column in names(x)) {
    v <- x[[column]]
    if (!is.null(dim(v)) || length(v) != n) {
      stop("Column `", column, "` must be a vector without dimensions, of length n.",
           call. = FALSE)
    }
    valid_type <- if (column == "id") real_vector(v) || is.character(v) else
      if (column == "type") is.character(v) else real_vector(v)
    if (!valid_type) {
      expected <- if (column == "id") "real numeric or character" else
        if (column == "type") "character" else "real numeric"
      stop("Column `", column, "` must be ", expected, ".", call. = FALSE)
    }
    reject_rows(is.na(v), paste0("Column `", column, "` must not contain missing values."))
  }
  reject_rows(duplicated(x$id), "Column `id` must be unique; repeated identifiers.")
  reject_rows(!x$type %in% c("exact", "interval", "left", "right"),
              "Column `type` contains an unknown censoring type.")
  reject_rows(!is.finite(x$weight) | x$weight < 0,
              "Column `weight` must contain finite nonnegative values.")
  if (!any(x$weight > 0)) {
    stop("Column `weight` must contain at least one positive value.", call. = FALSE)
  }
  reject_rows(
    (x$type == "exact" & !(is.finite(x$left) & x$left == x$right)) |
      (x$type == "interval" & !(is.finite(x$left) & is.finite(x$right) &
                                  x$left < x$right)) |
      (x$type == "left" & !(x$left == -Inf & is.finite(x$right))) |
      (x$type == "right" & !(is.finite(x$left) & x$right == Inf)),
    "Incoherent censoring type and endpoints; rerun `.ic_validate()`.")
  origin <- attr(x, "time_origin", exact = TRUE)
  if (!is.null(origin) &&
      (!real_vector(origin) || length(origin) != 1L || !is.finite(origin))) {
    stop("`time_origin` must be NULL or a single finite real numeric value without dimensions.",
         call. = FALSE)
  }
  if (!is.null(origin)) {
    # Inactive rows still have to satisfy the validated input contract.
    reject_rows((is.finite(x$left) & x$left < origin) |
                  (is.finite(x$right) & x$right < origin),
                "Finite endpoints must be >= `time_origin`.")
  }
  active <- if (positive_weights_only) which(x$weight > 0) else seq_len(nrow(x))
  if (!length(active)) stop("No active observations.", call. = FALSE)
  z <- x[active, , drop = FALSE]
  endpoints <- sort(unique(c(z$left[is.finite(z$left)],
                             z$right[is.finite(z$right)], origin)))
  if (!length(endpoints)) stop("No finite endpoints.", call. = FALSE)

  # Elementary cells: singleton endpoints and open gaps. This explicitly
  # distinguishes {t}, (a,t), and (t,b) when exact events are present.
  left <- numeric(0); right <- numeric(0)
  lc <- logical(0); rc <- logical(0)
  add_cell <- function(a, b, a_closed, b_closed) {
    left <<- c(left, a); right <<- c(right, b)
    lc <<- c(lc, a_closed); rc <<- c(rc, b_closed)
  }
  if (is.null(origin)) add_cell(-Inf, endpoints[1L], FALSE, FALSE)
  for (k in seq_along(endpoints)) {
    v <- endpoints[k]
    add_cell(v, v, TRUE, TRUE)
    if (k < length(endpoints)) add_cell(v, endpoints[k + 1L], FALSE, FALSE)
  }
  add_cell(endpoints[length(endpoints)], Inf, FALSE, FALSE)
  n_cells <- length(left)
  patterns <- vector("list", n_cells)
  for (j in seq_len(n_cells)) {
    is_point <- lc[j] && rc[j] && left[j] == right[j]
    if (is_point) {
      t <- left[j]
      inside <- (z$type == "exact" & t == z$left) |
        (z$type == "interval" & z$left < t & t <= z$right) |
        (z$type == "left" & t <= z$right) |
        (z$type == "right" & t > z$left)
    } else {
      # Entire open gap lies inside an observation interval.
      # Uses endpoints, not midpoints (safe with infinities/large values).
      inside <- (z$type == "interval" & z$left <= left[j] & right[j] <= z$right) |
        (z$type == "left" & right[j] <= z$right) |
        (z$type == "right" & z$left <= left[j])
    }
    patterns[[j]] <- active[which(inside)]
  }

  # An incidence pattern strictly contained in another is dominated:
  # shifting its mass to the dominating cell cannot reduce likelihood.
  has_mass <- lengths(patterns) > 0L
  keep <- has_mass
  candidate <- which(has_mass)
  for (j in candidate) {
    p <- patterns[[j]]
    for (k in candidate) {
      q <- patterns[[k]]
      if (length(q) > length(p) && all(p %in% q)) {
        keep[j] <- FALSE
        break
      }
    }
  }
  chosen <- which(keep)
  if (!length(chosen)) stop("No maximal support cells found.", call. = FALSE)

  # Merge only consecutive chosen cells with identical incidence patterns.
  # Do not merge across gaps or across different patterns.
  blocks <- list()
  for (j in chosen) {
    if (length(blocks)) {
      last <- length(blocks)
      prev <- blocks[[last]][length(blocks[[last]])]
      if (j == prev + 1L && identical(patterns[[j]], patterns[[prev]])) {
        blocks[[last]] <- c(blocks[[last]], j)
        next
      }
    }
    blocks[[length(blocks) + 1L]] <- j
  }
  first <- vapply(blocks, function(b) b[1L], integer(1))
  last <- vapply(blocks, function(b) b[length(b)], integer(1))
  tab <- data.frame(
    region = seq_along(blocks),
    left = left[first], right = right[last],
    left_closed = lc[first], right_closed = rc[last],
    point = left[first] == right[last] & lc[first] & rc[last],
    unbounded = !is.finite(left[first]) | !is.finite(right[last]),
    stringsAsFactors = FALSE
  )
  ans <- list(
    intervals = tab,
    patterns = lapply(first, function(j) patterns[[j]]),
    source_cells = blocks,
    time_origin = origin,
    diagnostics = list(n_observations = nrow(x), n_active = length(active),
                       n_elementary = n_cells, n_regions = nrow(tab),
                       n_dominated = sum(has_mass & !keep))
  )
  # Never pass corrupt row indices to a downstream incidence calculation.
  invalid_pattern <- vapply(ans$patterns, function(p) {
    !is.integer(p) || !length(p) || anyNA(p) || any(p < 1L | p > n) ||
      is.unsorted(p, strictly = TRUE) ||
      (positive_weights_only && any(x$weight[p] <= 0))
  }, logical(1))
  if (any(invalid_pattern)) {
    stop("Internal support error: invalid observation indices in `patterns`.",
         call. = FALSE)
  }
  class(ans) <- "survic_support"
  ans
}
