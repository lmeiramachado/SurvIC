# Ordered sweep implementation; no third-party code copied.
# Internal construction of maximal incidence regions for interval-censored NPMLE.
# Construct Turnbull support regions with an ordered sweep
#
# x: A validated `survic_intervals` data frame from `.ic_validate()`.
# positive_weights_only: If TRUE, only positive-weight observations
#   determine the support. Zero-weight rows are retained in `x` but ignored
#   for the incidence-maximality calculation. FALSE uses all rows, so a
#   zero-weight observation can restrict the support without supplying
#   information to the positive-weight likelihood.
# Returns: A `survic_support` list with `intervals`, `patterns`,
#   `source_cells`, `time_origin`, `diagnostics`, and `provenance`.
#   No masses are estimated.
#   Patterns contain original one-based row positions, not subject IDs.
#   Source cells index the complete ordered partition before reduction.
#   The diagnostic `n_dominated` counts nonempty cells discarded by strict
#   pattern inclusion, not distinct patterns or empty cells.
.ic_support <- function(x, positive_weights_only = TRUE) {
  origin <- .ic_check_intervals(x)
  if (!is.logical(positive_weights_only) ||
      !is.null(dim(positive_weights_only)) || length(positive_weights_only) != 1L ||
      is.na(positive_weights_only)) {
    stop("`positive_weights_only` must be a single TRUE or FALSE without dimensions.",
         call. = FALSE)
  }
  n <- nrow(x)
  active <- if (positive_weights_only) which(x$weight > 0) else seq_len(nrow(x))
  if (!length(active)) stop("No active observations.", call. = FALSE)
  z <- x[active, , drop = FALSE]
  endpoints <- sort(unique(c(z$left[is.finite(z$left)],
                             z$right[is.finite(z$right)], origin)))
  if (!length(endpoints)) stop("No finite endpoints.", call. = FALSE)

  # Preserve the reference's complete atomic partition and numbering. Every
  # observed set occupies one inclusive range of integer cell indices.
  u <- length(endpoints)
  offset <- if (is.null(origin)) 0L else -1L
  point_cells <- 2L * seq_len(u) + offset
  n_cells <- 2L * u + offset + 1L
  left <- right <- rep(Inf, n_cells)
  lc <- rc <- rep(FALSE, n_cells)
  left[point_cells] <- right[point_cells] <- endpoints
  lc[point_cells] <- rc[point_cells] <- TRUE
  gap_cells <- point_cells + 1L
  left[gap_cells] <- endpoints
  right[gap_cells] <- c(endpoints[-1L], Inf)
  if (is.null(origin)) {
    left[1L] <- -Inf
    right[1L] <- endpoints[1L]
  }

  na <- length(active)
  start_cell <- rep.int(1L, na)
  end_cell <- rep.int(n_cells, na)
  has_left <- z$type != "left"
  has_right <- z$type != "right"
  start_cell[has_left] <- 2L * match(z$left[has_left], endpoints) + offset +
    as.integer(z$type[has_left] != "exact")
  end_cell[has_right] <- 2L * match(z$right[has_right], endpoints) + offset

  # Events mark changes of membership, including simultaneous departures and
  # arrivals. Departures are processed first because the ranges are inclusive.
  events <- sort(unique(c(start_cell, end_cell + 1L)))
  starts <- order(start_cell)
  ends <- order(end_cell)
  n_start <- tabulate(match(start_cell, events), length(events))
  n_end <- tabulate(match(end_cell + 1L, events), length(events))

  # Dense active set with inverse positions: add/remove each observation once.
  # Swap-with-last removal avoids scanning all observations at every event.
  members <- position <- integer(na)
  count <- 0L
  next_start <- next_end <- 1L
  added_since_end <- FALSE
  previous <- 1L
  nonempty_cells <- 0L
  first <- last <- integer(na)
  patterns <- vector("list", na)
  n_regions <- 0L

  for (e in seq_along(events)) {
    cell <- events[e]
    if (count > 0L) nonempty_cells <- nonempty_cells + cell - previous
    if (n_end[e] > 0L) {
      # The set just before a departure is maximal iff an observation arrived
      # since the previous departure. Otherwise it is a subset of an earlier
      # set. An emitted set cannot be dominated later: a member ends here.
      if (added_since_end) {
        n_regions <- n_regions + 1L
        first[n_regions] <- previous
        last[n_regions] <- cell - 1L
        patterns[[n_regions]] <- sort.int(active[members[seq_len(count)]],
                                          method = "radix")
      }
      added_since_end <- FALSE
      for (i in ends[seq.int(next_end, length.out = n_end[e])]) {
        slot <- position[i]
        moved <- members[count]
        members[slot] <- moved
        position[moved] <- slot
        position[i] <- 0L
        count <- count - 1L
      }
      next_end <- next_end + n_end[e]
    }
    if (n_start[e] > 0L) {
      incoming <- starts[seq.int(next_start, length.out = n_start[e])]
      slots <- count + seq_along(incoming)
      members[slots] <- incoming
      position[incoming] <- slots
      count <- count + n_start[e]
      next_start <- next_start + n_start[e]
      added_since_end <- TRUE
    }
    previous <- cell
  }
  if (!n_regions) stop("No maximal support cells found.", call. = FALSE)
  first <- first[seq_len(n_regions)]
  last <- last[seq_len(n_regions)]
  patterns <- patterns[seq_len(n_regions)]
  # A constant pattern run is already one merged block; no post-hoc merging
  # or pairwise subset comparisons are needed for these convex observed sets.
  blocks <- lapply(seq_len(n_regions), function(j) seq.int(first[j], last[j]))
  tab <- data.frame(
    region = seq_len(n_regions),
    left = left[first], right = right[last],
    left_closed = lc[first], right_closed = rc[last],
    point = left[first] == right[last] & lc[first] & rc[last],
    unbounded = !is.finite(left[first]) | !is.finite(right[last]),
    stringsAsFactors = FALSE
  )
  ans <- list(
    intervals = tab,
    patterns = patterns,
    source_cells = blocks,
    time_origin = origin,
    diagnostics = list(n_observations = nrow(x), n_active = na,
                       n_elementary = n_cells, n_regions = nrow(tab),
                       n_dominated = nonempty_cells - sum(last - first + 1L))
  )
  invalid_pattern <- vapply(ans$patterns, function(p) {
    !is.integer(p) || !length(p) || anyNA(p) || any(p < 1L | p > n) ||
      is.unsorted(p, strictly = TRUE) ||
      (positive_weights_only && any(x$weight[p] <= 0))
  }, logical(1))
  if (any(invalid_pattern)) {
    stop("Internal support error: invalid observation indices in `patterns`.",
         call. = FALSE)
  }
  ans$provenance <- .ic_support_provenance(x, positive_weights_only)
  class(ans) <- "survic_support"
  ans
}


# Shared defensive validation, extracted unchanged from the support constructor.
# This does not normalize or mutate x and never constructs support regions.
.ic_check_intervals <- function(x) {
  if (!inherits(x, "survic_intervals") || !is.data.frame(x) ||
      !identical(names(x), c("id", "left", "right", "type", "weight"))) {
    stop("`x` must be a normalized `survic_intervals` object.", call. = FALSE)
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
  invisible(origin)
}

# R copy-on-modify keeps these vectors shared until an input is changed.
# IDs disambiguate permutations of observations with identical censoring sets.
.ic_support_provenance <- function(x, positive_weights_only) {
  list(version = 1L, id = x$id, left = x$left, right = x$right,
       type = x$type, positive = x$weight > 0,
       time_origin = attr(x, "time_origin", exact = TRUE),
       positive_weights_only = isTRUE(positive_weights_only))
}
