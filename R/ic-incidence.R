# Binary incidence on the positive-weight rows, preserving original row order.
.ic_incidence <- function(x, support,
                          representation = c("auto", "dense", "sparse")) {
  representation <- match.arg(representation)
  .ic_check_intervals(x)
  active <- which(x$weight > 0)
  .ic_check_support(x, support, active)
  n <- length(active)
  m <- nrow(support$intervals)
  sizes <- lengths(support$patterns)
  nnz <- sum(as.double(sizes))
  total <- as.double(n) * m
  chosen <- .ic_incidence_format(n, m, nnz, representation)

  # One lookup table replaces repeatedly hashing the active rows per pattern.
  row_map <- integer(nrow(x))
  row_map[active] <- seq_len(n)
  rows <- row_map[unlist(support$patterns, use.names = FALSE)]
  if (chosen == "sparse") {
    # Pass column pointers instead of retaining a length-nnz column vector here.
    # Matrix may expand these pointers internally during construction.
    A <- Matrix::sparseMatrix(i = rows, p = c(0, cumsum(as.double(sizes))),
                              x = rep.int(1, nnz), dims = c(n, m), repr = "C")
  } else {
    A <- matrix(0, nrow = n, ncol = m)
    A[cbind(rows, rep.int(seq_len(m), sizes))] <- 1
  }
  nnz <- length(rows)
  result <- list(A = A, rows = active, ids = x$id[active],
                 weights = x$weight[active], regions = support$intervals$region,
                 representation = chosen, nnz = nnz, density = nnz / total)
  class(result) <- "survic_incidence"
  result
}

# Payload estimates plus fixed headers, in bytes; not peak-allocation bounds.
# Separate policy permits tests of missing Matrix and huge dimensions without
# changing installed packages or allocating huge matrices.
.ic_incidence_format <- function(n, m, nnz, representation,
                                 matrix_available = NULL) {
  total <- as.double(n) * m
  dense_ok <- total <= 5e7
  sparse_ok <- n <= .Machine$integer.max && m < .Machine$integer.max &&
    nnz <= .Machine$integer.max
  if (representation == "dense") {
    if (!dense_ok) stop("Dense matrix would be too large; select sparse representation.",
                       call. = FALSE)
    return("dense")
  }
  dense_bytes <- 8 * total + 216
  sparse_bytes <- 12 * nnz + 4 * (as.double(m) + 1) + 1500
  # No optional namespace lookup when dense already wins the cost comparison.
  if (representation == "auto" && dense_ok &&
      (!sparse_ok || dense_bytes <= sparse_bytes)) return("dense")
  if (is.null(matrix_available)) {
    matrix_available <- requireNamespace("Matrix", quietly = TRUE)
  }
  if (representation == "sparse") {
    if (!matrix_available) stop("Sparse representation requires the optional `Matrix` package.",
                               call. = FALSE)
    if (!sparse_ok) stop("Sparse matrix dimensions or nnz exceed supported index range.",
                        call. = FALSE)
    return("sparse")
  }
  if (matrix_available && sparse_ok && (!dense_ok || sparse_bytes < dense_bytes)) {
    return("sparse")
  }
  if (!dense_ok) {
    stop("Dense matrix would be too large and no usable sparse representation is available; check `Matrix` and index limits.",
         call. = FALSE)
  }
  "dense"
}

# Validate support without recomputing/storing its incidence patterns. Cell
# counts establish complete maximal runs; membership checks cost O(nnz).
.ic_check_support <- function(x, support, active) {
  fail <- function(message) stop(message, call. = FALSE)
  fields <- c("intervals", "patterns", "source_cells", "time_origin",
              "diagnostics", "provenance")
  if (!inherits(support, "survic_support") || !is.list(support) ||
      !is.null(dim(support)) || !identical(names(support), fields)) {
    fail("`support` must be a current `survic_support` object with provenance; rebuild with `.ic_support(x)`.")
  }
  if (!identical(support$provenance, .ic_support_provenance(x, TRUE))) {
    fail("Support provenance does not match `x` or positive_weights_only = TRUE; rebuild with `.ic_support(x)`.")
  }
  origin <- attr(x, "time_origin", exact = TRUE)
  if (!identical(support$time_origin, origin)) fail("Support time_origin does not match `x`.")
  tab <- support$intervals
  columns <- c("region", "left", "right", "left_closed", "right_closed", "point", "unbounded")
  if (!is.data.frame(tab) || !identical(names(tab), columns) || nrow(tab) < 1L) {
    fail("Invalid support intervals: expected the complete nonempty region table.")
  }
  m <- nrow(tab)
  for (column in columns) {
    v <- tab[[column]]
    valid <- if (column == "region") is.integer(v) else
      if (column %in% c("left", "right")) is.numeric(v) && !is.complex(v) else is.logical(v)
    if (!valid || is.object(v) || !is.null(dim(v)) || length(v) != m || anyNA(v)) {
      fail(paste0("Invalid support column `", column, "`: wrong type, dimensions, length or missing values."))
    }
  }
  if (!identical(tab$region, seq_len(m))) fail("Support region identifiers must be 1, ..., m.")
  if (any(tab$left > tab$right | tab$left == Inf | tab$right == -Inf |
          (!is.finite(tab$left) & tab$left_closed) |
          (!is.finite(tab$right) & tab$right_closed) |
          (tab$left == tab$right & !(tab$left_closed & tab$right_closed))) ||
      !identical(tab$point, tab$left == tab$right & tab$left_closed & tab$right_closed) ||
      !identical(tab$unbounded, !is.finite(tab$left) | !is.finite(tab$right))) {
    fail("Incoherent support bounds or inclusion indicators.")
  }
  patterns <- support$patterns
  blocks <- support$source_cells
  if (!is.list(patterns) || !is.null(dim(patterns)) || length(patterns) != m ||
      !is.list(blocks) || !is.null(dim(blocks)) || length(blocks) != m) {
    fail("Invalid support patterns or source_cells: expected one list entry per region.")
  }
  d <- support$diagnostics
  dnames <- c("n_observations", "n_active", "n_elementary", "n_regions", "n_dominated")
  if (!is.list(d) || !is.null(dim(d)) || !identical(names(d), dnames)) {
    fail("Invalid support diagnostics: expected the complete named list.")
  }
  for (name in dnames) {
    v <- d[[name]]
    if (!is.numeric(v) || is.complex(v) || is.object(v) || !is.null(dim(v)) ||
        length(v) != 1L || !is.finite(v) || v < 0 || v != floor(v)) {
      fail(paste0("Invalid support diagnostic `", name, "`: expected a finite nonnegative whole number."))
    }
  }
  if (d$n_observations != nrow(x) || d$n_active != length(active) || d$n_regions != m) {
    fail("Support dimensions or active rows do not match `x`.")
  }

  # Recover complete atomic indexing independently from the input endpoints.
  z <- x[active, , drop = FALSE]
  endpoints <- sort(unique(c(z$left[is.finite(z$left)], z$right[is.finite(z$right)], origin)))
  u <- length(endpoints)
  if (u > (.Machine$integer.max - 2) / 2) fail("Too many endpoints for support cell indices.")
  offset <- if (is.null(origin)) 0L else -1L
  n_cells <- 2L * u + offset + 1L
  start <- rep.int(1L, length(active))
  end <- rep.int(n_cells, length(active))
  has_left <- z$type != "left"
  has_right <- z$type != "right"
  start[has_left] <- 2L * match(z$left[has_left], endpoints) + offset +
    as.integer(z$type[has_left] != "exact")
  end[has_right] <- 2L * match(z$right[has_right], endpoints) + offset
  incoming <- tabulate(start, n_cells + 1L)
  outgoing <- tabulate(end + 1L, n_cells + 1L)
  cells <- seq_len(n_cells)
  coverage <- cumsum(incoming - outgoing)[cells]
  last_start <- cummax(ifelse(incoming[cells] > 0L, cells, 0L))
  last_end <- cummax(ifelse(outgoing[cells] > 0L, cells, 0L))
  # Complete maximal runs: an arrival since the previous departure, immediately
  # before another departure. Simultaneous departure/arrival starts a new run.
  last <- which(outgoing[cells + 1L] > 0L & last_start > 0L & last_start >= last_end)
  first <- pmax(last_start[last], last_end[last])
  if (length(last) != m) fail("Support regions do not match the maximal regions of `x`.")
  if (d$n_elementary != n_cells ||
      d$n_dominated != sum(coverage > 0L) - sum(last - first + 1L)) {
    fail("Support cell diagnostics do not match `x`.")
  }
  # Decode boundary cells without another table of every atomic interval.
  left_point <- (first - offset) %% 2L == 0L
  right_point <- (last - offset) %% 2L == 0L
  expected_left <- rep(-Inf, m)
  ix <- (first - offset) %/% 2L
  expected_left[ix > 0L] <- endpoints[ix[ix > 0L]]
  expected_right <- rep(Inf, m)
  ix <- (last - offset + 1L) %/% 2L
  expected_right[ix <= u] <- endpoints[ix[ix <= u]]
  if (any(tab$left != expected_left | tab$right != expected_right |
          tab$left_closed != left_point | tab$right_closed != right_point)) {
    fail("Support region geometry does not match `x`.")
  }
  row_map <- integer(nrow(x))
  row_map[active] <- seq_along(active)
  for (j in seq_len(m)) {
    p <- patterns[[j]]
    if (!is.integer(p) || is.object(p) || !is.null(dim(p)) || !length(p) || anyNA(p) ||
        any(p < 1L | p > nrow(x)) || is.unsorted(p, strictly = TRUE)) {
      fail(sprintf("Invalid observation indices in `support$patterns[[%d]]`.", j))
    }
    q <- row_map[p]
    if (any(q == 0L) || length(p) != coverage[first[j]] ||
        any(start[q] > first[j] | end[q] < last[j])) {
      fail(sprintf("Invalid or incompatible incidence pattern in region %d.", j))
    }
    b <- blocks[[j]]
    if (!is.integer(b) || is.object(b) || !is.null(dim(b)) || anyNA(b) ||
        !identical(b, seq.int(first[j], last[j]))) {
      fail(sprintf("Invalid source_cells in region %d.", j))
    }
  }
  invisible(NULL)
}
