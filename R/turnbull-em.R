# Weighted Turnbull EM. Only roundoff normalization, no acceleration or floors.
.turnbull_em <- function(incidence, init = NULL, tol = 1e-8,
                        maxit = 10000L, trace = FALSE) {
  fail <- function(message) stop(message, call. = FALSE)
  real_vector <- .turnbull_em_real_vector
  fields <- c("A", "rows", "ids", "weights", "regions", "representation", "nnz", "density")
  if (!inherits(incidence, "survic_incidence") || !is.list(incidence) ||
      !is.null(dim(incidence)) || !identical(names(incidence), fields)) {
    fail("`incidence` must have the complete structure produced by `.ic_incidence()`.")
  }
  A <- incidence$A
  sparse <- inherits(A, "dgCMatrix")
  if (sparse) {
    if (!isS4(A)) fail("Invalid structural integrity of `incidence$A` (expected S4 dgCMatrix).")
    if (!requireNamespace("Matrix", quietly = TRUE)) {
      fail("Sparse incidence requires the optional `Matrix` package.")
    }
    valid <- tryCatch(methods::validObject(A, test = TRUE, complete = TRUE),
                      error = function(e) conditionMessage(e))
    if (!isTRUE(valid)) fail("Invalid structural integrity of `incidence$A` (dgCMatrix).")
    aval <- A@x
  } else {
    if (!is.matrix(A) || is.object(A) || !is.numeric(A) || is.complex(A)) {
      fail("`incidence$A` must be a base numeric matrix or a valid dgCMatrix.")
    }
    aval <- as.vector(A)
  }
  nr <- nrow(A)
  nc <- ncol(A)
  if (nr < 1L || nc < 1L) fail("The incidence matrix must have positive dimensions.")
  if (anyNA(aval) || any(!is.finite(aval)) || any(!(aval %in% c(0, 1)))) {
    fail("`incidence$A` must contain only finite zeros and ones.")
  }
  expected_format <- if (sparse) "sparse" else "dense"
  if (!identical(incidence$representation, expected_format)) {
    fail("`incidence$representation` does not match the matrix storage.")
  }
  rows <- incidence$rows
  if (!is.integer(rows) || is.object(rows) || !is.null(dim(rows)) ||
      length(rows) != nr || anyNA(rows) || any(rows < 1L) ||
      is.unsorted(rows, strictly = TRUE)) {
    fail("`incidence$rows` must be strictly increasing positive integer original positions, one per row.")
  }
  ids <- incidence$ids
  # Match the identifier types admitted upstream; identifiers are not times.
  if (!((is.numeric(ids) && !is.complex(ids)) || is.character(ids)) ||
      !is.null(dim(ids)) || length(ids) != nr || anyNA(ids) || anyDuplicated(ids)) {
    fail("`incidence$ids` must be unique nonmissing numeric or character identifiers, one per row.")
  }
  if (!identical(incidence$regions, seq_len(nc))) {
    fail("`incidence$regions` must be the integer vector 1, ..., ncol(A), without coercion.")
  }
  w <- incidence$weights
  if (!real_vector(w) || length(w) != nr || anyNA(w) ||
      any(!is.finite(w)) || any(w <= 0)) {
    fail("`incidence$weights` must be finite, positive, and match matrix rows.")
  }
  actual_nnz <- sum(aval != 0)
  nnz <- incidence$nnz
  density <- incidence$density
  if (!real_vector(nnz) || length(nnz) != 1L || !is.finite(nnz) || nnz != actual_nnz) {
    fail("`incidence$nnz` does not match the binary matrix.")
  }
  if (!real_vector(density) || length(density) != 1L || !is.finite(density) ||
      density != actual_nnz / (as.double(nr) * nc)) {
    fail("`incidence$density` does not match the binary matrix.")
  }
  if (any(as.numeric(A %*% rep.int(1, nc)) < 1)) {
    fail("Every incidence row must contain at least one compatible region.")
  }
  # Older versions of base R do not dispatch crossprod() to Matrix methods.
  incidence_crossprod <- if (sparse) Matrix::crossprod else base::crossprod
  if (any(as.numeric(incidence_crossprod(A, rep.int(1, nr))) < 1)) {
    fail("Every incidence column must contain at least one observation.")
  }
  .turnbull_em_check_controls(tol, maxit, trace)
  maxit <- as.integer(maxit)
  show_indices <- function(ix) {
    paste0(paste(ix[seq_len(min(length(ix), 10L))], collapse = ", "),
           if (length(ix) > 10L) ", ..." else "")
  }
  # Reject loss at BOTH divisions: no observation is silently discarded.
  v <- w / max(w)
  v <- v / sum(v)
  lost <- which(v == 0)
  if (length(lost)) {
    fail(paste0("Positive weights underflow during normalization. Original observation positions: ",
                show_indices(rows[lost]), ". Review the relative weight range; uniform rescaling cannot recover lost ratios."))
  }
  if (is.null(init)) {
    p <- rep.int(1 / nc, nc)
  } else {
    if (!real_vector(init) || length(init) != nc || anyNA(init) ||
        any(!is.finite(init)) || any(init < 0) || !any(init > 0)) {
      fail("`init` must be a finite nonnegative mass vector of length ncol(A).")
    }
    p <- init / max(init)
    p <- p / sum(p)
    lost <- which(init > 0 & p == 0)
    if (length(lost)) {
      fail(paste0("Positive initial masses underflow during normalization. Regions: ",
                  show_indices(lost), ". Deliberate zero masses are permitted."))
    }
  }
  q <- as.numeric(A %*% p)
  if (any(!is.finite(q)) || any(q <= 0)) {
    fail(paste0("Initial masses give zero probability to at least one observation; use a positive start. Original observation positions: ",
                show_indices(rows[which(!is.finite(q) | q <= 0)]), "."))
  }
  objective <- function(q) sum(v * log(q))
  # Only gather incident rows. In particular, never evaluate 0 * Inf.
  incident_rows <- function(j) {
    if (!sparse) return(which(A[, j] == 1))
    first <- A@p[j] + 1L
    last <- A@p[j + 1L]
    if (first > last) return(integer())
    ix <- seq.int(first, last)
    A@i[ix[A@x[ix] != 0]] + 1L
  }
  gradient <- function(q) {
    ratio <- v / q
    if (all(is.finite(ratio))) return(as.numeric(incidence_crossprod(A, ratio)))
    # Inf is an honest nonrepresentable score, not a finite certificate.
    vapply(seq_len(nc), function(j) sum(ratio[incident_rows(j)]), numeric(1))
  }
  posterior_update <- function(p, q) {
    vapply(seq_len(nc), function(j) {
      if (p[j] == 0) return(0)
      ix <- incident_rows(j)
      # q_i >= p_j for incident rows, so each posterior is bounded by one.
      sum(v[ix] * (p[j] / q[ix]))
    }, numeric(1))
  }
  ell <- objective(q)
  grad <- gradient(q)
  score_overflows <- as.integer(any(!is.finite(grad)))
  posterior_updates <- 0L
  gap <- max(0, max(grad) - 1)
  converged <- is.finite(gap) && gap <= tol
  iter <- 0L
  delta <- change <- NA_real_
  nonmonotone <- FALSE
  # Geometric capacity growth keeps total history allocations linear in K.
  if (trace) {
    capacity <- min(as.double(maxit) + 1, 1024)
    h_ell <- h_gap <- h_change <- h_delta <- rep(NA_real_, capacity)
    h_ell[1L] <- ell
    h_gap[1L] <- gap
  }
  while (!converged && iter < maxit) {
    if (all(is.finite(grad))) {
      raw <- p * grad
    } else {
      raw <- posterior_update(p, q)
      posterior_updates <- posterior_updates + 1L
    }
    if (any(!is.finite(raw)) || all(raw == 0)) fail("The EM update failed numerically.")
    p_new <- raw / sum(raw)
    q_new <- as.numeric(A %*% p_new)
    if (any(!is.finite(q_new)) || any(q_new <= 0)) {
      fail(paste0("EM produced zero likelihood for a positive-weight observation; double precision is insufficient. Original observation positions: ",
                  show_indices(rows[which(!is.finite(q_new) | q_new <= 0)]), "."))
    }
    ell_new <- objective(q_new)
    change <- ell_new - ell
    nonmonotone <- nonmonotone || change < -1e-12
    delta <- max(abs(p_new - p))
    p <- p_new
    q <- q_new
    ell <- ell_new
    grad <- gradient(q)
    score_overflows <- score_overflows + as.integer(any(!is.finite(grad)))
    gap <- max(0, max(grad) - 1)
    iter <- iter + 1L
    converged <- is.finite(gap) && gap <= tol
    if (trace) {
      at <- as.double(iter) + 1
      if (at > capacity) {
        capacity <- min(as.double(maxit) + 1, 2 * capacity)
        length(h_ell) <- length(h_gap) <- length(h_change) <- length(h_delta) <- capacity
      }
      h_ell[at] <- ell
      h_gap[at] <- gap
      h_change[at] <- change
      h_delta[at] <- delta
    }
  }
  hist <- NULL
  if (trace) {
    used <- seq_len(as.double(iter) + 1)
    hist <- data.frame(iteration = used - 1L, loglik = h_ell[used],
                       kkt_residual = h_gap[used], loglik_change = h_change[used],
                       mass_change = h_delta[used])
  }
  result <- list(
    mass = p, loglik = ell, iterations = iter, converged = converged,
    kkt_residual = gap, loglik_change = change, mass_change = delta,
    status = if (converged) "kkt_satisfied" else "maxit_reached",
    gradient = grad,
    diagnostics = list(
      objective_scale = "normalized_weights", n_observations = nr, n_regions = nc,
      n_weights_underflowed = 0L, maxit = maxit, tolerance = tol,
      loglik_monotonicity_warning = nonmonotone,
      gradient_finite = all(is.finite(grad)),
      n_score_overflows = score_overflows, n_posterior_updates = posterior_updates
    ), history = hist
  )
  class(result) <- "survic_em"
  result
}

.turnbull_em_real_vector <- function(v) {
  is.numeric(v) && !is.complex(v) && !is.object(v) && is.null(dim(v))
}

# Validate the controls independently of the incidence matrix.
.turnbull_em_check_controls <- function(tol, maxit, trace) {
  if (!.turnbull_em_real_vector(tol) || length(tol) != 1L ||
      !is.finite(tol) || tol <= 0 || tol >= 1) {
    stop("`tol` must be one finite scalar strictly between zero and one.", call. = FALSE)
  }
  if (!.turnbull_em_real_vector(maxit) || length(maxit) != 1L || !is.finite(maxit) ||
      maxit < 1 || maxit != floor(maxit) || maxit > .Machine$integer.max) {
    stop("`maxit` must be a positive integer-valued scalar.", call. = FALSE)
  }
  if (!is.logical(trace) || is.object(trace) || length(trace) != 1L ||
      is.na(trace) || !is.null(dim(trace))) {
    stop("`trace` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(NULL)
}
