.survic_cvm_ratio_box <- function(u, v, q) {
  if (u[2L] == 0) return(c(0, 0))
  if (v[2L] == 0) return(c(1, 1))
  add <- .sun_bound_add
  divide <- .sun_bound_div
  # u/(u+v) increases with u and decreases with v. Round the two
  # denominators in opposite directions before bounding the ratios.
  hi <- add(rep(u[1L], 2L), rep(v[2L], 2L))[2L]
  lo <- add(rep(u[2L], 2L), rep(v[1L], 2L))[1L]
  lower <- divide(rep(u[1L], 2L), rep(hi, 2L))[1L]
  upper <- if (lo > u[2L]) divide(rep(u[2L], 2L), rep(lo, 2L))[2L] else 1
  # Independently intersect with the bounds on the full observation
  # probability. Skip a division with a noninformative upper endpoint.
  if (q[2L] > 0) lower <- max(lower, divide(rep(u[1L], 2L), rep(q[2L], 2L))[1L])
  if (q[1L] > u[2L]) upper <- min(upper, divide(rep(u[2L], 2L), rep(q[1L], 2L))[2L])
  c(max(0, lower), min(1, upper))
}

# On this five-row symmetric support, uniqueness gives p=(x,1-2x,x).
# The singleton rows force an interior optimum. KKT gives r_110,1=5x-1
# and 5x^2-5x+1=0, while symmetry gives r_011,2=2-5x.
.survic_cvm_quadratic_identity <- function(A, pattern_counts, factor, observed) {
  wanted <- c("100", "010", "001", "110", "011")
  if (nrow(A) != 5L || ncol(A) != 3L || any(pattern_counts != 1L)) return(NULL)
  ids <- match(wanted, apply(A * 1L, 1L, paste0, collapse = ""))
  if (anyNA(ids)) return(NULL)
  constant <- rbind(c(1, 0, 0, -1, 0), c(1, 1, 0, 1, 2))
  slope <- rbind(c(0, 0, 0, 5, 0), c(0, 0, 0, 0, -5))
  reduced <- function(counts) {
    # There are five rows, giving coefficients far below the integer
    # budget. All matrix products here sum at most five integers.
    a <- constant %*% counts[ids, , drop = FALSE]
    b <- slope %*% counts[ids, , drop = FALSE]
    square <- cbind(as.numeric(a^2 %*% factor), as.numeric((2 * a * b) %*% factor),
                    as.numeric(b^2 %*% factor))
    poly <- c(0, square[1L, ]) + c(square[2L, ], 0) - 2 * c(0, square[2L, ])
    # Multiply the remainder by 5 to keep both coordinates integral.
    c(5 * poly[1L] - poly[3L] - poly[4L], 5 * poly[2L] + 5 * poly[3L] + 4 * poly[4L])
  }
  target <- reduced(observed)
  function(counts) all(reduced(counts) == target)
}

.survic_cvm_enclosure_classifier <- function(geometry, box, membership, sizes, algebraic) {
  integer <- .sun_integer
  add <- .sun_bound_add
  multiply <- .sun_bound_mul
  m <- ncol(geometry$A)
  A <- geometry$A
  A[, box$zero] <- FALSE
  patterns <- apply(A * 1L, 1L, paste0, collapse = "")
  keep <- !duplicated(patterns)
  index <- match(patterns, patterns[keep])
  row <- index[geometry$row]
  A <- A[keep, , drop = FALSE]
  k <- nrow(A)
  G <- length(sizes)
  multiple <- .sun_lcm(sizes)
  factor <- multiple / sizes
  # For one pair, sum_g L/n_g*c_gh*c_gk <= L*N. This covers the
  # symmetric multipliers, exact subtraction and any collected sum.
  integer(2 * as.double(k)^2 * multiple * length(row))
  pair <- which(upper.tri(matrix(FALSE, k, k), diag = TRUE), arr.ind = TRUE)
  h <- pair[, 1L]
  l <- pair[, 2L]
  multiplier <- ifelse(h == l, 1, 2)
  counts_for <- function(labels) {
    matrix(as.double(tabulate(row + k * (labels - 1L), k * G)), k, G)
  }
  polynomial <- function(counts) {
    products <- counts[h, , drop = FALSE] * counts[l, , drop = FALSE]
    rowSums(sweep(products, 2L, factor, "*")) * multiplier
  }
  observed <- counts_for(membership)
  target <- polynomial(observed)
  identity <- if (algebraic) .survic_cvm_quadratic_identity(
    A, rowSums(observed), factor, observed) else NULL

  q <- vapply(seq_len(k), function(i) {
    c(max(box$q[1L, index == i]), min(box$q[2L, index == i]))
  }, numeric(2L))
  if (any(q[1L, ] > q[2L, ])) .sun_exact_limit()
  terms <- lapply(seq_len(m - 1L), function(j) {
    weight <- box$subset(j)
    if (weight[2L] == 0) return(NULL)
    scores <- vapply(seq_len(k), function(i) {
      columns <- which(A[i, ])
      u <- box$subset(columns[columns <= j])
      v <- box$subset(columns[columns > j])
      .survic_cvm_ratio_box(u, v, q[, i])
    }, numeric(2L))
    if (any(scores[1L, ] > scores[2L, ])) .sun_exact_limit()
    id <- seq_len(k) + 1L
    id[scores[2L, ] == 0] <- 0L
    id[scores[1L, ] == 1] <- 1L
    selected <- which(id[h] != 0L & id[l] != 0L)
    if (!length(selected)) return(NULL)
    # Collect repeated products arising when one or both scores equal 1.
    left <- id[h[selected]]
    right <- id[l[selected]]
    key <- pmin(left, right) + (k + 2L) * pmax(left, right)
    group <- match(key, unique(key))
    representatives <- selected[!duplicated(group)]
    products <- vapply(representatives, function(i) {
      multiply(weight, multiply(scores[, h[i]], scores[, l[i]]))
    }, numeric(2L))
    list(selected = selected, group = group, products = products)
  })

  cache <- new.env(hash = TRUE, parent = emptyenv())
  cached <- 0L
  tables <- algebraic_tables <- 0L
  classify <- function(labels) {
    counts <- counts_for(labels)
    key <- paste(counts, collapse = ",")
    previous <- get0(key, envir = cache, inherits = FALSE)
    if (!is.null(previous)) return(previous)
    tables <<- tables + 1L
    diff <- polynomial(counts) - target
    value <- c(0, 0)
    for (term in terms) {
      if (is.null(term)) next
      coefficient <- as.numeric(rowsum(diff[term$selected], term$group, reorder = FALSE))
      for (i in which(coefficient != 0)) {
        value <- add(value, multiply(rep(coefficient[i], 2L), term$products[, i]))
      }
    }
    category <- if (value[1L] > 0) 1L else if (value[2L] < 0) 3L else if (all(value == 0)) 2L else 4L
    if (category == 4L && !is.null(identity) && identity(counts)) {
      algebraic_tables <<- algebraic_tables + 1L
      category <- 2L
    }
    if (cached < 2048L) {
      assign(key, category, envir = cache)
      cached <<- cached + 1L
    }
    category
  }
  list(classify = classify, diagnostics = function() c(tables = tables, algebraic_tables = algebraic_tables))
}

.survic_cvm_incidence_issue <- function(incidence) {
  A <- incidence$A
  binary <- if (inherits(A, "dgCMatrix")) {
    isTRUE(methods::validObject(A, test = TRUE)) && all(A@x %in% c(0, 1))
  } else {
    is.matrix(A) && (is.numeric(A) || is.logical(A)) && !is.complex(A) && all(A %in% c(0, 1))
  }
  if (!binary) return("unsupported_support_geometry")
  weights <- incidence$weights
  if (!.turnbull_em_real_vector(weights) || length(weights) != nrow(A) ||
      anyNA(weights) || any(weights != 1)) return("unsupported_weights")
  NULL
}

.survic_cvm_certify_enclosure <- function(incidence, support, em, membership, sizes, total,
                                             anchor = NULL, refine = TRUE,
                                             algebraic = TRUE, keep_signs = FALSE) {
  unavailable <- function(reason) list(status = "not_certified", reason = reason, p.value = NA_real_)
  if (!.sun_bound_machine()) return(unavailable("unsupported_binary64"))
  issue <- .survic_cvm_incidence_issue(incidence)
  if (!is.null(issue)) return(unavailable(issue))
  n <- nrow(incidence$A)
  m <- ncol(incidence$A)
  if (m < 1L || m > 16L) return(unavailable("bounds_dimension_budget"))
  ranges <- .survic_wilcoxon_ranges(incidence)
  if (length(ranges$invalid) || length(support$patterns) != m) {
    return(unavailable("unsupported_support_geometry"))
  }

  tryCatch({
    geometry <- .sun_bound_geometry(ranges, support$patterns)
    if (is.null(geometry)) return(unavailable("unsupported_support_geometry"))
    if (total * (n + as.double(nrow(geometry$A))^2 * (m + length(sizes))) > 1e7) {
      return(unavailable("bounds_comparison_budget"))
    }
    make_box <- .sun_bound_box
    propose_anchor <- .sun_bound_anchor
    if (!is.null(anchor)) {
      valid <- .turnbull_em_real_vector
      limit <- .sun_integer_limit
      if (!is.list(anchor) || !valid(anchor$num) || length(anchor$num) != m ||
          any(!is.finite(anchor$num) | anchor$num < 0 | anchor$num != trunc(anchor$num)) ||
          !valid(anchor$den) || length(anchor$den) != 1L || !is.finite(anchor$den) ||
          anchor$den <= 0 || anchor$den > limit || sum(anchor$num) != anchor$den) {
        return(unavailable("invalid_bounds_anchor"))
      }
      box <- make_box(geometry, anchor)
    } else {
      anchor <- propose_anchor(em$mass)
      box <- make_box(geometry, anchor)
      if (is.null(box)) {
        anchor <- list(num = rep(1, m), den = m)
        box <- make_box(geometry, anchor)
      }
    }
    if (is.null(box)) return(unavailable("no_feasible_bounds_anchor"))

    initial <- .survic_cvm_enclosure_classifier(geometry, box, membership, sizes, algebraic)
    enumerate <- function(classify) {
      signs <- if (keep_signs) integer(total) else NULL
      position <- 0L
      visit <- function(labels) {
        sign <- classify(labels)
        if (keep_signs) {
          position <<- position + 1L
          signs[position] <<- sign
        }
        sign
      }
      result <- .sun_bound_enumerate(membership, visit, pending_limit = 0L)
      list(counts = result$counts, signs = signs)
    }
    enumeration <- enumerate(initial$classify)
    counts <- enumeration$counts
    extra <- c(tables = 0L, algebraic_tables = 0L)
    radius_initial <- box$radius
    refined <- 0L
    refinement_reason <- NULL
    if (refine && counts[4L] > 0) {
      improved <- tryCatch({
        face <- which(!box$zero)
        p <- anchor$num / anchor$den
        if (any(p[face] == 0)) p[face] <- 1 / length(face)
        proposal <- .sun_bound_propose(geometry, face, p, 32L)
        better <- if (is.null(proposal)) NULL else make_box(geometry, propose_anchor(proposal))
        if (is.null(better) || better$radius >= box$radius) NULL else {
          classifier <- .survic_cvm_enclosure_classifier(geometry, better, membership, sizes, algebraic)
          # A second bounded pass avoids retaining a copy of every
          # unresolved label vector, while revisiting all occurrences of
          # the same contingency table and preserving the first proofs.
          updated <- enumerate(function(labels) {
            sign <- initial$classify(labels)
            if (sign == 4L) classifier$classify(labels) else sign
          })
          list(box = better, enumeration = updated, diagnostics = classifier$diagnostics())
        }
      }, survic_sun_exact_limit = function(e) {
        refinement_reason <<- "bounds_refinement_arithmetic_budget"
        NULL
      })
      if (!is.null(improved)) {
        box <- improved$box
        refined <- counts[4L]
        enumeration <- improved$enumeration
        counts <- enumeration$counts
        extra <- improved$diagnostics
      }
    }
    diagnostics <- initial$diagnostics() + extra

    stopifnot(sum(counts) == total)
    names(counts) <- c("greater", "equal", "less", "unresolved")
    lower <- counts[[1L]] + counts[[2L]]
    upper <- lower + counts[[4L]]
    exact <- counts[[4L]] == 0
    limits <- pmin(1, pmax(0, .sun_bound_out(c(lower, upper) / total, c(-1, 1))))
    list(status = if (exact) "certified" else "certified_bounds",
         method = "verified_enclosure",
         reason = if (!exact) "unresolved_comparisons" else NULL,
         p.value = if (exact) lower / total else NA_real_,
         p.lower = limits[1L], p.upper = limits[2L], tail_counts = c(lower, upper),
         counts = counts, n_total = total, signs = enumeration$signs,
         diagnostics = c(as.list(diagnostics), list(
           radius_initial = radius_initial, radius = box$radius, zeros = which(box$zero),
           mass = vapply(seq_len(m), box$subset, numeric(2L)), min_q_lower = min(box$q[1L, ]),
           n_refined = refined, refinement_reason = refinement_reason)))
  }, survic_sun_exact_limit = function(e) unavailable("bounds_arithmetic_budget"))
}
