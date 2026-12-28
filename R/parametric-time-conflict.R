# A bounded active-set NNLS search for a candidate support. Every least
# squares solve, including those after dropping columns, uses the budget.
.parametric_nnls_support <- function(a, b) {
  weights <- numeric(ncol(a))
  active <- integer()
  budget <- 3 * min(dim(a))
  threshold <- 16 * .Machine$double.eps * max(1, sum(abs(b))) * max(1, abs(a))
  while (budget > 0 && length(active) < nrow(a) && length(active) < ncol(a)) {
    gradient <- drop(crossprod(a, b - drop(a %*% weights)))
    gradient[active] <- -Inf
    next_column <- which.max(gradient)
    if (gradient[next_column] <= threshold) break
    active <- c(active, next_column)
    while (budget > 0) {
      budget <- budget - 1
      candidate <- tryCatch(qr.solve(a[, active, drop = FALSE], b),
                            error = function(e) NULL)
      if (is.null(candidate) || any(!is.finite(candidate))) return(which(weights > 0))
      nonpositive <- which(candidate <= 0)
      if (!length(nonpositive)) {
        weights[active] <- candidate
        break
      }

      # Stop at the first weight to hit zero, including any column already
      # at zero with a nonpositive proposal. Refit on the smaller face.
      previous <- weights[active]
      gap <- previous[nonpositive] - candidate[nonpositive]
      fraction <- previous[nonpositive] / ifelse(gap > 0, gap, 1)
      step <- min(fraction)
      weights[active] <- pmax(0, (1 - step) * previous + step * candidate)
      weights[active[nonpositive[fraction == step]]] <- 0
      active <- active[weights[active] > 0]
      if (!length(active)) break
    }
  }
  which(weights > 0)
}

.parametric_time_conflict_basis <- function(x, event, support) {
  if (!length(support) || length(support) > ncol(x)) return(FALSE)
  design <- x[support, , drop = FALSE]
  target <- x[event, ]
  keep <- colSums(sweep(design, 2L, target, "!=")) > 0
  # On omitted coordinates every support row equals the event exactly.
  # The intercept enforces sum(weights) = 1, so those equations follow.
  keep[1L] <- TRUE
  sum(keep) == length(support) &&
    .parametric_verified_basis(t(design[, keep, drop = FALSE]), target[keep])
}

.parametric_time_conflict_nnls <- function(x, L, R, profile, bilateral,
                                           fixed_bounded, conflict) {
  events <- which(is.finite(R))
  before <- which(L > 0)
  ordered <- events[order(R[events])]
  if (length(ordered) > 200L) {
    ordered <- ordered[unique(round(seq(1, length(ordered), length.out = 200L)))]
  }
  bounded <- bilateral
  for (i in ordered) {
    late <- before[L[before] > R[i]]
    if (!length(late)) next
    same <- late[profile[late] == profile[i]]
    if (length(same)) {
      support <- same[1L]
    } else {
      if (length(late) > 400L) {
        distance <- rowSums(sweep(x[late, , drop = FALSE], 2L, x[i, ], "-")^2)
        late <- late[order(distance)[seq_len(400L)]]
      }
      support <- late[.parametric_nnls_support(t(x[late, , drop = FALSE]), x[i, ])]
    }
    if (!.parametric_time_conflict_basis(x, i, support)) next
    conflict$found <- TRUE
    if (fixed_bounded) return(conflict)

    # A verified conflict bounds the shape and, through the positive
    # weights, every support projection. Full rank of the accumulated
    # support and bilateral projections is a separate certificate.
    if (all(bounded[support])) next
    bounded[support] <- TRUE
    if (.parametric_cert_rank(unique(x[bounded, , drop = FALSE]))) {
      conflict$full <- TRUE
      return(conflict)
    }
  }
  conflict
}
