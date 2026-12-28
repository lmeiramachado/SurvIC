# Decompose a contiguous range into disjoint dyadic tree nodes.
.ph_range_nodes <- function(lower, upper, leaves) {
  left <- leaves + lower
  right <- leaves + upper - 1L
  nodes <- integer()
  while (left <= right) {
    if (left %% 2L == 1L) {
      nodes <- c(nodes, left)
      left <- left + 1L
    }
    if (right %% 2L == 0L) {
      nodes <- c(nodes, right)
      right <- right - 1L
    }
    left <- left %/% 2L
    right <- right %/% 2L
  }
  nodes
}

.ph_gradient_plan <- function(p) {
  leaves <- as.integer(2^ceiling(log2(max(1L, p$finite_count))))
  windows <- p$windows
  window_nodes <- lapply(seq_len(nrow(windows)), function(j) {
    .ph_range_nodes(windows$lower[j], windows$upper[j], leaves)
  })
  nodes <- unlist(window_nodes, use.names = FALSE)
  levels <- lapply(seq_len(as.integer(log2(leaves))) - 1L, function(level) {
    seq.int(2^level, 2^(level + 1L) - 1)
  })
  eligible <- which(p$lower > 0L)
  rows <- p$interval_rows
  list(leaves = leaves, nodes = nodes, unique_nodes = unique(nodes),
       window_owner = rep.int(seq_along(window_nodes), lengths(window_nodes)),
       window_index = p$window_index[rows], unique_windows = unique(p$window_index[rows]),
       prefix_rows = eligible, prefix_index = p$lower[eligible],
       unique_prefix = unique(p$lower[eligible]), levels = levels)
}

.ph_log_sum <- function(x) {
  total <- sum(x)
  if (is.finite(total)) return(log(total))
  largest <- max(x)
  log(largest) + log(sum(x / largest))
}

.ph_base_score <- function(plan, m, inside, before) {
  if (!m) return(numeric())
  prefix <- numeric(m)
  if (length(before)) {
    prefix[plan$unique_prefix] <- rowsum(before, plan$prefix_index, reorder = FALSE)[, 1L]
    prefix <- rev(cumsum(rev(prefix)))
  }
  if (!length(inside)) return(-prefix)
  by_window <- numeric(max(plan$window_owner))
  by_window[plan$unique_windows] <-
    rowsum(inside, plan$window_index, reorder = FALSE)[, 1L]
  tree <- numeric(2L * plan$leaves - 1L)
  tree[plan$unique_nodes] <-
    rowsum(by_window[plan$window_owner], plan$nodes, reorder = FALSE)[, 1L]
  for (parents in plan$levels) {
    left <- 2L * parents
    right <- left + 1L
    tree[left] <- tree[left] + tree[parents]
    tree[right] <- tree[right] + tree[parents]
  }
  tree[plan$leaves + seq_len(m) - 1L] - prefix
}

.ph_likelihood <- function(problem, increments, beta, gradient = TRUE) {
  m <- problem$finite_count
  z <- problem$z
  if (!is.numeric(increments) || is.complex(increments) ||
      !is.null(dim(increments)) || length(increments) != m ||
      any(!is.finite(increments) | increments < 0)) {
    stop("Supply one finite nonnegative increment per free baseline knot.", call. = FALSE)
  }
  if (!is.numeric(beta) || is.complex(beta) || !is.null(dim(beta)) ||
      length(beta) != ncol(z) || any(!is.finite(beta))) {
    stop("Supply one finite coefficient per design column.", call. = FALSE)
  }
  eta <- drop(z %*% beta)
  failed <- function(status, log_probability = rep(NA_real_, nrow(z))) {
    list(loglik = -Inf, log_probability = log_probability, status = status)
  }
  if (any(!is.finite(eta))) return(failed("nonfinite_linear_predictor"))

  prefix <- cumsum(increments)
  log_prefix <- log(prefix)
  for (j in which(is.infinite(prefix))) {
    log_prefix[j] <- .ph_log_sum(increments[seq_len(j)])
  }
  risk <- exp(eta)
  normal_risk <- is.finite(risk) & risk >= .Machine$double.xmin
  lower_index <- problem$lower + 1L
  a <- exp(eta + c(-Inf, log_prefix)[lower_index])
  cumulative_before <- c(0, prefix)[lower_index]
  direct <- normal_risk & is.finite(cumulative_before)
  a[direct] <- risk[direct] * cumulative_before[direct]
  log_q <- -a
  rows <- problem$interval_rows
  log_phi <- numeric(length(rows))
  log_width <- numeric(length(rows))
  if (length(rows)) {
    window <- problem$windows
    # Most narrow inspection windows contain one increment. Sum the remaining
    # windows directly to retain small increments after a large prefix.
    sums <- increments[window$upper]
    window_indices <- function(j) seq.int(window$lower[j] + 1L, window$upper[j])
    for (j in which(window$upper - window$lower > 1L)) {
      sums[j] <- sum(increments[window_indices(j)])
    }
    log_sums <- log(sums)
    for (j in which(is.infinite(sums))) {
      log_sums[j] <- .ph_log_sum(increments[window_indices(j)])
    }
    log_width <- log_sums[problem$window_index[rows]]
    log_b <- eta[rows] + log_width
    b <- exp(log_b)
    widths <- sums[problem$window_index[rows]]
    direct <- normal_risk[rows] & is.finite(widths)
    b[direct] <- risk[rows[direct]] * widths[direct]
    small <- b <= .Machine$double.eps
    mid <- b > .Machine$double.eps & b <= log(2)
    large <- b > log(2)
    log_event <- log_b
    log_event[mid] <- log(-expm1(-b[mid]))
    log_event[large] <- log1p(-exp(-b[large]))
    medium_phi <- !small & b <= 50
    log_phi[medium_phi] <- log(b[medium_phi] / expm1(b[medium_phi]))
    large_phi <- b > 50 & is.finite(b)
    log_phi[large_phi] <- log_b[large_phi] - b[large_phi] - log_event[large_phi]
    log_phi[is.infinite(b)] <- -Inf
    log_q[rows] <- log_q[rows] + log_event
    if (any(log_width == -Inf)) return(failed("zero_interval_probability", log_q))
  }
  loglik <- sum(log_q)
  if (!is.finite(loglik)) return(failed("loglik_outside_numeric_range", log_q))
  out <- list(loglik = loglik, log_probability = log_q, status = "ok")
  if (!gradient) return(out)

  plan <- problem$gradient_plan
  before <- numeric(nrow(z))
  before[plan$prefix_rows] <- risk[plan$prefix_rows]
  inside <- numeric(nrow(z))
  inside[rows] <- exp(log_phi - log_width)
  eta_score <- -a
  eta_score[rows] <- eta_score[rows] + exp(log_phi)
  base_score <- .ph_base_score(plan, m, inside[rows], before[plan$prefix_rows])
  beta_score <- drop(crossprod(z, eta_score))
  if (any(!is.finite(c(base_score, beta_score)))) out$status <- "nonfinite_gradient"
  out$gradient_base <- base_score
  out$gradient_beta <- beta_score
  out$score_parts <- list(before = before, inside = inside, eta = eta_score)
  out
}
