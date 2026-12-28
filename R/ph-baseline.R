.ph_baseline_grid <- function(data) {
  knots <- sort(unique(c(data$left[is.finite(data$left)],
                         data$right[is.finite(data$right)])))
  lower <- match(data$left, knots, nomatch = 0L)
  upper <- match(data$right, knots, nomatch = 0L)
  finite_count <- max(lower)
  # After the last lower endpoint, sending survival to zero increases
  # the probabilities of exactly those observation sets ending there.
  closed <- upper > finite_count
  interval_rows <- which(upper != 0L & !closed)
  windows <- unique(data.frame(lower = lower[interval_rows],
                               upper = upper[interval_rows]))
  window_index <- integer(nrow(data))
  window_index[interval_rows] <- match(
    paste(lower[interval_rows], upper[interval_rows]),
    paste(windows$lower, windows$upper)
  )
  list(knots = knots, lower = lower, upper = upper, finite_count = finite_count,
       closed = closed, windows = windows, interval_rows = interval_rows,
       window_index = window_index)
}

.ph_baseline <- function(problem, increments) {
  m <- length(increments)
  n <- length(problem$knots)
  closed <- n > m
  if (closed) increments <- c(increments, Inf, rep(0, n - m - 1L))
  data.frame(time = problem$knots, increment = increments,
             cumulative = cumsum(increments),
             absorbing = closed & seq_len(n) == m + 1L)
}
