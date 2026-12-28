# Fixed-calendar survival simulation for the first stage of the module.
survic_simulate <- function(n, event_dist = "exponential", event_par = NULL,
                            visit_times, seed = NULL) {
  numeric_vector <- function(x) {
    is.numeric(x) && !is.complex(x) && !is.object(x) && is.null(dim(x)) &&
      all(is.finite(x))
  }
  integer_limit <- .Machine$integer.max
  if (!numeric_vector(n) || !length(n) || any(n < 1 | n != floor(n)) ||
      sum(n) > integer_limit) {
    stop("`n` must contain positive integer group sizes with a representable total.",
         call. = FALSE)
  }
  groups <- names(n)
  if (is.null(groups) && length(n) == 1L) groups <- "group1"
  if (is.null(groups) || anyNA(groups) || any(!nzchar(groups)) || anyDuplicated(groups)) {
    stop("`n` must have unique, nonempty group names when named or when it has multiple sizes.",
         call. = FALSE)
  }
  n <- stats::setNames(as.integer(n), groups)

  if (missing(visit_times) || !numeric_vector(visit_times) || !length(visit_times) ||
      any(visit_times < 0) || is.unsorted(visit_times, strictly = TRUE)) {
    stop("`visit_times` must be a nonempty, finite, nonnegative and strictly increasing numeric vector.",
         call. = FALSE)
  }
  visit_times <- as.numeric(visit_times)
  if (!is.null(seed) && (!numeric_vector(seed) || length(seed) != 1L ||
      abs(seed) > integer_limit || seed != floor(seed))) {
    stop("`seed` must be NULL or one representable integer.", call. = FALSE)
  }
  if (!is.null(seed)) seed <- as.integer(seed)

  families <- c("exponential", "weibull")
  if (!is.character(event_dist) || is.object(event_dist) || !is.null(dim(event_dist)) ||
      !length(event_dist) || any(!event_dist %in% families)) {
    stop("`event_dist` must specify exponential or weibull.", call. = FALSE)
  }
  if (length(event_dist) == 1L && is.null(names(event_dist))) {
    event_dist <- stats::setNames(rep(event_dist, length(groups)), groups)
  } else {
    if (length(event_dist) != length(groups) || !setequal(names(event_dist), groups)) {
      stop("`event_dist` must give one common family or name each group exactly once.",
           call. = FALSE)
    }
    event_dist <- event_dist[groups]
  }

  if (is.null(event_par)) event_par <- list(rate = 1)
  if (!is.list(event_par) || is.object(event_par) || !is.null(dim(event_par))) {
    stop("`event_par` must be a common parameter list or a named list of group parameter lists.",
         call. = FALSE)
  }
  if (length(event_par) && all(vapply(event_par, is.list, logical(1)))) {
    if (length(event_par) != length(groups) || !setequal(names(event_par), groups)) {
      stop("Group-specific `event_par` must name each group exactly once.", call. = FALSE)
    }
    event_par <- event_par[groups]
  } else {
    event_par <- stats::setNames(rep(list(event_par), length(groups)), groups)
  }
  for (g in groups) {
    par <- event_par[[g]]
    required <- if (event_dist[[g]] == "exponential") "rate" else c("shape", "scale")
    if (is.object(par) || !is.null(dim(par)) || length(par) != length(required) ||
        !setequal(names(par), required) ||
        !all(vapply(par, function(x) numeric_vector(x) && length(x) == 1L && x > 0,
                    logical(1)))) {
      stop("Parameters for group ", encodeString(g, quote = '"'), " must be finite positive ",
           "scalars named ", paste(required, collapse = " and "), ".", call. = FALSE)
    }
    event_par[[g]] <- lapply(par[required], as.numeric)
  }

  rng_kind <- RNGkind()
  if (!is.null(seed)) {
    # These generators can maintain state outside .Random.seed.
    if (any(rng_kind %in% c("Box-Muller", "user-supplied"))) {
      stop("Local `seed` cannot preserve this RNG's full state. Use `seed = NULL`.",
           call. = FALSE)
    }
    saved_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      if (had_seed) {
        assign(".Random.seed", saved_seed, envir = .GlobalEnv)
      } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    }, add = TRUE)
    set.seed(seed)
  }

  # Draw in group order and keep the observation calculation deterministic.
  events <- lapply(groups, function(g) {
    par <- event_par[[g]]
    if (event_dist[[g]] == "exponential") {
      stats::rexp(n[[g]], rate = par$rate)
    } else {
      stats::rweibull(n[[g]], shape = par$shape, scale = par$scale)
    }
  })
  time <- unlist(events, use.names = FALSE)
  if (any(!is.finite(time) | time <= 0)) {
    bad <- which(!is.finite(time) | time <= 0)
    stop("Simulated event times must be finite and strictly positive. IDs: ",
         paste(bad[seq_len(min(length(bad), 10L))], collapse = ", "),
         if (length(bad) > 10L) ", ...", ".", call. = FALSE)
  }
  id <- seq_along(time)
  group <- factor(rep(groups, times = n), levels = groups)
  intervals <- .survic_sim_observe(time, visit_times)
  structure(list(
    observed = data.frame(id = id, intervals, group = group),
    truth = list(events = data.frame(id = id, group = group, time = time),
                 event_dist = event_dist, event_par = event_par),
    visits = visit_times,
    scenario = list(group_sizes = n, event_dist = event_dist, event_par = event_par,
                    time_origin = 0, observation_end = visit_times[length(visit_times)],
                    rng = list(seed = seed, kind = rng_kind,
                               r_version = as.character(getRversion())))
  ), class = "survic_simulation")
}

# With positive times and a validated calendar, the bin records the number of
# negative visits before the first positive visit (or the end of follow-up).
.survic_sim_observe <- function(time, visit_times) {
  bin <- findInterval(time, visit_times, left.open = TRUE)
  index <- bin + 1
  data.frame(
    left = c(-Inf, visit_times)[index],
    right = c(visit_times, Inf)[index],
    type = ifelse(bin == 0L, "left",
                 ifelse(bin == length(visit_times), "right", "interval")),
    stringsAsFactors = FALSE
  )
}
