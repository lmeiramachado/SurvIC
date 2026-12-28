# Generate a fictional breast-cancer recurrence cohort using base R and stats.
# Rscript generate-bcSynthetic.R OUTPUT_DIRECTORY
observe_recurrence <- function(time, visits) {
  n_negative <- findInterval(time, visits, left.open = TRUE)
  c(left = if (n_negative == 0L) -Inf else visits[n_negative],
    right = if (n_negative == length(visits)) Inf else visits[n_negative + 1L])
}

generate_bcSynthetic <- function(n = 1000L, seed = 20261210L) {
  stopifnot(is.numeric(n), length(n) == 1L, is.finite(n), n >= 1,
            n <= .Machine$integer.max, n == floor(n),
            is.numeric(seed), length(seed) == 1L, is.finite(seed),
            seed >= 0, seed <= .Machine$integer.max, seed == floor(seed))
  old_kind <- RNGkind()
  if ("Box-Muller" %in% old_kind || "user-supplied" %in% old_kind) {
    stop("Use a restorable R RNG before calling the generator.")
  }
  had_seed <- exists(".Random.seed", .GlobalEnv, inherits = FALSE)
  if (had_seed) old_seed <- get(".Random.seed", .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (had_seed) {
      assign(".Random.seed", old_seed, .GlobalEnv)
    } else if (exists(".Random.seed", .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion",
           sample.kind = "Rejection")

  # Draw all covariates from new random values.
  age <- round(qnorm(runif(n, pnorm(30, 55, 11), pnorm(82, 55, 11)), 55, 11), 1)
  post <- rbinom(n, 1, plogis((age - 51) / 4))
  latent_grade <- rnorm(n, -0.15 * post)
  # Ordinal thresholds on one latent variable.
  grade <- 1L + (latent_grade > -0.95) + (latent_grade > 0.62)
  size <- round(exp(rnorm(n, log(25) + 0.20 * (grade - 2), 0.37)), 1)
  nodes <- rnbinom(n, size = 1.8, mu = 2.4 * (size / 25)^0.65 * exp(0.30 * (grade - 2)))

  # Hurdle distributions. Positive levels share a latent biomarker component.
  marker <- rnorm(n)
  er <- rbinom(n, 1, plogis(1.0 + 0.35 * post - 0.65 * (grade - 2) + 0.65 * marker))
  pr <- rbinom(n, 1, plogis(0.25 + 0.95 * er - 0.45 * (grade - 2) + 0.45 * marker))
  estrg_recp <- er * round(exp(rnorm(n, log(65) + 0.50 * marker + 0.18 * post, 0.68)), 1)
  prog_recp <- pr * round(exp(rnorm(n, log(55) + 0.48 * marker, 0.77)), 1)
  # Fictional assignment, independent of prognosis at baseline.
  hormone <- rbinom(n, 1, 0.5)

  young <- pmax(0, 50 - age) / 10
  eta <- log(0.80) * hormone +
    log(1.36) * (log2(1 + nodes) - log2(3)) +
    log(1.18) * log2(size / 25) +
    log(1.30) * (grade - 2) +
    log(0.90) * (log2(1 + prog_recp) - log2(26)) / 3 +
    0.045 * young^2 + 0.075 * (grade == 3L) * log2(size / 25)
  shape <- 1.25
  scale <- 1825 / (-log(0.58))^(1 / shape)
  time <- scale * (rexp(n) / exp(eta))^(1 / shape)

  # Schedule and attendance draws are independent of covariates and event draws.
  visits <- seq(150, 2100, by = 150)
  follow_up <- sample(seq(1200, 2100, by = 150), n, replace = TRUE)
  baseline <- rbinom(n, 1, 0.62) == 1L
  attends <- matrix(runif(n * length(visits)) < 0.78, nrow = n)
  schedule <- lapply(seq_len(n), function(i) {
    c(if (baseline[i]) 0, visits[visits < follow_up[i] & attends[i, ]], follow_up[i])
  })
  limits <- t(vapply(seq_len(n), function(i) observe_recurrence(time[i], schedule[[i]]),
                     c(left = 0, right = 0)))
  id <- sprintf("S%04d", seq_len(n))
  left <- limits[, "left"]
  right <- limits[, "right"]
  type <- ifelse(is.infinite(right), "right", ifelse(is.infinite(left), "left", "interval"))
  list(
    observed = data.frame(id, left, right, type = factor(type, c("left", "interval", "right")),
                          age, menopause = factor(post, 0:1, c("pre", "post")),
                          hormone = factor(hormone, 0:1, c("no", "yes")), size,
                          grade = factor(grade, 1:3), nodes, prog_recp, estrg_recp),
    truth = data.frame(id, time, hazard_ratio = exp(eta)),
    process = list(id = id, follow_up = follow_up, visits = schedule),
    parameters = list(seed = as.integer(seed), shape = shape, scale = scale,
                      time_origin = 0, unit = "day", rng = RNGkind())
  )
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) != 1L) stop("Usage: Rscript generate-bcSynthetic.R OUTPUT_DIRECTORY")
  dir.create(args[1L], recursive = TRUE, showWarnings = FALSE)
  cohort <- generate_bcSynthetic()
  bcSynthetic <- cohort$observed
  bcSyntheticTruth <- cohort$truth
  save(bcSynthetic, file = file.path(args[1L], "bcSynthetic.rda"),
       version = 2L, compress = "gzip")
  save(bcSyntheticTruth, file = file.path(args[1L], "bcSyntheticTruth.rda"),
       version = 2L, compress = "gzip")
}
