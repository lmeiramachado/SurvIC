.ph_design <- function(z) {
  p <- ncol(z)
  if (!p) {
    return(list(design = z, center = numeric(), scale = numeric(),
                condition = 1, rotation = NULL))
  }
  magnitude <- apply(abs(z), 2L, max)
  if (any(magnitude == 0)) stop("Rank-deficient design matrix.", call. = FALSE)
  unit <- sweep(z, 2L, magnitude, "/")
  rank_tol <- 16 * max(dim(z)) * .Machine$double.eps
  singular <- svd(unit, nu = 0L, nv = 0L)$d
  if (length(singular) < p || min(singular) <= rank_tol * max(singular)) {
    stop("Design matrix is numerically rank deficient.", call. = FALSE)
  }
  augmented <- svd(cbind(1, unit), nu = 0L, nv = 0L)$d
  if (length(augmented) < p + 1L || min(augmented) <= rank_tol * max(augmented)) {
    stop("The design matrix contains a constant or cannot be distinguished from one.",
         call. = FALSE)
  }
  binary <- colSums(z != 0 & z != 1) == 0L
  center_unit <- colMeans(unit)
  center_unit[binary] <- 0
  centered <- sweep(unit, 2L, center_unit, "-")
  spread <- apply(centered, 2L, function(v) sqrt(mean(v^2)))
  spread[binary] <- 1
  scale <- magnitude * spread
  # In extreme units keep the first-stage scale if the second-stage
  # scale is outside the representable range (including subnormals).
  fallback <- !is.finite(scale) | scale < .Machine$double.xmin
  scale[fallback] <- magnitude[fallback]
  # Use the stored affine transformation itself for the internal design.
  # Recompute after outward-facing center/scale rounding in physical units.
  center <- magnitude * center_unit
  design <- sweep(sweep(unit, 2L, center / magnitude, "-"), 2L,
                  scale / magnitude, "/")
  s <- svd(design, nu = 0L, nv = 0L)$d
  condition <- max(s) / min(s)
  rotation <- NULL
  if (condition > 1e3) {
    decomposition <- qr(design, LAPACK = TRUE)
    rotation <- list(r = qr.R(decomposition), pivot = decomposition$pivot,
                     multiplier = sqrt(nrow(z)))
    design <- qr.Q(decomposition) * rotation$multiplier
    colnames(design) <- paste0("qr", seq_len(p))
  }
  list(design = design, center = center, scale = scale, condition = condition,
       rotation = rotation)
}

.ph_beta_internal <- function(beta, scaling) {
  betas <- beta * scaling$scale
  r <- scaling$rotation
  if (is.null(r)) return(betas)
  drop((r$r / r$multiplier) %*% betas[r$pivot])
}

.ph_beta_unrotated <- function(beta, scaling) {
  r <- scaling$rotation
  if (!is.null(r)) {
    unrotated <- beta
    unrotated[r$pivot] <- backsolve(r$r / r$multiplier, beta)
    beta <- unrotated
  }
  beta
}

.ph_shift <- function(beta, scaling) {
  # Scaling before the dot product also works for large physical means.
  sum((scaling$center / scaling$scale) * (beta * scaling$scale))
}

.ph_shift_hazard <- function(hazard, shift) {
  if (shift == 0) return(hazard)
  positive <- hazard > 0 & is.finite(hazard)
  factor <- exp(shift)
  hazard[positive] <- if (is.finite(factor) && factor >= .Machine$double.xmin) {
    hazard[positive] * factor
  } else exp(log(hazard[positive]) + shift)
  hazard
}
