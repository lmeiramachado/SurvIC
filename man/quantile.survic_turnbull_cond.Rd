\name{quantile.survic_turnbull_cond}
\alias{quantile.survic_turnbull_cond}
\title{Quantiles for conditional Turnbull fits}
\description{
Evaluate quantiles separately for each local Turnbull fit using
\code{\link{quantile.survic_turnbull}}.
}
\usage{
\method{quantile}{survic_turnbull_cond}(x, probs = c(0.25, 0.5, 0.75),
  type = "step", ...)
}
\arguments{
\item{x}{A \code{survic_turnbull_cond} fit returned by \code{\link{turnbull_cond}}.}
\item{probs}{Finite numeric probabilities strictly between zero and one.
Order, names, repetitions and empty queries are preserved.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{...}{Unknown arguments are rejected without evaluation.}
}
\details{
The marginal representation, identification, attainability and numerical
rules apply separately to each target. A conventional value can exist when
identification is partial. Bounds condition on the supplied regions and masses.
Region positions refer to a single target's support.

Unavailable targets retain \code{no_local_weight} and
\code{value_status = "unavailable_fit"}, with NA estimates and no region
positions. Known marginal warnings are aggregated by target position.
Every available fit is evaluated once, including for empty probability vectors.
No fit is recomputed.
}
\value{
A \code{survic_functional} table with \code{at_index}, \code{at} and all
marginal columns in target and probability order. The \code{targets} attribute
holds the original target table. The \code{diagnostics} and
\code{marginal_metadata} attributes retain marginal diagnostics and the other
marginal evaluation attributes by target position, with NULL entries for
unavailable targets. The original probability names are in \code{prob_names}.
}
\seealso{
\code{\link{quantile.survic_turnbull}},
\code{\link{quantile.survic_turnbull_grouped}},
\code{\link{print.survic_functional}}
}
\examples{
fit <- SurvIC::turnbull_cond(c(0, 4), c(2, 6), x = c(0, 4),
                           at = c(4, 0, 4), bandwidth = 0.5)
quantile(fit)
quantile(fit, c(0.75, 0.25), type = "bounds")
}
