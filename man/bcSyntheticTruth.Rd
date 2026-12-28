\name{bcSyntheticTruth}
\alias{bcSyntheticTruth}
\docType{data}
\title{Latent event times for the synthetic recurrence cohort}
\description{
The simulated recurrence times and generating hazard multipliers for the
1,000 fictional individuals in \code{\link{bcSynthetic}}. This companion data
set is exclusively for evaluating methods after estimation or imputation.
Its latent quantities must not be used as inputs to either procedure.
}
\usage{data(bcSyntheticTruth)}
\format{
A data frame with 1,000 rows and three variables:
\describe{
  \item{\code{id}}{Unique synthetic identifier shared with
    \code{\link{bcSynthetic}}.}
  \item{\code{time}}{Latent time to recurrence, in days from the known
    origin at zero. It can extend beyond the observed follow-up.}
  \item{\code{hazard_ratio}}{Dimensionless generating hazard multiplier
    \eqn{\exp\{\eta(z)\}} relative to the Weibull baseline.}
}
}
\details{
This data set is fully synthetic and has no clinical interpretation.
Match by \code{id} after an analysis. The covariate model, Weibull event
model, observation schedule, and distinction between published motivation
and teaching assumptions are described in \code{\link{bcSynthetic}}.
}
\source{
Original simulation with seed \code{20261210} using
\file{data-raw/generate-bcSynthetic.R} in the SurvIC development repository.
}
\seealso{\code{\link{bcSynthetic}}}
\examples{
data("bcSynthetic", package = "SurvIC")
result <- survic_impute(survival::Surv(left, right, type = "interval2") ~ 1,
                        data = bcSynthetic, method = "midpoint",
                        ids = bcSynthetic$id, time_origin = 0)

# Match latent times only after imputation, for assessment.
data("bcSyntheticTruth", package = "SurvIC")
rows <- result$outcomes[result$outcomes$imputed, ]
latent <- bcSyntheticTruth$time[match(rows$id, bcSyntheticTruth$id)]
print(mean(abs(rows$time - latent)))
}
\keyword{datasets}
