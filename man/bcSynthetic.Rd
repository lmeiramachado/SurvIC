\name{bcSynthetic}
\alias{bcSynthetic}
\docType{data}
\title{Synthetic breast cancer recurrence cohort}
\description{
An entirely synthetic cohort of 1,000 people in a fictional study of time to
breast cancer recurrence. It supports teaching and software demonstrations of
estimation, comparison, regression, and imputation with interval-censored data.
The cohort contains no real participant records, does not reproduce the German
Breast Cancer Study Group (GBSG) cohort, and is unsuitable for clinical
inference.

Schumacher et al. (1994) and Sauerbrei et al. (1999) describe clinical
studies from the German Breast Cancer Study Group and provide background
for the teaching context.
}
\usage{data(bcSynthetic)}
\format{
A data frame with 1,000 rows and 12 variables:
\describe{
  \item{\code{id}}{Unique character identifier, \code{S0001} to \code{S1000}.}
  \item{\code{left}}{Last negative inspection time in days, or \code{-Inf}
    for left censoring.}
  \item{\code{right}}{First positive inspection time in days, or \code{Inf}
    for right censoring.}
  \item{\code{type}}{Factor with levels \code{left}, \code{interval}, and
    \code{right}.}
  \item{\code{age}}{Age at baseline, in years.}
  \item{\code{menopause}}{Factor with levels \code{pre} and \code{post}.}
  \item{\code{hormone}}{Fictional hormone therapy allocation, a factor with
    levels \code{no} and \code{yes}.}
  \item{\code{size}}{Primary tumour size in millimetres.}
  \item{\code{grade}}{Simulated histological grade, a factor with levels
    \code{1}, \code{2}, and \code{3}.}
  \item{\code{nodes}}{Count of positive lymph nodes, including zero.}
  \item{\code{prog_recp}}{Simulated progesterone receptor concentration
    in illustrative fmol/mg units. Zero denotes no measured expression.}
  \item{\code{estrg_recp}}{Simulated oestrogen receptor concentration on the
    same illustrative scale. Zero denotes no measured expression.}
}
}
\details{
Times are days since a hypothetical baseline, with known origin zero. An
interval with two finite bounds denotes \eqn{(L,R]}. For a left-censored
observation the event occurred by the first attended inspection. For a
right-censored observation the event had not occurred by the last attended
inspection. The cohort has 11 left-censored, 356 interval-censored with two
finite bounds, and 633 right-censored observations. It has no exact events or
competing events. Set \code{time_origin = 0} in the analysis.

The generator draws age from a truncated normal distribution and menopausal
status from a Bernoulli distribution whose probability follows a logistic
function of age. Grade comes from thresholding a latent normal variable.
Tumour size is log-normal conditional on grade. The positive-node count is
negative binomial conditional on size and grade. The two receptor
concentrations have logistic probabilities of positive expression and
log-normal positive values. They share a latent biomarker component.
Hormone therapy is allocated independently with probability one half.

Conditional on the covariates, recurrence follows a Weibull proportional
hazards model with shape 1.25, baseline scale approximately 2,967 days, and
survival \eqn{S(t|z)=\exp[-(t/a)^k \exp\{\eta(z)\}]}.
The linear predictor in the generated features includes hormone therapy,
nodes, size, grade, progesterone receptors, a quadratic effect for ages
below 50 years, and a size-by-high-grade interaction. Published GBSG studies
provide clinical motivation for the choice of characteristics and prognostic
relationships. All numerical parameters, including effect sizes, visit
probabilities, and follow-up lengths, are teaching choices. The generator
was not fitted to patient records or calibrated to published effect sizes.

Follow-up and inspections are generated independently of the covariates and
latent recurrence times. The final inspection is sampled uniformly from
the 150-day grid between days 1,200 and 2,100. An initial inspection at
day zero occurs with probability 0.62, and each scheduled intermediate
inspection on the same grid is attended with probability 0.78. Recurrence
at an inspection counts as a positive finding at that inspection.
}
\source{
Original simulation with seed \code{20261210}. The standalone R generator
is in \file{data-raw/generate-bcSynthetic.R} in the SurvIC development
repository.
}
\references{
Schumacher, M., Bastert, G., Bojar, H., Hübner, K., Olschewski, M.,
Sauerbrei, W., Schmoor, C., Beyerle, C., Neumann, R. L., and Rauschecker,
H. F. (1994). Randomized 2 x 2 trial evaluating hormonal treatment and
the duration of chemotherapy in node-positive breast cancer patients.
German Breast Cancer Study Group. \emph{Journal of Clinical Oncology},
12(10), 2086--2093. \doi{10.1200/JCO.1994.12.10.2086}.

Sauerbrei, W., Royston, P., Bojar, H., Schmoor, C., and Schumacher, M.,
for the German Breast Cancer Study Group (1999). Modelling the effects of
standard prognostic factors in node-positive breast cancer.
\emph{British Journal of Cancer}, 79(11--12), 1752--1760.
\doi{10.1038/sj.bjc.6690279}.
}
\seealso{
\code{\link{bcSyntheticTruth}}, \code{\link{turnbull}},
\code{\link{turnbull_by}}, \code{\link{survic_impute}}
}
\examples{
data("bcSynthetic", package = "SurvIC")
fit <- with(bcSynthetic, turnbull(left, right, ids = id, time_origin = 0))
print(surv_at(fit, times = c(365, 1095, 1825), type = "bounds"))
}
\keyword{datasets}
