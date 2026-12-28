\name{SurvIC-package}
\alias{SurvIC-package}
\alias{SurvIC}
\docType{package}
\title{Survival Analysis for Interval-Censored Data}
\description{
Nonparametric estimation, group comparison, regression, and single imputation
for event times observed within inspection intervals.
}
\details{
\describe{
\item{Estimate and compare distributions}{Use \code{\link{turnbull}} for a
weighted marginal fit, \code{\link{turnbull_by}} for categorical groups, and
\code{\link{turnbull_cond}} for local fits at values of one numeric covariate.
Use \code{\link{surv_at}}, \code{\link[=quantile.survic_turnbull]{quantile()}},
and \code{\link{rmst}} to evaluate these fits, or
\code{\link[=plot.survic_turnbull]{plot()}} to display them.}
\item{Test for group differences}{\code{\link{survic_test}} provides Sun,
generalized Wilcoxon--Mann--Whitney, and regional Cramér--von Mises tests.
\code{\link{survic_pairwise}} fits each observed pair separately and adjusts
for multiplicity. Permutation calibration requires exchangeability of the
observations under the null, including their observation schedules.}
\item{Fit regression models}{\code{\link{survic_ph}} fits semiparametric
proportional hazards regression. \code{\link{survic_parametric}} fits
exponential, Weibull, log-normal, and log-logistic accelerated failure time
models. Both fits support \code{logLik()} and \code{nobs()}.
Use \code{AIC()} and \code{BIC()} to compare regular parametric fits
on the same response and observations. Their help pages describe
the conditions for comparison, prediction and inference.}
\item{Impute event times}{\code{\link{survic_impute}} preserves exact events
and right-censored records. It can impute within finite event windows using
a midpoint or a conditional event-time distribution. Treating imputed times
as exact in a subsequent analysis can understate uncertainty.}
}

\strong{Observation intervals.}
Finite unequal endpoints describe \eqn{(L,R]}. Equal finite endpoints
represent an exact event. One-sided censoring can be encoded with an
infinite endpoint or an appropriate missing endpoint when constructing
\code{survival::Surv(left, right, type = "interval2")}. The package imports
\pkg{survival} for its \code{Surv} interfaces. Regression fitters require fixed
covariates and accept left-, interval-, and right-censored responses.
Exact events and delayed entry are outside their fitting scope.

\strong{Teaching data.}
\code{\link{bcSynthetic}} contains a fictional breast cancer recurrence cohort.
\code{\link{bcSyntheticTruth}} stores the latent times separately for evaluating
methods after analysis. The \code{\link{turnbull_by}} help page shows how to
read the real Breast Cosmesis data from an installation of \pkg{MLEcens}.

\strong{Time origin.}
For Turnbull fits, the tests, and semiparametric PH, \code{time_origin = NULL}
leaves the lower bound unspecified. Parametric AFT uses elapsed time from
zero by default. A new imputation uses zero unless an origin is supplied.
When reusing a fit, imputation uses its origin. A Turnbull fit with a known
origin allows mass at that origin for a left-censored observation. A point
imputation for an event in a finite window must lie strictly after its
effective lower endpoint, including when that endpoint is the origin.
Exact event times are preserved. The RMST integration start defaults to the
fitted origin or zero. Plot limits govern the display window.

\strong{Representations and uncertainty.}
In Turnbull evaluation, \code{"linear"} assigns mass uniformly inside
eligible finite regions. This convention is called \code{"uniform"} in
Turnbull imputation. In semiparametric PH, \code{"linear"} interpolates the
cumulative baseline hazard between finite anchors. In Turnbull fitting and
testing, \code{representation} selects incidence storage. In imputation
it selects a distributional convention or identification limits.

Identification limits describe possible values conditional on the fitted
regions and masses, or on PH anchors and coefficients. Confidence intervals
address sampling uncertainty. Monte Carlo intervals in the tests describe
the precision of sampling the permutation tail. Numerical certification
addresses the exact permutation comparisons, conditional on the test and
its input. A missing value can indicate an unavailable fit, an undefined
convention, partial identification without a reported point, or an
unresolved numerical calculation. Check the associated status and diagnostics.
}
\author{
\packageAuthor{SurvIC}

Maintainer: \packageMaintainer{SurvIC}
}
\seealso{
\code{\link{turnbull}}, \code{\link{survic_test}}, \code{\link{survic_ph}},
\code{\link{survic_parametric}}, \code{\link{survic_impute}}

Use \code{citation("SurvIC")} for the software reference.
}
\examples{
fit <- turnbull(c(1, NA, 2, 5), c(1, 1, 4, Inf), time_origin = 0)
print(summary(fit))
print(surv_at(fit, c(1, 3, 5), type = "bounds"))
}
\keyword{package}
