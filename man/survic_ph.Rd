\name{survic_ph}
\alias{survic_ph}
\alias{print.survic_prediction}
\alias{print.survic_confint}
\alias{Math.survic_confint}
\alias{Ops.survic_confint}
\alias{t.survic_confint}
\alias{print.survic_ph}
\alias{coef.survic_ph}
\alias{summary.survic_ph}
\alias{print.summary_survic_ph}
\alias{predict.survic_ph}
\alias{confint.survic_ph}
\alias{vcov.survic_ph}
\alias{logLik.survic_ph}
\alias{nobs.survic_ph}
\alias{print.survic_ph_vcov}
\alias{plot.survic_ph}
\title{Semiparametric proportional hazards regression with interval censoring}
\description{
Fits a proportional hazards model by maximizing the observed
interval-censored likelihood with a nonparametric cumulative baseline
hazard. It supports left, interval and right censoring.

For the proportional hazards formulation with interval censoring, see
Finkelstein (1986).
}
\usage{
survic_ph(formula, data, time_origin = NULL, control = list(),
  na.action = stats::na.omit)

\method{print}{survic_ph}(x, digits = 5L, ..., details = FALSE)
\method{print}{survic_prediction}(x, ..., digits = 5L, row.names = FALSE,
  right = TRUE, details = FALSE)
\method{print}{survic_confint}(x, ..., digits = 5L, details = FALSE)
\method{coef}{survic_ph}(object, ...)
\method{summary}{survic_ph}(object, level = 0.95,
  interval = c("profile", "wald"), bootstrap = NULL, ...)
\method{print}{summary_survic_ph}(x, digits = 5L, ..., details = FALSE)
\method{predict}{survic_ph}(object, newdata, times = object$baseline$time,
  type = c("step", "linear", "bounds"), ...)
\method{confint}{survic_ph}(object, parm = seq_along(object$beta),
  level = 0.95, method = c("profile", "wald"), bootstrap = NULL,
  scale = c("coefficient", "hazard_ratio"), ...)
\method{vcov}{survic_ph}(object, B = 199L, seed = NULL, ...)
\method{logLik}{survic_ph}(object, ...)
\method{nobs}{survic_ph}(object, ...)
\method{print}{survic_ph_vcov}(x, digits = 5L, ...)
\method{plot}{survic_ph}(x, newdata, type = c("step", "linear", "bounds"),
  xlim = NULL, ylim = c(0, 1.05), xlab = "Time",
  ylab = "Survival probability", main = NULL, col = NULL,
  lwd = 1, ..., legend = TRUE)
}
\arguments{
  \item{details}{Logical; include the full prediction columns or additional
  model diagnostics and interval status information in the printout.}
  \item{row.names}{Logical; print the row labels of a prediction table.}
  \item{right}{Logical; right-align the printed columns of a prediction table.}
  \item{formula}{Two-sided formula with a \code{survival::Surv(..., type = "interval2")}
  response. Specify fixed columns of \code{data} explicitly on the right.
  The baseline absorbs the intercept. A formula with \code{~ 1} fits the
  baseline alone.}
  \item{data}{Data frame with one row per subject. Case weights are unsupported.}
  \item{time_origin}{Known finite lower bound of the event-time domain,
  or \code{NULL} for no specified lower bound. Original times are retained.}
  \item{control}{Named list with optional \code{tol} (numerical stopping
  tolerance, default \code{1e-6}) and \code{maxit} (iteration limit, default
  \code{500L}).}
  \item{x,object}{A \code{survic_ph} fit, or a prediction table or confidence
  interval matrix for the corresponding print method. For the summary print method, a
  summary of the fit. For the covariance print method, a matrix returned
  by \code{vcov()} for the fit.}
  \item{digits}{Maximum decimal places in printed values. Small nonzero values
    may use scientific notation. Stored numeric results retain their precision.}
  \item{level}{Confidence level for the coefficient or hazard-ratio intervals,
  strictly between zero and one. It does not govern the identification
  limits returned by survival prediction.}
  \item{interval,method}{Use inversion of the profile likelihood ratio
  test (\code{"profile"}) or a normal interval using the bootstrap
  standard error (\code{"wald"}).}
  \item{bootstrap}{An unmodified covariance result from \code{vcov()}
  for this fit. Supply it to reuse the bootstrap in summaries or Wald
  intervals. \code{NULL} leaves bootstrap standard errors unavailable.}
  \item{newdata}{Data frame with one row per requested covariate profile.
  Supply the fitted predictor columns without the response. Fit-time
  levels and contrasts are used. For a baseline-only fit, supply a
  data frame with row names and no predictor columns.}
  \item{times}{Finite numeric vector of time points, in original units.
  Defaults to the fitted baseline time points.}
  \item{type}{Survival representation \code{"step"}, \code{"linear"}
  or \code{"bounds"}.}
  \item{parm}{Coefficient names or indices.}
  \item{scale}{Return confidence limits on the log hazard ratio
  (\code{"coefficient"}) or hazard ratio (\code{"hazard_ratio"}) scale.}
  \item{B}{Number of individual bootstrap replicates, an integer of at least two.}
  \item{seed}{Optional integer seed. An explicit seed restores the
  prior RNG state. With \code{NULL} the session RNG is used.}
  \item{xlim,ylim}{Two finite increasing limits on the original scales.
  The default time window uses the finite baseline anchors and the
  known time origin if supplied.}
  \item{xlab,ylab,main}{Plot axis labels and optional title.}
  \item{col,lwd}{One colour and positive line width per profile, or
  common values. Defaults use the graphics palette.}
  \item{legend}{Logical controlling the legend. Profile labels are
  the row names of \code{newdata}.}
  \item{...}{For plots, named graphical options \code{axes},
  \code{frame.plot}, \code{cex.axis}, \code{cex.lab}, \code{cex.main},
  \code{font.axis}, \code{font.lab}, \code{font.main}, \code{las},
  \code{bty} and \code{sub}. Other methods have no additional arguments.}
\item{na.action}{Missing-data action, either \code{stats::na.omit}
(the default) or \code{stats::na.fail}. The function names \code{"na.omit"}
and \code{"na.fail"} are also accepted.}
}
\details{
Formula terms may use \code{factor()}, \code{as.factor()}, \code{log()},
\code{log2()}, \code{I()} and interactions. Use \code{scale()}, \code{poly()}
and \code{splines::ns()} as direct predictor terms, including in interactions.
Prediction uses the centring, scaling and basis parameters determined during
fitting. Evaluate other sample-dependent transformations before calling the
model and apply the same transformation to prediction data. Some transformations,
such as \code{poly()}, require complete inputs before the model frame can be
constructed. Supply all original predictor columns in \code{newdata}.
\subsection{Analysis sample}{
The default uses complete cases for the response and any covariates,
grouping columns or weights that this fit uses. Other columns are ignored
for missing-data selection. One unbounded endpoint in an interval response
can be written as \code{NA} or the corresponding infinity and retains its
censoring meaning. A row is omitted if the response is encoded as missing.
Invalid observed intervals and infinite or invalid covariates are errors.
The \code{analysis_sample} attribute, present after omission, records the
original sample size, retained positions and excluded positions and IDs.
The \code{na.action} attribute identifies omitted rows.
\code{nobs()} counts retained subjects. For prediction, missing values
in any required profile cause an error identifying the original profile
positions. Extra new-data columns do not affect missing-data checks.
Complete-case
analysis can be biased depending on the mechanism causing missingness.
}

Exact events, left truncation, time-dependent covariates,
and offsets are outside the fitting scope.
Prepare transformed fixed covariates as columns before fitting. New data
must use compatible predictor types and observed levels.

The fit estimates coefficients and the baseline. Bootstrap is computed
only by an explicit \code{vcov()} call. A supplied seed restores the previous
R random-number state on exit, including the absence of \code{.Random.seed}.
With \code{seed = NULL}, the bootstrap advances the current RNG stream. The default \code{summary()} and
\code{confint()} use profile likelihood for confidence intervals.
Summary p-values always use the one-coefficient profile likelihood ratio
test against zero, including when \code{interval = "wald"}. Thus an LR
p-value can be available while a bootstrap standard error is unavailable.
Profile likelihood uses an asymptotic chi-square approximation and
requires a regular, identifiable PH model with nonsingular information,
independent subjects and an ignorable inspection mechanism given the
covariates. Individual bootstrap resamples independent subjects, refits
both the coefficients and the baseline, and requires a regular target
for standard errors and normal intervals. For the Box--Muller generator or a
user-supplied RNG, use \code{seed = NULL}.

Separation, documented weak or absent identification, and failed
optimization prevent regular inference. Coefficients in a nonregular
fit describe the returned iterate. A failed search for an interval
limit leaves that limit unavailable. A bootstrap with persistent
losses leaves the regular covariance and Wald intervals unavailable.
Its conditional covariance (when computable), replicate statuses and
failure counts remain in the bootstrap diagnostics.

\code{logLik()} extracts the observed log-likelihood of the fitted
coefficients and cumulative baseline hazard without refitting. Each
subject contributes the log probability of their observed censoring
interval. \code{nobs()} counts the fitted subjects, including those
with left, interval, or right censoring in the analysis sample.

The cumulative baseline hazard is estimated nonparametrically with
nonnegative increments. Model complexity includes this baseline.
The number of coefficients and the number of positive increments
do not establish an effective dimension for information criteria.
The degrees of freedom are therefore unavailable. \code{stats::AIC()}
and \code{stats::BIC()} return \code{NA} for the PH fit, including
its row in a comparison with parametric fits.

In the printed summary, a positive LR tail that underflows is
displayed as \code{exp(log(p))} with a numerical exponent. The stored
p-value remains zero. Unavailable results retain \code{NA}.

At observed time anchors prediction uses \eqn{S(t) = P(T > t)}.
Step puts each increment at its right anchor. Linear interpolates the
cumulative baseline hazard between finite anchors and then computes
survival. A linear Turnbull representative instead spreads regional
probability mass uniformly on an eligible finite region. See
\code{\link{SurvIC-package}} for the conventions.
Bounds express the possible pointwise survival values conditional on
the fitted parameters and baseline anchors. In this mode, the
\code{survival} column is filled only at conditionally identified
points. The bounds describe identification rather than sampling
uncertainty. A tail with residual survival has unidentified
survival beyond the last anchor. Step and linear return \code{NA} there
and preserve the bounds. Linear also leaves intervals undefined when
the required time or hazard anchor is infinite. Stationary fits with
weak identification can return exploratory predictions with diagnostics.

Plots draw the two bounds separately, and sample the linear
representation within each time interval for display. Undefined
intervals are left blank. Dots at endpoints show evaluated values.
}
\value{
Confidence intervals inherit from \code{matrix}; their printer gives the
method, level, scale and limits. Diagnostic attributes remain available
through \code{attr()} or \code{print(..., details = TRUE)}. Matrix
subsets, arithmetic, mathematical transformations and transposition return
ordinary R results because the interval diagnostic describes the original
limits. Prediction tables use the regular data-frame operations; the
compact PH view applies to the complete set of prediction columns.
The PH summary only displays standard errors when bootstrap was requested
or when printed with \code{details = TRUE}; the full table is always stored.
For PH prediction the compact view shows the requested conventional survival
or the identification bounds, with a note when a value is unavailable.
Public PH and parametric predictions inherit from \code{data.frame} and have a dedicated print method.
\code{survic_ph()} returns a \code{survic_ph} object containing the
coefficient vector \code{beta}, baseline table \code{baseline}, observed
\code{loglik}, and fitted model coding. Inspect \code{converged},
\code{status}, \code{kkt_residual}, and \code{diagnostics$identification}
before interpreting coefficient estimates.
\code{coef()} returns coefficients on the log hazard ratio scale.
For a converged fit, \code{logLik()} returns the stored observed
log-likelihood as an object of class \code{logLik}, with
\code{df = NA}, \code{nobs}, and the fit \code{status} as attributes.
Nonconverged or otherwise unavailable fits return \code{NA} as the
value, with the original fit status. The \code{loglik} field can
retain the last objective value for diagnostics even then.
\code{nobs()} returns the number of fitted rows.
Print methods display stored results and invisibly return their input.

\code{summary()} returns a \code{summary_survic_ph} object with a
coefficient table, methods, profile likelihood ratio tests, confidence
limits, and fit and bootstrap diagnostics. Creating the summary can
perform profile optimizations. The table gives hazard ratio limits.
A baseline-only fit has no coefficient rows.

\code{predict()} returns a data frame with \code{profile_index},
\code{time_index}, \code{time}, \code{survival}, \code{lower},
\code{upper}, \code{identified}, \code{status},
\code{identification_status} and \code{value_status}. Profiles and
times retain input order and repetitions. \code{status} and
\code{identification_status} describe the fit, while \code{value_status}
describes availability of the prediction. For example, a partially
identified tail can have missing conventional survival and retain lower
and upper limits. \code{plot()} invisibly returns the prediction table
evaluated on its plotting grid.

\code{vcov()} returns the named coefficient covariance matrix with a
\code{"bootstrap"} attribute containing replicate counts, estimates,
statuses and available measures of Monte Carlo precision. The matrix
has class \code{survic_ph_vcov}, whose print method displays the
matrix and a compact summary of the bootstrap. Retain the matrix
and its attributes to reuse a bootstrap. \code{confint()} returns a
two-column matrix with confidence level, method, fit status and
one status per endpoint as attributes.
}
\references{
Finkelstein, D. M. (1986). A proportional hazards model for
interval-censored failure time data. \emph{Biometrics}, 42(4), 845--854.
\doi{10.2307/2530698}.
}
\seealso{
\code{\link{survic_parametric}}, \code{\link{survic_impute}},
\code{\link{bcSynthetic}}, \code{\link{SurvIC-package}}
}
\examples{
d <- data.frame(
  left = rep(c(-Inf, 1, -Inf, 1), c(8, 12, 14, 6)),
  right = rep(c(1, Inf, 1, Inf), c(8, 12, 14, 6)),
  group = rep(0:1, each = 20)
)
fit <- survic_ph(survival::Surv(left, right, type = "interval2") ~ group,
                 d, time_origin = 0)
print(fit)
print(summary(fit))
print(logLik(fit))
print(nobs(fit))
profiles <- data.frame(group = 0:1, row.names = c("Group 0", "Group 1"))
print(predict(fit, profiles, times = c(0.5, 1), type = "bounds"))
plot(fit, profiles, type = "bounds")

# A small bootstrap for illustrating reuse.
V <- vcov(fit, B = 6L, seed = 133L)
print(V)
print(confint(fit, method = "wald", bootstrap = V))

# A brief prognostic fit on the synthetic recurrence cohort.
data("bcSynthetic", package = "SurvIC")
recurrence <- survic_ph(
  survival::Surv(left, right, type = "interval2") ~ nodes + hormone,
  data = bcSynthetic, time_origin = 0
)
print(recurrence, digits = 3)
}
