\name{survic_parametric}
\alias{survic_parametric}
\alias{print.survic_parametric}
\alias{coef.survic_parametric}
\alias{summary.survic_parametric}
\alias{print.summary_survic_parametric}
\alias{predict.survic_parametric}
\alias{confint.survic_parametric}
\alias{vcov.survic_parametric}
\alias{logLik.survic_parametric}
\alias{nobs.survic_parametric}
\alias{plot.survic_parametric}
\title{Parametric regression for interval-censored survival}
\description{
Fit an exponential, Weibull, log-normal or log-logistic accelerated
failure time (AFT) model by maximum observed likelihood.

For an independent implementation of parametric interval-censored
regression, see \code{icenReg} (Anderson-Bergman, 2017).
}
\usage{
survic_parametric(
  formula, data,
  dist = c("weibull", "exponential", "lognormal", "loglogistic"),
  time_origin = NULL, control = list(), na.action = stats::na.omit
)

\method{print}{survic_parametric}(x, scale = c("aft", "ph"), digits = 5L, ...,
  details = FALSE)

\method{coef}{survic_parametric}(
  object, scale = c("aft", "ph"), include_scale = FALSE, ...
)

\method{summary}{survic_parametric}(
  object, scale = c("aft", "ph"), level = 0.95,
  interval = c("profile", "wald"), ...
)

\method{print}{summary_survic_parametric}(x, digits = 5L, ..., details = FALSE)

\method{vcov}{survic_parametric}(
  object, scale = c("aft", "ph"), include_scale = TRUE, ...
)

\method{logLik}{survic_parametric}(object, ...)

\method{nobs}{survic_parametric}(object, ...)

\method{confint}{survic_parametric}(
  object, parm, level = 0.95, method = c("profile", "wald"),
  scale = c("aft", "ph"), ...
)

\method{predict}{survic_parametric}(
  object, newdata = NULL, times = object$times,
  type = c("survival", "distribution", "density", "hazard", "quantile"),
  probs = c(0.25, 0.5, 0.75), ...
)

\method{plot}{survic_parametric}(
  x, newdata = NULL, type = c("survival", "distribution", "hazard"),
  xlim = NULL, ylim = NULL, xlab = "Time", ylab = NULL, main = NULL,
  col = NULL, lty = 1, lwd = 1, ..., legend = TRUE
)
}
\arguments{
  \item{details}{Logical; display additional numerical diagnostics.
  For summaries, also show likelihood ratio tests for the intercept and
  estimated scale, where available.}
  \item{formula}{Two-sided formula with a \code{Surv(left, right, type =
  "interval2")} response and fixed covariates. An intercept is required.
  \code{~ 1} fits a model without covariates. Offsets are unsupported.
  The names \code{log_sigma}, \code{log_shape} and
  \code{log_baseline_multiplier} are reserved in the model matrix.}
  \item{data}{Nonempty data frame supplying the aligned response and
  covariates, with one row per subject.}
  \item{dist}{Distribution of elapsed event time. The default is Weibull.}
  \item{time_origin}{Known finite origin. The model uses elapsed time
  \code{t - time_origin}. \code{NULL} uses zero. Finite inspection endpoints
  must be at or after the origin, and finite upper endpoints must be
  strictly after it.}
  \item{control}{Named list of optimizer controls. \code{tol} (default
  \code{1e-8}) is the scaled score tolerance and \code{maxit} (default
  \code{500L}) caps BFGS iterations per optimization attempt. There can
  be multiple starts and, when applicable, a recovery attempt or local
  Newton refinements after BFGS. This control does not cap total likelihood
  evaluations or replace the convergence checks. \code{fixed_sigma}
  optionally fixes the positive AFT scale. The exponential scale is one.}
  \item{object,x}{A fitted \code{survic_parametric} object, or its summary
  for the summary print method.}
  \item{scale}{Coefficient representation. Use \code{"aft"} for all
  families or \code{"ph"} for exponential and Weibull.}
  \item{include_scale}{Include the free scale parameter in the result.
  It is named \code{log_sigma} in AFT and \code{log_shape} in PH.
  \code{vcov()} includes it by default.}
  \item{digits}{Maximum decimal places in printed values. Small nonzero values
    may use scientific notation. Stored numeric results retain their precision.}
  \item{level}{Confidence level strictly between zero and one.}
  \item{interval,method}{Use inversion of the profile likelihood ratio
  (default) or Wald intervals based on observed information. Summary
  \eqn{p}-values use LR tests in either case.}
  \item{parm}{Parameter names or integer positions. The default includes the
  intercept and slopes. Specify \code{"log_sigma"} or \code{"log_shape"}
  explicitly for a free scale parameter.}
  \item{newdata}{Data frame with one covariate profile per row. Prediction
  defaults to the fitted profiles. Supply profiles for plots with covariates.
  Predictions reuse the fitted factor levels, contrasts and model
  transformations. Unseen levels and missing values are rejected.}
  \item{times}{Numeric vector of times on the original scale, defaulting to
  the sorted finite inspection endpoints. Infinite times can be used to
  query limits. Order and repetitions are retained.}
  \item{probs}{CDF probabilities in \eqn{[0,1]} for \code{type = "quantile"}.
  Order and repetitions are retained.}
  \item{type}{Predict survival, cumulative distribution, density, hazard
  or quantiles. Plots support survival, cumulative distribution and hazard.}
  \item{xlim,ylim}{Finite increasing plot limits. The default window starts
  at the effective origin and extends to the last finite inspection time.
  Probability axes have limits of 0 and 1.05 by default.}
  \item{xlab,ylab,main}{Plot labels and title.}
  \item{col,lty,lwd}{A colour, line type or line width for each profile, or
  a common value.}
  \item{legend}{Show a legend with profile row names when plotting several
  profiles.}
  \item{...}{For plots, optional \code{axes}, \code{frame.plot},
  \code{cex.axis}, \code{cex.lab}, \code{cex.main}, \code{font.axis},
  \code{font.lab}, \code{font.main}, \code{las}, \code{bty} and
  \code{sub}. Other methods take no additional arguments.}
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
\code{nobs()} counts retained subjects. Formula terms are evaluated
using \code{model.frame()}. A transformation that cannot evaluate missing
inputs, such as \code{poly()}, can fail before selection. Prepare such a
basis on an explicitly selected sample when needed. For prediction, missing
values in required profiles cause an error identifying the original profile
positions. Extra new-data columns do not affect missing-data checks.
Complete-case
analysis can be biased depending on the mechanism causing missingness.
}

Writing \eqn{T^*}{T*} for the time from the effective origin, the model is
\eqn{\log T^* = \alpha + \beta^\top x + \sigma\varepsilon}{log(T*) = alpha + beta^T x + sigma epsilon},
where \eqn{\alpha} is the intercept and \eqn{x} is the covariate vector.
The error law is minimum extreme-value (exponential and Weibull), standard
normal (log-normal) or standard logistic (log-logistic). A one-unit increase
in a covariate with coefficient \eqn{\beta_j} multiplies elapsed event-time
quantiles by \eqn{\exp(\beta_j)}, with other model terms fixed. For Weibull
and exponential fits, the PH coefficient is \eqn{-\beta_j/\sigma},
the hazard ratio is its exponential, the log baseline multiplier is
\eqn{-\alpha/\sigma} and the shape is \eqn{1/\sigma}. PH covariance includes
uncertainty in the estimated Weibull scale. PH likelihood intervals directly
profile the PH parameter of interest.

The likelihood uses the probability of each observed censoring interval
\eqn{(L,R]}. Left and right censoring use \code{NA} or the corresponding
infinite endpoint in the interval2 response. The model assumes a correctly
specified conditional distribution, independent participants and an
ignorable observation or censoring mechanism given the covariates. The
assumed distribution specifies predictions within intervals and beyond
the last inspection. Exact events, left truncation and time-dependent
covariates are unsupported.

Wald standard errors and intervals use the inverse observed information.
Profile intervals and LR tests use the asymptotic chi-squared approximation
with one degree of freedom and require regular, identifiable fits.
Convergence of the numerical optimizer alone is insufficient. A fit with
unverified existence, demonstrated separation or other nonregular status
withholds coefficients and regular inference and rejects prediction.
The status \code{existence_inconclusive} means the checks could not establish
that a finite maximum exists. The data may still admit a finite maximum.
Some free-scale fits with only current-status observations have unresolved
existence for restricted LR fits. Profile results may be unavailable even
when the unrestricted fit and its Wald covariance are available. A failed
profile search returns \code{NA} for the affected endpoint. The printed
summary reports unavailable inference. Detailed statuses remain accessible
in the returned objects.

The default LR tests compare each displayed parameter with zero when the
corresponding restricted fit is available. The AFT intercept null fixes
the baseline time scale multiplier to one at zero values of the design
covariates. It depends on time units and covariate coding. The corresponding
PH baseline multiplier null is equivalent for exponential and Weibull
models. A free AFT scale is tested on the log scale, so its null is
\eqn{\sigma=1}. For Weibull, the equivalent PH null fixes shape to one,
which gives constant baseline hazard. The exponential model fixes the
scale and has no separate scale test. For log-normal and log-logistic
models, the null fixes the dispersion of log elapsed time to one under
the standard error distribution. Neither model becomes exponential under
this restriction.

\code{logLik()} extracts the fitted observed log-likelihood without
refitting. Its degrees of freedom count the intercept, all fitted design
coefficients (including factor contrasts), and one parameter for a free
AFT scale. Exponential fits have scale one. Any scale fixed by
\code{control$fixed_sigma} contributes zero degrees of freedom.
The same count applies under the equivalent PH parameterization.

For regular fits, \code{stats::AIC()} computes \eqn{-2\ell + 2k} and
\code{stats::BIC()} computes \eqn{-2\ell + k\log(n)}, where \eqn{\ell}
is the observed log-likelihood, \eqn{k} the number of free parameters,
and \eqn{n} the number of fitted subjects. Lower values are preferred
within a comparable set. Use the same observations, response definition,
time units, time origin, and likelihood convention. Equal sample counts
alone do not establish comparability.

Case weights, including zero weights, are unsupported. Each supplied
observation contributes once. Genuine frequency counts for independent
subjects with identical records can be expanded explicitly before fitting.
The sample size then includes the replicated subjects, as in the
frequency-weighted likelihood. Survey, importance, and other analytic
weights do not generally represent independent subjects, and the same
likelihood and information criteria are not justified by expanding them.

In the printed summary, \code{exp(log(p))} with a numerical exponent
denotes a positive LR tail too small to represent in double precision.
The stored numeric p-value remains zero in that case. An unavailable
p-value remains \code{NA}. Compute a one-degree-of-freedom log tail with
\code{stats::pchisq(lr, df = 1, lower.tail = FALSE, log.p = TRUE)}.
}
\value{
Confidence limits inherit from \code{matrix} and use the concise print
method described in \code{\link{print.survic_confint}}. The default printed
summary displays likelihood ratio tests for covariates. Intercept and scale
estimates and intervals remain visible, and all test results remain stored.
Prediction tables inherit from \code{data.frame}. See \code{\link{print.survic_prediction}} for printing options.
\code{survic_parametric()} returns a \code{survic_parametric} object.
\code{family} records the distribution, \code{origin} the effective
origin, and \code{loglik} the observed log-likelihood. Inspect
\code{status} and \code{existence} for optimizer and existence
diagnostics. Use \code{coef()} to extract named coefficients and
\code{include_scale = TRUE} to include the free log scale or log shape
when applicable. Print methods display stored results and invisibly
return their input.
\code{nobs()} returns the number of retained rows.
\code{logLik()} returns a numeric object of
class \code{logLik}, with \code{df}, \code{nobs}, and the fit \code{status}
as attributes. It returns \code{NA} for an unavailable or nonregular
fit, so AIC and BIC also return \code{NA}. The stored \code{loglik} field
may retain the last objective value for numerical diagnostics.
\code{vcov()} returns the inverse observed information in the selected
parameterization. For \code{scale = "ph"}, the transformation uses the
full Jacobian, including uncertainty in the free Weibull scale.
The free log scale or log shape is included by default. When the covariance
is unavailable, the \code{status} attribute gives the reason. \code{confint()} returns a matrix on the
coefficient scale with one row per requested parameter and attributes for
the endpoint statuses, method, level and scale. \code{summary()} returns a
\code{summary_survic_parametric} object with the coefficient table,
inference methods and diagnostics. It retains \code{n} (sample size)
and \code{loglik} (stored objective value) and adds numeric fields
\code{aic} and \code{bic} (\code{NA} when unavailable).
The summary can run additional profile
optimizations. Check the inference and endpoint statuses when an interval
limit or p-value is missing. Its time ratios or hazard ratios and
corresponding limits apply to slopes. \code{predict()} returns a data
frame with \code{profile_index}, \code{time} or \code{probability}, and
the requested quantity. The table is ordered by profile and then by
time or probability, following the original query order.
\code{plot()} predicts on a grid and invisibly returns that table.
Plotting omits segments with nonfinite endpoints.
}
\references{
For a reference implementation of the accelerated failure time
parameterization and error distributions, see
\code{\link[survival]{survreg}} and \code{\link[survival]{survreg.distributions}}.
The SurvIC fit uses its own computational procedures and diagnostics.
For a separate implementation of regression for interval-censored data,
see Anderson-Bergman, C. (2017). icenReg: Regression models for interval
censored data in R. \emph{Journal of Statistical Software}, 81(12),
1--23. \doi{10.18637/jss.v081.i12}.
}
\seealso{
\code{\link{survic_ph}}, \code{\link{survic_impute}},
\code{\link{SurvIC-package}}
}
\examples{
visits <- c(0, 1, 2, 4, Inf)
counts <- c(8, 10, 7, 5, 5, 8, 8, 9)
d <- data.frame(
  left = rep(rep(visits[1:4], 2), counts),
  right = rep(rep(visits[2:5], 2), counts),
  group = factor(rep(c("A", "B"), each = 30))
)
fit <- survic_parametric(
  survival::Surv(left, right, type = "interval2") ~ group, d
)
print(summary(fit))
print(confint(fit, "groupB", scale = "ph"))
profiles <- data.frame(group = c("A", "B"), row.names = c("A", "B"))
print(predict(fit, profiles, times = c(1, 2, 3)))
plot(fit, profiles, col = c("black", "steelblue"))

print(logLik(fit))
print(nobs(fit))
model <- survival::Surv(left, right, type = "interval2") ~ group
exponential <- survic_parametric(model, d, "exponential")
lognormal <- survic_parametric(model, d, "lognormal")
loglogistic <- survic_parametric(model, d, "loglogistic")
print(AIC(exponential, fit, lognormal, loglogistic))
print(BIC(exponential, fit, lognormal, loglogistic))

# A Weibull model with scale fixed at one agrees with the exponential.
fixed <- survic_parametric(model, d, control = list(fixed_sigma = 1))
print(AIC(exponential, fixed, fit))

# One additional positive lymph node at fixed hormone allocation.
data("bcSynthetic", package = "SurvIC")
cohort_fit <- survic_parametric(
  survival::Surv(left, right, type = "interval2") ~ nodes + hormone,
  data = bcSynthetic, time_origin = 0
)
print(exp(coef(cohort_fit)["nodes"]))
}
