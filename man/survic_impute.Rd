\name{survic_impute}
\alias{survic_impute}
\alias{print.survic_impute}
\alias{summary.survic_impute}
\alias{print.summary_survic_impute}
\alias{as.data.frame.survic_impute}
\alias{plot.survic_impute}
\title{Single imputation for interval-censored event times}
\description{
Impute a time for each event observed only within an interval, using a
midpoint or a conditional event-time law. Exact events and right-censored
observations retain their original times and event indicators. Selected
methods can return identification bounds in place of point imputations.

The boosted AFT method uses the model described by Barnwal, Cho, and
Hocking (2022). Soutinho and Meira-Machado (2026) discuss imputation for
interval-censored event times and its implications for subsequent analysis.
}
\usage{
survic_impute(
  formula, data,
  method = c("midpoint", "turnbull", "turnbull_cond", "ph", "parametric", "xgboost"),
  rule = NULL, dist = NULL, representation = NULL, bandwidth = NULL,
  time_origin = NULL, seed = NULL, control = list(), fit = NULL, ids = NULL,
  na.action = stats::na.omit
)

\method{print}{survic_impute}(x, ..., details = FALSE)
\method{summary}{survic_impute}(object, ...)
\method{print}{summary_survic_impute}(x, digits = 5L, ..., details = FALSE)
\method{as.data.frame}{survic_impute}(x, row.names = NULL, optional = FALSE, ...,
  prefix = "impute_", diagnostics = FALSE)
\method{plot}{survic_impute}(x, rows = NULL, xlim = NULL, xlab = "Time",
  ylab = "Observation ID", main = NULL, legend = TRUE, ...)
}
\arguments{
  \item{details}{Logical; display technical diagnostics and descriptive
    statistics for imputed times and interval widths.}
  \item{diagnostics}{Logical; append all available outcome columns when TRUE.
    The default appends the essential imputation columns.}
  \item{formula}{Two-sided formula with a \code{survival::Surv(left, right,
    type = "interval2")} response. Use \code{~ 1} for midpoint and marginal
    Turnbull, or one finite numeric data column for conditional Turnbull.
    For PH, parametric AFT, and XGBoost, name predictors explicitly on the
    right-hand side. Predictors must come from \code{data} and exclude
    the response variables.}
  \item{data}{Nonempty data frame. Observation order, row names and columns
    are retained. Column names must be nonempty and unique.}
  \item{method}{Imputation engine. The default \code{"midpoint"} fits no
    model. The other choices are marginal Turnbull, conditional Turnbull,
    semiparametric proportional hazards, parametric AFT and XGBoost AFT.}
  \item{rule}{Conditional \code{"median"} (default), \code{"mean"} or
    \code{"random"} draw, with one draw per eligible observation. Leave
    \code{NULL} for midpoint. Bounds accept a mean or median only.}
  \item{dist}{For parametric AFT only. \code{"weibull"} (default for a new
    fit), \code{"exponential"}, \code{"lognormal"} or
    \code{"loglogistic"}. With a supplied fit, \code{NULL} uses its
    family. For XGBoost, the error law is set by \code{control$error}.}
  \item{representation}{For Turnbull or PH only. Turnbull defaults to
    \code{"uniform"} and PH to \code{"linear"}. Both also support
    \code{"step"} and \code{"bounds"}.}
  \item{bandwidth}{For a new conditional Turnbull fit only. A positive
    number on the covariate scale, \code{"silverman"} (default), or
    \code{"dpik"}. See \code{\link{turnbull_cond}}.}
  \item{time_origin}{Finite lower time origin. For a new operation,
    \code{NULL} uses zero. For a supplied fit, it uses the fit's origin,
    which may be unspecified for Turnbull or PH.}
  \item{seed}{Optional integer seed for the conditional random draw.
    The RNG state is restored on exit after a seeded draw, including the
    absence of \code{.Random.seed}. Without a seed, the
    draws use the current RNG. Use \code{seed = NULL} with the
    Box--Muller or a user-supplied RNG kind. XGBoost training has its
    own seed in \code{control$seed}.}
  \item{control}{Named list of fitting controls. Turnbull accepts
    \code{weights}, \code{tol}, \code{maxit}, \code{representation}
    (incidence storage), and \code{trace}, plus \code{init} for marginal
    Turnbull. PH and parametric AFT use the controls of the corresponding
    fitters. For XGBoost, supported controls include \code{error}
    (\code{"normal"}, \code{"logistic"}, or \code{"extreme"}), \code{scale},
    \code{nrounds}, \code{max_depth}, \code{eta}, \code{min_child_weight},
    \code{lambda}, \code{alpha}, \code{nthread}, \code{seed},
    \code{precision_tolerance} and \code{precision_action} (\code{"error"}
    or \code{"warn"}). The default XGBoost settings are normal error,
    scale 0.65, 60 rounds, depth 2, learning rate 0.07, minimum child
    weight 5, L2 penalty 3, L1 penalty 0, one thread, and training seed 1.
    \code{nthread} accepts only \code{1} or \code{2}. The setting applies
    to XGBoost data preparation, training, tuning, and prediction without
    changing the session-wide thread configuration. Reusing an XGBoost fit
    for prediction requires its stored setting and booster to agree.
    The precision tolerance is 0.01 and the precision action is
    \code{"error"} by default.
    Optional \code{tuning} is a list of \code{validation_rows} and a
    \code{grid} data frame with \code{error}, \code{scale},
    \code{max_depth}, and \code{nrounds}. See the tuning procedure below. Leave \code{control} empty for a
    supplied fit and for midpoint.}
  \item{fit}{Optional compatible fit from \code{\link{turnbull}},
    \code{\link{turnbull_cond}}, \code{\link{survic_ph}},
    \code{\link{survic_parametric}}, or the \code{fit} component of an
    XGBoost imputation result. Choose the corresponding method. For
    conditional Turnbull, the predictions use the matching \code{at}
    values of the supplied fit. For regression methods, the formula
    RHS must match the fitted predictor terms.}
  \item{ids}{Unique, nonmissing numeric or character observation
    identifiers. Defaults to original row positions.}
  \item{x,object}{An imputation object or, for the summary print method,
    its summary.}
  \item{digits}{Maximum decimal places in printed values. Small nonzero values
    may use scientific notation. Stored numeric results retain their precision.}
  \item{row.names}{Optional replacement row names for the converted
    data frame. By default, keep the original row names.}
  \item{optional}{Standard data-frame coercion argument. Original column
    names are always preserved.}
  \item{prefix}{Prefix for every added column. The default creates
    names such as \code{impute_time} and \code{impute_status}. A name
    collision is an error. Choose a different prefix to resolve it.}
  \item{rows}{Unique positive row positions or a logical selector of the
    same length as the input. The plot defaults to the first 30 rows.}
  \item{xlim}{Optional increasing pair of finite time limits.}
  \item{xlab,ylab,main}{Plot labels and title.}
  \item{legend}{Whether to draw the legend.}
  \item{...}{Reserved for the standard generics. Extra arguments are
    rejected.}
\item{na.action}{Missing-data action, either \code{stats::na.omit}
(the default) or \code{stats::na.fail}. The function names \code{"na.omit"}
and \code{"na.fail"} are also accepted.}
}
\details{
\subsection{Missing values}{
The result and \code{as.data.frame()} preserve every original row, in
order. A missing response leaves the time and event indicator unavailable
with diagnosis \code{missing_response}. Exact events and right-censoring
times are retained when those observed times are available. An interval
event with a missing necessary predictor is left unimputed with diagnosis
\code{missing_predictor}. Covariates themselves are never imputed.

A new model uses eligible rows, treating weights and covariates used
for training as part of the selection. Under the default, XGBoost can
use missing predictors through its own split handling. \code{na.fail}
refuses missing values among the inputs needed for the requested fit
or imputation. A missing training weight excludes a row from training;
it can still receive an imputation using a fitted conditional
distribution. The \code{imputation_sample} attribute identifies
affected rows and the training sample when missing values are present.
Complete-case training can be biased depending on the mechanism
causing missingness.
}

\subsection{Imputable observations}{
Imputation is restricted to events with a finite upper endpoint.
An imputed time is strictly greater than the effective lower endpoint
and no greater than the observed upper endpoint. The lower endpoint
is restricted by a known time origin. An unavailable event time stays
\code{NA} with event status 1. The original columns and row order are
retained, including rows for which imputation fails.

}

\subsection{Conventions and identification limits}{
\code{"uniform"} distributes each Turnbull mass uniformly on its finite
nondegenerate support region and preserves point masses. Partial overlaps
with the observation window retain the appropriate fraction of a
uniform region's mass. The uniform assumption adds information about
the placement of mass within each region. With one continuous fitted
region covering an observation window, its conditional uniform mean and
median coincide with the midpoint. \code{"step"} concentrates each
regional mass at its admissible right endpoint. For PH,
\code{"linear"} interpolates the cumulative hazard on finite segments,
which gives a truncated exponential law within each segment, with the
rate determined by the profile. If the conditioning window overlaps a
positive-hazard segment with an unbounded left endpoint or an infinite
hazard increment, the linear rule can return \code{NA} with diagnostic
\code{"undefined_linear_hazard"}. This also applies when the median would
fall on a finite segment. For example, an absorbing final anchor forces
survival to zero at that anchor but does not define a finite linear hazard
on the preceding segment. Use \code{"bounds"} to report identification
limits or choose \code{"step"} to concentrate mass at the fitted right
anchors. These conventions can give different results. Undefined tail,
unbounded support and zero-mass cases have observation-level diagnostics.

\code{"bounds"} reports limiting values of the conditional mean or
median under alternative placements of mass. These limits condition on
the fitted Turnbull masses or on the fitted PH anchors and coefficients.
They describe identification rather than sampling uncertainty. Values
at open endpoints may be unattainable. A missing attainment indicator
means it could not be decided. If the conditioning probability might be
zero, bounds concern the feasible placements with positive conditioning
probability. Bounds never produce a point-imputed time.

}

\subsection{Model inputs and fitting}{
The regression methods follow their fitters' design rules. Parametric
The regression engines support factor coding, transformations and interactions
as described in \code{\link{survic_ph}} and \code{\link{survic_parametric}}.
When a fit is reused, the original scaling and bases are used for new profiles. PH, parametric AFT
and conditional Turnbull use complete relevant predictors for fitting. XGBoost can
use missing predictor values through its missing-value handling and is
available when the optional \pkg{xgboost} package (version 3.2.1.1 or
later) is installed. Invalid inputs are reported through an error or
an observation diagnostic, according to the engine. New PH and parametric fits do
not support exact events. To impute interval-censored events in data
that also contain exact event times, supply a compatible fit trained
on supported observations.

}

\subsection{Computational details for XGBoost}{
XGBoost stores training labels in single precision. The adapter checks
those labels against the elapsed endpoints before fitting. A finite
interval that collapses or a change in censoring type raises an error.
For a finite interval, material rounding is assessed using endpoint
displacement and width error relative to its original width.
\code{precision_action = "warn"} allows material rounding to proceed with
a warning when the censoring type and nonempty interval are preserved.
Conditional imputation uses the original endpoints. Inspect the training
and tuning precision audits in the fit or summary. The XGBoost training
seed controls the booster and a temporary R RNG state. This state is
restored after training. New seeded XGBoost training requires a generator
other than Box--Muller or a user-supplied RNG. Record the training seed,
the draw seed (for random imputation), settings, and XGBoost version.

For optional tuning, \code{validation_rows} gives distinct row positions in
the training data. Each candidate is fitted to the remaining rows.
Its score is the smallest finite validation AFT negative log-likelihood
(\code{validation_aft_nloglik}) over the recorded boosting rounds.
Ties within a candidate use the first round, and ties across candidates use
the first row of the grid. The winning settings and round count are
refitted on all training rows. The tuning diagnostics store the validation
indices, candidate losses, selected rounds, and failures. Keep a test set
for external evaluation separate from both the training and tuning rows.

}

\subsection{Display and interpretation}{
\code{plot()} depicts original observation intervals, exact events,
censoring, and point imputations or bounds. Arrows mark unbounded
interval ends. A cross at an endpoint marks an unavailable result.
For identification bounds, filled and open symbols indicate attainable
and unattainable endpoints, and a plus marks unknown attainability.

Single imputation, including a single random draw, leaves part of
the uncertainty about the latent event times unresolved. An analysis
of the imputed values as exact times can understate uncertainty and
does not generally replace inference from the interval likelihood.
A single random draw is distinct from multiple imputation.
}
}
\value{
\code{survic_impute()} returns an object of class \code{survic_impute}.
Components include \code{call}, \code{formula}, \code{method},
\code{representation}, \code{rule}, \code{data}, the original data,
\code{outcomes}, the row-aligned imputation and diagnostic table,
\code{fit}, the reused or newly fitted model if available, \code{fitting},
its status, warnings and error message if any, and \code{configuration},
including effective settings when a fit is available.
\code{time_origin}, \code{seed}, \code{rng_kind}, \code{diagnostics} and
\code{fit_status} give additional details. \code{identification}
specifies the conditioning scope for bounds.

\code{outcomes} retains numeric observation bounds \code{left} and
\code{right}, including infinite endpoints, and identifiers.
\code{time} and \code{status} contain observed or imputed times and
event indicators. \code{imputed}, \code{censoring}, \code{diagnosis}
and \code{log_interval_probability} record how each observation was
handled. A finite log probability can remain available when its
probability rounds to zero, as marked by \code{probability_underflow}.
Check \code{diagnosis} when an event time is missing. For example,
\code{unavailable_fit} indicates an unusable fit, and
\code{zero_interval_probability} indicates an empty conditioning event
under the fitted distribution. Regional methods add fit status,
convergence, and available local sample size and KKT diagnostics by row.
For bounds,
\code{conditional_lower}, \code{conditional_upper},
\code{lower_attained}, \code{upper_attained}, and
\code{probability_may_be_zero} report the identification result.

\code{summary()} returns a \code{summary_survic_impute} object with
counts, compact distributions of imputed times and observed widths,
and summaries of observation and model diagnostics. It includes local
fit summaries for conditional Turnbull, precision information for
XGBoost, and identification diagnostics for bounds when available.
\code{as.data.frame()} appends the prefixed columns \code{time},
\code{status} and \code{imputed} to the original data. Status codes 1 and 0
denote an event and right censoring, respectively, and NA denotes a missing
response. Status 1 can accompany an unavailable imputed time.
The \code{imputed} flag marks a successful time replacement.
A \code{diagnosis} column is included if an imputation is unavailable.
For bounds, the time column is replaced by the two conditional limits and
their attainment and zero-probability indicators. Use \code{diagnostics = TRUE}
to append all outcome columns, including individual methods and diagnostics.
All original row names and row order are preserved.
For point imputations these include \code{impute_time} and
\code{impute_status}, which can be passed to \code{Surv(time, status)}.
For bounds no time column is appended. \code{plot()} returns the selected
rows of \code{outcomes} invisibly.
}
\references{
Barnwal, A., Cho, H., and Hocking, T. (2022). Survival regression with
accelerated failure time model in XGBoost.
\emph{Journal of Computational and Graphical Statistics}, 31(4),
1292--1302. \doi{10.1080/10618600.2022.2067548}.

For related work on imputation, see Soutinho, G., and Meira-Machado, L.
(2026). Imputation strategies for interval-censored data: from AFT models
to machine learning and scaled redistribution. \emph{AIMS Mathematics},
11(3), 5719--5737. \doi{10.3934/math.2026235}.
}
\seealso{\code{\link{turnbull}}, \code{\link{turnbull_cond}},
  \code{\link{survic_ph}}, \code{\link{survic_parametric}},
  \code{\link{SurvIC-package}}}
\examples{
counts <- c(8, 10, 7, 5, 5, 8, 8, 9)
d <- data.frame(
  left = rep(rep(c(0, 1, 2, 4), 2), counts),
  right = rep(rep(c(1, 2, 4, Inf), 2), counts),
  group = factor(rep(c("A", "B"), each = 30)))
d$score <- as.numeric(d$group)
marginal <- survival::Surv(left, right, type = "interval2") ~ 1
adjusted <- update(marginal, . ~ group)
midpoint <- survic_impute(marginal, d)
turnbull_fill <- survic_impute(marginal, d, "turnbull", rule = "mean")
local_fill <- survic_impute(update(marginal, . ~ score), d, "turnbull_cond",
                           bandwidth = 1.5)
ph <- survic_impute(adjusted, d, "ph", rule = "mean")
aft <- survic_impute(adjusted, d, "parametric", dist = "weibull",
                    rule = "random", seed = 41L)
reused <- survic_impute(adjusted, d, "parametric", fit = aft$fit)
bounds <- survic_impute(marginal, d, "turnbull", representation = "bounds")
print(turnbull_fill)
print(summary(bounds))

completed <- as.data.frame(aft)
full <- as.data.frame(aft, diagnostics = TRUE)
head(full[c("impute_diagnosis", "impute_method")])
unavailable <- with(completed,
                    !is.na(impute_status) & impute_status == 1L & is.na(impute_time))
missing_response <- is.na(completed$impute_status)
print(c(unavailable = sum(unavailable), missing_response = sum(missing_response)))
usable <- with(completed, !is.na(impute_status) & is.finite(impute_time))
print(head(with(completed[usable, ],
                survival::Surv(impute_time, impute_status))))
plot(midpoint, rows = c(1L, 9L, 26L))
plot(bounds, rows = c(1L, 9L, 26L))

if (requireNamespace("xgboost", quietly = TRUE) &&
    utils::packageVersion("xgboost") >= "3.2.1.1") {
  boosted <- survic_impute(adjusted, d, "xgboost",
                          control = list(nrounds = 5L, nthread = 1L))
  print(boosted)
}
}
