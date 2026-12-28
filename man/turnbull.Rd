% Maintained by hand; includes user guidance supplemental to R/turnbull.R.
\name{turnbull}
\alias{turnbull}
\alias{print.survic_turnbull}
\alias{summary.survic_turnbull}
\alias{print.summary_survic_turnbull}
\title{Fit a weighted Turnbull distribution for interval-censored data}
\description{
Checks the observations and fits the distribution by weighted EM on the
maximal support regions, using each observation's compatible regions.
Probability mass applies to the whole region. A region with positive width
has no assigned representative failure time.

The nonparametric likelihood approach follows Turnbull (1976).
}
\usage{
turnbull(left, right = NULL, weights = NULL, ids = NULL,
  time_origin = NULL, init = NULL, tol = 1e-8, maxit = 10000L,
  representation = c("auto", "dense", "sparse"), trace = FALSE,
  na.action = stats::na.omit)

\method{print}{survic_turnbull}(x, digits = 5L, ..., details = FALSE)

\method{summary}{survic_turnbull}(object, ..., digits = 5L, show_all = FALSE,
  details = FALSE)

\method{print}{summary_survic_turnbull}(x, digits = 5L, max_regions = Inf, ...,
  show_all = FALSE, details = FALSE)
}
\arguments{
\item{left}{Numeric lower endpoints, or a \code{survival::Surv} object constructed with \code{type = "interval2"} (internally \code{"interval"}).}
\item{right}{Numeric upper endpoints, required for numeric \code{left} and omitted for Surv input. One missing lower/upper endpoint denotes left/right censoring. Logical vectors containing only \code{NA} are accepted.}
\item{weights}{Optional finite nonnegative observation weights, with at least one positive value. All rows are validated. Zero-weight rows do not define the support or contribute to the likelihood.}
\item{ids}{Optional unique nonmissing numeric or character identifiers.}
\item{time_origin}{Optional known lower bound of event time, on the scale of
the input times. A finite origin is included in the domain. Leaving it at
\code{NULL} imposes no known lower bound.}
\item{init}{Optional nonnegative initial masses in region order, of length equal to the number of regions. The default is uniform. Deliberate zeros are absorbing; prefer a positive start.}
\item{tol}{Finite scalar strictly between zero and one. This is the tolerance
for the KKT residual of the normalized weighted log-likelihood.}
\item{maxit}{Positive integer-valued maximum number of EM updates.}
\item{representation}{Computational storage for the incidence matrix: \code{"auto"}, \code{"dense"} or \code{"sparse"}. Sparse storage requires optional package Matrix. Automatic selection uses storage estimates and allocation limits.}
\item{trace}{Set to \code{TRUE} to retain the EM iteration history. This
does not print progress messages.}
\item{x}{A fitted \code{survic_turnbull} object, or its summary for the summary print method.}
\item{object}{A fitted \code{survic_turnbull} object.}
\item{digits}{Decimal places for displayed masses, from 0 to 22 (default 5).
Accepted for compatibility by the direct fit printer, which prints no masses.}
\item{show_all}{Include masses that round to zero and exact zeros in the
printed summary. The default omits both and reports their counts separately.}
\item{details}{Include stored computational diagnostics.}
\item{max_regions}{Optional cap on eligible regions printed per summary: a positive whole number, or \code{Inf} (default). All regions remain in the summary object.}
\item{...}{Unused arguments are rejected by the summary methods. The direct fit print method reserves and ignores them.}
\item{na.action}{Missing-data action, either \code{stats::na.omit}
(the default) or \code{stats::na.fail}. The function names \code{"na.omit"}
and \code{"na.fail"} are also accepted.}
}
\details{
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
Identifiers remain unique and nonmissing. Implicit identifiers denote
original row positions. Zero weights remain valid.
Complete-case analysis can be biased depending on the mechanism causing missingness.
}

\subsection{Observation intervals and time origin}{
Finite unequal endpoints represent \eqn{(L,R]}; coincident finite endpoints are
exact observations. Use a missing lower endpoint or negative infinity for
left censoring, and a missing upper endpoint or positive infinity for right
censoring. An informative observation has at least one finite endpoint.
For raw numeric bounds, two \code{NA}s mark a missing response, whereas
the explicit interval \code{(-Inf, Inf)} is rejected. An already constructed
\code{Surv(..., type = "interval2")} represents both cases as the same
missing response. It may also have converted a one-sided \code{NaN}
to censoring before validation. Use numeric times
on a common scale. This marginal fitter has no delayed-entry argument.
For categorical groups, use \code{\link{turnbull_by}}.

Specify \code{time_origin = 0} when event times are known to be nonnegative,
for example when measuring elapsed time since study entry, diagnosis or
treatment. Otherwise an origin need not be supplied. The smallest observed
time does not establish a lower bound. A declared origin restricts the event
support without shifting times and can change the Turnbull regions and
identification limits, especially with left censoring.

Use \code{xlim} in \code{\link[=plot.survic_turnbull]{plot()}} to change only
the displayed time window, and \code{start} in \code{\link{rmst}} to set the
start of integration. With \code{start = NULL}, RMST starts at the declared
origin, or at zero if \code{time_origin = NULL}. If events can occur before
zero, the latter can represent a survival area in a time window.

}

\subsection{Likelihood and convergence}{
The nonparametric maximum likelihood estimator (NPMLE) assigns probabilities
to support regions. Its interpretation assumes that the observation mechanism
is noninformative for the event-time distribution being estimated.

The reported \code{loglik} uses weights normalized to sum to one. The KKT
residual bounds the gap to the maximum normalized objective in exact arithmetic;
it does not establish uniqueness or bound errors in individual masses. Positive
weights or initial masses lost during normalization are rejected explicitly.
No probability floor or EM acceleration is introduced.

Nonconvergence emits a warning and returns the current fit with
\code{converged = FALSE} and \code{status = "maxit_reached"}. Print and summary
methods never refit. A detected log-likelihood decrease or a non-finite final
gradient is noted by default, independently of \code{trace}. These notes are
printed as text.

}

\subsection{Reading the fit summary}{
Creating a summary of a non-converged fit emits one warning. Printing that
summary displays \code{NOT CONVERGED} without a second warning condition.
\code{print()} shows the essential fit information: observations by censoring
type, convergence and the region count. \code{summary()} also displays the
Turnbull regions and their masses. Masses are displayed to five decimal
places by default; regions that round to zero are omitted from the display.
Use \code{show_all = TRUE} to include those regions, with exact zeros
distinguished from positive masses that round to zero. An explicit
\code{max_regions} still limits the number of eligible rows printed.
Non-default summary options are carried in a print-only attribute. Explicit
print arguments override the saved preferences. Detailed recorded diagnostics
are displayed with \code{details = TRUE}.
Structural checks validate the fields used by the summary, reusing normalized
input validation for observations. They do not recompute likelihood, scores,
KKT, support, or incidence. Use \code{\link{surv_at}} separately for survival at
specified times; \code{times} is not a summary argument.

Only positive-weight observations have stored fitted probabilities. Partial
intersection of a zero-weight observation with a region need not determine a
unique probability; no within-region allocation is invented.
}
}
\value{
An S3 \code{survic_turnbull} list:
\describe{
\item{call}{Unevaluated matched call.}
\item{data}{Validated rows in original order, including zero weights.}
\item{regions}{Unchanged support table: \code{region}, \code{left}, \code{right}, \code{left_closed}, \code{right_closed}, \code{point}, \code{unbounded}.}
\item{mass, gradient}{Masses and final scores aligned with rows of \code{regions}.}
\item{active_rows, fitted_probabilities}{Original positions of positive-weight rows and their fitted observation probabilities, in that order.}
\item{loglik, converged, iterations, status, kkt_residual}{Normalized objective and unchanged EM stopping result.}
\item{loglik_change, mass_change, history}{Final changes and optional EM history; changes are missing for zero iterations.}
\item{dimensions}{Named integer counts \code{n_observations}, \code{n_active}, \code{n_regions}.}
\item{time_origin, representation, control}{Origin, actual incidence storage, and requested controls, including the requested representation.}
\item{diagnostics}{Support diagnostics, incidence \code{nnz}/\code{density}, and all EM diagnostics.}
}
The incidence matrix and support patterns are not retained.
\code{summary()} returns a \code{summary_survic_turnbull} list with a region
table containing an appended \code{mass} column and fitting diagnostics, without
the observation data or history. The existing summary fields are preserved,
including the full gradient, diagnostics, controls and final changes. It adds:
\describe{
\item{censoring_counts}{A data frame with \code{type}, \code{n} (all observations)
and \code{n_active} (positive-weight observations). Rows are always \code{exact},
\code{interval}, \code{left}, \code{right}, including zero counts.}
\item{weight_summary}{A list with \code{n_positive}, \code{n_zero},
\code{min_positive}, \code{max_positive}, \code{sum}, \code{sum_finite},
\code{all_positive_equal} and \code{all_positive_unit}. The sum includes all
observation weights. A nonrepresentable total is retained as \code{Inf} with
\code{sum_finite = FALSE} and explicitly labelled when printed. Total weight
is not an observation count or effective sample size; no interpretation of
weight semantics is inferred.}
}
No stored mass is removed, rounded or renormalized. Exact zero masses,
infinities and endpoint inclusion flags are retained.
Print methods return their input invisibly. No curve evaluation, medians,
standard errors or confidence intervals are computed.
}
\references{
Turnbull, B. W. (1976). The empirical distribution function with
arbitrarily grouped, censored and truncated data.
\emph{Journal of the Royal Statistical Society: Series B (Methodological)},
38(3), 290--295. \doi{10.1111/j.2517-6161.1976.tb01597.x}.
}
\seealso{
\code{\link{SurvIC-package}}, \code{\link{turnbull_by}},
\code{\link{turnbull_cond}}, \code{\link{surv_at}}, \code{\link{rmst}},
\code{\link[=plot.survic_turnbull]{plot()}}
}
\examples{
# Exact event, left censoring, event in (2, 4], and right censoring at 5.
fit <- turnbull(c(1, NA, 2, 5), c(1, 1, 4, Inf), time_origin = 0)
print(fit)
print(summary(fit, show_all = TRUE))
print(rmst(fit, tau = 4, type = "bounds"))

y <- survival::Surv(c(NA, 1, 2, 5), c(1, 1, 4, Inf), type = "interval2")
print(turnbull(y, weights = c(1, 2, 1, 1), time_origin = 0))
}
