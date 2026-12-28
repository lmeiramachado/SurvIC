\name{summary.survic_turnbull_grouped}
\alias{summary.survic_turnbull_grouped}
\alias{print.survic_turnbull_grouped}
\alias{print.summary_survic_turnbull_grouped}
\title{Summarize and print grouped Turnbull fits}
\description{
Compare the stored marginal estimates from \code{turnbull_by()} without
refitting, retaining separate normalized likelihoods and all marginal summaries.
}
\usage{
\method{print}{survic_turnbull_grouped}(x, digits = 5L, ..., details = FALSE)

\method{summary}{survic_turnbull_grouped}(object, ..., digits = 5L,
  show_all = FALSE, details = FALSE)

\method{print}{summary_survic_turnbull_grouped}(x, digits = 5L, max_regions = Inf,
  ..., show_all = FALSE, details = FALSE)
}
\arguments{
\item{x, object}{A \code{survic_turnbull_grouped} fit, or its grouped summary
for the summary print method.}
\item{digits}{Decimal places for displayed masses, from 0 to 22 (default 5).
Accepted for compatibility by the direct fit printer, which prints no masses.}
\item{show_all}{Include masses that round to zero and exact zeros in the
printed summary. The default omits both and reports their counts separately.}
\item{details}{Include stored computational diagnostics separately by group.}
\item{max_regions}{Optional cap on eligible regions printed per available group: a positive
whole number or \code{Inf} (default). All regions remain stored.}
\item{...}{Unused arguments are rejected without evaluation.}
}
\details{
Each available marginal summary is obtained with the existing marginal method.
No estimation, survival evaluation, likelihood or KKT recalculation occurs.
The original fits are not changed or duplicated inside the grouped summary.
Group log likelihoods remain separately normalized; no global likelihood is
formed. Unavailable groups retain \code{NULL} summaries, known counts and zero
total weight; inapplicable statistics are \code{NA}. No censoring counts are
invented.

The comparison table contains group IDs and categories, observation and weight
counts, positive-weight range and total, weight equality/unit indicators,
region counts, status and convergence, iterations, normalized weighted log
likelihood, KKT residual and tolerance, incidence representation, final changes,
and recorded gradient/monotonicity indicators. The weight total is not an
effective sample size. A total exceeding double precision remains \code{Inf},
with \code{sum_finite = FALSE}.

Summary emits one aggregated warning for non-converged groups. Only the known
marginal non-convergence warning is intercepted. Print methods indicate this
state without emitting another non-convergence warning or replaying historical
warnings. Both printers start with a compact group comparison showing observation
counts, censoring, regions and convergence. Direct fit printing omits regions.
Both printers report a detected log-likelihood decrease or a non-finite final
gradient as a text note alongside the affected group label by default.
Summary printing uses the marginal region formatter and applies the display
options separately to each group. All stored values retain full precision.
Non-default summary options are carried in a print-only attribute and may be
overridden explicitly when printing.

Validation checks the grouped structure and cross-field consistency, reusing
marginal validators. It cannot authenticate original covariates, identifiers in
unavailable groups, or coordinated manual edits to consistent metadata. Formula
and call expressions are never evaluated. Category labels in the comparison
are qualified by variable name when there are multiple grouping variables.
Use \code{\link{surv_at}} or
\code{\link[=quantile.survic_turnbull_grouped]{quantile()}} for
functional evaluations and \code{\link{survic_test}} for formal comparisons.
}
\value{
Summary returns a visible \code{summary_survic_turnbull_grouped} list with
\code{call}, \code{formula}, \code{groups}, \code{group_levels}, \code{table},
\code{summaries}, \code{time_origin}, \code{control}, and \code{diagnostics}.
Print methods return their input invisibly. Marginal summaries are complete and
retain full numeric precision.
}
\seealso{\code{\link{turnbull_by}}, \code{\link{summary.survic_turnbull}}}
\examples{
d <- data.frame(L = c(1, 4, 2, 8), R = c(3, 6, 2, Inf),
                g = factor(c("A", "A", "B", "B")))
fit <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
print(fit)
s <- summary(fit)
print(s, max_regions = 1)
}
