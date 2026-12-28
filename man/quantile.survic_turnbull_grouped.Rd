\name{quantile.survic_turnbull_grouped}
\alias{quantile.survic_turnbull_grouped}
\title{Quantiles for grouped Turnbull fits}
\description{
Evaluate conditional quantiles separately in each stored marginal fit using
\code{\link{quantile.survic_turnbull}}. No fitting, normalization or numerical
quantile calculation is duplicated by this method.
}
\usage{
\method{quantile}{survic_turnbull_grouped}(x, probs = c(0.25, 0.5, 0.75),
  type = "step", ...)
}
\arguments{
\item{x}{A \code{survic_turnbull_grouped} object from \code{\link{turnbull_by}}.}
\item{probs}{Plain numeric probabilities strictly between zero and one.
Order, names, repetitions and empty vectors are preserved.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{...}{Unused arguments are rejected without evaluation.}
}
\details{
All marginal conventions, attainability rules and numerical precision policies
apply unchanged. Bounds condition on each group's fitted regions and masses;
they are not confidence intervals or bounds over all NPMLE mass vectors.
Groups can have different supports. The fitted objects are not modified.

Unavailable groups retain \code{status = "no_positive_weight"}, NA estimates
and logical diagnostics, empty region-ID vectors, and
\code{value_status = "unavailable_fit"}. Unused factor levels do not generate
fictitious groups or estimates. Empty queries return a typed zero-row table,
retaining group metadata and diagnostics from all available marginal evaluations.

For each available group the marginal method is called once, even for empty
queries. In \code{attr(result, "diagnostics")[[group_id]]$numerical_issues},
\code{prob_index} is the original query position and \code{fields} identifies
uncertain components. Uncertain \code{at_cumulative} can coexist with a defined
quantile. These partial results are copied without repair or rounding.

Known marginal non-convergence and numerical-component warnings become one
aggregated warning identifying the groups and numerical query positions.
Other warnings and errors retain their condition class and payload with group
context. The method reports warnings from the current evaluation.
Invalid objects or evaluation errors stop the calculation. Existing summaries
remain unchanged. The method checks the grouped object using the same
consistency rules as grouped survival evaluation and summaries.
Formula and call expressions are not evaluated.

Output size is limited by the supported integer row-index range. Large products
of group and probability counts can require substantial memory even below that
limit. There are no additional package dependencies.
}
\value{
Results inherit from \code{data.frame} with print class
\code{survic_functional}. Printing only changes the display. The full table
and its metadata remain accessible through ordinary data-frame operations.
See \code{\link{print.survic_functional}} for the compact and detailed views.


A data frame with \code{group_id} followed by all marginal columns:
\code{prob_index}, \code{prob}, \code{lower}, \code{upper},
\code{lower_attainable}, \code{upper_attainable}, \code{identified},
\code{quantile}, \code{regions}, \code{at_cumulative}, \code{status},
\code{converged}, and \code{value_status}.
Rows follow the stored group order, then the requested probability order.
Region IDs are local to each group's fit.

Attributes \code{type}, \code{definition}, \code{conditioning},
\code{prob_names}, \code{groups}, \code{group_levels} and \code{time_origin}
retain interpretation and group keys. \code{diagnostics} is a named list of
unchanged marginal diagnostic lists, with NULL slots for unavailable groups.
Base R omits attributes assigned NULL. There is no new result class or copy of
the complete fitted objects in this result.
}
\seealso{
\code{\link{quantile.survic_turnbull}},
\code{\link{quantile.survic_turnbull_cond}}, \code{\link{turnbull_by}}
}
\examples{
d <- data.frame(L = c(0, 3, 10, 15), R = c(1, 4, 12, 18),
                treatment = c("A", "A", "B", "B"))
fit <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ treatment, d)
quantile(fit)
quantile(fit, probs = c(0.75, 0.25, 0.75), type = "linear")
}
