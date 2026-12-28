\name{rmst}
\alias{rmst}
\alias{rmst.survic_turnbull}
\alias{rmst.default}
\title{Restricted survival area for Turnbull fits}
\description{
Analytically integrates \eqn{P(T>t)} from start to tau, giving
\eqn{E[(\min(T,\tau)-\mathrm{start})_+]}.
No estimator is rerun and no fitted support or mass is modified.
}
\usage{
rmst(object, tau, type = "step", start = NULL, ...)
\method{rmst}{survic_turnbull}(object, tau,
  type = "step", start = NULL, ...)
\method{rmst}{default}(object, tau,
  type = "step", start = NULL, ...)
}
\arguments{
\item{object}{A marginal, grouped, or conditional Turnbull fit from
\code{\link{turnbull}}, \code{\link{turnbull_by}}, or
\code{\link{turnbull_cond}}, respectively. The details below describe
marginal evaluation.}
\item{tau}{Finite plain numeric horizons on the original time scale, at or
after start. Order, names, repetitions and empty vectors are preserved.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{start}{Finite scalar window start. NULL uses the fitted origin or zero.}
\item{...}{Unknown arguments are rejected without evaluation.}
}
\details{
An admissible step value can equal the upper identification limit. This reflects the chosen convention and gives it no statistical preference.

If positive-mass support permits failures before start, the interpretation is
\code{window_area}, with a warning. Otherwise it is \code{restricted_lifetime}:
a duration since start. Neither interpretation conditions on surviving to start.
The default start uses the fitted time origin if declared, otherwise zero.
No coordinates are shifted in the original fit.

Bounds are sharp conditional infima and suprema for the supplied regions and
masses. They are not confidence intervals or bounds over every NPMLE mass vector.
For each region, apply the function min(max(t-start,0),tau-start) to its endpoints
and weight the results by its mass. Infinite endpoints map to the appropriate
finite plateau. Attainability includes the plateaus, not just endpoint inclusion.
Identification is geometric, not equality of rounded sums. Zero masses are
ignored; every positive mass participates.

Step uses included finite right endpoints. Linear uses bounded uniforms and
singleton atoms. Unsupported conventions remain evaluable if the contribution
is constant over the region, including a zero-length window. A missing survival
value at an isolated endpoint does not invalidate the integral. No atom at
infinity or an excluded endpoint is introduced. An unsupported nonconstant
contribution produces \code{undefined_representation}.

Validation reuses \code{\link{surv_at}} and its absolute mass-sum tolerance
of 64 machine eps. Masses are not normalized or thresholded. No KKT tolerance
determines identification. Scaled products and compensated sums reduce numerical
loss; ordinary rounding remains. Linear regional areas are assembled in
binary-scaled form before applying mass. Intermediate rectangles, trapezoids
and ratios need not be representable individually. Overflow or positive
complete regional contributions rounded to zero are diagnosed per component.
Unaffected values and geometric flags are retained. The reported mass sum and
residual use R's ordinary sum and are not exact-arithmetic certificates.
Quantile cumulative-boundary rules are not applied to this continuous functional.

Non-convergence, window interpretation and numerical issues produce one
consolidated warning. The default method rejects unsupported classes.
See \code{\link{rmst.survic_turnbull_grouped}} and
\code{\link{rmst.survic_turnbull_cond}} for grouped and conditional evaluation.
}
\value{
Results inherit from \code{data.frame} with print class
\code{survic_functional}. Printing only changes the display. The full table
and its metadata remain accessible through ordinary data-frame operations.
See \code{\link{print.survic_functional}} for the compact and detailed views.


A data frame with \code{tau_index}, \code{tau}, \code{start},
\code{lower}, \code{upper}, \code{lower_attainable}, \code{upper_attainable},
\code{identified}, \code{rmst}, \code{status}, \code{converged}, and
\code{value_status}. In bounds mode, rmst is NA unless identified and representable.
\code{status} records the fitting state. \code{value_status} is
\code{defined}, \code{set_valued}, \code{undefined_representation}, or
\code{numerical_unresolved}.
For step/linear, value_status describes the conventional value; its bounds may
independently have numerical issues.

Attributes retain type, definition, interpretation, conditioning, time_origin,
tau_names and diagnostics. NULL attributes are absent in base R. Diagnostics
include mass sum/residual and tolerance, positive and zero region IDs, regions
permitting failures before start, a list of undefined region IDs per horizon,
and numerical_issues with tau_index, region, field and reason. A missing region
in that table denotes an accumulation problem. The original KKT residual is
copied, and mass uniqueness remains not_assessed.
}
\seealso{
\code{\link{rmst.survic_turnbull_grouped}},
\code{\link{rmst.survic_turnbull_cond}}, \code{\link{surv_at}}
}
\examples{
fit <- turnbull(c(0, 3), c(1, 4))
rmst(fit, c(0, 2, 5))
rmst(fit, c(2, 5), type = "linear")
}
