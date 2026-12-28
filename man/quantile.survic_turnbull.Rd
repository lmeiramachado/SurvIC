\name{quantile.survic_turnbull}
\alias{quantile.survic_turnbull}
\title{Quantiles of a marginal Turnbull fit}
\description{
Extract quantiles using \eqn{Q(p)=\inf\{t:F(t)\ge p\}}, for \eqn{0<p<1},
conditional on the supplied support regions and estimated regional masses.
No estimation, reweighting or likelihood/KKT calculation is performed.
}
\usage{
\method{quantile}{survic_turnbull}(x, probs = c(0.25, 0.5, 0.75),
  type = "step", ...)
}
\arguments{
\item{x}{A marginal \code{survic_turnbull} fit from \code{\link{turnbull}}.}
\item{probs}{Plain numeric probabilities strictly between zero and one.
Order, duplicates, names and an empty vector are preserved.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.
These are survival representations, not the numeric types of
\code{quantile.default()}.}
\item{...}{Unused arguments are rejected without evaluation.}
}
\details{
\subsection{Estimand and representations}{
The first positive-mass region whose cumulative mass reaches p determines
the conditional quantile bounds. A finite lower endpoint is attainable
exactly when it belongs to that region. A finite upper endpoint is attainable
when included or when p equals that region's cumulative mass. At this latter
boundary, a distribution's supremum may be an excluded support endpoint.
Infinite bounds are not attained by quantiles of proper distributions on real
times. No atom at infinity or cure fraction is assumed.

Bounds are not confidence intervals and do not range over all possible NPMLE
mass vectors. A singleton region identifies a point quantile; other regions
identify an interval. \code{identified} retains this interpretation even when
a conventional value is returned. Uniqueness of the mass vector is not assessed.

Step uses finite included right endpoints. Linear is uniform in bounded
non-point regions and preserves singleton atoms. When the selected region does
not admit the convention, the value is NA with \code{undefined_representation}.
Unsupported regions elsewhere do not invalidate an otherwise determined
quantile. \code{representation_complete} records whether the convention defines
the whole distribution. A sampled curve with missing values must not be
inverted by discarding those missing values.

}

\subsection{Computational details}{
The method uses the stored masses under the checks described in
\code{\link{surv_at}}. All positive masses contribute to the cumulative
probabilities. If the stored masses fall short of or exceed one in exact
arithmetic, a query close to an affected cumulative boundary can have
more than one numerical interpretation. Stable fields are retained.
Only unresolved fields become \code{NA}.
In particular, an uncertain \code{at_cumulative} does not invalidate a point
quantile. \code{value_status} concerns the bounds including attainability for
\code{bounds}, or the conventional value for \code{step}/\code{linear}. Other
fields may remain uncertain when this status is \code{defined}.
\code{identified} describes point versus interval identification across the
alternatives, not numerical certification of a value. Diagnostic
\code{numerical_issues$fields} lists uncertain component names, comma separated.
This is a numerical consistency safeguard, not a statistical uncertainty set.
Queries outside the represented cumulative range are also unresolved.
Linear quantiles can differ slightly from inversion of the reported
survival values. Small masses and wide regions can amplify such
differences in time. A computed interior value rounded onto an endpoint
is reported as unresolved.

Non-convergence and unresolved components (including diagnostic-only uncertainty) produce a consolidated
warning, without changing the fit. Use \code{quantile(x, probs = 0.5)} for
the median defined by the lower generalized inverse. This same definition
applies at a plateau in the CDF. Grouped and conditional fits have their own
\code{\link[=quantile.survic_turnbull_grouped]{grouped}} and
\code{\link[=quantile.survic_turnbull_cond]{conditional}} quantile methods.
}
}
\value{
Results inherit from \code{data.frame} with print class
\code{survic_functional}. Printing only changes the display. The full table
and its metadata remain accessible through ordinary data-frame operations.
See \code{\link{print.survic_functional}} for the compact and detailed views.


A data frame with \code{prob_index}, \code{prob}, \code{lower},
\code{upper}, \code{lower_attainable}, \code{upper_attainable},
\code{identified}, \code{quantile}, \code{regions} (a list column of original
region IDs), \code{at_cumulative}, \code{status}, \code{converged}, and
\code{value_status}. Bounds are retained for all types. \code{quantile} is NA
for set-valued bounds or undefined conventional values.

\code{value_status} is \code{defined}, \code{set_valued},
\code{undefined_representation} or \code{numerical_unresolved}.
Attributes are \code{type}, \code{definition}, \code{conditioning},
\code{time_origin}, \code{prob_names}, and \code{diagnostics}; NULL attributes
are absent. Diagnostics retain the mass total/residual, exact-sum flag,
validation tolerance, positive/zero region IDs, convention completeness,
unassessed mass uniqueness, original KKT residual, and a data frame of
numerical issues with probability positions, reasons, and uncertain fields.
}
\seealso{
\code{\link{quantile.survic_turnbull_grouped}},
\code{\link{quantile.survic_turnbull_cond}}, \code{\link{surv_at}},
\code{\link{rmst}}
}
\examples{
fit <- turnbull(c(0, 3), c(1, 4))
quantile(fit)
quantile(fit, probs = c(0.5, 0.75), type = "bounds")
quantile(fit, probs = c(0.5, 0.75), type = "linear")
}
