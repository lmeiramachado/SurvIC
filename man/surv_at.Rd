\name{surv_at}
\alias{surv_at}
\alias{surv_at.survic_turnbull}
\alias{surv_at.survic_turnbull_grouped}
\alias{surv_at.survic_turnbull_cond}
\alias{surv_at.default}
\title{Evaluate survival from a fitted Turnbull mass distribution}
\description{
Evaluate a conventional step or linear survival representative, or pointwise
bounds conditional on the fitted Turnbull regions and masses. Survival is
\eqn{S(t) = P(T > t)}, including at exact event times.
}
\usage{
surv_at(object, times, type = c("step", "linear", "bounds"))

\method{surv_at}{survic_turnbull}(object, times,
  type = c("step", "linear", "bounds"))

\method{surv_at}{survic_turnbull_grouped}(object, times,
  type = c("step", "linear", "bounds"))

\method{surv_at}{survic_turnbull_cond}(object, times,
  type = c("step", "linear", "bounds"))

\method{surv_at}{default}(object, times,
  type = c("step", "linear", "bounds"))
}
\arguments{
\item{object}{A \code{survic_turnbull} object returned by \code{\link{turnbull}},
a \code{survic_turnbull_grouped} object returned by \code{\link{turnbull_by}},
or a \code{survic_turnbull_cond} object returned by \code{\link{turnbull_cond}}.}
\item{times}{Finite numeric time points without missing values or dimensions.
Order and duplicates are preserved. An empty numeric vector is allowed.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
}
\details{
\subsection{Representations}{
\code{step} places each mass at the finite right endpoint of its region when
that endpoint belongs to the region. An open right endpoint cannot carry that
mass. Such regions, and right-unbounded regions, contribute \code{NA} only where
their survival contribution is not already determined by set inclusion.
No atom at infinity or cure fraction is introduced.

\code{linear} assumes a uniform distribution on each bounded nondegenerate
region, retaining point masses for singleton regions. Inclusion of endpoints
does not affect a continuous uniform distribution. There is no uniform
probability distribution on an unbounded interval; its contribution is
\code{NA} where not determined by set inclusion.

\code{bounds} gives the sharp pointwise lower and upper survival probabilities
over distributions compatible with the supplied regions and mass vector.
For a region with endpoints \eqn{a,b}, its lower indicator is one when
\eqn{t<a}, or when \eqn{t=a} and the left endpoint is excluded; its upper
indicator is one when \eqn{t<b}. Bounds are not confidence limits and do not
range over different NPMLE mass vectors. The pointwise envelopes need not be
simultaneously attained by a single distribution. Neither conventional
representative is uniquely identified inside a nondegenerate region.

}

\subsection{Marginal evaluation}{
Regions of zero mass cannot cause missing conventional values. Observation
weights have already been incorporated by \code{turnbull()} and are not applied
again. Regions and masses are read from \code{object$regions} and
\code{object$mass} in their original order. Supply an unmodified fitted object. Evaluation checks the stored support,
masses and diagnostics without refitting.

Masses must be finite and nonnegative, with absolute error in their sum at most
\code{64 * .Machine$double.eps}, approximately \code{1.42e-14}. No normalization
or clipping is performed. Compensated sums reduce accumulation error. Returned
values may differ from the exact probability range by floating-point roundoff.
The object and its masses are never modified.

For \code{converged = FALSE}, an explicit warning is emitted once per call,
including for empty times. The supplied iterate is evaluated without refitting;
its values are not certified maximum-likelihood estimates.

}

\subsection{Group-specific evaluation}{
Grouped evaluation applies the same rules separately to each available fit,
preserving group order, requested time order and duplicates. No common support
is imposed and weights are not applied again. \code{time_index} records the
original position in \code{times}, independently of its value.

Grouped \code{status} retains \code{kkt_satisfied}, \code{maxit_reached}, or
\code{no_positive_weight}. \code{value_status} is \code{defined},
\code{undefined_representation}, or \code{unavailable_fit}; the last has
\code{NA} estimates and \code{NA} convergence. A defined value does not certify
convergence or statistical identification. Unused levels are retained in metadata
without producing rows for unobserved groups. Empty times return a typed zero-row
table, retaining metadata and validating the fit.

Grouped non-convergence produces one warning identifying the affected groups,
including for empty times. Unavailable fits and conventional \code{NA}
values do not produce additional warnings.

}

\subsection{Conditional evaluation}{
Conditional evaluation applies the marginal method separately at each available
target. Target order, time order and repetitions are preserved. A
\code{no_local_weight} target retains its rows with \code{NA} estimates and
\code{value_status = "unavailable_fit"}. This differs from an available
adjustment with an \code{undefined_representation} value. One warning
identifies non-converged target positions, including for empty times.
The marginal method supplies the pointwise identification bounds and their
semantics. No separate identification indicator is computed. No interpolation
between targets or prediction at new covariate values is performed.
}
}
\value{
Results inherit from \code{data.frame} with print class
\code{survic_functional}. Printing only changes the display. The full table
and its metadata remain accessible through ordinary data-frame operations.
See \code{\link{print.survic_functional}} for the compact and detailed views.


A data frame with columns \code{time} and \code{survival} for \code{step} or
\code{linear}, or \code{time}, \code{lower} and \code{upper} for \code{bounds}.
Marginal results also retain the requested \code{type} as an attribute. Times are returned as plain numeric values. A missing conventional value means
that the specified convention does not determine survival there.

Grouped results are data frames with \code{group_id}, \code{time_index},
\code{time}, \code{status}, \code{converged}, \code{value_status}, and
\code{survival} for step/linear or \code{lower}, \code{upper} for bounds.
Attributes \code{type}, \code{groups}, \code{group_levels}, and
\code{time_origin} retain evaluation/group metadata. A NULL origin attribute is
absent under base R conventions; querying it still returns NULL.

Conditional results replace \code{group_id} with \code{at_index} and
\code{at}. Attributes \code{type}, \code{time_origin}, \code{targets} and
\code{diagnostics} store the representation, origin, original target records
and marginal fit diagnostics in target order. The diagnostics list has a
\code{NULL} entry for each unavailable fit. The compact print view shows
\code{at_index} and \code{at}. Non-identity subsetting and row binding use
the existing \code{survic_functional} metadata policy.
}
\seealso{
\code{\link{turnbull}}, \code{\link{turnbull_by}},
\code{\link{turnbull_cond}}, \code{\link{rmst}},
\code{\link{SurvIC-package}}
}
\examples{
fit <- turnbull(c(1, 4), c(3, 7))
surv_at(fit, c(1, 2, 3, 5, 7), "bounds")
surv_at(fit, c(1, 2, 3, 5, 7), "linear")
d <- data.frame(L = c(1, 4, 2, 8), R = c(3, 6, 2, Inf),
                g = factor(c("A", "A", "B", "B")))
grouped <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
surv_at(grouped, c(8, 2, 8), "bounds")
local_fit <- turnbull_cond(c(0, 4, 8), c(2, 6, Inf),
                             x = c(0, 4, 4), at = c(4, 0), bandwidth = 0.5)
surv_at(local_fit, c(5, 9, 5), "bounds")
}
