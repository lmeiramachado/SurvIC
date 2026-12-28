\name{rmst.survic_turnbull_grouped}
\alias{rmst.survic_turnbull_grouped}
\title{Restricted survival areas for grouped Turnbull fits}
\description{
Evaluates each available fit using the marginal \code{\link{rmst}} method,
without refitting.
}
\usage{
\method{rmst}{survic_turnbull_grouped}(object, tau,
  type = "step", start = NULL, ...)
}
\arguments{
\item{object}{A \code{survic_turnbull_grouped} object.}
\item{tau}{Finite plain numeric horizons on the original time scale. Order,
names, repetitions and empty queries are retained.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{start}{NULL resolves to each available marginal's origin, or zero.
A finite numeric scalar specifies a common window start.}
\item{...}{Unknown arguments are rejected without evaluation.}
}
\details{
An admissible step value can equal the upper identification limit. This reflects the chosen convention and gives it no statistical preference.

The integral is over start to tau, not conditional on survival to start.
Bounds condition on each group's supplied regions and masses; they are not
confidence intervals or bounds over all NPMLEs. All marginal policies for
identification, attainability, undefined representations and numerical range
limitations apply unchanged. No support, mass or fitted object is modified.

Distinct marginal origins are allowed. Each available fit and the grouped
object are checked for consistency, allowing the group origins to differ.
Evaluations use the original fits.
The estimator \code{\link{turnbull_by}} itself still accepts a common origin.
Horizons below any available group's effective start produce a contextual error.

Unavailable groups retain their original status, NA start, estimates and logical
diagnostics, and \code{value_status = "unavailable_fit"}. No zero area is
invented, even at a zero window. Empty queries retain metadata and validate
every available marginal. Unused factor levels do not create fictitious groups.

Known window-area, non-convergence and numerical warnings are combined into one
warning identifying the groups. Other warnings and errors preserve their
condition class and payload with group context. The method reports warnings
from the current evaluation. Existing summaries are unchanged.
}
\value{
Results inherit from \code{data.frame} with print class
\code{survic_functional}. Printing only changes the display. The full table
and its metadata remain accessible through ordinary data-frame operations.
See \code{\link{print.survic_functional}} for the compact and detailed views.


A data frame with \code{group_id}, \code{tau_index}, \code{tau},
\code{start}, \code{lower}, \code{upper}, \code{lower_attainable},
\code{upper_attainable}, \code{identified}, \code{rmst}, \code{status},
\code{converged}, and \code{value_status}. Rows follow stored group order,
then the original horizon order. All available marginal columns are copied
without rounding, normalization or truncation.

Attributes: \code{type}, \code{definition}, \code{conditioning},
\code{tau_names}, \code{groups}, \code{group_levels}, and container
\code{time_origin}. NULL attributes are absent in base R.
\code{diagnostics} is a named list of unchanged marginal diagnostic lists.
\code{marginal_metadata} stores every other marginal attribute except names,
row.names and class, including interpretation and actual origin when declared.
Both lists contain NULL for unavailable fits.
\code{effective_start} is a named numeric vector with resolved starts, retained
even for empty queries; unavailable entries are NA. The container's origin is
not substituted for an available marginal's own origin. Region IDs and numerical
issue positions are local to their group. Full fits are not duplicated.
}
\seealso{
\code{\link{rmst}}, \code{\link{rmst.survic_turnbull_cond}},
\code{\link{turnbull_by}}
}
\examples{
d <- data.frame(L = c(0, 3, 10, 15), R = c(1, 4, 12, 18),
                g = c("A", "A", "B", "B"))
fit <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ g, d)
print(rmst(fit, c(2, 8, 20)))
print(rmst(fit, c(8, 20), type = "bounds"))
}
