\name{rmst.survic_turnbull_cond}
\alias{rmst.survic_turnbull_cond}
\title{Restricted survival areas for conditional Turnbull fits}
\description{
Evaluate restricted survival areas separately for each local fit, using the
marginal \code{\link{rmst}} method.
}
\usage{
\method{rmst}{survic_turnbull_cond}(object, tau, type = "step", start = NULL, ...)
}
\arguments{
\item{object}{A \code{survic_turnbull_cond} fit returned by \code{\link{turnbull_cond}}.}
\item{tau}{Finite numeric horizons on the original time scale. Order, names,
repetitions and empty queries are preserved.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{start}{NULL uses each available marginal fit's origin or zero.
A finite numeric scalar sets a common window start.}
\item{...}{Unknown arguments are rejected without evaluation.}
}
\details{
Horizons must be at or after each available target's effective start.
The marginal interpretation is \code{window_area} when any positive-mass
support permits failure before start and \code{restricted_lifetime} otherwise.
Both refer to the integral of survival from start to the horizon.

Bounds, attainability, identification, undefined representations and
numerical diagnostics are retained without rounding. A finite horizon can
produce a bound that cannot be represented in double precision. In that case
the marginal missing value and its diagnostic are retained. Unavailable
targets keep \code{no_local_weight}, with NA start and estimates and
\code{value_status = "unavailable_fit"}. Known marginal warnings are
aggregated by target position. No fit is recomputed.
}
\value{
A \code{survic_functional} table with \code{at_index}, \code{at} and all
marginal columns in target and horizon order. Original target records and
marginal diagnostics are in \code{targets} and \code{diagnostics}.
\code{marginal_metadata} retains the other marginal evaluation attributes,
including the interpretation and any declared origin. Both lists have NULL
entries for unavailable fits. \code{effective_start} lists the resolved starts,
including for empty queries, with NA for unavailable targets. Original horizon
names are in \code{tau_names}.
}
\seealso{
\code{\link{rmst}}, \code{\link{rmst.survic_turnbull_grouped}},
\code{\link{print.survic_functional}}
}
\examples{
fit <- SurvIC::turnbull_cond(c(2, 4), c(3, Inf), x = c(0, 4),
                           at = c(4, 0, 4), bandwidth = 0.5, time_origin = 2)
rmst(fit, c(6, 3, 6))
rmst(fit, c(6, 3), type = "bounds")
}
