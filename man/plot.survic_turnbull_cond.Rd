\name{plot.survic_turnbull_cond}
\alias{plot.survic_turnbull_cond}
\title{Plot conditional Turnbull survival representations}
\description{
Overlay local Turnbull survival curves on a common time window.
}
\usage{
\method{plot}{survic_turnbull_cond}(x, type = c("step", "linear", "bounds"),
  xlim = NULL, ylim = c(0, 1.05), xlab = "Time", ylab = "Survival probability",
  main = NULL, col = NULL, lty = NULL, lwd = 1, legend = "topright",
  legend_cex = .8, ..., sub = NULL, show_points = FALSE,
  shade = FALSE, add = FALSE)
}
\arguments{
\item{x}{A \code{survic_turnbull_cond} fit returned by \code{\link{turnbull_cond}}.}
\item{type}{\code{"step"} (default), \code{"linear"}, or \code{"bounds"}.}
\item{xlim, ylim}{Common finite increasing axis limits. The default time
window uses finite endpoints of positive-mass regions and the known origin.
The default vertical range leaves space above survival 1.}
\item{xlab, ylab, main}{Character axis labels and optional title.}
\item{col, lwd}{A single colour or line width, or one per target, including
unavailable targets in the input order. NULL colours use Dark 3.}
\item{lty}{For step/linear, one line type or one per target. For bounds,
use a lower/upper pair or a target-by-two matrix of distinct pairs.
Types 1 through 6 and their standard names are accepted. The default
bounds pair is solid lower and dashed upper.}
\item{legend}{A base-graphics legend position or TRUE/FALSE.}
\item{legend_cex}{Positive finite legend text size.}
\item{...}{The same named graphical options as
\code{\link{plot.survic_turnbull_grouped}}.}
\item{sub}{Optional subtitle, passed by name.}
\item{show_points}{Show endpoint inclusion markers, passed by name.}
\item{shade}{Logical. Fill between identification limits where both limits
are defined. Requires \code{type = "bounds"}. Shading represents identification
conditional on the fitted regions and masses, rather than a confidence region.}
\item{add}{Logical. Add curves or identification regions to the current
SurvIC Turnbull plot. Reuses that plot's limits. If supplied, limits must
match. Keep the existing SurvIC panel active; a new plot requires
\code{add = FALSE}.}
}
\details{
Each available target uses the unchanged marginal geometry. Undefined
pieces remain gaps. Bounds are pointwise identification limits conditional
on the fitted regions and masses with optional shading. Unavailable
targets appear in the legend without a curve. Targets with identical
values, geometry and style share a legend entry and retain all indices
in its \code{at_indices} list column. If all available targets share a
lower/upper line-type pair, a single guide distinguishes those limits.
}
\value{
Invisibly, a list containing the common limits, original \code{targets},
\code{styles}, \code{legend}, marginal \code{plots} keyed by target index
(NULL for unavailable targets), \code{converged}, and \code{display}.
The top-level \code{display} records ticks, axis labels, titles and marker
visibility for the common plot. Each available \code{plots} entry retains
its complete marginal plotting result, including its own \code{display}
and a \code{jumps} table (\code{curve}, \code{time}, \code{from}, \code{to}).
Its rows specify vertical connectors drawn at step discontinuities, from
the left limit to the value at that time. The connecting line is a drawing
convention and supplies no additional survival values.
}
\seealso{\code{\link{plot.survic_turnbull}}, \code{\link{plot.survic_turnbull_grouped}}}
\examples{
nodes <- c(2, 2, 5, 5, 8, 8)
fit <- SurvIC::turnbull_cond(c(4, 10, 3, 7, 1, 5), c(5, Inf, 4, 8, 2, 6),
  x = nodes, at = c(2, 5, 8, 2), bandwidth = 1, time_origin = 0)
plot(fit)
plot(fit, type = "linear", xlim = c(0, 12))
geometry <- plot(fit, type = "bounds", xlim = c(0, 12))
print(geometry$legend[c("label", "at_indices")])
}
