\name{plot.survic_turnbull}
\alias{plot.survic_turnbull}
\title{Plot a fitted Turnbull survival representation}
\description{
Draw conventional survival representatives or pointwise bounds using
\code{\link{surv_at}}, with survival defined as \eqn{P(T>t)}.
}
\usage{
\method{plot}{survic_turnbull}(x, type = c("step", "linear", "bounds"),
  xlim = NULL, ylim = c(0, 1.05), xlab = "Time",
  ylab = "Survival probability", main = NULL,
  col = "black", lty = NULL, lwd = 1, ..., sub = NULL, show_points = FALSE,
  shade = FALSE, add = FALSE)
}
\arguments{
\item{x}{A \code{survic_turnbull} fit from \code{\link{turnbull}}.}
\item{type}{Representation: \code{"step"}, \code{"linear"}, or \code{"bounds"}.}
\item{xlim}{Finite increasing time limits, or NULL for an automatic window.}
\item{ylim}{Finite increasing vertical limits. The default \code{c(0, 1.05)}
leaves space above survival 1, with ticks from 0 to 1.}
\item{xlab,ylab}{Character axis labels, or NULL.}
\item{main}{Optional character plot title.}
\item{col,lty,lwd}{Curve colours, line types and positive line widths. Use one
value, or two for lower/upper bounds. NULL \code{lty} selects solid/dashed bounds.
Line types are 1 through 6 or their names.}
\item{sub}{Optional character subtitle, NULL by default; must be named.}
\item{show_points}{Logical; display endpoint inclusion markers, not censoring marks. FALSE by default; must be named.}
\item{shade}{Logical. Fill between identification limits where both limits
are defined. Requires \code{type = "bounds"}. Shading represents identification
conditional on the fitted regions and masses, rather than a confidence region.}
\item{add}{Logical. Add curves or identification regions to the current
SurvIC Turnbull plot. Reuses that plot's limits. If supplied, limits must
match. Keep the existing SurvIC panel active; a new plot requires
\code{add = FALSE}.}
\item{...}{Named graphical options: \code{axes}, \code{frame.plot}, \code{cex.axis},
\code{cex.lab}, \code{cex.main}, \code{font.axis}, \code{font.lab},
\code{font.main}, \code{las}, \code{bty}. Other options are rejected.}
}
\details{
Automatic limits use the time origin, when specified, and finite relevant endpoints, without axis expansion. Otherwise the finite endpoint range is used. A single anchor receives a finite graphical fallback; explicit limits are required if no increasing window can be represented. Ticks use readable values inside the window. Titles, subtitles and symbols are absent by default. Symbols, when requested, distinguish actual values from excluded limits; they are not censoring marks.

Step and linear are conventional representatives, not uniquely identified
survival curves. Bounds are conditional on the supplied regions and masses,
not confidence intervals or bounds over every NPMLE. Shading is optional.
Open circles denote excluded one-sided limits; filled circles denote actual
endpoint values. Step jumps have vertical connectors; no segments cross
undefined intervals. Zero masses do not create gaps.

Finite endpoints partition the window. Constant pieces use interior evaluations;
affine pieces use endpoint evaluations or extrapolated interior evaluations at
point-mass jumps. Unresolvable floating-point cells are omitted with a warning.
Drawing coordinates are changed linearly to avoid graphics-device overflow;
axes and results retain original units. The automatic window is not a statistical
replacement for infinite support endpoints. A non-converged fit produces one
convergence warning. No probabilities are normalized or clipped.
Only a single fit on linear axes is supported. No groups, confidence bands,
overlay, censoring marks or logarithmic scales are implemented.
}
\value{
The additional \code{display} component records ticks, labels, titles and marker visibility. Marginal results also contain \code{jumps} (curve, time, from, to), vertical drawing connectors for step discontinuities, not intermediate survival values.

Invisibly, an unclassed list: \code{type}, \code{xlim}, \code{ylim},
\code{evaluations} (unaltered \code{surv_at} result),
\code{segments} (\code{curve, x0, x1, y0, y1, left_closed, right_closed}),
\code{points} (\code{curve, time, value, closed}),
\code{undefined_intervals} (\code{curve, left, right, reason}), and
\code{converged}. Segment endpoints are one-sided limits. Omission reasons
distinguish \code{undefined_representation} from \code{numerical_resolution}.
}
\seealso{\code{\link{surv_at}}, \code{\link{turnbull}}}
\examples{
fit <- turnbull(c(1, 4), c(3, 7))
plot(fit)
plot(fit, type = "linear")
geometry <- plot(fit, type = "bounds")
print(geometry$evaluations)
}
