\name{plot.survic_turnbull_grouped}
\alias{plot.survic_turnbull_grouped}
\title{Plot grouped Turnbull survival representations}
\description{
Draw group-specific survival representations on common axes using base graphics,
the marginal plotting geometry and \code{\link{surv_at}}, with \eqn{S(t)=P(T>t)}.
}
\usage{
\method{plot}{survic_turnbull_grouped}(x,
  type = c("step", "linear", "bounds"),
  xlim = NULL, ylim = c(0, 1.05), xlab = "Time",
  ylab = "Survival probability", main = NULL,
  col = NULL, lty = NULL, lwd = 1,
  legend = "topright", legend_cex = .8, ..., sub = NULL, show_points = FALSE,
  shade = FALSE, add = FALSE)
}
\arguments{
\item{x}{A \code{survic_turnbull_grouped} fit from \code{\link{turnbull_by}}.}
\item{type}{Representation: \code{"step"}, \code{"linear"}, or \code{"bounds"}.}
\item{xlim}{Common finite increasing time limits; NULL selects a window from finite
endpoints of positive-mass regions in available groups and the time origin.}
\item{ylim}{Common finite increasing vertical limits. The default
\code{c(0, 1.05)} leaves space above survival 1, with ticks from 0 to 1.}
\item{xlab,ylab,main}{Character axis labels and title, or NULL.}
\item{col}{NULL for a Dark 3 palette, one colour, or one per observed group,
including unavailable groups, in \code{x$groups} order.}
\item{lty}{Step/linear: NULL, one line type, or one per observed group.
Bounds: NULL, a shared lower/upper pair, or a matrix with one row per observed
group and two columns (lower, upper). Each bounds pair must differ. Types are
1:6 or their standard names. Defaults cycle through these types.}
\item{lwd}{Positive finite line widths: one or one per observed group.}
\item{legend}{A base-graphics legend position, TRUE for \code{"topright"}, or FALSE.}
\item{legend_cex}{Positive finite legend text size.}
\item{sub}{Optional character subtitle, NULL by default; must be named.}
\item{show_points}{Logical; display endpoint inclusion markers, not censoring marks. FALSE by default; must be named.}
\item{shade}{Logical. Fill between identification limits where both limits
are defined. Requires \code{type = "bounds"}. Shading represents identification
conditional on the fitted regions and masses, rather than a confidence region.}
\item{add}{Logical. Add curves or identification regions to the current
SurvIC Turnbull plot. Reuses that plot's limits. If supplied, limits must
match. Keep the existing SurvIC panel active; a new plot requires
\code{add = FALSE}.}
\item{...}{The marginal method's named graphical options: \code{axes},
\code{frame.plot}, \code{cex.axis}, \code{cex.lab}, \code{cex.main},
\code{font.axis}, \code{font.lab}, \code{font.main}, \code{las}, \code{bty}.
Unknown, unnamed and duplicate options are rejected.}
}
\details{
Automatic limits use the time origin, when specified, and finite relevant endpoints, without axis expansion. Otherwise the finite endpoint range is used. A single anchor receives a finite graphical fallback; explicit limits are required if no increasing window can be represented. Ticks use readable values inside the window. Titles, subtitles and symbols are absent by default. Symbols, when requested, distinguish actual values from excluded limits; they are not censoring marks.

Groups retain their own support and time partition. Open circles indicate
excluded limits; filled circles indicate evaluated endpoint values. No segments
cross undefined intervals or jumps. There is no refitting, normalization or
reweighting. All probabilities come from \code{surv_at()}.

Bounds are pointwise conditional on
each group's fitted regions and masses, not confidence intervals or bounds over
all NPMLE solutions. Each group has separate lower/upper legend entries.

Labels use category values; multiple covariates use escaped, quoted names and values. Internal IDs are appended only to disambiguate repeated labels.
Groups without positive weights have no curve and NULL plotting results;
they remain identified in the legend.
Unused factor levels create no curves. Non-converged groups are drawn with one
aggregated convergence warning. Other warnings from the current plotting
call retain group context.

The automatic finite window is a display choice, not an alteration of infinite
support or an extrapolation. Numerically unresolved intervals are omitted with
a warning, as in the marginal method. No persistent \code{par()} settings change.
Styles are positional; names do not select groups. Line types repeat beyond six
representative curves or three default bounds pairs; colours distinguish groups.
Large legends can obscure curves: resize the device, change position/size, or
hide the legend and use the returned label table. Group selection, external
overlays, log axes and inference are not provided.
}
\value{
Invisibly, an unclassed list containing \code{type}, \code{xlim}, \code{ylim},
\code{groups}, \code{group_levels}, \code{styles}, \code{legend}, \code{plots},
\code{converged}, and \code{display}. The top-level \code{display} records ticks,
axis labels, titles and marker visibility for the common plot.
The group-ID-named \code{plots} list contains complete
marginal plotting results on the common window, or NULL for unavailable groups.
Each available result includes evaluations, segments, points, undefined
intervals, its own \code{display}, and a \code{jumps} table
(\code{curve}, \code{time}, \code{from}, \code{to}). Its rows specify vertical
connectors drawn at step discontinuities. The endpoints describe the change
from the left limit to the value at that time. The connecting line is a
drawing convention and supplies no additional survival values.
Values are not rounded. The \code{styles} table maps groups and
curves to \code{col}, \code{lty}, \code{lwd}; the \code{legend} table also contains
labels and records unavailable groups with line type zero. It is returned even
when hidden. The named convergence vector has NA for unavailable groups.
}
\seealso{\code{\link{plot.survic_turnbull}}, \code{\link{surv_at}}}
\examples{
d <- data.frame(L = c(1, 4, 2, 8), R = c(3, 6, 2, Inf),
                arm = c("A", "A", "B", "B"))
fit <- turnbull_by(survival::Surv(L, R, type = "interval2") ~ arm, d)
plot(fit)
plot(fit, type = "linear", col = c("navy", "firebrick"))
geometry <- plot(fit, type = "bounds", xlim = c(0, 10),
                 legend = "bottomleft")
print(geometry$legend$label)
}
