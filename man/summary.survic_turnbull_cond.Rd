\name{summary.survic_turnbull_cond}
\alias{print.survic_turnbull_cond}
\alias{summary.survic_turnbull_cond}
\alias{print.summary_survic_turnbull_cond}
\title{Summarize and print conditional Turnbull fits}
\description{
Summarize conditional fits from \code{\link{turnbull_cond}}
and inspect individual targets using the marginal display conventions.
}
\usage{
\method{print}{survic_turnbull_cond}(x, digits = 5L, ..., details = FALSE,
  max_targets = 20L)

\method{summary}{survic_turnbull_cond}(object, ..., digits = 5L,
  show_all = FALSE, details = FALSE, at_index = NULL)

\method{print}{summary_survic_turnbull_cond}(x, digits = 5L, max_regions = Inf,
  ..., show_all = FALSE, details = FALSE, at_index = NULL, max_targets = 20L)
}
\arguments{
\item{x, object}{A \code{survic_turnbull_cond} fit returned by
\code{\link{turnbull_cond}}, or its summary for the summary print method.}
\item{digits}{Decimal places for displayed masses (0 to 22). Accepted by
the direct fit printer for consistency with the marginal interface.}
\item{details}{Add the stored computational diagnostics to the display.}
\item{max_targets}{Maximum number of rows in the overview table. Use
\code{Inf} for all targets.}
\item{at_index}{Position of a single target to display in detail.
\code{NULL} prints the overview.}
\item{show_all}{Include masses that round to zero in the region display.}
\item{max_regions}{Limit on the number of eligible regions printed for the
selected target, a positive whole number or \code{Inf}.}
\item{...}{Unused arguments are rejected without evaluation.}
}
\details{
Both requested and used bandwidths are shown when they differ.
The compact table shows local and effective sample sizes and convergence
status. Use \code{details = TRUE} to show target indices, iterations and
numerical diagnostics.
The fit overview includes the kernel, requested and effective bandwidths,
observation count, and target statuses. A target without positive local
weights is identified by \code{no_local_weight}. The summary overview also
includes effective sample sizes, iteration counts, KKT residuals and region
counts. Effective sample size describes the concentration of local weights.
The first 20 targets are printed by default, preserving their order
and any repeated values.

With an explicit \code{at_index}, the summary printer displays the selected
target's regions and masses using the marginal rules for rounding and omitting
small masses. \code{show_all = TRUE} displays masses that round to zero.
Use \code{max_regions} to limit the selected region display. Display options
affect only the printed output. No fit is recalculated.

Summary creation emits one warning if convergence was not confirmed for one or
more targets. The print methods identify this state in the output and do not
repeat the warning.
}
\value{
Summary returns a visible \code{summary_survic_turnbull_cond} list with a
complete \code{table}, the original \code{diagnostics}, and marginal
\code{summaries} in target order. Unavailable targets have a \code{NULL}
marginal summary. Print methods return their input invisibly.
}
\seealso{\code{\link{summary.survic_turnbull}}, \code{\link{summary.survic_turnbull_grouped}}}
\examples{
age <- c(40, 42, 45, 48)
fit <- SurvIC::turnbull_cond(1:4, 1:4, x = age, at = c(42, 47, 42), bandwidth = 4)
print(fit)
print(summary(fit))
print(summary(fit, at_index = 2L))
}
