\name{summary.survic_pairwise}
\alias{summary.survic_pairwise}
\alias{print.survic_pairwise}
\alias{print.summary_survic_pairwise}
\title{Summarize pairwise survival comparisons}
\description{
Display a compact table of pairwise comparisons and retain all p-value
and certification details in the summary table.
}
\usage{
\method{summary}{survic_pairwise}(object, ...)

\method{print}{survic_pairwise}(x, digits = 5L, ...)

\method{print}{summary_survic_pairwise}(x, digits = 5L, ...)
}
\arguments{
\item{object}{A result from \code{\link{survic_pairwise}}.}
\item{x}{A pairwise result or its summary, as appropriate.}
\item{digits}{Maximum decimal places in printed values. Small nonzero values
    may use scientific notation. Stored numeric results retain their precision.}
\item{...}{Additional arguments are currently unsupported.}
}
\value{
A list of class \code{"summary_survic_pairwise"} with method and formula
information, the family size and the full comparison table.
\code{certification} describes the raw p-value. \code{p.lower} and
\code{p.upper} hold its numerical certificate bounds when available.
\code{p.adjusted.lower} and \code{p.adjusted.upper} are the corresponding
adjusted bounds where supported. \code{adjustment_basis} indicates whether
a point adjustment uses certified points or has uncertified or missing
inputs. The table also gives the test's status, fit convergence, actual
permutation count and per-pair Monte Carlo seed when available.
Summary and printing reuse the stored pairwise fits and multiplicity
adjustments. A missing adjusted value or limit retains its meaning from
the result table and its diagnostic fields. Printing identifies pooled
fits that reach their iteration limit by pair and distinguishes results
that remain available from unavailable p-values. The calibration label
and the certification column identify Monte Carlo estimates separately
from approximate enumeration without a numerical certificate.
Both print methods return their input invisibly.
}
\seealso{\code{\link{survic_pairwise}}, \code{\link{summary.survic_test}}}
\examples{
toy <- data.frame(
  left = c(0, 0, 1, 2, 2, 3),
  right = c(1, 2, 3, 4, 5, Inf),
  group = factor(rep(c("A", "B"), each = 3))
)
model <- survival::Surv(left, right, type = "interval2") ~ group
test <- survic_pairwise(model, toy, calibration = "exact")
result <- summary(test)
print(result)
result$table[c("certification", "p.lower", "p.upper")]
}
