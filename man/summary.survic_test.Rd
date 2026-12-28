\name{summary.survic_test}
\alias{summary.survic_test}
\alias{print.survic_test}
\alias{print.summary_survic_test}
\title{Summarize an interval-censored survival comparison}
\description{
Report the formula, sample and group sizes, statistic and calibration
from a \code{\link{survic_test}} result, including available group score sums.
A certified interval for the p-value is displayed using the fractions
from the permutation counts when available.
}
\usage{
\method{summary}{survic_test}(object, ...)

\method{print}{survic_test}(x, digits = 5L, ...)

\method{print}{summary_survic_test}(x, digits = 5L, ...)
}
\arguments{
\item{object}{A result from \code{\link{survic_test}}.}
\item{x}{A test result or its summary, as appropriate.}
\item{digits}{Maximum decimal places in printed values. Small nonzero values
    may use scientific notation. Stored numeric results retain their precision.}
\item{...}{Additional arguments are currently unsupported.}
}
\value{
The summary is a list of class \code{"summary_survic_test"} with the test
and calibration names, formula text, observation and group counts,
group table, statistic, p-value, and calibration and certification
diagnostics. The full result retains the individual scores, Turnbull
regions and pooled fit. Both print methods return their input invisibly. Summary and printing use
the stored results without refitting the pooled distribution or drawing
permutations. If the pooled fit reaches its iteration limit, printing
reports the limit and states whether the p-value or certified bounds
are available. Inspect the certification and calibration fields when a
point p-value is missing.
}
\seealso{\code{\link{survic_test}}, \code{\link{summary.survic_pairwise}}}
\examples{
toy <- data.frame(
  left = c(0, 0, 1, 2, 2, 3),
  right = c(1, 2, 3, 4, 5, Inf),
  group = factor(rep(c("A", "B"), each = 3))
)
model <- survival::Surv(left, right, type = "interval2") ~ group
test <- survic_test(model, toy, calibration = "exact")
result <- summary(test)
print(result)
result$certification
}
