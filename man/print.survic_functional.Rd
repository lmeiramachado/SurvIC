\name{print.survic_functional}
\alias{print.survic_functional}
\alias{[.survic_functional}
\alias{rbind.survic_functional}
\title{Print survival, quantile and RMST results from Turnbull fits}
\description{
Shows the principal estimates and identification limits for a Turnbull survival
functional. Compact formatting may round the displayed estimates. The
stored values are unchanged.
}
\usage{
\method{print}{survic_functional}(x, ..., digits = 5L, details = FALSE,
  row.names = FALSE, right = TRUE)

\method{[}{survic_functional}(x, i, j, drop)

\method{rbind}{survic_functional}(..., deparse.level = 1)
}
\arguments{
\item{x}{A \code{survic_functional} data frame returned by
\code{\link{surv_at}}, a Turnbull quantile method or \code{\link{rmst}}.}
\item{...}{Arguments passed to the base printer, such as \code{max}, or
inputs and options for base data-frame row binding.}
\item{digits}{Maximum decimal places (default 5, from 0 to 22).
Small nonzero and large values can be printed in scientific notation.
Additional digits are used when needed to distinguish different limits
or query values.}
\item{details}{If TRUE, print all stored columns. Use \code{as.data.frame(x)} to remove the print subclass while
retaining the columns and metadata.}
\item{row.names}{Whether to print row names (default FALSE).}
\item{right}{Whether to right-align character columns (default TRUE).}
\item{i, j}{Row and column selectors, or a column selector in one-index use.}
\item{drop}{Simplify the result according to the base data-frame rules.}
\item{deparse.level}{Forwarded to the base row-binding method.}
}
\details{
The compact table reports the requested conventional value or the identification
limits. Distinct near-equal endpoints use additional scientific digits when
needed. For quantiles and RMST,
\code{identified} is displayed as \code{point} or \code{partial} where known,
independently of whether a conventional estimate exists. Attainability flags
remain in the full table. Conventional survival values alone do not assess
identification. Request \code{type = "bounds"} for pointwise limits.

A note column appears for undefined representations, unavailable fits and
numerically unresolved components. Non-convergence is noted once in the
printed output, naming affected groups where applicable. Printing does not emit
R warnings for these states; evaluation keeps its existing warning behavior.
Group categories are displayed using the saved group metadata where available.

The evaluation metadata describes the entire original query. A selection
that removes, reorders or repeats rows or columns returns a plain
\code{data.frame} without the original statistical attributes. This also
applies to \code{head()} and \code{subset()} when they change the selection.
The columns and row names follow the usual data-frame rules, including
\code{drop}. Retain the original object to consult its full diagnostics.

The class's row-binding method always returns a plain data frame without the
input evaluation attributes. Group IDs and query indices in its columns keep
their original values and can repeat across independent inputs. Put a SurvIC
result first when mixing classes; base R can select its own row-binding method
for a plain first input. Direct use of the base method bypasses this safeguard.
}
\value{Printing invisibly returns its input. Selection returns the usual base
data-frame selection or simplified value, with the subclass and metadata kept
only for a table that retains all original rows and columns in order. Row
binding through this method returns a plain data frame.}
\seealso{
\code{\link{surv_at}}, \code{\link{quantile.survic_turnbull}},
\code{\link{rmst}}, \code{\link{SurvIC-package}}
}
\examples{
fit <- turnbull(c(1, 3), c(2, 5))
z <- rmst(fit, c(2, 4))
print(z)
print(z, digits = 3)
print(z, details = TRUE)
}
