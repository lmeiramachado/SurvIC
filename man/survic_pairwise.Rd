\name{survic_pairwise}
\alias{survic_pairwise}
\title{Compare interval-censored survival between pairs of groups}
\description{
Refit a pooled Turnbull NPMLE for each observed pair and compare the
event-time distributions using \code{\link{survic_test}}.

The Holm (1979) and Benjamini and Hochberg (1995) procedures control
different error rates under their respective conditions.
}
\usage{
survic_pairwise(formula, data, method = "logrank", p.adjust.method = "holm",
  calibration = c("permutation", "exact"), n_perm = 9999L, seed = NULL,
  time_origin = NULL, tol = 1e-8, maxit = 10000L,
  representation = c("auto", "dense", "sparse"), na.action = stats::na.omit)
}
\arguments{
\item{formula}{A two-sided formula, such as
\code{survival::Surv(left, right, type = "interval2") ~ group}. The right-hand
side names a single factor, character or logical column in \code{data}.}
\item{data}{A data frame with one row per subject. The response and group
must be aligned with these rows. Invalid intervals
give errors. Unused factor levels are ignored.}
\item{method}{\code{"logrank"} (default), \code{"wilcoxon"} or \code{"omnibus"}.
See \code{\link{survic_test}} for definitions and assumptions.}
\item{p.adjust.method}{Multiplicity adjustment. One of \code{"holm"} (default),
\code{"bonferroni"}, \code{"BH"} (Benjamini--Hochberg), or \code{"none"}.}
\item{calibration}{\code{"permutation"} samples assignments by Monte Carlo.
\code{"exact"} requests permutation enumeration for each pair, subject to
the limits documented in \code{\link{survic_test}}.}
\item{n_perm}{Positive integer number of Monte Carlo permutations per pair.}
\item{seed}{Optional integer seed for Monte Carlo sampling. The previous
RNG state is restored on exit after seeded sampling, including the
absence of \code{.Random.seed}. The sample RNG must use
the \code{"Rejection"} method. Use \code{seed = NULL} with the
\code{"Box-Muller"} or a user-supplied RNG kind.}
\item{time_origin}{Optional finite, known lower bound on event time.
\code{NULL} leaves the lower bound unspecified. See \code{\link{turnbull}}.}
\item{tol}{Tolerance for the pooled Turnbull fit's Karush--Kuhn--Tucker
(KKT) residual.
It must be strictly between zero and one.}
\item{maxit}{Maximum number of EM updates per pooled fit.}
\item{representation}{Incidence matrix storage, \code{"auto"}, \code{"dense"} or
\code{"sparse"}. Sparse storage requires the optional package Matrix.}
\item{na.action}{Missing-data action, either \code{stats::na.omit}
(the default) or \code{stats::na.fail}. The function names \code{"na.omit"}
and \code{"na.fail"} are also accepted.}
}
\details{
A grouping term may name a categorical column or explicitly convert one data
column using \code{factor()} or \code{as.factor()}. The same grouping restrictions
apply after the conversion. Arbitrary expressions and interactions are unsupported.
\subsection{Analysis sample}{
The default uses complete cases for the response and any covariates,
grouping columns or weights that this fit uses. Other columns are ignored
for missing-data selection. One unbounded endpoint in an interval response
can be written as \code{NA} or the corresponding infinity and retains its
censoring meaning. A row is omitted if the response is encoded as missing.
Invalid observed intervals and infinite or invalid covariates are errors.
The \code{analysis_sample} attribute, present after omission, records the
original sample size, retained positions and excluded positions and IDs.
The \code{na.action} attribute identifies omitted rows.
The eligible sample is determined once, before forming pairs.
Group sizes, pair row positions and the adjustment family follow that
selection. A family requires at least two groups with eligible observations.
Complete-case analysis can be biased depending on the mechanism causing missingness.
}

The response is evaluated once on the original data. Each comparison
subsets this response in the original row order and refits the pooled
Turnbull NPMLE for that pair using \code{\link{survic_test}}. Every observed
pair belongs to the adjustment family, including pairs with missing
p-values. Within-pair permutation validity requires exchangeability
under the pair's null. Holm and Bonferroni allow dependence between valid
p-values. BH targets the false discovery rate under independence or
suitable positive dependence, which is not established by sharing subjects
between comparisons.

Any point p-values returned by the pair tests are adjusted by
\code{\link[stats]{p.adjust}} with the full family size. The adjusted points
may depend on approximations or missing values. Numerical certificate bounds
are propagated for Holm and Bonferroni, or retained with \code{"none"}.
For Holm, uncertified inputs are assigned the full range \eqn{[0, 1]} for this
calculation. Reported bounds apply to rows with a raw certificate.
Adjusted bounds for BH are left missing because this implementation
does not certify their propagation. Monte Carlo intervals and numerical
certificate bounds describe different sources of uncertainty.
If a pooled EM fit reaches \code{maxit} without convergence, printing names
the affected pair, reports the limit and states whether a p-value or
certified bounds are still available. Other pairs retain their results.
When a fit prevents a result, increasing \code{maxit} allows more EM
updates. Monte Carlo calibration yields approximate p-values when available.

For permutation calibration, the same explicit \code{seed} is supplied to
each pair. With fixed inputs a pair is reproducible in isolation.
The caller's RNG state is restored when a seed is supplied.
With \code{seed = NULL}, draws use the current RNG stream in pair order.
Exact enumeration does not draw permutations at random.
}
\value{
An object of class \code{"survic_pairwise"} with the call, formula text,
observed groups, method, calibration, adjustment method, requested seed,
and a \code{table} with one row per pair. Its \code{tests} list retains
the complete \code{\link{survic_test}} results in the same order. If a pair
exceeds the exact enumeration budget and the test stops, the list entry
contains the corresponding error condition and the p-values are missing.
The \code{rows} list gives the original data row positions for each pair.
If exact omnibus certification exceeds the budget, the entry retains the
omnibus result and its diagnostic reason. In both over-budget cases the
observed pair remains a member of the multiplicity adjustment family.
See \code{\link{summary.survic_pairwise}} for table and display details.
}
\references{
Holm, S. (1979). A simple sequentially rejective multiple test procedure.
\emph{Scandinavian Journal of Statistics}, 6(2), 65--70.
\href{https://www.jstor.org/stable/4615733}{JSTOR stable record}.

Benjamini, Y., and Hochberg, Y. (1995). Controlling the false discovery rate:
A practical and powerful approach to multiple testing.
\emph{Journal of the Royal Statistical Society: Series B (Methodological)},
57(1), 289--300. \doi{10.1111/j.2517-6161.1995.tb02031.x}.
}
\seealso{
\code{\link{survic_test}}, \code{\link{summary.survic_pairwise}},
\code{\link[stats]{p.adjust}}
}
\examples{
d <- data.frame(left = c(0, 1, 0, 2, 1, 2),
                right = c(1, 2, 1, Inf, 2, 3),
                group = rep(c("A", "B", "C"), each = 2))
f <- survival::Surv(left, right, type = "interval2") ~ group
pw <- survic_pairwise(f, d, calibration = "exact")
print(pw)
print(summary(pw)$table[c("group1", "group2", "p.value", "p.adjusted")])
}
