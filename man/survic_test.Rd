\name{survic_test}
\alias{survic_test}
\title{Compare interval-censored survival across groups}
\description{
Test equality of the event-time distributions in two or more groups using
the generalized log-rank test of Sun, the generalized
Wilcoxon--Mann--Whitney test of Fay, or the regional Cramér--von Mises test.

Sun (1996) and Fay (1996) give the first two test statistics. Fay and
Shaw (2010) discuss permutation inference for weighted log-rank scores.
}
\usage{
survic_test(formula, data, method = "logrank", time_origin = NULL,
  calibration = c("permutation", "exact"), n_perm = 9999L, seed = NULL,
  tol = 1e-8, maxit = 10000L, representation = c("auto", "dense", "sparse"),
  na.action = stats::na.omit)
}
\arguments{
\item{formula}{A two-sided formula, such as
\code{survival::Surv(left, right, type = "interval2") ~ group}. The right-hand
side names a single factor, character or logical column in \code{data}.}
\item{data}{A data frame with one row per subject. The response and group
must be aligned with these rows. Invalid intervals
give errors. Unused factor levels are ignored.}
\item{method}{Test to use. \code{"logrank"} (default) selects Sun's test.
\code{"wilcoxon"} selects the generalized Wilcoxon--Mann--Whitney test and
\code{"omnibus"} selects the regional Cramér--von Mises test.}
\item{time_origin}{Optional finite, known lower bound on event time.
\code{NULL} leaves the lower bound unspecified. See \code{\link{turnbull}}.}
\item{calibration}{\code{"permutation"} samples assignments by Monte Carlo.
\code{"exact"} enumerates all assignments that preserve the observed group
sizes, subject to limits of 100,000 assignments and 10,000,000
assignment-by-subject combinations. Above either limit, Sun and Wilcoxon
stop with a \code{survic_permutation_budget} error. Omnibus returns
\code{status = "certification_unavailable"}, \code{p.value = NA}, and
\code{certification$reason = "enumeration_budget"}. Use \code{"permutation"}
for Monte Carlo calibration in larger problems.}
\item{n_perm}{Positive integer number of Monte Carlo permutations.}
\item{seed}{Optional integer seed for Monte Carlo sampling. The previous
RNG state is restored on exit after seeded sampling, including the
absence of \code{.Random.seed}. The sample RNG must use
the \code{"Rejection"} method. Use \code{seed = NULL} with the
\code{"Box-Muller"} or a user-supplied RNG kind.}
\item{tol}{Tolerance for the pooled Turnbull fit's Karush--Kuhn--Tucker
(KKT) residual.
It must be strictly between zero and one.}
\item{maxit}{Maximum number of EM updates for the pooled fit.}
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
Group sizes and permutation counts refer to the eligible
sample. A test requires at least two groups with eligible observations.
Complete-case analysis can be biased depending on the mechanism causing missingness.
}

The response uses interval-censored \code{\link[survival]{Surv}} data from
\pkg{survival}. Each subject has unit weight. The test
computes scores from the pooled Turnbull fit and compares the sums by group.
Interpretation assumes noninformative observation and follow-up. Permutation
validity requires independent subjects and exchangeability of the observed
censoring sets under the null, conditional on group sizes. Inspection
schedules that differ between groups can violate this condition even when
inspection is noninformative within each group. Sun's test can have low power
for crossing survival curves. The Wilcoxon method uses proportional-odds
scores, with greater sensitivity to early differences.

The omnibus test sums, over all but the last pooled Turnbull region,
the squared differences between the group and pooled averages of
conditional cumulative probabilities. The probability for one subject
is the pooled mass in compatible regions up to that region divided by the
total pooled mass compatible with the subject. Squared differences are
weighted by the group size and the pooled mass of the region. The test
is invariant to where mass is placed within each region. Under the
exchangeability condition above, the full permutation test controls the
finite-sample level for this statistic. Inclusion of ties and discrete
permutation tails can make the test conservative. The computed result is
subject to the numerical and calibration distinctions below. General power
and consistency results remain open for some interval censoring designs.

\describe{
\item{Certified exact p-value}{\code{certification$status = "certified"}
indicates a verified point value for the permutation tail. The
calculation includes ties. The reported double represents that value
at floating-point precision.}
\item{Certified inclusive limits}{\code{certification$status = "certified_bounds"}
means the permutation tail is enclosed by \code{certification$p.lower}
and \code{certification$p.upper}. The result can have \code{status = "ok"}
with \code{p.value = NA}. These numerical limits address comparisons that
cannot all be resolved at the fitted optimum.}
\item{Uncertified enumeration}{Sun and Wilcoxon can report an approximate
point value after enumerating assignments at numerically evaluated scores.
Consult \code{certification$status} to distinguish it from a certificate.}
\item{Monte Carlo calibration}{When assignments are sampled, the point
value is \code{(exceedances + 1) / (permutations + 1)}. The 95 percent
Clopper--Pearson interval concerns sampling the tail at the computed fit.
It excludes uncertainty about the optimum, ties, and sampling subjects.}
\item{Unavailable result}{Check \code{status}, \code{certification$reason},
and \code{diagnostics} for causes such as non-convergence, a numerical
score problem, or an exhausted work budget. Missing p-values provide no
test decision.}
}

Sun and regional CvM enumeration can attempt verified bounds if a rational
certificate is unavailable. Wilcoxon uses a separate rational score
certificate. Omnibus attempts mass bounds for at most 16 regions and uses
a limited set of proved identities for exact ties. Its certification paths
have arithmetic and comparison work limits. When neither path succeeds,
\code{p.value} is \code{NA}.
}
\value{
A list with classes \code{"survic_test"} and \code{"list"}. It contains the
call, test and calibration names, statistic, \code{p.value}, result
\code{status}, \code{groups} with group sizes and score sums,
\code{permutations} actually performed, \code{exceedances} and the
\code{certification} and \code{monte_carlo} components. The formula is
also stored as display text in the \code{formula} attribute. The full
result contains the individual \code{scores} in row order, Turnbull
\code{regions}, pooled \code{fit} and \code{diagnostics}.
For omnibus, \code{scores$pattern[i]} indexes the pattern for subject \code{i}.
For each pattern, \code{scores$regions[scores$spans[[k]]]} gives the indices of
its compatible positive-mass regions and \code{scores$probabilities[[k]]}
gives their conditional probabilities. These and the reported statistic
use verified rational masses when available and the converged EM fit
otherwise. Certified counts or inclusive limits are stored separately. In
\code{groups}, \code{score_sum} reports centered score sums when applicable.
The regional CvM uses vectors of conditional cumulative probabilities.
\code{fit} retains the pooled EM fit, including its convergence flag and
KKT residual, independently of any numerical certificate. If the fit stops
at \code{maxit}, the printed diagnostic reports the limit and whether a
point p-value or certified bounds are available. When non-convergence
prevents a result, increasing \code{maxit} allows more EM updates.
\code{monte_carlo} is available when random assignments were used.
}
\references{
Sun, J. (1996). A non-parametric test for interval-censored failure time data
with application to AIDS studies. \emph{Statistics in Medicine}, 15(13),
1387--1395. \doi{10.1002/(SICI)1097-0258(19960715)15:13<1387::AID-SIM268>3.0.CO;2-R}.

Fay, M. P. (1996). Rank invariant tests for interval censored data under the
grouped continuous model. \emph{Biometrics}, 52(3), 811--822.
\doi{10.2307/2533044}.

Fay, M. P., and Shaw, P. A. (2010). Exact and asymptotic weighted logrank
tests for interval censored data: The interval R package.
\emph{Journal of Statistical Software}, 36(2), 1--34.
\doi{10.18637/jss.v036.i02}.
}
\seealso{
\code{\link{summary.survic_test}}, \code{\link{survic_pairwise}},
\code{\link{turnbull}}, \code{\link{SurvIC-package}}
}
\examples{
d <- data.frame(left = c(-Inf, -Inf, 1, 2),
                right = c(1, 1, 2, Inf),
                group = c("A", "A", "B", "B"))
f <- survival::Surv(left, right, type = "interval2") ~ group
exact <- survic_test(f, d, calibration = "exact")
print(exact)
wilcoxon <- survic_test(f, d, method = "wilcoxon", calibration = "exact")
print(summary(wilcoxon))
print(survic_test(f, d, method = "omnibus", calibration = "exact"))
sampled <- survic_test(f, d, n_perm = 199L, seed = 25L)
print(summary(sampled))
}
