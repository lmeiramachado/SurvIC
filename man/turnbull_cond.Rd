\name{turnbull_cond}
\alias{turnbull_cond}
\title{Estimate conditional survival with the kernel-weighted Turnbull estimator}
\description{
Fit the survival distribution at one or more values of a single numeric
covariate, allowing exact, left-, right- and interval-censored event times.

The default density bandwidth rule follows Silverman (1986). See Wand
and Jones (1995) for the kernel smoothing context of the optional
direct plug-in selector.
}
\usage{
turnbull_cond(left, right = NULL, x, at, bandwidth = "silverman",
  weights = NULL, ids = NULL, time_origin = NULL, tol = 1e-8,
  maxit = 10000L, representation = c("auto", "dense", "sparse"),
  trace = FALSE, na.action = stats::na.omit)
}
\arguments{
\item{left}{Numeric lower endpoints, or an interval-censored
\code{\link[survival]{Surv}} object such as one created with
\code{type = "interval2"}.}
\item{right}{Numeric upper endpoints, required with numeric \code{left} and
omitted with a \code{Surv} object. Endpoints follow \code{\link{turnbull}}:
equal finite endpoints give an exact event and two unequal finite endpoints
give \code{(left, right]}. Use \code{NA} or \code{-Inf} as the lower limit for
left censoring, and \code{NA} or \code{Inf} as the upper limit for right
censoring. An observation must have at least one finite endpoint.}
\item{x}{A numeric vector with one covariate value per observation.}
\item{at}{A nonempty finite numeric vector of target values on the scale of
\code{x}. Order and repeated values are preserved. \code{x} and \code{at}
must be unclassed vectors without dimensions.}
\item{bandwidth}{A finite positive number in units of \code{x},
\code{"silverman"} (default, \code{\link[stats:bandwidth]{stats::bw.nrd0()}}),
or \code{"dpik"} (\code{\link[KernSmooth]{dpik}} with the Epanechnikov kernel
and \code{canonical = FALSE}). The latter requires the optional package
\pkg{KernSmooth}. The width is the Epanechnikov support radius and is
shared by all targets. The default uses the \code{bw.nrd0()} value
directly as this radius.}
\item{weights}{Optional finite nonnegative base weights, one per row and
with at least one positive value. The default gives each row base weight 1.}
\item{ids}{Optional unique nonmissing numeric or character identifiers,
one per row. The default uses original row positions.}
\item{time_origin}{Optional finite, known lower bound on event time. The
default \code{NULL} leaves the lower bound unspecified. Use \code{0} when
event times are known to be nonnegative, for example if measured from
study entry. A specified origin restricts the support without shifting times.}
\item{tol}{Finite scalar strictly between zero and one. This is the KKT
tolerance for each target's normalized weighted log-likelihood.}
\item{maxit}{Positive integer-valued maximum number of EM updates per target,
up to \code{.Machine$integer.max}.}
\item{representation}{Incidence storage: \code{"auto"}, \code{"dense"} or
\code{"sparse"}, as in \code{\link{turnbull}}. Sparse storage requires the
optional package \pkg{Matrix}.}
\item{trace}{Logical scalar. Set to \code{TRUE} to retain each local EM history.}
\item{na.action}{Missing-data action, either \code{stats::na.omit}
(the default) or \code{stats::na.fail}. The function names \code{"na.omit"}
and \code{"na.fail"} are also accepted.}
}
\details{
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
A missing fitting covariate excludes its observation. Evaluation
targets in \code{at} must all be finite and are kept in input order.
Complete-case analysis can be biased depending on the mechanism causing missingness.
}

\subsection{Local likelihood and bandwidth}{
The estimator targets \eqn{S(t \mid x) = P(T > t \mid X = x)}{S(t | x) = P(T > t | X = x)}
using a locally weighted Turnbull likelihood. At a target \code{z}, each base
weight is multiplied by the Epanechnikov kernel evaluated at
\code{(x - z) / bandwidth}. The kernel is \code{(3/4) * (1 - u^2)} for
\code{abs(u) < 1} and zero otherwise. Only positive local weights contribute
to a target's support and likelihood.

Interpretation requires a suitable noninformative censoring or observation
process conditional on the covariate and sufficient local information. The
bandwidth controls the amount of smoothing across covariate values. Both
automatic rules were developed for density estimation and provide starting
choices for conditional survival. They do not optimize a conditional survival
criterion. They use only covariate values with positive base weights,
irrespective of the magnitude of those weights. Supply a numeric width if an
automatic rule cannot select one, for example when the active covariate values
are constant.

}

\subsection{Interpreting the bandwidth}{
\code{bw.nrd0()} was developed for Gaussian kernel density estimation.
For the Epanechnikov kernel used here, the standard deviation of the kernel
in covariate units is the radius divided by \eqn{\sqrt{5}}{sqrt(5)}.
Multiplying the Gaussian width by approximately 2.214 gives the
Epanechnikov radius under the asymptotic mean integrated squared error
criterion for density estimation. This conversion does not determine the
best smoothing for conditional survival. A wider radius can stabilize
sparse neighbourhoods and smooth over rapid changes in survival.
Supply a numeric \code{bandwidth} to compare radii. The \code{"dpik"}
selector already returns a radius and needs no conversion.
}
\subsection{Unavailable targets and convergence}{
Targets without positive local weights remain in the result with
\code{status = "no_local_weight"} and a \code{NULL} fit. If every target has
no positive local weight, the function reports an error. A fitted
target that reaches the iteration limit retains its current iterate and
a separate convergence diagnostic. One warning lists any unavailable and
nonconverged targets.

}

\subsection{Survival and restricted mean survival time}{
Use \code{print()} and \code{summary()} to inspect the fits, and \code{plot()},
\code{\link{surv_at}}, \code{quantile()} and \code{\link{rmst}} to evaluate
them. Where defined, \code{step} assigns each regional mass to its included
finite right endpoint and \code{linear} spreads mass uniformly over finite
non-point regions. These conventions can supply a value under partial
identification. The \code{bounds} representation gives identification limits
conditional on the fitted regions and masses. These limits do not quantify
sampling uncertainty and are not confidence intervals.

\code{time_origin} restricts the support. The \code{start} argument to
\code{\link{rmst}} sets the lower limit of integration. With
\code{start = NULL}, integration starts at the declared origin, or at zero if
no origin was declared. If failures before \code{start} are possible, the
result is an area in a time window.
}
}
\value{
A \code{survic_turnbull_cond} object with the original \code{call}, a list of
complete \code{\link{turnbull}} \code{fits} and a \code{diagnostics} table, all
in target order. Each diagnostic row contains \code{at_index}, \code{at},
\code{n_active}, \code{n_eff}, fit status, convergence, iterations, KKT
residual, normalized weighted log-likelihood and a local weight rescaling
flag. The effective sample size \code{n_eff} describes the concentration of
local weights and does not guarantee inferential precision. The object also
stores \code{kernel}, the effective \code{bandwidth},
\code{bandwidth_requested}, \code{time_origin} and \code{control}.
}
\references{
Silverman, B. W. (1986). \emph{Density Estimation for Statistics and Data
Analysis}. Chapman and Hall. \doi{10.1007/978-1-4899-3324-9}.
The rule used by \code{stats::bw.nrd0()} corresponds to equation 3.31.

Wand, M. P., and Jones, M. C. (1995). \emph{Kernel Smoothing}.
Chapman and Hall. \doi{10.1007/978-1-4899-4493-1}.
See \code{\link[KernSmooth]{dpik}} for the direct plug-in selector.

}
\seealso{
\code{\link{turnbull}}, \code{\link{summary.survic_turnbull_cond}},
\code{\link{plot.survic_turnbull_cond}}, \code{\link{surv_at}},
\code{\link{quantile.survic_turnbull_cond}}, \code{\link{rmst.survic_turnbull_cond}},
\code{\link{bcSynthetic}}
}
\examples{
# Two local fits to event times recorded in inspection intervals.
local_fit <- turnbull_cond(c(0, 2, 0, 4), c(2, 4, 3, Inf),
                       x = c(40, 42, 59, 62), at = c(41, 60),
                       bandwidth = 5, time_origin = 0)
print(summary(local_fit))
print(surv_at(local_fit, c(1, 3), type = "bounds"))

# Synthetic recurrence data. Time is in days and age is in years.
data("bcSynthetic", package = "SurvIC")
fit <- with(bcSynthetic, turnbull_cond(
  left, right, x = age, at = c(40, 55, 70), bandwidth = 12,
  ids = id, time_origin = 0
))
print(summary(fit))
print(surv_at(fit, c(365, 1095, 1825), type = "bounds"))
}
