\name{turnbull_by}
\alias{turnbull_by}
\title{Fit separate Turnbull distributions by categorical groups}
\description{
Fit separate nonparametric Turnbull mass distributions for observed combinations
of categorical covariates, preserving each complete marginal fit.

Finkelstein and Wolfe (1985) describe the breast cosmesis study used
in the optional example.
}
\usage{
turnbull_by(formula, data, weights = NULL, ids = NULL,
  time_origin = NULL, tol = 1e-8, maxit = 10000L,
  representation = c("auto", "dense", "sparse"), trace = FALSE,
  na.action = stats::na.omit)
}
\arguments{
\item{formula}{A two-sided formula with a \code{Surv(..., type = "interval2")}
response and categorical column names joined by \code{+}. Each observed
combination of categories defines a separate fit. Prepare numeric categories
as factors in \code{data} before fitting. The response must preserve the
row order of \code{data}.}
\item{data}{A nonempty data frame with unique nonempty column names.}
\item{weights,ids}{Optional vectors evaluated first in \code{data}, then in the
calling environment. Length must equal \code{nrow(data)}. Weights default to one;
identifiers default to original row positions and must be globally unique.
There is no recycling.}
\item{time_origin}{Optional known lower bound of event time, common to all
groups. Leaving it at \code{NULL} imposes no known lower bound.}
\item{tol, maxit}{Tolerance for the KKT residual of each group's normalized
weighted log-likelihood and maximum number of EM updates per group.
Satisfying the tolerance does not guarantee the precision of individual
masses or the uniqueness of the NPMLE.}
\item{representation}{Incidence matrix storage passed to \code{\link{turnbull}}.
The default \code{"auto"} selects storage separately for each fit.}
\item{trace}{Set to \code{TRUE} to retain each fit's EM iteration history. This
does not print progress messages.}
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
Grouping uses the retained rows. Observed groups left empty by
omissions are listed in the diagnostic output.
Complete-case analysis can be biased depending on the mechanism causing missingness.
}

The response and its subsetting method come from \pkg{survival}.
Response expressions are evaluated in \code{data} and the
formula environment. Groups must be factor, character or logical columns.
Transformations, \code{.}, interactions, duplicate group
names and intercept-only right-hand sides are rejected.
Keep the response, grouping columns, weights and identifiers
aligned by row. Prepare or recode columns in \code{data} before fitting,
and avoid expressions that sort, filter or reorder the response in the formula.
A response with reordered rows can still have the expected length.

Groups are ordered by category codes: factor level order, radix-sorted character
labels and FALSE before TRUE. Internal IDs g1, g2, ... index observed tuples.
They are invariant to row permutations with unchanged category metadata, but not
persistent across changes to the observed group set. Unused factor levels are
retained without creating empty fits or expanding all category combinations.

Each group with positive weights is fitted by \code{turnbull}, without a common
support or reweighting across groups. Initialization is uniform within each
group's support. Groups without positive weights retain NULL fits and are
identified in a warning. The function stops if no group can be fitted. Non-converged fits
remain available with a grouped warning. Data errors and numerical failures stop
with context and are never converted to unavailable fits. Normalized group
log likelihoods are not summed.

Specify \code{time_origin = 0} when event times are known to be nonnegative,
for example when measured from study entry, diagnosis or treatment. Do not infer
the origin from the smallest observed time. An origin restricts the admissible
event support without shifting the time scale. This can change the Turnbull
regions and identification limits, especially with left censoring.
\code{xlim} sets the window shown in a plot, and \code{start} sets the start
of integration for RMST. With no declared origin, \code{rmst(..., start = NULL)}
starts at zero and can represent a survival area in a time window if events
can occur before zero.

Grouped fits support \code{\link[=print.survic_turnbull_grouped]{print()}},
\code{\link[=summary.survic_turnbull_grouped]{summary()}},
\code{\link[=plot.survic_turnbull_grouped]{plot()}}, \code{\link{surv_at}},
\code{\link[=quantile.survic_turnbull_grouped]{quantile()}} and
\code{\link[=rmst.survic_turnbull_grouped]{rmst()}}.
\code{print()} shows a compact group comparison. \code{summary()} also
displays each group's regions and masses to five decimal places by default.
Regions that round to zero are omitted only from the display. Use
\code{summary(fit, show_all = TRUE)} to view them and
\code{summary(fit, details = TRUE)} for computational diagnostics.
No stored mass is removed, rounded or renormalized.
}
\value{
A list of class \code{survic_turnbull_grouped}, without inheritance from
\code{survic_turnbull}, with nine fields:
\describe{
\item{call, formula}{The matched call and supplied formula.}
\item{fits}{Named list of complete marginal fits, or NULL for observed groups
without positive weights. Marginal objects are preserved unchanged.}
\item{groups}{A data frame containing \code{group_id}, \code{categories} (a list
column of named category records), \code{n_observations}, \code{n_active},
\code{n_zero}, \code{status}, and \code{converged}. Unavailable groups have status
\code{no_positive_weight} and NA convergence.}
\item{rows}{Named list of original row positions in local fit order. For group g,
\code{rows[[g]][fits[[g]]$active_rows]} gives global active positions.}
\item{group_levels}{For each covariate: \code{type}, \code{levels} and \code{unused}.
Factor levels and ordering are retained.}
\item{time_origin, control}{Common origin and validated marginal controls,
including \code{init = NULL} and the requested representation. Actual storage
remains recorded in each marginal fit.}
\item{diagnostics}{Observation/group counts, numbers and IDs of unavailable or
non-converged groups, and original warning messages recorded by group.}
}
}
\references{
Finkelstein, D. M., and Wolfe, R. A. (1985). A semiparametric model for
regression analysis of interval-censored failure time data.
\emph{Biometrics}, 41(4), 933--945. \doi{10.2307/2530965}.
}
\seealso{
\code{\link{turnbull}}, \code{\link{turnbull_cond}}, \code{\link{survic_test}},
\code{\link{survic_pairwise}}, \code{\link{bcSynthetic}}, \code{\link{SurvIC-package}}
}
\examples{
d <- data.frame(left = c(1, 4, 2, 8), right = c(3, 6, 2, Inf),
                arm_code = c(0, 0, 1, 1), case_weight = c(1, 2, 1, 1),
                patient_id = paste0("ID", 1:4))
d$treatment <- factor(d$arm_code, levels = c(0, 1), labels = c("A", "B"))
fit <- turnbull_by(survival::Surv(left, right, type = "interval2") ~ treatment,
                   data = d, weights = case_weight, ids = patient_id,
                   time_origin = 0)
print(summary(fit))
print(surv_at(fit, times = c(2, 4), type = "bounds"))

# Breast cosmesis data supplied by MLEcens.
if (requireNamespace("MLEcens", quietly = TRUE)) {
  example_data <- new.env()
  utils::data("cosmesis", package = "MLEcens", envir = example_data)
  cosmesis <- example_data$cosmesis
  # Times are in months. An upper endpoint of 100 denotes infinity.
  # Treatment 0 is radiotherapy alone and treatment 1 adds chemotherapy.
  breast <- data.frame(
    left = cosmesis[, "x1"],
    right = ifelse(cosmesis[, "x2"] == 100, Inf, cosmesis[, "x2"]),
    treatment = factor(cosmesis[, "tr"], levels = c(0, 1),
                       labels = c("Rad", "RadChem"))
  )
  fit_breast <- turnbull_by(
    survival::Surv(left, right, type = "interval2") ~ treatment,
    data = breast, time_origin = 0)
  print(fit_breast)
}
}
