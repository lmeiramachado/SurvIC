# Survival analysis for interval-censored data

SurvIC is an R package for survival studies in which event times are observed
within inspection intervals. Estimate survival distributions, compare groups,
fit regression models and prepare single event-time imputations.

<div class="survic-start">
<a class="btn btn-primary" href="articles/survic-introduction.html">Get Started</a>
<a class="btn btn-outline-primary" href="reference/index.html">Browse the Reference</a>
</div>

## Choose an analysis

<div class="survic-areas">

<section>
<h3><a href="reference/index.html#marginal-nonparametric-estimation">Nonparametric estimation</a></h3>
<p>Fit marginal, grouped and covariate-conditional Turnbull distributions. Examine survival probabilities, quantiles and restricted mean survival time.</p>
</section>
<section>
<h3><a href="reference/index.html#hypothesis-tests-and-multiple-comparisons">Group comparisons</a></h3>
<p>Use global permutation tests and multiplicity-adjusted pairwise comparisons.</p>
</section>
<section>
<h3><a href="reference/index.html#regression-models">Regression</a></h3>
<p>Fit semiparametric proportional hazards models or exponential, Weibull, log-normal and log-logistic accelerated failure time models.</p>
</section>
<section>
<h3><a href="reference/index.html#survival-time-imputation">Single imputation</a></h3>
<p>Impute event times with midpoint, Turnbull or regression-based methods. Boosted accelerated failure time models are available with XGBoost.</p>
</section>

</div>

## Interpretation and limitations

Turnbull identification limits describe which quantities can be determined
from the fitted probability masses. Confidence intervals quantify sampling
uncertainty. Global tests report when numerical certification applies.
Treating singly imputed times as exact in subsequent analyses can understate
uncertainty. Consult the method-specific assumptions in the
[Reference](reference/index.html) and the [User Guide](articles/manuals.html).

## Installation

SurvIC 1.0.0 requires R 4.3.0 or later. After the GitHub release is
published, use the [release downloads](https://github.com/lmeiramachado/SurvIC/releases)
and the installation instructions in [Getting Started](articles/survic-introduction.html#installation-and-package-overview).
Use `install.packages("SurvIC")` once the package is listed on CRAN.

Read the [Examples](articles/examples.html) for the demonstration script
and synthetic-data reproduction. See [Authors and Citation](authors.html)
for attribution and the package citation.

## Acknowledgements

The authors gratefully acknowledge the institutional support of the Centre of Mathematics (CMAT), University of Minho, and Research on Economics, Management and Information Technologies (REMIT), Portucalense University, Portugal.
