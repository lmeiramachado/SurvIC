# SurvIC: Survival Analysis for Interval-Censored Data

SurvIC is an R package for event times observed within inspection intervals.
It estimates survival distributions, compares groups, fits regression
models and prepares single imputations.

## Key features

- Estimate marginal, group-specific or covariate-conditional survival without specifying a parametric event-time distribution.
- Report which survival probabilities, quantiles and restricted means are identified by the fitted Turnbull regions and masses.
- Compare groups with global permutation tests or multiplicity-adjusted pairwise comparisons.
- Fit covariate models or impute plausible event times within their observed windows.

The regression models support observed log-likelihood and sample-size
extraction. Compare regular parametric fits with AIC and BIC using the
same observations and comparable likelihoods. Semiparametric PH leaves
both criteria unavailable because the complexity of its nonparametric
baseline has no assigned degrees of freedom.

## Installation

SurvIC requires R 4.3.0 or later and imports **survival** for its
`Surv` interfaces. After the GitHub release is published, download
`SurvIC_1.0.0.tar.gz` from the
[SurvIC releases page](https://github.com/lmeiramachado/SurvIC/releases)
and install it from the download directory.

```r
install.packages("SurvIC_1.0.0.tar.gz", repos = NULL, type = "source")
```

With **remotes** installed, the tagged source can also be installed directly
from GitHub.

```r
remotes::install_github("lmeiramachado/SurvIC@v1.0.0")
```

Once SurvIC is available on CRAN, use `install.packages("SurvIC")`.

## Quick start

Use the bundled teaching cohort to fit one survival distribution and
evaluate its identification limits at one and three years. This example
uses only the installed SurvIC package and its required dependencies.

```r
library(SurvIC)
data("bcSynthetic", package = "SurvIC")

fit <- with(bcSynthetic, turnbull(left, right, time_origin = 0,
                                 representation = "dense"))
print(surv_at(fit, times = c(365, 1095), type = "bounds"), digits = 3)
plot(fit, type = "bounds", shade = TRUE)
```

The bounds describe identification conditional on the fitted regions and
masses. Confidence intervals address sampling uncertainty. When a
workflow needs one time per event, keep the original observation window
and account for the uncertainty of the imputed time in subsequent analysis.

For a two-predictor regression on the original node count and hormone
therapy allocation, use the same formula for both regression engines.

```r
form <- survival::Surv(left, right, type = "interval2") ~ nodes + hormone
ph <- survic_ph(form, bcSynthetic, time_origin = 0)
aft <- survic_parametric(form, bcSynthetic, time_origin = 0)
print(ph)
print(aft)
```

An additional positive node multiplies the hazard by
`exp(coef(ph)[["nodes"]])` at fixed hormone therapy allocation. In the
AFT model, it multiplies conditional event-time quantiles by
`exp(coef(aft)[["nodes"]])`. These are associations in synthetic data.

Fits default to complete cases for the analysis variables. Use
`na.action = na.fail` to require complete inputs and `na.action(fit)`
to inspect exclusions. Single imputation preserves the original rows.
Inspect `as.data.frame(imputed, diagnostics = TRUE)` for row diagnostics.

## Overview of available statistical methods

SurvIC exports 10 package functions and registers 63 S3 methods.
`quantile()` is a generic from
**stats** with SurvIC methods. The two exported SurvIC accessors `surv_at()`
and `rmst()` dispatch on marginal, grouped and conditional Turnbull fits.

<!-- BEGIN TABLE A -->

| Statistical functionality | Public function | Available methods or options | Relevant vignette |
|---|---|---|---|
| Marginal survival estimation | `turnbull()` | Weighted Turnbull fit for one population | [Nonparametric][guide-np] |
| Group-specific survival estimation | `turnbull_by()` | Separate Turnbull fits by category, including explicit factor terms | [Nonparametric][guide-np] |
| Conditional survival estimation | `turnbull_cond()` | Kernel-weighted fits at selected values of one numeric covariate | [Nonparametric][guide-np] |
| Survival at selected times | `surv_at()` | Turnbull step and linear representations or pointwise identification limits, with optional shading | [Nonparametric][guide-np] |
| Event-time quantiles | `quantile()` | Turnbull step and linear quantiles or identification limits | [Nonparametric][guide-np] |
| Restricted mean survival time | `rmst()` | Turnbull survival area over a specified window, with step, linear or identification-limit output | [Nonparametric][guide-np] |
| Global survival comparison | `survic_test()` | Sun log-rank, generalized Wilcoxon–Mann–Whitney or regional Cramér–von Mises. Sampled permutations or exact enumeration with size limits | [Nonparametric][guide-np] |
| Pairwise survival comparison | `survic_pairwise()` | Same statistics, with Holm, Bonferroni, Benjamini–Hochberg or no adjustment | [Nonparametric][guide-np] |
| Semiparametric proportional hazards regression | `survic_ph()` | Hazard ratios, survival prediction, identification limits and observed log-likelihood | [Regression][guide-reg] |
| Parametric accelerated failure time regression | `survic_parametric()` | Exponential, Weibull, log-normal or log-logistic. Time ratios, distribution predictions, and AIC/BIC for regular fits | [Regression][guide-reg] |
| Event-time imputation | `survic_impute()` | Midpoint, marginal Turnbull, conditional Turnbull, semiparametric PH, parametric AFT or optional XGBoost AFT | [Imputation][guide-imp] |

<!-- END TABLE A -->

## Available methods by fitted object

<!-- BEGIN TABLE B -->

| Fitted object | Class | `print` | `summary` | `plot` | `quantile` | `predict` | `coef` | `vcov` | `confint` | `logLik` | `nobs` | `as.data.frame` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `turnbull()` | `survic_turnbull` | ✓ | ✓ | ✓ | ✓ | — | — | — | — | — | — | — |
| `turnbull_by()` | `survic_turnbull_grouped` | ✓ | ✓ | ✓ | ✓ | — | — | — | — | — | — | — |
| `turnbull_cond()` | `survic_turnbull_cond` | ✓ | ✓ | ✓ | ✓ | — | — | — | — | — | — | — |
| `survic_test()` | `survic_test` | ✓ | ✓ | — | — | — | — | — | — | — | — | — |
| `survic_pairwise()` | `survic_pairwise` | ✓ | ✓ | — | — | — | — | — | — | — | — | — |
| `survic_ph()` | `survic_ph` | ✓ | ✓ | ✓ | — | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | — |
| `survic_parametric()` | `survic_parametric` | ✓ | ✓ | ✓ | — | ✓ | ✓ | ✓ | ✓ | ✓ | ✓ | — |
| `survic_impute()` | `survic_impute` | ✓ | ✓ | ✓ | — | — | — | — | — | — | — | ✓ |

<!-- END TABLE B -->

✓ indicates a documented SurvIC method for the fitted object. — indicates
no documented operation for that fit, even if a generic has a default.
The matrix covers primary fitted objects. SurvIC also registers print methods
for summaries, predictions, confidence matrices and the PH covariance
object. Turnbull functional tables support print, subset and row-bind
methods. Arithmetic, mathematical transformations and transposition
of confidence matrices return ordinary matrix results.

For semiparametric PH, `vcov()` runs an explicit bootstrap. Supply a suitable
bootstrap result to request Wald intervals. Parametric covariance and regular
inference require a regular, identifiable fit. AFT quantiles use
`predict(type = "quantile")`. Both regression classes support `logLik()`
and `nobs()`. AIC and BIC are available for regular parametric fits.
For semiparametric PH, the criteria return `NA`.

## Documentation

Use `help("SurvIC", package = "SurvIC")` for the package overview and
`browseVignettes("SurvIC")` for the installed guides. Open a guide with
`vignette("survic-introduction", package = "SurvIC")` or substitute its topic.
The links below point to the source files in this checkout.

| Guide | Installed topic | Focus |
|---|---|---|
| [Getting Started with SurvIC](vignettes/survic-introduction.Rmd) | `survic-introduction` | Observation types, time origin and a first analysis |
| [Nonparametric Survival Estimation and Comparison][guide-np] | `survic-nonparametric` | Turnbull estimation, identification and group tests |
| [Regression Models for Interval-Censored Data][guide-reg] | `survic-regression` | PH and AFT modelling, prediction and diagnostics |
| [Imputation of Interval-Censored Survival Times][guide-imp] | `survic-imputation` | Imputation rules, fit reuse and held-out assessment |

## Example datasets

- [`bcSynthetic`](man/bcSynthetic.Rd) contains observed inspection intervals and baseline covariates for 1,000 fictional individuals, with follow-up in days.
- [`bcSyntheticTruth`](man/bcSyntheticTruth.Rd) contains their latent event times for evaluating methods after fitting or imputation. Keep these times out of model fitting and selection.
- `MLEcens::cosmesis` supplies a real breast cosmesis example, with follow-up in months, when the optional package is installed.

## Optional dependencies

**Matrix** supports sparse incidence storage. Dense storage is available
without Matrix. **KernSmooth** supplies the
direct plug-in bandwidth option, and **xgboost** supplies boosted AFT
imputation. **MLEcens** is used only for the optional clinical examples.
**knitr** and **rmarkdown** build the guides with Pandoc. **testthat**
runs the tests.

| Dependency | Role in SurvIC |
|---|---|
| R (>= 4.3.0) | Required runtime |
| survival | Required interval response interface |
| graphics, grDevices, methods, stats, utils | Required packages supplied with R |
| Matrix | Optional sparse incidence storage |
| KernSmooth | Optional plug-in bandwidth selection |
| MLEcens | Optional breast cosmesis examples |
| xgboost (>= 3.2.1.1) | Optional boosted AFT imputation |
| testthat (>= 3.2.0) | Test tools |
| knitr, rmarkdown | Guide build tools |

## Citation

Use `citation("SurvIC")` for the software reference from the installed
package. The guides cite the statistical methods they use.

## Authors and maintainers

Luís Meira-Machado and Gustavo Soutinho are the package authors.
Luís Meira-Machado is the maintainer. See [`DESCRIPTION`](DESCRIPTION)
for the maintainer contact and author identifiers. Report reproducible
package issues through the [GitHub issue tracker](https://github.com/lmeiramachado/SurvIC/issues).

## Acknowledgements

The authors gratefully acknowledge the institutional support of the Centre of Mathematics (CMAT), University of Minho, and Research on Economics, Management and Information Technologies (REMIT), Portucalense University, Portugal.

## License

SurvIC is distributed under [GPL-3](LICENSE).

[guide-np]: vignettes/survic-nonparametric.Rmd
[guide-reg]: vignettes/survic-regression.Rmd
[guide-imp]: vignettes/survic-imputation.Rmd
