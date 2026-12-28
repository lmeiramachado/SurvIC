# SurvIC 1.0.0

## Public interface refinements

- Accept explicit factor expressions for grouping and reuse fitted regression
  bases and scales when predicting or imputing.
- Optionally shade Turnbull identification regions and add curves to an existing plot.
- Present compact numerical summaries with configurable decimal precision.
  Prediction tables and confidence matrices retain full-precision values.
- Keep imputation exports compact by default; use `diagnostics = TRUE` to append
  the full diagnostic table.

## Numerical diagnostics

- PH step acceptance can certify a small direct likelihood gain using a
  strict positive lower bound. Reference enclosures are reused within each
  update when the problem and reference parameters match exactly.
- Parametric existence checks can use a broader search for conflicting
  time windows while retaining separate validation for shape and coefficients.
- Comparison summaries distinguish incomplete Turnbull fits, unavailable
  p-values, certification limits and valid Monte Carlo approximations.

## Initial release

SurvIC provides R tools for survival analysis when observation intervals
bound the event times.

## Nonparametric survival estimation

- Fit marginal, group-specific and kernel-weighted conditional Turnbull distributions.
- Display step and linear representations and report identification bounds for
  survival probabilities, quantiles and restricted mean survival times.

## Comparison of survival distributions

- Compare groups with Sun's generalized log-rank, generalized Wilcoxon–Mann–Whitney
  or regional Cramér–von Mises statistics. Use sampled permutations or exact
  enumeration within the documented computational limits.
- Compare pairs with Holm, Bonferroni or Benjamini–Hochberg adjustment, or
  report unadjusted results.

## Survival regression

- Fit semiparametric proportional hazards models and parametric accelerated
  failure time models with exponential, Weibull, log-normal or log-logistic
  event-time distributions.
- Predict survival by covariate profile. Examine fit diagnostics and use the
  documented inference procedures where the model and data support them.
- Recognize more finite parametric fits by searching for additional time
  conflicts, with separate checks for bounded shape and coefficients.

## Event-time imputation

- Use midpoint, marginal or conditional Turnbull, semiparametric proportional
  hazards, parametric accelerated failure time or optional XGBoost accelerated
  failure time methods. Retain the observation windows and imputation diagnostics.

## Data and documentation

- Explore a reproducible synthetic cohort and its separate latent event times.
- Use four vignettes, function reference pages, plots and diagnostic summaries.

## Missing observations

- Fit on complete cases for the variables used in the analysis. Use
  `na.action = na.fail` to require complete inputs. One-sided censoring
  codes are preserved, and excluded rows remain identifiable.
- Preserve original rows in imputation results and identify missing
  responses or necessary predictors by row. Prediction reports the
  positions of incomplete profiles.
