# Summary table for a bayesma fit

Builds a publication-ready `gt` table of the pooled effect, prediction,
heterogeneity, moderator and bias-model parameters and posterior
probabilities, with the model formula and priors in the header.

## Usage

``` r
bayesma_table(x, digits = 2, study_label = NULL)
```

## Arguments

- x:

  A `bayesma` object.

- digits:

  Number of decimal places for estimates.

- study_label:

  Noun used for the number of studies in the subtitle. Defaults to
  `"Studies"`.

## Value

A [`gt::gt()`](https://gt.rstudio.com/reference/gt.html) table.

## Examples

``` r
# \donttest{
fit <- bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention
)
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
bayesma_table(fit)


  









Bayesian Meta-Analysis
```
