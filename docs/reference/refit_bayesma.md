# Refit a bayesma model with changed arguments

Re-runs the call stored on a
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
fit, optionally on new data or with some arguments changed. Used
internally for leave-one-study-out cross-validation, sensitivity checks
and reference models.

## Usage

``` r
refit_bayesma(x, newdata = NULL, ...)
```

## Arguments

- x:

  A `bayesma` object.

- newdata:

  Optional data frame to refit on. Defaults to the original data; must
  contain the same columns.

- ...:

  Arguments of
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
  to change, e.g. `model_type = "common_effect"` or
  `tau_prior = "normal(0, 1)"`. Column arguments such as `rob_var` take
  bare column names, as in
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md).

## Value

A new `bayesma` object.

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
fit_ce <- refit_bayesma(fit, model_type = "common_effect")
# }
```
