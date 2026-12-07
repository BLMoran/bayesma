# Refit a bayesma model with changed arguments

Refits a
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
[`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
or
[`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
model from the settings stored on the fit, optionally on new data or
with some arguments changed. Used internally for leave-one-study-out
cross-validation, sensitivity checks and reference models.

## Usage

``` r
refit_bayesma(x, newdata = NULL, ...)
```

## Arguments

- x:

  A `bayesma` or `bayesma_multi` object.

- newdata:

  Optional data frame to refit on. Defaults to the data stored on the
  fit (the columns the model used); must contain the same columns.

- ...:

  Arguments to change, e.g. `model_type = "common_effect"` or
  `tau_prior = "normal(0, 1)"`. Column arguments such as `rob_var` take
  bare column names, as in
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md);
  `NULL` removes one. Sampler arguments such as `seed` can also be
  changed.

## Value

A new fit of the same class.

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
#> Error in as_string(x): Can't convert a call to a string.
# }
```
