# Posterior predictive checks

Compares observed arm- or study-level data with replicated data drawn
from the posterior predictive distribution, using 'bayesplot'.

## Usage

``` r
# S3 method for class 'bayesma'
pp_check(
  object,
  type = c("dens_overlay", "ecdf_overlay", "intervals", "stat"),
  ndraws = 50,
  stat = "mean",
  ...
)

# S3 method for class 'bayesma_multi'
pp_check(
  object,
  type = c("dens_overlay", "ecdf_overlay", "intervals", "stat"),
  ndraws = 50,
  stat = "mean",
  ...
)
```

## Arguments

- object:

  A `bayesma` object.

- type:

  Type of check: `"dens_overlay"`, `"ecdf_overlay"`, `"intervals"` (per
  study) or `"stat"`.

- ndraws:

  Number of replicated datasets to overlay.

- stat:

  Summary statistic for `type = "stat"`.

- ...:

  Passed to the underlying `bayesplot::ppc_*()` function.

## Value

A ggplot object.

## See also

[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md).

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
pp_check(fit)

pp_check(fit, type = "intervals")

# }
```
