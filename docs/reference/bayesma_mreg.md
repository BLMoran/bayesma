# Fit a Bayesian meta-regression

A wrapper around
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
that requires `mods`, so a meta-regression reads as one. The pooled
effect `mu` is the effect at the moderator means (or reference levels)
and `beta` holds the change per unit of each moderator.

## Usage

``` r
bayesma_mreg(data, mods, ...)
```

## Arguments

- data:

  A data frame with one row per study.

- mods:

  A one-sided formula of study-level moderators, e.g.
  `~ Surgery + Year`.

- ...:

  Arguments passed to
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
  including the column arguments and sampler settings.

## Value

An object of class `bayesma_mreg` / `bayesma`.

## See also

[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md)
for effects and contrasts at chosen moderator values.

## Examples

``` r
# \donttest{
fit_reg <- bayesma_mreg(
  binary_outcome,
  mods = ~ Surgery,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention
)
#> Warning: Fewer than 10 studies per moderator coefficient (12 studies, 3 coefficients);
#> estimates may be unstable.
bayesma_table(fit_reg)


  









Bayesian Meta-Regression
```
