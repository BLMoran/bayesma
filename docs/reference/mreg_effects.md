# Effects and contrasts at moderator values from a meta-regression

Builds the pooled effect at chosen values of one moderator, \\\mu +
x^\top\beta\\, holding the other moderators at their means (continuous)
or reference levels (factors), and the contrasts between them. Ratio
measures are exponentiated, so contrasts become ratios (e.g. ratios of
ORs).

## Usage

``` r
mreg_effects(
  x,
  moderator,
  at = NULL,
  labels = NULL,
  comparisons = c("pairwise", "reference")
)
```

## Arguments

- x:

  A meta-regression fit from
  [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md).

- moderator:

  Name of the moderator, as a string.

- at:

  Values of the moderator. For factors, defaults to all levels; for
  continuous moderators it is required.

- labels:

  Optional labels for the subgroups.

- comparisons:

  `"pairwise"` (all pairs) or `"reference"` (each subgroup versus the
  first).

## Value

An object of class `bayesma_mreg_effects` with a `summary` tibble
(median, 95% CrI and `Pr(Benefit)` per subgroup and contrast) and the
`draws`.

## See also

[`mreg_table()`](https://blmoran.github.io/bayesma/reference/mreg_table.md),
[`mreg_plot()`](https://blmoran.github.io/bayesma/reference/mreg_plot.md).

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
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
sg <- mreg_effects(fit_reg, "Surgery", comparisons = "reference")
mreg_table(sg)


  



Effects by Surgery1
```
