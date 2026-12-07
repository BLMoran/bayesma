# Compare bayesma models

Compares two or more fits to the same studies. The primary criterion is
leave-one-study-out cross-validation (LOSO-CV) on the effect-size scale,
which is comparable across one- and two-stage models and different
likelihoods: each study is held out in turn, the model is refitted, and
the held-out effect is scored with the CRPS, the log predictive density
and the coverage of its predictive interval. PSIS-LOO is also reported,
but only compared within a stage.

## Usage

``` r
compare_models(
  ...,
  criterion = c("loso", "loo"),
  loso = TRUE,
  coverage_levels = c(0.5, 0.8, 0.9, 0.95),
  moment_match = FALSE,
  quiet = FALSE
)
```

## Arguments

- ...:

  Two or more `bayesma` objects, ideally named (e.g.
  `re = fit_re, ce = fit_ce`).

- criterion:

  Ranking criterion: `"loso"` (mean CRPS, lower is better) or `"loo"`
  (ELPD, within stage).

- loso:

  If `TRUE` (default), run LOSO-CV. This refits every model once per
  study, so it can be slow.

- coverage_levels:

  Nominal levels for the LOSO calibration check.

- moment_match:

  Passed to the `$loo()` method of the fits.

- quiet:

  If `TRUE`, suppress progress messages.

## Value

An object of class `bayesma_comparison` with a `comparison` tibble (one
row per model, ranked), the per-model LOSO and LOO results and Pareto
\\k\\ diagnostics.

## See also

[`compare_table()`](https://blmoran.github.io/bayesma/reference/compare_table.md),
[`compare_plot()`](https://blmoran.github.io/bayesma/reference/compare_plot.md).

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
cmp <- compare_models(random = fit, common = fit_ce)
#> Error: object 'fit_ce' not found
cmp
#> Error: object 'cmp' not found
compare_table(cmp)
#> Error: object 'cmp' not found
compare_plot(cmp, type = "calibration")
#> Error: object 'cmp' not found
# }
```
