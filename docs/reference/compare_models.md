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
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
fit_ce <- refit_bayesma(fit, model_type = "common_effect")
cmp <- compare_models(random = fit, common = fit_ce)
#> Computing LOO-CV...
#> Warning: Some Pareto k diagnostic values are too high. See help('pareto-k-diagnostic') for details.
#> Running LOSO-CV: 2 models × 12 studies = 24 refits.
#> LOSO-CV for "random"
#> Fold 1/12: holding out "Jones (1981)"
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Fold 2/12: holding out "Deckard (1982)"
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Fold 3/12: holding out "Kimble (1993)"
#> Fold 4/12: holding out "Falfa (1973)"
#> Fold 5/12: holding out "Trainer (1988)"
#> Fold 6/12: holding out "O'Meara (1997)"
#> Fold 7/12: holding out "Turner (1991)"
#> Fold 8/12: holding out "Ryan (1992)"
#> Fold 9/12: holding out "Marshall (1997)"
#> Fold 10/12: holding out "Sabich (1990)"
#> Warning: 3 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Fold 11/12: holding out "Walker (1988)"
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Fold 12/12: holding out "Book (1985)"
#> LOSO-CV for "common"
#> Fold 1/12: holding out "Jones (1981)"
#> Fold 2/12: holding out "Deckard (1982)"
#> Fold 3/12: holding out "Kimble (1993)"
#> Fold 4/12: holding out "Falfa (1973)"
#> Fold 5/12: holding out "Trainer (1988)"
#> Fold 6/12: holding out "O'Meara (1997)"
#> Fold 7/12: holding out "Turner (1991)"
#> Fold 8/12: holding out "Ryan (1992)"
#> Fold 9/12: holding out "Marshall (1997)"
#> Fold 10/12: holding out "Sabich (1990)"
#> Fold 11/12: holding out "Walker (1988)"
#> Fold 12/12: holding out "Book (1985)"
cmp
#> Bayesian Meta-Analysis Model Comparison
#> 2 models | Ranked by: LOSO
#> 
#> LOSO-CV (effect-size scale; comparable across stages)
#> # A tibble: 2 × 8
#>    rank model  stage loso_crps loso_elpd loso_cover_95 loso_width_95 loso_miscal
#>   <dbl> <chr>  <chr>     <dbl>     <dbl>         <dbl>         <dbl>       <dbl>
#> 1     1 common two_…     0.241    -0.561             1          1.94       0.046
#> 2     2 random two_…     0.243    -0.601             1          2.17       0.088
#>   CRPS: lower is better. ELPD: higher is better.
#>   Coverage near nominal and miscalibration near 0 = well calibrated.
#> 
#> Two-Stage models (within-stage LOO)
#> # A tibble: 2 × 7
#>   model  elpd_loo se_elpd_loo elpd_diff se_diff p_loo n_high_k
#>   <chr>     <dbl>       <dbl>     <dbl>   <dbl> <dbl>    <dbl>
#> 1 common    -6.78        1.84     0       0     0.805        0
#> 2 random    -7.12        1.53    -0.336   0.347 1.76         1
#> 
#> Best model: common
#> Note: some models have observations with Pareto k > 0.7; LOO is approximate.
compare_table(cmp)


  


Bayesian Meta-Analysis Model Comparison
```
