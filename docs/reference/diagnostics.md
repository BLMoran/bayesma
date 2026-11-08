# Model diagnostics

Combines trace plots, a posterior predictive check, autocorrelation
plots and a table of sampler checks into one 'patchwork' figure. The
checks are \\\hat{R}\\ \< 1.01, bulk and tail ESS of at least 10% of the
draws, no divergent transitions, no maximum-treedepth hits and E-BFMI \>
0.3.

## Usage

``` r
diagnostics(
  x,
  pars = NULL,
  pp_type = c("dens_overlay", "ecdf_overlay", "intervals", "stat"),
  lags = 20,
  ndraws = 50
)
```

## Arguments

- x:

  A fit from
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
  [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  or
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md).

- pars:

  Parameters for the trace and autocorrelation plots. `NULL` (default)
  picks the main parameters.

- pp_type:

  Type of posterior predictive check; see
  [`pp_check.bayesma()`](https://blmoran.github.io/bayesma/reference/pp_check.bayesma.md).

- lags:

  Number of autocorrelation lags.

- ndraws:

  Number of replicated datasets in the predictive check.

## Value

A patchwork object. The sampler checks are attached as a tibble in the
`"checks"` attribute.

## See also

[`trace_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md),
[`acf_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md),
[`pp_check.bayesma()`](https://blmoran.github.io/bayesma/reference/pp_check.bayesma.md).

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
diagnostics(fit)
#> Scale for x is already present.
#> Adding another scale for x, which will replace the existing scale.

attr(diagnostics(fit), "checks")
#> Scale for x is already present.
#> Adding another scale for x, which will replace the existing scale.
#> # A tibble: 5 × 3
#>   check                  value       pass 
#>   <chr>                  <chr>       <lgl>
#> 1 Rhat (all < 1.01)      max = 1.004 TRUE 
#> 2 ESS ratio (all >= 0.1) min = 0.32  TRUE 
#> 3 Divergent transitions  1           FALSE
#> 4 Max treedepth hits     0           TRUE 
#> 5 E-BFMI (all > 0.3)     min = 0.85  TRUE 
# }
```
