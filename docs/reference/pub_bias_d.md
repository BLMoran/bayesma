# Magnitude of publication bias

Computes the Hellinger distance \\D\\ between the posterior of `mu` (or
`tau`) under a selection model and under the same model without
selection (Bai et al., 2021): Copas versus \\\rho = 0\\, a step-function
selection model versus random effects, or a mixture/outlier model with
versus without selection. \\D\\ of 0-0.25 is read as negligible,
0.25-0.5 moderate, 0.5-0.75 high and 0.75-1 very high.

## Usage

``` r
pub_bias_d(x, ref = NULL, par = c("mu", "tau"), n_grid = 2048)
```

## Arguments

- x:

  A `bayesma` fit with `model_type = "copas"` or `"selection"`, or
  `"mixture"` / `"outlier"` with `bias_control$selection = TRUE`.

- ref:

  Optional reference fit without selection. If `NULL`, it is fitted with
  [`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md).

- par:

  Parameter to compare: `"mu"` or `"tau"`.

- n_grid:

  Number of grid points for the kernel density estimates.

## Value

An object of class `bayesma_pub_bias_d` holding `D`, its `magnitude`, a
summary of the selection parameters, the draws from both models and the
reference fit. It has [`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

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
fit_copas <- refit_bayesma(fit, model_type = "copas")
#> Warning: 10 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
d <- pub_bias_d(fit_copas)
#> Fitting the rho = 0 reference model.
d
#> Publication bias magnitude (Hellinger distance, mu)
#>   D = 0.29 (moderate)
#>   rho: -0.48 [-0.96, 0.84]
#>   Cutoffs: 0.25 / 0.5 / 0.75 = moderate / high / very high.
plot(d)

# }
```
