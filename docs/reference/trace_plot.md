# MCMC trace and autocorrelation plots

`trace_plot()` draws trace plots and `acf_plot()` autocorrelation plots
of the main model parameters, using 'bayesplot'.

## Usage

``` r
trace_plot(x, pars = NULL, ...)

acf_plot(x, pars = NULL, lags = 20, combine_chains = FALSE, ...)
```

## Arguments

- x:

  A fit from
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
  [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  or
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md).

- pars:

  Parameters to plot. `NULL` (default) picks the main parameters of the
  model (e.g. `mu`, `tau` and any shape or bias parameters).

- ...:

  Passed to
  [`bayesplot::mcmc_trace()`](https://mc-stan.org/bayesplot/reference/MCMC-traces.html)
  or
  [`bayesplot::mcmc_acf()`](https://mc-stan.org/bayesplot/reference/MCMC-diagnostics.html).

- lags:

  Number of lags for `acf_plot()`.

- combine_chains:

  If `TRUE`, `acf_plot()` merges the chains first.

## Value

A ggplot object.

## See also

[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md).
