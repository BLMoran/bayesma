# Plot a model comparison

Plot a model comparison

## Usage

``` r
compare_plot(x, type = c("loso_crps", "calibration", "elpd", "pareto_k"))
```

## Arguments

- x:

  A `bayesma_comparison` object from
  [`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).

- type:

  Plot to draw:

  - `"loso_crps"`: held-out CRPS per study and model.

  - `"calibration"`: empirical versus nominal LOSO interval coverage.

  - `"elpd"`: PSIS-LOO ELPD with standard errors.

  - `"pareto_k"`: Pareto \\k\\ per observation.

## Value

A ggplot object.

## See also

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).
