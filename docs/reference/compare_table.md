# Table of a model comparison

Table of a model comparison

## Usage

``` r
compare_table(x, digits = 2, include_loo = TRUE, include_diagnostics = TRUE)
```

## Arguments

- x:

  A `bayesma_comparison` object from
  [`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).

- digits:

  Number of decimal places.

- include_loo:

  If `TRUE`, include PSIS-LOO columns.

- include_diagnostics:

  If `TRUE`, include Pareto \\k\\ diagnostics.

## Value

A [`gt::gt()`](https://gt.rstudio.com/reference/gt.html) table.

## See also

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).
