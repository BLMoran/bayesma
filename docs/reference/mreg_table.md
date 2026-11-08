# Table of meta-regression effects

Table of meta-regression effects

## Usage

``` r
mreg_table(x, digits = 2, title = NULL, units = NULL)
```

## Arguments

- x:

  A `bayesma_mreg_effects` object from
  [`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md).

- digits:

  Number of decimal places.

- title:

  Optional table title.

- units:

  Optional units appended to the estimate column label.

## Value

A [`gt::gt()`](https://gt.rstudio.com/reference/gt.html) table.

## See also

[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md).
