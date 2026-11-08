# Elicit a beta prior for the probability of bias

Finds the Beta(a0, a1) prior for the proportion of biased studies whose
90th percentile is `n_bias / n` and whose median is `(n_bias - K) / n`
(Verde, 2021; Jung & Aloe, 2026). Larger `K` expresses more scepticism
that studies rated at risk of bias really are biased. Used by the
`bc_verde` and `bc_jung` models when `bias_control$K` is set.

## Usage

``` r
elicit_bias_prior(n_bias, n, K = 1, as_string = TRUE)
```

## Arguments

- n_bias:

  Number of studies judged at risk of bias.

- n:

  Total number of studies.

- K:

  Scepticism constant; see Description.

- as_string:

  If `TRUE` (default), return a Stan prior string such as
  `"beta(1.2, 3.4)"`; otherwise a named numeric vector `c(a0, a1)`.

## Value

A string or a named numeric vector.

## Examples

``` r
elicit_bias_prior(n_bias = 6, n = 12, K = 2)
#> [1] "beta(5.1, 9.88)"
elicit_bias_prior(n_bias = 6, n = 12, K = 2, as_string = FALSE)
#>   a0   a1 
#> 5.10 9.88 
```
