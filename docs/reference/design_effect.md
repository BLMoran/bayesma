# Design effect for clustered and crossover trials

Computes the design effect of each study from its trial design. Pass the
result to the `design_effect` argument of
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
which divides each study's counts by it to give effective sample sizes.

## Usage

``` r
design_effect(design, m = NULL, rho_w = NULL, rho_b = NULL, rho_wp = NULL)
```

## Arguments

- design:

  Trial design of each study: `"parallel"` (individually randomised),
  `"cluster"`, `"crossover"` or `"cluster_crossover"`.

- m:

  Mean number of participants per cluster, or per cluster-period for
  cluster crossover trials.

- rho_w:

  Within-period intracluster correlation.

- rho_b:

  Between-period intracluster correlation.

- rho_wp:

  Within-person correlation across periods.

## Value

A numeric vector the same length as `design`.

## Details

The design effects are:

|  |  |  |
|----|----|----|
| `design` | Design effect | Needs |
| `"parallel"` | \\1\\ |  |
| `"cluster"` | \\1 + (m - 1)\rho_w\\ | `m`, `rho_w` |
| `"crossover"` | \\(1 - \rho\_{wp}) / 2\\ | `rho_wp` |
| `"cluster_crossover"` | \\1 + (m - 1)\rho_w - m\rho_b\\ | `m`, `rho_w`, `rho_b` |

A design effect below 1 raises the effective sample size. This is usual
for crossover trials, and the formula assumes that the arm sizes count
each participant once: `n_ctrl + n_int` must equal the number of
participants, so a trial of 40 participants is entered as 20 and 20.
Entering 40 in both arms gives a standard error that is too small by a
factor of \\\sqrt{2}\\.

For cluster crossover trials, `n_ctrl + n_int` is the total number of
observations across both periods.

`m`, `rho_w`, `rho_b` and `rho_wp` have length 1 or the length of
`design`, and can be `NA` for studies whose design does not use them.

## See also

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
and
[`vignette("design-effects")`](https://blmoran.github.io/bayesma/articles/design-effects.md).

## Examples

``` r
design_effect("cluster", m = 20, rho_w = 0.05)
#> [1] 1.95
design_effect("crossover", rho_wp = 0.6)
#> [1] 0.2
design_effect("cluster_crossover", m = 20, rho_w = 0.05, rho_b = 0.02)
#> [1] 1.55

trials <- tibble::tibble(
  design = c("parallel", "cluster", "crossover"),
  m = c(NA, 15, NA),
  rho_w = c(NA, 0.04, NA),
  rho_wp = c(NA, NA, 0.7)
)
dplyr::mutate(trials, deff = design_effect(design, m = m, rho_w = rho_w, rho_wp = rho_wp))
#> # A tibble: 3 × 5
#>   design        m rho_w rho_wp  deff
#>   <chr>     <dbl> <dbl>  <dbl> <dbl>
#> 1 parallel     NA NA      NA    1   
#> 2 cluster      15  0.04   NA    1.56
#> 3 crossover    NA NA       0.7  0.15
```
