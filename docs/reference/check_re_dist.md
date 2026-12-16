# Check the random-effects distribution

Refits a model under several random-effects distributions and compares
them with posterior predictive discrepancies (skewness, kurtosis and
maximum \\\|z\|\\ of the standardised study effects), PSIS-LOO with
Pareto \\k\\ diagnostics, the shape parameters, and the impact on `mu`,
`tau` and the prediction.

## Usage

``` r
check_re_dist(
  x,
  re_dist = c("normal", "student_t", "skew_normal", "two_cluster")
)
```

## Arguments

- x:

  A `bayesma` fit with `model_type` `"random_effect"`, `"pet_peese"` or
  `"copas"`.

- re_dist:

  Distributions to compare. Defaults to all four.

## Value

An object of class `bayesma_re_check` with the fits and one tibble per
check (`ppc`, `loo`, `pareto_k`, `shape`, `re_summary`, `inference`),
plus a plain-language `interpretation`.

## See also

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).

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
check_re_dist(fit, re_dist = c("normal", "student_t"))
#> Fitting "student_t" random effects.
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> 1. Posterior predictive discrepancies: T(z) - T(z_rep)
#> # A tibble: 6 × 5
#>   re_dist   statistic median  q2.5 q97.5
#>   <chr>     <chr>      <dbl> <dbl> <dbl>
#> 1 normal    skewness   -0.02 -1.62  1.46
#> 2 normal    kurtosis   -0.03 -2.26  2.16
#> 3 normal    max_abs_z  -0.09 -1.49  1.35
#> 4 student_t skewness   -0.05 -1.77  1.77
#> 5 student_t kurtosis   -0.05 -2.61  2.71
#> 6 student_t max_abs_z  -0.08 -1.85  1.64
#> 
#> 2. LOO comparison
#> # A tibble: 2 × 6
#>   re_dist   elpd_diff se_diff elpd_loo se_elpd_loo p_loo
#>   <chr>         <dbl>   <dbl>    <dbl>       <dbl> <dbl>
#> 1 normal         0       0       -7.09        1.52  1.74
#> 2 student_t     -0.02    0.09    -7.11        1.57  1.72
#> 
#>    Pareto k (> 0.7 flagged)
#> # A tibble: 0 × 3
#> # ℹ 3 variables: study <chr>, normal <dbl>, student_t <dbl>
#> 
#> 3. Shape of the random-effects distribution
#> # A tibble: 1 × 5
#>   re_dist   quantity                median  q2.5 q97.5
#>   <chr>     <chr>                   <chr>  <dbl> <dbl>
#> 1 student_t Degrees of freedom (nu) 16.93    3.2  55.2
#>    Cluster means exponentiated.
#> 
#> 4. Inference by re_dist
#> # A tibble: 6 × 5
#>   re_dist   variable  median  q2.5 q97.5
#>   <chr>     <chr>      <dbl> <dbl> <dbl>
#> 1 normal    mu          0.53  0.4   0.7 
#> 2 student_t mu          0.53  0.4   0.69
#> 3 normal    tau         0.15  0.01  0.52
#> 4 student_t tau         0.15  0.01  0.5 
#> 5 normal    theta_new   0.53  0.31  0.89
#> 6 student_t theta_new   0.53  0.32  0.9 
#> 
#> 5. Interpretation
#>   - PPC: No evidence of misfit for the normal model (all 95% CrIs of T(z) - T(z_rep) include 0).
#>   - LOO: No meaningful difference between distributions (max |elpd_diff| = 0).
#>   - nu: No evidence of heavy tails; nu is weakly identified (95% CrI: 3.2 to 55.2).
#>   - Inference: Robust: mu, tau and prediction change by <= 4% across distributions.
#> 
#>   Overall: The normal random-effects distribution is adequate. Report the alternatives as a sensitivity analysis.
#>   Note: With 12 studies, these checks have low power; absence of evidence is not evidence of normality.
# }
```
