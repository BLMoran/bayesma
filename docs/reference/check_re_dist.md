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
#> Warning: Some Pareto k diagnostic values are too high. See help('pareto-k-diagnostic') for details.
#> 1. Posterior predictive discrepancies: T(z) - T(z_rep)
#> # A tibble: 6 × 5
#>   re_dist   statistic median  q2.5 q97.5
#>   <chr>     <chr>      <dbl> <dbl> <dbl>
#> 1 normal    skewness    0    -1.58  1.52
#> 2 normal    kurtosis   -0.01 -2.35  2.35
#> 3 normal    max_abs_z  -0.07 -1.45  1.26
#> 4 student_t skewness   -0.02 -1.86  1.86
#> 5 student_t kurtosis   -0.02 -3.11  2.59
#> 6 student_t max_abs_z  -0.12 -1.97  1.49
#> 
#> 2. LOO comparison
#> # A tibble: 2 × 6
#>   re_dist   elpd_diff se_diff elpd_loo se_elpd_loo p_loo
#>   <chr>         <dbl>   <dbl>    <dbl>       <dbl> <dbl>
#> 1 normal         0       0       -7.12        1.56  1.72
#> 2 student_t     -0.03    0.04    -7.15        1.55  1.76
#> 
#>    Pareto k (> 0.7 flagged)
#> # A tibble: 1 × 3
#>   study          normal student_t
#>   <chr>           <dbl>     <dbl>
#> 1 O'Meara (1997)   0.59      0.81
#> 
#> 3. Shape of the random-effects distribution
#> # A tibble: 1 × 5
#>   re_dist   quantity                median  q2.5 q97.5
#>   <chr>     <chr>                   <chr>  <dbl> <dbl>
#> 1 student_t Degrees of freedom (nu) 16.79   3.05  55.5
#>    Cluster means exponentiated.
#> 
#> 4. Inference by re_dist
#> # A tibble: 6 × 5
#>   re_dist   variable  median  q2.5 q97.5
#>   <chr>     <chr>      <dbl> <dbl> <dbl>
#> 1 normal    mu          0.53  0.41  0.7 
#> 2 student_t mu          0.53  0.41  0.69
#> 3 normal    tau         0.15  0.01  0.49
#> 4 student_t tau         0.15  0.01  0.5 
#> 5 normal    theta_new   0.53  0.31  0.9 
#> 6 student_t theta_new   0.53  0.3   0.9 
#> 
#> 5. Interpretation
#>   - PPC: No evidence of misfit for the normal model (all 95% CrIs of T(z) - T(z_rep) include 0).
#>   - LOO: No meaningful difference between distributions (max |elpd_diff| = 0).
#>   - nu: No evidence of heavy tails; nu is weakly identified (95% CrI: 3 to 55.5).
#>   - Inference: Robust: mu, tau and prediction change by <= 6% across distributions.
#> 
#>   Overall: The normal random-effects distribution is adequate. Report the alternatives as a sensitivity analysis.
#>   Note: With 12 studies, these checks have low power; absence of evidence is not evidence of normality.
# }
```
