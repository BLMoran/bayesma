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
#> Error in purrr::map(rlang::set_names(re_dist), function(d) {    if (identical(d, current))         return(x)    cli::cli_inform("Fitting {.val {d}} random effects.")    refit_bayesma(x, re_dist = d)}): ℹ In index: 2.
#> ℹ With name: student_t.
#> Caused by error in `as_string()`:
#> ! Can't convert a call to a string.
# }
```
