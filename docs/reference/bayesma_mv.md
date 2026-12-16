# Multivariate and longitudinal meta-analysis

`bayesma_mv()` fits several outcomes per study, with an unstructured
between-study correlation matrix (LKJ prior). `bayesma_long()` fits
several time points per study, with an AR(1) between-study correlation
\\\phi^{\|t_k - t\_{k'}\|}\\. Both take arm-level data in long format,
and can include trials with more than one intervention arm.

## Usage

``` r
bayesma_mv(
  data,
  measure = c("OR", "RR", "IRR", "MD"),
  model_type = c("random_effect", "common_effect"),
  stage = c("two_stage", "one_stage"),
  study_var,
  arm_var,
  control,
  outcome_var,
  events = NULL,
  n = NULL,
  mean = NULL,
  sd = NULL,
  exposure = NULL,
  rho_w = 0.5,
  common_tau = FALSE,
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)",
  omega_prior = "lkj_corr_cholesky(2)",
  gamma_prior = NULL,
  benefit = c("lower", "higher"),
  backend = c("cmdstanr", "rstan", "stanli", "stanr"),
  engine = c("nuts", "walnuts"),
  ...
)

bayesma_long(
  data,
  measure = c("OR", "RR", "IRR", "MD"),
  model_type = c("random_effect", "common_effect"),
  stage = c("two_stage", "one_stage"),
  study_var,
  arm_var,
  control,
  time_var,
  events = NULL,
  n = NULL,
  mean = NULL,
  sd = NULL,
  exposure = NULL,
  rho_w = 0.5,
  common_tau = FALSE,
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)",
  ar_prior = "beta(2, 2)",
  gamma_prior = NULL,
  benefit = c("lower", "higher"),
  backend = c("cmdstanr", "rstan", "stanli", "stanr"),
  engine = c("nuts", "walnuts"),
  ...
)
```

## Arguments

- data:

  A data frame with one row per study, arm and outcome or time point.

- measure:

  Effect measure: `"OR"`, `"RR"`, `"IRR"` or `"MD"`.

- model_type:

  `"random_effect"` or `"common_effect"`.

- stage:

  `"two_stage"` (default) or `"one_stage"`. One-stage models are not
  available for `"RR"`.

- study_var, arm_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Columns holding the study and arm labels.

- control:

  Value of `arm_var` that identifies the control arm.

- outcome_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Column holding the outcome, with at least two distinct values.

- events, n, mean, sd, exposure:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Arm-level data: `events` and `n` for OR/RR, `events` and `exposure`
  for IRR, `mean`, `sd` and `n` for MD.

- rho_w:

  Assumed within-patient correlation between outcomes or time points.

- common_tau:

  If `TRUE`, one between-study SD shared by all outcomes or time points;
  otherwise one per component.

- mu_prior:

  Prior for the pooled effect.

- tau_prior:

  Prior for the between-study SD (truncated at zero).

- omega_prior:

  Prior for the Cholesky factor of the between-study correlation matrix.

- gamma_prior:

  One-stage only: prior for the study baselines. `NULL` picks a weakly
  informative default from the data.

- benefit:

  Whether `"lower"` (default) or `"higher"` values of the measure favour
  the intervention. Sets the direction of `Pr(Benefit)` and the default
  bias direction.

- backend:

  Stan interface used to compile and sample: `"cmdstanr"` (default),
  `"stanr"`, `"stanli"` or `"rstan"`. Sampler arguments in `...` use the
  'cmdstanr' names for every backend. For `"rstan"`, install 'rstan' and
  'StanHeaders' from the same repository (both from CRAN, or both from
  <https://stan-dev.r-universe.dev>); a mismatch stops compiled models
  from loading. Once `"stanr"` has been used, 'rstan' (and so 'brms' and
  'rstanarm') cannot load in that R session, because of a TBB library
  clash; using `"rstan"` first, then `"stanr"`, works. `"cmdstanr"` and
  `"stanli"` can be used alongside either.

- engine:

  MCMC algorithm: `"nuts"` (default, every backend) or `"walnuts"`, the
  Within-orbit Adaptive Leapfrog No-U-Turn Sampler, which adapts the
  step size within each trajectory (`backend = "stanli"`, version 0.30.0
  or later, or `"stanr"`). WALNUTS may not record divergences, tree
  depth or energy;
  [`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
  then shows those checks as `n/a`.

- ...:

  Sampler arguments passed to the backend, e.g. `chains`,
  `iter_sampling`, `adapt_delta`, `seed`.

- time_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Numeric column holding the time point, with at least two distinct
  values.

- ar_prior:

  Prior for the AR(1) correlation per time step.

## Value

An object of class `bayesma_mv` or `bayesma_long`.

## Details

Two-stage models compute arm-level contrasts with their full
within-study covariance (shared control arm, and within-patient
correlation `rho_w` across outcomes or time points). One-stage models
use an arm-level binomial, Poisson or normal likelihood with a baseline
per study and component.

## See also

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
which fits a single outcome and takes `arm_var` for multi-arm trials.

## Examples

``` r
# \donttest{
outcomes <- tidyr::expand_grid(
  study = paste("Study", 1:6),
  arm = c("Placebo", "Drug"),
  outcome = c("Pain", "Function")
) |>
  dplyr::mutate(
    mean = dplyr::if_else(arm == "Drug", 4.5, 5) + rep(c(-0.2, 0.1, 0.2, -0.1), 6),
    sd = 2,
    n = 60
  )

bayesma_mv(
  outcomes,
  measure = "MD",
  study_var = study,
  arm_var = arm,
  control = "Placebo",
  outcome_var = outcome,
  mean = mean,
  sd = sd,
  n = n
)
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#>       Model: Multivariate  random effects 
#>       Stage: Two Stage 
#>     Measure: MD 
#>     Studies: 6  | Contrasts: 12 
#>  Components: Pain, Function 
#> Within-study correlation (rho_w): 0.5  
#>       Draws: 4 chains, each with iter_sampling = 1000; warmup = 1000;
#>              total post-warmup draws = 4000
#>     Backend: CmdStanR
#>     Sampler: NUTS
#> 
#> Pooled effects (Mean Difference):
#> # A tibble: 2 × 6
#>   component Estimate `l-95% CrI` `u-95% CrI` Rhat  Bulk_ESS
#>   <chr>     <chr>    <chr>       <chr>       <chr>    <int>
#> 1 Pain      -0.09    -0.43       0.23        1.00      3548
#> 2 Function  -0.68    -1.00       -0.35       1.00      2962
#> 
#> Prediction (new study):
#> # A tibble: 2 × 6
#>   component Estimate `l-95% CrI` `u-95% CrI` Rhat  Bulk_ESS
#>   <chr>     <chr>    <chr>       <chr>       <chr>    <int>
#> 1 Pain      -0.09    -0.60       0.40        1.00      3320
#> 2 Function  -0.69    -1.18       -0.20       1.00      3900
#> 
#> Heterogeneity (tau):
#> # A tibble: 2 × 6
#>   component Estimate `l-95% CrI` `u-95% CrI` Rhat  Bulk_ESS
#>   <chr>     <chr>    <chr>       <chr>       <chr>    <int>
#> 1 Pain      0.11     0.01        0.47        1.00      2514
#> 2 Function  0.11     0.01        0.46        1.00      2840
#> 
#> Between-study correlation:
#> # A tibble: 1 × 6
#>   component       Estimate `l-95% CrI` `u-95% CrI` Rhat  Bulk_ESS
#>   <chr>           <chr>    <chr>       <chr>       <chr>    <int>
#> 1 Pain ~ Function 0.05     -0.79       0.83        1.00      4967
#> 
#> Pr(Benefit):
#>   Pain: 0.71
#>   Function: >0.99
#> 
#> Draws were sampled using NUTS. For each parameter, Bulk_ESS
#> is an effective sample size measure, and Rhat is the
#> potential scale reduction factor on split chains (at convergence, Rhat = 1).
# }
```
