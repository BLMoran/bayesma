# Bayesian Egger's regression test

Tests for small-study effects with the Bayesian Egger regression of Shi,
Chu & Lin (2020), \\y_i = \alpha + \beta s_i + e_i\\, where a slope
\\\beta\\ away from zero indicates small-study effects.

## Usage

``` r
egger(
  data,
  measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
  study_var,
  year_var = NULL,
  method = NULL,
  heterogeneity = c("multiplicative", "additive"),
  level = 0.9,
  alpha_prior = "normal(0, 10)",
  beta_prior = "normal(0, 10)",
  kappa_prior = "normal(0, 2)",
  gamma_prior = "normal(0, 1)",
  d_prior = "normal(0, 10)",
  tau_prior = "normal(0, 1)",
  baseline_prior = "normal(0, 10)",
  event_ctrl = NULL,
  event_int = NULL,
  mean_ctrl = NULL,
  mean_int = NULL,
  sd_ctrl = NULL,
  sd_int = NULL,
  n_ctrl = NULL,
  n_int = NULL,
  time_ctrl = NULL,
  time_int = NULL,
  median_ctrl = NULL,
  median_int = NULL,
  q1_ctrl = NULL,
  q1_int = NULL,
  q3_ctrl = NULL,
  q3_int = NULL,
  min_ctrl = NULL,
  min_int = NULL,
  max_ctrl = NULL,
  max_int = NULL,
  design_effect = NULL,
  arm_var = NULL,
  control = NULL,
  events = NULL,
  n = NULL,
  mean = NULL,
  sd = NULL,
  exposure = NULL,
  backend = c("cmdstanr", "rstan", "stanli", "stanr"),
  ...
)
```

## Arguments

- data:

  A data frame with one row per study, or a `bayesma` fit, whose data
  and column mapping are reused.

- measure:

  Effect measure: `"OR"`, `"RR"`, `"IRR"`, `"MD"`, `"SMD"` or `"MedD"`
  (difference in medians; two-stage only, see Details).

- study_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Column holding the study label (usually the first author).

- year_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Optional column holding the publication year, used to build unique
  study labels.

- method:

  `"latent"` or `"sample"`. `NULL` (default) uses `"latent"` for OR and
  `"sample"` otherwise, or when `design_effect` or `arm_var` is given.

- heterogeneity:

  Residual model: `"multiplicative"` (\\e_i \sim N(0, \kappa^2 s_i^2)\\,
  the classic Egger form) or `"additive"` (\\e_i \sim N(0, s_i^2 +
  \gamma^2)\\).

- level:

  Credible level used to decide whether the slope excludes zero.

- alpha_prior, beta_prior:

  Priors for the intercept and slope.

- kappa_prior:

  Prior for the multiplicative dispersion.

- gamma_prior:

  Prior for the additive heterogeneity SD.

- d_prior, tau_prior, baseline_prior:

  `method = "latent"` only: priors for the mean log OR, its
  between-study SD and the control-arm log odds in the random-effects
  model of the 2x2 tables.

- event_ctrl, event_int, n_ctrl, n_int:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Events and sample sizes per arm, for `"OR"` and `"RR"`.

- mean_ctrl, mean_int, sd_ctrl, sd_int:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Means and SDs per arm, for `"MD"` and `"SMD"` (with `n_ctrl` and
  `n_int`). Optional for `"MedD"`, for studies that report a mean and
  SD.

- time_ctrl, time_int:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Person-time per arm, for `"IRR"` (with `event_ctrl` and `event_int`).

- median_ctrl, median_int, q1_ctrl, q1_int, q3_ctrl, q3_int, min_ctrl,
  min_int, max_ctrl, max_int:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Median, first and third quartiles, minimum and maximum per arm, for
  `"MedD"` (with `n_ctrl` and `n_int`). See Details.

- design_effect:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Optional design effect of each study: a column, a single number, or a
  call to
  [`design_effect()`](https://blmoran.github.io/bayesma/reference/design_effect.md).
  Each study's events, sample sizes and person-time are divided by it
  before the effect sizes are computed; means, SDs, medians and other
  summaries are unchanged. Two-stage models only. The observed and
  effective sizes are stored in `fit$meta$design_adjustment`. Use 1 for
  individually randomised parallel trials.

- arm_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Column holding the arm label, for data with one row per study and arm.
  Trials can then have several intervention arms that share a control
  arm. Use `control` and the arm-level columns below in place of
  `event_ctrl`, `n_int` and the other per-arm columns. See Details.

- control:

  Value of `arm_var` that identifies the control arm.

- events, n, mean, sd, exposure:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Arm-level data used with `arm_var`: `events` and `n` for OR and RR,
  `events` and `exposure` for IRR, `mean`, `sd` and `n` for MD.

- backend:

  Stan interface used to sample; see
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md).
  For a `bayesma` fit, defaults to the backend that fit used.

- ...:

  Sampler arguments passed to the backend, e.g. `chains`,
  `iter_sampling`, `adapt_delta`, `seed`.

## Value

An object of class `bayesma_egger` with the fit, a summary of the
intercept and slope, and a one-line conclusion. It has
[`print()`](https://rdrr.io/r/base/print.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods.

## Details

With `method = "latent"` (OR only, the default for OR), \\s_i\\ is the
latent true standard error of the log OR, computed from the true event
rates of a Bayesian random-effects model of the 2x2 tables. This removes
the intrinsic correlation between log ORs and their sample standard
errors that inflates the false-positive rate of the classic test. With
`method = "sample"`, \\s_i\\ is the reported standard error.

With `arm_var`, the data have one row per study and arm, each
intervention arm gives one contrast, and contrasts of a study keep their
within-study covariance. This uses `method = "sample"`.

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
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
eg <- egger(fit)
eg
#> Bayesian Egger's regression test for small-study effects
#>     Measure: OR 
#>     Studies: 12 
#>   Predictor: latent true SE (Shi, Chu & Lin, 2020) 
#>      Errors: multiplicative, N(0, kappa^2 s_i^2) 
#> 
#> # A tibble: 5 × 5
#>   Parameter                    Median `90% CrI`        Rhat  Bulk_ESS
#>   <chr>                        <chr>  <chr>            <chr>    <int>
#> 1 Slope (small-study effect)   -1.186 [-2.747, 0.388]  1.00      3277
#> 2 Intercept (effect at s = 0)  -0.161 [-0.825, 0.485]  1.00      3175
#> 3 kappa (multiplicative SD)    0.903  [0.624, 1.424]   1.00      3845
#> 4 Pooled log OR (latent model) -0.658 [-0.914, -0.429] 1.00      2738
#> 5 tau (latent model)           0.171  [0.018, 0.491]   1.00      1469
#> 
#> Pr(slope > 0) = 0.10 | Pr(slope < 0) = 0.90
#> No evidence of small-study effects: the 90% CrI for the slope includes 0. 
plot(eg)

# }
```
