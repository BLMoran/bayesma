# Fit a Bayesian meta-analysis

Fits a common-effect, random-effects or small-study-bias meta-analysis
model in Stan, through the chosen `backend`. Study data are supplied in
wide format (one row per study, columns for each arm) and effect sizes
are computed internally. With `arm_var`, data have one row per study and
arm, for multi-arm trials.

## Usage

``` r
bayesma(
  data,
  measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
  model_type = c("random_effect", "common_effect", "pet_peese", "bc_verde", "bc_jung",
    "copas", "selection", "mixture", "outlier"),
  stage = c("two_stage", "one_stage"),
  likelihood = NULL,
  study_var,
  year_var = NULL,
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)",
  gamma_prior = NULL,
  re_dist = c("normal", "student_t", "skew_normal", "two_cluster"),
  nu_prior = "gamma(2, 0.1)",
  alpha_prior = "normal(0, 2)",
  w_prior = "beta(2, 2)",
  lambda_prior = "beta(1, 2)",
  small_sample = c("none", "hksj", "t_approx"),
  phi_prior = "student_t(3, 0, 1)",
  mods = NULL,
  beta_prior = "normal(0, 1)",
  scale_mods = TRUE,
  benefit = c("lower", "higher"),
  prob_delta = NULL,
  rope_level = NULL,
  bias_control = list(),
  rob_var = NULL,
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
  engine = c("nuts", "walnuts"),
  ...
)
```

## Arguments

- data:

  A data frame with one row per study.

- measure:

  Effect measure: `"OR"`, `"RR"`, `"IRR"`, `"MD"`, `"SMD"` or `"MedD"`
  (difference in medians; two-stage only, see Details).

- model_type:

  Model to fit. See Details.

- stage:

  `"two_stage"` (default) models study effect sizes and their standard
  errors; `"one_stage"` models arm-level data with an exact likelihood
  (binomial for OR, Poisson for IRR, normal for MD).

- likelihood:

  One-stage likelihood. `NULL` (default) picks the one that matches
  `measure`; ignored for two-stage models.

- study_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Column holding the study label (usually the first author).

- year_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Optional column holding the publication year, used to build unique
  study labels.

- mu_prior:

  Prior for the pooled effect.

- tau_prior:

  Prior for the between-study SD (truncated at zero).

- gamma_prior:

  One-stage only: prior for the study baselines. `NULL` picks a weakly
  informative default from the data.

- re_dist:

  Distribution of the random effects: `"normal"`, `"student_t"`,
  `"skew_normal"` or `"two_cluster"`. Used by `"random_effect"`,
  `"pet_peese"` and `"copas"` models.

- nu_prior:

  Prior for the degrees of freedom when `re_dist = "student_t"`.

- alpha_prior:

  Prior for the skewness when `re_dist = "skew_normal"`.

- w_prior, lambda_prior:

  Priors for the mixing weight and cluster separation when
  `re_dist = "two_cluster"`.

- small_sample:

  Small-sample adjustment for two-stage random-effects models: `"none"`,
  `"hksj"` (Hartung-Knapp-Sidik-Jonkman-type scaling of the standard
  errors) or `"t_approx"` (Student-t prior on `mu` with \\S - 1\\
  degrees of freedom; needs a `normal()` `mu_prior`).

- phi_prior:

  Prior for the HKSJ scale factor when `small_sample = "hksj"`.

- mods:

  Optional one-sided formula of study-level moderators, e.g.
  `~ dose + risk_of_bias`. Fits a meta-regression;
  [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
  is the preferred interface.

- beta_prior:

  Prior for the moderator coefficients.

- scale_mods:

  If `TRUE` (default), continuous moderators are centred and scaled to
  unit SD before fitting; binary columns are left as 0/1.

- benefit:

  Whether `"lower"` (default) or `"higher"` values of the measure favour
  the intervention. Sets the direction of `Pr(Benefit)` and the default
  bias direction.

- prob_delta:

  Optional threshold on the natural scale of `measure`; adds
  `Pr(Benefit > delta)` to the summary.

- rope_level:

  Optional `c(lower, upper)` region of practical equivalence on the
  natural scale of `measure`.

- bias_control:

  Named list of settings for the bias models. See Details.

- rob_var:

  \<[`data-masked`](https://rlang.r-lib.org/reference/args_data_masking.html)\>
  Optional column of overall risk-of-bias ratings (low / unclear / high,
  or RoB 2 / ROBINS-I wording). Required for `model_type = "bc_jung"`.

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

## Value

An object of class `bayesma` (plus `bayesma_mreg` for meta-regressions
and `bayesma_bias` for bias models): a list holding the fit (`fit`, a
`mod_draws` object with `$draws()`, `$summary()` and `$loo()` methods
for every backend), posterior summaries (`summary`), study-level and
pooled draws (`draws`), the forest-plot data (`forest_df`), computed
effect sizes (`es`), the Stan data and code, model metadata (`meta`),
the settings used to fit it (`settings`, used by
[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md))
and the input data columns the model used (`input_data`).

## Details

### Multi-arm trials (`arm_var`)

With `arm_var`, the data have one row per study and arm. Each
intervention arm gives one contrast with the control arm, and the
contrasts of a study have random effects correlated 0.5. Two-stage
models account for the shared control arm through the within-study
covariance; one-stage models use an arm-level likelihood with a baseline
for each study. It is available for OR, RR (two-stage only), IRR and MD.
It can be combined with `mods` (values come from the intervention arm's
row), `small_sample` and `design_effect` (one value per study), and with
`model_type` = `"random_effect"`, `"common_effect"` or `"pet_peese"`.

### Models (`model_type`)

- `"random_effect"` (default) and `"common_effect"`.

- `"pet_peese"`: Bayesian PET-PEESE (Stanley & Doucouliagos, 2014).

- `"bc_verde"`: bias-corrected two-component mixture (Verde, 2021).

- `"bc_jung"`: bias-adjusted model driven by risk-of-bias ratings (Jung
  & Aloe, 2026); requires `rob_var`.

- `"copas"`: robust Bayesian Copas selection model (Bai et al., 2021).

- `"selection"`: step-function selection model (Vevea & Hedges, 1995).

- `"mixture"`: meta-analytic mixture model (Maier, 2025), optionally
  with selection.

- `"outlier"`: outlier mixture with a typical and an inflated-variance
  population.

All bias models are two-stage only and cannot be combined with `mods` or
`small_sample`.

### `bias_control`

A named list of settings for the bias models. Unknown names give an
error listing the available settings. The main ones are:

- `pet_peese`: `method` (`"conditional"`, `"pet"`, `"peese"`),
  `threshold`, `pet_prior`, `peese_prior`.

- `bc_verde` / `bc_jung`: `direction` (`"positive"` / `"negative"`;
  defaults to the direction that exaggerates benefit), `mu_beta_prior`,
  `pi_prior`, `K` (scepticism used to elicit `pi_prior`; see
  [`elicit_bias_prior()`](https://blmoran.github.io/bayesma/reference/elicit_bias_prior.md)),
  `nu` (fixed number or Stan prior); `bc_verde` also takes `mods` (a
  one-sided formula for the probability of bias) and `alpha_prior`;
  `bc_jung` takes `p_unclear`.

- `copas`: `gamma0_range`, `gamma1_max`, `gamma0_prior`, `gamma1_prior`,
  `rho_prior`.

- `selection` / `mixture` / `outlier`: `steps` (p-value cut-points),
  `sides` (`"one"` / `"two"`), `omega` (`"monotone"` / `"free"`),
  `direction`; `mixture` also takes `components`, `selection`,
  `gap_prior`, `gap_min`, `dirichlet_alpha`; `outlier` takes `pi_prior`,
  `delta_prior`, `selection`.

### Difference in medians (`measure = "MedD"`)

Each study's difference in medians (intervention minus control) and its
standard error are estimated by quantile estimation (McGrath et al.,
2020) with
[`metamedian::metamedian()`](https://rdrr.io/pkg/metamedian/man/metamedian.html),
then pooled by the two-stage model. Each arm of each study needs `n` and
one of: minimum, median and maximum; first quartile, median and third
quartile; all five; or mean and SD. Studies can report different
summaries. The effect is on the raw scale of the outcome, so set
`mu_prior` and `tau_prior` to suit its units. Requires the 'metamedian'
package.

### Priors

Priors are Stan sampling statements without the `~`, e.g.
`"normal(0, 1)"` or `"student_t(3, 0, 0.5)"`. Ratio measures (OR, RR,
IRR) are modelled on the log scale, so `mu_prior` and `tau_prior` apply
to the log effect.

## See also

[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md),
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md),
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md),
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md),
[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md).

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
fit
#>       Model: Random Effects 
#>       Stage: Two Stage 
#>  Likelihood: Gaussian 
#>     Measure: OR 
#>     Studies: 12 
#>       Draws: 4 chains, each with iter_sampling = 1000; warmup = 1000;
#>              total post-warmup draws = 4000
#>     Backend: CmdStanR
#>     Sampler: NUTS
#> 
#> Formula:
#>   y_i ~ Normal(theta_i, sigma_i^2)
#>   theta_i ~ Normal(mu, tau^2)
#> 
#> Priors:
#>   mu    ~ Normal(0, 1) 
#>   tau   ~ Half-Normal(0, 0.5) 
#> 
#> Pooled Effect (Odds Ratio):
#>            Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> mu             0.53      0.14     0.40     0.70    1     3222     2230
#> prediction     0.53      0.25     0.31     0.86    1     3513     2944
#>   Estimates exponentiated; Est.Error is on the log scale.
#> 
#> Heterogeneity:
#>     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> tau     0.17      0.13     0.01     0.49    1     1652     1457
#> 
#> Probabilities:
#>   Pr(Benefit) [vs 1]  >0.99
#> 
#> Draws were sampled using NUTS. For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the
#> potential scale reduction factor on split chains (at convergence, Rhat = 1).

# Student-t random effects with a sceptical prior on tau
fit_t <- refit_bayesma(fit, re_dist = "student_t", tau_prior = "normal(0, 0.3)")

# Robust Bayesian Copas selection model
fit_copas <- refit_bayesma(fit, model_type = "copas")
#> Warning: 9 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
# }
```
