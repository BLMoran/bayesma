# Marginal estimands from a fitted model

Post-processes the posterior draws of a
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
fit to give a marginal estimand on the absolute scale: the risk
difference, absolute risk reduction, average treatment effect (ATE) or
average treatment effect on the treated (ATT). No model is refitted.

## Usage

``` r
bayesma_marginal(x, estimand, baseline_risk = NULL, prob_delta = NULL)
```

## Arguments

- x:

  A fit from
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md).

- estimand:

  `"RD"` (intervention risk minus control risk), `"ARR"` (control risk
  minus intervention risk), `"ATE"` or `"ATT"`.

- baseline_risk:

  Optional control-arm risk, a single number in (0, 1). See Methods.

- prob_delta:

  Optional threshold on the scale of the estimand; adds `pr_delta`, the
  probability that the estimand is better than the threshold.

## Value

An object of class `bayesma_marginal` with a `summary` tibble (median,
95% CrI and `pr_benefit` for the pooled estimand, and for a new study in
random-effects models), `draws` and `meta`.

## Methods

- One-stage OR:

  Marginal standardisation over the posterior of each study's baseline
  \\\gamma_s\\ and effect \\\theta_s\\: \\\mathrm{logit}^{-1}(\gamma_s +
  \theta_s) - \mathrm{logit}^{-1}(\gamma_s)\\, averaged across studies.
  `"RD"`, `"ARR"` and `"ATE"` weight studies by the harmonic mean of
  their arm sizes; `"ATT"` weights them by the intervention arm size.

- Two-stage OR and RR:

  Each draw of the pooled effect is applied to every study's observed
  control-arm risk, and the risk differences are averaged across studies
  with the weights above. Studies with no events or only events in the
  control arm use \\(e + 0.5) / (n + 1)\\ as their baseline. Baselines
  are treated as known. Weights use the observed arm sizes, also when a
  design effect is given.

- `baseline_risk`:

  A number replaces these with a single fixed baseline risk, in
  one-stage and two-stage models.

- MD and SMD:

  `"ATE"` and `"ATT"` are the pooled effect.

Without individual participant data, `"ATT"` is an arm-size-weighted
average and not a causal ATT, so interpret it with caution.

With `arm_var`, each intervention-versus-control contrast counts as one
comparison, using the baseline of its study.

Meta-regression fits are not supported. Use
[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md)
for effects at chosen moderator values.

## See also

[`marginal_table()`](https://blmoran.github.io/bayesma/reference/marginal_table.md),
[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md),
and
[`vignette("marginal-effects")`](https://blmoran.github.io/bayesma/articles/marginal-effects.md).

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
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.

bayesma_marginal(fit, "RD", baseline_risk = 0.3)
#> Risk difference
#>   Method: Pooled effect applied to a fixed baseline risk of 0.3
#>   Fit: OR, two stage, random effect
#> 
#>  type      Estimate [95% CrI]      Pr(Benefit)
#>  Pooled    -0.115 [-0.153, -0.072] >0.99      
#>  New study -0.114 [-0.184, -0.021] 0.99       
# }
```
