# Marginal effects

## Introduction

A pooled odds ratio says how a treatment changes the odds of an outcome.
It does not say how many patients benefit, because that also depends on
how common the outcome is. An odds ratio of 0.7 means very different
things at different baseline risks:

| Baseline risk | Risk with treatment | Risk difference |
|---------------|---------------------|-----------------|
| 0.05          | 0.036               | -0.014          |
| 0.20          | 0.149               | -0.051          |
| 0.50          | 0.412               | -0.088          |

A **marginal effect** averages an effect over a population of baseline
risks, to give a single absolute effect such as a risk difference.
[`bayesma_marginal()`](https://blmoran.github.io/bayesma/reference/bayesma_marginal.md)
calculates it from the posterior draws of a
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
fit. Nothing is refitted, so one fit can give several estimands.

## Estimands

| `estimand` | Quantity | Fits |
|----|----|----|
| `"RD"` | Risk difference: intervention risk minus control risk | OR, RR |
| `"ARR"` | Absolute risk reduction: control risk minus intervention risk | OR, RR |
| `"ATE"` | Average treatment effect | OR, RR, MD, SMD |
| `"ATT"` | Average treatment effect on the treated | OR, RR, MD, SMD |

For OR and RR fits, `"ATE"` is the risk difference. For MD and SMD fits,
`"ATE"` and `"ATT"` are the pooled effect, which is already on an
absolute scale.

Without individual participant data, `"ATT"` is an average weighted by
intervention arm size, not a causal ATT.

## Methods

Let $`w_s`$ be the weight of study $`s`$, scaled to sum to 1. It is the
harmonic mean of the arm sizes for `"RD"`, `"ARR"` and `"ATE"`, and the
intervention arm size for `"ATT"`.

### One-stage models

A one-stage OR model has a posterior for each study’s baseline
$`\gamma_s`$ and effect $`\theta_s`$. For each draw, marginal
standardisation gives:

``` math
\text{RD} = \sum_s w_s \left[\text{logit}^{-1}(\gamma_s + \theta_s) - \text{logit}^{-1}(\gamma_s)\right]
```

### Two-stage models

A two-stage model has no baselines, so each study’s observed control-arm
risk $`p_s`$ is used. For each draw of the pooled log odds ratio
$`\mu`$:

``` math
\text{RD} = \sum_s w_s \left[\text{logit}^{-1}\{\text{logit}(p_s) + \mu\} - p_s\right]
```

For an RR, the term in brackets is $`p_s e^{\mu} - p_s`$, with risks
capped at 1. A study with no events or only events in its control arm
uses $`(e + 0.5) / (n + 1)`$ as $`p_s`$.

### Fixed baseline

`baseline_risk` applies the pooled effect to one baseline risk, in
one-stage and two-stage models. It answers a different question: what is
the effect in a population with this risk?

### A new study

In random-effects models, the `New study` row repeats the calculation
with the predictive effect $`\theta_\text{new}`$. It shows the absolute
effect that a new study of the same mix of baselines could have.

## Example

The output below comes from fits with `seed = 2026`, so your values may
differ slightly.

``` r

library(bayesma)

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
```

The pooled odds ratio is 0.53 (95% CrI 0.40 to 0.70). The risk
difference over the 12 trials is:

``` r

bayesma_marginal(fit, "RD")
```

    Risk difference
      Method: Pooled effect averaged over observed control-arm risks, weighted by the harmonic mean of arm sizes
      Fit: OR, two stage, random effect

     type      Estimate [95% CrI]      Pr(Benefit)
     Pooled    -0.064 [-0.085, -0.040] >0.99
     New study -0.064 [-0.101, -0.013] 0.99

So the treatment lowers the risk of the outcome by about 6.4 percentage
points in this mix of trials.

The one-stage model gives a similar answer here:

``` r

fit_one_stage <- refit_bayesma(fit, stage = "one_stage")
bayesma_marginal(fit_one_stage, "RD")
```

    Risk difference
      Method: Marginal standardisation over study baselines and effects, weighted by the harmonic mean of arm sizes
      Fit: OR, one stage, random effect

     type      Estimate [95% CrI]      Pr(Benefit)
     Pooled    -0.067 [-0.091, -0.044] >0.99
     New study -0.068 [-0.109, -0.013] 0.99

### Absolute risk reduction

`"ARR"` reverses the sign. `Pr(Benefit)` does not change, because the
direction of benefit is reversed with it.

``` r

bayesma_marginal(fit, "ARR")
```

    Absolute risk reduction
      Method: Pooled effect averaged over observed control-arm risks, weighted by the harmonic mean of arm sizes
      Fit: OR, two stage, random effect

     type      Estimate [95% CrI]   Pr(Benefit)
     Pooled    0.064 [0.040, 0.085] >0.99
     New study 0.064 [0.013, 0.101] 0.99

### Clinically important effects

`prob_delta` is a threshold on the scale of the estimand. It adds the
probability that the effect is better than the threshold:

``` r

bayesma_marginal(fit, "ARR", prob_delta = 0.05)
```

    Absolute risk reduction
      Method: Pooled effect averaged over observed control-arm risks, weighted by the harmonic mean of arm sizes
      Fit: OR, two stage, random effect

     type      Estimate [95% CrI]   Pr(Benefit) Pr(Benefit > delta)
     Pooled    0.064 [0.040, 0.085] >0.99        0.89
     New study 0.064 [0.013, 0.101] 0.99        0.79

The direction of benefit comes from the `benefit` argument of the fit.
Set `benefit = "higher"` in
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
for outcomes where more events are better. In that case, use `"RD"`,
where a positive value is a benefit.

### Different baseline risks

Absolute effects are often reported for a low-risk and a high-risk
population:

``` r

c(0.05, 0.1, 0.2, 0.4) |>
  purrr::map(\(risk) {
    bayesma_marginal(fit, "RD", baseline_risk = risk)$summary |>
      dplyr::filter(type == "Pooled") |>
      dplyr::mutate(baseline_risk = risk, .before = 1)
  }) |>
  purrr::list_rbind()
```

      baseline_risk type    median   lower   upper pr_benefit
              <dbl> <chr>    <dbl>   <dbl>   <dbl>      <dbl>
    1          0.05 Pooled -0.0228 -0.0293 -0.0147          1
    2          0.1  Pooled -0.0442 -0.0573 -0.0283          1
    3          0.2  Pooled -0.0826 -0.109  -0.0520          1
    4          0.4  Pooled -0.138  -0.189  -0.0834          1

### Continuous outcomes

For an MD fit, the ATE is the pooled mean difference:

``` r

fit_md <- bayesma(
  cont_outcome,
  measure = "MD",
  study_var = Author,
  year_var = Year,
  mean_ctrl = Mean_Control,
  sd_ctrl = SD_Control,
  n_ctrl = N_Control,
  mean_int = Mean_Intervention,
  sd_int = SD_Intervention,
  n_int = N_Intervention
)

bayesma_marginal(fit_md, "ATE")
```

    Average treatment effect (mean difference)
      Method: Pooled effect
      Fit: MD, two stage, random effect

     type      Estimate [95% CrI]      Pr(Benefit)
     Pooled    -1.060 [-1.663, -0.372] >0.99
     New study -1.072 [-3.135, 1.193]  0.84

## Tables and draws

[`marginal_table()`](https://blmoran.github.io/bayesma/reference/marginal_table.md)
gives a formatted table, and states the method used:

``` r

marginal <- bayesma_marginal(fit, "RD")
marginal_table(marginal)
```

Printed output and tables show probabilities above 0.99 as `>0.99` and
below 0.01 as `<0.01`, because a finite number of draws cannot show that
a probability is exactly 0 or 1. The `summary` holds the numeric values.

The object also holds the `summary` and one row of `draws` per posterior
draw, for your own plots and summaries:

``` r

marginal$summary
marginal$draws
```

      .chain .iteration .draw estimate prediction
       <int>      <int> <int>    <dbl>      <dbl>
    1      1          1     1  -0.0763    -0.0822
    2      1          2     2  -0.0537    -0.0548
    3      1          3     3  -0.0611    -0.0788

For example, the probability that the risk falls by more than 8
percentage points is:

``` r

mean(marginal$draws$estimate < -0.08)
```

## Choosing a baseline

- **Observed baselines** (the default) describe the mix of trials in the
  analysis. Use them when the trials represent the population of
  interest.
- **A fixed `baseline_risk`** describes a chosen population. Use it when
  a cohort or registry gives a better estimate of the risk in the target
  population than the trials do.
- **Weights matter.** In `binary_outcome`, the mean control-arm risk is
  0.24 unweighted but 0.16 with harmonic-mean weights, because the
  larger trials have lower risks. Report the weighting, which the
  printed object and the table state.

## Limitations

- In two-stage models, observed baselines are treated as known, so their
  uncertainty is not carried through. With small trials, the interval
  can be slightly too narrow.
- A common odds ratio does not mean a common risk difference. Marginal
  effects depend on the population of baselines, so they do not
  generalise directly to a population with different risks.
- Weights use the observed arm sizes, also when a design effect is
  given.
- IRR and difference-in-medians fits are not supported.
- Meta-regression fits are not supported. Use
  [`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md)
  for effects at chosen moderator values.
- [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  and
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  fits are not supported.

## References

Deeks JJ (2002). Issues in the selection of a summary statistic for
meta-analysis of clinical trials with binary outcomes. *Statistics in
Medicine*, 21(11), 1575–1600.

Sjölander A (2016). Regression standardization with the R package
stdReg. *European Journal of Epidemiology*, 31(6), 563–574.
