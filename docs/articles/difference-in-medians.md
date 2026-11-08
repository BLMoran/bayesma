# Difference in medians

## Introduction

Skewed continuous outcomes, such as length of stay, are often reported
as medians with quartiles or ranges rather than as means and standard
deviations. Converting these summaries to means and pooling mean
differences changes the estimand. `measure = "MedD"` pools the
**difference in medians** directly, on the raw scale of the outcome.

## Model specification

The analysis has two stages.

**Stage 1: study estimates.** For each study, the difference in medians
between the intervention and control arms, $`y_i`$, and its standard
error, $`s_i`$, are estimated by quantile estimation (McGrath et al.,
2020), using [metamedian](https://github.com/stmcg/metamedian). In each
arm, a set of parametric distributions is fitted to the reported
summaries by minimising the distance between the observed and the fitted
quantiles, and the best-fitting distribution gives the median and the
standard error. **bayesma** calls

``` r

metamedian::metamedian(data, median_method = "qe", pool_studies = FALSE)
```

with the intervention arm as group 1, so a positive $`y_i`$ means a
higher median in the intervention arm.

**Stage 2: pooling.** The $`(y_i, s_i)`$ enter the usual normal-normal
hierarchical model:

``` math
y_i \mid \theta_i \sim \mathcal{N}(\theta_i,\; s_i^2), \qquad \theta_i \mid \mu, \tau \sim \mathcal{N}(\mu,\; \tau^2)
```

$`\mu`$ is the pooled difference in medians, and $`\tau`$ is the
between-study SD of the true differences, both in the units of the
outcome.

## Data

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
needs one row per study. Each arm needs its sample size (`n_ctrl`,
`n_int`) and one of these sets of summaries:

| Reported | Arguments (shown for the control arm) |
|----|----|
| Minimum, median, maximum | `min_ctrl`, `median_ctrl`, `max_ctrl` |
| First quartile, median, third quartile | `q1_ctrl`, `median_ctrl`, `q3_ctrl` |
| All five | `min_ctrl`, `q1_ctrl`, `median_ctrl`, `q3_ctrl`, `max_ctrl` |
| Mean and SD | `mean_ctrl`, `sd_ctrl` |

Studies can report different summaries: leave the others `NA`, and pass
every column that any study uses. If a study’s summaries cannot be used,
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
stops and names the study.

## Fitting the model

The example uses `dat.age` from **metamedian**: 51 studies comparing the
age of COVID-19 non-survivors (group 1) with survivors (group 2). Some
studies report quartiles and others a mean and SD. Here non-survivors
take the place of the intervention arm.

``` r

library(bayesma)

fit <- bayesma(
  metamedian::dat.age,
  measure = "MedD",
  study_var = author,
  median_ctrl = med.g2,
  median_int = med.g1,
  q1_ctrl = q1.g2,
  q1_int = q1.g1,
  q3_ctrl = q3.g2,
  q3_int = q3.g1,
  mean_ctrl = mean.g2,
  mean_int = mean.g1,
  sd_ctrl = sd.g2,
  sd_int = sd.g1,
  n_ctrl = n.g2,
  n_int = n.g1,
  mu_prior = "normal(0, 50)",
  tau_prior = "normal(0, 25)",
  benefit = "higher"
)
fit
```

          Model: Random Effects
          Stage: Two Stage
     Likelihood: Gaussian
        Measure: MedD
        Studies: 51

    Priors:
      mu    ~ Normal(0, 50)
      tau   ~ Half-Normal(0, 25)

    Pooled Effect (Difference in Medians):
               Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    mu            13.26      0.93    11.42    15.09 1.01      870     1561
    prediction    13.22      6.11     1.06    25.04 1.00     3650     3816

    Heterogeneity:
        Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
    tau     5.96      0.75     4.69     7.59    1     1073     1847

The median age of non-survivors is about 13 years higher. The
frequentist random-effects estimate from
`metamedian::metamedian(metamedian::dat.age, median_method = "qe", method = "REML")`
is 13.22 (95% CI 11.44 to 15.01), with $`\tau = 5.79`$.

The study estimates are in `fit$es`.

## Priors

The effect is on the raw scale of the outcome, so the default priors
(`normal(0, 1)` for $`\mu`$, half-`normal(0, 0.5)` for $`\tau`$) only
suit outcomes where differences of about 1 unit are large. **Set
`mu_prior` and `tau_prior` to suit the units of your outcome.** See
[Prior Predictive
Checks](https://blmoran.github.io/bayesma/articles/prior-predictive-checks.md).

## What else works

After Stage 1, the model only sees $`(y_i, s_i)`$, so the two-stage
tools work as for any other measure: `re_dist`, `small_sample`, the
two-stage bias models, moderators with
[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md),
[`egger()`](https://blmoran.github.io/bayesma/reference/egger.md) (with
the sample standard error),
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md),
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html),
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
and
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).
The returned object has the same structure as for other measures.

One-stage models are not available, because there is no arm-level
likelihood for reported medians.

## Limitations

- $`s_i`$ is treated as known, although it is itself estimated from a
  few summaries, and the estimates rely on the fitted parametric
  distributions. This is most uncertain in small studies and those
  reporting only a range.
- Studies reporting a mean and SD contribute an estimated median from
  the fitted distribution, not an observed one.
- `metamedian`’s `single.family` and `loc.shift` options are left at
  their defaults (`FALSE`).

## References

McGrath S, Sohn H, Steele R, Benedetti A (2020). Meta-analysis of the
difference of medians. *Biometrical Journal*, 62(1), 69–98.

McGrath S, Zhao X, Ozturk O, Katzenschlager S, Steele R, Benedetti A
(2024). metamedian: An R package for meta-analyzing studies reporting
medians. *Research Synthesis Methods*, 15(2), 332–346.
