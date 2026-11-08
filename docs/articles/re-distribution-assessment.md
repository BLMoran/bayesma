# Assessment of random-effects distributions

## Introduction

Choosing between random-effects (RE) distributions (Gaussian,
Student-$`t`$, skew-normal or two-cluster) should not be done by eye. A
forest plot can suggest departures from normality, but it mixes sampling
error with true heterogeneity and is unreliable when $`k`$ is small.

**bayesma** provides two complementary tools:
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md),
which refits a model under each distribution and runs a set of targeted
checks, and leave-one-study-out cross-validation with
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).

## Strategy 1: `check_re_dist()`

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

re_check <- check_re_dist(fit)
re_check
```

[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
refits `fit` under each distribution in `re_dist` (all four by default;
the original fit is reused) and reports five things.

**1. Posterior predictive discrepancies.** For each fit it compares
statistics of the standardised study effects $`z_i`$ with the same
statistics of replicated effects $`z_i^\text{rep}`$ drawn from the
assumed distribution: skewness, kurtosis and the largest $`|z_i|`$. The
discrepancy $`T(z) - T(z^\text{rep})`$ should be centred on zero. A 95%
interval that excludes zero means the assumed shape cannot reproduce
that feature of the estimated effects. Unlike
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html),
which works on the observed data, this targets the random-effects
distribution directly.

**2. PSIS-LOO comparison.** ELPD differences between the distributions,
with the studies that have Pareto $`\hat{k} > 0.7`$ under any of them.

**3. Shape parameters.** The posterior for $`\nu`$ (Student-$`t`$),
$`\alpha`$ and the implied skewness (skew-normal), and the cluster
weights, means, separation and `Pr(two clusters)` (two-cluster).

**4. Impact on inference.** The posterior median and 95% interval of
$`\mu`$, $`\tau`$ and the prediction under each distribution. If they
barely change, the choice of distribution does not matter for the
conclusions.

**5. Interpretation.** A plain-language summary of the four checks, with
an overall verdict.

Every part is also available as a tibble (`re_check$ppc`,
`re_check$loo`, `re_check$pareto_k`, `re_check$shape`,
`re_check$inference`), and the refitted models are in `re_check$fits`.
To check only some distributions:

``` r

check_re_dist(fit, re_dist = c("normal", "student_t"))
```

[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
works for `model_type = "random_effect"`, `"pet_peese"` and `"copas"`.

## Strategy 2: Leave-one-study-out model comparison

Leave-one-study-out cross-validation (LOSO-CV) asks how well each model
predicts a study it has not seen. It refits each model once per study,
so it is slower than
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md),
but it does not rely on the PSIS approximation:

``` r

comparison <- compare_models(
  normal = re_check$fits$normal,
  student_t = re_check$fits$student_t,
  skew_normal = re_check$fits$skew_normal
)

compare_table(comparison)
compare_plot(comparison, type = "calibration")
```

[`compare_table()`](https://blmoran.github.io/bayesma/reference/compare_table.md)
reports the mean LOSO continuous ranked probability score (CRPS) for
each model (lower is better), with the coverage of the held-out
predictive intervals. LOSO-CV suits RE distribution assessment because:

- it directly measures predictive accuracy for new studies, which is
  what the RE distribution governs
- it is defined on the effect-size scale, so it works for one-stage and
  two-stage models alike
- it does not suffer from the influential-observation problems that make
  PSIS-LOO unreliable in small meta-analyses

See [Model Comparison &
Diagnostics](https://blmoran.github.io/bayesma/articles/model-comparison-diagnostics.md).

## Interpreting the results

Differences in LOSO-CRPS of a few hundredths on the log-OR scale are
typically negligible. Prefer the Gaussian unless there is a meaningful
improvement in CRPS, a clear failure in the posterior predictive
discrepancies, or a strong substantive reason to expect heavy tails,
skew or clusters.

Coverage calibration is a useful secondary check. A well-calibrated
model produces 50% prediction intervals that contain about half of the
held-out study effects, 80% intervals that contain 80%, and so on. A
model that misses at every level may have the wrong distributional form.

## When $`k`$ is small

With $`k < 10`$, every one of these checks has low power, and “no
evidence of non-normality” is not evidence of normality.
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
says so in its interpretation. In this situation:

- Default to the Gaussian.
- Report the impact-on-inference table as a sensitivity analysis: if
  $`\mu`$ and the prediction are similar across distributions, the
  conclusion is robust to the choice.
- Report that the RE distribution could not be assessed formally.

## Prior sensitivity

The RE distribution interacts with the prior on $`\tau`$. With the same
$`\tau`$ prior, a heavier-tailed distribution produces wider prediction
intervals. Before attributing a CRPS improvement to the distributional
form, check that it persists across a range of $`\tau`$ priors,
e.g. with `refit_bayesma(fit, tau_prior = "normal(0, 1)")`.

## Recommendation

| $`k`$ | Strategy |
|----|----|
| $`< 10`$ | Gaussian; report [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)’s impact-on-inference table as a sensitivity analysis |
| $`10`$–$`20`$ | Gaussian default; run [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md) |
| $`> 20`$ | [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md), then LOSO-CV on the plausible candidates |
