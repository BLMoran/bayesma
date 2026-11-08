# Posterior predictive checks

## Introduction

A posterior predictive check (PPC) evaluates whether the fitted model
can generate data that resemble the observed data. If the model is well
specified, datasets simulated from the posterior predictive distribution
should look like the observed dataset.

PPCs complement model comparison: model comparison tells you which model
predicts best, while PPCs tell you whether a model is adequate at all.

## Running posterior predictive checks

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

pp_check(fit)
```

[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
uses the replicated data `y_rep` that every **bayesma** model draws in
Stan, and plots them against the observed data with
[bayesplot](https://mc-stan.org/bayesplot/).
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
includes the same check as one of its panels.

What is compared depends on the stage:

- **Two-stage models**: the observed study effect sizes (e.g. log-ORs)
  against replicates
  $`y_i^\text{rep} \sim \mathcal{N}(\theta_i, s_i^2)`$.
- **One-stage models**: the observed arm-level data on a comparable
  scale (proportions for binomial, rates for Poisson, means for Gaussian
  likelihoods) against replicated arm-level data.

The replicates are drawn given each study’s own posterior effect
$`\theta_i`$, so these checks mainly test the likelihood and are lenient
about the random-effects distribution. To check the random-effects
distribution itself, use
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
(see [Assessment of RE
Distributions](https://blmoran.github.io/bayesma/articles/re-distribution-assessment.md)).

## Types of check

### Density overlay

The default. Plots the density of the observed data against the
densities of `ndraws` replicated datasets:

``` r

pp_check(fit, type = "dens_overlay", ndraws = 100)
```

If the observed density (dark line) lies within the envelope of
replicated densities (light lines), the model captures the
distributional shape of the data.

### ECDF overlay

The same comparison with empirical cumulative distribution functions,
which is easier to read with few studies:

``` r

pp_check(fit, type = "ecdf_overlay")
```

### Per-study intervals

Plots each study’s observed value against its posterior predictive
interval. Studies whose observed value falls outside their interval are
poorly predicted by the model:

``` r

pp_check(fit, type = "intervals")
```

### Test statistics

Compares a summary statistic $`T`$ of the observed data with its
distribution over the replicated datasets. The posterior predictive
$`p`$-value is

``` math
p_\text{PPC} = P(T(\mathbf{y}^\text{rep}) \geq T(\mathbf{y}) \mid \mathbf{y})
```

Values near 0 or 1 indicate misfit in the aspect of the data that $`T`$
captures.

``` r

pp_check(fit, type = "stat", stat = "mean")
pp_check(fit, type = "stat", stat = "sd")
pp_check(fit, type = "stat", stat = \(y) max(abs(y)))
```

Extra arguments are passed to the underlying `bayesplot::ppc_*()`
function.

### Other bayesplot checks

For checks that
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
does not wrap, take the replicated data from the cmdstanr fit and call
bayesplot directly:

``` r

y <- fit$stan_data$y
yrep <- fit$fit$draws("y_rep", format = "matrix")
bayesplot::ppc_stat_2d(y, yrep, stat = c("mean", "sd"))
```

## Common failure modes

**Heavy tails.** The model predicts too few extreme effects. Try a
Student-$`t`$ random-effects distribution (`re_dist = "student_t"`).

**Skewness.** The observed distribution is asymmetric but the model
predicts a symmetric one. Try a skew-normal random-effects distribution
(`re_dist = "skew_normal"`), and consider small-study effects as a
cause.

**Bimodality.** The observed distribution has two peaks. Try
`re_dist = "two_cluster"` or a mixture model (`model_type = "mixture"`),
and look for a moderator that separates the studies.

**Poor fit of single studies.** One or two studies fall outside their
intervals. Consider the outlier model (`model_type = "outlier"`) and
check those studies’ data.

## Posterior predictive checks vs. model comparison

| Tool | Question |
|----|----|
| [`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html), [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md) | Is this model adequate? |
| [`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md) | Which of these models predicts best? |

A model can pass a PPC but be outperformed by another model. Conversely,
the best model by cross-validation may still fail a PPC if all the
candidates are misspecified in the same way. Use both: PPCs for model
criticism, model comparison for model choice. The leave-one-study-out
calibration in
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
also acts as a cross-validated predictive check: it shows whether
held-out studies fall inside their predictive intervals as often as they
should.
