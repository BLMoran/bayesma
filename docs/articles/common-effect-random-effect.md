# Gaussian random-effects model

## Introduction

The Gaussian random-effects model is the default meta-analysis model in
**bayesma**. It assumes that the true effects across studies are
exchangeable draws from a normal distribution, with between-study
variability governed by a heterogeneity parameter $`\tau`$. This is the
correct starting point when there is no strong reason to assume that
every study estimates an identical effect.

The common-effect model (all studies share one $`\theta`$) is a limiting
case at $`\tau = 0`$. See [Common-Effect
Model](https://blmoran.github.io/bayesma/articles/common-effect-model.md)
for when it is preferable.

## Model specification

Let $`y_i`$ be the effect estimate and $`s_i`$ the known standard error
from study $`i = 1, \ldots, k`$. The two-level hierarchy is:

**Likelihood:**
``` math
y_i \mid \theta_i \sim \mathcal{N}(\theta_i,\; s_i^2)
```

**Random-effects distribution:**
``` math
\theta_i \mid \mu, \tau \sim \mathcal{N}(\mu,\; \tau^2)
```

Marginalising over the study-specific effects $`\theta_i`$ gives the
integrated likelihood used for inference:

``` math
y_i \mid \mu, \tau \sim \mathcal{N}(\mu,\; s_i^2 + \tau^2)
```

Studies with smaller $`s_i`$ still receive more weight, but the weight
differential narrows as $`\tau`$ grows.

## Priors

**bayesma** defaults:

``` math
\mu \sim \mathcal{N}(0,\; 1), \qquad \tau \sim \text{Half-Normal}(0,\; 0.5)
```

`tau` is declared with a lower bound of zero, so
`tau_prior = "normal(0, 0.5)"` is a half-normal. It puts most prior mass
on small-to-moderate heterogeneity: on log-OR or SMD scales, $`\tau`$
above 1 is already very large. Priors are Stan sampling statements
without the `~`:

``` r

fit_re <- bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)"
)
```

A heavier-tailed prior such as `tau_prior = "cauchy(0, 0.5)"`
(half-Cauchy) or `"student_t(3, 0, 0.5)"` can be used instead. See
[Prior Predictive
Checks](https://blmoran.github.io/bayesma/articles/prior-predictive-checks.md)
for guidance on choosing priors.

## Fitting the model

`model_type = "random_effect"` is the default, so the call above fits
the Gaussian random-effects model. Printing the fit shows the model
formula, the priors, and the posterior for $`\mu`$, the prediction for a
new study, $`\tau`$ and $`\Pr(\text{Benefit})`$, with $`\hat{R}`$ and
effective sample sizes:

``` r

fit_re
bayesma_table(fit_re)   # the same results as a gt table
```

## Key estimands

### Overall effect $`\mu`$

The posterior for $`\mu`$ quantifies the mean of the distribution of
true effects. This is the best estimate of what a new, exchangeable
study would find on average.

### Between-study heterogeneity $`\tau`$

$`\tau`$ is the standard deviation of the true-effect distribution.
Larger $`\tau`$ means more variation in true effects across studies.
Examine the posterior for $`\tau`$ directly: if it has substantial mass
near zero, the data are consistent with negligible heterogeneity.
$`\tau`$ is reported on the analysis scale (e.g. log-OR).

### Prediction for a new study

**bayesma** draws the true effect of a new, exchangeable study,
$`\theta_\text{new} \sim \mathcal{N}(\mu, \tau^2)`$, at every MCMC
iteration. Its posterior (the `prediction` row) is the Bayesian
prediction interval. It is wider than the credible interval for $`\mu`$
because it includes between-study variation and the uncertainty in
$`\tau`$.

### Probability of benefit

`Pr(Benefit)` is the posterior probability that $`\mu`$ lies on the
beneficial side of the null. Set `benefit = "higher"` when larger values
of the measure favour the intervention. `prob_delta` adds
$`\Pr(\text{Benefit} > \delta)`$ for a clinically relevant threshold,
and `rope_level` adds the probabilities below, within and above a region
of practical equivalence.

## Assumptions

The Gaussian random-effects model assumes:

1.  **Exchangeability**: the true effects $`\theta_i`$ are drawn from
    the same distribution. This requires that the studies are
    sufficiently similar in population, intervention, comparator, and
    outcome to justify pooling.
2.  **Normal random-effects distribution**: the distribution of true
    effects is symmetric. When this is implausible — for example, when
    outlier studies are suspected — consider [Alternative RE
    Distributions](https://blmoran.github.io/bayesma/articles/random-effects-distributions.md)
    or [RE Mixture
    Models](https://blmoran.github.io/bayesma/articles/robust-mixture-models.md).
3.  **Known within-study variances**: $`s_i^2`$ is treated as fixed at
    the estimated value. This approximation deteriorates for very small
    studies.

## Checking the model

``` r

diagnostics(fit_re)                  # trace, posterior predictive, autocorrelation, sampler checks
pp_check(fit_re, type = "intervals") # per-study posterior predictive intervals
check_re_dist(fit_re)                # is a normal random-effects distribution adequate?
```

See [Convergence
Diagnostics](https://blmoran.github.io/bayesma/articles/convergence-diagnostics.md),
[Posterior Predictive
Checks](https://blmoran.github.io/bayesma/articles/posterior-predictive-checks.md)
and [Assessment of RE
Distributions](https://blmoran.github.io/bayesma/articles/re-distribution-assessment.md).

## Choosing between common-effect and random-effects

The random-effects model is the appropriate default for most
meta-analyses. Reserve the common-effect model for planned sensitivity
analyses, when exchangeability is genuinely implausible to question
(e.g., replications of the same study by the same team), or when the
number of studies is very small and $`\tau`$ cannot be estimated
reliably.

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
compares the two by leave-one-study-out cross-validation: how well each
model predicts a study it has not seen.

``` r

fit_ce <- refit_bayesma(fit_re, model_type = "common_effect")
cmp <- compare_models(random = fit_re, common = fit_ce)
compare_table(cmp)
```

## Stan code

`stan_code(fit_re)` prints the generated program. The model is:

``` stan
parameters {
  real mu;
  real<lower=0> tau;
  vector[S] z;
}

transformed parameters {
  vector[S] theta = mu + tau * z;
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  y ~ normal(theta, se);
}
```

The generated quantities block also draws `theta_new` (the prediction),
`y_rep` (for posterior predictive checks), `log_lik` (for PSIS-LOO), and
the discrepancy statistics used by
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md).

## Parameterisation

The non-centred `z` parameterisation separates $`\tau`$ from the shape
of the random effects. When $`\tau`$ is near zero, the centred
parameterisation (using `u` directly) creates a funnel-shaped posterior
where the $`\theta_i - \mu`$ must all approach zero together as
$`\tau \to 0`$. The non-centred parameterisation avoids this by sampling
$`z`$ on a fixed $`\mathcal{N}(0,1)`$ scale.

## Identifiability

When $`k < 5`$, $`\tau`$ is weakly identified. The posterior for
$`\tau`$ reflects the prior more heavily. In this case:

- Report the sensitivity of conclusions to the $`\tau`$ prior.
- Consider using a more informative $`\tau`$ prior from an external
  source (e.g., Turner et al. 2015).
- The posterior mean of $`\mu`$ is still a valid estimator, but its
  credible interval may be misleading.

## Known Sampling Difficulties

The funnel-shaped posterior near $`\tau = 0`$ can cause divergent
transitions in the centred parameterisation. The non-centred
parameterisation (used by default) resolves this in most cases. If
divergences persist:

- Increase `adapt_delta`, e.g. `bayesma(..., adapt_delta = 0.99)`;
  sampler arguments are passed through to cmdstanr.
- Place a more informative prior on $`\tau`$ (e.g. `"normal(0, 0.5)"`
  instead of `"cauchy(0, 0.5)"`).

## How bayesma calls this model

This is the model for `model_type = "random_effect"` with
`re_dist = "normal"`, the defaults. Two-stage models have one row per
study. One-stage models (`stage = "one_stage"`) have one row per arm,
with study baselines $`\gamma_i`$; see [One-Stage vs Two-Stage
Models](https://blmoran.github.io/bayesma/articles/one-stage-two-stage-binary-jackson.md).
