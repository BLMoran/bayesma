# Common-effect model

## Introduction

The common-effect model is the simplest Bayesian meta-analysis model. It
assumes that every study in the synthesis estimates the same underlying
true effect $`\theta`$, and that observed differences between studies
arise entirely from sampling error.

This assumption is strong. It implies that if every study had infinite
sample size, all estimates would converge on the same value. In practice
it is most defensible when:

- studies share the same population, intervention, comparator, and
  outcome
- $`k`$ is small and between-study variation cannot be reliably
  estimated
- a sensitivity check against random-effects estimates is wanted

When heterogeneity is plausible, prefer a random-effects model with
informative priors on $`\tau`$.

## Model specification

Let $`y_i`$ denote the effect estimate from study $`i = 1, \ldots, k`$,
and $`s_i`$ its known standard error. The common-effect likelihood is

``` math
y_i \mid \theta \sim \mathcal{N}(\theta,\, s_i^2)
```

A weakly informative prior is placed on the shared effect:

``` math
\theta \sim \mathcal{N}(0,\, \sigma_\theta^2)
```

where $`\sigma_\theta`$ is set to reflect plausible effect magnitudes on
the analysis scale (log-OR, SMD, etc.). The default in **bayesma** is
$`\mathcal{N}(0, 1)`$.

The posterior is

``` math
\theta \mid \mathbf{y} \propto \mathcal{N}(0, \sigma_\theta^2) \prod_{i=1}^{k} \mathcal{N}(y_i \mid \theta, s_i^2)
```

For a conjugate Gaussian prior the posterior is also Gaussian:

``` math
\theta \mid \mathbf{y} \sim \mathcal{N}\!\left(\hat{\mu},\, \hat{\sigma}^2\right)
```

``` math
\hat{\sigma}^{-2} = \sigma_\theta^{-2} + \sum_{i=1}^{k} s_i^{-2}, \qquad
\hat{\mu} = \hat{\sigma}^2 \sum_{i=1}^{k} \frac{y_i}{s_i^2}
```

This is precision-weighted averaging: studies with smaller standard
errors contribute more to the posterior.

## The two-stage common-effect model

In two-stage meta-analysis the raw outcome data are first summarised to
$`(y_i, s_i)`$ and then combined using the Gaussian likelihood above.
This is the default in **bayesma** (`stage = "two_stage"`) for every
effect measure.

## The one-stage common-effect model

For binary outcomes, two-stage analysis discards within-study
information by treating $`s_i`$ as known. The one-stage common-effect
model replaces the normal approximation with the exact binomial
likelihood:

``` math
r_{ij} \sim \text{Binomial}(n_{ij},\, \pi_{ij}), \quad j \in \{\text{ctrl}, \text{trt}\}
```

``` math
\text{logit}(\pi_{ij}) = \gamma_i + \theta \cdot \mathbb{1}[j = \text{trt}]
```

where $`\gamma_i`$ are study-specific baseline log-odds (nuisance
parameters, each with an independent prior set by `gamma_prior`) and
$`\theta`$ is the common log-odds ratio. The baselines are not pooled,
so differences in baseline risk between studies are absorbed by the
$`\gamma_i`$ and do not leak into $`\theta`$.

## Estimands

The posterior for $`\theta`$ lives on the analysis scale (log-OR,
log-RR, SMD, etc.). **bayesma** reports the posterior mean and
equal-tailed 95% credible interval and, for ratio measures,
back-transforms to the natural scale (OR, RR, IRR).

## Prior sensitivity

Because the common-effect model has a single parameter, the posterior is
sensitive to $`\sigma_\theta`$ only when $`k`$ is very small or standard
errors are large. A sensitivity check with wider and narrower priors
(e.g., $`\mathcal{N}(0, 0.5)`$ and $`\mathcal{N}(0, 2)`$) is
recommended.

## Limitations

The common-effect model does not estimate between-study heterogeneity.
If heterogeneity exists, the pooled estimate $`\hat{\mu}`$ is still
consistent but its posterior credible interval is too narrow — it
quantifies uncertainty about the study-average effect, not the
distribution of effects across a target population of studies.

For most applied meta-analyses, a random-effects model is the preferred
starting point. The common-effect model is best viewed as a boundary
case and a diagnostic tool.

## Fitting the model

``` r

library(bayesma)

fit_ce <- bayesma(
  binary_outcome,
  measure = "OR",
  model_type = "common_effect",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  mu_prior = "normal(0, 1)"
)
fit_ce
```

Priors are written as Stan sampling statements without the `~`. For a
sensitivity check, refit with a different prior:

``` r

fit_ce_wide <- refit_bayesma(fit_ce, mu_prior = "normal(0, 2)")
```

The one-stage version only needs `stage = "one_stage"`; the baseline
prior is set with `gamma_prior`:

``` r

fit_ce_1s <- refit_bayesma(fit_ce, stage = "one_stage", gamma_prior = "normal(0, 2)")
```

## Stan code

`stan_code(fit_ce)` prints the program **bayesma** generated. For the
two-stage common-effect model:

``` stan
data {
  int<lower=1> S;
  vector[S] y;
  vector<lower=0>[S] se;
}

parameters {
  real mu;
}

transformed parameters {
  vector[S] theta = rep_vector(mu, S);
}

model {
  mu ~ normal(0, 1);
  y ~ normal(theta, se);
}

generated quantities {
  vector[S] y_rep = to_vector(normal_rng(theta, se));
  vector[S] log_lik;
  for (i in 1:S) {
    log_lik[i] = normal_lpdf(y[i] | theta[i], se[i]);
  }
}
```

`y_rep` feeds the posterior predictive checks in
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html)
and
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md),
and `log_lik` feeds PSIS-LOO in
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md).

## Parameterisation

- The prior $`\mu \sim \mathcal{N}(0, 1)`$ is weakly informative on the
  log-OR or SMD scale. For effects on other scales (e.g. raw mean
  differences in physical units), widen it,
  e.g. `mu_prior = "normal(0, 10)"`, so that it covers the plausible
  range of effects.
- The common-effect model has a single parameter. With $`k \geq 5`$, the
  likelihood dominates the prior and the posterior is largely
  data-driven.
- There is no $`\tau`$ and no random-effects structure, so no
  non-centred parameterisation is needed.

## Identifiability

The model is identified with a single study ($`k = 1`$). As $`k`$
increases, the posterior for $`\mu`$ concentrates around the
precision-weighted average of the $`y_i`$.

## Known sampling difficulties

None. The posterior is unimodal and near-Gaussian, and the sampler mixes
rapidly with the default settings.

## How bayesma computes the data

For two-stage models,
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
computes $`y_i`$ and $`s_i`$ from the arm-level columns before passing
them to Stan. For OR, RR and IRR, a continuity correction of 0.5 is
added to every cell of a study with a zero cell. The effect sizes are
stored in `fit_ce$es`, and the data passed to Stan in
`fit_ce$stan_data`.
