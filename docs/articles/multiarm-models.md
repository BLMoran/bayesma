# Multi-arm trials

## Introduction

A multi-arm trial randomises participants to three or more arms,
typically a control and two or more active arms (e.g. a low and a high
dose). Including such trials in a pairwise meta-analysis raises two
problems:

1.  **Unit-of-analysis error.** Entering each active arm as a separate
    comparison with the control counts the control arm twice, which
    overstates the precision of the trial.
2.  **Lost information.** Extracting only one active arm, or merging the
    active arms, throws information away.

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
handles both with the `arm_var` argument. It takes one row per study and
arm, gives every intervention arm its own contrast, and accounts for the
control arm that they share.

## What is pooled

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
estimates **one pooled effect** of intervention versus control, using
every intervention arm of every trial. Different intervention arms of
the same trial (e.g. two doses) are treated as exchangeable estimates of
that effect. This is the usual approach when the arms are variants of
the same intervention.

If the arms are different treatments that should be compared with each
other, this is a network meta-analysis problem; use a dedicated package
such as *multinma* or *gemtc*.

## Model specification

Let trial $`s`$ have a control arm and intervention arms
$`j = 1, \ldots, J_s`$, and let $`\theta_{sj}`$ be the true effect
(e.g. log-OR) of arm $`j`$ versus control.

### Two-stage

Each arm is summarised on the link scale (log-odds for OR, log-risk for
RR, log-rate for IRR, mean for MD), and the contrasts $`y_{sj}`$ with
the control are formed. Contrasts that share a control arm are
correlated: their within-study covariance has the control arm’s variance
off the diagonal. The contrasts of a trial are modelled jointly:

``` math
\mathbf{y}_s \sim \mathcal{N}(\boldsymbol{\theta}_s,\; \mathbf{V}_s)
```

### One-stage

The arm-level data are modelled directly with a binomial (OR), Poisson
(IRR) or normal (MD) likelihood, with a baseline $`\gamma_s`$ for the
control arm of each trial:

``` math
\text{logit}(p_{s0}) = \gamma_s, \qquad \text{logit}(p_{sj}) = \gamma_s + \theta_{sj}
```

The shared control arm enters the likelihood once, so there is no double
counting. A one-stage model is not available for RR.

### Random effects

``` math
\theta_{sj} = \mu + \tau u_{sj}, \qquad \text{Cor}(u_{sj}, u_{sj'}) = 0.5 \text{ for } j \neq j'
```

The correlation of 0.5 between arms of the same trial is the standard
consistency assumption for multi-arm trials (common heterogeneity across
arms). With `model_type = "common_effect"`, $`\theta_{sj} = \mu`$.

## Priors

| Parameter | Argument | Default |
|----|----|----|
| Pooled effect $`\mu`$ | `mu_prior` | `normal(0, 1)` |
| Heterogeneity $`\tau`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) |
| Baselines $`\gamma_s`$ (one-stage) | `gamma_prior` | `normal(0, 2)` for OR and IRR; centred on the observed control means for MD |

## Data

With `arm_var`,
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
takes **long** data with one row per trial and arm. For binary outcomes
it needs the events and sample size of each arm:

``` r

library(bayesma)

arms <- tibble::tribble(
  ~study,   ~arm,        ~events, ~n,
  "Adams",  "Placebo",   30,      100,
  "Adams",  "Low dose",  22,      100,
  "Adams",  "High dose", 18,      98,
  "Baker",  "Placebo",   41,      150,
  "Baker",  "Low dose",  30,      148,
  "Chen",   "Placebo",   25,      80,
  "Chen",   "High dose", 14,      82,
  "Davis",  "Placebo",   55,      200,
  "Davis",  "Low dose",  44,      196,
  "Davis",  "High dose", 35,      201,
  "Evans",  "Placebo",   19,      60,
  "Evans",  "Low dose",  15,      62,
  "Foster", "Placebo",   36,      120,
  "Foster", "High dose", 21,      118
)
```

`control` names the value of `arm_var` that marks the control arm.
Two-arm trials can be mixed freely with multi-arm ones. For RR, give
`events` and `n`; for IRR, give `events` and `exposure`; for MD, give
`mean`, `sd` and `n`.

## Fitting multi-arm models

``` r

fit_arms <- bayesma(
  arms,
  measure = "OR",
  study_var = study,
  arm_var = arm,
  control = "Placebo",
  events = events,
  n = n
)
fit_arms
```

The printed fit reports the number of studies and contrasts as well as
the pooled effect, the prediction for a new trial, $`\tau`$ and
$`\Pr(\text{Benefit})`$. Here the pooled odds ratio is 0.61 (95% CrI
0.46 to 0.79), and the one-stage model gives 0.60 (0.46 to 0.77):

``` r

fit_arms_1s <- refit_bayesma(fit_arms, stage = "one_stage")
```

`fit_arms$forest_df` has one row per contrast. A trial with several
intervention arms is labelled with its arm, such as `Adams: Low dose`,
and a two-arm trial is labelled with the study alone.

### Other options

`arm_var` combines with the common-effect model, moderators,
small-sample adjustments, design effects and PET-PEESE:

``` r

refit_bayesma(fit_arms, model_type = "common_effect")
refit_bayesma(fit_arms, small_sample = "hksj")
refit_bayesma(fit_arms, model_type = "pet_peese")
refit_bayesma(fit_arms, mods = ~ arm)
```

Moderator values come from the row of the intervention arm, so they can
vary by arm, as with dose. `design_effect` needs one value per study and
a two-stage model. HKSJ uses a multivariate $`t`$ likelihood for the
contrasts of a trial, which reduces to the usual form for two-arm
trials.

## Checking the model

The usual tools work on these fits:

``` r

diagnostics(fit_arms)
pp_check(fit_arms)
trace_plot(fit_arms)
bayesma_table(fit_arms)
bayesma_marginal(fit_arms, "RD")
egger(fit_arms)
```

[`egger()`](https://blmoran.github.io/bayesma/reference/egger.md) uses
reported standard errors (`method = "sample"`), and keeps the
within-study covariance of each trial’s contrasts.

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
holds out a whole trial at a time in LOSO-CV, and scores each of its
contrasts. `log_lik` is computed per trial, so PSIS-LOO also leaves out
one trial at a time:

``` r

fit_arms_ce <- refit_bayesma(fit_arms, model_type = "common_effect")
compare_models(random = fit_arms, common = fit_arms_ce)
```

## Limitations

- All intervention arms are pooled into one effect. Use network
  meta-analysis to compare different treatments.
- The correlation of 0.5 between arms of the same trial assumes equal
  heterogeneity across arms.
- With few trials, $`\tau`$ is weakly identified and its posterior
  reflects the prior.
- The one-stage model and `design_effect` cannot be combined, because
  effective counts are not whole numbers.
- `arm_var` is not yet available with `re_dist`, `rob_var`, the
  bias-corrected, Copas, selection, mixture and outlier models, or
  [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
  and `egger(method = "latent")`.

## Stan code

`stan_code(fit_arms)` prints the program. Each contrast has a random
effect built from one term shared within the trial and one for the
contrast:

``` stan
parameters {
  real mu;
  real<lower=0> tau;
  vector[S] z_study;
  vector[C] z_contrast;
}

transformed parameters {
  vector[C] theta = rep_vector(mu, C) + tau * sqrt(0.5) * (z_study[contrast_study] + z_contrast);
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  z_study ~ std_normal();
  z_contrast ~ std_normal();
  for (s in 1:S) {
    int a = start[s];
    int b = start[s] + len[s] - 1;
    y[a:b] ~ multi_normal_cholesky(theta[a:b], L_V[a:b, a:b]);
  }
}
```

`L_V` is the Cholesky factor of the within-study covariance. The
one-stage program adds a baseline for each trial and replaces the
multivariate normal with the arm-level likelihood.

Each $`\theta_{sj}`$ then has variance $`\tau^2`$, and two contrasts of
the same trial have correlation 0.5.

## Parameterisation

Random effects are non-centred, which avoids the funnel geometry near
$`\tau = 0`$. In one-stage models, the baselines use an
offset/multiplier parameterisation centred on each control arm’s crude
estimate, which improves sampling when baselines are well estimated.

## Known sampling difficulties

These models usually sample well. With few trials and a small $`\tau`$,
increase `adapt_delta` if there are divergent transitions (sampler
arguments are passed to cmdstanr through `...`).
