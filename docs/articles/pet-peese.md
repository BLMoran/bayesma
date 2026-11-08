# PET-PEESE

## Introduction

PET-PEESE (Stanley & Doucouliagos, 2014) is a regression-based method
for detecting and correcting small-study effects — the tendency for
smaller, less precise studies to report larger effects, a pattern
consistent with publication bias or inflated estimates in underpowered
research.

The key insight is that under publication bias, small-sample studies
survive the publication filter only if they produce large effects. This
creates a correlation between standard error and effect size. PET and
PEESE use regression to estimate the effect that would be reported if a
study were infinitely large (i.e., $`SE \to 0`$).

**bayesma** implements a fully Bayesian version of PET-PEESE via
`bayesma(model_type = "pet_peese")`. Both models are random-effects
meta-regressions on the standard error (or its square), so they keep the
random-effects distribution, `re_dist`, of the standard model.

## PET — Precision Effect Test

PET regresses the effect estimate on its standard error:

``` math
y_i \sim \mathcal{N}(\theta_i,\; s_i^2), \qquad \theta_i = \mu + \beta \cdot s_i + \tau z_i
```

The intercept $`\mu`$ estimates the true effect at infinite precision
($`s_i = 0`$). The slope $`\beta`$ captures the association between
standard error and effect size: a positive $`\beta`$ indicates that less
precise studies report larger effects.

$`\tau`$ is the residual between-study heterogeneity, and $`z_i`$
follows the chosen random-effects distribution (standard normal by
default).

**When to use PET**: PET is the correct specification when the true
effect is zero. Its intercept estimate is unbiased in that case. If the
true effect is non-zero, the $`s_i`$ term in the regression absorbs some
of the real effect, biasing the intercept towards zero.

## PEESE — Precision Effect Estimate with Standard Error

PEESE replaces the linear $`s_i`$ term with $`s_i^2`$:

``` math
\theta_i = \mu + \beta \cdot s_i^2 + \tau z_i
```

The quadratic specification is better calibrated when the true effect is
non-zero: the $`s_i^2`$ term is small for all but the least precise
studies, leaving more of the true effect in the intercept. PEESE is
therefore preferred as the primary bias-correction model when prior
evidence suggests a non-zero effect.

## Priors

| Parameter | Argument | Default |
|----|----|----|
| Intercept $`\mu`$ | `mu_prior` | `normal(0, 1)` |
| Heterogeneity $`\tau`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) |
| PET slope $`\beta`$ | `bias_control$pet_prior` | `normal(0, 5)` |
| PEESE slope $`\beta`$ | `bias_control$peese_prior` | `normal(0, 10)` |

The slope priors are wide and symmetric, so they do not enforce the
direction of small-study effects. The PEESE prior is wider because
$`s_i^2`$ is smaller than $`s_i`$, so the same small-study effect needs
a larger coefficient.

## The conditional PET-PEESE rule

Stanley & Doucouliagos (2014) proposed a two-step decision rule:

1.  Fit PET. If the PET intercept is clearly different from zero, fit
    PEESE.
2.  Report the PEESE intercept if PEESE was fitted, otherwise the PET
    intercept.

**bayesma** uses a Bayesian version of this rule by default
(`bias_control$method = "conditional"`). It fits PET, computes the
posterior probability that the PET intercept lies on one side of zero,
$`\max\{\Pr(\mu_\text{PET} > 0), \Pr(\mu_\text{PET} < 0)\}`$, and fits
PEESE if this exceeds `bias_control$threshold` (0.95 by default). The
returned fit is the selected model.

## Fitting PET-PEESE in bayesma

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

fit_pp <- refit_bayesma(fit, model_type = "pet_peese")
fit_pp
```

The printed fit shows which model was selected and why, the PET and (if
fitted) PEESE intercepts, and the posterior for the selected model’s
intercept, slope and $`\tau`$. To force one model, set `method`:

``` r

fit_pet <- refit_bayesma(fit, model_type = "pet_peese", bias_control = list(method = "pet"))
fit_peese <- refit_bayesma(fit, model_type = "pet_peese", bias_control = list(method = "peese"))
```

The details of the selection, including both intercepts and both fits,
are stored in `fit_pp$meta$pet_peese`.

## Interpreting the output

| Parameter    | Interpretation                                            |
|--------------|-----------------------------------------------------------|
| `mu`         | Bias-corrected pooled effect (at SE = 0)                  |
| `prediction` | Effect of a new study with SE = 0                         |
| Slope        | Small-study effect coefficient on SE (PET) or SE² (PEESE) |
| `tau`        | Residual between-study heterogeneity                      |

A slope credible interval that excludes zero is evidence of small-study
effects. The intercept is the quantity to report as the bias-adjusted
effect, alongside the unadjusted estimate.

PET-PEESE intercepts are known to be imprecise with few studies: the
intercept is an extrapolation to $`s_i = 0`$, often well beyond the most
precise study.

## Limitations

- PET-PEESE assumes that small-study effects are the *only* source of
  funnel asymmetry. Genuine small-study effects (e.g., smaller studies
  targeting different populations) can mimic publication bias.
- The method has low power when $`k < 20`$ and performs poorly when
  heterogeneity is large relative to the precision range of the included
  studies. **bayesma** warns when a bias model is fitted to fewer than
  10 studies.
- If true heterogeneity and publication bias both exist, PET-PEESE may
  overcorrect.

## Stan code

PET-PEESE is the random-effects meta-regression with a single moderator,
$`s_i`$ (PET) or $`s_i^2`$ (PEESE). The model block for PET
(`stan_code(fit_pet)`):

``` stan
parameters {
  real mu;
  vector[K] beta;
  real<lower=0> tau;
  vector[S] z;
}

transformed parameters {
  vector[S] theta = mu + X * beta + tau * z;
}

model {
  mu ~ normal(0, 1);
  beta ~ normal(0, 5);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  y ~ normal(theta, se);
}
```

Here `X` is a one-column matrix holding `se` (PET) or `se^2` (PEESE).
Unlike in
[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md),
it is neither centred nor scaled, so that `mu` is the effect at SE = 0.

## Parameterisation

- `mu` is the bias-corrected pooled effect (the effect at $`s_i = 0`$).
- `beta[1]` is the small-study slope: the rate at which effects change
  as the standard error (or variance) increases.
- `tau` is the residual between-study heterogeneity not explained by the
  precision–effect relationship.
- The random effects use the same non-centred parameterisation as the
  standard model, and any `re_dist` can be used.

## Identifiability

PET-PEESE is identified when there is meaningful variation in $`s_i`$
across studies. When all studies have similar precision, the slope
$`\beta`$ is weakly identified and the intercept $`\mu`$ is uncertain.
This is a limitation of the method, not a model specification error.

## Known sampling difficulties

PET-PEESE is a linear regression with random effects and usually samples
efficiently. With few studies the intercept and slope are strongly
correlated, because both are estimated from the same narrow range of
standard errors; this slows mixing but rarely causes divergences.

## References

Stanley TD, Doucouliagos H (2014). Meta-regression approximations to
reduce publication selection bias. *Research Synthesis Methods*, 5(1),
60–78.
