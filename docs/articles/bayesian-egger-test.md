# Bayesian Egger’s test

## Introduction

Egger’s regression (Egger et al., 1997) detects funnel plot asymmetry by
regressing effect estimates on their standard errors. In a symmetric
funnel, the expected pattern without small-study effects, the effect
does not change with the standard error. A slope away from zero
indicates that smaller (less precise) studies report systematically
different effects from larger ones, a pattern consistent with
publication bias or other small-study effects.

**bayesma** implements the Bayesian Egger regression of Shi, Chu & Lin
(2020) with
[`egger()`](https://blmoran.github.io/bayesma/reference/egger.md). It
provides:

- posterior distributions for the intercept and slope, rather than a
  p-value
- multiplicative or additive residual heterogeneity
- for odds ratios, a regression on the *latent true* standard error,
  which removes the false positives that the classic test produces when
  ORs are far from 1

## Model specification

The regression is

``` math
y_i = \alpha + \beta s_i + \varepsilon_i
```

where $`y_i`$ is the effect estimate (e.g. log-OR) and $`s_i`$ its
standard error. $`\alpha`$ is the expected effect of an infinitely
precise study ($`s_i = 0`$), and $`\beta`$ is the small-study effect:
the change in the effect per unit of standard error. $`\beta`$ away from
zero indicates asymmetry.

### Residual heterogeneity

Two models for the error term, chosen with `heterogeneity`:

**Multiplicative** (`"multiplicative"`, the default; Egger’s original
form):
``` math
\varepsilon_i \sim \mathcal{N}(0, \kappa^2 s_i^2)
```
where $`\kappa`$ is a multiplicative overdispersion factor;
$`\kappa = 1`$ is the fixed-effect Egger model.

**Additive** (`"additive"`):
``` math
\varepsilon_i \sim \mathcal{N}(0, s_i^2 + \gamma^2)
```
where $`\gamma`$ is an additive between-study SD, as in the
random-effects model.

Shi et al. found the multiplicative version better powered.

### The latent standard error (odds ratios)

For log odds ratios, the sample standard error depends on the observed
event counts, which also determine the log-OR itself. This builds a
correlation between $`y_i`$ and $`s_i`$ into the data even without any
small-study effect, which inflates the false-positive rate of the
classic test when ORs are away from 1.

With `method = "latent"` (the default for `measure = "OR"`), $`s_i`$ is
replaced by the *true* standard error

``` math
\sigma_i = \sqrt{\frac{1}{n_{0i} p_{0i}(1 - p_{0i})} + \frac{1}{n_{1i} p_{1i}(1 - p_{1i})}}
```

where $`p_{0i}`$ and $`p_{1i}`$ are the true event rates from a Bayesian
random-effects model of the 2×2 tables, fitted jointly with the
regression:

``` math
\text{logit}(p_{0i}) = b_i, \qquad \text{logit}(p_{1i}) = b_i + \delta_i, \qquad \delta_i \sim \mathcal{N}(d, \tau^2)
```

With `method = "sample"` (the only option for other measures), the
reported standard error is used.

### Priors

| Parameter | Argument | Default |
|----|----|----|
| Intercept $`\alpha`$ | `alpha_prior` | `normal(0, 10)` |
| Slope $`\beta`$ | `beta_prior` | `normal(0, 10)` |
| Multiplicative $`\kappa`$ | `kappa_prior` | `normal(0, 2)` (half-normal) |
| Additive $`\gamma`$ | `gamma_prior` | `normal(0, 1)` (half-normal) |
| Mean log-OR $`d`$ (latent) | `d_prior` | `normal(0, 10)` |
| Heterogeneity $`\tau`$ (latent) | `tau_prior` | `normal(0, 1)` (half-normal) |
| Control-arm log-odds $`b_i`$ (latent) | `baseline_prior` | `normal(0, 10)` |

The vague defaults follow Shi et al.

## Fitting Egger’s test

[`egger()`](https://blmoran.github.io/bayesma/reference/egger.md) takes
the same data arguments as
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md).
It can also be given a fitted `bayesma` model, whose data and columns it
reuses:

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

eg <- egger(fit)
eg
plot(eg)
```

Or directly from the data, with other settings:

``` r

eg_add <- egger(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  method = "sample",
  heterogeneity = "additive",
  level = 0.95
)
```

## Interpreting the output

The printed result gives the posterior median and credible interval of
each parameter, $`\Pr(\beta > 0)`$ and $`\Pr(\beta < 0)`$, and a
one-line conclusion:

| Parameter | Interpretation |
|----|----|
| Slope | Small-study effect: change in effect per unit SE |
| Intercept | Expected effect at SE = 0 |
| kappa / gamma | Residual heterogeneity (multiplicative / additive) |
| Pooled log OR, tau | The latent random-effects model (`method = "latent"` only) |

The conclusion is based on whether the `level` credible interval for the
slope (90% by default, following Shi et al.) excludes zero. When it
does, the sign of the slope says which side of the funnel plot studies
are likely missing from. The same information is stored in the result:
`eg$slope`, `eg$small_study_effects`, `eg$missing_side` and
`eg$conclusion`.

$`\Pr(\beta > 0)`$ is a more informative summary than the binary
conclusion: report it alongside the interval.

## Egger plot

[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws the
effect estimates against their standard errors with the fitted
regression line and its credible band, in the orientation of a funnel
plot. With `method = "latent"`, each study is shown at both its sample
and its posterior latent standard error, so you can see how much the
latent model moves them.

## Limitations

Egger’s test has low power when $`k < 10`$;
[`egger()`](https://blmoran.github.io/bayesma/reference/egger.md) warns
in that case. A slope interval that includes zero does not rule out
publication bias; it only shows the data cannot detect asymmetry.

Funnel asymmetry can also arise from causes other than publication bias:
genuine small-study effects, heterogeneity correlated with study size,
or artefacts of the effect-size computation. A positive test should
prompt further investigation with bias-adjusted models
([PET-PEESE](https://blmoran.github.io/bayesma/articles/pet-peese.md),
[selection
models](https://blmoran.github.io/bayesma/articles/selection-models-copas-weightfunction.md))
rather than a reflexive conclusion of publication bias.

## Stan code

`eg$stan_code` holds the generated program. For `method = "sample"` with
multiplicative heterogeneity, the model is:

``` stan
parameters {
  real alpha;
  real beta;
  real<lower=0> kappa;
}

transformed parameters {
  vector[S] s_reg = kappa * se;
}

model {
  alpha ~ normal(0, 10);
  beta ~ normal(0, 10);
  kappa ~ normal(0, 2);
  y ~ normal(alpha + beta * se, s_reg);
}
```

For `method = "latent"`, `se` is replaced by the latent `sigma`,
computed in transformed parameters from the random-effects model of the
2×2 tables, whose binomial likelihood is added to the model block.

## References

Egger M, Davey Smith G, Schneider M, Minder C (1997). Bias in
meta-analysis detected by a simple, graphical test. *BMJ*, 315(7109),
629–634.

Shi L, Chu H, Lin L (2020). A Bayesian approach to assessing small-study
effects in meta-analysis of a binary outcome with controlled false
positive rate. *Research Synthesis Methods*, 11(4), 535–552.
