# Meta-regression

## Introduction

Meta-regression extends the random-effects model by relating
between-study variation in true effects to study-level covariates
(moderators). It is the primary tool for investigating *why* effects
vary across studies.

Common moderators include:

- participant characteristics (mean age, proportion female, disease
  severity)
- intervention characteristics (dose, duration, delivery mode)
- study characteristics (year, risk of bias, country income level)
- outcome characteristics (follow-up duration, outcome instrument)

## Model specification

Let $`x_{ij}`$ denote the $`j`$-th moderator for study $`i`$. The
meta-regression model is

``` math
y_i \mid \theta_i \sim \mathcal{N}(\theta_i,\, s_i^2)
```

``` math
\theta_i = \mu + \sum_{j=1}^{p} \beta_j x_{ij} + u_i, \qquad u_i \sim \mathcal{N}(0, \tau^2)
```

where:

- $`\mu`$ is the intercept: the effect when continuous moderators are at
  their means and factors at their reference levels
- $`\beta_j`$ is the moderating effect of variable $`j`$
- $`\tau`$ is the residual between-study heterogeneity unexplained by
  the moderators

Priors:

``` math
\mu \sim \mathcal{N}(0, 1), \qquad \beta_j \sim \mathcal{N}(0, 1), \qquad \tau \sim \text{Half-Normal}(0, 0.5)
```

The same `beta_prior` applies to every coefficient. Because continuous
moderators are scaled to unit SD by default, $`\mathcal{N}(0, 1)`$ is a
weakly informative prior on the change in effect per SD of the
moderator.

## Fitting meta-regression

[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
takes the moderators as a one-sided formula in `mods`. Everything else
is passed to
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md).

``` r

library(bayesma)

fit_mr <- bayesma_mreg(
  binary_outcome,
  mods = ~ Surgery + Year,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  beta_prior = "normal(0, 1)"
)
fit_mr
bayesma_table(fit_mr)
```

The formula uses standard R syntax, so factors, interactions and
transformations such as `log(dose)` work as in
[`lm()`](https://rdrr.io/r/stats/lm.html). Before fitting, continuous
moderators are centred at their mean and, with `scale_mods = TRUE` (the
default), scaled to unit SD; binary 0/1 columns are left as they are.
Centring makes $`\mu`$ the effect at the moderator means and improves
sampling. In the printed output and
[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md),
coefficients are converted back to the change per one-unit increase in
the moderator on its original scale (a ratio of ORs for ratio measures).

Moderators must have no missing values:
[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
stops with an error rather than silently dropping studies.

## Interpreting coefficients

Each $`\beta_j`$ is the change in the effect (on the analysis scale) per
unit of moderator $`j`$, holding the others fixed. A credible interval
that excludes zero indicates evidence of moderation; the posterior
itself shows how large the moderation plausibly is.

## Effects at chosen moderator values

[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md)
turns the coefficients into the pooled effect at chosen values of one
moderator, $`\mu + x^\top\beta`$, holding the other moderators at their
means (continuous) or reference levels (factors), and the contrasts
between those values. For ratio measures the contrasts are ratios,
e.g. the ratio of ORs between two surgical specialties.

``` r

eff <- mreg_effects(fit_mr, "Surgery", comparisons = "reference")
eff
mreg_table(eff)
mreg_plot(eff)
```

For a continuous moderator, give the values with `at`:

``` r

mreg_effects(fit_mr, "Year", at = c(1975, 1985, 1995))
```

`comparisons = "pairwise"` (the default) contrasts every pair of values;
`"reference"` contrasts each value with the first.

## Categorical moderators

Categorical moderators are dummy-coded automatically, with the first
factor level as the reference. The $`\beta_j`$ for each dummy is the
difference from the reference category;
[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md)
gives the effect within each category directly.

## Residual heterogeneity

A meta-regression model with moderators should be compared to the
intercept-only random-effects model:

- If $`\tau`$ decreases substantially after adding moderators, the
  moderators explain a meaningful proportion of heterogeneity.
- $`R^2_\tau = 1 - \tau^2_\text{adjusted} / \tau^2_\text{unadjusted}`$
  quantifies the proportion of heterogeneity explained. It can be
  computed draw by draw from the two fits, but with few studies it is
  very imprecise.

If $`\tau`$ is still large after adding all measured moderators,
substantial unexplained heterogeneity remains.

## Ecological fallacy

Meta-regression estimates the association between study-level moderators
and study-level effects. This is an ecological association: it does not
identify causal patient-level effects. An intervention that works better
in studies with older mean age does not necessarily work better for
older individuals within any study.

## Common pitfalls

- **Overfitting.** With fewer than 10 studies per coefficient,
  regression estimates are unreliable; **bayesma** warns when this
  happens.
- **Multiple testing.** Testing many moderators inflates false discovery
  rates. Report all tested moderators, not only significant ones.
- **Confounding.** Study-level moderators may be correlated. Interpret
  individual $`\beta_j`$ estimates cautiously when moderators share
  variance.
- **Missing data.** **bayesma** does not drop studies with missing
  moderator values; it stops with an error. Decide explicitly how to
  handle them (complete-case analysis, imputation, or a sensitivity
  analysis).

## Stan code

The model block generated for a two-stage random-effects meta-regression
(`stan_code(fit_mr)`):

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
  beta ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  y ~ normal(theta, se);
}
```

`X` is the centred (and scaled) moderator matrix with the intercept
removed. Moderators can also be used with one-stage models,
common-effect models and the alternative random-effects distributions,
but not with the bias models.

## Parameterisation

`mu` is the intercept: the expected effect when all continuous
moderators are at their centred values (typically mean) and categorical
moderators are at their reference level. **bayesma** always centres
continuous moderators, so this interpretation holds by default.

`tau` is the residual between-study SD unexplained by the moderators.
When $`\tau`$ is substantially smaller than the $`\tau`$ from the
intercept-only model, the moderators account for a meaningful proportion
of heterogeneity.

## Known Sampling Difficulties

Meta-regression posteriors are well-behaved when the moderators are
uncorrelated and the sample size is adequate. Problems arise when:

- Moderators are highly collinear (VIF \> 5): the joint posterior for
  $`\boldsymbol{\beta}`$ is elongated and mixing is slow.
- The design matrix is nearly rank-deficient: Stan will warn of
  numerical issues in the matrix operations.
- $`P`$ is large relative to $`k`$: $`\tau`$ is overparameterised and
  divergences may occur.

## How bayesma calls this model

[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
is a thin wrapper around `bayesma(mods = ...)` that requires a formula,
so a meta-regression reads as one. It builds the design matrix with
[`model.matrix()`](https://rdrr.io/r/stats/model.matrix.html) (dummy
coding for factors, expansion for
[`poly()`](https://rdrr.io/r/stats/poly.html) and interaction terms),
drops the intercept, centres and scales the columns, and passes the
matrix to Stan as `X`. The centring and scaling constants are stored in
`fit$meta$mods_info` and reused by
[`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md).

The fit has class `bayesma_mreg`, and all the usual tools apply:
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md),
[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html),
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
and
[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md),
e.g.

``` r

fit_null <- refit_bayesma(fit_mr, mods = NULL)
```
