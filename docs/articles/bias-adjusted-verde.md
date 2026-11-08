# Bias-corrected model (Verde 2021)

## Introduction

Verde (2021) proposed a bias-corrected (BC) meta-analysis model for
combining studies that may be affected by internal-validity bias, such
as poor randomisation, lack of blinding or selective outcome reporting.
Rather than excluding studies at risk of bias, or regressing on a
risk-of-bias score, the model treats each study’s bias status as a
latent quantity and separates the effect of unbiased studies from that
of biased ones.

**bayesma** fits this model with `model_type = "bc_verde"`. A variant in
which the bias status follows each study’s risk-of-bias rating (Jung &
Aloe, 2026) is fitted with `model_type = "bc_jung"`; see [Bias-Adjusted
Models (Jung & Aloe
2026)](https://blmoran.github.io/bayesma/articles/bias-corrected-jung-verde.md).

## Model specification

Each study $`i`$ has a latent bias indicator $`I_i \in \{0, 1\}`$, with
$`\Pr(I_i = 1) = \pi_\text{bias}`$. Unbiased studies come from the usual
random-effects distribution; biased studies come from a distribution
that is shifted and more dispersed:

``` math
y_i \mid I_i = 0 \sim \mathcal{N}\!\left(\mu,\; \tau^2 + s_i^2\right)
```

``` math
y_i \mid I_i = 1 \sim \mathcal{N}\!\left(\mu + \text{sign} \cdot \mu_\beta,\; \tau^2 / q_i + s_i^2\right), \qquad q_i \sim \text{Beta}(\nu, 1)
```

Integrating out $`I_i`$ gives a two-component mixture for each study:

``` math
y_i \sim (1 - \pi_\text{bias})\, \mathcal{N}(\mu,\; \tau^2 + s_i^2) + \pi_\text{bias}\, \mathcal{N}(\mu + \text{sign} \cdot \mu_\beta,\; \tau^2 / q_i + s_i^2)
```

where:

- $`\mu`$ is the **bias-corrected** pooled effect: the mean effect of
  unbiased studies
- $`\tau`$ is the between-study heterogeneity of unbiased studies
- $`\mu_\beta \geq 0`$ is the mean bias, and `sign` its direction
- $`q_i \in (0, 1)`$ inflates the variance of biased studies by
  $`1/q_i`$; with $`\nu < 1`$ most $`q_i`$ are small, so biased studies
  are much more variable
- $`\pi_\text{bias}`$ is the probability that a study is biased

The bias direction is fixed before fitting with `bias_control$direction`
(`"positive"` or `"negative"`). By default it is the direction that
exaggerates benefit: negative when `benefit = "lower"`, positive when
`benefit = "higher"`.

## Priors

| Parameter | Setting | Default |
|----|----|----|
| $`\mu`$ | `mu_prior` | `normal(0, 1)` |
| $`\tau`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) |
| $`\mu_\beta`$ | `bias_control$mu_beta_prior` | `normal(0, 1)` (half-normal) |
| $`\pi_\text{bias}`$ | `bias_control$pi_prior` | `beta(1, 1)`, or elicited from `K` |
| $`\nu`$ | `bias_control$nu` | fixed at 0.5; a prior string makes it a parameter |

### Eliciting the prior for $`\pi_\text{bias}`$

Verde (2021) suggests eliciting the prior for $`\pi_\text{bias}`$ from
the number of studies judged at risk of bias. If $`n_\text{bias}`$ of
$`n`$ studies are at risk, choose $`\text{Beta}(a_0, a_1)`$ so that its
90th percentile is $`n_\text{bias}/n`$ and its median is
$`(n_\text{bias} - K)/n`$. Larger $`K`$ expresses more scepticism that
the flagged studies really are biased.
[`elicit_bias_prior()`](https://blmoran.github.io/bayesma/reference/elicit_bias_prior.md)
does the calculation:

``` r

library(bayesma)

elicit_bias_prior(n_bias = 5, n = 12, K = 2)
```

When `bias_control$K` is set and `rob_var` is given, **bayesma** does
this automatically: high risk-of-bias studies count as biased and
unclear ones as half.

## Bias probability depending on study characteristics

Instead of a common $`\pi_\text{bias}`$, the probability of bias can
depend on study characteristics through a logistic regression:

``` math
\text{logit}(\pi_i) = \alpha_0 + x_i^\top \alpha
```

Give the covariates as a one-sided formula in `bias_control$mods`, with
`bias_control$alpha_prior` (default `normal(0, 3)`) as the prior for the
coefficients. Continuous covariates are centred and scaled.

## Fitting the model

``` r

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

fit_bc <- refit_bayesma(fit, model_type = "bc_verde")
fit_bc
```

With an elicited prior for $`\pi_\text{bias}`$ from the risk-of-bias
ratings:

``` r

fit_bc_k <- refit_bayesma(
  fit,
  model_type = "bc_verde",
  rob_var = Overall,
  bias_control = list(K = 2)
)
```

With the probability of bias depending on a risk-of-bias domain:

``` r

fit_bc_mods <- refit_bayesma(
  fit,
  model_type = "bc_verde",
  bias_control = list(mods = ~ D3)
)
```

## Interpreting results

The printed fit and
[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md)
report:

| Parameter | Interpretation |
|----|----|
| `mu` | Bias-corrected pooled effect (unbiased studies) |
| `prediction` | Effect of a new, unbiased study |
| `tau` | Heterogeneity among unbiased studies |
| Biased-component mean | $`\mu + \text{sign} \cdot \mu_\beta`$ |
| Mean bias (mu_beta) | Average shift of biased studies, on the analysis scale |
| Pr(study biased) | $`\pi_\text{bias}`$, the probability that a study is biased |
| nu (quality weights) | Shown when `nu` is estimated |
| Bias logit | The coefficients of the bias regression, when `bias_control$mods` is used |
| Effective unbiased studies (N+) | The expected number of unbiased studies |
| Pr(\|mu_beta\| \> 2 tau) | Verde’s diagnostic for two well-separated components |

Each study’s posterior probability of being biased is in the `pr_bias`
column of `fit_bc$forest_df`. Compare $`\mu`$ with the uncorrected
random-effects estimate: a shift towards the null indicates that biased
studies inflate the naive estimate.

## Sensitivity

Results depend on the priors for $`\pi_\text{bias}`$ and $`\mu_\beta`$
and on the variance-inflation parameter $`\nu`$, because with few
studies the data say little about which studies are biased. Report the
estimate under at least two settings, e.g. different `K` or `pi_prior`,
and with `nu` fixed and estimated.

## Assumptions

- Bias shifts effects in one known direction.
- Biased studies are more heterogeneous than unbiased ones, by a
  study-specific factor $`1/q_i`$.
- Whether a study is biased does not depend on its true effect.

## Stan code

The likelihood marginalises the bias indicator; `rob[i]` is 1 for every
study in the Verde model, so every study gets the mixture:

``` stan
functions {
  real bc_lp0(real y, real se, real mu, real tau) {
    return normal_lpdf(y | mu, sqrt(square(tau) + square(se)));
  }
  real bc_lp1(real y, real se, real mu_biased, real tau, real q) {
    return normal_lpdf(y | mu_biased, sqrt(square(tau) / q + square(se)));
  }
  real bc_loglik(real y, real se, int rob, real p, real mu, real mu_biased, real tau, real q) {
    if (rob == 0) return bc_lp0(y, se, mu, tau);
    if (rob == 2) return bc_lp1(y, se, mu_biased, tau, q);
    return log_mix(p, bc_lp1(y, se, mu_biased, tau, q), bc_lp0(y, se, mu, tau));
  }
}

parameters {
  real mu;
  real<lower=0> tau;
  real<lower=0> mu_beta;
  vector<lower=0, upper=1>[S] q;
  real<lower=0, upper=1> pi_bias;
}

transformed parameters {
  real mu_biased = mu + bias_sign * mu_beta;
  vector[S] pi_i = rep_vector(pi_bias, S);
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  mu_beta ~ normal(0, 1);
  pi_bias ~ beta(1, 1);
  q ~ beta(nu_q, 1);
  for (i in 1:S) {
    target += bc_loglik(y[i], se[i], rob[i], pi_i[i], mu, mu_biased, tau, q[i]);
  }
}
```

The generated quantities block draws each study’s bias indicator and
bias-corrected effect $`\theta_i`$ from their full conditionals.

## Parameterisation

The study effects are integrated out analytically, so there is no funnel
geometry, and the discrete bias indicators are marginalised with
`log_mix()`. $`\mu_\beta`$ is constrained to be non-negative and the
direction is supplied as data, which removes the label switching that a
free-sign bias would cause.

## Known sampling difficulties

With few studies, or when biased and unbiased studies are not well
separated, $`\pi_\text{bias}`$ and $`\mu_\beta`$ are strongly correlated
and the posterior can be multimodal. **bayesma** warns when a bias model
is fitted to fewer than 10 studies. If
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
reports problems, use a more informative prior for $`\pi_\text{bias}`$
(e.g. via `K`) or $`\mu_\beta`$, and increase `adapt_delta`.

## References

Verde PE (2021). A bias-corrected meta-analysis model for combining
studies of different types and quality. *Biometrical Journal*, 63(8),
1618–1640.

Jung Y, Aloe AM (2026). Domain-specific bias adjustment in Bayesian
meta-analysis. *Research Synthesis Methods*.
