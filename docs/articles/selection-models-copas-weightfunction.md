# Selection models: Copas and weight-function

## Introduction

Selection models address publication bias by modelling the mechanism by
which studies enter (or fail to enter) the published literature. Rather
than adjusting the effect estimate by regression, they build the
publication process into the likelihood, so inference about $`\mu`$
accounts for the studies that are likely to be missing.

**bayesma** implements two families:

1.  The **Copas selection model** (`model_type = "copas"`): a
    latent-variable model in which the chance of publication depends on
    the study’s precision and, through a correlation, on its result.
2.  The **Vevea–Hedges step-function model**
    (`model_type = "selection"`): the chance of publication depends on
    the study’s p-value.

Both are two-stage models and cannot be combined with moderators or
`small_sample` adjustments.

## Copas selection model

### Mechanism

Copas & Shi (2000) model each study as published if a latent selection
variable is positive:

``` math
Z_i = \gamma_0 + \frac{\gamma_1}{s_i} + \delta_i, \qquad \delta_i \sim \mathcal{N}(0, 1)
```

- $`\gamma_0`$ is the baseline propensity to publish (more negative
  means more severe selection overall).
- $`\gamma_1 \geq 0`$ governs how much easier precise (small-$`s_i`$)
  studies are to publish.

The selection variable is correlated with the observed effect through a
bivariate normal:

``` math
\begin{pmatrix} y_i \\ Z_i \end{pmatrix} \sim \mathcal{N}\!\left(\begin{pmatrix} \theta_i \\ \gamma_0 + \gamma_1 / s_i \end{pmatrix},\; \begin{pmatrix} s_i^2 & \rho\,s_i \\ \rho\,s_i & 1 \end{pmatrix}\right)
```

and the likelihood of each published study is conditional on
$`Z_i > 0`$. The correlation $`\rho`$ captures effect-dependent
selection: with $`\rho > 0`$, studies with larger effects are more
likely to be published; with $`\rho < 0`$, studies with smaller effects
are. At $`\rho = 0`$ there is no publication bias, and the model reduces
to the standard random-effects model.

**bayesma** implements the robust Bayesian Copas model of Bai et
al. (2021). The study effects $`\theta_i = \mu + \tau z_i`$ can follow
any of the random-effects distributions (`re_dist`), so heavy tails or
skew in the true effects are not mistaken for selection.

### Priors

Following Bai et al. (2021), the selection parameters have bounded
uniform priors by default:

| Parameter | Default | Setting |
|----|----|----|
| $`\gamma_0`$ | Uniform on $`[-2, 2]`$ | `bias_control$gamma0_range`, `gamma0_prior` |
| $`\gamma_1`$ | Uniform on $`[0, \max_i s_i]`$ | `bias_control$gamma1_max`, `gamma1_prior` |
| $`\rho`$ | Uniform on $`[-1, 1]`$ | `bias_control$rho_prior` |
| $`\mu`$, $`\tau`$ | `normal(0, 1)`, half-`normal(0, 0.5)` | `mu_prior`, `tau_prior` |

The bound on $`\gamma_1`$ keeps $`\gamma_1 / s_i \leq 1`$ for the least
precise study. A prior string in `gamma0_prior`, `gamma1_prior` or
`rho_prior` is added within these bounds. For example, to encode the
expectation that publication favours larger effects:

``` r

fit_copas <- refit_bayesma(
  fit,
  model_type = "copas",
  bias_control = list(rho_prior = "uniform(0, 1)")
)
```

## Vevea–Hedges step-function model

### Mechanism

Vevea & Hedges (1995) model selection as a step function of the p-value.
The p-value scale is cut at `bias_control$steps`, and a study whose
p-value falls in interval $`j`$ is published with relative probability
$`\omega_j`$. The likelihood of a published study is

``` math
f(y_i) = \frac{\mathcal{N}(y_i \mid \mu,\; \tau^2 + s_i^2)\; \omega_{j(i)}}{\sum_j \omega_j \Pr(y \in \text{interval } j \mid \mu, \tau, s_i)}
```

The denominator is the probability that a study with standard error
$`s_i`$ would be published at all, so p-value regions that are
over-represented (e.g. $`p < .025`$) contribute proportionally less to
the estimate of $`\mu`$.

The weights are relative to the most significant interval, whose weight
is fixed at 1. A weight below 1 means results in that interval are
under-published.

### Settings

| Setting | Default | Meaning |
|----|----|----|
| `steps` | `0.025` | p-value cut-points |
| `sides` | `"one"` | one-sided p-values (in `direction`) or two-sided (`"two"`) |
| `direction` | the benefit direction | the direction of a “significant” one-sided result |
| `omega` | `"monotone"` | weights decrease as p increases; `"free"` lets them vary |

With the defaults there is one cut at a one-sided $`p = .025`$ (a
two-sided $`p = .05`$ in the beneficial direction), so the model
estimates a single weight: how much less likely non-significant studies
are to be published than significant ones. More cut-points give a more
flexible selection function but need more studies:

``` r

fit_sel3 <- refit_bayesma(
  fit,
  model_type = "selection",
  bias_control = list(steps = c(0.025, 0.05, 0.5))
)
```

Use two-sided p-values (`sides = "two"`) when significant results in
either direction are likely to be published.

### Priors

With `omega = "monotone"`, the weights are the cumulative sums of a
Dirichlet(1, …, 1) vector, which makes them increase from the least to
the most significant interval and gives a uniform prior over all such
monotone step functions. With `omega = "free"`, each weight is
independent.

## Fitting and comparing selection models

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

fit_copas <- refit_bayesma(fit, model_type = "copas")
fit_sel <- refit_bayesma(fit, model_type = "selection")

fit_copas
fit_sel
```

How much does adjusting for selection change the estimate?
[`pub_bias_d()`](https://blmoran.github.io/bayesma/reference/pub_bias_d.md)
refits the same model without selection and computes the Hellinger
distance $`D`$ between the two posteriors for $`\mu`$ (Bai et al.,
2021), from 0 (no change) to 1 (no overlap):

``` r

d_copas <- pub_bias_d(fit_copas)
d_copas
plot(d_copas)
```

$`D`$ of 0–0.25 is read as negligible publication bias, 0.25–0.5
moderate, 0.5–0.75 high and 0.75–1 very high.

To compare the models’ predictive performance, use leave-one-study-out
cross-validation. The held-out study is predicted *conditional on being
published*, so selection models are scored on the studies they are meant
to describe:

``` r

cmp <- compare_models(random_effects = fit, copas = fit_copas, selection = fit_sel)
compare_table(cmp)
```

Report the bias-adjusted estimates alongside the unadjusted one rather
than choosing between them on predictive grounds alone.

## Interpreting the output

For the Copas model, the printed fit and
[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md)
report:

| Parameter | Interpretation |
|----|----|
| `mu` | Bias-corrected pooled effect |
| `tau` | Between-study heterogeneity |
| `gamma0` | Baseline publication propensity |
| `gamma1` | Precision-dependent selection |
| `rho` | Effect-dependent selection ($`\rho > 0`$: larger effects more likely published) |

For the step-function model:

| Parameter | Interpretation |
|----|----|
| `mu` | Mean of the effect distribution before selection |
| `tau` | Between-study heterogeneity before selection |
| Selection weights | Relative publication probability for each p-value interval |

## Limitations

- Both models need enough studies: with few studies the selection
  parameters are driven by their priors. **bayesma** warns when a bias
  model is fitted to fewer than 10 studies.
- The Copas model assumes a specific form for the selection mechanism.
  If the true mechanism differs, the correction can be imprecise.
- Step-function models assume selection operates only through p-values.
  Selection on the direction or size of the effect, regardless of
  significance, is not captured.
- Neither model can recover information about studies whose
  characteristics are entirely unlike those of the published set.

## Stan code

### Copas

The model block (`stan_code(fit_copas)`); `copas_lpdf()` is the
conditional density of $`y_i`$ given $`Z_i > 0`$:

``` stan
parameters {
  real mu;
  real<lower=0> tau;
  vector[S] z;
  real<lower=gamma0_lo, upper=gamma0_hi> gamma0;
  real<lower=0, upper=gamma1_hi> gamma1;
  real<lower=-1, upper=1> rho;
}

transformed parameters {
  vector[S] theta = mu + tau * z;
  vector[S] mz = gamma0 + gamma1 * inv(se);
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  for (i in 1:S) {
    target += copas_lpdf(y[i] | theta[i], se[i], mz[i], rho);
  }
}
```

### Step-function selection

The selection model shares its Stan engine with the
[mixture](https://blmoran.github.io/bayesma/articles/mixture-model-maier.md)
and
[outlier](https://blmoran.github.io/bayesma/articles/robust-mixture-models.md)
models: it is a one-component mixture with selection switched on.
`comp_logp()` computes the selected-normal log density of each study for
each component; `I[i]` is the study’s p-value interval and `zc` holds
the cut-points on the $`z`$ scale.

``` stan
parameters {
  real mu1;
  vector<lower=gap_min>[M - 1] mu_gap;
  vector<lower=0>[M] tau_k;
  simplex[M] w_k;
  simplex[J + 1] omega_raw;
}

transformed parameters {
  vector[M] mu_k;
  vector[J + 1] omega = rep_vector(1, J + 1);
  mu_k[1] = mu1;
  for (m in 2:M) mu_k[m] = mu_k[m - 1] + mu_gap[m - 1];
  omega = cumulative_sum(omega_raw);
}

model {
  mu_k ~ normal(0, 1);
  tau_k ~ normal(0, 0.5);
  omega_raw ~ dirichlet(rep_vector(1, J + 1));
  for (i in 1:S) {
    target += log_sum_exp(comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign));
  }
}
```

With $`M = 1`$, `mu_k[1]` is $`\mu`$ and `tau_k[1]` is $`\tau`$.

## Parameterisation

**Copas**: the random effects use the same non-centred form as the
standard model. The bounds on $`\gamma_0`$ and $`\gamma_1`$ keep the
selection probabilities away from 0 and 1, where the model is not
identified.

**Step function**: the study effects are integrated out, so there is no
funnel geometry. The monotone weights are built as cumulative sums of a
simplex, which enforces the ordering without constraints on individual
parameters.

## Known sampling difficulties

**Copas**: $`\rho`$ is weakly identified with few studies, and its
posterior often spreads over the whole of $`[-1, 1]`$; this is a
property of the data, not a sampling failure. If there are divergences,
increase `adapt_delta`.

**Step function**: when an interval contains no studies, its weight is
identified only by its prior. **bayesma** starts the chains from
data-based initial values for these models, which avoids most early
numerical problems.

## References

Bai R, Lin L, Boland MR, Chen Y (2021). A robust Bayesian Copas
selection model for quantifying and correcting publication bias.

Copas J, Shi JQ (2000). Meta-analysis, funnel plots and sensitivity
analysis. *Biostatistics*, 1(3), 247–262.

Vevea JL, Hedges LV (1995). A general linear model for estimating effect
size in the presence of publication bias. *Psychometrika*, 60(3),
419–435.
