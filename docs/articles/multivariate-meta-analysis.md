# Multivariate meta-analysis

## Introduction

Many systematic reviews report several outcomes per study, for example a
primary efficacy outcome and a secondary or safety outcome. Analysing
each outcome separately ignores the correlation between them, both
within studies (the same patients contribute to every outcome) and
between studies (studies with larger effects on one outcome may have
larger effects on another).

Multivariate meta-analysis models all outcomes jointly. It gives
coherent inference across outcomes, and when some studies do not report
every outcome it lets the reported outcomes inform the missing ones
(“borrowing strength”).

**bayesma** fits multivariate models with
[`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
and its `outcome_var` argument.

## Model specification

Let $`\theta_{sk}`$ be the true effect of the intervention on outcome
$`k = 1, \ldots, K`$ in study $`s`$.

### Within studies

**Two-stage.** Each study’s arm-level summaries are turned into one
contrast per outcome, $`y_{sk}`$. The contrasts of a study are modelled
jointly:

``` math
\mathbf{y}_s \sim \mathcal{N}_K(\boldsymbol{\theta}_s,\; \mathbf{V}_s)
```

The within-study covariance $`\mathbf{V}_s`$ has the contrasts’
variances on the diagonal and, off the diagonal, covariances built from
the **within-study correlation** `rho_w` between outcomes measured on
the same patients.

**One-stage.** The arm-level data are modelled directly, with a baseline
for each study and outcome. For continuous outcomes (MD) the arm means
of a study are multivariate normal with correlation `rho_w`. For count
outcomes (OR, IRR) the arms are modelled with independent binomial or
Poisson likelihoods, so the within-patient correlation is not modelled.

### Between studies

``` math
\boldsymbol{\theta}_s \sim \mathcal{N}_K\!\left(\boldsymbol{\mu},\; \text{diag}(\boldsymbol{\tau})\, \Omega\, \text{diag}(\boldsymbol{\tau})\right)
```

- $`\mu_k`$ is the pooled effect on outcome $`k`$
- $`\tau_k`$ is the between-study SD for outcome $`k`$ (or one common
  $`\tau`$ with `common_tau = TRUE`)
- $`\Omega`$ is the between-study correlation matrix, with an LKJ prior

Studies with several intervention arms can be included through
`arm_var`: arms of the same study are additionally correlated 0.5, as in
[Multi-arm
trials](https://blmoran.github.io/bayesma/articles/multiarm-models.md).

## Priors

| Parameter | Argument | Default |
|----|----|----|
| Pooled effects $`\mu_k`$ | `mu_prior` | `normal(0, 1)` for each |
| Heterogeneity $`\tau_k`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) for each |
| Between-study correlation $`\Omega`$ | `omega_prior` | `lkj_corr_cholesky(2)` |
| Baselines (one-stage) | `gamma_prior` | `normal(0, 2)` for OR and IRR; centred on the observed control means for MD |

The LKJ(2) prior gently favours weak correlations. Larger values
(e.g. `"lkj_corr_cholesky(4)"`) pull $`\Omega`$ more towards the
identity.

The same `mu_prior` and `tau_prior` apply to every outcome, so outcomes
should be on comparable scales (e.g. all log-ORs). For mean differences
on very different scales, standardise the outcomes first or widen the
priors.

## Within-study correlation

The within-study correlation between outcomes is rarely reported.
`rho_w` takes:

- **A single number** (default 0.5), used for every pair of outcomes.
- **A $`K \times K`$ matrix**, with outcomes in the order they first
  appear in the data.

Because it is an assumption, report results under a range of values
(e.g. 0.2, 0.5 and 0.8).

## Data

Long data with one row per study, arm and outcome:

``` r

library(bayesma)

set.seed(2026)
mv_data <- tidyr::expand_grid(
  study = paste("Study", 1:10),
  arm = c("Placebo", "Drug"),
  outcome = c("Pain", "Function")
) |>
  dplyr::mutate(
    n = 60,
    true_mean = dplyr::case_when(
      arm == "Placebo" ~ 5,
      outcome == "Pain" ~ 4,
      outcome == "Function" ~ 4.4
    ),
    sd = 2,
    mean = round(true_mean + rnorm(dplyr::n(), 0, 0.4), 2)
  ) |>
  dplyr::filter_out(study %in% c("Study 9", "Study 10"), outcome == "Function")
```

Studies 9 and 10 do not report Function. Study–outcome combinations
without both a control and an intervention arm are dropped with a
warning.

## Fitting multivariate models

``` r

fit_mv <- bayesma_mv(
  mv_data,
  measure = "MD",
  study_var = study,
  arm_var = arm,
  control = "Placebo",
  outcome_var = outcome,
  mean = mean,
  sd = sd,
  n = n,
  rho_w = 0.5
)
fit_mv
```

The printed fit reports, for each outcome, the pooled effect, the
prediction for a new study, $`\tau_k`$ and $`\Pr(\text{Benefit})`$,
followed by the between-study correlations.

Sensitivity to the within-study correlation and the priors:

``` r

fit_mv_high <- bayesma_mv(
  mv_data,
  measure = "MD",
  study_var = study,
  arm_var = arm,
  control = "Placebo",
  outcome_var = outcome,
  mean = mean,
  sd = sd,
  n = n,
  rho_w = 0.8,
  common_tau = TRUE,
  omega_prior = "lkj_corr_cholesky(4)"
)
```

Joint questions about the outcomes can be answered from the posterior
draws, e.g. the probability that the drug improves both:

``` r

mu <- posterior::as_draws_df(fit_mv$fit$draws("mu"))
mean(mu$`mu[1]` < 0 & mu$`mu[2]` < 0)
```

## Borrowing strength

When an outcome is missing in some studies, the between-study
correlation $`\Omega`$ links it to the reported outcomes, so the pooled
estimate for the less-reported outcome uses information from the other.
This is valid only if outcomes are missing at random: if studies left
out an outcome *because* the result was unfavourable, borrowing strength
will not correct the resulting bias.

## When univariate meta-analysis is adequate

Multivariate meta-analysis adds complexity. It is most useful when:

- outcomes are strongly correlated within or between studies
- some outcomes are missing in some studies
- joint inference across outcomes is needed (e.g. a benefit–harm
  trade-off)

When outcomes are weakly correlated and fully reported, separate
univariate analyses give nearly the same estimates.

## Checking the model

``` r

diagnostics(fit_mv)
pp_check(fit_mv)
trace_plot(fit_mv)
refit_bayesma(fit_mv, rho_w = 0.8)
```

## Limitations

- $`\Omega`$ is estimated from between-study variation. With few studies
  (fewer than 10) or many outcomes (more than 3), it is poorly
  identified and its posterior reflects the LKJ prior.
- The within-study correlation `rho_w` is assumed, not estimated.
- Alternative random-effects distributions (Student-$`t`$, skew-normal)
  and bias models are not available for multivariate models.

## Stan code

`stan_code(fit_mv)` prints the program, which is shared with
[`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md).
For multivariate models (`cov_type == 1`), $`\Omega`$ comes from an
LKJ-distributed Cholesky factor:

``` stan
parameters {
  vector[K] mu;
  vector<lower=0>[re ? (common_tau ? 1 : K) : 0] tau;
  cholesky_factor_corr[cov_type == 1 ? K : 1] L_Omega;
  ...
}

transformed parameters {
  ...
  if (cov_type == 1) {
    Omega = multiply_lower_tri_self_transpose(L_Omega);
  }
  ...
}

model {
  ...
  if (cov_type == 1) L_Omega ~ lkj_corr_cholesky(2);
  ...
}
```

Each study’s random-effects correlation matrix is then $`\Omega`$
restricted to the outcomes it reports, multiplied by 0.5 between
different intervention arms.

## Parameterisation

The Cholesky factor of $`\Omega`$ is sampled instead of $`\Omega`$
itself, and the random effects are non-centred. Studies that report only
some outcomes use the corresponding sub-matrix, so no imputation of
missing outcomes is needed.

## Known sampling difficulties

With few studies, the posterior for $`\Omega`$ is wide and can be slow
to explore, particularly with three or more outcomes. If there are
divergences, use a more concentrated `omega_prior`, set
`common_tau = TRUE`, or increase `adapt_delta`.

## References

Riley RD, Abrams KR, Sutton AJ, Lambert PC, Thompson JR (2007).
Bivariate random-effects meta-analysis and the estimation of
between-study correlation. *BMC Medical Research Methodology*, 7, 3.
