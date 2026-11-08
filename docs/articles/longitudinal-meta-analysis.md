# Longitudinal meta-analysis

## Introduction

Many interventions have effects that change over time. When studies
report outcomes at several follow-up times, a longitudinal meta-analysis
estimates the effect at each time point jointly, instead of picking one
time point per study or analysing each time point separately.

It answers questions such as:

- Does the treatment effect grow, decay or persist over time?
- At which follow-up time is the effect largest?
- Is the long-term effect different from the short-term effect?

**bayesma** fits longitudinal models with
[`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
and its `time_var` argument.

## Model specification

Let $`\theta_{st}`$ be the true effect in study $`s`$ at time $`t`$, for
the distinct time points $`t_1 < t_2 < \dots < t_K`$ found in the data.
**bayesma** estimates a separate pooled effect $`\mu_t`$ at each time
point; it does not impose a parametric trajectory, so the shape of the
effect over time is whatever the data show.

### Within studies

**Two-stage.** Each study’s arm-level summaries give one contrast per
time point, $`y_{st}`$, modelled jointly:

``` math
\mathbf{y}_s \sim \mathcal{N}(\boldsymbol{\theta}_s,\; \mathbf{V}_s)
```

Repeated measurements on the same patients are correlated. The
within-study correlation decays with the time between measurements as an
AR(1) process:

``` math
\text{Cor}(y_{st}, y_{st'}) = \rho_w^{|t - t'| / \Delta}
```

where $`\Delta`$ is the smallest gap between time points in the data and
$`\rho_w`$ is set with `rho_w` (default 0.5).

**One-stage.** The arm-level data are modelled directly, with a baseline
for each study and time point. For MD the arm means are multivariate
normal with the AR(1) correlation above; for OR and IRR the arms are
modelled with independent binomial or Poisson likelihoods.

### Between studies

``` math
\theta_{st} = \mu_t + \tau_t u_{st}, \qquad \text{Cor}(u_{st}, u_{st'}) = \phi^{|t - t'| / \Delta}
```

- $`\mu_t`$ is the pooled effect at time $`t`$
- $`\tau_t`$ is the between-study SD at time $`t`$ (or one common
  $`\tau`$ with `common_tau = TRUE`)
- $`\phi`$ is the between-study AR(1) correlation per time step: how
  strongly a study’s deviation from the average at one time carries over
  to the next

Studies can report any subset of the time points; each contributes the
time points it has. Studies with several intervention arms can be
included through `arm_var`, as in [Multi-arm
trials](https://blmoran.github.io/bayesma/articles/multiarm-models.md).

## Priors

| Parameter | Argument | Default |
|----|----|----|
| Effects $`\mu_t`$ | `mu_prior` | `normal(0, 1)` for each |
| Heterogeneity $`\tau_t`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) for each |
| AR(1) correlation $`\phi`$ | `ar_prior` | `beta(2, 2)` |
| Baselines (one-stage) | `gamma_prior` | `normal(0, 2)` for OR and IRR; centred on the observed control means for MD |

## Data

Long data with one row per study, arm and time point. The time column
must be numeric and measured from the same origin in the same units
across studies:

``` r

library(bayesma)

set.seed(2026)
long_data <- tidyr::expand_grid(
  study = paste("Trial", 1:8),
  arm = c("Control", "Treatment"),
  week = c(4, 12, 24)
) |>
  dplyr::mutate(
    n = 100,
    log_or = dplyr::if_else(
      arm == "Treatment",
      c(`4` = -0.6, `12` = -0.4, `24` = -0.2)[as.character(week)],
      0
    ),
    events = rbinom(dplyr::n(), n, plogis(qlogis(0.3) + log_or))
  ) |>
  dplyr::filter_out(study %in% c("Trial 7", "Trial 8"), week == 24)
```

Trials 7 and 8 have no week-24 follow-up.

## Fitting longitudinal models

``` r

fit_long <- bayesma_long(
  long_data,
  measure = "OR",
  study_var = study,
  arm_var = arm,
  control = "Control",
  time_var = week,
  events = events,
  n = n
)
fit_long
```

The printed fit reports, for each time point, the pooled effect, the
prediction for a new study, $`\tau_t`$ and $`\Pr(\text{Benefit})`$,
followed by the posterior for $`\phi`$.

The one-stage version, with a different prior for $`\phi`$:

``` r

fit_long_1s <- bayesma_long(
  long_data,
  measure = "OR",
  stage = "one_stage",
  study_var = study,
  arm_var = arm,
  control = "Control",
  time_var = week,
  events = events,
  n = n,
  ar_prior = "beta(2, 2)"
)
```

## Estimands

Questions about the time course are answered from the joint posterior of
the $`\mu_t`$. For example, the probability that the effect at week 24
is weaker (closer to the null) than at week 4:

``` r

mu <- posterior::as_draws_df(fit_long$fit$draws("mu"))
mean(mu$`mu[3]` > mu$`mu[1]`)
```

`mu[k]` is the effect at the $`k`$-th time point in increasing order
(here weeks 4, 12 and 24).

## Checking the model

``` r

diagnostics(fit_long)
pp_check(fit_long)
trace_plot(fit_long)
refit_bayesma(fit_long, rho_w = 0.8)
```

## Limitations

- Effects are estimated at the time points in the data, not as a smooth
  trajectory. Time points reported by only one or two studies are
  estimated imprecisely, and there is no interpolation between time
  points.
- Time must be measured comparably across studies (same origin, same
  units). Round follow-up times to a common grid (e.g. weeks 4, 12, 24)
  before fitting, because every distinct value becomes its own time
  point.
- The within-study correlation `rho_w` is assumed, not estimated. Report
  results under a range of values.
- With few studies, $`\tau_t`$ and $`\phi`$ are weakly identified.

## Stan code

`stan_code(fit_long)` prints the program, which is shared with
[`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md).
For longitudinal models (`cov_type == 2`), the between-study correlation
matrix is built from $`\phi`$ and the scaled times:

``` stan
parameters {
  vector[K] mu;
  vector<lower=0>[re ? (common_tau ? 1 : K) : 0] tau;
  array[cov_type == 2 ? 1 : 0] real<lower=0, upper=1> phi;
  ...
}

transformed parameters {
  ...
  } else if (cov_type == 2) {
    for (i in 1:K) for (j in 1:K) Omega[i, j] = pow(phi[1], abs(time[i] - time[j]));
  }
  ...
}

model {
  ...
  if (cov_type == 2) phi[1] ~ beta(2, 2);
  ...
}
```

`time` holds the time points scaled by the smallest gap, so $`\phi`$ is
the correlation per time step.

## Parameterisation

The random effects are non-centred, with each study’s correlation matrix
restricted to the time points it reports. Scaling time by the smallest
gap keeps $`\phi`$ interpretable when time points are unevenly spaced.

## Known sampling difficulties

$`\phi`$ is weakly identified when studies report only one or two time
points each, and its posterior then reflects `ar_prior`. With many time
points and few studies, setting `common_tau = TRUE` reduces the number
of parameters and improves sampling.
