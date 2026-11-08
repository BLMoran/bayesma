# Meta-analytic mixture model (Maier)

## Introduction

The meta-analytic mixture model of Maier (2025), as implemented in the
*metamix* R package, describes the distribution of effects as a mixture
of several normal components, each with its own mean and heterogeneity.
It addresses two questions that a single random-effects distribution
cannot:

- **Are there distinct groups of studies?** For example, a group with a
  large effect and a group with no effect, as can happen when an
  intervention works only in some settings, or when some studies are
  flawed.
- **How do these groups interact with publication bias?** The mixture
  can be combined with a step-function selection model, so that “a group
  of large effects” and “selective publication of large effects” are
  modelled together rather than confused.

**bayesma** fits this model with `model_type = "mixture"`.

## Model specification

With $`M`$ components, study $`i`$ belongs to component $`m`$ with
probability $`w_m`$, and

``` math
y_i \sim \sum_{m=1}^{M} w_m\, \mathcal{N}\!\left(\mu_m,\; \tau_m^2 + s_i^2\right)
```

where $`\mu_m`$ and $`\tau_m`$ are the mean and heterogeneity of
component $`m`$. The components are ordered by their means,
$`\mu_1 < \mu_2 < \dots < \mu_M`$, which identifies them (no label
switching).

With selection switched on (`bias_control$selection = TRUE`), each
component’s density is replaced by its selected version, as in the
[step-function selection
model](https://blmoran.github.io/bayesma/articles/selection-models-copas-weightfunction.md):

``` math
f_m(y_i) = \frac{\mathcal{N}(y_i \mid \mu_m,\; \tau_m^2 + s_i^2)\; \omega_{j(i)}}{\sum_j \omega_j \Pr(y \in \text{interval } j \mid \mu_m, \tau_m, s_i)}
```

The weights $`w_m`$ then describe the *published* studies, and
**bayesma** also reports the weights before selection.

### Overall effect

The mixture’s overall mean and SD,

``` math
\mu = \sum_m w_m \mu_m, \qquad \tau = \sqrt{\sum_m w_m (\tau_m^2 + \mu_m^2) - \mu^2}
```

are reported as `mu` and `tau` (using the pre-selection weights when
there is selection). They summarise the whole distribution of effects,
but with well-separated components the component means are usually more
informative than their average.

## Priors and settings

| Parameter | Setting | Default |
|----|----|----|
| Component means $`\mu_m`$ | `mu_prior` | `normal(0, 1)` for each |
| Component SDs $`\tau_m`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) for each |
| Weights $`w`$ | `bias_control$dirichlet_alpha` | Dirichlet(1, …, 1) |
| Number of components | `bias_control$components` | 2 |
| Gaps between means | `bias_control$gap_prior`, `gap_min` | no extra prior; minimum gap 0 |
| Selection | `bias_control$selection` | `FALSE` |
| Selection settings | `steps`, `sides`, `omega`, `direction` | as for `model_type = "selection"` |

A positive `gap_min` forces the components apart, which helps when two
components with nearly equal means make the posterior hard to sample. A
`gap_prior` (e.g. `"normal(0, 0.5)"`) adds a prior on the gaps between
successive means.

## Fitting the mixture model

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

fit_mix <- refit_bayesma(fit, model_type = "mixture")
fit_mix
```

With selection:

``` r

fit_mix_sel <- refit_bayesma(
  fit,
  model_type = "mixture",
  bias_control = list(selection = TRUE, steps = 0.025)
)
```

With three components:

``` r

fit_mix3 <- refit_bayesma(fit, model_type = "mixture", bias_control = list(components = 3))
```

## Interpreting results

The printed fit and
[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md)
report $`\mu`$ and $`\tau`$ for the whole mixture, then for each
component its weight (and pre-selection weight, with selection), mean
and $`\tau_m`$, and the selection weights when selection is on.

Each study’s most probable component and the probability of that
assignment are in the `component` and `pr_component` columns of
`fit_mix$forest_df`:

``` r

fit_mix$forest_df |>
  dplyr::filter(!is.na(component)) |>
  dplyr::select(Author, Year, component, pr_component)
```

Studies that fall clearly into one component are a starting point for
finding the study characteristics that separate the groups, which can
then be tested with
[meta-regression](https://blmoran.github.io/bayesma/articles/meta-regression.md).

## Choosing the number of components

Fit the model with different numbers of components (one component is the
standard random-effects model, or the selection model with selection on)
and compare them with leave-one-study-out cross-validation:

``` r

cmp <- compare_models(one = fit, two = fit_mix, three = fit_mix3)
compare_table(cmp)
```

Prefer fewer components unless more components clearly predict better.
With small meta-analyses, a second component is rarely identified.

## Comparison with other models

| Model | What it assumes |
|----|----|
| `re_dist = "two_cluster"` | Two clusters with a common within-cluster SD; overall mean and SD still $`\mu`$ and $`\tau`$ |
| `model_type = "mixture"` | $`M`$ components with their own means and SDs; optional selection |
| `model_type = "outlier"` | Two components with the same mean; outliers have a larger SD |
| `model_type = "selection"` | One component with selection |

The two-cluster distribution is the more parsimonious way to describe
bimodal heterogeneity; the mixture model is more flexible and is the one
to use when selection must be modelled alongside the groups.

## Prior sensitivity

With few studies the component parameters are weakly identified and
depend on their priors. Check how the component means and weights change
with a different `tau_prior`, `dirichlet_alpha` or `gap_min`.

## Stan code

The model block for two components without selection
(`stan_code(fit_mix)`). The model shares its engine with the selection
and outlier models; `comp_logp()` returns each component’s (selected,
when selection is on) log density for a study:

``` stan
parameters {
  real mu1;                              // smallest component mean
  vector<lower=gap_min>[M - 1] mu_gap;   // gaps between ordered means
  vector<lower=0>[M] tau_k;
  simplex[M] w_k;                        // mixing weights (published studies)
}

transformed parameters {
  vector[M] mu_k;
  vector[J + 1] omega = rep_vector(1, J + 1);
  mu_k[1] = mu1;
  for (m in 2:M) mu_k[m] = mu_k[m - 1] + mu_gap[m - 1];
}

model {
  mu_k ~ normal(0, 1);
  tau_k ~ normal(0, 0.5);
  w_k ~ dirichlet(rep_vector(1, M));
  for (i in 1:S) {
    target += log_sum_exp(comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign));
  }
}
```

## Parameterisation

The component means are built as the smallest mean plus positive gaps,
so they are ordered by construction. Component membership is
marginalised with `log_sum_exp()`, and the posterior probability of each
study’s membership is computed in generated quantities.

## Known sampling difficulties

Mixtures are among the hardest posteriors to sample. Two components with
nearly equal means, or a component with almost no weight, produce flat,
ridge-shaped posteriors. **bayesma** starts the chains from data-based
initial values, which avoids most early problems. If
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
reports divergences or high $`\hat{R}`$, increase `adapt_delta`, set a
positive `gap_min`, or reduce the number of components.
