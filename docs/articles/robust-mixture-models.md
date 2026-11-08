# RE mixture models for heterogeneity

## Introduction

The standard Gaussian random-effects model assumes that the true study
effects follow a single normal distribution. This breaks down in two
common ways:

- **Clusters.** Two qualitatively distinct groups of studies exist
  (e.g. patient subgroups, different versions of the intervention), so
  the effect distribution is bimodal.
- **Outliers.** A few studies have effects so far from the rest that
  they distort the pooled estimate and inflate $`\tau`$.

**bayesma** has a mixture model for each:

| Problem | Model | Call |
|----|----|----|
| Two clusters of effects | Two-cluster random-effects distribution | `bayesma(re_dist = "two_cluster")` |
| A few outlying studies | Outlier mixture | `bayesma(model_type = "outlier")` |
| Several components, each with its own heterogeneity, optionally with selection | Meta-analytic mixture model (Maier, 2025) | `bayesma(model_type = "mixture")` |

The first is covered in [Alternative RE
Distributions](https://blmoran.github.io/bayesma/articles/random-effects-distributions.md)
and the third in [Mixture Model
(Maier)](https://blmoran.github.io/bayesma/articles/mixture-model-maier.md).
This article covers the outlier mixture, and how to choose between the
three.

## Outlier mixture

### Model specification

Each study belongs either to a typical population or, with probability
$`\pi`$, to an outlier population. Both populations share the mean
$`\mu`$, but outliers have a larger between-study SD:

``` math
\theta_i \sim (1 - \pi)\, \mathcal{N}(\mu,\; \tau^2) + \pi\, \mathcal{N}(\mu,\; \tau_\text{out}^2), \qquad \tau_\text{out} = \tau + \delta,\; \delta > 0
```

Integrating out $`\theta_i`$ gives the likelihood that is fitted:

``` math
y_i \sim (1 - \pi)\, \mathcal{N}(\mu,\; \tau^2 + s_i^2) + \pi\, \mathcal{N}(\mu,\; \tau_\text{out}^2 + s_i^2)
```

Because the outlier population is wider rather than shifted, the model
does not need the outliers to agree with each other: a study far above
$`\mu`$ and a study far below it can both be outliers. Outlying studies
are down-weighted automatically, and $`\mu`$ and $`\tau`$ describe the
**typical** studies (cf. Beath, 2014).

### Priors

``` math
\mu \sim \mathcal{N}(0, 1), \qquad \tau \sim \text{Half-Normal}(0, 0.5), \qquad \delta \sim \text{Half-Normal}(0, 1), \qquad \pi \sim \text{Beta}(1, 9)
```

The Beta(1, 9) prior has mean 0.1: outliers are expected to be a
minority. The priors for $`\pi`$ and $`\delta`$ are set in
`bias_control`.

### Fitting the model

``` r

library(bayesma)

fit_re <- bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention
)

fit_out <- refit_bayesma(
  fit_re,
  model_type = "outlier",
  bias_control = list(pi_prior = "beta(1, 9)", delta_prior = "normal(0, 1)")
)
fit_out
```

The printed fit reports $`\mu`$, $`\tau`$ and the prediction for the
typical population, then the outlier proportion $`\pi`$,
$`\tau_\text{out}`$ and the expected number of outliers, and lists the
studies with a posterior probability of being an outlier above 0.5.

The per-study probabilities are in the `pr_outlier` column of
`fit_out$forest_df` (the summary rows at the bottom have no
probability):

``` r

fit_out$forest_df |>
  dplyr::filter(!is.na(pr_outlier)) |>
  dplyr::select(Author, Year, pr_outlier) |>
  dplyr::arrange(dplyr::desc(pr_outlier))
```

### Outliers and publication bias

The outlier model can be combined with a step-function selection model,
so that outliers and selective publication are modelled together:

``` r

fit_out_sel <- refit_bayesma(
  fit_re,
  model_type = "outlier",
  bias_control = list(selection = TRUE, steps = 0.025)
)
```

The selection settings are the same as for `model_type = "selection"`;
see [Selection Weight
Models](https://blmoran.github.io/bayesma/articles/selection-models-copas-weightfunction.md).
Like the other bias models, the outlier model is two-stage only and
cannot be combined with moderators.

## Assessing whether a mixture is supported

Compare the mixture with the Gaussian model by leave-one-study-out
cross-validation:

``` r

cmp <- compare_models(gaussian = fit_re, outlier = fit_out)
compare_table(cmp)
```

If the improvement in CRPS is small, the Gaussian model is adequate and
more parsimonious. For the two-cluster distribution,
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
also reports the posterior probability of two clusters; see [Assessment
of RE
Distributions](https://blmoran.github.io/bayesma/articles/re-distribution-assessment.md).

## Interpreting a well-separated mixture

When clusters or outliers are clearly identified, look for study
characteristics that distinguish them. A mixture can motivate a
meta-regression with the suspected moderator:

``` r

fit_reg <- refit_bayesma(fit_re, mods = ~ Surgery)
```

Use
[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
for new meta-regressions; see
[Meta-Regression](https://blmoran.github.io/bayesma/articles/meta-regression.md).

## Limitations

- **Identifiability.** With few studies, $`\pi`$ and $`\delta`$ are
  weakly identified and the posterior reflects their priors. **bayesma**
  warns when a bias model is fitted to fewer than 10 studies.
- **Outlier or cluster?** The outlier model assumes outliers are
  scattered symmetrically around $`\mu`$. If the unusual studies all lie
  on one side, a two-cluster distribution or a moderator is a better
  description.
- **Not a licence to exclude.** Studies flagged as probable outliers
  should be checked for data errors and for clinical differences, not
  simply removed.

## Stan code

The model block for the outlier mixture (`stan_code(fit_out)`). The
mixture is written with the same engine as the selection and Maier
mixture models, so the component likelihood `comp_logp()` also handles
selection when it is switched on:

``` stan
parameters {
  real mu1;                              // shared mean
  real<lower=0> tau1;                    // tau of the typical population
  real<lower=0> delta;                   // tau_out - tau
  real<lower=0, upper=1> pi_out;         // outlier proportion (published studies)
}

transformed parameters {
  vector[M] mu_k = rep_vector(mu1, M);
  vector[M] tau_k = [tau1, tau1 + delta]';
  vector[M] w_k = [1 - pi_out, pi_out]';
  vector[J + 1] omega = rep_vector(1, J + 1);
}

model {
  mu1 ~ normal(0, 1);
  tau1 ~ normal(0, 0.5);
  delta ~ normal(0, 1);
  pi_out ~ beta(1, 9);
  for (i in 1:S) {
    target += log_sum_exp(comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign));
  }
}
```

## Parameterisation

Writing $`\tau_\text{out} = \tau + \delta`$ with $`\delta > 0`$ orders
the two components by their SD, which removes label switching: the
outlier component is always the wider one. The discrete membership of
each study is marginalised with `log_sum_exp()`, and the posterior
probability of membership is computed in generated quantities.

## Known sampling difficulties

Mixture posteriors are harder to sample than the Gaussian model.
**bayesma** starts the chains from data-based initial values for these
models, which avoids most problems. If
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
reports divergences, increase `adapt_delta` (e.g. `adapt_delta = 0.99`)
and inspect per-chain traces of `pi_out` and `delta`.

## References

Beath KJ (2014). A finite mixture method for outlier detection and
robustness in meta-analysis. *Research Synthesis Methods*, 5(4),
285–293.
