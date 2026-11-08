# Prior Predictive Checks

## What is a prior predictive check?

A prior predictive check simulates from the model using only the prior
distributions, before any observed data are incorporated. The draws show
what the model considers plausible *a priori*, under nothing but the
priors and the assumed data-generating process.

The result answers the question: *if I knew nothing beyond my prior
beliefs and this model structure, what effects would I expect to see?*

## What prior predictive checks are for

Prior predictive checks have two legitimate uses.

**Sanity-checking on the natural scale.** Priors are specified on the
analysis scale (log-OR, log-RR, SMD). It is easy to choose a prior that
looks reasonable in those units but implies absurd effects: a
`normal(0, 10)` prior on the log-OR implies that ORs above 1,000 are
routine. Translating the prior back to the natural scale makes such
problems visible.

**Encoding external knowledge.** When domain expertise or independent
data inform the prior, for example empirical estimates of between-study
heterogeneity from previous meta-analyses, the prior predictive lets you
check the prior says what you intended before the analysis begins.

## What prior predictive checks are not for

It is tempting to adjust priors until the simulated effects resemble the
observed data. **This is circular.** It smuggles the analysis dataset
into the prior, so both the prior and the likelihood carry information
from the same data, and the posterior is overconfident.

Priors must come from sources that are independent of the analysis
dataset:

- Domain expertise and subject-matter knowledge
- Empirical estimates from previous meta-analyses or independent cohorts
- General plausibility constraints (effects cannot be infinite; event
  rates lie in $`[0, 1]`$)

The prior predictive check then *verifies* that the chosen prior is
coherent; it does not *select* the prior by matching the observed data.

## Running a prior predictive check

For a random-effects meta-analysis, the priors on $`\mu`$ and $`\tau`$
imply a prior for the true effect of a new study,
$`\theta_\text{new} \sim \mathcal{N}(\mu, \tau^2)`$. Simulating it takes
a few lines of R. Use the same priors you will pass to
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md):

``` r

set.seed(2026)
n_draws <- 10000

prior_draws <- tibble::tibble(
  mu = rnorm(n_draws, 0, 1),         # mu_prior  = "normal(0, 1)"
  tau = abs(rnorm(n_draws, 0, 0.5)), # tau_prior = "normal(0, 0.5)", tau > 0
  theta_new = rnorm(n_draws, mu, tau),
  or_new = exp(theta_new)
)

prior_draws |>
  dplyr::summarise(
    `Pr(OR < 0.2 or > 5)` = mean(or_new < 0.2 | or_new > 5),
    `Pr(tau > 1)` = mean(tau > 1),
    `95% range of OR` = paste(signif(quantile(or_new, c(0.025, 0.975)), 2), collapse = " to ")
  )
```

Plot the implied distribution on the natural scale:

``` r

ggplot2::ggplot(prior_draws, ggplot2::aes(or_new)) +
  ggplot2::geom_density() +
  ggplot2::scale_x_log10() +
  ggplot2::labs(x = "Odds ratio of a new study (log scale)", y = "Prior density")
```

For a heavier-tailed prior such as `tau_prior = "cauchy(0, 0.5)"`,
simulate `abs(rcauchy(n_draws, 0, 0.5))` instead, and compare how much
more mass it puts on very large heterogeneity.

## What to look for

Judge the prior predictive against *domain knowledge*, not against the
observed data.

**Effect scale.** On the log-OR scale, $`|\mu| > 2`$ corresponds to ORs
above about 7 or below about 0.14. If the prior assigns substantial mass
to effects of this size, ask whether that is defensible in the clinical
context. Most pharmacological interventions have
$`|\text{log-OR}| < 1.5`$; a prior placing 30% of its mass outside this
range is very vague.

**Heterogeneity scale.** $`\tau > 1`$ on the log-OR scale means the true
ORs of different studies routinely differ by a factor of 7 or more,
which is unusual in most fields. Check that the prior for $`\tau`$
matches the heterogeneity you would expect from independent knowledge of
the area.

**Study-level effects.** The prior for a new study’s effect should cover
a plausible range. Very heavy tails (ORs above 100) suggest the prior is
too diffuse.

## Specifying priors from external knowledge

Empirical priors for heterogeneity are available from Turner et
al. (2012, 2015) for binary outcomes and Rhodes et al. (2015) for
continuous outcomes. They are derived from large collections of
meta-analyses, so they are independent of any single analysis.

These papers give log-normal priors for $`\tau^2`$. If
$`\tau^2 \sim \text{LogNormal}(m, s^2)`$, then
$`\tau \sim \text{LogNormal}(m/2, (s/2)^2)`$, which can be passed to
**bayesma** directly. For example,
$`\tau^2 \sim \text{LogNormal}(-2.56, 1.74^2)`$ becomes:

``` r

bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  mu_prior = "normal(0, 1)",
  tau_prior = "lognormal(-1.28, 0.87)"
)
```

Take $`m`$ and $`s`$ from the table in the paper that matches your
outcome and comparison type.

## Comparing prior and posterior

Once the model is fitted, overlay the prior and posterior draws. This is
a check for **prior-data conflict**: if the posterior sits far in the
tail of the prior, the prior was inconsistent with the data. Some
movement is expected and healthy; it means the data are informative.
Severe conflict suggests a prior that is too tight, model
misspecification, or anomalous data.

``` r

fit <- bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)"
)

posterior_draws <- fit$fit$draws(c("mu", "tau"), format = "draws_df") |>
  tibble::as_tibble()

dplyr::bind_rows(
  prior = dplyr::select(prior_draws, mu, tau),
  posterior = dplyr::select(posterior_draws, mu, tau),
  .id = "distribution"
) |>
  tidyr::pivot_longer(c(mu, tau), names_to = "parameter") |>
  ggplot2::ggplot(ggplot2::aes(value, colour = distribution)) +
  ggplot2::geom_density() +
  ggplot2::facet_wrap(ggplot2::vars(parameter), scales = "free")
```

A useful summary is the share of prior mass that lies beyond the
posterior median. Values near 0 or 1 indicate conflict:

``` r

mean(prior_draws$mu < median(posterior_draws$mu))
```

## References

Rhodes KM, Turner RM, Higgins JPT (2015). Predictive distributions were
developed for the extent of heterogeneity in meta-analyses of continuous
outcome data. *Journal of Clinical Epidemiology*, 68(1), 52–60.

Turner RM, Davey J, Clarke MJ, Thompson SG, Higgins JPT (2012).
Predicting the extent of heterogeneity in meta-analysis, using empirical
data from the Cochrane Database of Systematic Reviews. *International
Journal of Epidemiology*, 41(3), 818–827.

Turner RM, Jackson D, Wei Y, Thompson SG, Higgins JPT (2015). Predictive
distributions for between-study heterogeneity and simple methods for
their application in Bayesian meta-analysis. *Statistics in Medicine*,
34(6), 984–998.
