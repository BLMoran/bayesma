# Model fitting and convergence diagnostics

## Introduction

MCMC inference is only valid when the chains have converged to the
target posterior. Convergence failure produces unreliable estimates and
overconfident credible intervals. Every **bayesma** fit should pass the
convergence checks before results are reported.

## Fitting

**bayesma** samples with [cmdstanr](https://mc-stan.org/cmdstanr/).
Sampler settings are passed through `...` to cmdstanr’s `$sample()`
method:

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
  n_int = N_Intervention,
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 2000,
  adapt_delta = 0.95,
  seed = 2026
)
```

The defaults are cmdstanr’s: 4 chains of 1,000 warmup and 1,000 sampling
iterations, with `adapt_delta = 0.8`. Iteration progress is not printed.

## All diagnostics at once

``` r

diagnostics(fit)
```

[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
returns one figure with four panels: trace plots, a posterior predictive
check, autocorrelation plots, and a table of sampler checks. By default
the plots show the model’s main parameters (e.g. `mu` and `tau`, plus
any shape, moderator or bias parameters); choose others with `pars`.

The table of checks is also attached to the result:

``` r

attr(diagnostics(fit), "checks")
```

| Check | Passes when |
|----|----|
| $`\hat{R}`$ | all \< 1.01 |
| ESS ratio | bulk and tail ESS are all at least 10% of the number of draws |
| Divergent transitions | 0 |
| Max treedepth hits | 0 |
| E-BFMI | all chains \> 0.3 |

The checks cover all model parameters, not only those plotted.

## $`\hat{R}`$ (potential scale reduction factor)

$`\hat{R}`$ compares the variance of a parameter within chains to its
variance across chains. A value close to 1 indicates the chains have
mixed. The threshold is $`\hat{R} < 1.01`$ (Vehtari et al., 2021). The
printed fit shows $`\hat{R}`$ for every reported parameter.

## Effective sample size (ESS)

ESS estimates the number of independent draws that the correlated MCMC
draws are worth. Two variants:

- **Bulk ESS**: mixing in the centre of the distribution (relevant for
  means and medians).
- **Tail ESS**: mixing in the tails (relevant for 95% credible
  intervals).

[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
flags any parameter whose ESS is below 10% of the total draws. Low tail
ESS for $`\tau`$ is common when $`k`$ is small and the posterior for
$`\tau`$ piles up near zero; more iterations usually fix it.

## Divergent transitions

Divergent transitions occur when the Hamiltonian integrator fails to
follow the posterior geometry. They indicate a difficult posterior,
often a funnel near $`\tau = 0`$.

**Zero divergences is the target.** Any divergences need investigating
before the fit can be trusted.

| Problem | Solution |
|----|----|
| Funnel near $`\tau \approx 0`$ | The non-centred parameterisation is already used; tighten the $`\tau`$ prior |
| Difficult geometry | Increase `adapt_delta`, e.g. `adapt_delta = 0.99` |
| Collinear moderators | Drop or combine moderators (they are already centred) |
| Weakly identified bias model | Use more informative priors in `bias_control` |
| Model misspecification | Simplify the model or check the data |

## Trace and autocorrelation plots

Visual inspection of trace plots catches mixing failures that summary
statistics miss:

``` r

trace_plot(fit)
trace_plot(fit, pars = c("mu", "tau"))
acf_plot(fit, lags = 20)
```

Well-mixing chains look like “hairy caterpillars”: rapid, uncorrelated
movement across the full posterior range. Signs of poor mixing include:

- **Stuck chains**: one or more chains staying in one region for many
  iterations.
- **Slow mixing**: autocorrelated, sluggish movement across the
  parameter space, and an autocorrelation plot that decays slowly.
- **Bimodal chains**: abrupt jumps between two regions, common in
  mixture and selection models.

## Pair plots and other bayesplot tools

`fit$fit` is the underlying cmdstanr fit, so any
[bayesplot](https://mc-stan.org/bayesplot/) function can be used on its
draws. Pair plots reveal correlations between parameters and the funnel
geometry:

``` r

bayesplot::mcmc_pairs(
  fit$fit$draws(c("mu", "tau")),
  np = bayesplot::nuts_params(fit$fit)
)
```

A banana-shaped joint distribution for $`(\mu, \tau)`$ near $`\tau = 0`$
is expected and harmless. Divergences (shown in red) clustering in the
neck of a funnel are the warning sign.

cmdstanr’s own summaries are also available:

``` r

fit$fit$diagnostic_summary()
fit$fit$summary(c("mu", "tau"))
```

## Pareto $`\hat{k}`$ diagnostics

PSIS-LOO computes a Pareto $`\hat{k}`$ for each observation. Values
above 0.7 flag observations whose LOO contribution is unreliable,
usually influential studies:

``` r

fit$fit$loo()
```

[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
reports the number of high-$`\hat{k}`$ observations per model, and
`compare_plot(type = "pareto_k")` plots them. Leave-one-study-out
cross-validation, which refits the model without each study, does not
rely on this approximation. See [Model Comparison &
Diagnostics](https://blmoran.github.io/bayesma/articles/model-comparison-diagnostics.md).

## Reporting convergence

In a published meta-analysis using **bayesma**, report:

- The number of chains and iterations (warmup and sampling).
- The `adapt_delta` used.
- The maximum $`\hat{R}`$ across all parameters.
- The minimum bulk and tail ESS.
- The number of divergent transitions.
- Any check that failed, and how it was resolved.

## References

Vehtari A, Gelman A, Simpson D, Carpenter B, Bürkner P-C (2021).
Rank-normalization, folding, and localization: An improved $`\hat{R}`$
for assessing convergence of MCMC. *Bayesian Analysis*, 16(2), 667–718.
