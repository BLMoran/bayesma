# bayesma: Bayesian Meta-Analysis using Stan

**bayesma** fits Bayesian meta-analysis models in Stan. It covers
common-effect and random-effects models, one-stage and two-stage
likelihoods, flexible random-effects distributions, meta-regression,
multi-arm, multivariate and longitudinal models, and models that adjust
for small-study (publication) bias. Model checking, diagnostics and
model comparison are built in. Every model has sensible defaults, and
you can set the prior on every parameter.

## Getting Started

If you are new to Bayesian meta-analysis, these resources are a good
place to start, alongside the package vignettes:

- [Bayesian Meta-Analysis: A Practical
  Introduction](https://bayesian-ma.net)
- [bayesmeta package
  vignettes](https://cran.r-project.org/web/packages/bayesmeta/vignettes/bayesmeta.html)
- [Matti Vuorre’s Blog: Meta-analysis is a special case of Bayesian
  multilevel
  modeling](https://vuorre.com/posts/bayesian-meta-analysis/index.html)
- Solomon Kurz’s blog- Bayesian meta-analysis in brms: [Part
  I](https://solomonkurz.netlify.app/blog/bayesian-meta-analysis/) and
  [Part
  II](https://solomonkurz.netlify.app/blog/2020-10-16-bayesian-meta-analysis-in-brms-ii/)
- [Doing Meta Analysis in R- Chapter 13: Bayesian
  Meta-Analysis](https://doing-meta.guide/bayesian-ma)

## Installation

Install the development version from GitHub:

``` r

# install.packages("remotes")
remotes::install_github("BLMoran/bayesma")
```

### Stan backends

bayesma fits every model through one of four Stan interfaces, chosen
with the `backend` argument. **CmdStanR is the default**, so you only
need it to get started:

``` r

install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

A C++ toolchain is required for CmdStanR and RStan:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, or
the Xcode command line tools on macOS (`xcode-select --install`).

| Backend | `backend =` | Notes |
|----|----|----|
| CmdStanR | `"cmdstanr"` | Default. Samples in a separate CmdStan process. |
| RStan | `"rstan"` | Install `rstan` and `StanHeaders` from the same repository. |
| Stanli | `"stanli"` | Interprets Stan models, so no C++ toolchain and almost no compile time. |
| StanR | `"stanr"` | Experimental. Once used, `rstan` (and so `brms`) cannot load in the same R session. |

The other backends are optional:

``` r

install.packages("rstan", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
install.packages("stanli", repos = c("https://seantalts.r-universe.dev", getOption("repos")))
install.packages("stanr", repos = c("https://andrjohns.r-universe.dev", getOption("repos")))
```

Sampler arguments such as `chains`, `iter_sampling`, `adapt_delta` and
`seed` use the CmdStanR names for every backend. The `engine` argument
chooses the sampler: NUTS (default) on every backend, or WALNUTS with
Stanli or StanR.

## Overview

| Area | Functions |
|----|----|
| **Fitting** | [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md), [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md), [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md), [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md), [`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md) |
| **Backends** | `backend = "cmdstanr"` (default), `"rstan"`, `"stanli"` or `"stanr"` |
| **Samplers** | `engine = "nuts"` (default) or `"walnuts"` (Stanli, StanR) |
| **Likelihoods** | Two-stage (normal) or one-stage (binomial, Poisson, Gaussian) for OR, RR, IRR, MD and SMD; two-stage for the difference in medians (`"MedD"`) |
| **Heterogeneity** | Normal, Student-t, skew-normal and two-cluster random effects; HKSJ and t small-sample adjustments |
| **Small-study bias** | PET-PEESE, bias-corrected (Verde; Jung & Aloe), Copas and step-function selection, mixture and outlier models; [`egger()`](https://blmoran.github.io/bayesma/reference/egger.md), [`pub_bias_d()`](https://blmoran.github.io/bayesma/reference/pub_bias_d.md) |
| **Moderation** | [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md), [`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md), [`mreg_table()`](https://blmoran.github.io/bayesma/reference/mreg_table.md), [`mreg_plot()`](https://blmoran.github.io/bayesma/reference/mreg_plot.md) |
| **Checking** | [`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md), [`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html), [`trace_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md), [`acf_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md), [`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md) |
| **Comparison** | [`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md) (LOSO-CV, CRPS, calibration, PSIS-LOO), [`compare_table()`](https://blmoran.github.io/bayesma/reference/compare_table.md), [`compare_plot()`](https://blmoran.github.io/bayesma/reference/compare_plot.md) |
| **Output** | [`print()`](https://rdrr.io/r/base/print.html), [`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md), [`stan_code()`](https://blmoran.github.io/bayesma/reference/stan_code.md) |

## Basic Usage

### Fit a random-effects meta-analysis

Column arguments take bare column names. Priors are Stan sampling
statements, and ratio measures are modelled on the log scale.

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
  mu_prior = "normal(0, 1)",
  tau_prior = "normal(0, 0.5)",
  seed = 1)

fit
#>       Model: Random Effects 
#>       Stage: Two Stage 
#>  Likelihood: Gaussian 
#>     Measure: OR 
#>     Studies: 12 
#>       Draws: 4 chains, each with iter_sampling = 1000; warmup = 1000;
#>              total post-warmup draws = 4000
#>     Backend: CmdStanR
#>     Sampler: NUTS
#> 
#> Formula:
#>   y_i ~ Normal(theta_i, sigma_i^2)
#>   theta_i ~ Normal(mu, tau^2)
#> 
#> Priors:
#>   mu    ~ Normal(0, 1) 
#>   tau   ~ Half-Normal(0, 0.5) 
#> 
#> Pooled Effect (Odds Ratio):
#>            Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> mu             0.53      0.14      0.4     0.69    1     3092     2349
#> prediction     0.53      0.26      0.3     0.89    1     4110     3529
#>   Estimates exponentiated; Est.Error is on the log scale.
#> 
#> Heterogeneity:
#>     Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
#> tau     0.17      0.13     0.01      0.5    1     1845     1935
#> 
#> Probabilities:
#>   Pr(Benefit) [vs 1]  >0.99
#> 
#> Draws were sampled using NUTS. For each parameter, Bulk_ESS
#> and Tail_ESS are effective sample size measures, and Rhat is the
#> potential scale reduction factor on split chains (at convergence, Rhat = 1).
```

[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md)
gives the same results as a `gt` table, ready to publish:

``` r

bayesma_table(fit)
```

``` R
#> file:////var/folders/7_/763ybk7575z0fg8dd9yn2tch0000gn/T//RtmpPfbWJ6/file2fab740e3ba4.html screenshot completed
```

![](reference/figures/README-bayesma-table.png)

### Choose a backend and sampler

Any model can be fitted with another backend or sampler, and
[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md)
changes them on an existing fit:

``` r

fit_stanli <- refit_bayesma(fit, backend = "stanli")
fit_walnuts <- refit_bayesma(fit, backend = "stanli", engine = "walnuts")
```

### Check the model

[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
combines trace plots, a posterior predictive check, autocorrelation
plots and the sampler checks for the backend and sampler used:

``` r

diagnostics(fit)
```

![](reference/figures/README-diagnostics-1.png)

[`pp_check()`](https://mc-stan.org/bayesplot/reference/pp_check.html),
[`trace_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md)
and
[`acf_plot()`](https://blmoran.github.io/bayesma/reference/trace_plot.md)
give each panel on its own, and
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
checks whether a normal random-effects distribution is adequate.

### Model comparison

[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md)
refits a model with some arguments changed.
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
ranks models by leave-one-study-out cross-validation (LOSO-CV) on the
effect-size scale, so one-stage and two-stage models can be compared
directly. LOSO-CV refits every model once per study, so it takes a
little while.

``` r

fit_ce <- refit_bayesma(fit, model_type = "common_effect")
fit_os <- refit_bayesma(fit, stage = "one_stage")
fit_t <- refit_bayesma(fit, re_dist = "student_t")

cmp <- compare_models(
  random = fit,
  common = fit_ce,
  one_stage = fit_os,
  student_t = fit_t,
  quiet = TRUE)
#> Warning: Some Pareto k diagnostic values are too high. See help('pareto-k-diagnostic') for details.
#> Warning: Some Pareto k diagnostic values are too high. See help('pareto-k-diagnostic') for details.
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 3 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 8 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 4 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> 
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> 
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> 
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 2 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
```

``` r

compare_table(cmp)
```

``` R
#> file:////var/folders/7_/763ybk7575z0fg8dd9yn2tch0000gn/T//RtmpPfbWJ6/file2fab1ddf67c4.html screenshot completed
```

![](reference/figures/README-compare-table.png)

[`compare_plot()`](https://blmoran.github.io/bayesma/reference/compare_plot.md)
shows the LOSO-CV scores, calibration, ELPD and Pareto *k* diagnostics.

### Small-study effects

``` r

egger(fit)
#> Bayesian Egger's regression test for small-study effects
#>     Measure: OR 
#>     Studies: 12 
#>   Predictor: latent true SE (Shi, Chu & Lin, 2020) 
#>      Errors: multiplicative, N(0, kappa^2 s_i^2) 
#> 
#> # A tibble: 5 × 5
#>   Parameter                    Median `90% CrI`        Rhat  Bulk_ESS
#>   <chr>                        <chr>  <chr>            <chr>    <int>
#> 1 Slope (small-study effect)   -1.146 [-2.751, 0.444]  1.00      3263
#> 2 Intercept (effect at s = 0)  -0.176 [-0.854, 0.501]  1.00      3211
#> 3 kappa (multiplicative SD)    0.906  [0.635, 1.421]   1.00      4612
#> 4 Pooled log OR (latent model) -0.662 [-0.902, -0.432] 1.00      3589
#> 5 tau (latent model)           0.170  [0.015, 0.507]   1.00      1313
#> 
#> Pr(slope > 0) = 0.11 | Pr(slope < 0) = 0.89
#> No evidence of small-study effects: the 90% CrI for the slope includes 0.
```

Bias-adjusted models are chosen with `model_type`, and their settings go
in `bias_control`:

``` r

fit_pp <- refit_bayesma(fit, model_type = "pet_peese")
fit_sel <- refit_bayesma(fit, model_type = "selection", bias_control = list(steps = c(0.025, 0.5)))
fit_bc <- refit_bayesma(fit, model_type = "bc_jung", rob_var = Overall)

pub_bias_d(fit_sel)
```

### Meta-regression

``` r

fit_reg <- bayesma_mreg(
  binary_outcome,
  mods = ~ Surgery,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  seed = 1)
#> Warning: Fewer than 10 studies per moderator coefficient (12 studies, 3 coefficients);
#> estimates may be unstable.

mreg_effects(fit_reg, "Surgery", comparisons = "reference")
#> Effects by Surgery (Odds Ratio)
#> # A tibble: 7 × 4
#>   type       group                    `Estimate [95% CrI]` `Pr(Benefit)`
#>   <chr>      <chr>                    <chr>                <chr>        
#> 1 Effect     Colorectal               0.45 [0.26, 0.78]    >0.99        
#> 2 Effect     Gynaecology              0.33 [0.15, 0.73]    >0.99        
#> 3 Effect     Plastics                 0.49 [0.29, 0.82]    >0.99        
#> 4 Effect     Vascular                 0.66 [0.45, 0.98]    0.98         
#> 5 Difference Gynaecology / Colorectal 0.73 [0.31, 1.84]    0.76         
#> 6 Difference Plastics / Colorectal    1.10 [0.51, 2.24]    0.40         
#> 7 Difference Vascular / Colorectal    1.49 [0.76, 2.78]    0.12         
#>   Differences are ratios (OR ratio).
#>   Difference rows: Pr(first group better than second).
```

### Beyond a single outcome

bayesma also fits several outcomes per study
([`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)),
several time points per study
([`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md))
and trials with more than one intervention arm
(`bayesma(arm_var = ...)`). Each uses long-format arm-level data and
works with every backend. See the
[multivariate](https://blmoran.github.io/bayesma/articles/multivariate-meta-analysis.html),
[longitudinal](https://blmoran.github.io/bayesma/articles/longitudinal-meta-analysis.html)
and
[multi-arm](https://blmoran.github.io/bayesma/articles/multiarm-models.html)
vignettes.

## Data Requirements

[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
expects a data frame with one row per study. Which columns you need
depends on `measure`:

| `measure` | Arguments |
|----|----|
| `"OR"`, `"RR"` | `event_ctrl`, `n_ctrl`, `event_int`, `n_int` |
| `"MD"`, `"SMD"` | `mean_ctrl`, `sd_ctrl`, `n_ctrl`, `mean_int`, `sd_int`, `n_int` |
| `"IRR"` | `event_ctrl`, `time_ctrl`, `event_int`, `time_int` |
| `"MedD"` | `n_ctrl`, `n_int`, and per arm any of: `min`, `median`, `max`; `q1`, `median`, `q3`; `mean`, `sd` (needs [metamedian](https://github.com/stmcg/metamedian)) |

[`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
and
[`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
take long-format arm-level data (one row per study and arm, plus an
outcome or time column). For multi-arm trials,
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md)
takes the same format with `arm_var`, `control` and `events`, `n`,
`mean`, `sd` or `exposure`.

Example datasets `binary_outcome` and `cont_outcome` are included in the
package.

## Dependencies

- [cmdstanr](https://mc-stan.org/cmdstanr/) +
  [CmdStan](https://mc-stan.org/users/interfaces/cmdstan): default Stan
  backend
- Optional backends: [rstan](https://mc-stan.org/rstan/),
  [stanli](https://github.com/seantalts/stanli) and
  [stanr](https://github.com/andrjohns/stanr)
- [posterior](https://mc-stan.org/posterior/),
  [loo](https://mc-stan.org/loo/),
  [bayesplot](https://mc-stan.org/bayesplot/): draws, cross-validation
  and diagnostic plots
- [ggplot2](https://ggplot2.tidyverse.org),
  [patchwork](https://patchwork.data-imaginist.com),
  [gt](https://gt.rstudio.com): plots and tables
- [dplyr](https://dplyr.tidyverse.org),
  [tidyr](https://tidyr.tidyverse.org),
  [purrr](https://purrr.tidyverse.org),
  [tibble](https://tibble.tidyverse.org),
  [stringr](https://stringr.tidyverse.org),
  [glue](https://glue.tidyverse.org), [rlang](https://rlang.r-lib.org),
  [cli](https://cli.r-lib.org): data handling, tidy evaluation and
  messages

## Citation

If you use bayesma in your research, please cite:

``` R
@Manual{,
  title  = {bayesma: Bayesian Meta-Analysis using Stan in R},
  author = {Benjamin Moran and Thomas Payne},
  year   = {2026},
  note   = {R package version 0.0.0.9000},
  url    = {https://github.com/BLMoran/bayesma},
}
```

## Feedback, Issues, and Contributing

We welcome feedback, suggestions, and contributions. Contact
[Ben](mailto:ben.moran@newcastle.edu.au) or
[Tom](mailto:tompayne302@gmail.com) with any feedback. Please file bugs
[here](https://github.com/BLMoran/bayesma/issues) with a minimal
reproducible example. Pull requests are welcome
[here](https://github.com/BLMoran/bayesma/pulls). This project is
released with a [Contributor Code of
Conduct](https://github.com/BLMoran/bayesma/CODE_OF_CONDUCT.html); by
contributing you agree to abide by its terms.

## License

AGPL-3

## Acknowledgments

bayesma builds on the excellent work of the [Stan](https://mc-stan.org)
team and the broader R ecosystem, in particular
[cmdstanr](https://mc-stan.org/cmdstanr/),
[posterior](https://mc-stan.org/posterior/),
[loo](https://mc-stan.org/loo/), and the
[tidyverse](https://www.tidyverse.org). Without the collective effort of
the Stan and R communities, bayesma would not be possible.
