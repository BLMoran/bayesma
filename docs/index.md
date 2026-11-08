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

bayesma uses [cmdstanr](https://mc-stan.org/cmdstanr/) as its Stan
backend. If you do not already have it:

``` r

install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
```

A C++ toolchain is required:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows, or
the Xcode command line tools on macOS (`xcode-select --install`).

## Overview

| Area | Functions |
|----|----|
| **Fitting** | [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md), [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md), [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md), [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md), [`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md) |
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
  tau_prior = "normal(0, 0.5)"
)
fit
```

``` R
      Model: Random Effects 
      Stage: Two Stage 
 Likelihood: Gaussian 
    Measure: OR 
    Studies: 12 
      Draws: 4 chains, each with iter_sampling = 1000; warmup = 1000;
             total post-warmup draws = 4000

Formula:
  y_i ~ Normal(theta_i, sigma_i^2)
  theta_i ~ Normal(mu, tau^2)

Priors:
  mu    ~ Normal(0, 1) 
  tau   ~ Half-Normal(0, 0.5) 

Pooled Effect (Odds Ratio):
           Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
mu             0.53      0.14      0.4     0.69    1     3315     2213
prediction     0.53      0.26      0.3     0.90    1     3923     3602
  Estimates exponentiated; Est.Error is on the log scale.

Heterogeneity:
    Estimate Est.Error l-95% CI u-95% CI Rhat Bulk_ESS Tail_ESS
tau     0.18      0.13     0.01     0.49    1     1902     2157

Probabilities:
  Pr(Benefit) [vs 1]  >0.99
```

`bayesma_table(fit)` gives the same results as a `gt` table, ready to
publish.

### Check the model

``` r

diagnostics(fit)                  # trace, posterior predictive, ACF and sampler checks
pp_check(fit, type = "intervals")
check_re_dist(fit)                # is a normal random-effects distribution adequate?
```

### Try other models and compare them

[`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md)
re-runs a fit with some arguments changed.
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
ranks the models by leave-one-study-out cross-validation, so you can
compare one-stage with two-stage models.

``` r

fit_os     <- refit_bayesma(fit, stage = "one_stage")
fit_t      <- refit_bayesma(fit, re_dist = "student_t")
fit_copas  <- refit_bayesma(fit, model_type = "copas")

cmp <- compare_models(normal = fit, one_stage = fit_os, student_t = fit_t)
compare_table(cmp)
compare_plot(cmp, type = "calibration")
```

### Small-study effects

``` r

egger(fit)
```

``` R
Bayesian Egger's regression test for small-study effects
    Measure: OR 
    Studies: 12 
  Predictor: latent true SE (Shi, Chu & Lin, 2020) 
     Errors: multiplicative, N(0, kappa^2 s_i^2) 

  Parameter                    Median `90% CrI`        Rhat  Bulk_ESS
1 Slope (small-study effect)   -1.169 [-2.780, 0.435]  1.00      3281
2 Intercept (effect at s = 0)  -0.172 [-0.846, 0.512]  1.00      3473
3 kappa (multiplicative SD)    0.909  [0.637, 1.447]   1.00      4058
4 Pooled log OR (latent model) -0.659 [-0.917, -0.429] 1.00      3441
5 tau (latent model)           0.172  [0.017, 0.499]   1.00      1284

Pr(slope > 0) = 0.114 | Pr(slope < 0) = 0.886
No evidence of small-study effects: the 90% CrI for the slope includes 0. 
```

Bias-adjusted models are chosen with `model_type`, and their settings go
in `bias_control`:

``` r

fit_pp  <- refit_bayesma(fit, model_type = "pet_peese")
fit_sel <- refit_bayesma(fit, model_type = "selection",
                         bias_control = list(steps = c(0.025, 0.5)))
fit_bc  <- refit_bayesma(fit, model_type = "bc_jung", rob_var = Overall)

pub_bias_d(fit_sel)   # how much does selection move mu?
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
  n_int = N_Intervention
)

mreg_effects(fit_reg, "Surgery", comparisons = "reference")
```

``` R
Effects by Surgery (Odds Ratio)
  type       group                    `Estimate [95% CrI]` `Pr(Benefit)`
1 Effect     Colorectal               0.45 [0.27, 0.79]    >0.99        
2 Effect     Gynaecology              0.33 [0.15, 0.73]    >0.99        
3 Effect     Plastics                 0.49 [0.29, 0.80]    >0.99        
4 Effect     Vascular                 0.66 [0.44, 0.98]    0.98         
5 Difference Gynaecology / Colorectal 0.73 [0.31, 1.76]    0.75         
6 Difference Plastics / Colorectal    1.08 [0.52, 2.17]    0.41         
7 Difference Vascular / Colorectal    1.46 [0.75, 2.73]    0.13         
```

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
  [CmdStan](https://mc-stan.org/users/interfaces/cmdstan): Stan
  interface for MCMC sampling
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
