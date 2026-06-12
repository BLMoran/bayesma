
<!-- README.md is generated from README.Rmd. Please edit that file -->

# bayesma: Bayesian Meta-Analysis using Stan <img src="man/figures/logo.png" align="right" width="200"/>

<!-- badges: start -->

[![Lifecycle:
experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R-CMD-check](https://github.com/BLMoran/bayesma/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/BLMoran/bayesma/actions/workflows/R-CMD-check.yaml)

<!-- badges: end -->

**bayesma** is an R package for conducting Bayesian meta-analyses using
Stan. It provides a complete, opinionated workflow from data preparation
through model fitting, publication bias correction, heterogeneity
assessment, and reporting — with sensible defaults and full prior
control at every stage.

## Getting Started

If you are new to Bayesian Meta Analysis, it is recommended to read the
workflow vignette and other vignettes in addition to these other
resources:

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

bayesma covers the full Bayesian meta-analysis workflow:

| Stage | What bayesma provides |
|----|----|
| **Data** | Structured input for binary, continuous, and count outcomes |
| **Trustworthiness** | INSPECT-SR assessment with tabular and visual output |
| **Exploration** | PRIMED: dependence structure, effect-size distribution, moderators |
| **Risk of bias** | Traffic-light plots for RoB2, ROBINS-I, ROBINS-E, and QUADAS-2 |
| **Specification** | Prior elicitation helpers, prior predictive checks |
| **Fitting** | One-stage and two-stage models; binomial, Gaussian, and Poisson likelihoods |
| **Comparison** | LOSO-CV, LOO-IC, CRPS, calibration |
| **Heterogeneity** | Normal, Student-t, skew-normal, and finite-mixture random effects |
| **Bias** | Selection models, PET-PEESE, RoBMA |
| **Moderation** | Continuous and categorical meta-regression |
| **Sensitivity** | Prior, model, and study-exclusion sensitivity |
| **Reporting** | Forest plots, overall plots, ECDF plots, posterior summaries |

A full walkthrough of each stage is available in the [workflow
vignette](https://blmoran.github.io/bayesma/articles/workflow-guide.html).

## Workflow

<!-- workflow diagram below (rendered via the pkgdown site) -->

\#[![Workflow
diagram](man/figures/workflow-diagram.png)](https://blmoran.github.io/bayesma/articles/workflow-guide.html)

## Basic Usage

### Fit a random-effects meta-analysis (binary outcome)

``` r
bayesma(
  data = binary_outcome,
  studyvar  = "Author",
  event_ctrl = "Event_Control",
  event_int = "Event_Intervention",
  n_ctrl = "N_Control",
  n_int = "N_Intervention",
  likelihood = "binomial",
  estimand = "OR",
  model_type = "random_effect",
  stage = "one_stage",
  mu_prior = normal(0, 1),
  tau_prior = half_cauchy(0, 0.5)
)
```

     Likelihood: binomial 
         Stage: one_stage 
         Model: random_effect (normal random effects)
      Estimand: OR 
        Studies: 12 
          Draws: 1 chains, each with iter_sampling = 1000; warmup = 1000;
                 total post-warmup draws = 1000 

    Priors:
      mu: N(0, 1) 
      tau: HC(0, 0.5) 
      gamma (baseline): N(0, 10) 

    Pooled Effect (log_or):
       Estimate Est.Error  Q2.5 Q97.5 Bulk_ESS Tail_ESS Rhat
    mu    -0.64      0.14 -0.92 -0.39     2944     2762 1.00

    Heterogeneity:
        Estimate Est.Error Q2.5 Q97.5 Bulk_ESS Tail_ESS Rhat
    tau     0.15      0.13 0.01  0.51     1393     1687 1.00

    Draws were sampled using CmdStan. For each parameter, Bulk_ESS
    and Tail_ESS are effective sample size measures, and Rhat is the
    potential scale reduction factor on split chains (at convergence, Rhat = 1).

### Bayesian Egger regression and funnel plot

``` r
egger_fit <- egger(
  data = binary_outcome,
  studyvar = "Author",
  event_ctrl = "Event_Control",
  event_int = "Event_Intervention",
  n_ctrl = "N_Control",
  n_int = "N_Intervention",
  likelihood = "binomial"
)

summary(egger_fit)
```

     Likelihood: binomial 
        Measure: log-OR 
    Heterogeneity: multiplicative 
        Studies: 12 
          Draws: 1 chains, each with iter_sampling = 4000; warmup = 2000;
                 total post-warmup draws = 4000 

    Priors:
      alpha: N(0, 100) 
       beta: N(0, 100) 
      kappa: U(0, 2)

    Regression Coefficients:
          Estimate Est.Error   Q5.0  Q95.0 Bulk_ESS Tail_ESS  Rhat
    alpha   -0.144     0.411 -0.857  0.530     3149     4409 1.000
    beta    -1.238     0.985 -2.863  0.461     3021     4691 1.000
    kappa    0.921     0.221  0.647  1.452     5991     3617 1.000
    d       -0.728     0.135 -0.983 -0.505     4388     7072 1.000
    tau      0.182     0.147  0.029  0.519      418      213 1.001

    Egger's Test (90% CrI):
    Posterior probability of negative small-study effect: 89.1%

    Moderate evidence of negative small-study effects:
      - studies with larger SE tend to show more negative effects
      - This pattern could suggest missing studies with positive/null results.

    90% CrI for beta: [-2.863, 0.461]

    Note: While the 90% CrI includes zero, there is still a 89% posterior probability
    of a negative effect. Consider this probabilistic evidence rather than a binary decision. 

    Draws were sampled using CmdStan. For each parameter, Bulk_ESS
    and Tail_ESS are effective sample size measures, and Rhat is the
    potential scale reduction factor on split chains (at convergence, Rhat = 1).

``` r
egger_plot(egger_fit, type = "both")
```

![](README_files/figure-gfm/egger_plot-1.png)<!-- -->

### Forest plot

``` r
forest(
  model = one_stage_re,
  data = binary_outcome,
  estimand = "OR",
  studyvar = Author,
  xlim = c(0.1, 2.5),
  add_pred = TRUE
)
```

![](man/figures/forest_plot.png)

### Subgroup analysis

``` r
forest(
  model = one_stage_re,
  data = binary_outcome,
  estimand = "OR",
  studyvar = Author,
  subgroup = TRUE,
  subgroup_var = Surgery,
  xlim = c(0.1, 3.5),
  add_pred = TRUE,
  re_min_k = 4
)
```

<img src="man/figures/forest_plot_subgroup.png" width="739" />

### Risk of bias columns

``` r
forest(
  model = one_stage_re,
  data = binary_outcome,
  estimand = "OR",
  studyvar = Author,
  subgroup_var = Surgery,
  xlim = c(0.1, 3.5),
  add_pred = TRUE,
  add_rob  = TRUE
)
```

<img src="man/figures/forest_plot_rob.png" width="816" />

### Standalone risk of bias plot

``` r
rob_plot(
  data  = binary_outcome,
  rob_tool = "rob2",
  add_rob_legend = TRUE
)
```

<img src="man/figures/rob_viz.png" width="524" />

### Overall posterior plot

``` r
overall_plot(
  data = binary_outcome,
  model = one_stage_re,
  estimand = "OR",
  studyvar =  Author,
  incl_tau = TRUE,
  incl_mu_prior = TRUE,
  incl_tau_prior = TRUE,
  mu_xlim = c(0.1, 3.5),
  tau_xlim = c(0, 1),
  plot_arrangement = "vertical"
)
```

![](man/figures/overall_plot.png)

### Sensitivity analysis

``` r
sensitivity_plot(
  model = one_stage_re,
  data  = binary_outcome,
  estimand = "OR",
  studyvar = Author,
  rob_var = Overall,
  exclude_high_rob = TRUE,
  incl_pet_peese  = TRUE,
  incl_mixture = TRUE,
  incl_bma  = TRUE,
  model_bma = robma_fits_bin,
  priors = list(
    vague = normal(0, 10),
    weakreg = normal(0, 1),
    informative = normal(0, 0.5)),
  xlim = c(0.25, 1.5),
  add_null_range = TRUE
)
```

![](man/figures/sens_plot.png)

### ECDF plot

``` r
ecdf_plot(
  model = one_stage_re,
  data = binary_outcome,
  estimand = "OR",
  studyvar = Author,
  rob_var = Overall,
  exclude_high_rob = TRUE,
  incl_pet_peese = TRUE,
  incl_mixture = TRUE,
  incl_bma = TRUE,
  model_bma = robma_fits_bin,
  priors = list(weakreg = normal(0, 1)),
  xlim = c(0.25, 1.5),
  add_null_range = TRUE,
  prob_reference = "null"
)
```

![](man/figures/ecdf_plot.png)

## Data Requirements

bayesma expects a tidy data frame with one row per study.

**Binary outcomes** (`likelihood = "binomial"`)

| Column               | Description                |
|----------------------|----------------------------|
| `Author`             | Study label                |
| `Event_Control`      | Events in control arm      |
| `Event_Intervention` | Events in intervention arm |
| `N_Control`          | Total in control arm       |
| `N_Intervention`     | Total in intervention arm  |
| `Surgery`            | Subgroup variable          |
| `D1`–`D5`, `Overall` | Risk of bias domains       |

**Continuous outcomes** (`likelihood = "gaussian"`)

| Column | Description |
|----|----|
| `Author` | Study label |
| `Mean_Control`, `SD_Control`, `N_Control` | Control arm summary statistics |
| `Mean_Intervention`, `SD_Intervention`, `N_Intervention` | Intervention arm summary statistics |
| `Int_Type` | Subgroup variable |
| `D1`–`D5`, `Overall` | Risk of bias domains |

Example datasets (`binary_outcome` and `cont_outcome`) are included in
the package.

## Dependencies

**Core**

- [cmdstanr](https://mc-stan.org/cmdstanr/) +
  [CmdStan](https://mc-stan.org/users/interfaces/cmdstan) — Stan
  interface for MCMC sampling

**Modelling**

- [posterior](https://mc-stan.org/posterior/) — MCMC summaries and draws
- [loo](https://mc-stan.org/loo/) — leave-one-out cross-validation
- [bridgesampling](https://cran.r-project.org/package=bridgesampling) —
  Bayes factor computation
- [distributional](https://pkg.mitchelloharawild.com/distributional/) —
  prior distribution objects

**Visualisation**

- [ggplot2](https://ggplot2.tidyverse.org) — base plotting
- [ggdist](https://mjskay.github.io/ggdist/) — posterior density
  plotting
- [patchwork](https://patchwork.data-imaginist.com) — multi-panel
  figures
- [bayesplot](https://mc-stan.org/bayesplot/) — posterior predictive
  checks
- [ggrepel](https://ggrepel.slowkow.com) — label positioning
- [paletteer](https://emilhvitfeldt.github.io/paletteer/),
  [RColorBrewer](https://cran.r-project.org/package=RColorBrewer) —
  colour palettes
- [fontawesome](https://rstudio.github.io/fontawesome/) — risk of bias
  icons

**Data manipulation**

- [dplyr](https://dplyr.tidyverse.org),
  [tidyr](https://tidyr.tidyverse.org),
  [purrr](https://purrr.tidyverse.org),
  [tibble](https://tibble.tidyverse.org),
  [forcats](https://forcats.tidyverse.org) — tidyverse data tools
- [stringr](https://stringr.tidyverse.org),
  [glue](https://glue.tidyverse.org) — string handling
- [scales](https://scales.r-lib.org) — axis and colour scale
  transformations

**Output**

- [gt](https://gt.rstudio.com) — formatted summary tables
- [cli](https://cli.r-lib.org), [rlang](https://rlang.r-lib.org) —
  messages and tidy evaluation

**Parallel**

- [mirai](https://mirai.r-lib.org) — parallel MCMC chain execution

## Citation

If you use bayesma in your research, please cite:

    @Manual{,
      title  = {bayesma: Bayesian Meta-Analysis using Stan in R},
      author = {Benjamin Moran and Thomas Payne},
      year   = {2026},
      note   = {R package version 0.0.0.9000},
      url    = {https://github.com/BLMoran/bayesma},
    }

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
[loo](https://mc-stan.org/loo/),
[ggdist](https://mjskay.github.io/ggdist/),
[tidybayes](https://mjskay.github.io/tidybayes/), and the
[tidyverse](https://www.tidyverse.org). Without the collective effort of
the Stan and R communities, bayesma would not be possible.
