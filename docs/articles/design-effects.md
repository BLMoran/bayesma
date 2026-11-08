# Design effects

## Introduction

Cluster and crossover trials do not give the same precision as a
parallel trial of the same size. A design effect summarises the
difference. **bayesma** applies it by dividing each study’s sample sizes
by its design effect, and computes the effect size and standard error
from these *effective* sample sizes.

## Design effects by trial design

[`design_effect()`](https://blmoran.github.io/bayesma/reference/design_effect.md)
computes the design effect of each study:

| `design` | Design effect | Arguments |
|----|----|----|
| `"parallel"` | $`1`$ |  |
| `"cluster"` | $`1 + (m - 1)\rho_w`$ | `m`, `rho_w` |
| `"crossover"` | $`(1 - \rho_{wp}) / 2`$ | `rho_wp` |
| `"cluster_crossover"` | $`1 + (m - 1)\rho_w - m\rho_b`$ | `m`, `rho_w`, `rho_b` |

- $`m`$ is the mean number of participants per cluster, or per
  cluster-period in a cluster crossover trial
- $`\rho_w`$ is the within-period intracluster correlation
- $`\rho_b`$ is the between-period intracluster correlation
- $`\rho_{wp}`$ is the within-person correlation across periods

## What is adjusted

| Measure | Divided by the design effect | Unchanged |
|----|----|----|
| OR, RR | Events and sample sizes |  |
| IRR | Events and person-time |  |
| MD, SMD | Sample sizes | Means and SDs |
| MedD | Sample sizes | Medians, quartiles, ranges, means and SDs |

For OR, RR, IRR and MD, the effect size stays the same and the standard
error is multiplied by $`\sqrt{\text{design effect}}`$, apart from
studies that need a continuity correction. For SMD, the small-sample
correction uses the effective sizes, so the effect size can change
slightly.

## Entering arm sizes

The formulas assume a particular meaning for `n_ctrl` and `n_int`:

- **Cluster trials:** participants in each arm.
- **Crossover trials:** `n_ctrl + n_int` must equal the number of
  participants, so each participant is counted once. Enter a trial of 40
  participants as 20 and 20. Entering 40 in both arms makes the standard
  error too small by a factor of $`\sqrt{2}`$.
- **Cluster crossover trials:** `n_ctrl + n_int` is the total number of
  observations across both periods.

A crossover design effect is below 1, so the effective sample size is
larger than the observed one. With 40 participants entered as 20 and 20,
an SD of 2 and $`\rho_{wp} = 0.6`$, the design effect is 0.2 and each
arm has an effective size of 100. The standard error is then
$`\sqrt{2 \cdot 2^2 (1 - 0.6) / 40} = 0.28`$, which is the standard
error of a paired analysis.

## Fitting

Add the design effect as a column, then pass it to
[`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md):

``` r

library(bayesma)

trials <- binary_outcome |>
  dplyr::mutate(
    design = rep(c("parallel", "cluster", "crossover"), length.out = dplyr::n()),
    deff = design_effect(design, m = 25, rho_w = 0.05, rho_wp = 0.6)
  )

fit <- bayesma(
  trials,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention,
  design_effect = deff
)
```

`design_effect` also accepts a single number or a direct call:

``` r

refit_bayesma(fit, design_effect = 1.5)
```

The correlations are rarely reported, so report results under a range of
values.

## Observed and effective sizes

The data in `fit$input_data` keep the observed sizes.
`fit$meta$design_adjustment` has one row per study, with the design
effect, the observed values, and the effective values with the suffix
`_eff`. It is `NULL` when no design effect is used.

``` r

fit$meta$design_adjustment
```

`fit$es` holds the effect sizes and standard errors computed from the
effective sizes. Tables that show the observed sizes should take the
effect sizes from `fit$es`, and state that the sizes shown are observed
while the effect sizes use the effective ones.

## Limitations

- Two-stage models only. Effective counts are not whole numbers, so they
  cannot enter binomial or Poisson likelihoods.
  [`egger()`](https://blmoran.github.io/bayesma/reference/egger.md) uses
  `method = "sample"` for the same reason.
- [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  and
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  do not take a design effect. With `arm_var`, give one value per study,
  in a two-stage model.
- A study whose effective size is 1 or less in an arm stops with an
  error.
- The design effect is treated as known, so uncertainty in the
  correlations is not carried through to the posterior.
- The cluster formula uses the mean cluster size and does not account
  for unequal cluster sizes.

## References

Arnup SJ, McKenzie JE, Hemming K, Pilcher D, Forbes AB (2017).
Understanding the cluster randomised crossover design: a graphical
illustration of the components of variation and a sample size tutorial.
*Trials*, 18, 381.

Higgins JPT, Eldridge S, Li T (2023). Chapter 23: Including variants on
randomized trials. In *Cochrane Handbook for Systematic Reviews of
Interventions*.

Rao JNK, Scott AJ (1992). A simple method for the analysis of clustered
binary data. *Biometrics*, 48(2), 577–585.
