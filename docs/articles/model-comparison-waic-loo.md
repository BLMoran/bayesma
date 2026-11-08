# Model comparison (WAIC / LOO)

## Introduction

Formal model comparison in **bayesma** uses predictive accuracy
criteria. This vignette covers the widely applicable information
criterion (WAIC), LOO information criterion (LOO-IC), and
leave-one-study-out cross-validation (LOSO-CV), explaining when to use
each and how to interpret the output.

For the comparison workflow and function reference, see [Model
Comparison &
Diagnostics](https://blmoran.github.io/bayesma/articles/model-comparison-diagnostics.md).

## WAIC

WAIC (Watanabe, 2010) approximates the expected log predictive density
for new data:

``` math
\text{WAIC} = -2\left(\sum_{i=1}^{n} \log \overline{p}(y_i \mid \boldsymbol{\theta}) - \sum_{i=1}^{n} \text{Var}_{\text{post}}[\log p(y_i \mid \boldsymbol{\theta})]\right)
```

The first term is the in-sample log predictive density; the second term
penalises model complexity (effective number of parameters). Lower WAIC
is better.

WAIC is fully Bayesian, using the entire posterior distribution rather
than a point estimate. It can be computed directly from the pointwise
log-likelihood that every **bayesma** model stores, without refitting:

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

loo::waic(fit$fit$draws("log_lik", format = "matrix"))
```

PSIS-LOO is generally preferred to WAIC, and is what
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
reports.

## LOO-IC

LOO-IC approximates leave-one-observation-out cross-validation using
Pareto-smoothed importance sampling (PSIS-LOO; Vehtari et al., 2017):

``` math
\text{LOO-IC} = -2 \sum_{i=1}^{n} \log p(y_i \mid \mathbf{y}_{-i})
```

PSIS-LOO is more reliable than WAIC for heavy-tailed posteriors and
provides per-observation diagnostics (Pareto $`\hat{k}`$).

``` r

fit$fit$loo()
```

Pareto $`\hat{k}`$ values: - $`\hat{k} < 0.5`$: LOO reliable -
$`0.5 \leq \hat{k} < 0.7`$: LOO somewhat reliable -
$`\hat{k} \geq 0.7`$: LOO unreliable for this observation; use LOSO-CV

## LOSO-CV

LOSO-CV (leave-one-study-out) refits the model $`k`$ times, each time
withholding one study and predicting it from the remaining $`k-1`$
studies. It is the gold standard for meta-analytic model comparison
because:

- It is exact (no approximation).
- It is defined on the effect-size scale, enabling comparison across
  one-stage and two-stage models.
- It naturally handles influential studies (high-$`\hat{k}`$
  observations in LOO).

``` r

compare_models(model1, model2, criterion = "loso")
```

LOSO-CV is computationally expensive ($`k`$ additional fits per model).
Use it for the primary model comparison after candidates have been
screened with PSIS-LOO:

``` r

compare_models(model1, model2, loso = FALSE, criterion = "loo")
```

## Comparing models

``` r

fit_ce <- refit_bayesma(fit, model_type = "common_effect")
fit_t  <- refit_bayesma(fit, re_dist = "student_t")

comp <- compare_models(
  "Common effect" = fit_ce,
  "RE Gaussian"   = fit,
  "RE Student-t"  = fit_t,
  criterion       = "loso"
)

compare_table(comp)
compare_plot(comp, type = "calibration")
```

### Interpreting the comparison

`comp$comparison` holds one row per model:

| Column | Meaning |
|----|----|
| `loso_crps` | Mean LOSO-CRPS (lower = better) |
| `loso_elpd` | Mean held-out log predictive density (higher = better) |
| `loso_cover_95`, `loso_width_95` | Empirical coverage and mean width of the 95% predictive intervals |
| `loso_miscal` | Mean absolute difference between empirical and nominal coverage at 50/80/90/95% |
| `elpd_loo`, `se_elpd_loo`, `p_loo` | PSIS-LOO estimates |
| `elpd_diff`, `se_diff` | PSIS-LOO difference from the best model in the same stage |
| `n_high_k`, `max_k` | Pareto $`\hat{k}`$ diagnostics |

A model is preferred if its `loso_crps` is lowest and its coverage is
well calibrated (close to the nominal levels). A model with lower CRPS
but poor calibration should be investigated further. The coverage at
every level is in `comp$loso_list[[model]]$calibration`.

### Comparing non-nested models

PSIS-LOO differences between models fitted to the same data
(e.g. Gaussian vs Student-$`t`$ random effects) can be judged against
the standard error of the difference, `se_diff`:

``` math
z = \frac{\Delta\text{ELPD}}{\text{SE}(\Delta\text{ELPD})}
```

A large $`|z|`$ indicates the difference is unlikely to be sampling
noise. Interpret it cautiously: with few studies the standard error is
itself unreliable, and a difference can be statistically clear yet
practically negligible.

## When model comparison is not appropriate

- **Non-comparable data.** PSIS-LOO values for models of different data
  (one-stage vs two-stage, or log-OR vs log-RR) are not comparable.
  LOSO-CV handles one- vs two-stage models on a common effect scale;
  models of different effect measures should not be compared at all.
- **Bias-corrected vs uncorrected models.** These models are answering
  different questions; model comparison is misleading. Report them side
  by side as a sensitivity analysis instead.
