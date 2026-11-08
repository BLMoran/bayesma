# Model comparison and diagnostics

## Introduction

Fitting multiple models raises the question: which model best describes
the data? **bayesma** compares models by how well they predict studies
they have not seen, with
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md),
and summarises the comparison with
[`compare_table()`](https://blmoran.github.io/bayesma/reference/compare_table.md)
and
[`compare_plot()`](https://blmoran.github.io/bayesma/reference/compare_plot.md).

## Leave-one-study-out cross-validation

The primary comparison criterion is leave-one-study-out cross-validation
(LOSO-CV). For each study $`i`$, the model is refitted to the remaining
$`k - 1`$ studies and used to predict the withheld study’s observed
effect $`y_i`$, given its standard error $`s_i`$ (and its moderators or
risk-of-bias rating, where the model uses them). The predictive quality
is measured by the continuous ranked probability score (CRPS), averaged
over studies.

CRPS is a proper scoring rule that rewards sharpness (narrow predictive
distributions) and penalises miscalibration (predictive distributions
that miss the true value). For a predictive distribution $`F_i`$ and
observed value $`y_i`$:

``` math
\text{CRPS}(F_i, y_i) = \int_{-\infty}^{\infty} \left[F_i(x) - \mathbb{1}(x \geq y_i)\right]^2 dx
```

Lower CRPS is better. The total LOSO-CRPS is

``` math
\overline{\text{CRPS}} = \frac{1}{k} \sum_{i=1}^{k} \text{CRPS}(F_{-i}, y_i)
```

### Advantages of LOSO-CV for meta-analysis

- **Cross-stage comparability.** One-stage and two-stage models are
  fitted on different likelihoods but both produce predictive
  distributions on the effect-size scale. LOSO-CV on the effect scale
  makes them comparable.
- **Diagnostic value.** Per-study CRPS scores identify individual
  studies that a model predicts poorly — often the same studies that
  drive sensitivity analysis results.
- **No distributional assumption.** CRPS does not require the predictive
  distribution to be Gaussian, so mixture, selection and bias-corrected
  models are scored on the same footing.

**bayesma** also reports the mean held-out log predictive density
(`ELPD`), and the empirical coverage of the held-out predictive
intervals at 50%, 80%, 90% and 95%. `Miscal.` is the mean absolute
difference between empirical and nominal coverage (0 = perfectly
calibrated).

## PSIS-LOO

Within-stage comparisons (e.g. different random-effects distributions
with the same likelihood) can also use PSIS-LOO, which approximates
leave-one-observation-out cross-validation from a single fit.
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md)
always computes it and reports the expected log predictive density
(`elpd_loo`) and the difference from the best model in each stage
(`elpd_diff`).

PSIS-LOO reports a Pareto $`\hat{k}`$ for each observation. Observations
with $`\hat{k} > 0.7`$ are influential and their LOO contribution is
unreliable; LOSO-CV, which actually refits the model, is preferable
then. In one-stage models the observations are arms rather than studies,
so PSIS-LOO is not comparable across stages. See [Model Comparison (WAIC
/
LOO)](https://blmoran.github.io/bayesma/articles/model-comparison-waic-loo.md)
for more detail.

## Running model comparison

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
fit_ce <- refit_bayesma(fit_re, model_type = "common_effect")
fit_t  <- refit_bayesma(fit_re, re_dist = "student_t")

comp <- compare_models(
  "Common-effect" = fit_ce,
  "RE Gaussian"   = fit_re,
  "RE Student-t"  = fit_t
)

comp
compare_table(comp)
compare_plot(comp)
```

LOSO-CV refits every model once per study, so with $`k`$ studies and
$`m`$ models it runs $`k \times m`$ fits. Set `loso = FALSE` and
`criterion = "loo"` for a quick PSIS-LOO-only comparison while screening
candidates. Progress messages can be silenced with `quiet = TRUE`.

## Interpreting compare_table()

[`compare_table()`](https://blmoran.github.io/bayesma/reference/compare_table.md)
returns a `gt` table with one row per model, ranked by mean LOSO-CRPS
(or by ELPD with `criterion = "loo"`):

| Column | Description |
|----|----|
| CRPS | Mean LOSO-CRPS (lower = better) |
| ELPD | Mean held-out log predictive density (higher = better) |
| 95% Cov. | Share of held-out studies inside their 95% predictive interval |
| 95% Width | Mean width of those intervals |
| Miscal. | Mean absolute difference between empirical and nominal coverage |
| ELPD (SE), ΔELPD (SE) | PSIS-LOO, compared within stage only |
| Pareto k | Number of observations with $`\hat{k} > 0.7`$ |

The same numbers are available as a tibble in `comp$comparison`. Small
differences in CRPS are usually negligible, so prefer the simpler model
when they are close.

## Interpreting compare_plot()

[`compare_plot()`](https://blmoran.github.io/bayesma/reference/compare_plot.md)
draws one of four plots, chosen with `type`:

- `"loso_crps"` (default): the held-out CRPS of every study under each
  model, with the mean marked.
- `"calibration"`: empirical against nominal coverage of the held-out
  predictive intervals. A well-calibrated model lies on the diagonal.
  Points above it mean intervals that are too wide (conservative);
  points below mean intervals that are too narrow.
- `"elpd"`: PSIS-LOO ELPD with standard errors, one panel per stage.
- `"pareto_k"`: the Pareto $`\hat{k}`$ of each observation.

## Per-study diagnostics

The per-study LOSO results are stored for each model in
`comp$loso_list`. Large per-study CRPS values flag studies that a model
predicts poorly, which is useful for finding influential or outlying
studies:

``` r

comp$loso_list[["RE Gaussian"]]$per_study |>
  dplyr::arrange(dplyr::desc(crps)) |>
  head(5)
```

## When not to compare models

LOSO-CV is not an appropriate tool for selecting between a model with
and without a potential moderator — the moderator comparison is a
question about explanation, not prediction over a fixed set of studies.
Look at the posterior of the moderator coefficients from
[`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
instead.

Similarly, comparing a bias-corrected model to an uncorrected model with
CRPS conflates model fit with bias correction — a model that perfectly
reproduces biased data will outscore a correctly specified but
bias-adjusted model. See [Bias &
Heterogeneity](https://blmoran.github.io/bayesma/articles/bayesian-egger-test.md)
for appropriate diagnostics.
