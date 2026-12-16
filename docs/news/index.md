# Changelog

## bayesma 0.0.0.9000

- Model fitting runs through one six-step pipeline (validate, Stan data,
  Stan code, fit, extract, assemble) shared by
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
  [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  and
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md),
  with each step dispatching on the model specification.
- New `backend` argument: `"cmdstanr"` (default), `"rstan"`, `"stanli"`
  or `"stanr"`. Sampler arguments use the ‘cmdstanr’ names for every
  backend.
- New `engine` argument: `"nuts"` (default) or `"walnuts"` (with
  `"stanli"` or `"stanr"`).
- Fits store their draws, sampler diagnostics and metadata in one object
  with the same methods for every backend, so saved fits keep their
  draws.
- Fits store their settings as values instead of the call, and keep only
  the data columns the model used.
  [`refit_bayesma()`](https://blmoran.github.io/bayesma/reference/refit_bayesma.md)
  refits from these settings.
- [`print()`](https://rdrr.io/r/base/print.html) shows the backend and
  sampler, and
  [`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
  names the sampler and shows checks an engine does not record as `n/a`.
- [`egger()`](https://blmoran.github.io/bayesma/reference/egger.md)
  gains `backend`, defaulting to the backend of a `bayesma` fit.
- bayesma now covers model fitting and model checking only. The
  meta-analysis workflow, forest plots and reporting move to the other
  suite packages.
- Arguments are renamed to `study_var`, `year_var`, `rob_var` and
  `arm_var`.
- [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md)
  fits meta-regressions, with
  [`mreg_effects()`](https://blmoran.github.io/bayesma/reference/mreg_effects.md),
  [`mreg_table()`](https://blmoran.github.io/bayesma/reference/mreg_table.md)
  and
  [`mreg_plot()`](https://blmoran.github.io/bayesma/reference/mreg_plot.md)
  for effects at chosen moderator values.
- `meta_multi()` is replaced by
  [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  (several outcomes),
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  (several time points) and `bayesma(arm_var = ...)` for multi-arm
  trials, in one-stage and two-stage models.
- `measure = "MedD"` pools differences in medians estimated by quantile
  estimation (metamedian).
- [`design_effect()`](https://blmoran.github.io/bayesma/reference/design_effect.md)
  and the `design_effect` argument give effective sample sizes for
  cluster and crossover trials.
- [`bayesma_marginal()`](https://blmoran.github.io/bayesma/reference/bayesma_marginal.md)
  and
  [`marginal_table()`](https://blmoran.github.io/bayesma/reference/marginal_table.md)
  give risk differences, absolute risk reductions and average treatment
  effects from a fitted model.
- Printed probabilities beyond 0.99 and 0.01 show as `>0.99` and
  `<0.01`.
- Sampler output is silent by default, and each fit writes CSV files
  with unique names.
