# Models overview

## Bayesian meta-analysis models in **bayesma**

The **bayesma** package fits Bayesian meta-analysis models in Stan. The
models differ in how they handle:

- between-study heterogeneity
- the shape of the distribution of true effects
- study-level bias
- publication bias and small-study effects
- moderators of the treatment effect

### Available models

| Model | Function / argument | Purpose |
|----|----|----|
| Common-effect | `bayesma(model_type = "common_effect")` | Assumes a single true effect across studies |
| Random-effects | `bayesma(model_type = "random_effect")` | Allows true effects to vary between studies |
| One-stage | `bayesma(stage = "one_stage")` | Models arm-level data with an exact likelihood |
| Two-stage | `bayesma(stage = "two_stage")` | Models study effect sizes and standard errors |
| Difference in medians | `bayesma(measure = "MedD")` | Pools medians reported with quartiles or ranges |
| Design effects | `bayesma(design_effect = ...)` | Effective sample sizes for cluster and crossover trials |
| Marginal effects | [`bayesma_marginal()`](https://blmoran.github.io/bayesma/reference/bayesma_marginal.md) | Risk difference, ARR, ATE and ATT from a fitted model |
| Alternative RE distributions | `bayesma(re_dist = ...)` | Student-t, skew-normal or two-cluster random effects |
| Small-sample adjustments | `bayesma(small_sample = ...)` | HKSJ-type and t-approximation adjustments |
| Meta-regression | [`bayesma_mreg()`](https://blmoran.github.io/bayesma/reference/bayesma_mreg.md) | Relates effects to study-level moderators |
| Multi-arm trials | `bayesma(arm_var = ...)` | Several intervention arms sharing a control arm |
| Multivariate | [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md) | Several outcomes per study |
| Longitudinal | [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md) | Several time points per study |
| PET-PEESE | `bayesma(model_type = "pet_peese")` | Regression-based small-study bias correction |
| Bias-corrected models | `bayesma(model_type = "bc_verde" / "bc_jung")` | Adjust for systematic study bias |
| Selection models | `bayesma(model_type = "copas" / "selection")` | Adjust for publication bias |
| Mixture and outlier models | `bayesma(model_type = "mixture" / "outlier")` | Subpopulations and outlying studies |

Each article explains the statistical model, its assumptions, and how to
fit it with **bayesma**.

### A note on the examples

The examples use the `binary_outcome` and `cont_outcome` datasets that
ship with the package. Fitting needs
[cmdstanr](https://mc-stan.org/cmdstanr/) and CmdStan, so the code in
these articles is shown but not run when the site is built.
