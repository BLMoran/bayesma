# Bias-adjusted model using risk of bias (Jung & Aloe 2026)

## Introduction

Publication bias and selection models address inflation caused by the
publication process. A different problem is **within-study bias**: some
studies report distorted effects because of methodological weaknesses
(inadequate randomisation, lack of blinding, missing outcome data,
selective reporting), whether or not they were selectively published.

Systematic reviews already assess this with risk-of-bias tools such as
RoB 2 or ROBINS-I. Jung & Aloe (2026) adapt the bias-corrected model of
Verde (2021) so that each study’s bias status is informed by its
risk-of-bias rating, instead of being entirely latent.

**bayesma** fits this model with `model_type = "bc_jung"`. It shares its
structure with the [Verde (2021)
model](https://blmoran.github.io/bayesma/articles/bias-adjusted-verde.md)
(`model_type = "bc_verde"`); read that article first for the model in
detail.

## Model specification

As in the Verde model, each study is either unbiased, with effect drawn
from $`\mathcal{N}(\mu, \tau^2)`$, or biased, with effect drawn from a
shifted and more dispersed distribution:

``` math
y_i \mid I_i = 0 \sim \mathcal{N}\!\left(\mu,\; \tau^2 + s_i^2\right), \qquad
y_i \mid I_i = 1 \sim \mathcal{N}\!\left(\mu + \text{sign} \cdot \mu_\beta,\; \tau^2 / q_i + s_i^2\right)
```

with $`q_i \sim \text{Beta}(\nu, 1)`$. The difference is how the bias
indicator $`I_i`$ is determined. With $`R_i`$ the study’s overall
risk-of-bias rating:

| Rating | Bias status |
|----|----|
| Low | Unbiased: $`I_i = 0`$ |
| High (serious, critical) | Biased: $`I_i = 1`$ |
| Unclear (some concerns, moderate) | Biased with probability $`\pi_\text{bias}`$ |

So only the unclear studies contribute a mixture to the likelihood;
low-risk studies inform $`\mu`$ and $`\tau`$ directly, and high-risk
studies inform the bias parameters directly. This makes the model much
better identified than the fully latent Verde model, at the cost of
trusting the risk-of-bias assessment.

## Risk-of-bias ratings

Pass the overall rating column with `rob_var`. **bayesma** recognises
these values (case-insensitive):

| Code    | Accepted values                                             |
|---------|-------------------------------------------------------------|
| Low     | `"low"`, `0`                                                |
| Unclear | `"unclear"`, `"some concerns"`, `"some"`, `"moderate"`, `1` |
| High    | `"high"`, `"serious"`, `"critical"`, `2`                    |

Any other value is an error. Domain-level ratings can be combined into
an overall rating beforehand, e.g. with the worst-domain rule of RoB 2.

## Priors

| Parameter | Setting | Default |
|----|----|----|
| $`\mu`$ | `mu_prior` | `normal(0, 1)` |
| $`\tau`$ | `tau_prior` | `normal(0, 0.5)` (half-normal) |
| $`\mu_\beta`$ | `bias_control$mu_beta_prior` | `normal(0, 1)` (half-normal) |
| $`\pi_\text{bias}`$ (unclear studies) | `bias_control$pi_prior` | `beta(1, 1)`, or elicited from `K` |
| $`\nu`$ | `bias_control$nu` | fixed at 0.5 |

Instead of estimating $`\pi_\text{bias}`$, it can be fixed with
`bias_control$p_unclear`, e.g. `p_unclear = 0.5` to treat an unclear
rating as a coin flip. As in the Verde model, `bias_control$K` elicits a
prior for $`\pi_\text{bias}`$ from the number of studies at risk of bias
(see
[`elicit_bias_prior()`](https://blmoran.github.io/bayesma/reference/elicit_bias_prior.md)).

The bias direction is set with `bias_control$direction`; by default it
is the direction that exaggerates benefit.

## Fitting the model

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

fit_jung <- refit_bayesma(fit, model_type = "bc_jung", rob_var = Overall)
fit_jung
```

With unclear studies treated as biased with probability 0.5:

``` r

fit_jung_half <- refit_bayesma(
  fit,
  model_type = "bc_jung",
  rob_var = Overall,
  bias_control = list(p_unclear = 0.5)
)
```

## Key estimands

| Parameter | Interpretation |
|----|----|
| `mu` | Bias-adjusted pooled effect (unbiased studies) |
| `prediction` | Effect of a new, unbiased study |
| `tau` | Heterogeneity among unbiased studies |
| Biased-component mean | $`\mu + \text{sign} \cdot \mu_\beta`$ |
| Mean bias (mu_beta) | Average shift of biased studies |
| Pr(biased \| unclear RoB) | $`\pi_\text{bias}`$ (when estimated) |
| Effective unbiased studies (N+) | Expected number of unbiased studies |
| Pr(\|mu_beta\| \> 2 tau) | Diagnostic for well-separated components |

Each study’s posterior probability of being biased (0 for low risk, 1
for high risk) is in the `pr_bias` column of `fit_jung$forest_df`.

## Comparing with the uncorrected model

Report the bias-adjusted estimate alongside the unadjusted one:

``` r

bayesma_table(fit)
bayesma_table(fit_jung)
```

A shift in $`\mu`$ towards the null from the standard model to the
bias-adjusted model indicates that studies at risk of bias inflate the
naive pooled estimate. Predictive model comparison is not a good guide
here: the two models answer different questions, and a model that
reproduces biased data well is not thereby a better estimate of the
unbiased effect.

## Limitations

- The model is only as good as the risk-of-bias assessment.
  Misclassified studies, particularly high-risk studies that are in fact
  unbiased, distort the estimate.
- Bias is assumed to act in one known direction. Check
  `bias_control$direction` against subject-matter knowledge.
- With few low-risk studies, $`\mu`$ rests on very little data, and its
  posterior will be wide. That is an honest reflection of the evidence.
- Bias status is assumed to be independent of the true effect.

## Stan code

The Stan program is the same as for the [Verde
model](https://blmoran.github.io/bayesma/articles/bias-adjusted-verde.html#stan-code);
only the data differ. `rob[i]` holds the coded rating (0, 1 or 2), and
`bc_loglik()` uses the unbiased density for `rob == 0`, the biased
density for `rob == 2`, and the mixture for `rob == 1`. With `p_unclear`
set, `pi_bias` is passed as data instead of being a parameter.

## Parameterisation

As for the Verde model: study effects are integrated out, bias
indicators are marginalised, and the bias direction is supplied as data
so that $`\mu_\beta \geq 0`$ is identified.

## Known sampling difficulties

The model is usually better behaved than the Verde model, because the
low- and high-risk studies anchor the two components. Problems arise
when there are no low-risk studies (nothing anchors $`\mu`$) or no high-
or unclear-risk studies (nothing informs the bias). **bayesma** warns
when a bias model is fitted to fewer than 10 studies.

## References

Jung Y, Aloe AM (2026). Domain-specific bias adjustment in Bayesian
meta-analysis. *Research Synthesis Methods*.

Verde PE (2021). A bias-corrected meta-analysis model for combining
studies of different types and quality. *Biometrical Journal*, 63(8),
1618–1640.
