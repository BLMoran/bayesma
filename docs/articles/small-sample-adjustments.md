# Small-sample adjustments

## Introduction

Standard two-stage random-effects meta-analysis treats the within-study
standard errors $`s_i`$ as known. This is approximately valid when each
study is large, but when studies have small samples the $`s_i`$ are
estimated with non-trivial uncertainty. Ignoring this uncertainty
produces credible intervals for $`\mu`$ that are too narrow.

Two adjustments are supported in **bayesma**: the
Hartung–Knapp–Sidik–Jonkman (HKSJ) correction and a $`t`$-approximation
to the reference distribution.

## The HKSJ correction

Hartung (1999), Knapp and Hartung (2003), and Sidik and Jonkman (2006)
independently proposed a correction to the variance of the pooled
estimator that accounts for the imprecision of $`\hat{\tau}^2`$.

The standard pooled estimator is

``` math
\hat{\mu} = \frac{\sum_i w_i y_i}{\sum_i w_i}, \qquad w_i = \frac{1}{s_i^2 + \hat{\tau}^2}
```

The HKSJ correction replaces the usual variance estimator with

``` math
\widehat{\text{Var}}_\text{HK}(\hat{\mu}) = \frac{1}{k(k-1)} \sum_{i=1}^k w_i (y_i - \hat{\mu})^2
```

Inference then uses a $`t_{k-1}`$ reference distribution rather than
$`\mathcal{N}(0,1)`$. Simulation studies show that the HKSJ correction
substantially improves coverage when $`k < 20`$, with the improvement
most pronounced at $`k < 10`$.

### Bayesian implementation

In a Bayesian framework the HKSJ correction is implemented by replacing
the Gaussian sampling model with a scaled $`t`$ model:

``` math
y_i \mid \theta_i, \phi \sim t_{k-1}\!\left(\theta_i,\, \phi \cdot s_i\right)
```

where $`\phi > 0`$ is a multiplicative scale factor estimated from the
data. The default prior is $`\phi \sim \text{Half-}t_3(0, 1)`$
(`phi_prior = "student_t(3, 0, 1)"`, truncated at zero).

This formulation recovers the spirit of the HKSJ correction —
acknowledging that the $`s_i`$ may be imprecise — within a fully
Bayesian model.

## The $`t`$-approximation

A simpler adjustment replaces the Gaussian reference distribution for
$`\hat{\mu}`$ with a $`t_{k-1}`$ distribution, without modifying the
likelihood. This is the approach recommended by Hedges and Vevea (1998)
for frequentist meta-analysis and is sometimes referred to as the
DerSimonian–Kacker–Hartung approach.

In **bayesma** the $`t`$-approximation is implemented by turning the
`normal(m, s)` prior on $`\mu`$ into a `student_t(k - 1, m, s)` prior,
widening its tails to match what a $`t`$ reference distribution would
imply. It therefore needs `mu_prior` to be a `normal()` prior. This is a
conservative choice: it adds uncertainty that is not directly estimated
from the data.

## When to use each adjustment

| Situation | Recommendation |
|----|----|
| $`k \geq 20`$, studies reasonably large | No adjustment needed |
| $`k < 20`$ or some studies have $`n < 30`$ | HKSJ adjustment |
| $`k < 5`$ | HKSJ; also consider informative priors on $`\tau`$ |

The HKSJ correction is the preferred adjustment when $`k`$ is small. The
$`t`$-approximation is a computationally cheaper alternative with
slightly lower power.

## Specifying adjustments in bayesma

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

fit_hksj <- refit_bayesma(fit, small_sample = "hksj")
fit_tapprox <- refit_bayesma(fit, small_sample = "t_approx")

fit_hksj
```

`small_sample` is only available for two-stage models (a one-stage model
uses the exact likelihood, so the $`s_i`$ are not treated as known) and
cannot be combined with the bias models. The printed HKSJ fit shows the
adjusted likelihood and the prior on $`\phi`$; the posterior for
$`\phi`$ itself is available with `fit_hksj$fit$summary("phi")`.

## Interaction with RE distribution

The HKSJ correction and the choice of RE distribution (Gaussian,
Student-$`t`$, skew-normal) are independent. A Student-$`t`$ RE
distribution with HKSJ correction accounts for both the between-study
distributional form and the imprecision of within-study variance
estimates.

## Simulation evidence

Simulations under a range of $`k`$ (5 to 30), $`\tau`$ values (0 to 1 on
the log-OR scale), and study sizes consistently show that:

- the unadjusted estimator has 80–88% coverage at the nominal 95% level
  when $`k < 10`$
- HKSJ restores coverage to 93–96% in the same settings
- the $`t`$-approximation restores coverage to 91–94%

The HKSJ advantage over the $`t`$-approximation is largest when
$`\hat{\tau}^2`$ is estimated with high uncertainty, i.e., when $`k`$ is
small and $`\tau`$ is large.

## Stan code

### HKSJ adjustment

The changes from the standard random-effects model
(`stan_code(fit_hksj)`) are the scale parameter and the $`t`$
likelihood:

``` stan
parameters {
  real mu;
  real<lower=0> tau;
  vector[S] z;
  real<lower=0> phi;
}

transformed parameters {
  vector[S] theta = mu + tau * z;
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  phi ~ student_t(3, 0, 1);
  y ~ student_t(S - 1, theta, phi * se);
}
```

### $`t`$-approximation

The model is the standard random-effects model with a different prior on
$`\mu`$. With 12 studies and `mu_prior = "normal(0, 1)"`:

``` stan
model {
  mu ~ student_t(11, 0, 1);
  tau ~ normal(0, 0.5);
  z ~ std_normal();
  y ~ normal(theta, se);
}
```

## Parameterisation

The HKSJ model estimates $`\phi`$ as an additional parameter. Values
$`\phi < 1`$ indicate less variability than expected from the $`s_i`$
alone (uncommon); $`\phi > 1`$ indicates overdispersion. The $`\phi`$
posterior serves as a diagnostic: if $`\phi`$ is concentrated well above
1, the standard errors are systematically underestimated.

## Known Sampling Difficulties

The HKSJ model uses a $`t`$ likelihood, which is slightly slower than
the Gaussian but typically converges without difficulty. The
$`t`$-approximation has no additional computational cost over the
standard RE model.

## How bayesma calls these models

``` r

bayesma(..., small_sample = "hksj", phi_prior = "student_t(3, 0, 1)")
bayesma(..., small_sample = "t_approx", mu_prior = "normal(0, 1)")
```

The HKSJ adjustment also changes the leave-one-study-out predictive
distribution used by
[`compare_models()`](https://blmoran.github.io/bayesma/reference/compare_models.md):
a held-out study is predicted with the same scaled $`t`$ sampling model,
so adjusted and unadjusted fits can be compared directly.
