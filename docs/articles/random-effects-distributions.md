# Alternative random-effects distributions

## Introduction

The standard random-effects model places a Gaussian distribution on the
study-level true effects:

``` math
\theta_i \sim \mathcal{N}(\mu, \tau^2)
```

This assumption is convenient but not always appropriate. When the
distribution of true effects is heavy-tailed, asymmetric, or bimodal —
for example, because a minority of studies target fundamentally
different populations or use qualitatively different implementations —
the Gaussian assumption can distort the pooled estimate and understate
predictive uncertainty.

**bayesma** supports three alternatives, chosen with `re_dist`:
Student-$`t`$ (`"student_t"`), skew-normal (`"skew_normal"`) and a
two-cluster normal mixture (`"two_cluster"`).

In every case the random effects are standardised,
$`\theta_i = \mu + \tau z_i`$ with $`E[z_i] = 0`$ and
$`\text{Var}[z_i] = 1`$. So $`\mu`$ is always the **mean** of the true
effects and $`\tau`$ their **standard deviation**, whatever the shape.
This keeps $`\mu`$, $`\tau`$ and their priors comparable across
distributions; only the shape changes.

`re_dist` is available for `model_type = "random_effect"`, `"pet_peese"`
and `"copas"`, with one- or two-stage models and with moderators.

## Gaussian (default)

``` math
\theta_i \sim \mathcal{N}(\mu, \tau^2)
```

The Gaussian is the natural starting point. It implies symmetric
heterogeneity and exponentially light tails: very large deviations from
$`\mu`$ are treated as extremely unlikely. Use it as the default; switch
to an alternative only when there is substantive or data-driven reason.

## Student-$`t`$

``` math
z_i \sim t_\nu\!\left(0,\; \sqrt{(\nu - 2)/\nu}\right), \qquad \nu > 2
```

The Student-$`t`$ distribution adds a degrees-of-freedom parameter
$`\nu`$ that controls tail heaviness. The scale $`\sqrt{(\nu - 2)/\nu}`$
gives $`z_i`$ unit variance, so $`\tau`$ remains the SD of the true
effects. As $`\nu \to \infty`$ it converges to the Gaussian; at
$`\nu = 3`$ the tails are substantially heavier. Heavy tails mean that
large study-level deviations from $`\mu`$ are more plausible, reducing
the influence of outlier studies on the pooled estimate.

A prior on $`\nu`$ must be specified. **bayesma** uses

``` math
\nu \sim \text{Gamma}(2, 0.1), \quad \nu > 2
```

by default (`nu_prior = "gamma(2, 0.1)"`). It has median about 17 and
allows both very heavy and near-Gaussian tails.

The Student-$`t`$ random-effects model is appropriate when:

- a small number of studies have effects far from the bulk
- the source of those deviations is unknown and possibly real (not
  artefact)
- the analyst wants to downweight outliers without excluding them

## Skew-normal

``` math
z_i \sim \text{SN}(\xi_\alpha, \omega_\alpha, \alpha)
```

The skew-normal distribution generalises the Gaussian with a shape
parameter $`\alpha`$ that controls the direction and degree of
asymmetry. The location $`\xi_\alpha`$ and scale $`\omega_\alpha`$ are
functions of $`\alpha`$ chosen so that $`z_i`$ has mean 0 and
variance 1. When $`\alpha = 0`$ the model reduces to the Gaussian.
Positive $`\alpha`$ yields a right-skewed distribution of effects;
negative $`\alpha`$ a left-skewed distribution.

The skew-normal is appropriate when:

- there is a directional floor or ceiling effect (e.g., effects cannot
  be negative)
- a literature has a mixture of small and large positive effects but few
  negative effects
- theoretical reasons exist to expect asymmetric heterogeneity

**bayesma** uses $`\alpha \sim \mathcal{N}(0, 2^2)`$ by default
(`alpha_prior = "normal(0, 2)"`). The printed fit also reports the
implied skewness of the effect distribution, which is easier to
interpret than $`\alpha`$; the skew-normal’s skewness is bounded at
about $`\pm 0.995`$.

## Two-cluster mixture

``` math
z_i \sim w\, \mathcal{N}\!\left(-(1 - w)d,\; 1 - \lambda\right) + (1 - w)\, \mathcal{N}\!\left(w d,\; 1 - \lambda\right), \qquad d = \sqrt{\frac{\lambda}{w(1 - w)}}
```

The two-cluster distribution allows the true effects to be bimodal: two
normal clusters with a common within-cluster SD. It has two shape
parameters:

- $`w`$: the weight of the lower cluster.
- $`\lambda \in [0, 1)`$: the share of the between-study variance
  $`\tau^2`$ that comes from the separation of the clusters.
  $`\lambda = 0`$ is the Gaussian; as $`\lambda`$ grows the clusters
  move apart.

The means are placed so that the mixture still has mean $`\mu`$ and SD
$`\tau`$. The lower cluster always has weight $`w`$, which identifies
the labels without an ordering constraint. The printed fit reports both
cluster means and the posterior probability that the distribution
actually has two peaks, `Pr(two clusters)`. A two-component normal
mixture is bimodal only when its components are far enough apart, so
this is often much lower than $`\lambda`$ alone suggests.

The two-cluster distribution is appropriate when:

- substantive theory predicts two distinct populations of studies
  (e.g. short vs long follow-up; low vs high dose)
- the forest plot shows a clear gap
- an unmeasured qualitative moderator is suspected

Default priors are $`w \sim \text{Beta}(2, 2)`$ and
$`\lambda \sim \text{Beta}(1, 2)`$ (`w_prior`, `lambda_prior`);
$`\lambda`$’s prior favours small separations.

**Caution**: bimodality is hard to detect with few studies (typically
you need $`k \geq 20`$). With small $`k`$ the posterior for $`\lambda`$
largely reflects its prior. For mixtures whose components have their own
heterogeneity, or that combine mixing with selection, see the [Maier
mixture
model](https://blmoran.github.io/bayesma/articles/mixture-model-maier.md)
(`model_type = "mixture"`); for single outlying studies see [RE Mixture
Models](https://blmoran.github.io/bayesma/articles/robust-mixture-models.md).

## Choosing a distribution

See [Assessment of RE
Distributions](https://blmoran.github.io/bayesma/articles/re-distribution-assessment.md)
for a model comparison workflow. As a heuristic:

| Situation                                                 | Distribution  |
|-----------------------------------------------------------|---------------|
| No strong reason to depart from Gaussian                  | Normal        |
| One or two studies with extreme effects                   | Student-$`t`$ |
| Effects are concentrated near zero with a long right tail | Skew-normal   |
| Forest plot shows two clusters of effects                 | Two-cluster   |

## Effect on prediction

The choice of RE distribution affects not only the pooled estimate but
also the predictive distribution for a new study. Heavier-tailed
distributions produce wider prediction intervals. This is the primary
reason to prefer heavier tails when outliers are present: the Gaussian
understates how variable a new study’s result might be.

## Fitting

``` r

library(bayesma)

fit_normal <- bayesma(
  binary_outcome,
  measure = "OR",
  study_var = Author,
  year_var = Year,
  event_ctrl = Event_Control,
  n_ctrl = N_Control,
  event_int = Event_Intervention,
  n_int = N_Intervention
)

fit_t <- refit_bayesma(fit_normal, re_dist = "student_t", nu_prior = "gamma(2, 0.1)")
fit_skew <- refit_bayesma(fit_normal, re_dist = "skew_normal", alpha_prior = "normal(0, 2)")
fit_cluster <- refit_bayesma(fit_normal, re_dist = "two_cluster")

fit_t
```

The printed fit and
[`bayesma_table()`](https://blmoran.github.io/bayesma/reference/bayesma_table.md)
add a section for the shape parameters.
[`check_re_dist()`](https://blmoran.github.io/bayesma/reference/check_re_dist.md)
fits all four distributions and compares them in one step; see
[Assessment of RE
Distributions](https://blmoran.github.io/bayesma/articles/re-distribution-assessment.md).

## Stan code

Only the distribution of the standardised effects `z` changes. For the
Student-$`t`$ (`stan_code(fit_t)`):

``` stan
parameters {
  real mu;
  real<lower=0> tau;
  vector[S] z;
  real<lower=2> nu;
}

transformed parameters {
  vector[S] theta = mu + tau * z;
}

model {
  mu ~ normal(0, 1);
  tau ~ normal(0, 0.5);
  nu ~ gamma(2, 0.1);
  z ~ student_t(nu, 0, sqrt((nu - 2) / nu));
  y ~ normal(theta, se);
}
```

For the skew-normal, `z ~ skew_normal(xi_z, omega_z, alpha)`, with
`xi_z` and `omega_z` computed from `alpha` in transformed parameters so
that `z` has mean 0 and SD 1. For the two-cluster mixture,
`z ~ mix_std(w, lambda)`, a user-defined density that marginalises the
cluster membership with `log_mix()`. In each case `theta_new` for the
prediction is drawn from the same distribution.

## Parameterisation

All three keep the non-centred form $`\theta_i = \mu + \tau z_i`$ of the
Gaussian model, so the funnel near $`\tau = 0`$ is handled the same way.
Because the shape parameters only act on the standardised $`z_i`$, they
are separated from the location and scale, which helps sampling and
keeps $`\mu`$ and $`\tau`$ interpretable.

`nu` is bounded below at 2 so the variance is finite. `w` is bounded to
$`[0.02, 0.98]`$ and `lambda` to $`[0, 0.98]`$, so the clusters cannot
degenerate.

## Identifiability

**Student-t**: The degrees-of-freedom parameter $`\nu`$ is poorly
identified when $`k < 15`$. With few studies, the data are consistent
with a wide range of $`\nu`$ values, and the posterior for $`\nu`$ is
largely prior-driven. To fix the tails, use a tight prior instead,
e.g. `nu_prior = "gamma(50, 10)"` concentrates $`\nu`$ near 5.

**Skew-normal**: The shape parameter $`\alpha`$ is identified only when
$`k`$ is sufficient to observe the distributional tail. Simulation
studies suggest $`k \geq 20`$ for reliable estimation.

**Two-cluster**: Bimodality needs $`k \geq 20`$ or so to detect. With
smaller $`k`$, $`w`$ and $`\lambda`$ are poorly identified and results
are strongly prior-dependent.

## Known sampling difficulties

**Student-t**: When the data are near-Gaussian, the posterior for
$`\nu`$ has a long right tail and mixes slowly. More iterations help;
divergences near $`\tau = 0`$ are handled by the non-centred
parameterisation as in the Gaussian model.

**Skew-normal**: The posterior for $`\alpha`$ can be broad or multimodal
when $`k`$ is small, because a wide symmetric distribution and a
narrower skewed one can fit equally well. Use several chains and check
trace plots.

**Two-cluster**: Mixtures are among the hardest posteriors to sample. If
[`diagnostics()`](https://blmoran.github.io/bayesma/reference/diagnostics.md)
reports divergences, increase `adapt_delta` (e.g. `adapt_delta = 0.99`)
and `iter_warmup`, and inspect each chain’s traces for `w` and `lambda`.
