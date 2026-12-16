# Print the Stan code of a fitted model

Print the Stan code of a fitted model

## Usage

``` r
stan_code(fit)
```

## Arguments

- fit:

  A fit from
  [`bayesma()`](https://blmoran.github.io/bayesma/reference/bayesma.md),
  [`bayesma_mv()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md)
  or
  [`bayesma_long()`](https://blmoran.github.io/bayesma/reference/bayesma_mv.md).

## Value

The Stan program as a single string, invisibly. Called for the side
effect of printing it.

## Examples

``` r
# \donttest{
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
#> Warning: 1 of 4000 (0.0%) transitions ended with a divergence.
#> See https://mc-stan.org/misc/warnings for details.
stan_code(fit)
#> functions {
#>   real sample_skew(vector x) {
#>     vector[rows(x)] d = x - mean(x);
#>     return mean(d .* d .* d) / pow(mean(square(d)), 1.5);
#>   }
#>   real sample_kurt(vector x) {
#>     vector[rows(x)] d = x - mean(x);
#>     return mean(square(square(d))) / square(mean(square(d)));
#>   }
#> }
#> 
#> data {
#>   int<lower=1> S;
#>   vector[S] y;
#>   vector<lower=0>[S] se;
#> }
#> 
#> parameters {
#>   real mu;
#>   real<lower=0> tau;
#>   vector[S] z;
#> }
#> 
#> transformed parameters {
#>   vector[S] theta = mu + tau * z;
#> }
#> 
#> model {
#>   mu ~ normal(0, 1);
#>   tau ~ normal(0, 0.5);
#>   z ~ std_normal();
#>   y ~ normal(theta, se);
#> }
#> 
#> generated quantities {
#>   vector[S] y_rep = to_vector(normal_rng(theta, se));
#>   real theta_new = mu + tau * normal_rng(0, 1);
#>   vector[S] z_rep;
#>   real skew_obs;
#>   real skew_rep;
#>   real kurt_obs;
#>   real kurt_rep;
#>   real maxz_obs;
#>   real maxz_rep;
#>   vector[S] log_lik;
#>   for (i in 1:S) {
#>     log_lik[i] = normal_lpdf(y[i] | theta[i], se[i]);
#>   }
#>   for (s in 1:S) {
#>     z_rep[s] = normal_rng(0, 1);
#>   }
#>   skew_obs = sample_skew(z);
#>   skew_rep = sample_skew(z_rep);
#>   kurt_obs = sample_kurt(z);
#>   kurt_rep = sample_kurt(z_rep);
#>   maxz_obs = max(abs(z));
#>   maxz_rep = max(abs(z_rep));
#> }
# }
```
