build_stan_code <- function(spec) UseMethod("build_stan_code")

#' @export
build_stan_code.mod_standard <- function(spec) stan_program(spec)

#' @export
build_stan_code.mod_pet_peese <- function(spec) {
  list(
    PET = stan_program(pet_peese_spec(spec, spec$bias$pet_prior)),
    PEESE = stan_program(pet_peese_spec(spec, spec$bias$peese_prior)))
}

#' @export
build_stan_code.mod_bc <- function(spec) {
  build_bc_code(spec$bias, spec$priors$mu, spec$priors$tau, has_bias_mods = !is.null(spec$bias$mods))
}

#' @export
build_stan_code.mod_selmix <- function(spec) {
  build_selmix_code(spec$bias, spec$priors$mu, spec$priors$tau)
}

pet_peese_spec <- function(spec, slope_prior) {
  spec$model_type <- "random_effect"
  spec$small_sample <- "none"
  spec$has_mods <- TRUE
  spec$priors$beta <- slope_prior
  spec
}

stan_program <- function(spec) UseMethod("stan_program")

#' @export
stan_program.mod_spec <- function(spec) {
  assemble_stan(list(
    functions = stan_functions_block(spec),
    data = stan_data_block(spec),
    `transformed data` = stan_transformed_data_block(spec),
    parameters = stan_parameters_block(spec),
    `transformed parameters` = stan_transformed_parameters_block(spec),
    model = stan_model_block(spec),
    `generated quantities` = stan_generated_quantities_block(spec)))
}

#' @export
stan_program.mod_multiarm <- function(spec) multiarm_stan_code(spec)

assemble_stan <- function(blocks) {
  blocks |>
    purrr::discard(\(lines) length(lines) == 0) |>
    purrr::imap_chr(\(lines, name) paste0(name, " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}

indent_lines <- function(lines) {
  lines |>
    purrr::map_chr(\(l) paste0("  ", l)) |>
    paste(collapse = "\n")
}

stan_functions_block <- function(spec) {
  if (!has_re(spec$model_type)) return(NULL)

  c("real sample_skew(vector x) {",
    "  vector[rows(x)] d = x - mean(x);",
    "  return mean(d .* d .* d) / pow(mean(square(d)), 1.5);",
    "}",
    "real sample_kurt(vector x) {",
    "  vector[rows(x)] d = x - mean(x);",
    "  return mean(square(square(d))) / square(mean(square(d)));",
    "}",
    if (spec$re_dist == "two_cluster") c(
      "real mix_std_lpdf(vector x, real w, real lambda) {",
      "  real d = sqrt(lambda / (w * (1 - w)));",
      "  real s = sqrt(1 - lambda);",
      "  real lp = 0;",
      "  for (i in 1:rows(x)) {",
      "    lp += log_mix(w, normal_lpdf(x[i] | -(1 - w) * d, s), normal_lpdf(x[i] | w * d, s));",
      "  }",
      "  return lp;",
      "}",
      "real mix_std_rng(real w, real lambda) {",
      "  real d = sqrt(lambda / (w * (1 - w)));",
      "  real s = sqrt(1 - lambda);",
      "  return bernoulli_rng(w) ? normal_rng(-(1 - w) * d, s) : normal_rng(w * d, s);",
      "}"),
    if (spec$model_type == "copas") c(
      "real copas_lpdf(real y, real theta, real se, real mz, real rho) {",
      "  real v = (mz + rho * (y - theta) / se) / sqrt(1 - square(rho));",
      "  return normal_lpdf(y | theta, se) + std_normal_lcdf(v) - std_normal_lcdf(mz);",
      "}",
      "real copas_rng(real theta, real se, real mz, real rho) {",
      "  real u = fmin(uniform_rng(Phi(-mz), 1), 1 - 1e-12);",
      "  real e = inv_Phi(u);",
      "  return theta + rho * se * e + se * sqrt(1 - square(rho)) * normal_rng(0, 1);",
      "}"))
}

stan_data_block <- function(spec) {
  c(
    if (spec$stage == "two_stage") {
      c("int<lower=1> S;", "vector[S] y;", "vector<lower=0>[S] se;")
    } else {
      c("int<lower=1> N;",
        "int<lower=1> S;",
        "array[N] int<lower=1, upper=S> study;",
        "vector[N] treat;",
        "vector[S] gamma_offset;",
        "vector<lower=0>[S] gamma_multiplier;",
        arm_data_lines(spec$likelihood))
    },
    if (spec$has_mods) c("int<lower=1> K;", "matrix[S, K] X;"),
    if (spec$model_type == "copas") c(
      "real gamma0_lo;",
      "real<lower=gamma0_lo> gamma0_hi;",
      "real<lower=0> gamma1_hi;"))
}

arm_data_lines <- function(likelihood) {
  switch(likelihood,
    gaussian = c("vector[N] y;", "vector<lower=0>[N] se;"),
    binomial = c("array[N] int<lower=0> events;", "array[N] int<lower=1> n;"),
    poisson = c("array[N] int<lower=0> events;", "vector<lower=0>[N] exposure;"))
}

stan_transformed_data_block <- function(spec) {
  if (spec$stage == "one_stage" && identical(spec$likelihood, "poisson")) "vector[N] log_exposure = log(exposure);"
}

stan_parameters_block <- function(spec) {
  c("real mu;",
    if (spec$has_mods) "vector[K] beta;",
    if (spec$small_sample == "hksj") "real<lower=0> phi;",
    if (has_re(spec$model_type)) c(
      "real<lower=0> tau;",
      "vector[S] z;",
      switch(spec$re_dist,
        normal = NULL,
        student_t = "real<lower=2> nu;",
        skew_normal = "real alpha;",
        two_cluster = c("real<lower=0.02, upper=0.98> w;", "real<lower=0, upper=0.98> lambda;"))),
    if (spec$model_type == "copas") c(
      "real<lower=gamma0_lo, upper=gamma0_hi> gamma0;",
      "real<lower=0, upper=gamma1_hi> gamma1;",
      "real<lower=-1, upper=1> rho;"),
    if (spec$stage == "one_stage") "vector<offset=gamma_offset, multiplier=gamma_multiplier>[S] gamma;")
}

stan_transformed_parameters_block <- function(spec) {
  re <- has_re(spec$model_type)
  fixed <- if (spec$has_mods) "mu + X * beta" else "mu"
  theta <- if (re) {
    glue::glue("vector[S] theta = {fixed} + tau * z;")
  } else if (spec$has_mods) {
    glue::glue("vector[S] theta = {fixed};")
  } else {
    "vector[S] theta = rep_vector(mu, S);"
  }

  c(if (re && spec$re_dist == "skew_normal") c(
      "real delta_z = alpha / sqrt(1 + square(alpha));",
      "real omega_z = inv_sqrt(1 - 2 * square(delta_z) / pi());",
      "real xi_z = -omega_z * delta_z * sqrt(2 / pi());"),
    theta,
    if (spec$model_type == "copas") "vector[S] mz = gamma0 + gamma1 * inv(se);",
    if (spec$stage == "one_stage") "vector[N] eta = gamma[study] + theta[study] .* treat;")
}

stan_model_block <- function(spec) {
  p <- spec$priors
  bias <- spec$bias %||% list()
  copas <- spec$model_type == "copas"

  c(glue::glue("mu ~ {p$mu};"),
    if (spec$has_mods) glue::glue("beta ~ {p$beta};"),
    if (spec$small_sample == "hksj") glue::glue("phi ~ {p$phi};"),
    if (has_re(spec$model_type)) c(
      glue::glue("tau ~ {p$tau};"),
      switch(spec$re_dist,
        normal = NULL,
        student_t = glue::glue("nu ~ {p$nu};"),
        skew_normal = glue::glue("alpha ~ {p$alpha};"),
        two_cluster = c(glue::glue("w ~ {p$w};"), glue::glue("lambda ~ {p$lambda};"))),
      glue::glue("z ~ {re_dist_props(spec$re_dist)$lpdf};")),
    if (copas && !is.null(bias$gamma0_prior)) glue::glue("gamma0 ~ {bias$gamma0_prior};"),
    if (copas && !is.null(bias$gamma1_prior)) glue::glue("gamma1 ~ {bias$gamma1_prior};"),
    if (copas && !is.null(bias$rho_prior)) glue::glue("rho ~ {bias$rho_prior};"),
    if (spec$stage == "one_stage") glue::glue("gamma ~ {p$gamma};"),
    model_likelihood(spec))
}

model_likelihood <- function(spec) {
  if (spec$model_type == "copas") {
    return(c(
      "for (i in 1:S) {",
      "  target += copas_lpdf(y[i] | theta[i], se[i], mz[i], rho);",
      "}"))
  }
  if (spec$stage == "one_stage") return(one_stage_likelihood(spec$likelihood))
  if (spec$small_sample == "hksj") "y ~ student_t(S - 1, theta, phi * se);" else "y ~ normal(theta, se);"
}

one_stage_likelihood <- function(likelihood) {
  switch(likelihood,
    gaussian = "y ~ normal(eta, se);",
    binomial = "events ~ binomial_logit(n, eta);",
    poisson = "events ~ poisson_log(log_exposure + eta);")
}

one_stage_yrep <- function(likelihood) {
  switch(likelihood,
    gaussian = "vector[N] y_rep = to_vector(normal_rng(eta, se));",
    binomial = "array[N] int y_rep = binomial_rng(n, inv_logit(eta));",
    poisson = "array[N] int y_rep = poisson_log_rng(log_exposure + eta);")
}

stan_generated_quantities_block <- function(spec) {
  re <- has_re(spec$model_type)
  rng <- re_dist_props(spec$re_dist)$rng
  n_obs <- if (spec$stage == "two_stage") "S" else "N"

  c(gq_yrep(spec),
    if (re) c(
      glue::glue("real theta_new = mu + tau * {rng};"),
      "vector[S] z_rep;",
      "real skew_obs;",
      "real skew_rep;",
      "real kurt_obs;",
      "real kurt_rep;",
      "real maxz_obs;",
      "real maxz_rep;"),
    glue::glue("vector[{n_obs}] log_lik;"),
    glue::glue("for (i in 1:{n_obs}) {{"),
    paste0("  ", gq_log_lik(spec)),
    "}",
    if (re) c(
      "for (s in 1:S) {",
      glue::glue("  z_rep[s] = {rng};"),
      "}",
      "skew_obs = sample_skew(z);",
      "skew_rep = sample_skew(z_rep);",
      "kurt_obs = sample_kurt(z);",
      "kurt_rep = sample_kurt(z_rep);",
      "maxz_obs = max(abs(z));",
      "maxz_rep = max(abs(z_rep));"))
}

gq_log_lik <- function(spec) {
  if (spec$model_type == "copas") return("log_lik[i] = copas_lpdf(y[i] | theta[i], se[i], mz[i], rho);")
  if (spec$stage == "one_stage") {
    return(switch(spec$likelihood,
      gaussian = "log_lik[i] = normal_lpdf(y[i] | eta[i], se[i]);",
      binomial = "log_lik[i] = binomial_logit_lpmf(events[i] | n[i], eta[i]);",
      poisson = "log_lik[i] = poisson_log_lpmf(events[i] | log_exposure[i] + eta[i]);"))
  }
  if (spec$small_sample == "hksj") {
    "log_lik[i] = student_t_lpdf(y[i] | S - 1, theta[i], phi * se[i]);"
  } else {
    "log_lik[i] = normal_lpdf(y[i] | theta[i], se[i]);"
  }
}

gq_yrep <- function(spec) {
  if (spec$model_type == "copas") {
    return(c(
      "vector[S] y_rep;",
      "for (i in 1:S) {",
      "  y_rep[i] = copas_rng(theta[i], se[i], mz[i], rho);",
      "}"))
  }
  if (spec$stage == "one_stage") return(one_stage_yrep(spec$likelihood))
  if (spec$small_sample == "hksj") {
    "vector[S] y_rep = to_vector(student_t_rng(S - 1, theta, phi * se));"
  } else {
    "vector[S] y_rep = to_vector(normal_rng(theta, se));"
  }
}

re_dist_props <- function(re_dist = c("normal", "student_t", "skew_normal", "two_cluster")) {
  re_dist <- rlang::arg_match(re_dist)

  switch(re_dist,
    normal = list(
      label = "Normal",
      shape = NULL,
      lpdf = "std_normal()",
      rng = "normal_rng(0, 1)"),
    student_t = list(
      label = "Student-t",
      shape = "nu",
      lpdf = "student_t(nu, 0, sqrt((nu - 2) / nu))",
      rng = "student_t_rng(nu, 0, sqrt((nu - 2) / nu))"),
    skew_normal = list(
      label = "Skew-normal",
      shape = "alpha",
      lpdf = "skew_normal(xi_z, omega_z, alpha)",
      rng = "skew_normal_rng(xi_z, omega_z, alpha)"),
    two_cluster = list(
      label = "Two-cluster normal mixture",
      shape = c("w", "lambda"),
      lpdf = "mix_std(w, lambda)",
      rng = "mix_std_rng(w, lambda)"))
}
