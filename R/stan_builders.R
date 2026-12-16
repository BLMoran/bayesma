# ---- Stan data ---------------------------------------------------------------
# two-stage: one row per study (y, se), driven by `measure`
# one-stage: one row per arm (study, treat + outcome), driven by `likelihood`

build_stan_data <- function(data,
                            measure,
                            likelihood,
                            stage = c("two_stage", "one_stage"),
                            study_var,
                            event_ctrl = NULL,
                            event_int = NULL,
                            mean_ctrl = NULL,
                            mean_int = NULL,
                            sd_ctrl = NULL,
                            sd_int = NULL,
                            n_ctrl = NULL,
                            n_int = NULL,
                            time_ctrl = NULL,
                            time_int = NULL,
                            median_ctrl = NULL,
                            median_int = NULL,
                            q1_ctrl = NULL,
                            q1_int = NULL,
                            q3_ctrl = NULL,
                            q3_int = NULL,
                            min_ctrl = NULL,
                            min_int = NULL,
                            max_ctrl = NULL,
                            max_int = NULL) {

  stage <- rlang::arg_match(stage)

  if (stage == "two_stage") {
    es <- compute_es(
      data,
      measure,
      {{ study_var }},
      event_ctrl = {{ event_ctrl }},
      event_int = {{ event_int }},
      mean_ctrl = {{ mean_ctrl }},
      mean_int = {{ mean_int }},
      sd_ctrl = {{ sd_ctrl }},
      sd_int = {{ sd_int }},
      n_ctrl = {{ n_ctrl }},
      n_int = {{ n_int }},
      time_ctrl = {{ time_ctrl }},
      time_int = {{ time_int }},
      median_ctrl = {{ median_ctrl }},
      median_int = {{ median_int }},
      q1_ctrl = {{ q1_ctrl }},
      q1_int = {{ q1_int }},
      q3_ctrl = {{ q3_ctrl }},
      q3_int = {{ q3_int }},
      min_ctrl = {{ min_ctrl }},
      min_int = {{ min_int }},
      max_ctrl = {{ max_ctrl }},
      max_int = {{ max_int }})

    return(list(
      S = nrow(es),
      y = dplyr::pull(es, yi),
      se = dplyr::pull(es, sei)))
  }

  data <- dplyr::mutate(data, .study = dplyr::row_number())

  arm <- switch(
    likelihood,
    gaussian = dplyr::bind_rows(
      dplyr::transmute(data, study = .study, treat = 0L,
                       y = {{ mean_ctrl }}, se = {{ sd_ctrl }} / sqrt({{ n_ctrl }})),
      dplyr::transmute(data, study = .study, treat = 1L,
                       y = {{ mean_int }}, se = {{ sd_int }} / sqrt({{ n_int }}))),
    binomial = dplyr::bind_rows(
      dplyr::transmute(data, study = .study, treat = 0L,
                       events = as.integer({{ event_ctrl }}), n = as.integer({{ n_ctrl }})),
      dplyr::transmute(data, study = .study, treat = 1L,
                       events = as.integer({{ event_int }}), n = as.integer({{ n_int }}))),
    poisson = dplyr::bind_rows(
      dplyr::transmute(data, study = .study, treat = 0L,
                       events = as.integer({{ event_ctrl }}), exposure = as.numeric({{ time_ctrl }})),
      dplyr::transmute(data, study = .study, treat = 1L,
                       events = as.integer({{ event_int }}), exposure = as.numeric({{ time_int }}))))

  # Per-study scale of the baseline (control arm), used only to rescale the
  # sampler's coordinates for gamma (offset/multiplier); the prior is unchanged
  ctrl <- arm |>
    dplyr::filter(treat == 0L) |>
    dplyr::arrange(study)

  gamma_scaling <- switch(
    likelihood,
    gaussian = dplyr::transmute(ctrl,
                                gamma_offset = y,
                                gamma_multiplier = se),
    binomial = dplyr::transmute(ctrl,
                                gamma_offset = stats::qlogis((events + 0.5) / (n + 1)),
                                gamma_multiplier = sqrt(1 / (events + 0.5) + 1 / (n - events + 0.5))),
    poisson = dplyr::transmute(ctrl,
                               gamma_offset = log((events + 0.5) / exposure),
                               gamma_multiplier = 1 / sqrt(events + 0.5)))

  c(list(N = nrow(arm), S = nrow(data)),
    as.list(arm),
    purrr::map(as.list(gamma_scaling), as.array))
}

# ---- Model-type helpers ------------------------------------------------------
# All model types except common_effect have study effects theta, tau and a
# predictive theta_new. Only some of them have a standardised z (and so a
# choice of re_dist and the z-based posterior predictive discrepancies).

bias_model_types <- c("pet_peese", "bc_verde", "bc_jung", "copas", "selection", "mixture", "outlier")

is_selmix <- function(model_type) model_type %in% c("selection", "mixture", "outlier")

has_re <- function(model_type) model_type != "common_effect"

has_z <- function(model_type) model_type %in% c("random_effect", "pet_peese", "copas")

is_bc <- function(model_type) model_type %in% c("bc_verde", "bc_jung")

# ---- Stan blocks -------------------------------------------------------------
# `likelihood` is only used when stage = "one_stage".
# `model_type` here is "random_effect", "common_effect" or "copas"
# (pet_peese is a random-effects meta-regression on se / se^2; the
# bias-corrected models have their own builder, build_bc_code()).

indent_lines <- function(lines) {
  lines |>
    purrr::map_chr(\(l) paste0("  ", l)) |>
    paste(collapse = "\n")
}

stan_data_block <- function(likelihood,
                            stage = c("two_stage", "one_stage"),
                            has_mods = FALSE,
                            model_type = "random_effect") {

  stage <- rlang::arg_match(stage)

  lines <- if (stage == "two_stage") {
    c("int<lower=1> S;",
      "vector[S] y;",
      "vector<lower=0>[S] se;")
  } else {
    c("int<lower=1> N;",
      "int<lower=1> S;",
      "array[N] int<lower=1, upper=S> study;",
      "vector[N] treat;",
      "vector[S] gamma_offset;",
      "vector<lower=0>[S] gamma_multiplier;",
      switch(
        likelihood,
        gaussian = c(
          "vector[N] y;",
          "vector<lower=0>[N] se;"),
        binomial = c(
          "array[N] int<lower=0> events;",
          "array[N] int<lower=1> n;"),
        poisson = c(
          "array[N] int<lower=0> events;",
          "vector<lower=0>[N] exposure;")))
  }

  if (has_mods) lines <- c(lines, "int<lower=1> K;", "matrix[S, K] X;")

  if (model_type == "copas") {
    lines <- c(lines,
               "real gamma0_lo;",
               "real<lower=gamma0_lo> gamma0_hi;",
               "real<lower=0> gamma1_hi;")
  }

  indent_lines(lines)
}

stan_transformed_data_block <- function(likelihood, stage = c("two_stage", "one_stage")) {

  stage <- rlang::arg_match(stage)

  lines <- if (stage == "one_stage" && identical(likelihood, "poisson")) {
    "vector[N] log_exposure = log(exposure);"
  } else {
    character()
  }

  indent_lines(lines)
}

# ---- Random-effects distribution ---------------------------------------------
# z is standardised (mean 0, sd 1) for every re_dist, so mu = mean, tau = SD.
#
# two_cluster: two-component normal location mixture with common variance,
#   z ~ w N(m1, s^2) + (1 - w) N(m2, s^2),
#   m1 = -(1 - w) d, m2 = w d (so E[z] = 0), s^2 = 1 - lambda (so Var[z] = 1),
#   where lambda = w (1 - w) d^2 is the share of the RE variance due to the
#   separation of the two clusters (lambda = 0: normal). The lower component
#   always has weight w, which identifies the labels.

re_dist_props <- function(re_dist = c("normal", "student_t", "skew_normal", "two_cluster")) {

  re_dist <- rlang::arg_match(re_dist)

  switch(
    re_dist,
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

stan_functions_block <- function(model_type = "random_effect", re_dist = "normal") {

  if (!has_re(model_type)) return(indent_lines(character()))

  c("real sample_skew(vector x) {",
    "  vector[rows(x)] d = x - mean(x);",
    "  return mean(d .* d .* d) / pow(mean(square(d)), 1.5);",
    "}",
    "real sample_kurt(vector x) {",
    "  vector[rows(x)] d = x - mean(x);",
    "  return mean(square(square(d))) / square(mean(square(d)));",
    "}",
    if (re_dist == "two_cluster") c(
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
    if (model_type == "copas") c(
      # Copas selection: density of y given z > 0, with (y, z) bivariate normal,
      # Cor(y, z) = rho and E[z] = mz = gamma0 + gamma1 / se
      "real copas_lpdf(real y, real theta, real se, real mz, real rho) {",
      "  real v = (mz + rho * (y - theta) / se) / sqrt(1 - square(rho));",
      "  return normal_lpdf(y | theta, se) + std_normal_lcdf(v) - std_normal_lcdf(mz);",
      "}",
      "real copas_rng(real theta, real se, real mz, real rho) {",
      "  real u = fmin(uniform_rng(Phi(-mz), 1), 1 - 1e-12);",
      "  real e = inv_Phi(u);",
      "  return theta + rho * se * e + se * sqrt(1 - square(rho)) * normal_rng(0, 1);",
      "}")) |>
    indent_lines()
}

stan_parameters_block <- function(stage = c("two_stage", "one_stage"),
                                  model_type = c("random_effect", "common_effect", "copas"),
                                  re_dist = "normal",
                                  small_sample = "none",
                                  has_mods = FALSE) {

  stage <- rlang::arg_match(stage)
  model_type <- rlang::arg_match(model_type)

  c("real mu;",
    if (has_mods) "vector[K] beta;",
    if (small_sample == "hksj") "real<lower=0> phi;",
    if (has_re(model_type)) c(
      "real<lower=0> tau;",
      "vector[S] z;",
      switch(
        re_dist,
        normal = NULL,
        student_t = "real<lower=2> nu;",
        skew_normal = "real alpha;",
        two_cluster = c("real<lower=0.02, upper=0.98> w;", "real<lower=0, upper=0.98> lambda;"))),
    if (model_type == "copas") c(
      "real<lower=gamma0_lo, upper=gamma0_hi> gamma0;",
      "real<lower=0, upper=gamma1_hi> gamma1;",
      "real<lower=-1, upper=1> rho;"),
    if (stage == "one_stage") "vector<offset=gamma_offset, multiplier=gamma_multiplier>[S] gamma;") |>
    indent_lines()
}

stan_transformed_parameters_block <- function(stage = c("two_stage", "one_stage"),
                                              model_type = c("random_effect", "common_effect", "copas"),
                                              re_dist = "normal",
                                              has_mods = FALSE) {

  stage <- rlang::arg_match(stage)
  model_type <- rlang::arg_match(model_type)
  re <- has_re(model_type)

  c(if (re && re_dist == "skew_normal") c(
    "real delta_z = alpha / sqrt(1 + square(alpha));",
    "real omega_z = inv_sqrt(1 - 2 * square(delta_z) / pi());",
    "real xi_z = -omega_z * delta_z * sqrt(2 / pi());"),
    if (re) {
      if (has_mods) "vector[S] theta = mu + X * beta + tau * z;" else "vector[S] theta = mu + tau * z;"
    } else {
      if (has_mods) "vector[S] theta = mu + X * beta;" else "vector[S] theta = rep_vector(mu, S);"
    },
    if (model_type == "copas") "vector[S] mz = gamma0 + gamma1 * inv(se);",
    if (stage == "one_stage") "vector[N] eta = gamma[study] + theta[study] .* treat;") |>
    indent_lines()
}

stan_model_block <- function(likelihood,
                             stage = c("two_stage", "one_stage"),
                             model_type = c("random_effect", "common_effect", "copas"),
                             mu_prior = "normal(0, 10)",
                             tau_prior = "normal(0, 1)",
                             gamma_prior = "normal(0, 2)",
                             re_dist = "normal",
                             nu_prior = "gamma(2, 0.1)",
                             alpha_prior = "normal(0, 2)",
                             small_sample = "none",
                             phi_prior = "student_t(3, 0, 1)",
                             has_mods = FALSE,
                             beta_prior = "normal(0, 1)",
                             w_prior = "beta(2, 2)",
                             lambda_prior = "beta(1, 2)",
                             bias = list()) {

  stage <- rlang::arg_match(stage)
  model_type <- rlang::arg_match(model_type)

  # Copas: uniform priors on gamma0, gamma1, rho are implied by their bounds;
  # any prior given in `bias` is added on top
  copas_priors <- if (model_type == "copas") {
    c(if (!is.null(bias$gamma0_prior)) glue::glue("gamma0 ~ {bias$gamma0_prior};"),
      if (!is.null(bias$gamma1_prior)) glue::glue("gamma1 ~ {bias$gamma1_prior};"),
      if (!is.null(bias$rho_prior)) glue::glue("rho ~ {bias$rho_prior};"))
  }

  priors <- c(
    glue::glue("mu ~ {mu_prior};"),
    if (has_mods) glue::glue("beta ~ {beta_prior};"),
    if (small_sample == "hksj") glue::glue("phi ~ {phi_prior};"),
    if (has_re(model_type)) c(
      glue::glue("tau ~ {tau_prior};"),
      switch(
        re_dist,
        normal = NULL,
        student_t = glue::glue("nu ~ {nu_prior};"),
        skew_normal = glue::glue("alpha ~ {alpha_prior};"),
        two_cluster = c(glue::glue("w ~ {w_prior};"), glue::glue("lambda ~ {lambda_prior};"))),
      glue::glue("z ~ {re_dist_props(re_dist)$lpdf};")),
    copas_priors,
    if (stage == "one_stage") glue::glue("gamma ~ {gamma_prior};"))

  lik <- if (model_type == "copas") {
    c("for (i in 1:S) {",
      "  target += copas_lpdf(y[i] | theta[i], se[i], mz[i], rho);",
      "}")
  } else if (stage == "two_stage") {
    if (small_sample == "hksj") "y ~ student_t(S - 1, theta, phi * se);" else "y ~ normal(theta, se);"
  } else {
    switch(
      likelihood,
      gaussian = "y ~ normal(eta, se);",
      binomial = "events ~ binomial_logit(n, eta);",
      poisson = "events ~ poisson_log(log_exposure + eta);")
  }

  indent_lines(c(priors, lik))
}

stan_generated_quantities_block <- function(likelihood,
                                            stage = c("two_stage", "one_stage"),
                                            model_type = c("random_effect", "common_effect", "copas"),
                                            re_dist = "normal",
                                            small_sample = "none") {

  stage <- rlang::arg_match(stage)
  model_type <- rlang::arg_match(model_type)
  re <- has_re(model_type)
  rng <- re_dist_props(re_dist)$rng

  n_obs <- if (stage == "two_stage") "S" else "N"

  ll <- if (model_type == "copas") {
    "log_lik[i] = copas_lpdf(y[i] | theta[i], se[i], mz[i], rho);"
  } else if (stage == "two_stage") {
    if (small_sample == "hksj") {
      "log_lik[i] = student_t_lpdf(y[i] | S - 1, theta[i], phi * se[i]);"
    } else {
      "log_lik[i] = normal_lpdf(y[i] | theta[i], se[i]);"
    }
  } else {
    switch(
      likelihood,
      gaussian = "log_lik[i] = normal_lpdf(y[i] | eta[i], se[i]);",
      binomial = "log_lik[i] = binomial_logit_lpmf(events[i] | n[i], eta[i]);",
      poisson = "log_lik[i] = poisson_log_lpmf(events[i] | log_exposure[i] + eta[i]);")
  }

  # Replicated data for posterior predictive checks (Copas: replicated
  # *published* studies, i.e. drawn conditional on selection)
  yrep <- if (model_type == "copas") {
    c("vector[S] y_rep;",
      "for (i in 1:S) {",
      "  y_rep[i] = copas_rng(theta[i], se[i], mz[i], rho);",
      "}")
  } else if (stage == "two_stage") {
    if (small_sample == "hksj") {
      "vector[S] y_rep = to_vector(student_t_rng(S - 1, theta, phi * se));"
    } else {
      "vector[S] y_rep = to_vector(normal_rng(theta, se));"
    }
  } else {
    switch(
      likelihood,
      gaussian = "vector[N] y_rep = to_vector(normal_rng(eta, se));",
      binomial = "array[N] int y_rep = binomial_rng(n, inv_logit(eta));",
      poisson = "array[N] int y_rep = poisson_log_rng(log_exposure + eta);")
  }

  # Realised discrepancies: posterior z vs z_rep drawn from the assumed re_dist
  c(yrep,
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
    paste0("  ", ll),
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
      "maxz_rep = max(abs(z_rep));")) |>
    indent_lines()
}

build_stan_code <- function(likelihood,
                            stage = c("two_stage", "one_stage"),
                            model_type = c("random_effect", "common_effect", "copas"),
                            mu_prior = "normal(0, 10)",
                            tau_prior = "normal(0, 1)",
                            gamma_prior = "normal(0, 2)",
                            re_dist = c("normal", "student_t", "skew_normal", "two_cluster"),
                            nu_prior = "gamma(2, 0.1)",
                            alpha_prior = "normal(0, 2)",
                            small_sample = c("none", "hksj", "t_approx"),
                            phi_prior = "student_t(3, 0, 1)",
                            has_mods = FALSE,
                            beta_prior = "normal(0, 1)",
                            w_prior = "beta(2, 2)",
                            lambda_prior = "beta(1, 2)",
                            bias = list()) {

  stage <- rlang::arg_match(stage)
  model_type <- rlang::arg_match(model_type)
  re_dist <- rlang::arg_match(re_dist)
  small_sample <- rlang::arg_match(small_sample)

  list(
    functions = stan_functions_block(model_type, re_dist),
    data = stan_data_block(likelihood, stage, has_mods, model_type),
    transformed_data = stan_transformed_data_block(likelihood, stage),
    parameters = stan_parameters_block(stage, model_type, re_dist, small_sample, has_mods),
    transformed_parameters = stan_transformed_parameters_block(stage, model_type, re_dist, has_mods),
    model = stan_model_block(likelihood, stage, model_type, mu_prior, tau_prior, gamma_prior,
                             re_dist, nu_prior, alpha_prior, small_sample, phi_prior,
                             has_mods, beta_prior, w_prior, lambda_prior, bias),
    generated_quantities = stan_generated_quantities_block(likelihood, stage, model_type, re_dist,
                                                           small_sample)) |>
    purrr::keep(\(b) nzchar(trimws(b))) |>
    purrr::imap_chr(\(body, nm) paste0(gsub("_", " ", nm), " {\n", body, "\n}")) |>
    paste(collapse = "\n\n")
}


fit_stan <- function(stan_code,
                     stan_data,
                     ...) {

  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(stan_code), quiet = TRUE)

  sampler_args <- utils::modifyList(
    list(
      refresh = 0,
      show_messages = FALSE,
      show_exceptions = FALSE,
      # cmdstanr's CSV names use R's RNG, so fits of one model after set.seed() can
      # share file names, and cleaning up the older fit deletes the newer fit's draws
      output_basename = basename(tempfile("bayesma-"))),
    rlang::list2(...),
    keep.null = TRUE)

  rlang::exec(mod$sample, data = stan_data, !!!sampler_args)
}
