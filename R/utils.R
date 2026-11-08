# ---- Probabilities for display -------------------------------------------------
# Posterior probabilities from finite draws are never shown as exactly 0 or 1

format_prob <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x > 0.99 ~ ">0.99",
    x < 0.01 ~ "<0.01",
    .default = sprintf("%.2f", x))
}

# For sentences: "Pr(x) = 0.52", "Pr(x) > 0.99", "Pr(x) < 0.01"
format_prob_relation <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x > 0.99 ~ "> 0.99",
    x < 0.01 ~ "< 0.01",
    .default = sprintf("= %.2f", x))
}

# ---- Measure properties ------------------------------------------------------

get_measure_properties <- function(measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD")) {

  measure <- rlang::arg_match(measure)

  switch(
    measure,
    OR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Odds Ratio",
      x_label = "Odds Ratio (log scale)",
      likelihood = "binomial",
      required = c("event_ctrl", "n_ctrl", "event_int", "n_int")),
    RR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Risk Ratio",
      x_label = "Risk Ratio (log scale)",
      likelihood = NA_character_,
      required = c("event_ctrl", "n_ctrl", "event_int", "n_int")),
    IRR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Incidence Rate Ratio",
      x_label = "Incidence Rate Ratio (log scale)",
      likelihood = "poisson",
      required = c("event_ctrl", "time_ctrl", "event_int", "time_int")),
    MD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Mean Difference",
      x_label = "Mean Difference",
      likelihood = "gaussian",
      required = c("mean_ctrl", "sd_ctrl", "n_ctrl", "mean_int", "sd_int", "n_int")),
    SMD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Standardised Mean Difference",
      x_label = "Standardised Mean Difference",
      likelihood = NA_character_,
      required = c("mean_ctrl", "sd_ctrl", "n_ctrl", "mean_int", "sd_int", "n_int")),
    MedD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Difference in Medians",
      x_label = "Difference in Medians",
      likelihood = NA_character_,
      required = c("n_ctrl", "n_int")))
}

# ---- Study labels ------------------------------------------------------------
# Same Author + Year -> 1999a, 1999b; same Author -> Smith_a, Smith_b
# Adds `Author_original` and a unique `study_label`, e.g. "Smith (1999a)"

make_authors_unique <- function(data,
                                study_var = "Author",
                                year_var = NULL) {

  data <- dplyr::mutate(data, Author_original = as.character(.data[[study_var]]))

  if (!is.null(year_var)) {
    data <- data |>
      dplyr::mutate(!!year_var := as.character(.data[[year_var]])) |>
      dplyr::mutate(
        !!year_var := if (dplyr::n() > 1) {
          paste0(.data[[year_var]], letters[dplyr::row_number()])
        } else {
          .data[[year_var]]
        },
        .by = c("Author_original", dplyr::all_of(year_var)))
  }

  data |>
    dplyr::mutate(
      !!study_var := if (dplyr::n() > 1) {
        paste0(.data$Author_original, "_", letters[dplyr::row_number()])
      } else {
        .data$Author_original
      },
      .by = "Author_original") |>
    dplyr::mutate(
      study_label = if (is.null(year_var)) {
        .data[[study_var]]
      } else {
        paste0(.data$Author_original, " (", .data[[year_var]], ")")
      })
}

# ---- Effect sizes (two-stage only) -------------------------------------------

compute_es <- function(data,
                       measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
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

  measure <- rlang::arg_match(measure)

  if (measure == "MedD") {
    summaries <- dplyr::transmute(
      data,
      min.g1 = {{ min_int }}, q1.g1 = {{ q1_int }}, med.g1 = {{ median_int }},
      q3.g1 = {{ q3_int }}, max.g1 = {{ max_int }}, n.g1 = {{ n_int }},
      mean.g1 = {{ mean_int }}, sd.g1 = {{ sd_int }},
      min.g2 = {{ min_ctrl }}, q1.g2 = {{ q1_ctrl }}, med.g2 = {{ median_ctrl }},
      q3.g2 = {{ q3_ctrl }}, max.g2 = {{ max_ctrl }}, n.g2 = {{ n_ctrl }},
      mean.g2 = {{ mean_ctrl }}, sd.g2 = {{ sd_ctrl }})

    return(
      data |>
        dplyr::select({{ study_var }}) |>
        dplyr::bind_cols(median_difference_es(summaries, dplyr::pull(data, {{ study_var }}))))
  }

  switch(
    measure,
    OR = data |>
      dplyr::transmute(
        {{ study_var }},
        a = {{ event_int }},
        b = {{ n_int }} - {{ event_int }},
        c = {{ event_ctrl }},
        d = {{ n_ctrl }} - {{ event_ctrl }},
        cc = dplyr::if_else(a == 0 | b == 0 | c == 0 | d == 0, 0.5, 0),
        yi = log(((a + cc) * (d + cc)) / ((b + cc) * (c + cc))),
        sei = sqrt(1 / (a + cc) + 1 / (b + cc) + 1 / (c + cc) + 1 / (d + cc))),

    RR = data |>
      dplyr::transmute(
        {{ study_var }},
        a = {{ event_int }},
        c = {{ event_ctrl }},
        n_t = {{ n_int }},
        n_c = {{ n_ctrl }},
        cc = dplyr::if_else(a == 0 | c == 0 | a == n_t | c == n_c, 0.5, 0),
        yi = log(((a + cc) / (n_t + 2 * cc)) / ((c + cc) / (n_c + 2 * cc))),
        sei = sqrt(1 / (a + cc) - 1 / (n_t + 2 * cc) + 1 / (c + cc) - 1 / (n_c + 2 * cc))),

    IRR = data |>
      dplyr::transmute(
        {{ study_var }},
        e_t = {{ event_int }},
        e_c = {{ event_ctrl }},
        cc = dplyr::if_else(e_t == 0 | e_c == 0, 0.5, 0),
        yi = log(((e_t + cc) / {{ time_int }}) / ((e_c + cc) / {{ time_ctrl }})),
        sei = sqrt(1 / (e_t + cc) + 1 / (e_c + cc))),

    MD = data |>
      dplyr::transmute(
        {{ study_var }},
        yi = {{ mean_int }} - {{ mean_ctrl }},
        sei = sqrt({{ sd_int }}^2 / {{ n_int }} + {{ sd_ctrl }}^2 / {{ n_ctrl }})),

    SMD = data |>
      dplyr::transmute(
        {{ study_var }},
        n_t = {{ n_int }},
        n_c = {{ n_ctrl }},
        sp = sqrt(((n_c - 1) * {{ sd_ctrl }}^2 + (n_t - 1) * {{ sd_int }}^2) / (n_c + n_t - 2)),
        j = 1 - 3 / (4 * (n_c + n_t) - 9),
        yi = j * ({{ mean_int }} - {{ mean_ctrl }}) / sp,
        sei = sqrt((n_c + n_t) / (n_c * n_t) + yi^2 / (2 * (n_c + n_t))))
  ) |>
    dplyr::select({{ study_var }}, yi, sei)
}

# Quantile estimation (McGrath et al., 2020) from the summaries each study
# reports; g1 is the intervention, so yi = median(intervention) - median(control).
# Fitted study by study so that a failure can name the study.
median_difference_es <- function(summaries, labels, call = rlang::caller_env()) {

  rlang::check_installed("metamedian", reason = "for `measure = \"MedD\"`.", call = call)

  fits <- purrr::map(seq_len(nrow(summaries)), \(i) {
    tryCatch(
      metamedian::metamedian(as.data.frame(summaries[i, ]), median_method = "qe", pool_studies = FALSE),
      error = \(e) list(yi = NA_real_, sei = NA_real_))
  })

  es <- tibble::tibble(
    yi = purrr::map_dbl(fits, "yi"),
    sei = purrr::map_dbl(fits, "sei"))

  failed <- labels[!is.finite(es$yi) | !is.finite(es$sei) | es$sei <= 0]
  if (length(failed) > 0) {
    cli::cli_abort(
      c("Could not estimate the difference in medians for {length(failed)} stud{?y/ies}: {.val {failed}}.",
        "i" = "Each arm needs {.arg n} and one of: minimum, median, maximum; first quartile, median, third quartile; all five; or mean and SD."),
      call = call)
  }

  es
}

# ---- Study columns (shared by forest_df & draws) -----------------------------

add_study_cols <- function(df, data, study_var, year_var = NULL) {

  year_cols <- year_var %||% character()

  lookup <- data |>
    dplyr::transmute(
      .study_key = study_label,
      !!study_var := Author_original,
      dplyr::across(dplyr::all_of(year_cols)))

  df |>
    dplyr::rename(.study_key = study) |>
    dplyr::left_join(lookup, by = ".study_key") |>
    dplyr::mutate(!!study_var := dplyr::coalesce(.data[[study_var]], .study_key)) |>
    dplyr::select(-.study_key) |>
    dplyr::relocate(dplyr::all_of(c(study_var, year_cols)))
}

# ---- Posterior draws ---------------------------------------------------------

build_draws <- function(fit,
                        data,
                        measure,
                        model_type = "random_effect",
                        study_var = "Author",
                        year_var = NULL,
                        mods_info = NULL,
                        bias_vars = NULL,
                        bias_mods_info = NULL,
                        re_dist = "normal") {

  props <- get_measure_properties(measure)
  re <- has_re(model_type)
  tf <- if (props$log_scale) exp else identity
  labels <- data$study_label

  ids <- c(".chain", ".iteration", ".draw")

  # Moderator coefficients: per-unit change on the original covariate scale,
  # exponentiated for ratio measures; long format (one row per draw x moderator)
  beta <- if (!is.null(mods_info)) {
    fit$draws("beta", format = "draws_df") |>
      tibble::as_tibble() |>
      tidyr::pivot_longer(dplyr::starts_with("beta["), names_to = "moderator", values_to = "beta") |>
      dplyr::mutate(
        k = as.integer(stringr::str_extract(moderator, "\\d+")),
        moderator = mods_info$names[k],
        beta = tf(beta / mods_info$scale[k])) |>
      dplyr::select(dplyr::all_of(ids), moderator, beta)
  }

  # Bias-model parameters (wide: one column per parameter), effect-scale ones
  # exponentiated for ratio measures; bias-regression slopes per covariate unit
  bias <- if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    b <- fit$draws(bias_vars$stan, format = "draws_df") |>
      tibble::as_tibble() |>
      dplyr::rename(!!!rlang::set_names(bias_vars$stan, bias_vars$variable)) |>
      dplyr::select(dplyr::all_of(c(ids, bias_vars$variable))) |>
      dplyr::mutate(dplyr::across(dplyr::all_of(bias_vars$variable[bias_vars$effect]), tf))
    if (!is.null(bias_mods_info)) {
      for (k in seq_along(bias_mods_info$names)) {
        nm <- paste0("a_", bias_mods_info$names[k])
        b[[nm]] <- b[[nm]] / bias_mods_info$scale[k]
      }
    }
    b
  }

  # Non-normal RE distribution: derived shape quantities (wide)
  re_vars <- re_vars_tbl(re_dist)
  re_dist_dr <- if (!is.null(re_vars)) {
    re_dist_draws(fit, re_dist) |>
      tibble::as_tibble() |>
      dplyr::mutate(dplyr::across(dplyr::all_of(re_vars$variable[re_vars$effect]), tf))
  }

  vars <- if (re) c("mu", "tau", "theta_new", "theta") else "mu"

  dr <- fit$draws(variables = vars, format = "draws_df") |>
    tibble::as_tibble()

  mu <- dr |>
    dplyr::select(dplyr::all_of(ids), mu) |>
    dplyr::mutate(mu = tf(mu))

  if (!re) {
    return(list(mu = mu, tau = NULL, prediction = NULL, study = NULL, beta = beta, bias = bias, re_dist = NULL))
  }

  tau <- dplyr::select(dr, dplyr::all_of(ids), tau)

  prediction <- dr |>
    dplyr::select(dplyr::all_of(ids), prediction = theta_new) |>
    dplyr::mutate(prediction = tf(prediction))

  study <- dr |>
    dplyr::select(dplyr::all_of(ids), mu, tau, dplyr::starts_with("theta[")) |>
    tidyr::pivot_longer(
      cols = dplyr::starts_with("theta["),
      names_to = "study",
      values_to = "theta") |>
    dplyr::mutate(
      study = labels[as.integer(stringr::str_extract(study, "\\d+"))],
      theta = tf(theta),
      mu = tf(mu)) |>
    dplyr::relocate(theta, .after = .draw) |>
    add_study_cols(data, study_var, year_var)

  list(mu = mu, tau = tau, prediction = prediction, study = study, beta = beta, bias = bias,
       re_dist = re_dist_dr)
}

# ---- Summarise ---------------------------------------------------------

summarise_fit <- function(fit,
                          measure,
                          model_type = "random_effect",
                          benefit = c("lower", "higher"),
                          prob_delta = NULL,
                          rope_level = NULL,
                          mods_info = NULL,
                          bias_vars = NULL,
                          bias_mods_info = NULL,
                          re_dist = "normal") {

  benefit <- rlang::arg_match(benefit)
  props <- get_measure_properties(measure)

  # ---- Checks (natural scale, e.g. OR not log OR) ----
  if (!is.null(prob_delta) && (!is.numeric(prob_delta) || length(prob_delta) != 1)) {
    cli::cli_abort("{.arg prob_delta} must be a single number.")
  }
  if (!is.null(rope_level)) {
    if (!is.numeric(rope_level) || length(rope_level) != 2) {
      cli::cli_abort("{.arg rope_level} must be {.code c(lower, upper)}.")
    }
    rope_level <- sort(rope_level)
  }
  if (props$log_scale && any(c(prob_delta, rope_level) <= 0)) {
    cli::cli_abort("{.arg prob_delta} and {.arg rope_level} must be > 0 for {.val {measure}} (ratio scale).")
  }

  # ---- Estimates ----
  vars <- if (has_re(model_type)) c("mu", "tau", "theta_new") else "mu"

  summ <- \(v) fit$summary(
    variables = v,
    mean = mean,
    median = stats::median,
    sd = stats::sd,
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
    "rhat", "ess_bulk", "ess_tail") |>
    tibble::as_tibble()

  # Moderator coefficients back-transformed to per-unit change on the original
  # covariate scale (beta / sd); variables named "b_<column>"
  beta_est <- if (!is.null(mods_info)) {
    summ("beta") |>
      dplyr::mutate(
        dplyr::across(c(mean, median, sd, q2.5, q97.5), \(v) v / mods_info$scale),
        variable = paste0("b_", mods_info$names))
  }

  # Bias-model parameters, renamed to their output names (see bias_vars_tbl())
  bias_est <- if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    summ(bias_vars$stan) |>
      dplyr::mutate(variable = bias_vars$variable[match(variable, bias_vars$stan)]) |>
      rescale_bias_alpha(bias_mods_info)
  }

  # Non-normal RE distribution: interpretable shape summaries (see re_dist.R)
  re_vars <- re_vars_tbl(re_dist)
  re_est <- summarise_re_dist(fit, re_dist)

  # Effect-scale quantities are exponentiated for ratio measures
  effect_vars <- c("mu", "theta_new", bias_vars$variable[bias_vars$effect], re_vars$variable[re_vars$effect])

  estimates <- dplyr::bind_rows(summ(vars), beta_est, bias_est, re_est) |>
    dplyr::mutate(
      dplyr::across(
        c(mean, median, q2.5, q97.5),
        \(x) dplyr::if_else(props$log_scale & (variable %in% effect_vars | startsWith(variable, "b_")), exp(x), x))) |>
    # 0/1 indicators: the mean is the posterior probability; quantiles are meaningless
    dplyr::mutate(dplyr::across(c(q2.5, q97.5), \(x) dplyr::if_else(variable %in% c("bimodal", "re_sep"), NA_real_, x)))

  # ---- Probabilities (pooled effect, natural scale) ----
  mu <- posterior::extract_variable(fit$draws("mu"), "mu")
  if (props$log_scale) mu <- exp(mu)

  better <- switch(
    benefit,
    lower = \(x, ref) x < ref,
    higher = \(x, ref) x > ref)

  fmt <- \(v) format(v, digits = 3)

  probabilities <- dplyr::bind_rows(
    tibble::tibble(
      stat = "benefit",
      label = as.character(glue::glue("Pr(Benefit) [vs {fmt(props$null_value)}]")),
      value = mean(better(mu, props$null_value))),
    if (!is.null(prob_delta)) tibble::tibble(
      stat = "delta",
      label = as.character(glue::glue("Pr(Benefit > delta) [delta = {fmt(prob_delta)}]")),
      value = mean(better(mu, prob_delta))),
    if (!is.null(rope_level)) tibble::tibble(
      stat = c("rope_below", "rope_within", "rope_above"),
      label = c(
        as.character(glue::glue("Pr(below ROPE) [< {fmt(rope_level[1])}]")),
        as.character(glue::glue("Pr(within ROPE) [{fmt(rope_level[1])}, {fmt(rope_level[2])}]")),
        as.character(glue::glue("Pr(above ROPE) [> {fmt(rope_level[2])}]"))),
      value = c(
        mean(mu < rope_level[1]),
        mean(mu >= rope_level[1] & mu <= rope_level[2]),
        mean(mu > rope_level[2]))),
    if (identical(re_dist, "two_cluster")) tibble::tibble(
      stat = "two_clusters",
      label = "Pr(Two clusters)",
      value = re_est$mean[re_est$variable == "re_sep"]))

  list(
    estimates = estimates,
    probabilities = probabilities,
    bias_vars = bias_vars,
    re_vars = re_vars,
    settings = list(benefit = benefit, prob_delta = prob_delta, rope_level = rope_level))
}

# ---- Forest data -------------------------------------------------------------

summarise_draws_row <- function(draws, label, log_scale) {
  if (log_scale) draws <- exp(draws)
  tibble::tibble(
    study = label,
    estimate = stats::median(draws),
    lower = stats::quantile(draws, 0.025, names = FALSE),
    upper = stats::quantile(draws, 0.975, names = FALSE))
}

build_forest_df <- function(fit,
                            es,
                            data,
                            measure,
                            model_type = "random_effect",
                            study_var = "Author",
                            year_var = NULL) {

  props <- get_measure_properties(measure)
  re <- has_re(model_type)
  tf <- if (props$log_scale) exp else identity
  year_cols <- year_var %||% character()

  observed <- es |>
    dplyr::transmute(
      study = study_label,
      obs_estimate = tf(yi),
      obs_lower = tf(yi - 1.96 * sei),
      obs_upper = tf(yi + 1.96 * sei))

  # Study rows: shrunken theta (RE) or observed (CE)
  study_rows <- if (re) {
    theta <- posterior::as_draws_matrix(fit$draws("theta"))
    purrr::imap(observed$study, \(lab, i) {
      summarise_draws_row(as.vector(theta[, i]), lab, props$log_scale)
    }) |>
      purrr::list_rbind()
  } else {
    observed |>
      dplyr::transmute(
        study,
        estimate = obs_estimate,
        lower = obs_lower,
        upper = obs_upper)
  }

  study_rows <- dplyr::left_join(study_rows, observed, by = "study")

  # Bias-corrected models: posterior probability that each study is biased
  if (is_bc(model_type)) {
    study_rows$pr_bias <- tibble::as_tibble(fit$summary("p_biased", "mean"))$mean
  }

  # Mixture: most probable component of each study
  if (model_type == "mixture") {
    study_rows <- dplyr::bind_cols(study_rows, selmix_assignments(fit, nrow(study_rows)))
  }
  if (model_type == "outlier") {
    study_rows$pr_outlier <- outlier_probs(fit, nrow(study_rows))
  }

  draw_var <- \(v) posterior::extract_variable(fit$draws(v), v)

  pooled_row <- summarise_draws_row(draw_var("mu"), "Pooled", props$log_scale)

  re_rows <- if (re) {
    dplyr::bind_rows(
      summarise_draws_row(draw_var("tau"), "Tau", log_scale = FALSE),
      summarise_draws_row(draw_var("theta_new"), "Prediction", props$log_scale))
  }

  dplyr::bind_rows(study_rows, pooled_row, re_rows) |>
    add_study_cols(data, study_var, year_var)

}

# ---- Display helpers ---------------------------------------------------------

model_formula <- function(stage, likelihood, model_type, re_dist = "normal", small_sample = "none",
                          has_mods = FALSE, meta = NULL) {

  re_lab <- re_dist_props(re_dist)$label

  # ---- Bias / selection models (two-stage) ----
  if (model_type == "pet_peese") {
    x_i <- if (identical(meta$pet_peese$selected, "PEESE")) "sigma_i^2" else "sigma_i"
    return(c(
      "y_i ~ Normal(theta_i, sigma_i^2)",
      glue::glue("theta_i ~ {re_lab}(mu + b * {x_i}, tau^2)"),
      "mu = effect in a study with sigma_i = 0"))
  }

  if (is_selmix(model_type)) return(selmix_formula(meta, html = FALSE))

  if (model_type == "copas") {
    return(c(
      "y_i | z_i > 0 ~ Normal(theta_i, sigma_i^2)",
      "z_i = gamma0 + gamma1 / sigma_i + delta_i, Cor(y_i, z_i) = rho",
      glue::glue("theta_i ~ {re_lab}(mu, tau^2)")))
  }

  if (is_bc(model_type)) {
    s <- if (identical(meta$bias$direction, "negative")) "-" else ""
    bias_ind <- if (model_type == "bc_jung") {
      "I_i = 0 (low RoB), 1 (high RoB), ~ Bernoulli(pi_bias) (unclear RoB)"
    } else if (!is.null(meta$bias_mods_info)) {
      "I_i ~ Bernoulli(pi_i), logit(pi_i) = a0 + x_i'a"
    } else {
      "I_i ~ Bernoulli(pi_bias)"
    }
    return(c(
      "y_i ~ Normal(theta_i^B, sigma_i^2)",
      "theta_i^B = theta_i + I_i * beta_i",
      "theta_i ~ Normal(mu, tau^2)",
      glue::glue("beta_i ~ Normal({s}mu_beta, tau^2 (1 / q_i - 1)), q_i ~ Beta(nu, 1)"),
      bias_ind))
  }

  # ---- Standard models ----
  re <- has_re(model_type)
  loc <- if (has_mods) "mu + x_i'beta" else "mu"
  eff <- if (re) "theta_i" else if (has_mods) "(mu + x_i'beta)" else "mu"

  lik <- if (stage == "two_stage") {
    if (small_sample == "hksj") {
      glue::glue("y_i ~ Student-t(S - 1, {eff}, phi^2 * sigma_i^2)")
    } else {
      glue::glue("y_i ~ Normal({eff}, sigma_i^2)")
    }
  } else {
    switch(
      likelihood,
      gaussian = c(
        "y_ij ~ Normal(eta_ij, sigma_ij^2)",
        glue::glue("eta_ij = gamma_i + {eff} * treat_ij")),
      binomial = c(
        "r_ij ~ Binomial(n_ij, p_ij)",
        glue::glue("logit(p_ij) = gamma_i + {eff} * treat_ij")),
      poisson = c(
        "e_ij ~ Poisson(t_ij * lambda_ij)",
        glue::glue("log(lambda_ij) = gamma_i + {eff} * treat_ij")))
  }

  c(lik, if (re) glue::glue("theta_i ~ {re_lab}({loc}, tau^2)"))
}

format_prior <- function(prior, lower_bound = FALSE) {

  labels <- c(
    normal = "Normal",
    student_t = "Student-t",
    cauchy = "Cauchy",
    double_exponential = "Laplace",
    logistic = "Logistic",
    exponential = "Exponential",
    lognormal = "Log-normal",
    gamma = "Gamma",
    inv_gamma = "Inverse-Gamma",
    uniform = "Uniform",
    beta = "Beta")

  dist <- stringr::str_extract(prior, "^\\s*[a-z_]+") |> trimws()
  args <- stringr::str_extract(prior, "\\(.*\\)") |>
    stringr::str_replace_all("\\s*,\\s*", ", ")
  arg_vals <- args |>
    stringr::str_remove_all("[()]") |>
    stringr::str_split(",\\s*") |>
    purrr::pluck(1) |>
    as.numeric()

  label <- if (dist %in% names(labels)) labels[[dist]] else stringr::str_to_title(dist)

  # Symmetric distributions bounded at 0 -> Half- (if centred at 0), else Truncated
  if (lower_bound && dist %in% c("normal", "student_t", "cauchy", "double_exponential", "logistic")) {
    loc <- if (dist == "student_t") arg_vals[2] else arg_vals[1]
    label <- if (isTRUE(loc == 0)) paste0("Half-", label) else paste0("Truncated ", label)
  }

  paste0(label, args)
}

# ---- Print -------------------------------------------------------------------

pooled_heading <- function(meta) {
  if (!is.null(meta$mods_info)) return("Effect at Moderator Means/Reference")
  switch(
    meta$model_type,
    pet_peese = "Pooled Effect at SE = 0",
    bc_verde = ,
    bc_jung = "Bias-Corrected Pooled Effect",
    copas = ,
    selection = "Selection-Adjusted Pooled Effect",
    mixture = if (isTRUE(meta$bias$selection)) "Selection-Adjusted Mixture Mean" else "Mixture Mean",
    outlier = if (isTRUE(meta$bias$selection)) "Outlier-Robust, Selection-Adjusted Pooled Effect" else "Outlier-Robust Pooled Effect",
    "Pooled Effect")
}

#' @export
print.bayesma <- function(x, digits = 2, ...) {

  digits <- as.integer(digits)

  meta_fit <- x$fit$metadata()
  chains <- x$fit$num_chains()
  iter_sampling <- meta_fit$iter_sampling
  iter_warmup <- meta_fit$iter_warmup
  total_draws <- chains * (iter_sampling %/% meta_fit$thin)

  props <- x$meta$measure_props
  re <- has_re(x$meta$model_type)
  mods <- x$meta$mods_info
  bias_vars <- x$summary$bias_vars
  re_vars <- x$summary$re_vars

  tab <- x$summary$estimates |>
    dplyr::transmute(
      variable,
      Estimate = mean,
      Est.Error = sd,
      `l-95% CI` = q2.5,
      `u-95% CI` = q97.5,
      Rhat = rhat,
      Bulk_ESS = ess_bulk,
      Tail_ESS = ess_tail) |>
    dplyr::mutate(
      dplyr::across(Estimate:`u-95% CI`, \(v) round(v, digits)),
      Rhat = round(Rhat, 2),
      dplyr::across(c(Bulk_ESS, Tail_ESS), \(v) as.integer(round(v))))

  print_rows <- function(labels) {
    tab |>
      dplyr::filter(variable %in% names(labels)) |>
      dplyr::mutate(variable = unname(labels[variable])) |>
      as.data.frame() |>
      tibble::column_to_rownames("variable") |>
      format() |>
      as.matrix() |>
      print(quote = FALSE, right = TRUE)
  }

  # ---- Header ----
  cat("      Model:", model_label(x$meta$model_type, x$meta), "\n")
  if (has_z(x$meta$model_type) && !identical(x$meta$re_dist, "normal")) {
    cat("  RE dist.:", re_dist_props(x$meta$re_dist)$label, "\n")
  }
  cat("      Stage:", stringr::str_to_title(gsub("_", " ", x$meta$stage)), "\n")
  cat(" Likelihood:", if (x$meta$stage == "one_stage") stringr::str_to_title(x$meta$likelihood) else "Gaussian", "\n")
  cat("    Measure:", x$meta$measure, "\n")
  ss <- x$meta$small_sample %||% "none"
  if (ss != "none") cat("     Adjust:", c(hksj = "HKSJ", t_approx = "t-approximation")[[ss]], "\n")
  cat("    Studies:", x$stan_data$S, "\n")
  if (!is.null(x$meta$arm_var)) {
    cat("  Contrasts: ", x$meta$n_contrasts, " (multi-arm",
        if (has_re(x$meta$model_type)) "; random effects correlated 0.5 within a study", ")\n", sep = "")
  }
  if (!is.null(x$meta$design_adjustment)) {
    deff_range <- round(range(x$meta$design_adjustment$design_effect), 2)
    cat("     Design: Effective sample sizes (design effects ", deff_range[1], " to ", deff_range[2], ")\n", sep = "")
  }
  cat(
    "      Draws: ", chains, " chains, each with iter_sampling = ", iter_sampling,
    "; warmup = ", iter_warmup, ";\n",
    "             total post-warmup draws = ", total_draws, "\n\n",
    sep = "")

  # ---- Formula ----
  cat("Formula:\n")
  model_formula(x$meta$stage, x$meta$likelihood, x$meta$model_type,
                x$meta$re_dist %||% "normal", x$meta$small_sample %||% "none",
                has_mods = !is.null(mods), meta = x$meta) |>
    purrr::walk(\(l) cat("  ", l, "\n", sep = ""))
  if (!is.null(mods)) cat("  x_i: ", deparse(mods$formula[[2]]), "\n", sep = "")
  cat("\n")

  # ---- Priors ----
  cat("Priors:\n")
  pl <- prior_par_labels(x$meta)
  cat(sprintf("  %-5s ~", pl[["mu"]]), format_prior(x$meta$mu_prior), "\n")
  if (!is.null(mods)) cat("  beta  ~", format_prior(x$meta$beta_prior), "(scaled moderators)\n")
  if (re) cat(sprintf("  %-5s ~", pl[["tau"]]), format_prior(x$meta$tau_prior, lower_bound = TRUE), "\n")
  if (!is.null(x$meta$nu_prior)) cat("  nu    ~", format_prior(x$meta$nu_prior), "(truncated at 2)\n")
  if (!is.null(x$meta$alpha_prior)) cat("  alpha ~", format_prior(x$meta$alpha_prior), "\n")
  if (!is.null(x$meta$w_prior)) cat("  w     ~", format_prior(x$meta$w_prior), "(mixture weight)\n")
  if (!is.null(x$meta$lambda_prior)) cat("  lambda ~", format_prior(x$meta$lambda_prior), "(mixture separation)\n")
  if (!is.null(x$meta$phi_prior)) cat("  phi   ~", format_prior(x$meta$phi_prior, lower_bound = TRUE), "\n")
  if (!is.null(x$meta$gamma_prior)) cat("  gamma ~", format_prior(x$meta$gamma_prior), "\n")
  bias_prior_lines(x$meta) |>
    purrr::iwalk(\(v, nm) cat("  ", stringr::str_pad(nm, 5, side = "right"), " ~ ", v, "\n", sep = ""))
  cat("\n")

  # ---- Pooled effect ----
  cat(pooled_heading(x$meta), " (", props$label, "):\n", sep = "")
  print_rows(c(mu = "mu", if (re) c(theta_new = "prediction")))
  if (props$log_scale) cat("  Estimates exponentiated; Est.Error is on the log scale.\n")
  cat("\n")

  # ---- Moderators ----
  if (!is.null(mods)) {
    cat("Moderators (per unit increase):\n")
    print_rows(rlang::set_names(mods$names, paste0("b_", mods$names)))
    if (props$log_scale) cat("  Estimates are ratios of ", x$meta$measure, "s.\n", sep = "")
    cat("\n")
  }

  # ---- Heterogeneity ----
  if (re) {
    cat(if (is.null(mods)) "Heterogeneity:\n" else "Residual Heterogeneity:\n")
    print_rows(c(tau = "tau"))
    cat("\n")
  }

  # ---- Random-effects distribution ----
  if (!is.null(re_vars)) {
    cat("Random-Effects Distribution (", re_dist_props(x$meta$re_dist)$label, "):\n", sep = "")
    print_rows(rlang::set_names(re_vars$label, re_vars$variable))
    print_re_dist_notes(x)
    cat("\n")
  }

  # ---- Bias model ----
  if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    bias_groups <- bias_var_groups(bias_vars)
    unique(bias_groups) |>
      purrr::walk(\(g) {
        bv <- bias_vars[bias_groups == g, ]
        if (g != bias_groups[1]) cat("\n")
        cat(g, ":\n", sep = "")
        print_rows(rlang::set_names(bv$label, bv$variable))
      })
    print_bias_notes(x)
    cat("\n")
  }

  # ---- Probabilities ----
  cat("Probabilities:\n", sep = "")
  x$summary$probabilities |>
    dplyr::transmute(
      label = stringr::str_pad(label, max(nchar(label)), side = "right"),
      value = format_prob(value)) |>
    purrr::pwalk(\(label, value) cat("  ", label, "  ", value, "\n", sep = ""))
  print_re_clusters(x)
  cat("\n")

  # ---- Convergence note ----
  cat(
    "Draws were sampled using CmdStan. For each parameter, Bulk_ESS\n",
    "and Tail_ESS are effective sample size measures, and Rhat is the\n",
    "potential scale reduction factor on split chains (at convergence, Rhat = 1).\n",
    sep = "")

  invisible(x)
}

# ---- gt table ----------------------------------------------------------------

model_formula_html <- function(stage, likelihood, model_type, re_dist = "normal", small_sample = "none",
                               has_mods = FALSE, meta = NULL) {

  sub <- \(x, s) glue::glue("{x}<sub>{s}</sub>")
  re_lab <- switch(re_dist, normal = "N", student_t = "t<sub>\u03bd</sub>", skew_normal = "SN<sub>\u03b1</sub>",
                   two_cluster = "Mix<sub>w,\u03bb</sub>")
  y_i <- sub("y", "i")
  th_i <- sub("\u03b8", "i")
  sg_i <- sub("\u03c3", "i")

  # ---- Bias / selection models (two-stage) ----
  if (model_type == "pet_peese") {
    x_i <- if (identical(meta$pet_peese$selected, "PEESE")) paste0(sg_i, "<sup>2</sup>") else sg_i
    return(paste(c(
      glue::glue("{y_i} ~ N({th_i}, {sg_i}<sup>2</sup>)"),
      glue::glue("{th_i} ~ {re_lab}(\u03bc + b{x_i}, \u03c4<sup>2</sup>)")), collapse = "<br>"))
  }

  if (is_selmix(model_type)) return(paste(selmix_formula(meta, html = TRUE), collapse = "<br>"))

  if (model_type == "copas") {
    return(paste(c(
      glue::glue("{y_i} | {sub('z', 'i')} > 0 ~ N({th_i}, {sg_i}<sup>2</sup>)"),
      glue::glue("{sub('z', 'i')} = \u03b3<sub>0</sub> + \u03b3<sub>1</sub>/{sg_i} + {sub('\u03b4', 'i')}, Cor({y_i}, {sub('z', 'i')}) = \u03c1"),
      glue::glue("{th_i} ~ {re_lab}(\u03bc, \u03c4<sup>2</sup>)")), collapse = "<br>"))
  }

  if (is_bc(model_type)) {
    s <- if (identical(meta$bias$direction, "negative")) "\u2212" else ""
    I_i <- sub("I", "i")
    bias_ind <- if (model_type == "bc_jung") {
      glue::glue("{I_i} = 0 (low RoB), 1 (high RoB), ~ Bern(\u03c0) (unclear RoB)")
    } else if (!is.null(meta$bias_mods_info)) {
      glue::glue("{I_i} ~ Bern({sub('\u03c0', 'i')}), logit({sub('\u03c0', 'i')}) = a<sub>0</sub> + {sub('x', 'i')}\u2032a")
    } else {
      glue::glue("{I_i} ~ Bern(\u03c0)")
    }
    return(paste(c(
      glue::glue("{y_i} ~ N({th_i}<sup>B</sup>, {sg_i}<sup>2</sup>), {th_i}<sup>B</sup> = {th_i} + {I_i}{sub('\u03b2', 'i')}"),
      glue::glue("{th_i} ~ N(\u03bc, \u03c4<sup>2</sup>), {sub('\u03b2', 'i')} ~ N({s}\u03bc<sub>\u03b2</sub>, \u03c4<sup>2</sup>(1/{sub('q', 'i')} \u2212 1))"),
      glue::glue("{bias_ind}, {sub('q', 'i')} ~ Beta(\u03bd, 1)")), collapse = "<br>"))
  }

  # ---- Standard models ----
  re <- has_re(model_type)
  loc <- if (has_mods) glue::glue("\u03bc + {sub('x', 'i')}\u2032\u03b2") else "\u03bc"
  eff <- if (re) th_i else if (has_mods) glue::glue("({loc})") else "\u03bc"
  lin <- glue::glue("{sub('\u03b3', 'i')} + {eff}\u00b7j")

  lik <- if (stage == "two_stage") {
    if (small_sample == "hksj") {
      glue::glue("{y_i} ~ t<sub>S\u22121</sub>({eff}, \u03c6<sup>2</sup>{sg_i}<sup>2</sup>)")
    } else {
      glue::glue("{y_i} ~ N({eff}, {sg_i}<sup>2</sup>)")
    }
  } else {
    switch(
      likelihood,
      gaussian = glue::glue("{sub('\u0233', 'ij')} ~ N({lin}, {sub('\u03c3', 'ij')}<sup>2</sup>)"),
      binomial = c(
        glue::glue("{sub('r', 'ij')} ~ Bin({sub('n', 'ij')}, {sub('\u03c0', 'ij')})"),
        glue::glue("logit({sub('\u03c0', 'ij')}) = {lin}")),
      poisson = c(
        glue::glue("{sub('e', 'ij')} ~ Poisson({sub('t', 'ij')}{sub('\u03bb', 'ij')})"),
        glue::glue("log({sub('\u03bb', 'ij')}) = {lin}")))
  }

  c(lik, if (re) glue::glue("{th_i} ~ {re_lab}({loc}, \u03c4<sup>2</sup>)")) |>
    paste(collapse = "<br>")
}


# e.g. "One-Stage Random Effects Model | Binomial Likelihood | HKSJ Adjustment"
model_subtitle <- function(x) {
  c(paste0(
    if (x$meta$stage == "one_stage") "One-Stage " else "Two-Stage ",
    model_label(x$meta$model_type, x$meta),
    " Model"),
    if (has_z(x$meta$model_type) && !identical(x$meta$re_dist, "normal")) {
      paste(re_dist_props(x$meta$re_dist)$label, "Random Effects")
    },
    paste(
      if (x$meta$stage == "one_stage") stringr::str_to_title(x$meta$likelihood) else "Gaussian",
      "Likelihood"),
    switch(
      x$meta$small_sample %||% "none",
      none = NULL,
      hksj = "HKSJ Adjustment",
      t_approx = "t-Approximation")) |>
    paste(collapse = " | ")
}

#' Summary table for a bayesma fit
#'
#' Builds a publication-ready `gt` table of the pooled effect, prediction,
#' heterogeneity, moderator and bias-model parameters and posterior
#' probabilities, with the model formula and priors in the header.
#'
#' @param x A `bayesma` object.
#' @param digits Number of decimal places for estimates.
#' @param study_label Noun used for the number of studies in the subtitle.
#'   Defaults to `"Studies"`.
#'
#' @returns A [gt::gt()] table.
#' @examplesIf rlang::is_installed("cmdstanr") && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)) && !nzchar(Sys.getenv("_R_CHECK_CONNECTIONS_LEFT_OPEN_"))
#' \donttest{
#' fit <- bayesma(
#'   binary_outcome,
#'   measure = "OR",
#'   study_var = Author,
#'   year_var = Year,
#'   event_ctrl = Event_Control,
#'   n_ctrl = N_Control,
#'   event_int = Event_Intervention,
#'   n_int = N_Intervention
#' )
#' bayesma_table(fit)
#' }
#' @export
bayesma_table <- function(x,
                          digits = 2,
                          study_label = NULL) {

  stopifnot(inherits(x, "bayesma"))

  props <- x$meta$measure_props
  settings <- x$summary$settings
  re <- has_re(x$meta$model_type)
  bias_vars <- x$summary$bias_vars
  re_vars <- x$summary$re_vars
  study_label <- if (is.null(study_label)) "Studies" else study_label
  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)
  fmt_val <- \(v) format(v, digits = 3)

  mods <- x$meta$mods_info
  pooled_group <- paste0(pooled_heading(x$meta), " (", props$label, ")")
  bias_group <- "Bias Model"
  bias_group_of <- if (!is.null(bias_vars)) {
    rlang::set_names(bias_var_groups(bias_vars, bias_group), bias_vars$variable)
  } else {
    rlang::set_names(character(), character())
  }
  bias_groups <- unique(unname(bias_group_of))
  re_group <- if (!is.null(re_vars)) paste0("Random-Effects Distribution (", re_dist_props(x$meta$re_dist)$label, ")")
  het_group <- if (is.null(mods)) "Heterogeneity" else "Residual Heterogeneity"
  mods_group <- "Moderators (per unit increase)"
  param_labels <- c(
    mu = "\u03bc", theta_new = "Prediction", tau = "\u03c4",
    if (!is.null(mods)) rlang::set_names(mods$names, paste0("b_", mods$names)),
    if (!is.null(bias_vars)) rlang::set_names(bias_vars$label, bias_vars$variable),
    if (!is.null(re_vars)) rlang::set_names(re_vars$label, re_vars$variable))

  # ---- Estimates ----
  est <- x$summary$estimates |>
    dplyr::filter(variable %in% names(param_labels)) |>
    dplyr::transmute(
      stat = variable,
      group = dplyr::case_when(
        variable == "tau" ~ het_group,
        variable %in% bias_vars$variable ~ unname(bias_group_of[variable]),
        variable %in% re_vars$variable ~ re_group %||% NA_character_,
        startsWith(variable, "b_") ~ mods_group,
        .default = pooled_group),
      parameter = unname(param_labels[variable]),
      estimate = dplyr::if_else(
        variable %in% c("bimodal", "re_sep"),
        sprintf("%.2f", mean),
        paste0(fmt(mean), " [", fmt(q2.5), ", ", fmt(q97.5), "]")),
      rhat = sprintf("%.2f", rhat),
      bulk_ess = as.character(round(ess_bulk)),
      tail_ess = as.character(round(ess_tail)))

  # ---- Probabilities ----
  null_txt <- fmt_val(props$null_value)

  prob_labels <- c(
    benefit = paste0("Pr(Benefit > ", null_txt, ")"),
    delta = "Pr(Benefit > \u03b4)",
    rope_below = paste0("Pr(", x$meta$measure, " < ROPE)"),
    rope_within = paste0("Pr(", x$meta$measure, " within ROPE)"),
    rope_above = paste0("Pr(", x$meta$measure, " > ROPE)"),
    two_clusters = "Pr(Two clusters)")

  prob <- x$summary$probabilities |>
    dplyr::transmute(
      stat,
      group = "Probabilities",
      parameter = unname(prob_labels[stat]),
      estimate = format_prob(value))

  # ---- Header & notes ----
  subtitle <- paste0(model_subtitle(x), " | ", x$stan_data$S, " ", study_label)

  prior_note <- c(
    paste0(prior_par_labels(x$meta, html = TRUE)[["mu"]], " ~ ", format_prior(x$meta$mu_prior)),
    if (!is.null(mods)) paste0("\u03b2 ~ ", format_prior(x$meta$beta_prior), " (scaled)"),
    if (re) paste0(prior_par_labels(x$meta, html = TRUE)[["tau"]], " ~ ", format_prior(x$meta$tau_prior, lower_bound = TRUE)),
    if (!is.null(x$meta$nu_prior)) paste0("\u03bd ~ ", format_prior(x$meta$nu_prior), " T[2, ]"),
    if (!is.null(x$meta$alpha_prior)) paste0("\u03b1 ~ ", format_prior(x$meta$alpha_prior)),
    if (!is.null(x$meta$w_prior)) paste0("w ~ ", format_prior(x$meta$w_prior)),
    if (!is.null(x$meta$lambda_prior)) paste0("\u03bb ~ ", format_prior(x$meta$lambda_prior)),
    purrr::imap_chr(bias_prior_lines(x$meta) %||% character(), \(v, nm) paste0(nm, " ~ ", v)),
    if (!is.null(x$meta$phi_prior)) paste0("\u03c6 ~ ", format_prior(x$meta$phi_prior, lower_bound = TRUE)),
    if (!is.null(x$meta$gamma_prior)) paste0("\u03b3 ~ ", format_prior(x$meta$gamma_prior))) |>
    paste(collapse = "<br>")

  model_note <- model_formula_html(x$meta$stage, x$meta$likelihood, x$meta$model_type,
                                   x$meta$re_dist %||% "normal", x$meta$small_sample %||% "none",
                                   has_mods = !is.null(mods), meta = x$meta)
  if (!is.null(mods)) {
    model_note <- paste0(model_note, "<br>", "x<sub>i</sub>: ", deparse(mods$formula[[2]]))
  }

  notes_html <- paste0(
    "<div style='display:flex; gap:2em; text-align:left; margin-top:0.6em; padding-top:0.6em; ",
    "border-top:1px solid #D3D3D3; font-size:90%;'>",
    "<div style='flex:1; text-align:left;'><b>Model:</b><br>", model_note, "</div>",
    "<div style='flex:1; text-align:left;'><b>Priors:</b><br>", prior_note, "</div>",
    "</div>")

  groups <- c(pooled_group, if (!is.null(mods)) mods_group, if (re) het_group, re_group,
              bias_groups, "Probabilities")

  # ---- Table ----
  tbl <- dplyr::bind_rows(est, prob) |>
    gt::gt(groupname_col = "group", rowname_col = "parameter") |>
    gt::row_group_order(groups = groups) |>
    gt::cols_hide(columns = stat) |>
    gt::cols_label(
      estimate = "Estimate [95% CrI]",
      rhat = "Rhat",
      bulk_ess = "Bulk ESS",
      tail_ess = "Tail ESS") |>
    gt::cols_align(align = "center", columns = c(estimate, rhat, bulk_ess, tail_ess)) |>
    gt::sub_missing(missing_text = "") |>
    gt::tab_header(
      title = gt::md(dplyr::case_when(
        !is.null(mods) ~ "**Bayesian Meta-Regression**",
        x$meta$model_type %in% bias_model_types ~ "**Bayesian Bias-Adjusted Meta-Analysis**",
        .default = "**Bayesian Meta-Analysis**")),
      subtitle = gt::html(paste0(subtitle, notes_html))) |>
    gt::opt_align_table_header(align = "left") |>
    gt::tab_options(
      table.border.bottom.style = "solid",
      table.border.bottom.width = gt::px(2),
      table.border.bottom.color = "black",
      table.border.top.style = "solid",
      table.border.top.width = gt::px(2),
      table.border.top.color = "black",
      heading.border.bottom.style = "solid",
      heading.border.bottom.width = gt::px(2),
      heading.border.bottom.color = "black",
      table_body.border.bottom.style = "solid",
      table_body.border.bottom.width = gt::px(2),
      table_body.border.bottom.color = "black",
      table.width = gt::px(750),
      data_row.padding = gt::px(8),
      data_row.padding.horizontal = gt::px(16),
      column_labels.padding.horizontal = gt::px(16)) |>
    gt::cols_width(
      parameter ~ gt::pct(28),
      estimate ~ gt::pct(30),
      c(rhat, bulk_ess, tail_ess) ~ gt::pct(14)) |>
    gt::tab_style(
      style = list(
        gt::cell_fill(color = "#EEF2F7"),
        gt::cell_text(weight = "bold")),
      locations = gt::cells_row_groups()) |>
    gt::tab_footnote(
      footnote = paste0("Benefit = ", settings$benefit, " values of ", x$meta$measure, "."),
      locations = gt::cells_row_groups(groups = "Probabilities"))

  # ---- Footnotes ----
  if (props$log_scale) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = "Estimates and CrI exponentiated.",
        locations = gt::cells_column_labels(columns = estimate))
  }

  if (!is.null(mods)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          "Change in ", x$meta$measure, " per one-unit increase in the moderator",
          if (props$log_scale) paste0(" (ratio of ", x$meta$measure, "s)"),
          "; continuous moderators centred at their mean."),
        locations = gt::cells_row_groups(groups = mods_group))
  }

  if (!is.null(re_vars)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          switch(
            x$meta$re_dist,
            student_t = "nu < 10: heavy tails; large nu: close to normal.",
            skew_normal = "alpha > 0: right-skewed study effects; alpha < 0: left-skewed.",
            two_cluster = paste0(
              "Two clusters of study effects with a common within-cluster SD",
              if (props$log_scale) "; cluster means exponentiated",
              ". Pr(two clusters) = posterior probability that the distribution has two peaks (> 0.5 more likely than not; > 0.9 strong evidence).")),
          " \u03bc and \u03c4 are the overall mean and SD of the study effects."),
        locations = gt::cells_row_groups(groups = re_group))
  }

  if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          model_label(x$meta$model_type, x$meta), ". ",
          if (props$log_scale && any(bias_vars$effect)) {
            if (x$meta$model_type == "mixture") "Component means exponentiated; other parameters on the analysis scale. "
            else "Biased-component mean exponentiated; other bias parameters on the analysis scale. "
          },
          if (is_bc(x$meta$model_type)) paste0("Bias direction: ", x$meta$bias$direction, "."),
          if (is_selmix(x$meta$model_type)) selmix_table_note(x$meta)),
        locations = gt::cells_row_groups(groups = bias_groups[1]))
  }

  if (!is.null(settings$prob_delta)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0("\u03b4 = ", fmt_val(settings$prob_delta)),
        locations = gt::cells_stub(rows = stat == "delta"))
  }

  if (!is.null(settings$rope_level)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0("ROPE = [", fmt_val(settings$rope_level[1]), ", ",
                          fmt_val(settings$rope_level[2]), "]"),
        locations = gt::cells_stub(rows = startsWith(stat, "rope")))
  }

  if (!is.null(x$meta$design_adjustment)) {
    tbl <- tbl |>
      gt::tab_source_note("Effect sizes and standard errors use effective sample sizes (observed sizes divided by each study's design effect).")
  }
  tbl
}

#' Print the Stan code of a fitted model
#'
#' @param fit A fit from [bayesma()], [bayesma_mv()] or [bayesma_long()].
#'
#' @returns The Stan program as a single string, invisibly. Called for the side
#'   effect of printing it.
#' @examplesIf rlang::is_installed("cmdstanr") && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)) && !nzchar(Sys.getenv("_R_CHECK_CONNECTIONS_LEFT_OPEN_"))
#' \donttest{
#' fit <- bayesma(
#'   binary_outcome,
#'   measure = "OR",
#'   study_var = Author,
#'   year_var = Year,
#'   event_ctrl = Event_Control,
#'   n_ctrl = N_Control,
#'   event_int = Event_Intervention,
#'   n_int = N_Intervention
#' )
#' stan_code(fit)
#' }
#' @export
stan_code <- function(fit) {
  cat(fit$stan_code)
  invisible(fit$stan_code)
}

# Names of the parameters that mu_prior / tau_prior apply to
prior_par_labels <- function(meta, html = FALSE) {
  mu <- if (html) "\u03bc" else "mu"
  tau <- if (html) "\u03c4" else "tau"
  sub <- \(x, s) if (html) paste0(x, "<sub>", s, "</sub>") else paste0(x, "_", s)
  mix <- identical(meta$model_type, "mixture") && (meta$bias$components %||% 1) > 1
  if (!mix) return(c(mu = mu, tau = tau))
  c(mu = sub(mu, if (is.null(meta$bias$gap_prior)) "m" else "1"), tau = sub(tau, "m"))
}
