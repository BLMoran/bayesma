extract_results <- function(spec, fitted, data) UseMethod("extract_results")

#' @export
extract_results.mod_spec <- function(spec, fitted, data) {
  fit <- fitted$fit
  meta <- build_meta(spec, data, fitted)
  bias_vars <- bias_vars_tbl(spec$model_type, meta)
  re_dist <- if (has_z(spec$model_type)) spec$re_dist else "normal"

  list(
    meta = meta,
    summary = summarise_fit(
      fit, spec$measure, spec$model_type, spec$benefit, spec$prob_delta, spec$rope_level, data$mods_info,
      bias_vars = bias_vars, bias_mods_info = data$bias_mods_info, re_dist = re_dist),
    forest_df = build_forest_df(
      fit, data$es, data$data, spec$measure, spec$model_type,
      study_var = data$study_var, year_var = data$year_var),
    draws = build_draws(
      fit, data$data, spec$measure, spec$model_type,
      study_var = data$study_var, year_var = data$year_var, mods_info = data$mods_info,
      bias_vars = bias_vars, bias_mods_info = data$bias_mods_info, re_dist = re_dist))
}

build_meta <- function(spec, data, fitted) {
  p <- spec$priors
  re <- has_re(spec$model_type)
  re_dist <- spec$re_dist

  c(
    list(
      measure = spec$measure,
      measure_props = spec$props,
      model_type = spec$model_type,
      stage = spec$stage,
      likelihood = spec$likelihood,
      study_var = data$study_var,
      year_var = data$year_var,
      rob_var = data$rob_var,
      rob = data$rob,
      study_labels = data$data$study_label,
      mu_prior = p$mu,
      tau_prior = if (re) p$tau,
      re_dist = re_dist,
      nu_prior = if (re_dist == "student_t") p$nu,
      alpha_prior = if (re_dist == "skew_normal") p$alpha,
      w_prior = if (re_dist == "two_cluster") p$w,
      lambda_prior = if (re_dist == "two_cluster") p$lambda,
      small_sample = spec$small_sample,
      phi_prior = if (spec$small_sample == "hksj") p$phi,
      mods_info = data$mods_info,
      beta_prior = if (!is.null(data$mods_info)) p$beta,
      gamma_prior = if (spec$stage == "one_stage") p$gamma,
      bias = spec$bias,
      bias_mods_info = data$bias_mods_info,
      pet_peese = fitted$pet_peese,
      design_adjustment = data$design_adjustment,
      backend = spec$backend,
      engine = spec$engine),
    if (spec$multiarm) multiarm_meta(spec, data))
}

multiarm_meta <- function(spec, data) {
  list(
    arm_var = rlang::as_name(data$cols$arm_var),
    control = spec$control,
    multi_arm = TRUE,
    n_contrasts = nrow(data$data),
    arm_labels = paste0(data$arms$study, " [", data$arms$arm, "]"))
}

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

  vars <- if (has_re(model_type)) c("mu", "tau", "theta_new") else "mu"

  summ <- \(v) fit$summary(
    variables = v,
    mean = mean,
    median = stats::median,
    sd = stats::sd,
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
    "rhat", "ess_bulk", "ess_tail") |>
    tibble::as_tibble()

  beta_est <- if (!is.null(mods_info)) {
    summ("beta") |>
      dplyr::mutate(
        dplyr::across(c(mean, median, sd, q2.5, q97.5), \(v) v / mods_info$scale),
        variable = paste0("b_", mods_info$names))
  }

  bias_est <- if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    summ(bias_vars$stan) |>
      dplyr::mutate(variable = bias_vars$variable[match(variable, bias_vars$stan)]) |>
      rescale_bias_alpha(bias_mods_info)
  }

  re_vars <- re_vars_tbl(re_dist)
  re_est <- summarise_re_dist(fit, re_dist)

  effect_vars <- c("mu", "theta_new", bias_vars$variable[bias_vars$effect], re_vars$variable[re_vars$effect])

  estimates <- dplyr::bind_rows(summ(vars), beta_est, bias_est, re_est) |>
    dplyr::mutate(
      dplyr::across(
        c(mean, median, q2.5, q97.5),
        \(x) dplyr::if_else(props$log_scale & (variable %in% effect_vars | startsWith(variable, "b_")), exp(x), x))) |>
    dplyr::mutate(dplyr::across(c(q2.5, q97.5), \(x) dplyr::if_else(variable %in% c("bimodal", "re_sep"), NA_real_, x)))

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

  if (is_bc(model_type)) {
    study_rows$pr_bias <- tibble::as_tibble(fit$summary("p_biased", "mean"))$mean
  }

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
