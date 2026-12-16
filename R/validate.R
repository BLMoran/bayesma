wide_col_args <- c(
  "study_var", "event_ctrl", "event_int", "mean_ctrl", "mean_int", "sd_ctrl", "sd_int",
  "n_ctrl", "n_int", "time_ctrl", "time_int", "median_ctrl", "median_int", "q1_ctrl", "q1_int",
  "q3_ctrl", "q3_int", "min_ctrl", "min_int", "max_ctrl", "max_int")

per_arm_col_args <- c(
  "event_ctrl", "event_int", "mean_ctrl", "mean_int", "sd_ctrl", "sd_int",
  "n_ctrl", "n_int", "time_ctrl", "time_int")

multiarm_measures <- c("OR", "RR", "IRR", "MD")

validate_inputs <- function(spec, data, cols, call = rlang::caller_env()) {
  if (!is.data.frame(data)) cli::cli_abort("{.arg data} must be a data frame.", call = call)
  validate_spec(spec, cols, call)
  prepare_data(spec, data, cols, call)
}

validate_spec <- function(spec, cols, call = rlang::caller_env()) {
  mt <- spec$model_type

  check_backend(spec$backend, call)
  check_engine(spec$engine, spec$backend, call)
  if (!is.list(spec$bias_control)) cli::cli_abort("{.arg bias_control} must be a list.", call = call)
  if (rlang::quo_is_missing(cols$study_var)) cli::cli_abort("{.arg study_var} is required.", call = call)

  if (spec$small_sample != "none" && spec$stage == "one_stage") {
    cli::cli_abort("{.arg small_sample} = {.val {spec$small_sample}} is only available for {.code stage = \"two_stage\"}.", call = call)
  }

  if (is_bias_model(mt)) {
    if (spec$stage != "two_stage") {
      cli::cli_abort("{.code model_type = \"{mt}\"} is only available for {.code stage = \"two_stage\"}.", call = call)
    }
    if (spec$small_sample != "none") {
      cli::cli_abort("{.arg small_sample} is not available for {.code model_type = \"{mt}\"}.", call = call)
    }
    if (spec$has_mods) {
      cli::cli_abort(c(
        "{.arg mods} is not available for {.code model_type = \"{mt}\"}.",
        "i" = if (mt == "bc_verde") "Covariates for the probability of bias go in {.code bias_control$mods}."), call = call)
    }
  }

  check_layout_inputs(spec, cols, call)
}

check_layout_inputs <- function(spec, cols, call) UseMethod("check_layout_inputs")

#' @export
check_layout_inputs.mod_spec <- function(spec, cols, call) {
  missing_cols <- purrr::keep(spec$props$required, \(a) rlang::quo_is_null(cols[[a]]))
  if (length(missing_cols) > 0) {
    cli::cli_abort("{.arg measure} = {.val {spec$measure}} requires: {.arg {missing_cols}}.", call = call)
  }

  if (spec$model_type == "bc_jung" && rlang::quo_is_null(cols$rob_var)) {
    cli::cli_abort("{.code model_type = \"bc_jung\"} requires {.arg rob_var} (low / unclear / high risk of bias).", call = call)
  }

  if (spec$stage == "one_stage") {
    if (!rlang::quo_is_null(cols$design_effect)) abort_design_effect_stage(call)
    check_one_stage_likelihood(spec, call)
  }

  invisible(spec)
}

#' @export
check_layout_inputs.mod_multiarm <- function(spec, cols, call) {
  mt <- spec$model_type

  if (!spec$measure %in% multiarm_measures) {
    cli::cli_abort("{.arg arm_var} is available for {.val {multiarm_measures}}, not {.val {spec$measure}}.", call = call)
  }
  if (spec$stage == "one_stage" && spec$measure == "RR") {
    cli::cli_abort("One-stage model is not available for {.val RR}; use {.code stage = \"two_stage\"}.", call = call)
  }
  if (!mt %in% c("random_effect", "common_effect", "pet_peese")) {
    cli::cli_abort(c(
      "{.code model_type = \"{mt}\"} is not available with {.arg arm_var}.",
      "i" = "Available: {.val random_effect}, {.val common_effect} and {.val pet_peese}."), call = call)
  }
  if (is.null(spec$control)) {
    cli::cli_abort("{.arg arm_var} needs {.arg control}, the value that identifies the control arm.", call = call)
  }
  if (spec$stage == "one_stage") {
    if (!rlang::quo_is_null(cols$design_effect)) abort_design_effect_stage(call)
    check_one_stage_likelihood(spec, call)
  }

  unsupported <- c(
    if (spec$re_dist != "normal") "re_dist",
    if (!rlang::quo_is_null(cols$rob_var)) "rob_var",
    if (mt != "pet_peese" && length(spec$bias_control) > 0) "bias_control")
  if (length(unsupported) > 0) {
    cli::cli_abort("{.arg arm_var} cannot be combined with {.arg {unsupported}}.", call = call)
  }

  per_arm <- purrr::discard(per_arm_col_args, \(a) rlang::quo_is_null(cols[[a]]))
  if (length(per_arm) > 0) {
    cli::cli_abort(c(
      "{.arg arm_var} takes one row per study and arm, so {.arg {per_arm}} {?is/are} not used.",
      "i" = "Use {.arg events}, {.arg n}, {.arg mean}, {.arg sd} or {.arg exposure}."), call = call)
  }

  invisible(spec)
}

check_one_stage_likelihood <- function(spec, call) {
  lik <- spec$likelihood
  if (is.na(spec$props$likelihood) || is.na(lik) || lik != spec$props$likelihood) {
    cli::cli_abort("One-stage model is not available for {.arg measure} = {.val {spec$measure}} with {.arg likelihood} = {.val {lik}}.", call = call)
  }
}

abort_design_effect_stage <- function(call) {
  cli::cli_abort(c(
    "{.arg design_effect} is only available for {.code stage = \"two_stage\"}.",
    "i" = "Effective sample sizes are not whole numbers, so they cannot enter arm-level likelihoods."), call = call)
}

prepare_data <- function(spec, data, cols, call) UseMethod("prepare_data")

#' @export
prepare_data.mod_spec <- function(spec, data, cols, call) {
  input_data <- data
  study_var <- rlang::as_name(cols$study_var)
  year_var <- col_name(cols$year_var)
  rob_var <- col_name(cols$rob_var)

  data <- make_authors_unique(data, study_var = study_var, year_var = year_var)
  cols$study_var <- rlang::quo(study_label)

  design_adjustment <- NULL
  if (!rlang::quo_is_null(cols$design_effect)) {
    adjusted <- apply_design_effect(data, cols, cols$design_effect, call)
    data <- adjusted$data
    cols <- adjusted$cols
    design_adjustment <- adjusted$adjustment
  }

  es <- rlang::inject(compute_es(data, spec$measure, !!!cols[wide_col_args]))

  new_mod_data(
    data = data,
    es = es,
    cols = cols,
    S = nrow(es),
    study_var = study_var,
    year_var = year_var,
    rob = if (!is.null(rob_var)) rob_code(rlang::eval_tidy(cols$rob_var, input_data)),
    rob_var = rob_var,
    mods_info = prepare_mods(spec, input_data, nrow(es)),
    bias_mods_info = prepare_bias_mods(spec, input_data),
    design_adjustment = design_adjustment,
    input_data = input_data)
}

#' @export
prepare_data.mod_multiarm <- function(spec, data, cols, call) {
  setup <- multiarm_setup(
    data, spec$measure,
    study = cols$study_var, year = cols$year_var, arm = cols$arm_var, control = spec$control,
    events = cols$events, n = cols$n, mean = cols$mean, sd = cols$sd, exposure = cols$exposure,
    design_effect = cols$design_effect, call = call)
  S <- dplyr::n_distinct(setup$contrasts$study_id)

  new_mod_data(
    data = setup$contrasts,
    es = setup$es,
    cols = cols,
    S = S,
    arms = setup$arms,
    V = setup$V,
    study_var = setup$study_var,
    year_var = setup$year_var,
    rob = NULL,
    rob_var = NULL,
    mods_info = prepare_mods(spec, data[setup$contrasts$.input_row, , drop = FALSE], S),
    bias_mods_info = NULL,
    design_adjustment = setup$design_adjustment,
    input_data = data)
}

new_mod_data <- function(...) structure(list(...), class = "mod_data")

col_name <- function(q) if (rlang::quo_is_null(q)) NULL else rlang::as_name(q)

prepare_mods <- function(spec, data, S) {
  if (!spec$has_mods) return(NULL)
  mods_info <- build_mods(spec$mods, data, spec$scale_mods)
  K <- ncol(mods_info$X)
  if (S / K < 10) {
    cli::cli_warn("Fewer than 10 studies per moderator coefficient ({S} studies, {K} coefficients); estimates may be unstable.")
  }
  mods_info
}

prepare_bias_mods <- function(spec, data) {
  if (spec$model_type != "bc_verde" || is.null(spec$bias_control$mods)) return(NULL)
  build_mods(spec$bias_control$mods, data, TRUE)
}

resolve_spec <- function(spec, data) {
  spec$bias <- resolve_bias_control(spec$model_type, spec$bias_control, spec$benefit, rob = data$rob, se = data$es$sei)

  if (is_bias_model(spec$model_type) && data$S < 10) {
    cli::cli_warn("Only {data$S} studies; bias parameters will be weakly identified and driven by their priors.")
  }
  if (spec$stage == "one_stage" && is.null(spec$priors$gamma)) {
    spec$priors$gamma <- default_gamma_prior(spec, data)
  }
  if (spec$small_sample == "t_approx") {
    spec$priors$mu <- t_approx_mu_prior(spec$priors$mu, data$S)
  }

  spec
}

default_gamma_prior <- function(spec, data) UseMethod("default_gamma_prior")

#' @export
default_gamma_prior.mod_spec <- function(spec, data) {
  if (spec$likelihood != "gaussian") return("normal(0, 2)")
  gaussian_gamma_prior(
    rlang::eval_tidy(data$cols$mean_ctrl, data$data),
    rlang::eval_tidy(data$cols$sd_ctrl, data$data))
}

#' @export
default_gamma_prior.mod_multiarm <- function(spec, data) {
  if (spec$likelihood != "gaussian") return("normal(0, 2)")
  ctrl <- dplyr::filter(data$arms, is_control)
  gaussian_gamma_prior(ctrl$mean, ctrl$sd)
}

gaussian_gamma_prior <- function(means, sds) {
  loc <- round(mean(means, na.rm = TRUE), 2)
  scl <- round(2.5 * max(stats::sd(means, na.rm = TRUE), stats::median(sds, na.rm = TRUE), na.rm = TRUE), 2)
  as.character(glue::glue("normal({loc}, {scl})"))
}

t_approx_mu_prior <- function(mu_prior, S, call = rlang::caller_env()) {
  if (!grepl("^\\s*normal\\(", mu_prior)) {
    cli::cli_abort("{.code small_sample = \"t_approx\"} requires a {.code normal(loc, scale)} {.arg mu_prior}.", call = call)
  }
  mu_args <- stringr::str_extract(mu_prior, "\\(.*\\)") |> stringr::str_remove_all("[()\\s]")
  as.character(glue::glue("student_t({S - 1}, {mu_args})"))
}
