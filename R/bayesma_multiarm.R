# ---- Multi-arm models --------------------------------------------------------
# Called from bayesma() when `arm_var` is given. The fit has the same structure
# as any bayesma() fit, with one row of `data`, `es` and `forest_df` per
# intervention-vs-control contrast.
#
#   theta_sj = mu + x_sj' beta + tau * sqrt(0.5) * (z_s + z_sj)
#
# so Var(theta_sj) = tau^2 and Cor(theta_sj, theta_sj') = 0.5 within a study.
#
# Two-stage: y_s ~ MVN(theta_s, V_s), where contrasts that share a control arm
#   have that arm's variance as their covariance.
# One-stage: arm-level likelihood with a baseline gamma_s for each study.

multiarm_measures <- c("OR", "RR", "IRR", "MD")

check_arm_inputs <- function(stage,
                             model_type,
                             re_dist,
                             bias_control,
                             control,
                             measure,
                             rob_var,
                             per_arm_cols,
                             call = rlang::caller_env()) {

  if (!measure %in% multiarm_measures) {
    cli::cli_abort("{.arg arm_var} is available for {.val {multiarm_measures}}, not {.val {measure}}.", call = call)
  }
  if (stage == "one_stage" && measure == "RR") {
    cli::cli_abort("One-stage model is not available for {.val RR}; use {.code stage = \"two_stage\"}.", call = call)
  }
  if (!model_type %in% c("random_effect", "common_effect", "pet_peese")) {
    cli::cli_abort(c(
      "{.code model_type = \"{model_type}\"} is not available with {.arg arm_var}.",
      "i" = "Available: {.val random_effect}, {.val common_effect} and {.val pet_peese}."), call = call)
  }
  if (is.null(control)) {
    cli::cli_abort("{.arg arm_var} needs {.arg control}, the value that identifies the control arm.", call = call)
  }

  unsupported <- c(
    if (re_dist != "normal") "re_dist",
    if (!rlang::quo_is_null(rob_var)) "rob_var",
    if (model_type != "pet_peese" && length(bias_control) > 0) "bias_control")
  if (length(unsupported) > 0) {
    cli::cli_abort("{.arg arm_var} cannot be combined with {.arg {unsupported}}.", call = call)
  }

  per_arm <- names(purrr::discard(per_arm_cols, rlang::quo_is_null))
  if (length(per_arm) > 0) {
    cli::cli_abort(c(
      "{.arg arm_var} takes one row per study and arm, so {.arg {per_arm}} {?is/are} not used.",
      "i" = "Use {.arg events}, {.arg n}, {.arg mean}, {.arg sd} or {.arg exposure}."), call = call)
  }

  invisible(stage)
}

# Long arm-level data -> contrasts, effect sizes and within-study covariance
multiarm_setup <- function(data,
                           measure,
                           study,
                           year,
                           arm,
                           control,
                           events,
                           n,
                           mean,
                           sd,
                           exposure,
                           design_effect,
                           call = rlang::caller_env()) {

  study_nm <- rlang::as_name(study)
  year_nm <- if (rlang::quo_is_null(year)) NULL else rlang::as_name(year)

  design_adjustment <- NULL
  if (!rlang::quo_is_null(design_effect)) {
    adjusted <- apply_arm_design_effect(data, study, arm, list(events = events, n = n, exposure = exposure), design_effect, call)
    data <- adjusted$data
    events <- adjusted$cols$events
    n <- adjusted$cols$n
    exposure <- adjusted$cols$exposure
    design_adjustment <- adjusted$adjustment
  }

  arms <- multi_arm_data(
    data, measure,
    study = study, arm = arm, control = control,
    outcome = rlang::quo(NULL), time = rlang::quo(NULL),
    events = events, n = n, mean = mean, sd = sd, exposure = exposure) |>
    dplyr::arrange(study_id, !is_control, arm_id)

  control_arms <- dplyr::summarise(arms, n_control = sum(is_control), .by = study_id)
  if (any(control_arms$n_control != 1)) {
    cli::cli_abort("Each study needs one control arm.", call = call)
  }

  contrasts <- multiarm_contrasts(arms, data, study, year, year_nm, call)
  within_study <- multi_contrasts(arms, matrix(1, 1, 1), measure)

  list(
    arms = arms,
    contrasts = contrasts,
    es = tibble::tibble(
      study_label = contrasts$study_label,
      yi = within_study$y,
      sei = sqrt(diag(attr(within_study, "V")))),
    V = attr(within_study, "V"),
    study_var = study_nm,
    year_var = year_nm,
    design_adjustment = design_adjustment)
}

apply_arm_design_effect <- function(data, study, arm, count_cols, design_effect, call) {

  labels <- as.character(rlang::eval_tidy(study, data))
  deff <- validate_design_effect(rlang::eval_tidy(design_effect, data), labels, call)

  by_study <- dplyr::distinct(tibble::tibble(study = labels, deff = deff))
  if (anyDuplicated(by_study$study)) {
    cli::cli_abort("{.arg design_effect} must have one value per study.", call = call)
  }

  given <- purrr::discard(count_cols, rlang::quo_is_null)
  observed <- purrr::map(given, \(q) rlang::eval_tidy(q, data))
  effective <- purrr::map(observed, \(x) x / deff)

  eff_names <- paste0(".eff_", names(given))
  data[eff_names] <- effective
  count_cols[names(given)] <- purrr::map(eff_names, \(nm) rlang::new_quosure(rlang::sym(nm)))

  if ("n" %in% names(effective) && any(effective$n <= 1)) {
    too_small <- unique(labels[effective$n <= 1])
    cli::cli_abort(c(
      "The effective sample size is 1 or less in an arm of {length(too_small)} stud{?y/ies}: {.val {too_small}}.",
      "i" = "Check {.arg design_effect} and the arm sizes."), call = call)
  }

  list(
    data = data,
    cols = count_cols,
    adjustment = tibble::tibble(
      study = labels,
      arm = as.character(rlang::eval_tidy(arm, data)),
      design_effect = deff,
      !!!observed,
      !!!rlang::set_names(effective, paste0(names(given), "_eff"))))
}

fit_multiarm <- function(data,
                         measure,
                         model_type,
                         stage,
                         props,
                         study,
                         year,
                         arm,
                         control,
                         events,
                         n,
                         mean,
                         sd,
                         exposure,
                         design_effect,
                         mods,
                         scale_mods,
                         beta_prior,
                         small_sample,
                         phi_prior,
                         bias_control,
                         mu_prior,
                         tau_prior,
                         gamma_prior,
                         w_prior,
                         lambda_prior,
                         nu_prior,
                         alpha_prior,
                         benefit,
                         prob_delta,
                         rope_level,
                         call,
                         input_data,
                         ...) {

  if (stage == "one_stage" && !rlang::quo_is_null(design_effect)) {
    cli::cli_abort(c(
      "{.arg design_effect} is only available for {.code stage = \"two_stage\"}.",
      "i" = "Effective sample sizes are not whole numbers, so they cannot enter arm-level likelihoods."))
  }

  setup <- multiarm_setup(data, measure, study, year, arm, control, events, n, mean, sd, exposure, design_effect)
  arms <- setup$arms
  contrasts <- setup$contrasts
  likelihood <- if (stage == "one_stage") props$likelihood

  stan_data <- multiarm_stan_data(arms, contrasts, setup$es, setup$V, stage, likelihood)

  mods_info <- if (!is.null(mods)) {
    build_mods(mods, input_data[contrasts$.input_row, , drop = FALSE], scale_mods)
  }
  if (!is.null(mods_info)) {
    stan_data <- c(stan_data, list(K = ncol(mods_info$X), X = mods_info$X))
    if (stan_data$S / ncol(mods_info$X) < 10) {
      cli::cli_warn("Fewer than 10 studies per moderator coefficient ({stan_data$S} studies, {ncol(mods_info$X)} coefficients); estimates may be unstable.")
    }
  }

  if (stage == "one_stage" && is.null(gamma_prior)) {
    gamma_prior <- if (likelihood == "gaussian") {
      ctrl <- dplyr::filter(arms, is_control)
      loc <- round(base::mean(ctrl$mean), 2)
      scale <- round(2.5 * max(stats::sd(ctrl$mean), stats::median(ctrl$sd), na.rm = TRUE), 2)
      as.character(glue::glue("normal({loc}, {scale})"))
    } else {
      "normal(0, 2)"
    }
  }

  if (small_sample == "t_approx") mu_prior <- t_approx_mu_prior(mu_prior, stan_data$S)

  bias <- resolve_bias_control(model_type, bias_control, benefit, se = stan_data$se)
  code_for <- \(model, slope_prior, has_mods) {
    multiarm_stan_code(stage, likelihood, model, mu_prior, tau_prior, gamma_prior,
                       small_sample, phi_prior, has_mods, slope_prior)
  }

  pet_peese <- NULL
  if (model_type == "pet_peese") {
    pp <- fit_pet_peese(stan_data, bias, mu_prior, tau_prior, "normal", nu_prior, alpha_prior,
                        w_prior, lambda_prior, ...,
                        .code_for = \(slope_prior) code_for("random_effect", slope_prior, TRUE))
    fit <- pp$fit
    code <- pp$code
    stan_data <- pp$stan_data
    pet_peese <- pp$info
  } else {
    code <- code_for(model_type, beta_prior, !is.null(mods_info))
    fit <- fit_stan(code, stan_data, ...)
  }

  re <- has_re(model_type)
  meta <- list(
    measure = measure,
    measure_props = props,
    model_type = model_type,
    stage = stage,
    likelihood = likelihood,
    study_var = setup$study_var,
    year_var = setup$year_var,
    arm_var = rlang::as_name(arm),
    control = control,
    multi_arm = TRUE,
    n_contrasts = nrow(contrasts),
    study_labels = contrasts$study_label,
    arm_labels = paste0(arms$study, " [", arms$arm, "]"),
    mu_prior = mu_prior,
    tau_prior = if (re) tau_prior,
    re_dist = "normal",
    small_sample = small_sample,
    phi_prior = if (small_sample == "hksj") phi_prior,
    mods_info = mods_info,
    beta_prior = if (!is.null(mods_info)) beta_prior,
    gamma_prior = if (stage == "one_stage") gamma_prior,
    bias = bias,
    pet_peese = pet_peese,
    design_adjustment = setup$design_adjustment)

  bias_vars <- bias_vars_tbl(model_type, meta)

  structure(
    list(
      fit = fit,
      summary = summarise_fit(fit, measure, model_type, benefit, prob_delta, rope_level, mods_info,
                              bias_vars = bias_vars),
      forest_df = build_forest_df(fit, setup$es, contrasts, measure, model_type,
                                  study_var = setup$study_var, year_var = setup$year_var),
      draws = build_draws(fit, contrasts, measure, model_type,
                          study_var = setup$study_var, year_var = setup$year_var,
                          mods_info = mods_info, bias_vars = bias_vars),
      es = setup$es,
      data = contrasts,
      stan_data = stan_data,
      stan_code = code,
      input_data = input_data,
      call = call,
      meta = meta),
    class = c(if (!is.null(mods_info)) "bayesma_mreg", if (model_type == "pet_peese") "bayesma_bias", "bayesma"))
}

# One row per intervention arm, with the columns of its comparison with control
multiarm_contrasts <- function(arms, data, study, year, year_nm, call) {

  arm_columns <- intersect(c("events", "n", "mean", "sd", "exposure"), names(arms))
  wide_names <- c(events = "event", n = "n", mean = "mean", sd = "sd", exposure = "time")

  select_arm <- \(rows, suffix) {
    rows |>
      dplyr::select(study, arm, study_id, arm_id, .input_row, dplyr::all_of(arm_columns)) |>
      dplyr::rename_with(\(x) paste0(wide_names[x], "_", suffix), dplyr::all_of(arm_columns))
  }

  ctrl <- arms |>
    dplyr::filter(is_control) |>
    select_arm("ctrl") |>
    dplyr::select(-arm, -study, -arm_id, -.input_row)

  contrasts <- arms |>
    dplyr::filter(!is_control) |>
    select_arm("int") |>
    dplyr::inner_join(ctrl, by = dplyr::join_by(study_id), relationship = "many-to-one") |>
    dplyr::arrange(study_id, arm_id) |>
    dplyr::mutate(several_arms = dplyr::n() > 1, .by = study_id)

  arm_suffix <- dplyr::if_else(contrasts$several_arms, paste0(": ", contrasts$arm), "")

  if (!is.null(year_nm)) {
    years <- dplyr::distinct(tibble::tibble(
      study = as.character(rlang::eval_tidy(study, data)),
      !!year_nm := rlang::eval_tidy(year, data)))
    if (anyDuplicated(years$study)) {
      cli::cli_abort("Each study in {.arg study_var} needs one value of {.arg year_var}.", call = call)
    }
    contrasts <- dplyr::left_join(contrasts, years, by = dplyr::join_by(study))
  }

  year_text <- if (!is.null(year_nm)) paste0(" (", contrasts[[year_nm]], ")") else ""

  contrasts |>
    dplyr::mutate(
      Author_original = paste0(study, arm_suffix),
      study_label = paste0(study, year_text, arm_suffix)) |>
    dplyr::select(-several_arms)
}

multiarm_stan_data <- function(arms, contrasts, es, V, stage, likelihood) {

  by_contrast <- contrasts |>
    dplyr::mutate(row = dplyr::row_number()) |>
    dplyr::summarise(start = min(row), len = dplyr::n(), .by = study_id)

  common <- list(
    S = nrow(by_contrast),
    C = nrow(contrasts),
    contrast_study = as.array(contrasts$study_id),
    start = as.array(by_contrast$start),
    len = as.array(by_contrast$len))

  if (stage == "two_stage") {
    return(c(common, list(y = as.array(es$yi), se = as.array(es$sei), V = V)))
  }

  contrast_index <- contrasts |>
    dplyr::mutate(cidx = dplyr::row_number()) |>
    dplyr::select(study_id, arm_id, cidx)

  rows <- arms |>
    dplyr::left_join(contrast_index, by = dplyr::join_by(study_id, arm_id)) |>
    dplyr::mutate(row = dplyr::row_number())

  by_arm <- dplyr::summarise(rows, arm_start = min(row), arm_len = dplyr::n(), .by = study_id)
  ctrl <- dplyr::filter(rows, is_control)

  outcome <- switch(
    likelihood,
    gaussian = list(y = rows$mean, se = rows$sd / sqrt(rows$n)),
    binomial = list(events = as.integer(rows$events), n = as.integer(rows$n)),
    poisson = list(events = as.integer(rows$events), exposure = rows$exposure))

  baseline <- switch(
    likelihood,
    gaussian = list(gamma_offset = ctrl$mean, gamma_multiplier = ctrl$sd / sqrt(ctrl$n)),
    binomial = list(
      gamma_offset = stats::qlogis((ctrl$events + 0.5) / (ctrl$n + 1)),
      gamma_multiplier = sqrt(1 / (ctrl$events + 0.5) + 1 / (ctrl$n - ctrl$events + 0.5))),
    poisson = list(
      gamma_offset = log((ctrl$events + 0.5) / ctrl$exposure),
      gamma_multiplier = 1 / sqrt(ctrl$events + 0.5)))

  c(
    common,
    list(
      N = nrow(rows),
      study = rows$study_id,
      treat = as.integer(!rows$is_control),
      cidx = dplyr::coalesce(rows$cidx, 0L),
      arm_start = as.array(by_arm$arm_start),
      arm_len = as.array(by_arm$arm_len)),
    outcome,
    purrr::map(baseline, as.array))
}

multiarm_stan_code <- function(stage,
                               likelihood,
                               model_type,
                               mu_prior,
                               tau_prior,
                               gamma_prior,
                               small_sample,
                               phi_prior,
                               has_mods,
                               beta_prior) {

  re <- has_re(model_type)
  one_stage <- stage == "one_stage"
  hksj <- small_sample == "hksj"

  outcome_data <- if (one_stage) {
    switch(
      likelihood,
      gaussian = c("vector[N] y;", "vector<lower=0>[N] se;"),
      binomial = c("array[N] int<lower=0> events;", "array[N] int<lower=1> n;"),
      poisson = c("array[N] int<lower=0> events;", "vector<lower=0>[N] exposure;"))
  } else {
    c("vector[C] y;",
      "vector<lower=0>[C] se;",
      "matrix[C, C] V;                       // block-diagonal within-study covariance")
  }

  transformed_data <- if (one_stage) {
    if (likelihood == "poisson") "vector[N] log_exposure = log(exposure);"
  } else {
    c("matrix[C, C] L_V = rep_matrix(0, C, C);",
      "for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      "  L_V[a:b, a:b] = cholesky_decompose(V[a:b, a:b]);",
      "}")
  }

  fixed_part <- if (has_mods) "mu + X * beta" else "rep_vector(mu, C)"
  theta <- if (re) {
    paste0(fixed_part, " + tau * sqrt(0.5) * (z_study[contrast_study] + z_contrast)")
  } else {
    fixed_part
  }

  two_stage_density <- \(fn, ending) {
    if (hksj) {
      glue::glue("multi_student_t_cholesky{fn}(S - 1, theta[a:b], phi * L_V[a:b, a:b]){ending}")
    } else {
      glue::glue("multi_normal_cholesky{fn}(theta[a:b], L_V[a:b, a:b]){ending}")
    }
  }

  likelihood_lines <- if (one_stage) {
    switch(
      likelihood,
      gaussian = "y ~ normal(eta, se);",
      binomial = "events ~ binomial_logit(n, eta);",
      poisson = "events ~ poisson_log(log_exposure + eta);")
  } else {
    c("for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      paste0("  y[a:b] ~ ", two_stage_density("", ";")),
      "}")
  }

  y_rep <- if (one_stage) {
    switch(
      likelihood,
      gaussian = "vector[N] y_rep = to_vector(normal_rng(eta, se));",
      binomial = "array[N] int y_rep = binomial_rng(n, inv_logit(eta));",
      poisson = "array[N] int y_rep = poisson_log_rng(log_exposure + eta);")
  } else {
    "vector[C] y_rep;"
  }

  log_lik_lines <- if (one_stage) {
    density <- switch(
      likelihood,
      gaussian = "normal_lpdf(y[a:b] | eta[a:b], se[a:b])",
      binomial = "binomial_logit_lpmf(events[a:b] | n[a:b], eta[a:b])",
      poisson = "poisson_log_lpmf(events[a:b] | log_exposure[a:b] + eta[a:b])")
    c("int a = arm_start[s];",
      "int b = arm_start[s] + arm_len[s] - 1;",
      glue::glue("log_lik[s] = {density};"))
  } else {
    density <- if (hksj) {
      "multi_student_t_cholesky_lpdf(y[a:b] | S - 1, theta[a:b], phi * L_V[a:b, a:b])"
    } else {
      "multi_normal_cholesky_lpdf(y[a:b] | theta[a:b], L_V[a:b, a:b])"
    }
    c("int a = start[s];",
      "int b = start[s] + len[s] - 1;",
      glue::glue("log_lik[s] = {density};"),
      paste0("y_rep[a:b] = ", two_stage_density("_rng", ";")))
  }

  blocks <- list(
    data = c(
      "int<lower=1> S;                       // studies",
      "int<lower=1> C;                       // contrasts",
      "array[C] int<lower=1, upper=S> contrast_study;",
      "array[S] int<lower=1> start;",
      "array[S] int<lower=1> len;",
      if (has_mods) c("int<lower=1> K;", "matrix[C, K] X;"),
      if (one_stage) c(
        "int<lower=1> N;                       // arm-level rows",
        "array[N] int<lower=1, upper=S> study;",
        "array[N] int<lower=0, upper=1> treat;",
        "array[N] int<lower=0, upper=C> cidx;  // contrast of each row (0 = control)",
        "array[S] int<lower=1> arm_start;",
        "array[S] int<lower=1> arm_len;",
        "vector[S] gamma_offset;",
        "vector<lower=0>[S] gamma_multiplier;"),
      outcome_data),
    `transformed data` = transformed_data,
    parameters = c(
      "real mu;",
      if (has_mods) "vector[K] beta;",
      if (re) c("real<lower=0> tau;", "vector[S] z_study;", "vector[C] z_contrast;"),
      if (hksj) "real<lower=0> phi;",
      if (one_stage) "vector<offset=gamma_offset, multiplier=gamma_multiplier>[S] gamma;"),
    `transformed parameters` = c(
      glue::glue("vector[C] theta = {theta};"),
      if (one_stage) c(
        "vector[N] eta = gamma[study];",
        "for (r in 1:N) {",
        "  if (cidx[r] > 0) eta[r] += theta[cidx[r]];",
        "}")),
    model = c(
      glue::glue("mu ~ {mu_prior};"),
      if (has_mods) glue::glue("beta ~ {beta_prior};"),
      if (re) c(
        glue::glue("tau ~ {tau_prior};"),
        "z_study ~ std_normal();",
        "z_contrast ~ std_normal();"),
      if (hksj) glue::glue("phi ~ {phi_prior};"),
      if (one_stage) glue::glue("gamma ~ {gamma_prior};"),
      likelihood_lines),
    `generated quantities` = c(
      if (re) "real theta_new = mu + tau * normal_rng(0, 1);",
      y_rep,
      "vector[S] log_lik;",
      "for (s in 1:S) {",
      paste0("  ", log_lik_lines),
      "}"))

  blocks |>
    purrr::compact() |>
    purrr::imap_chr(\(lines, name) paste0(name, " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}
