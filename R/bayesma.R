#' Fit a Bayesian meta-analysis
#'
#' Fits a common-effect, random-effects or small-study-bias meta-analysis model
#' in Stan via 'cmdstanr'. Study data are supplied in wide format (one row per
#' study, columns for each arm) and effect sizes are computed internally. With
#' `arm_var`, data have one row per study and arm, for multi-arm trials.
#'
#' @details
#' ## Multi-arm trials (`arm_var`)
#' With `arm_var`, the data have one row per study and arm. Each intervention arm
#' gives one contrast with the control arm, and the contrasts of a study have
#' random effects correlated 0.5. Two-stage models account for the shared control
#' arm through the within-study covariance; one-stage models use an arm-level
#' likelihood with a baseline for each study. It is available for OR, RR
#' (two-stage only), IRR and MD. It can be combined with `mods` (values come from
#' the intervention arm's row), `small_sample` and `design_effect` (one value per
#' study), and with `model_type` = `"random_effect"`, `"common_effect"` or
#' `"pet_peese"`.
#'
#' ## Models (`model_type`)
#' * `"random_effect"` (default) and `"common_effect"`.
#' * `"pet_peese"`: Bayesian PET-PEESE (Stanley & Doucouliagos, 2014).
#' * `"bc_verde"`: bias-corrected two-component mixture (Verde, 2021).
#' * `"bc_jung"`: bias-adjusted model driven by risk-of-bias ratings (Jung &
#'   Aloe, 2026); requires `rob_var`.
#' * `"copas"`: robust Bayesian Copas selection model (Bai et al., 2021).
#' * `"selection"`: step-function selection model (Vevea & Hedges, 1995).
#' * `"mixture"`: meta-analytic mixture model (Maier, 2025), optionally with
#'   selection.
#' * `"outlier"`: outlier mixture with a typical and an inflated-variance
#'   population.
#'
#' All bias models are two-stage only and cannot be combined with `mods` or
#' `small_sample`.
#'
#' ## `bias_control`
#' A named list of settings for the bias models. Unknown names give an error
#' listing the available settings. The main ones are:
#' * `pet_peese`: `method` (`"conditional"`, `"pet"`, `"peese"`), `threshold`,
#'   `pet_prior`, `peese_prior`.
#' * `bc_verde` / `bc_jung`: `direction` (`"positive"` / `"negative"`; defaults
#'   to the direction that exaggerates benefit), `mu_beta_prior`, `pi_prior`,
#'   `K` (scepticism used to elicit `pi_prior`; see [elicit_bias_prior()]), `nu`
#'   (fixed number or Stan prior); `bc_verde` also takes `mods` (a one-sided
#'   formula for the probability of bias) and `alpha_prior`; `bc_jung` takes
#'   `p_unclear`.
#' * `copas`: `gamma0_range`, `gamma1_max`, `gamma0_prior`, `gamma1_prior`,
#'   `rho_prior`.
#' * `selection` / `mixture` / `outlier`: `steps` (p-value cut-points), `sides`
#'   (`"one"` / `"two"`), `omega` (`"monotone"` / `"free"`), `direction`;
#'   `mixture` also takes `components`, `selection`, `gap_prior`, `gap_min`,
#'   `dirichlet_alpha`; `outlier` takes `pi_prior`, `delta_prior`, `selection`.
#'
#' ## Difference in medians (`measure = "MedD"`)
#' Each study's difference in medians (intervention minus control) and its
#' standard error are estimated by quantile estimation (McGrath et al., 2020)
#' with [metamedian::metamedian()], then pooled by the two-stage model. Each arm
#' of each study needs `n` and one of: minimum, median and maximum; first
#' quartile, median and third quartile; all five; or mean and SD. Studies can
#' report different summaries. The effect is on the raw scale of the outcome, so
#' set `mu_prior` and `tau_prior` to suit its units. Requires the 'metamedian'
#' package.
#'
#' ## Priors
#' Priors are Stan sampling statements without the `~`, e.g. `"normal(0, 1)"`
#' or `"student_t(3, 0, 0.5)"`. Ratio measures (OR, RR, IRR) are modelled on the
#' log scale, so `mu_prior` and `tau_prior` apply to the log effect.
#'
#' @param data A data frame with one row per study.
#' @param measure Effect measure: `"OR"`, `"RR"`, `"IRR"`, `"MD"`, `"SMD"` or
#'   `"MedD"` (difference in medians; two-stage only, see Details).
#' @param model_type Model to fit. See Details.
#' @param stage `"two_stage"` (default) models study effect sizes and their
#'   standard errors; `"one_stage"` models arm-level data with an exact
#'   likelihood (binomial for OR, Poisson for IRR, normal for MD).
#' @param likelihood One-stage likelihood. `NULL` (default) picks the one that
#'   matches `measure`; ignored for two-stage models.
#' @param study_var <[`data-masked`][rlang::args_data_masking]> Column holding the
#'   study label (usually the first author).
#' @param year_var <[`data-masked`][rlang::args_data_masking]> Optional column
#'   holding the publication year, used to build unique study labels.
#' @param mu_prior Prior for the pooled effect.
#' @param tau_prior Prior for the between-study SD (truncated at zero).
#' @param gamma_prior One-stage only: prior for the study baselines. `NULL`
#'   picks a weakly informative default from the data.
#' @param re_dist Distribution of the random effects: `"normal"`,
#'   `"student_t"`, `"skew_normal"` or `"two_cluster"`. Used by
#'   `"random_effect"`, `"pet_peese"` and `"copas"` models.
#' @param nu_prior Prior for the degrees of freedom when
#'   `re_dist = "student_t"`.
#' @param alpha_prior Prior for the skewness when `re_dist = "skew_normal"`.
#' @param w_prior,lambda_prior Priors for the mixing weight and cluster
#'   separation when `re_dist = "two_cluster"`.
#' @param small_sample Small-sample adjustment for two-stage random-effects
#'   models: `"none"`, `"hksj"` (Hartung-Knapp-Sidik-Jonkman-type scaling of the
#'   standard errors) or `"t_approx"` (Student-t prior on `mu` with \eqn{S - 1}
#'   degrees of freedom; needs a `normal()` `mu_prior`).
#' @param phi_prior Prior for the HKSJ scale factor when
#'   `small_sample = "hksj"`.
#' @param mods Optional one-sided formula of study-level moderators, e.g.
#'   `~ dose + risk_of_bias`. Fits a meta-regression; [bayesma_mreg()] is the preferred interface.
#' @param beta_prior Prior for the moderator coefficients.
#' @param scale_mods If `TRUE` (default), continuous moderators are centred and
#'   scaled to unit SD before fitting; binary columns are left as 0/1.
#' @param benefit Whether `"lower"` (default) or `"higher"` values of the
#'   measure favour the intervention. Sets the direction of `Pr(Benefit)` and
#'   the default bias direction.
#' @param prob_delta Optional threshold on the natural scale of `measure`; adds
#'   `Pr(Benefit > delta)` to the summary.
#' @param rope_level Optional `c(lower, upper)` region of practical equivalence
#'   on the natural scale of `measure`.
#' @param bias_control Named list of settings for the bias models. See Details.
#' @param rob_var <[`data-masked`][rlang::args_data_masking]> Optional column of
#'   overall risk-of-bias ratings (low / unclear / high, or RoB 2 / ROBINS-I
#'   wording). Required for `model_type = "bc_jung"`.
#' @param design_effect <[`data-masked`][rlang::args_data_masking]> Optional
#'   design effect of each study: a column, a single number, or a call to
#'   [design_effect()]. Each study's events, sample sizes and person-time are
#'   divided by it before the effect sizes are computed; means, SDs, medians and
#'   other summaries are unchanged. Two-stage models only. The observed and
#'   effective sizes are stored in `fit$meta$design_adjustment`. Use 1 for
#'   individually randomised parallel trials.
#' @param event_ctrl,event_int,n_ctrl,n_int <[`data-masked`][rlang::args_data_masking]>
#'   Events and sample sizes per arm, for `"OR"` and `"RR"`.
#' @param mean_ctrl,mean_int,sd_ctrl,sd_int <[`data-masked`][rlang::args_data_masking]>
#'   Means and SDs per arm, for `"MD"` and `"SMD"` (with `n_ctrl` and `n_int`).
#'   Optional for `"MedD"`, for studies that report a mean and SD.
#' @param time_ctrl,time_int <[`data-masked`][rlang::args_data_masking]>
#'   Person-time per arm, for `"IRR"` (with `event_ctrl` and `event_int`).
#' @param median_ctrl,median_int,q1_ctrl,q1_int,q3_ctrl,q3_int,min_ctrl,min_int,max_ctrl,max_int <[`data-masked`][rlang::args_data_masking]>
#'   Median, first and third quartiles, minimum and maximum per arm, for
#'   `"MedD"` (with `n_ctrl` and `n_int`). See Details.
#' @param arm_var <[`data-masked`][rlang::args_data_masking]> Column holding the
#'   arm label, for data with one row per study and arm. Trials can then have
#'   several intervention arms that share a control arm. Use `control` and the
#'   arm-level columns below in place of `event_ctrl`, `n_int` and the other
#'   per-arm columns. See Details.
#' @param control Value of `arm_var` that identifies the control arm.
#' @param events,n,mean,sd,exposure <[`data-masked`][rlang::args_data_masking]>
#'   Arm-level data used with `arm_var`: `events` and `n` for OR and RR, `events`
#'   and `exposure` for IRR, `mean`, `sd` and `n` for MD.
#' @param ... Passed to the `$sample()` method of a [cmdstanr::CmdStanModel],
#'   e.g. `chains`, `iter_sampling`, `adapt_delta`, `seed`.
#'
#' @returns An object of class `bayesma` (plus `bayesma_mreg` for
#'   meta-regressions and `bayesma_bias` for bias models): a list holding the
#'   `cmdstanr` fit (`fit`), posterior summaries (`summary`), study-level and
#'   pooled draws (`draws`), the forest-plot data (`forest_df`), computed effect
#'   sizes (`es`), the Stan data and code, and model metadata (`meta`).
#'
#' @seealso [bayesma_table()], [diagnostics()], [compare_models()],
#'   [check_re_dist()], [refit_bayesma()].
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
#' fit
#'
#' # Student-t random effects with a sceptical prior on tau
#' fit_t <- refit_bayesma(fit, re_dist = "student_t", tau_prior = "normal(0, 0.3)")
#'
#' # Robust Bayesian Copas selection model
#' fit_copas <- refit_bayesma(fit, model_type = "copas")
#' }
#' @export
bayesma <- function(data,
                    measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
                    model_type = c("random_effect", "common_effect", "pet_peese",
                                   "bc_verde", "bc_jung", "copas", "selection", "mixture", "outlier"),
                    stage = c("two_stage", "one_stage"),
                    likelihood = NULL,
                    study_var,
                    year_var = NULL,
                    mu_prior = "normal(0, 1)",
                    tau_prior = "normal(0, 0.5)",
                    gamma_prior = NULL,
                    re_dist = c("normal", "student_t", "skew_normal", "two_cluster"),
                    nu_prior = "gamma(2, 0.1)",
                    alpha_prior = "normal(0, 2)",
                    w_prior = "beta(2, 2)",
                    lambda_prior = "beta(1, 2)",
                    small_sample = c("none", "hksj", "t_approx"),
                    phi_prior = "student_t(3, 0, 1)",
                    mods = NULL,
                    beta_prior = "normal(0, 1)",
                    scale_mods = TRUE,
                    benefit = c("lower", "higher"),
                    prob_delta = NULL,
                    rope_level = NULL,
                    bias_control = list(),
                    rob_var = NULL,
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
                    max_int = NULL,
                    design_effect = NULL,
                    arm_var = NULL,
                    control = NULL,
                    events = NULL,
                    n = NULL,
                    mean = NULL,
                    sd = NULL,
                    exposure = NULL,
                    ...) {

  arm_q <- rlang::enquo(arm_var)
  has_arms <- !rlang::quo_is_null(arm_q)

  measure <- rlang::arg_match(measure)
  model_type <- rlang::arg_match(model_type)
  stage <- rlang::arg_match(stage)
  benefit <- rlang::arg_match(benefit)
  re_dist <- rlang::arg_match(re_dist)
  small_sample <- rlang::arg_match(small_sample)
  bias_model <- model_type %in% bias_model_types

  if (!has_z(model_type) && re_dist != "normal") {
    if (model_type != "common_effect") {
      cli::cli_warn("{.arg re_dist} is not used by {.val {model_type}}; using {.val normal}.")
    }
    re_dist <- "normal"
  }
  if (small_sample != "none" && stage == "one_stage") {
    cli::cli_abort("{.arg small_sample} = {.val {small_sample}} is only available for {.code stage = \"two_stage\"}.")
  }
  if (bias_model) {
    if (stage != "two_stage") {
      cli::cli_abort("{.code model_type = \"{model_type}\"} is only available for {.code stage = \"two_stage\"}.")
    }
    if (small_sample != "none") {
      cli::cli_abort("{.arg small_sample} is not available for {.code model_type = \"{model_type}\"}.")
    }
    if (!is.null(mods)) {
      cli::cli_abort(c(
        "{.arg mods} is not available for {.code model_type = \"{model_type}\"}.",
        "i" = if (model_type == "bc_verde") "Covariates for the probability of bias go in {.code bias_control$mods}."))
    }
  }
  if (!is.list(bias_control)) cli::cli_abort("{.arg bias_control} must be a list.")

  call <- capture_refit_call(match.call(), parent.frame())
  input_data <- data
  props <- get_measure_properties(measure)

  if (has_arms) {
    check_arm_inputs(
      stage, model_type, re_dist, bias_control, control, measure, rlang::enquo(rob_var),
      list(event_ctrl = rlang::enquo(event_ctrl), event_int = rlang::enquo(event_int),
           mean_ctrl = rlang::enquo(mean_ctrl), mean_int = rlang::enquo(mean_int),
           sd_ctrl = rlang::enquo(sd_ctrl), sd_int = rlang::enquo(sd_int),
           n_ctrl = rlang::enquo(n_ctrl), n_int = rlang::enquo(n_int),
           time_ctrl = rlang::enquo(time_ctrl), time_int = rlang::enquo(time_int)))

    return(fit_multiarm(
      data, measure, model_type, stage, props,
      study = rlang::enquo(study_var), year = rlang::enquo(year_var), arm = arm_q, control = control,
      events = rlang::enquo(events), n = rlang::enquo(n), mean = rlang::enquo(mean),
      sd = rlang::enquo(sd), exposure = rlang::enquo(exposure),
      design_effect = rlang::enquo(design_effect),
      mods = mods, scale_mods = scale_mods, beta_prior = beta_prior,
      small_sample = small_sample, phi_prior = phi_prior, bias_control = bias_control,
      mu_prior = mu_prior, tau_prior = tau_prior, gamma_prior = gamma_prior,
      w_prior = w_prior, lambda_prior = lambda_prior, nu_prior = nu_prior, alpha_prior = alpha_prior,
      benefit = benefit, prob_delta = prob_delta, rope_level = rope_level,
      call = call, input_data = input_data, ...))
  }

  # ---- Column arguments ----
  cols <- list(
    study_var = rlang::enquo(study_var),
    event_ctrl = rlang::enquo(event_ctrl),
    event_int = rlang::enquo(event_int),
    mean_ctrl = rlang::enquo(mean_ctrl),
    mean_int = rlang::enquo(mean_int),
    sd_ctrl = rlang::enquo(sd_ctrl),
    sd_int = rlang::enquo(sd_int),
    n_ctrl = rlang::enquo(n_ctrl),
    n_int = rlang::enquo(n_int),
    time_ctrl = rlang::enquo(time_ctrl),
    time_int = rlang::enquo(time_int),
    median_ctrl = rlang::enquo(median_ctrl),
    median_int = rlang::enquo(median_int),
    q1_ctrl = rlang::enquo(q1_ctrl),
    q1_int = rlang::enquo(q1_int),
    q3_ctrl = rlang::enquo(q3_ctrl),
    q3_int = rlang::enquo(q3_int),
    min_ctrl = rlang::enquo(min_ctrl),
    min_int = rlang::enquo(min_int),
    max_ctrl = rlang::enquo(max_ctrl),
    max_int = rlang::enquo(max_int))

  missing_cols <- props$required |>
    purrr::keep(\(a) rlang::quo_is_null(cols[[a]]))

  if (length(missing_cols) > 0) {
    cli::cli_abort("{.arg measure} = {.val {measure}} requires: {.arg {missing_cols}}.")
  }

  # ---- Risk of bias ----
  rob_q <- rlang::enquo(rob_var)
  rob_nm <- if (rlang::quo_is_null(rob_q)) NULL else rlang::as_name(rob_q)
  rob <- if (!is.null(rob_nm)) rob_code(rlang::eval_tidy(rob_q, data))
  if (model_type == "bc_jung" && is.null(rob)) {
    cli::cli_abort("{.code model_type = \"bc_jung\"} requires {.arg rob_var} (low / unclear / high risk of bias).")
  }

  # ---- Study labels ----
  year_q <- rlang::enquo(year_var)
  author_nm <- rlang::as_name(cols$study_var)
  year_nm <- if (rlang::quo_is_null(year_q)) NULL else rlang::as_name(year_q)

  data <- make_authors_unique(data, study_var = author_nm, year_var = year_nm)
  cols$study_var <- rlang::quo(study_label)

  # ---- Design effect ----
  deff_q <- rlang::enquo(design_effect)
  design_adjustment <- NULL
  if (!rlang::quo_is_null(deff_q)) {
    if (stage == "one_stage") {
      cli::cli_abort(c(
        "{.arg design_effect} is only available for {.code stage = \"two_stage\"}.",
        "i" = "Effective sample sizes are not whole numbers, so they cannot enter arm-level likelihoods."))
    }
    adjusted <- apply_design_effect(data, cols, deff_q)
    data <- adjusted$data
    cols <- adjusted$cols
    design_adjustment <- adjusted$adjustment
  }

  # ---- Likelihood (one-stage only) ----
  if (stage == "one_stage") {
    if (is.null(likelihood)) likelihood <- props$likelihood
    if (is.na(props$likelihood) || is.na(likelihood) || likelihood != props$likelihood) {
      cli::cli_abort("One-stage model is not available for {.arg measure} = {.val {measure}} with {.arg likelihood} = {.val {likelihood}}.")
    }
  } else {
    likelihood <- NULL
  }

  # ---- Data ----
  es <- rlang::inject(compute_es(data, measure, !!!cols))
  stan_data <- rlang::inject(build_stan_data(data, measure, likelihood, stage, !!!cols))

  # ---- Bias-model settings ----
  bias <- resolve_bias_control(model_type, bias_control, benefit, rob = rob, se = stan_data$se)
  bias_mods_info <- if (model_type == "bc_verde" && !is.null(bias$mods)) build_mods(bias$mods, input_data, TRUE)
  if (bias_model && stan_data$S < 10) {
    cli::cli_warn("Only {stan_data$S} studies; bias parameters will be weakly identified and driven by their priors.")
  }

  # ---- Moderators (meta-regression) ----
  mods_info <- if (!is.null(mods)) build_mods(mods, input_data, scale_mods)
  if (!is.null(mods_info)) {
    stan_data <- c(stan_data, list(K = ncol(mods_info$X), X = mods_info$X))
    if (stan_data$S / ncol(mods_info$X) < 10) {
      cli::cli_warn("Fewer than 10 studies per moderator coefficient ({stan_data$S} studies, {ncol(mods_info$X)} coefficients); estimates may be unstable.")
    }
  }

  # Baseline (gamma) prior, Stan syntax:
  # logit/log scale for counts, outcome scale for continuous
  if (stage == "one_stage" && is.null(gamma_prior)) {
    gamma_prior <- if (likelihood == "gaussian") {
      m_c <- rlang::eval_tidy(cols$mean_ctrl, data)
      sd_c <- rlang::eval_tidy(cols$sd_ctrl, data)
      loc <- round(base::mean(m_c, na.rm = TRUE), 2)
      scl <- round(2.5 * max(stats::sd(m_c, na.rm = TRUE), stats::median(sd_c, na.rm = TRUE), na.rm = TRUE), 2)
      as.character(glue::glue("normal({loc}, {scl})"))
    } else {
      "normal(0, 2)"
    }
  }

  # t-approximation: normal(loc, scale) prior on mu -> student_t(S - 1, loc, scale)
  if (small_sample == "t_approx") mu_prior <- t_approx_mu_prior(mu_prior, stan_data$S)

  # ---- Fit ----
  pet_peese <- NULL

  if (model_type == "pet_peese") {
    pp <- fit_pet_peese(stan_data, bias, mu_prior, tau_prior, re_dist,
                        nu_prior, alpha_prior, w_prior, lambda_prior, ...)
    fit <- pp$fit
    code <- pp$code
    stan_data <- pp$stan_data
    pet_peese <- pp$info
  } else if (is_selmix(model_type)) {
    stan_data <- c(stan_data, selmix_stan_data(bias, stan_data$y, stan_data$se))
    code <- build_selmix_code(bias, mu_prior, tau_prior)
    dots <- rlang::list2(...)
    dots$init <- dots$init %||% selmix_inits(stan_data, bias)
    fit <- rlang::exec(fit_stan, code, stan_data, !!!dots)
  } else if (is_bc(model_type)) {
    stan_data <- c(stan_data, bc_stan_data(model_type, bias, rob, stan_data$S, bias_mods_info))
    code <- build_bc_code(bias, mu_prior, tau_prior, has_bias_mods = !is.null(bias_mods_info))
    fit <- fit_stan(code, stan_data, ...)
  } else {
    if (model_type == "copas") {
      stan_data <- c(stan_data, list(
        gamma0_lo = bias$gamma0_range[1],
        gamma0_hi = bias$gamma0_range[2],
        gamma1_hi = bias$gamma1_max))
    }
    code <- build_stan_code(likelihood, stage, model_type, mu_prior, tau_prior, gamma_prior,
                            re_dist, nu_prior, alpha_prior, small_sample, phi_prior,
                            has_mods = !is.null(mods_info), beta_prior = beta_prior,
                            w_prior = w_prior, lambda_prior = lambda_prior, bias = bias %||% list())
    fit <- fit_stan(code, stan_data, ...)
  }

  re <- has_re(model_type)
  meta <- list(
    measure = measure,
    measure_props = props,
    model_type = model_type,
    stage = stage,
    likelihood = likelihood,
    study_var = author_nm,
    year_var = year_nm,
    rob_var = rob_nm,
    rob = rob,
    study_labels = data$study_label,
    mu_prior = mu_prior,
    tau_prior = if (re) tau_prior,
    re_dist = re_dist,
    nu_prior = if (re_dist == "student_t") nu_prior,
    alpha_prior = if (re_dist == "skew_normal") alpha_prior,
    w_prior = if (re_dist == "two_cluster") w_prior,
    lambda_prior = if (re_dist == "two_cluster") lambda_prior,
    small_sample = small_sample,
    phi_prior = if (small_sample == "hksj") phi_prior,
    mods_info = mods_info,
    beta_prior = if (!is.null(mods_info)) beta_prior,
    gamma_prior = if (stage == "one_stage") gamma_prior,
    bias = bias,
    bias_mods_info = bias_mods_info,
    pet_peese = pet_peese,
    design_adjustment = design_adjustment)

  bias_vars <- bias_vars_tbl(model_type, meta)

  structure(
    list(
      fit = fit,
      summary = summarise_fit(fit, measure, model_type, benefit, prob_delta, rope_level, mods_info,
                              bias_vars = bias_vars, bias_mods_info = bias_mods_info,
                              re_dist = if (has_z(model_type)) re_dist else "normal"),
      forest_df = build_forest_df(fit, es, data, measure, model_type, study_var = author_nm, year_var = year_nm),
      draws = build_draws(fit, data, measure, model_type, study_var = author_nm, year_var = year_nm,
                          mods_info = mods_info, bias_vars = bias_vars, bias_mods_info = bias_mods_info,
                          re_dist = if (has_z(model_type)) re_dist else "normal"),
      es = es,
      data = data,
      stan_data = stan_data,
      stan_code = code,
      input_data = input_data,
      call = call,
      meta = meta),
    class = c(if (!is.null(mods_info)) "bayesma_mreg", if (bias_model) "bayesma_bias", "bayesma"))
}

# ---- Meta-regression ---------------------------------------------------------
# Wrapper so the call reads as a regression; fitting is done by bayesma()

#' Fit a Bayesian meta-regression
#'
#' A wrapper around [bayesma()] that requires `mods`, so a meta-regression reads
#' as one. The pooled effect `mu` is the effect at the moderator means (or
#' reference levels) and `beta` holds the change per unit of each moderator.
#'
#' @inheritParams bayesma
#' @param mods A one-sided formula of study-level moderators, e.g.
#'   `~ Surgery + Year`.
#' @param ... Arguments passed to [bayesma()], including the column arguments
#'   and sampler settings.
#'
#' @returns An object of class `bayesma_mreg` / `bayesma`.
#' @seealso [mreg_effects()] for effects and contrasts at chosen moderator values.
#' @examplesIf rlang::is_installed("cmdstanr") && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)) && !nzchar(Sys.getenv("_R_CHECK_CONNECTIONS_LEFT_OPEN_"))
#' \donttest{
#' fit_reg <- bayesma_mreg(
#'   binary_outcome,
#'   mods = ~ Surgery,
#'   measure = "OR",
#'   study_var = Author,
#'   year_var = Year,
#'   event_ctrl = Event_Control,
#'   n_ctrl = N_Control,
#'   event_int = Event_Intervention,
#'   n_int = N_Intervention
#' )
#' bayesma_table(fit_reg)
#' }
#' @export
bayesma_mreg <- function(data, mods, ...) {

  if (missing(mods) || !rlang::is_formula(mods, lhs = FALSE)) {
    cli::cli_abort("{.arg mods} must be a one-sided formula, e.g. {.code mods = ~ year + dose}.")
  }

  call <- match.call()
  call[[1]] <- bayesma
  eval(call, parent.frame())
}

# Design matrix: intercept dropped; non-binary columns centred (and scaled if
# `scale = TRUE`) so mu is the effect at the covariate means / reference levels
build_mods <- function(mods, data, scale = TRUE) {

  if (!rlang::is_formula(mods, lhs = FALSE)) {
    cli::cli_abort("{.arg mods} must be a one-sided formula, e.g. {.code mods = ~ year + dose}.")
  }

  tt <- stats::delete.response(stats::terms(mods))
  mf <- tryCatch(
    stats::model.frame(tt, data, na.action = stats::na.fail),
    error = \(e) cli::cli_abort("Moderators must be columns in {.arg data} with no missing values: {conditionMessage(e)}"))

  X <- stats::model.matrix(tt, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

  if (ncol(X) == 0) cli::cli_abort("{.arg mods} produced no moderator columns.")

  binary <- apply(X, 2, \(v) all(v %in% c(0, 1)))
  center <- dplyr::if_else(binary, 0, colMeans(X))
  scl <- dplyr::if_else(binary | !scale, 1, apply(X, 2, stats::sd))

  if (any(scl == 0)) {
    cli::cli_abort("Moderator(s) with no variation: {.val {colnames(X)[scl == 0]}}.")
  }

  list(
    X = sweep(sweep(X, 2, center), 2, scl, "/"),
    formula = mods,
    terms = tt,
    xlev = stats::.getXlevels(tt, mf),
    names = colnames(X),
    center = rlang::set_names(center, colnames(X)),
    scale = rlang::set_names(scl, colnames(X)))
}

# Moderator matrix for new studies, using the fitted model's coding and scaling
mods_matrix <- function(x, newdata, m = x$meta$mods_info) {

  if (is.null(m)) cli::cli_abort("Model has no moderators.")

  mf <- stats::model.frame(m$terms, newdata, xlev = m$xlev, na.action = stats::na.fail)
  X <- stats::model.matrix(m$terms, mf, xlev = m$xlev)[, m$names, drop = FALSE]

  sweep(sweep(X, 2, m$center), 2, m$scale, "/")
}

# ---- Refitting ---------------------------------------------------------------
# The stored call keeps column arguments as bare names (resolved in `data`) and
# evaluates everything else (priors, sampler args) to values, so it can be
# re-run without the caller's environment.

column_args <- c(
  "data", "study_var", "year_var", "rob_var",
  "event_ctrl", "event_int", "mean_ctrl", "mean_int",
  "sd_ctrl", "sd_int", "n_ctrl", "n_int", "time_ctrl", "time_int",
  "median_ctrl", "median_int", "q1_ctrl", "q1_int", "q3_ctrl", "q3_int",
  "min_ctrl", "min_int", "max_ctrl", "max_int", "design_effect",
  "arm_var", "events", "n", "mean", "sd", "exposure", "outcome_var", "time_var")

t_approx_mu_prior <- function(mu_prior, S, call = rlang::caller_env()) {
  if (!grepl("^\\s*normal\\(", mu_prior)) {
    cli::cli_abort("{.code small_sample = \"t_approx\"} requires a {.code normal(loc, scale)} {.arg mu_prior}.", call = call)
  }
  mu_args <- stringr::str_extract(mu_prior, "\\(.*\\)") |> stringr::str_remove_all("[()\\s]")
  as.character(glue::glue("student_t({S - 1}, {mu_args})"))
}

capture_refit_call <- function(call, env, fn = "bayesma") {

  args <- as.list(call)[-1]
  to_eval <- setdiff(names(args), c(column_args, ""))

  args[to_eval] <- purrr::map(args[to_eval], \(a) eval(a, env))
  args$data <- NULL

  rlang::call2(fn, !!!args)
}

#' Refit a bayesma model with changed arguments
#'
#' Re-runs the call stored on a [bayesma()] fit, optionally on new data or with
#' some arguments changed. Used internally for leave-one-study-out
#' cross-validation, sensitivity checks and reference models.
#'
#' @param x A `bayesma` object.
#' @param newdata Optional data frame to refit on. Defaults to the original
#'   data; must contain the same columns.
#' @param ... Arguments of [bayesma()] to change, e.g.
#'   `model_type = "common_effect"` or `tau_prior = "normal(0, 1)"`. Column
#'   arguments such as `rob_var` take bare column names, as in [bayesma()].
#'
#' @returns A new `bayesma` object.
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
#' fit_ce <- refit_bayesma(fit, model_type = "common_effect")
#' }
#' @export
refit_bayesma <- function(x, newdata = NULL, ...) {

  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))

  args <- as.list(rlang::enquos(...))
  is_col <- names(args) %in% column_args
  args[is_col] <- purrr::map(args[is_col], rlang::quo_get_expr)
  args[!is_col] <- purrr::map(args[!is_col], rlang::eval_tidy)

  call <- rlang::call_modify(x$call, data = newdata %||% x$input_data, !!!args)
  eval(call, rlang::fn_env(bayesma))
}
