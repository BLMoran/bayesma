#' Fit a Bayesian meta-analysis
#'
#' Fits a common-effect, random-effects or small-study-bias meta-analysis model
#' in Stan, through the chosen `backend`. Study data are supplied in wide format
#' (one row per study, columns for each arm) and effect sizes are computed
#' internally. With `arm_var`, data have one row per study and arm, for
#' multi-arm trials.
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
#' @param backend Stan interface used to compile and sample: `"cmdstanr"`
#'   (default), `"stanr"`, `"stanli"` or `"rstan"`. Sampler arguments in `...`
#'   use the 'cmdstanr' names for every backend. For `"rstan"`, install
#'   'rstan' and 'StanHeaders' from the same repository (both from CRAN, or
#'   both from <https://stan-dev.r-universe.dev>); a mismatch stops compiled
#'   models from loading. Once `"stanr"` has been used, 'rstan' (and so
#'   'brms' and 'rstanarm') cannot load in that R session, because of a TBB
#'   library clash; using `"rstan"` first, then `"stanr"`, works.
#'   `"cmdstanr"` and `"stanli"` can be used alongside either.
#' @param engine MCMC algorithm: `"nuts"` (default, every backend) or
#'   `"walnuts"`, the Within-orbit Adaptive Leapfrog No-U-Turn Sampler, which
#'   adapts the step size within each trajectory (`backend = "stanli"`, version
#'   0.30.0 or later, or `"stanr"`). WALNUTS may not record divergences, tree
#'   depth or energy; [diagnostics()] then shows those checks as `n/a`.
#' @param ... Sampler arguments passed to the backend, e.g. `chains`,
#'   `iter_sampling`, `adapt_delta`, `seed`.
#'
#' @returns An object of class `bayesma` (plus `bayesma_mreg` for
#'   meta-regressions and `bayesma_bias` for bias models): a list holding the
#'   fit (`fit`, a `mod_draws` object with `$draws()`, `$summary()` and `$loo()`
#'   methods for every backend), posterior summaries (`summary`), study-level and
#'   pooled draws (`draws`), the forest-plot data (`forest_df`), computed effect
#'   sizes (`es`), the Stan data and code, model metadata (`meta`), the
#'   settings used to fit it (`settings`, used by [refit_bayesma()]) and the
#'   input data columns the model used (`input_data`).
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
                    backend = c("cmdstanr", "rstan", "stanli", "stanr"),
                    engine = c("nuts", "walnuts"),
                    ...) {
  measure <- rlang::arg_match(measure)
  model_type <- rlang::arg_match(model_type)
  stage <- rlang::arg_match(stage)
  re_dist <- rlang::arg_match(re_dist)
  small_sample <- rlang::arg_match(small_sample)
  benefit <- rlang::arg_match(benefit)
  backend <- rlang::arg_match(backend)
  engine <- rlang::arg_match(engine)

  cols <- capture_cols(rlang::current_env())
  settings <- capture_settings("bayesma", rlang::current_env(), cols, rlang::list2(...))

  spec <- mod_spec(
    measure = measure,
    model_type = model_type,
    stage = stage,
    likelihood = likelihood,
    re_dist = re_dist,
    small_sample = small_sample,
    priors = list(
      mu = mu_prior,
      tau = tau_prior,
      gamma = gamma_prior,
      nu = nu_prior,
      alpha = alpha_prior,
      w = w_prior,
      lambda = lambda_prior,
      phi = phi_prior,
      beta = beta_prior),
    mods = mods,
    scale_mods = scale_mods,
    benefit = benefit,
    prob_delta = prob_delta,
    rope_level = rope_level,
    bias_control = bias_control,
    multiarm = !rlang::quo_is_null(cols$arm_var),
    control = control,
    backend = backend,
    engine = engine)

  run_pipeline(spec, data, cols, settings, ...)
}

run_pipeline <- function(spec, data, cols, settings, ..., error_call = rlang::caller_env()) {
  # 1. validate
  data <- validate_inputs(spec, data, cols, call = error_call)
  spec <- resolve_spec(spec, data)

  # 2. stan data
  stan_data <- build_stan_data(spec, data)

  # 3. stan code
  stan_code <- build_stan_code(spec)

  # 4. fit
  fitted <- fit_model(spec, stan_code, stan_data, ...)

  # 5. extract
  results <- extract_results(spec, fitted, data)

  # 6. assemble
  assemble_output(spec, data, fitted, results, settings)
}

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
