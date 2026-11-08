# ---- Multivariate and longitudinal meta-analysis -----------------------------
#
# One engine for arm-level, long-format data (one row per study x arm x outcome
# or time point):
#
#   * multivariate:  several outcomes per study      (`outcome_var`)
#   * longitudinal:  several time points per study   (`time_var`)
#
# Effects are contrasts (arm j vs control) for each component k (outcome or
# time point). Random effects:
#
#   theta_sjk = mu_k + tau_k * u_sjk
#   Cor(u_sjk, u_sj'k') = Omega[k, k'] * (1 if j == j' else 0.5)
#
# The 0.5 is the usual consistency assumption for multi-arm trials (common
# heterogeneity across arms). Omega is unstructured (LKJ prior) for outcomes
# and AR(1) in time, Omega[k, k'] = phi^|t_k - t_k'|, for time points.
#
# Two-stage: arm-level estimates -> contrasts with full within-study
#   covariance (shared control arm; within-patient correlation `rho_w`
#   between outcomes / time points), y_s ~ MVN(theta_s, V_s).
# One-stage: arm-level likelihood (binomial / Poisson / normal) with a
#   baseline per study x component. Within-patient correlation is modelled
#   for continuous outcomes (MVN per arm) but not for count outcomes.

#' Multivariate and longitudinal meta-analysis
#'
#' `bayesma_mv()` fits several outcomes per study, with an unstructured
#' between-study correlation matrix (LKJ prior). `bayesma_long()` fits several
#' time points per study, with an AR(1) between-study correlation
#' \eqn{\phi^{|t_k - t_{k'}|}}. Both take arm-level data in long format, and can
#' include trials with more than one intervention arm.
#'
#' Two-stage models compute arm-level contrasts with their full within-study
#' covariance (shared control arm, and within-patient correlation `rho_w`
#' across outcomes or time points). One-stage models use an arm-level binomial,
#' Poisson or normal likelihood with a baseline per study and component.
#'
#' @inheritParams bayesma
#' @param data A data frame with one row per study, arm and outcome or time
#'   point.
#' @param measure Effect measure: `"OR"`, `"RR"`, `"IRR"` or `"MD"`.
#' @param model_type `"random_effect"` or `"common_effect"`.
#' @param stage `"two_stage"` (default) or `"one_stage"`. One-stage models are
#'   not available for `"RR"`.
#' @param study_var,arm_var <[`data-masked`][rlang::args_data_masking]> Columns
#'   holding the study and arm labels.
#' @param control Value of `arm_var` that identifies the control arm.
#' @param outcome_var <[`data-masked`][rlang::args_data_masking]> Column holding
#'   the outcome, with at least two distinct values.
#' @param time_var <[`data-masked`][rlang::args_data_masking]> Numeric column
#'   holding the time point, with at least two distinct values.
#' @param events,n,mean,sd,exposure <[`data-masked`][rlang::args_data_masking]>
#'   Arm-level data: `events` and `n` for OR/RR, `events` and `exposure` for
#'   IRR, `mean`, `sd` and `n` for MD.
#' @param rho_w Assumed within-patient correlation between outcomes or time
#'   points.
#' @param common_tau If `TRUE`, one between-study SD shared by all outcomes or
#'   time points; otherwise one per component.
#' @param omega_prior Prior for the Cholesky factor of the between-study
#'   correlation matrix.
#' @param ar_prior Prior for the AR(1) correlation per time step.
#' @param ... Passed to the `$sample()` method of a [cmdstanr::CmdStanModel].
#'
#' @returns An object of class `bayesma_mv` or `bayesma_long`.
#' @seealso [bayesma()], which fits a single outcome and takes `arm_var` for
#'   multi-arm trials.
#' @examplesIf rlang::is_installed("cmdstanr") && !is.null(cmdstanr::cmdstan_version(error_on_NA = FALSE)) && !nzchar(Sys.getenv("_R_CHECK_CONNECTIONS_LEFT_OPEN_"))
#' \donttest{
#' outcomes <- tidyr::expand_grid(
#'   study = paste("Study", 1:6),
#'   arm = c("Placebo", "Drug"),
#'   outcome = c("Pain", "Function")
#' ) |>
#'   dplyr::mutate(
#'     mean = dplyr::if_else(arm == "Drug", 4.5, 5) + rep(c(-0.2, 0.1, 0.2, -0.1), 6),
#'     sd = 2,
#'     n = 60
#'   )
#'
#' bayesma_mv(
#'   outcomes,
#'   measure = "MD",
#'   study_var = study,
#'   arm_var = arm,
#'   control = "Placebo",
#'   outcome_var = outcome,
#'   mean = mean,
#'   sd = sd,
#'   n = n
#' )
#' }
#' @export
bayesma_mv <- function(data,
                       measure = c("OR", "RR", "IRR", "MD"),
                       model_type = c("random_effect", "common_effect"),
                       stage = c("two_stage", "one_stage"),
                       study_var,
                       arm_var,
                       control,
                       outcome_var,
                       events = NULL,
                       n = NULL,
                       mean = NULL,
                       sd = NULL,
                       exposure = NULL,
                       rho_w = 0.5,
                       common_tau = FALSE,
                       mu_prior = "normal(0, 1)",
                       tau_prior = "normal(0, 0.5)",
                       omega_prior = "lkj_corr_cholesky(2)",
                       gamma_prior = NULL,
                       benefit = c("lower", "higher"),
                       ...) {

  fit_component_model(
    data,
    type = "multivariate",
    refit_call = capture_refit_call(match.call(), parent.frame(), "bayesma_mv"),
    measure = rlang::arg_match(measure),
    model_type = rlang::arg_match(model_type),
    stage = rlang::arg_match(stage),
    study = rlang::enquo(study_var),
    arm = rlang::enquo(arm_var),
    control = control,
    outcome = rlang::enquo(outcome_var),
    time = rlang::quo(NULL),
    events = rlang::enquo(events),
    n = rlang::enquo(n),
    mean = rlang::enquo(mean),
    sd = rlang::enquo(sd),
    exposure = rlang::enquo(exposure),
    rho_w = rho_w,
    common_tau = common_tau,
    mu_prior = mu_prior,
    tau_prior = tau_prior,
    omega_prior = omega_prior,
    ar_prior = "beta(2, 2)",
    gamma_prior = gamma_prior,
    benefit = rlang::arg_match(benefit),
    ...)
}

#' @rdname bayesma_mv
#' @export
bayesma_long <- function(data,
                         measure = c("OR", "RR", "IRR", "MD"),
                         model_type = c("random_effect", "common_effect"),
                         stage = c("two_stage", "one_stage"),
                         study_var,
                         arm_var,
                         control,
                         time_var,
                         events = NULL,
                         n = NULL,
                         mean = NULL,
                         sd = NULL,
                         exposure = NULL,
                         rho_w = 0.5,
                         common_tau = FALSE,
                         mu_prior = "normal(0, 1)",
                         tau_prior = "normal(0, 0.5)",
                         ar_prior = "beta(2, 2)",
                         gamma_prior = NULL,
                         benefit = c("lower", "higher"),
                         ...) {

  fit_component_model(
    data,
    type = "longitudinal",
    refit_call = capture_refit_call(match.call(), parent.frame(), "bayesma_long"),
    measure = rlang::arg_match(measure),
    model_type = rlang::arg_match(model_type),
    stage = rlang::arg_match(stage),
    study = rlang::enquo(study_var),
    arm = rlang::enquo(arm_var),
    control = control,
    outcome = rlang::quo(NULL),
    time = rlang::enquo(time_var),
    events = rlang::enquo(events),
    n = rlang::enquo(n),
    mean = rlang::enquo(mean),
    sd = rlang::enquo(sd),
    exposure = rlang::enquo(exposure),
    rho_w = rho_w,
    common_tau = common_tau,
    mu_prior = mu_prior,
    tau_prior = tau_prior,
    omega_prior = "lkj_corr_cholesky(2)",
    ar_prior = ar_prior,
    gamma_prior = gamma_prior,
    benefit = rlang::arg_match(benefit),
    ...)
}

fit_component_model <- function(data,
                                type,
                                refit_call,
                                measure,
                                model_type,
                                stage,
                                study,
                                arm,
                                control,
                                outcome,
                                time,
                                events,
                                n,
                                mean,
                                sd,
                                exposure,
                                rho_w,
                                common_tau,
                                mu_prior,
                                tau_prior,
                                omega_prior,
                                ar_prior,
                                gamma_prior,
                                benefit,
                                ...,
                                call = rlang::caller_env()) {

  props <- get_measure_properties(measure)
  re <- model_type == "random_effect"

  if (stage == "one_stage" && measure == "RR") {
    cli::cli_abort("One-stage model is not available for {.val RR}; use {.val OR} or {.code stage = \"two_stage\"}.", call = call)
  }

  arms <- multi_arm_data(
    data, measure,
    study = study, arm = arm, control = control,
    outcome = outcome, time = time,
    events = events, n = n, mean = mean, sd = sd, exposure = exposure)

  comps <- attr(arms, "components")
  K <- nrow(comps)
  if (K < 2) {
    component <- if (type == "longitudinal") "time points" else "outcomes"
    cli::cli_abort(c(
      "The data have only one of the {component} after dropping incomplete studies.",
      "i" = "Use {.fn bayesma} for a single outcome or time point."), call = call)
  }

  multi_arm <- arms |>
    dplyr::filter(!is_control) |>
    dplyr::summarise(n_int = dplyr::n(), .by = c(study, comp)) |>
    dplyr::pull(n_int) |>
    (\(v) any(v > 1))()

  R_w <- within_cor(comps, type, rho_w)

  cov_type <- if (!re) 0L else if (type == "longitudinal") 2L else 1L

  contrasts <- multi_contrasts(arms, R_w, measure)

  stan_data <- c(
    contrast_stan_data(contrasts, K),
    list(
      re = as.integer(re),
      cov_type = cov_type,
      common_tau = as.integer(common_tau),
      time = as.array(comps$time_scaled)))

  if (stage == "one_stage") {
    one <- one_stage_multi_data(arms, contrasts, measure, R_w)
    stan_data <- c(stan_data, one$data)
    gamma_prior <- gamma_prior %||% "normal(gamma_loc, gamma_scale)"
  }

  code <- build_multi_code(stage, props$likelihood %|% "gaussian", measure,
                           mu_prior, tau_prior, omega_prior, ar_prior, gamma_prior)

  fit <- fit_stan(code, stan_data, ...)

  structure(
    list(
      fit = fit,
      summary = summarise_multi(fit, comps, props, model_type, cov_type, benefit),
      arms = arms,
      contrasts = contrasts,
      stan_data = stan_data,
      stan_code = code,
      input_data = data,
      call = refit_call,
      meta = list(
        measure = measure,
        measure_props = props,
        model_type = model_type,
        stage = stage,
        likelihood = if (stage == "one_stage") props$likelihood %|% "gaussian",
        re_dist = "normal",
        type = type,
        contrast_labels = paste0(
          contrasts$study,
          if (multi_arm) paste0(" [", contrasts$arm, "]"),
          ": ", comps$label[contrasts$comp]),
        arm_labels = if (stage == "one_stage") {
          paste0(one$arms$study, " [", one$arms$arm, "]: ", comps$label[one$arms$comp])
        },
        multi_arm = multi_arm,
        components = comps,
        cov_type = cov_type,
        rho_w = rho_w,
        R_w = R_w,
        common_tau = common_tau,
        control = control,
        benefit = benefit,
        mu_prior = mu_prior,
        tau_prior = if (re) tau_prior,
        omega_prior = if (cov_type == 1) omega_prior,
        ar_prior = if (cov_type == 2) ar_prior,
        gamma_prior = if (stage == "one_stage") gamma_prior)),
    class = c(if (type == "longitudinal") "bayesma_long" else "bayesma_mv", "bayesma_multi"))
}

`%|%` <- function(x, y) if (is.na(x)) y else x

# ---- Data preparation --------------------------------------------------------

multi_arm_data <- function(data, measure, study, arm, control, outcome, time,
                           events, n, mean, sd, exposure) {

  need <- switch(
    measure,
    OR = c("events", "n"),
    RR = c("events", "n"),
    IRR = c("events", "exposure"),
    MD = c("mean", "sd", "n"))

  qs <- list(events = events, n = n, mean = mean, sd = sd, exposure = exposure)
  missing <- need[purrr::map_lgl(qs[need], rlang::quo_is_null)]
  if (length(missing) > 0) {
    cli::cli_abort("{.arg measure} = {.val {measure}} requires: {.arg {missing}}.")
  }

  out <- tibble::tibble(
    study = as.character(rlang::eval_tidy(study, data)),
    arm = as.character(rlang::eval_tidy(arm, data)))

  out$comp_label <- if (!rlang::quo_is_null(outcome)) {
    as.character(rlang::eval_tidy(outcome, data))
  } else if (!rlang::quo_is_null(time)) {
    as.character(rlang::eval_tidy(time, data))
  } else {
    "Overall"
  }

  if (!rlang::quo_is_null(time)) out$time <- as.numeric(rlang::eval_tidy(time, data))

  for (v in need) out[[v]] <- as.numeric(rlang::eval_tidy(qs[[v]], data))

  if (anyNA(out)) cli::cli_abort("Missing values in the supplied columns.")

  out$.input_row <- seq_len(nrow(out))

  out$is_control <- out$arm == as.character(control)

  dups <- out |>
    dplyr::summarise(n_rows = dplyr::n(), .by = c(study, arm, comp_label)) |>
    dplyr::filter(n_rows > 1)
  if (nrow(dups) > 0) {
    cli::cli_abort("Duplicate study x arm x outcome/time rows, e.g. {.val {dups$study[1]}} / {.val {dups$arm[1]}}.")
  }

  # ---- Components ----
  comps <- if ("time" %in% names(out)) {
    t <- sort(unique(out$time))
    dt <- if (length(t) > 1) min(diff(t)) else 1
    tibble::tibble(label = as.character(t), time = t, time_scaled = (t - t[1]) / dt)
  } else {
    tibble::tibble(label = unique(out$comp_label), time = NA_real_, time_scaled = 0)
  }
  comps$k <- seq_len(nrow(comps))

  out$comp <- match(out$comp_label, comps$label)

  # Drop study x component cells without a control arm (no contrast possible)
  has_ctrl <- out |>
    dplyr::summarise(has_ctrl = any(is_control), n_int = sum(!is_control), .by = c(study, comp))
  bad <- dplyr::filter(has_ctrl, !has_ctrl | n_int == 0)
  if (nrow(bad) > 0) {
    cli::cli_warn("Dropping {nrow(bad)} study x outcome/time cell{?s} without both a control and an intervention arm.")
    out <- dplyr::anti_join(out, bad, by = c("study", "comp"))
  }

  # Arm-level estimate (link scale) and variance for the two-stage model
  cc <- if (measure %in% c("OR", "RR")) {
    dplyr::if_else(out$events == 0 | out$events == out$n, 0.5, 0)
  } else if (measure == "IRR") {
    dplyr::if_else(out$events == 0, 0.5, 0)
  }

  est <- switch(
    measure,
    OR = list(a = stats::qlogis((out$events + cc) / (out$n + 2 * cc)),
              v = 1 / (out$events + cc) + 1 / (out$n - out$events + cc)),
    RR = list(a = log((out$events + cc) / (out$n + 2 * cc)),
              v = 1 / (out$events + cc) - 1 / (out$n + 2 * cc)),
    IRR = list(a = log((out$events + cc) / out$exposure),
               v = 1 / (out$events + cc)),
    MD = list(a = out$mean, v = out$sd^2 / out$n))

  out$a <- est$a
  out$v <- est$v

  # Study order as given; control arm first; arms numbered within study
  study_lvls <- unique(out$study)
  out <- out |>
    dplyr::mutate(study_id = match(study, study_lvls)) |>
    dplyr::arrange(study_id, !is_control, arm, comp) |>
    dplyr::mutate(arm_id = dplyr::if_else(is_control, 0L, match(arm, unique(arm[!is_control]))), .by = study)

  attr(out, "components") <- comps
  out
}

# Within-patient correlation between components (outcomes / time points)
within_cor <- function(comps, type, rho_w) {

  K <- nrow(comps)
  if (K == 1) return(matrix(1, 1, 1))

  if (is.matrix(rho_w)) {
    if (!all(dim(rho_w) == K)) cli::cli_abort("{.arg rho_w} matrix must be {K} x {K}.")
    return(rho_w)
  }

  if (type == "longitudinal") {
    # AR(1) decay per unit of the smallest gap between time points
    rho_w^abs(outer(comps$time_scaled, comps$time_scaled, "-"))
  } else {
    R <- matrix(rho_w, K, K)
    diag(R) <- 1
    R
  }
}

# Contrasts (arm j vs control) per study x component, with within-study covariance
multi_contrasts <- function(arms, R_w, measure) {

  ctrl <- arms |>
    dplyr::filter(is_control) |>
    dplyr::select(study_id, comp, a_c = a, v_c = v)

  con <- arms |>
    dplyr::filter(!is_control) |>
    dplyr::inner_join(ctrl, by = c("study_id", "comp")) |>
    dplyr::mutate(y = a - a_c) |>
    dplyr::arrange(study_id, arm_id, comp)

  # Cov(y_jk, y_j'k') = R_w[k,k'] * ( [j == j'] sqrt(v_jk v_jk') + sqrt(v_ck v_ck') )
  V_blocks <- con |>
    dplyr::group_split(study_id) |>
    purrr::map(\(d) {
      Rk <- R_w[d$comp, d$comp, drop = FALSE]
      same_arm <- outer(d$arm_id, d$arm_id, "==")
      Rk * (same_arm * sqrt(outer(d$v, d$v)) + sqrt(outer(d$v_c, d$v_c)))
    })

  attr(con, "V") <- as.matrix(Matrix::bdiag(V_blocks))
  con
}

contrast_stan_data <- function(con, K) {

  seg <- con |>
    dplyr::mutate(row = dplyr::row_number()) |>
    dplyr::summarise(start = min(row), len = dplyr::n(), .by = study_id)

  list(
    N = nrow(con),
    S = nrow(seg),
    K = K,
    comp = as.array(con$comp),
    arm = as.array(con$arm_id),
    start = as.array(seg$start),
    len = as.array(seg$len),
    y = as.array(con$y),
    V = attr(con, "V"))
}

one_stage_multi_data <- function(arms, con, measure, R_w) {

  arms <- arms |>
    dplyr::semi_join(dplyr::distinct(con, study_id, comp), by = c("study_id", "comp")) |>
    dplyr::arrange(study_id, !is_control, arm_id, comp)

  # Baseline per study x component
  g_tbl <- dplyr::distinct(arms, study_id, comp) |> dplyr::mutate(g = dplyr::row_number())
  arms <- dplyr::left_join(arms, g_tbl, by = c("study_id", "comp"))

  # Contrast index for intervention rows (0 = control)
  con_idx <- con |>
    dplyr::mutate(cidx = dplyr::row_number()) |>
    dplyr::select(study_id, arm_id, comp, cidx)
  arms <- arms |>
    dplyr::left_join(con_idx, by = c("study_id", "arm_id", "comp")) |>
    dplyr::mutate(cidx = dplyr::coalesce(cidx, 0L))

  ctrl <- arms |> dplyr::filter(is_control) |> dplyr::arrange(g)

  gamma <- switch(
    measure,
    OR = list(off = stats::qlogis((ctrl$events + 0.5) / (ctrl$n + 1)),
              mult = sqrt(1 / (ctrl$events + 0.5) + 1 / (ctrl$n - ctrl$events + 0.5))),
    IRR = list(off = log((ctrl$events + 0.5) / ctrl$exposure),
               mult = 1 / sqrt(ctrl$events + 0.5)),
    MD = list(off = ctrl$mean, mult = ctrl$sd / sqrt(ctrl$n)))

  # Default baseline prior: logit/log scale for counts; per-component for means
  gamma_prior_par <- if (measure == "MD") {
    loc_scale <- ctrl |>
      dplyr::summarise(
        loc = base::mean(mean),
        scale = 2.5 * max(stats::sd(mean) %|% 0, stats::median(sd), na.rm = TRUE),
        .by = comp)
    dplyr::left_join(dplyr::select(ctrl, comp), loc_scale, by = "comp")
  } else {
    tibble::tibble(loc = rep(0, nrow(ctrl)), scale = rep(2, nrow(ctrl)))
  }

  seg <- arms |>
    dplyr::mutate(row = dplyr::row_number()) |>
    dplyr::summarise(start = min(row), len = dplyr::n(), .by = study_id)

  lik <- switch(
    measure,
    OR = list(events = as.integer(arms$events), n = as.integer(arms$n)),
    IRR = list(events = as.integer(arms$events), exposure = arms$exposure),
    MD = {
      # Within-arm MVN across components (within-patient correlation)
      blocks <- arms |>
        dplyr::mutate(se = sd / sqrt(n)) |>
        dplyr::group_split(study_id) |>
        purrr::map(\(d) {
          same_arm <- outer(d$arm, d$arm, "==")
          R_w[d$comp, d$comp, drop = FALSE] * same_arm * outer(d$se, d$se)
        })
      list(y_arm = arms$mean, V_arm = as.matrix(Matrix::bdiag(blocks)))
    })

  data <- c(
    list(
      N_arm = nrow(arms),
      G = nrow(g_tbl),
      g = arms$g,
      cidx = arms$cidx,
      arm_start = seg$start,
      arm_len = seg$len,
      gamma_offset = gamma$off,
      gamma_multiplier = gamma$mult,
      gamma_loc = gamma_prior_par$loc,
      gamma_scale = gamma_prior_par$scale),
    lik)

  # length-1 vectors must stay arrays for cmdstanr
  vec <- intersect(
    c("g", "cidx", "arm_start", "arm_len", "gamma_offset", "gamma_multiplier",
      "gamma_loc", "gamma_scale", "events", "n", "exposure", "y_arm"),
    names(data))
  data[vec] <- purrr::map(data[vec], as.array)

  list(arms = arms, data = data)
}

# ---- Stan code ---------------------------------------------------------------

multi_stan_common_data <- r"(
  int<lower=1> N;                       // contrasts
  int<lower=1> S;                       // studies
  int<lower=1> K;                       // components (outcomes / time points)
  array[N] int<lower=1, upper=K> comp;
  array[N] int<lower=1> arm;            // intervention arm id within study
  array[S] int<lower=1> start;
  array[S] int<lower=1> len;
  int<lower=0, upper=1> re;
  int<lower=0, upper=2> cov_type;       // 0 = none/K=1, 1 = unstructured, 2 = AR(1)
  int<lower=0, upper=1> common_tau;
  vector[K] time;)"

multi_stan_common_parameters <- r"(
  vector[K] mu;
  vector<lower=0>[re ? (common_tau ? 1 : K) : 0] tau;
  cholesky_factor_corr[cov_type == 1 ? K : 1] L_Omega;
  array[cov_type == 2 ? 1 : 0] real<lower=0, upper=1> phi;
  vector[re ? N : 0] z;)"

multi_stan_common_tp <- r"(
  matrix[K, K] Omega = identity_matrix(K);
  vector[K] tau_k = rep_vector(0, K);
  vector[N] theta = mu[comp];
  if (cov_type == 1) {
    Omega = multiply_lower_tri_self_transpose(L_Omega);
  } else if (cov_type == 2) {
    for (i in 1:K) for (j in 1:K) Omega[i, j] = pow(phi[1], abs(time[i] - time[j]));
  }
  if (re) {
    tau_k = common_tau ? rep_vector(tau[1], K) : tau;
    for (s in 1:S) {
      int a = start[s];
      int b = start[s] + len[s] - 1;
      matrix[len[s], len[s]] R;
      for (i in 1:len[s]) {
        for (j in 1:len[s]) {
          R[i, j] = Omega[comp[a + i - 1], comp[a + j - 1]] *
                    (arm[a + i - 1] == arm[a + j - 1] ? 1.0 : 0.5);
        }
      }
      theta[a:b] += tau_k[comp[a:b]] .* (cholesky_decompose(add_diag(R, 1e-9)) * z[a:b]);
    }
  })"

multi_stan_common_priors <- r"(
  mu ~ <<mu_prior>>;
  if (re) {
    tau ~ <<tau_prior>>;
    z ~ std_normal();
  }
  if (cov_type == 1) L_Omega ~ <<omega_prior>>;
  if (cov_type == 2) phi[1] ~ <<ar_prior>>;)"

multi_stan_common_gq <- r"(
  vector[K] theta_new = mu;
  if (re) {
    theta_new = mu + tau_k .* (cholesky_decompose(add_diag(Omega, 1e-9)) *
                               to_vector(normal_rng(rep_vector(0, K), 1)));
  })"

multi_stan_two_stage <- r"(
data {<<common_data>>
  vector[N] y;
  matrix[N, N] V;                       // block-diagonal within-study covariance
}
transformed data {
  matrix[N, N] L_V = rep_matrix(0, N, N);
  for (s in 1:S) {
    int a = start[s];
    int b = start[s] + len[s] - 1;
    L_V[a:b, a:b] = cholesky_decompose(V[a:b, a:b]);
  }
}
parameters {<<common_parameters>>
}
transformed parameters {<<common_tp>>
}
model {<<common_priors>>
  for (s in 1:S) {
    int a = start[s];
    int b = start[s] + len[s] - 1;
    y[a:b] ~ multi_normal_cholesky(theta[a:b], L_V[a:b, a:b]);
  }
}
generated quantities {<<common_gq>>
  vector[S] log_lik;
  vector[N] y_rep;
  for (s in 1:S) {
    int a = start[s];
    int b = start[s] + len[s] - 1;
    log_lik[s] = multi_normal_cholesky_lpdf(y[a:b] | theta[a:b], L_V[a:b, a:b]);
    y_rep[a:b] = multi_normal_cholesky_rng(theta[a:b], L_V[a:b, a:b]);
  }
}
)"

multi_stan_one_stage <- r"(
data {<<common_data>>
  int<lower=1> N_arm;                   // arm-level rows
  int<lower=1> G;                       // baselines (study x component)
  array[N_arm] int<lower=1, upper=G> g;
  array[N_arm] int<lower=0, upper=N> cidx;  // contrast index (0 = control)
  array[S] int<lower=1> arm_start;
  array[S] int<lower=1> arm_len;
  vector[G] gamma_offset;
  vector<lower=0>[G] gamma_multiplier;
  vector[G] gamma_loc;
  vector<lower=0>[G] gamma_scale;<<lik_data>>
}
transformed data {<<lik_tdata>>
}
parameters {<<common_parameters>>
  vector<offset=gamma_offset, multiplier=gamma_multiplier>[G] gamma;
}
transformed parameters {<<common_tp>>
  vector[N_arm] eta = gamma[g];
  for (r in 1:N_arm) {
    if (cidx[r] > 0) eta[r] += theta[cidx[r]];
  }
}
model {<<common_priors>>
  gamma ~ <<gamma_prior>>;<<lik_model>>
}
generated quantities {<<common_gq>>
  vector[S] log_lik;<<lik_yrep>>
  for (s in 1:S) {
    int a = arm_start[s];
    int b = arm_start[s] + arm_len[s] - 1;
    log_lik[s] = <<lik_loglik>>;
  }
}
)"

multi_lik_parts <- function(likelihood) {
  switch(
    likelihood,
    binomial = list(
      lik_data = "\n  array[N_arm] int<lower=0> events;\n  array[N_arm] int<lower=1> n;",
      lik_tdata = "",
      lik_model = "\n  events ~ binomial_logit(n, eta);",
      lik_yrep = "\n  array[N_arm] int y_rep = binomial_rng(n, inv_logit(eta));",
      lik_loglik = "binomial_logit_lpmf(events[a:b] | n[a:b], eta[a:b])"),
    poisson = list(
      lik_data = "\n  array[N_arm] int<lower=0> events;\n  vector<lower=0>[N_arm] exposure;",
      lik_tdata = "\n  vector[N_arm] log_exposure = log(exposure);",
      lik_model = "\n  events ~ poisson_log(log_exposure + eta);",
      lik_yrep = "\n  array[N_arm] int y_rep = poisson_log_rng(log_exposure + eta);",
      lik_loglik = "poisson_log_lpmf(events[a:b] | log_exposure[a:b] + eta[a:b])"),
    gaussian = list(
      lik_data = "\n  vector[N_arm] y_arm;\n  matrix[N_arm, N_arm] V_arm;",
      lik_tdata = paste0(
        "\n  matrix[N_arm, N_arm] L_arm = rep_matrix(0, N_arm, N_arm);",
        "\n  for (s in 1:S) {",
        "\n    int a = arm_start[s];",
        "\n    int b = arm_start[s] + arm_len[s] - 1;",
        "\n    L_arm[a:b, a:b] = cholesky_decompose(V_arm[a:b, a:b]);",
        "\n  }"),
      lik_model = paste0(
        "\n  for (s in 1:S) {",
        "\n    int a = arm_start[s];",
        "\n    int b = arm_start[s] + arm_len[s] - 1;",
        "\n    y_arm[a:b] ~ multi_normal_cholesky(eta[a:b], L_arm[a:b, a:b]);",
        "\n  }"),
      lik_yrep = paste0(
        "\n  vector[N_arm] y_rep;",
        "\n  for (s in 1:S) {",
        "\n    int a = arm_start[s];",
        "\n    int b = arm_start[s] + arm_len[s] - 1;",
        "\n    y_rep[a:b] = multi_normal_cholesky_rng(eta[a:b], L_arm[a:b, a:b]);",
        "\n  }"),
      lik_loglik = "multi_normal_cholesky_lpdf(y_arm[a:b] | eta[a:b], L_arm[a:b, a:b])"))
}

build_multi_code <- function(stage, likelihood, measure,
                             mu_prior, tau_prior, omega_prior, ar_prior, gamma_prior) {

  fill <- \(tmpl, vals) glue::glue_data(vals, tmpl, .open = "<<", .close = ">>", .trim = FALSE)

  common <- list(
    common_data = multi_stan_common_data,
    common_parameters = multi_stan_common_parameters,
    common_tp = multi_stan_common_tp,
    common_priors = fill(multi_stan_common_priors, list(
      mu_prior = mu_prior, tau_prior = tau_prior,
      omega_prior = omega_prior, ar_prior = ar_prior)),
    common_gq = multi_stan_common_gq)

  code <- if (stage == "two_stage") {
    fill(multi_stan_two_stage, common)
  } else {
    lik <- if (measure == "MD") "gaussian" else likelihood
    fill(multi_stan_one_stage, c(common, multi_lik_parts(lik), list(gamma_prior = gamma_prior)))
  }

  as.character(code)
}

# ---- Summaries ---------------------------------------------------------------

summarise_multi <- function(fit, comps, props, model_type, cov_type, benefit) {

  re <- model_type == "random_effect"
  tf <- if (props$log_scale) exp else identity
  K <- nrow(comps)
  lab <- comps$label

  summ <- \(v) fit$summary(
    variables = v,
    mean = mean,
    median = stats::median,
    sd = stats::sd,
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
    "rhat", "ess_bulk", "ess_tail") |>
    tibble::as_tibble()

  idx <- \(v) as.integer(stringr::str_extract(v, "(?<=\\[)\\d+"))

  effects <- summ(c("mu", if (re) "theta_new")) |>
    dplyr::mutate(
      parameter = dplyr::if_else(startsWith(variable, "mu"), "mu", "prediction"),
      component = lab[idx(variable)],
      dplyr::across(c(mean, median, q2.5, q97.5), tf))

  tau <- if (re) {
    summ("tau_k") |>
      dplyr::mutate(parameter = "tau", component = lab[idx(variable)])
  }

  corr <- if (cov_type == 1) {
    pairs <- which(upper.tri(diag(K)), arr.ind = TRUE)
    summ(sprintf("Omega[%d,%d]", pairs[, 1], pairs[, 2])) |>
      dplyr::mutate(
        parameter = "between-study correlation",
        component = paste(lab[pairs[, 1]], "~", lab[pairs[, 2]]))
  } else if (cov_type == 2) {
    summ("phi") |>
      dplyr::mutate(parameter = "AR(1) correlation per time step", component = "AR(1) per time step")
  }

  better <- switch(benefit, lower = \(v) v < 0, higher = \(v) v > 0)
  mu_draws <- posterior::as_draws_matrix(fit$draws("mu")) |> unclass()
  probabilities <- tibble::tibble(
    component = lab,
    pr_benefit = colMeans(better(mu_draws)))

  list(
    effects = effects,
    tau = tau,
    correlation = corr,
    probabilities = probabilities)
}

# ---- Print -------------------------------------------------------------------

#' @export
print.bayesma_multi <- function(x, digits = 2, ...) {

  m <- x$meta
  props <- m$measure_props
  re <- m$model_type == "random_effect"
  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)

  show <- \(df) {
    df |>
      dplyr::transmute(
        component,
        Estimate = fmt(median),
        `l-95% CrI` = fmt(q2.5),
        `u-95% CrI` = fmt(q97.5),
        Rhat = sprintf("%.2f", rhat),
        Bulk_ESS = as.integer(round(ess_bulk))) |>
      format(n = Inf) |>
      cat(sep = "\n")
  }

  type_lab <- c(multivariate = "Multivariate", longitudinal = "Longitudinal")[[m$type]]

  cat("      Model:", type_lab,
      if (m$multi_arm) "multi-arm" else "",
      if (re) "random effects" else "common effect", "\n")
  cat("      Stage:", stringr::str_to_title(gsub("_", " ", m$stage)), "\n")
  cat("    Measure:", m$measure, "\n")
  cat("    Studies:", x$stan_data$S, " | Contrasts:", x$stan_data$N, "\n")
  cat(" Components:", paste(m$components$label, collapse = ", "), "\n")
  if (nrow(m$components) > 1) {
    cat("Within-study correlation (rho_w):",
        if (is.matrix(m$rho_w)) "user matrix" else m$rho_w,
        if (m$type == "longitudinal") "(AR(1) per time step)" else "", "\n")
  }
  cat("\n")

  cat("Pooled effects (", props$label, "):\n", sep = "")
  show(dplyr::filter(x$summary$effects, parameter == "mu"))
  if (re) {
    cat("\nPrediction (new study):\n")
    show(dplyr::filter(x$summary$effects, parameter == "prediction"))
  }
  if (props$log_scale) cat("  Estimates (medians) exponentiated.\n")

  if (re) {
    cat("\nHeterogeneity (tau):\n")
    show(x$summary$tau)
  }

  if (!is.null(x$summary$correlation)) {
    cat("\nBetween-study correlation:\n")
    show(x$summary$correlation)
  }

  cat("\nPr(Benefit):\n")
  x$summary$probabilities |>
    purrr::pwalk(\(component, pr_benefit) cat("  ", component, ": ", format_prob(pr_benefit), "\n", sep = ""))

  if (m$stage == "one_stage" && m$measure != "MD" && nrow(m$components) > 1) {
    cat("\nNote: one-stage count models do not include within-patient correlation between outcomes/time points.\n")
  }

  invisible(x)
}
