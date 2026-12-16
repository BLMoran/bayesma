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
#' @param ... Sampler arguments passed to the backend, e.g. `chains`,
#'   `iter_sampling`, `adapt_delta`, `seed`.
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
                       backend = c("cmdstanr", "rstan", "stanli", "stanr"),
                       engine = c("nuts", "walnuts"),
                       ...) {
  measure <- rlang::arg_match(measure)
  model_type <- rlang::arg_match(model_type)
  stage <- rlang::arg_match(stage)
  benefit <- rlang::arg_match(benefit)
  backend <- rlang::arg_match(backend)
  engine <- rlang::arg_match(engine)

  cols <- capture_cols(rlang::current_env())
  settings <- capture_settings("bayesma_mv", rlang::current_env(), cols, rlang::list2(...))

  spec <- mod_spec(
    measure = measure,
    model_type = model_type,
    stage = stage,
    priors = list(mu = mu_prior, tau = tau_prior, omega = omega_prior, gamma = gamma_prior),
    benefit = benefit,
    control = if (!missing(control)) control,
    multi = list(type = "multivariate", rho_w = rho_w, common_tau = common_tau),
    backend = backend,
    engine = engine)

  run_pipeline(spec, data, cols, settings, ...)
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
                         backend = c("cmdstanr", "rstan", "stanli", "stanr"),
                         engine = c("nuts", "walnuts"),
                         ...) {
  measure <- rlang::arg_match(measure)
  model_type <- rlang::arg_match(model_type)
  stage <- rlang::arg_match(stage)
  benefit <- rlang::arg_match(benefit)
  backend <- rlang::arg_match(backend)
  engine <- rlang::arg_match(engine)

  cols <- capture_cols(rlang::current_env())
  settings <- capture_settings("bayesma_long", rlang::current_env(), cols, rlang::list2(...))

  spec <- mod_spec(
    measure = measure,
    model_type = model_type,
    stage = stage,
    priors = list(mu = mu_prior, tau = tau_prior, ar = ar_prior, gamma = gamma_prior),
    benefit = benefit,
    control = if (!missing(control)) control,
    multi = list(type = "longitudinal", rho_w = rho_w, common_tau = common_tau),
    backend = backend,
    engine = engine)

  run_pipeline(spec, data, cols, settings, ...)
}

#' @export
check_layout_inputs.mod_multi <- function(spec, cols, call) {
  if (spec$stage == "one_stage" && spec$measure == "RR") {
    cli::cli_abort("One-stage model is not available for {.val RR}; use {.val OR} or {.code stage = \"two_stage\"}.", call = call)
  }

  comp_arg <- if (spec$multi$type == "longitudinal") "time_var" else "outcome_var"
  missing_args <- purrr::keep(c("arm_var", comp_arg), \(a) rlang::quo_is_missing(cols[[a]]))
  if (length(missing_args) > 0) cli::cli_abort("{.arg {missing_args}} {?is/are} required.", call = call)
  if (is.null(spec$control)) {
    cli::cli_abort("{.arg control} is required: the value of {.arg arm_var} that identifies the control arm.", call = call)
  }

  invisible(spec)
}

#' @export
prepare_data.mod_multi <- function(spec, data, cols, call) {
  type <- spec$multi$type

  arms <- multi_arm_data(
    data, spec$measure,
    study = cols$study_var, arm = cols$arm_var, control = spec$control,
    outcome = cols$outcome_var, time = cols$time_var,
    events = cols$events, n = cols$n, mean = cols$mean, sd = cols$sd, exposure = cols$exposure)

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

  R_w <- within_cor(comps, type, spec$multi$rho_w)
  contrasts <- multi_contrasts(arms, R_w, spec$measure)

  new_mod_data(
    arms = arms,
    contrasts = contrasts,
    comps = comps,
    K = K,
    R_w = R_w,
    multi_arm = multi_arm,
    one = if (spec$stage == "one_stage") one_stage_multi_data(arms, contrasts, spec$measure, R_w),
    S = dplyr::n_distinct(contrasts$study_id),
    cols = cols,
    input_data = data)
}

#' @export
default_gamma_prior.mod_multi <- function(spec, data) "normal(gamma_loc, gamma_scale)"

multi_cov_type <- function(spec) {
  if (!has_re(spec$model_type)) return(0L)
  if (spec$multi$type == "longitudinal") 2L else 1L
}

#' @export
build_stan_data.mod_multi <- function(spec, data) {
  c(
    contrast_stan_data(data$contrasts, data$K),
    list(
      re = as.integer(has_re(spec$model_type)),
      cov_type = multi_cov_type(spec),
      common_tau = as.integer(spec$multi$common_tau),
      time = as.array(data$comps$time_scaled)),
    data$one$data)
}

#' @export
build_stan_code.mod_multi <- function(spec) {
  p <- spec$priors
  build_multi_code(spec$stage, spec$props$likelihood %|% "gaussian", spec$measure, p$mu, p$tau, p$omega, p$ar, p$gamma)
}

#' @export
extract_results.mod_multi <- function(spec, fitted, data) {
  list(
    meta = build_multi_meta(spec, data),
    summary = summarise_multi(fitted$fit, data$comps, spec$props, spec$model_type, multi_cov_type(spec), spec$benefit))
}

build_multi_meta <- function(spec, data) {
  p <- spec$priors
  comps <- data$comps
  contrasts <- data$contrasts
  one_stage <- spec$stage == "one_stage"
  cov_type <- multi_cov_type(spec)

  list(
    measure = spec$measure,
    measure_props = spec$props,
    model_type = spec$model_type,
    stage = spec$stage,
    likelihood = if (one_stage) spec$props$likelihood %|% "gaussian",
    re_dist = "normal",
    type = spec$multi$type,
    contrast_labels = paste0(
      contrasts$study,
      if (data$multi_arm) paste0(" [", contrasts$arm, "]"),
      ": ", comps$label[contrasts$comp]),
    arm_labels = if (one_stage) paste0(data$one$arms$study, " [", data$one$arms$arm, "]: ", comps$label[data$one$arms$comp]),
    multi_arm = data$multi_arm,
    components = comps,
    cov_type = cov_type,
    rho_w = spec$multi$rho_w,
    R_w = data$R_w,
    common_tau = spec$multi$common_tau,
    control = spec$control,
    benefit = spec$benefit,
    mu_prior = p$mu,
    tau_prior = if (has_re(spec$model_type)) p$tau,
    omega_prior = if (cov_type == 1) p$omega,
    ar_prior = if (cov_type == 2) p$ar,
    gamma_prior = if (one_stage) p$gamma,
    backend = spec$backend,
    engine = spec$engine)
}

#' @export
assemble_output.mod_multi <- function(spec, data, fitted, results, settings) {
  structure(
    list(
      fit = fitted$fit,
      summary = results$summary,
      arms = data$arms,
      contrasts = data$contrasts,
      stan_data = fitted$stan_data,
      stan_code = fitted$stan_code,
      input_data = trim_input_data(data$input_data, settings),
      settings = settings,
      meta = results$meta),
    class = c(if (spec$multi$type == "longitudinal") "bayesma_long" else "bayesma_mv", "bayesma_multi"))
}

`%|%` <- function(x, y) if (is.na(x)) y else x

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

  comps <- if ("time" %in% names(out)) {
    t <- sort(unique(out$time))
    dt <- if (length(t) > 1) min(diff(t)) else 1
    tibble::tibble(label = as.character(t), time = t, time_scaled = (t - t[1]) / dt)
  } else {
    tibble::tibble(label = unique(out$comp_label), time = NA_real_, time_scaled = 0)
  }
  comps$k <- seq_len(nrow(comps))

  out$comp <- match(out$comp_label, comps$label)

  has_ctrl <- out |>
    dplyr::summarise(has_ctrl = any(is_control), n_int = sum(!is_control), .by = c(study, comp))
  bad <- dplyr::filter(has_ctrl, !has_ctrl | n_int == 0)
  if (nrow(bad) > 0) {
    cli::cli_warn("Dropping {nrow(bad)} study x outcome/time cell{?s} without both a control and an intervention arm.")
    out <- dplyr::anti_join(out, bad, by = c("study", "comp"))
  }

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

  study_lvls <- unique(out$study)
  out <- out |>
    dplyr::mutate(study_id = match(study, study_lvls)) |>
    dplyr::arrange(study_id, !is_control, arm, comp) |>
    dplyr::mutate(arm_id = dplyr::if_else(is_control, 0L, match(arm, unique(arm[!is_control]))), .by = study)

  attr(out, "components") <- comps
  out
}

within_cor <- function(comps, type, rho_w) {

  K <- nrow(comps)
  if (K == 1) return(matrix(1, 1, 1))

  if (is.matrix(rho_w)) {
    if (!all(dim(rho_w) == K)) cli::cli_abort("{.arg rho_w} matrix must be {K} x {K}.")
    return(rho_w)
  }

  if (type == "longitudinal") {
    rho_w^abs(outer(comps$time_scaled, comps$time_scaled, "-"))
  } else {
    R <- matrix(rho_w, K, K)
    diag(R) <- 1
    R
  }
}

multi_contrasts <- function(arms, R_w, measure) {

  ctrl <- arms |>
    dplyr::filter(is_control) |>
    dplyr::select(study_id, comp, a_c = a, v_c = v)

  con <- arms |>
    dplyr::filter(!is_control) |>
    dplyr::inner_join(ctrl, by = c("study_id", "comp")) |>
    dplyr::mutate(y = a - a_c) |>
    dplyr::arrange(study_id, arm_id, comp)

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

  g_tbl <- dplyr::distinct(arms, study_id, comp) |> dplyr::mutate(g = dplyr::row_number())
  arms <- dplyr::left_join(arms, g_tbl, by = c("study_id", "comp"))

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

  vec <- intersect(
    c("g", "cidx", "arm_start", "arm_len", "gamma_offset", "gamma_multiplier",
      "gamma_loc", "gamma_scale", "events", "n", "exposure", "y_arm"),
    names(data))
  data[vec] <- purrr::map(data[vec], as.array)

  list(arms = arms, data = data)
}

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
  print_draws_info(x$fit)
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

  cat("\n")
  print_sampler_note(x$fit, ess = "bulk")
  invisible(x)
}
