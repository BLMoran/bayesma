# ---- Bias / small-study-effect models ----------------------------------------
#
#   pet_peese  Bayesian PET-PEESE (Stanley & Doucouliagos, 2014): random-effects
#              meta-regression on the SE (PET) or the variance (PEESE); mu is
#              the effect of a study with SE = 0. The conditional rule uses
#              PEESE when the PET intercept is credibly non-zero.
#   bc_verde   Bias-corrected model (Verde, 2021): two-component mixture of an
#              unbiased N(mu, tau^2) and a biased N(mu +/- mu_beta, tau^2 / q_i)
#              random-effects distribution, with Pr(biased) = pi_bias (or a
#              logistic regression on study characteristics).
#   bc_jung    Bias-adjusted model (Jung & Aloe, 2026): as bc_verde, but bias
#              status follows the risk-of-bias rating (low = unbiased,
#              high = biased, unclear = biased with probability pi_bias).
#   copas      Robust Bayesian Copas selection model (Bai et al., 2021), with
#              any re_dist for the study effects.
#   selection  Step-function selection model (Vevea & Hedges, 1995).
#   mixture    Meta-analytic mixture model (Maier, 2025), optionally with
#              selection. See selection_models.R.
#
# Model-specific settings are passed to bayesma() through `bias_control`.

bias_defaults <- function(model_type) {
  switch(
    model_type,
    pet_peese = list(
      method = "conditional",
      threshold = 0.95,
      pet_prior = "normal(0, 5)",
      peese_prior = "normal(0, 10)"),
    bc_verde = list(
      direction = NULL,
      mu_beta_prior = "normal(0, 1)",
      pi_prior = NULL,
      K = NULL,
      nu = 0.5,
      mods = NULL,
      alpha_prior = "normal(0, 3)"),
    bc_jung = list(
      direction = NULL,
      mu_beta_prior = "normal(0, 1)",
      pi_prior = NULL,
      p_unclear = NULL,
      K = NULL,
      nu = 0.5),
    copas = list(
      gamma0_range = c(-2, 2),
      gamma1_max = NULL,
      gamma0_prior = NULL,
      gamma1_prior = NULL,
      rho_prior = NULL),
    selection = ,
    mixture = ,
    outlier = selmix_defaults(model_type),
    list())
}

resolve_bias_control <- function(model_type, bias_control, benefit, rob = NULL, se = NULL) {

  defaults <- bias_defaults(model_type)
  if (length(defaults) == 0) {
    if (length(bias_control) > 0) {
      cli::cli_warn("{.arg bias_control} is ignored for {.code model_type = \"{model_type}\"}.")
    }
    return(NULL)
  }

  bad <- setdiff(names(bias_control), names(defaults))
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "Unknown {.arg bias_control} setting{?s} for {.val {model_type}}: {.val {bad}}.",
      "i" = "Available: {.val {names(defaults)}}."))
  }

  ctrl <- utils::modifyList(defaults, bias_control, keep.null = TRUE)

  if (model_type == "pet_peese") {
    ctrl$method <- rlang::arg_match0(ctrl$method, c("conditional", "pet", "peese"), arg_nm = "bias_control$method")
  }

  if (is_bc(model_type)) {
    # Default: bias exaggerates benefit
    ctrl$direction <- ctrl$direction %||% (if (benefit == "higher") "positive" else "negative")
    ctrl$direction <- rlang::arg_match0(ctrl$direction, c("positive", "negative"), arg_nm = "bias_control$direction")
    ctrl$sign <- if (ctrl$direction == "positive") 1 else -1

    if (!is.numeric(ctrl$nu) && !is.character(ctrl$nu)) {
      cli::cli_abort("{.code bias_control$nu} must be a number (fixed) or a Stan prior string.")
    }

    # pi_bias prior: user string > elicited from risk-of-bias counts (K) > Beta(1, 1)
    if (is.null(ctrl$pi_prior)) {
      ctrl$pi_prior <- if (!is.null(ctrl$K) && !is.null(rob)) {
        n_bias <- sum(rob == 2) + sum(rob == 1) / 2
        elicit_bias_prior(n_bias, length(rob), ctrl$K)
      } else {
        "beta(1, 1)"
      }
    }
  }

  if (is_selmix(model_type)) ctrl <- resolve_selmix_control(ctrl, model_type, benefit)

  if (model_type == "copas") {
    if (length(ctrl$gamma0_range) != 2 || diff(ctrl$gamma0_range) <= 0) {
      cli::cli_abort("{.code bias_control$gamma0_range} must be {.code c(lower, upper)}.")
    }
    ctrl$gamma1_max <- ctrl$gamma1_max %||% max(se)
  }

  ctrl
}

# ---- Prior elicitation for the probability of bias ---------------------------
# Verde (2021) / Jung & Aloe (2026): Beta(a0, a1) with 90th percentile at
# n_bias / n and median at (n_bias - K) / n. Larger K = more scepticism that
# studies flagged at risk of bias really are biased.

#' Elicit a beta prior for the probability of bias
#'
#' Finds the Beta(a0, a1) prior for the proportion of biased studies whose 90th
#' percentile is `n_bias / n` and whose median is `(n_bias - K) / n`
#' (Verde, 2021; Jung & Aloe, 2026). Larger `K` expresses more scepticism that
#' studies rated at risk of bias really are biased. Used by the `bc_verde` and
#' `bc_jung` models when `bias_control$K` is set.
#'
#' @param n_bias Number of studies judged at risk of bias.
#' @param n Total number of studies.
#' @param K Scepticism constant; see Description.
#' @param as_string If `TRUE` (default), return a Stan prior string such as
#'   `"beta(1.2, 3.4)"`; otherwise a named numeric vector `c(a0, a1)`.
#'
#' @returns A string or a named numeric vector.
#' @examples
#' elicit_bias_prior(n_bias = 6, n = 12, K = 2)
#' elicit_bias_prior(n_bias = 6, n = 12, K = 2, as_string = FALSE)
#' @export
elicit_bias_prior <- function(n_bias, n, K = 1, as_string = TRUE) {

  q90 <- n_bias / n
  q50 <- (n_bias - K) / n

  if (!(0 < q50 && q50 < q90 && q90 < 1)) {
    cli::cli_abort("Need 0 < (n_bias - K) / n < n_bias / n < 1 (got median {round(q50, 3)}, 90th percentile {round(q90, 3)}).")
  }

  loss <- \(p) {
    a <- exp(p)
    (stats::qbeta(0.5, a[1], a[2]) - q50)^2 + (stats::qbeta(0.9, a[1], a[2]) - q90)^2
  }

  ab <- stats::optim(c(0, 0), loss, method = "Nelder-Mead",
                     control = list(reltol = 1e-14, maxit = 5000))$par |>
    exp() |>
    round(2)

  if (as_string) as.character(glue::glue("beta({ab[1]}, {ab[2]})")) else rlang::set_names(ab, c("a0", "a1"))
}

# ---- Risk of bias coding -----------------------------------------------------
# 0 = low, 1 = unclear / some concerns / moderate, 2 = high / serious / critical

rob_code <- function(x) {

  v <- tolower(trimws(as.character(x)))

  code <- dplyr::case_when(
    v %in% c("low", "0") ~ 0L,
    v %in% c("unclear", "some concerns", "some", "moderate", "1") ~ 1L,
    v %in% c("high", "serious", "critical", "2") ~ 2L,
    .default = NA_integer_)

  if (anyNA(code)) {
    cli::cli_abort(c(
      "Unrecognised risk-of-bias rating{?s}: {.val {unique(x[is.na(code)])}}.",
      "i" = "Use low / unclear (some concerns, moderate) / high (serious, critical)."))
  }
  code
}

# ---- Bias-corrected (Verde; Jung & Aloe) -------------------------------------
# Integrating theta_i and beta_i out:
#   unbiased: y_i ~ N(mu, tau^2 + se_i^2)
#   biased:   y_i ~ N(mu + s * mu_beta, tau^2 / q_i + se_i^2),  q_i ~ Beta(nu, 1)
# Study effects theta_i (bias-corrected) and bias indicators I_i are drawn in
# generated quantities from their full conditionals.

bc_stan_data <- function(model_type, ctrl, rob, S, bias_mods_info = NULL) {

  rob <- if (model_type == "bc_verde") rep(1L, S) else rob

  c(list(rob = as.array(rob), bias_sign = ctrl$sign),
    if (!is.null(bias_mods_info)) list(K_b = ncol(bias_mods_info$X), X_b = bias_mods_info$X),
    if (is.numeric(ctrl$nu)) list(nu_q = ctrl$nu),
    if (is.numeric(ctrl$p_unclear)) list(pi_bias = ctrl$p_unclear))
}

build_bc_code <- function(ctrl, mu_prior, tau_prior, has_bias_mods = FALSE) {

  nu_fixed <- is.numeric(ctrl$nu)
  pi_fixed <- is.numeric(ctrl$p_unclear)

  functions <- c(
    "real bc_lp0(real y, real se, real mu, real tau) {",
    "  return normal_lpdf(y | mu, sqrt(square(tau) + square(se)));",
    "}",
    "real bc_lp1(real y, real se, real mu_biased, real tau, real q) {",
    "  return normal_lpdf(y | mu_biased, sqrt(square(tau) / q + square(se)));",
    "}",
    "real bc_loglik(real y, real se, int rob, real p, real mu, real mu_biased, real tau, real q) {",
    "  if (rob == 0) return bc_lp0(y, se, mu, tau);",
    "  if (rob == 2) return bc_lp1(y, se, mu_biased, tau, q);",
    "  return log_mix(p, bc_lp1(y, se, mu_biased, tau, q), bc_lp0(y, se, mu, tau));",
    "}",
    "real bc_resp(real y, real se, int rob, real p, real mu, real mu_biased, real tau, real q) {",
    "  if (rob == 0) return 0;",
    "  if (rob == 2) return 1;",
    "  real l1 = log(p) + bc_lp1(y, se, mu_biased, tau, q);",
    "  real l0 = log1m(p) + bc_lp0(y, se, mu, tau);",
    "  return exp(l1 - log_sum_exp(l1, l0));",
    "}")

  data <- c(
    "int<lower=1> S;",
    "vector[S] y;",
    "vector<lower=0>[S] se;",
    "array[S] int<lower=0, upper=2> rob;   // 0 = low, 1 = unclear / unknown, 2 = high",
    "real bias_sign;                        // direction of bias: +1 or -1",
    if (has_bias_mods) c("int<lower=1> K_b;", "matrix[S, K_b] X_b;"),
    if (nu_fixed) "real<lower=0> nu_q;",
    if (pi_fixed) "real<lower=0, upper=1> pi_bias;")

  parameters <- c(
    "real mu;",
    "real<lower=0> tau;",
    "real<lower=0> mu_beta;",
    "vector<lower=0, upper=1>[S] q;",
    if (has_bias_mods) c("real alpha0;", "vector[K_b] alpha_b;")
    else if (!pi_fixed) "real<lower=0, upper=1> pi_bias;",
    if (!nu_fixed) "real<lower=0> nu_q;")

  tp <- c(
    "real mu_biased = mu + bias_sign * mu_beta;",
    if (has_bias_mods) "vector[S] pi_i = inv_logit(alpha0 + X_b * alpha_b);"
    else "vector[S] pi_i = rep_vector(pi_bias, S);")

  model <- c(
    glue::glue("mu ~ {mu_prior};"),
    glue::glue("tau ~ {tau_prior};"),
    glue::glue("mu_beta ~ {ctrl$mu_beta_prior};"),
    if (has_bias_mods) c(
      glue::glue("alpha0 ~ {ctrl$alpha_prior};"),
      glue::glue("alpha_b ~ {ctrl$alpha_prior};"))
    else if (!pi_fixed) glue::glue("pi_bias ~ {ctrl$pi_prior};"),
    if (!nu_fixed) glue::glue("nu_q ~ {ctrl$nu};"),
    "q ~ beta(nu_q, 1);",
    "for (i in 1:S) {",
    "  target += bc_loglik(y[i], se[i], rob[i], pi_i[i], mu, mu_biased, tau, q[i]);",
    "}")

  gq <- c(
    "real theta_new = mu + tau * normal_rng(0, 1);",
    "real n_unbiased = 0;                   // expected number of unbiased studies (N+)",
    "real bimodal = mu_beta > 2 * tau;      // Verde (2021) two-component diagnostic",
    "vector[S] p_biased;                    // Pr(study i biased | data)",
    "array[S] int I_bias;",
    "vector[S] theta;                       // bias-corrected study effects",
    "vector[S] y_rep;",
    "vector[S] log_lik;",
    "for (i in 1:S) {",
    "  real tau2 = square(tau);",
    "  real v;",
    "  real k;",
    "  real vp;",
    "  n_unbiased += rob[i] == 0 ? 1 : (rob[i] == 2 ? 0 : 1 - pi_i[i]);",
    "  log_lik[i] = bc_loglik(y[i], se[i], rob[i], pi_i[i], mu, mu_biased, tau, q[i]);",
    "  p_biased[i] = bc_resp(y[i], se[i], rob[i], pi_i[i], mu, mu_biased, tau, q[i]);",
    "  I_bias[i] = bernoulli_rng(p_biased[i]);",
    "  v = I_bias[i] ? tau2 / q[i] + square(se[i]) : tau2 + square(se[i]);",
    "  k = tau2 / v;",
    "  theta[i] = mu + k * (y[i] - (I_bias[i] ? mu_biased : mu)) + sqrt(fmax(tau2 * (1 - k), 0)) * normal_rng(0, 1);",
    "  // replicate: theta_i^B from its full conditional given I_i, then sampling error",
    "  vp = I_bias[i] ? tau2 / q[i] : tau2;",
    "  y_rep[i] = normal_rng((I_bias[i] ? mu_biased : mu) + vp / (vp + square(se[i])) * (y[i] - (I_bias[i] ? mu_biased : mu))",
    "                        + sqrt(vp * square(se[i]) / (vp + square(se[i]))) * normal_rng(0, 1), se[i]);",
    "}")

  list(
    functions = functions,
    data = data,
    parameters = parameters,
    transformed_parameters = tp,
    model = model,
    generated_quantities = gq) |>
    purrr::imap_chr(\(lines, nm) paste0(gsub("_", " ", nm), " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}

# ---- PET-PEESE ---------------------------------------------------------------
# One Stan program (RE meta-regression with one moderator X = se or se^2,
# uncentred so mu is the effect at se = 0), sampled once (PET) or twice
# (PET, then PEESE if the PET intercept is credibly non-zero).

fit_pet_peese <- function(stan_data, ctrl, mu_prior, tau_prior, re_dist,
                          nu_prior, alpha_prior, w_prior, lambda_prior, ...,
                          .code_for = NULL) {

  code_for <- .code_for %||% \(slope_prior) build_stan_code(
    NULL, "two_stage", "random_effect", mu_prior, tau_prior, NULL,
    re_dist, nu_prior, alpha_prior, "none", "student_t(3, 0, 1)",
    has_mods = TRUE, beta_prior = slope_prior,
    w_prior = w_prior, lambda_prior = lambda_prior)

  run <- \(type) {
    x <- if (type == "PET") stan_data$se else stan_data$se^2
    sd_k <- c(stan_data, list(K = 1L, X = matrix(x, ncol = 1)))
    code <- code_for(if (type == "PET") ctrl$pet_prior else ctrl$peese_prior)
    list(fit = fit_stan(code, sd_k, ...), code = code, stan_data = sd_k)
  }

  pet <- if (ctrl$method != "peese") run("PET")

  p_pet <- if (!is.null(pet)) {
    mu <- as.vector(posterior::extract_variable(pet$fit$draws("mu"), "mu"))
    max(mean(mu > 0), mean(mu < 0))
  } else {
    NA_real_
  }

  selected <- switch(
    ctrl$method,
    pet = "PET",
    peese = "PEESE",
    conditional = if (p_pet > ctrl$threshold) "PEESE" else "PET")

  peese <- if (selected == "PEESE") run("PEESE")

  intercepts <- list(PET = pet, PEESE = peese) |>
    purrr::compact() |>
    purrr::imap(\(m, nm) {
      m$fit$summary(c("mu", "beta[1]"), "median", ~ posterior::quantile2(.x, c(0.025, 0.975))) |>
        tibble::as_tibble() |>
        dplyr::mutate(variable = dplyr::if_else(variable == "mu", "intercept", "slope"))
    }) |>
    purrr::list_rbind(names_to = "model")

  chosen <- if (selected == "PET") pet else peese

  list(
    fit = chosen$fit,
    code = chosen$code,
    stan_data = chosen$stan_data,
    info = list(
      selected = selected,
      method = ctrl$method,
      p_pet = p_pet,
      threshold = ctrl$threshold,
      estimates = intercepts,
      fits = list(PET = pet$fit, PEESE = peese$fit)))
}

# ---- Bias parameters reported by summary / print / table ---------------------
# variable = output name, stan = Stan name, effect = on the effect scale
# (exponentiated for ratio measures)

bias_vars_tbl <- function(model_type, meta) {

  ctrl <- meta$bias

  tbl <- switch(
    model_type,
    pet_peese = tibble::tibble(
      stan = "beta[1]",
      variable = "pp_slope",
      label = if (identical(meta$pet_peese$selected, "PEESE")) "PEESE slope (SE^2)" else "PET slope (SE)",
      effect = FALSE),
    bc_verde = ,
    bc_jung = {
      pi_param <- is.null(meta$bias_mods_info) && !is.numeric(ctrl$p_unclear)
      dplyr::bind_rows(
        tibble::tibble(
          stan = c("mu_biased", "mu_beta"),
          variable = c("mu_biased", "mu_beta"),
          label = c("Biased-component mean", "Mean bias (mu_beta)"),
          effect = c(TRUE, FALSE)),
        if (pi_param) tibble::tibble(
          stan = "pi_bias",
          variable = "pi_bias",
          label = if (model_type == "bc_jung") "Pr(biased | unclear RoB)" else "Pr(study biased)",
          effect = FALSE),
        if (!is.numeric(ctrl$nu)) tibble::tibble(
          stan = "nu_q", variable = "nu_q", label = "nu (quality weights)", effect = FALSE),
        if (!is.null(meta$bias_mods_info)) tibble::tibble(
          stan = c("alpha0", sprintf("alpha_b[%d]", seq_along(meta$bias_mods_info$names))),
          variable = c("a0_bias", paste0("a_", meta$bias_mods_info$names)),
          label = c("Bias logit: intercept", paste0("Bias logit: ", meta$bias_mods_info$names)),
          effect = FALSE),
        tibble::tibble(
          stan = c("n_unbiased", "bimodal"),
          variable = c("n_unbiased", "bimodal"),
          label = c("Effective unbiased studies (N+)", "Pr(|mu_beta| > 2 tau)"),
          effect = FALSE))
    },
    copas = tibble::tibble(
      stan = c("rho", "gamma0", "gamma1"),
      variable = c("rho", "gamma0", "gamma1"),
      label = c("Selection correlation (rho)", "Selection: gamma0", "Selection: gamma1"),
      effect = FALSE),
    selection = ,
    mixture = ,
    outlier = selmix_vars_tbl(model_type, ctrl),
    NULL)

  tbl
}

# Bias-regression coefficients back to per-unit change on the covariate scale
rescale_bias_alpha <- function(est, bias_mods_info) {
  if (is.null(bias_mods_info)) return(est)
  scl <- rlang::set_names(bias_mods_info$scale, paste0("a_", bias_mods_info$names))
  est |>
    dplyr::mutate(
      .s = dplyr::coalesce(unname(scl[variable]), 1),
      dplyr::across(c(mean, median, sd, q2.5, q97.5), \(v) v / .s)) |>
    dplyr::select(-.s)
}

# ---- Publication-bias magnitude (Bai et al., 2021) ---------------------------
# D = Hellinger distance between the posterior of mu under a selection model
# and under the same model without selection: Copas vs rho = 0 (random
# effects, same re_dist); selection vs random effects; mixture with vs
# without selection. 0-0.25 negligible, 0.25-0.5 moderate, 0.5-0.75 high,
# 0.75-1 very high.

#' Magnitude of publication bias
#'
#' Computes the Hellinger distance \eqn{D} between the posterior of `mu` (or
#' `tau`) under a selection model and under the same model without selection
#' (Bai et al., 2021): Copas versus \eqn{\rho = 0}, a step-function selection
#' model versus random effects, or a mixture/outlier model with versus without
#' selection. \eqn{D} of 0-0.25 is read as negligible, 0.25-0.5 moderate,
#' 0.5-0.75 high and 0.75-1 very high.
#'
#' @param x A `bayesma` fit with `model_type = "copas"` or `"selection"`, or
#'   `"mixture"` / `"outlier"` with `bias_control$selection = TRUE`.
#' @param ref Optional reference fit without selection. If `NULL`, it is fitted
#'   with [refit_bayesma()].
#' @param par Parameter to compare: `"mu"` or `"tau"`.
#' @param n_grid Number of grid points for the kernel density estimates.
#'
#' @returns An object of class `bayesma_pub_bias_d` holding `D`, its
#'   `magnitude`, a summary of the selection parameters, the draws from both
#'   models and the reference fit. It has `print()` and `plot()` methods.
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
#' fit_copas <- refit_bayesma(fit, model_type = "copas")
#' d <- pub_bias_d(fit_copas)
#' d
#' plot(d)
#' }
#' @export
pub_bias_d <- function(x, ref = NULL, par = c("mu", "tau"), n_grid = 2048) {

  stopifnot(inherits(x, "bayesma"))
  par <- rlang::arg_match(par)

  mt <- x$meta$model_type
  sel_fit <- mt %in% c("copas", "selection") || (mt %in% c("mixture", "outlier") && isTRUE(x$meta$bias$selection))
  if (!sel_fit) {
    cli::cli_abort("{.fn pub_bias_d} needs a selection model: {.code model_type} = {.val copas}, {.val selection}, or {.val mixture} / {.val outlier} with {.code bias_control$selection = TRUE}.")
  }

  model_nm <- switch(mt, copas = "Copas", selection = "selection model", mixture = "mixture with selection",
                     outlier = "outlier model with selection")
  ref_nm <- switch(mt, copas = "rho = 0", selection = "no selection", mixture = "mixture, no selection",
                   outlier = "outlier model, no selection")

  if (is.null(ref)) {
    cli::cli_inform("Fitting the {ref_nm} reference model.")
    ref <- if (mt %in% c("mixture", "outlier")) {
      ctrl <- x$call$bias_control %||% list()
      ctrl$selection <- FALSE
      ctrl[c("steps", "sides", "omega", "direction")] <- NULL
      refit_bayesma(x, bias_control = ctrl)
    } else {
      refit_bayesma(x, model_type = "random_effect", bias_control = list())
    }
  }

  draw <- \(m) as.vector(posterior::extract_variable(m$fit$draws(par), par))
  a <- draw(x)
  b <- draw(ref)

  rng <- range(c(a, b))
  pad <- 0.1 * diff(rng)
  grid <- seq(rng[1] - pad, rng[2] + pad, length.out = n_grid)
  dens <- \(v) stats::approx(stats::density(v, n = n_grid), xout = grid, rule = 2)$y |> pmax(0)

  fa <- dens(a)
  fb <- dens(b)
  bc <- sum(sqrt(fa * fb)) * diff(grid[1:2])
  D <- sqrt(max(0, 1 - min(bc, 1)))

  magnitude <- cut(D, c(-Inf, 0.25, 0.5, 0.75, Inf),
                   labels = c("negligible", "moderate", "high", "very high")) |>
    as.character()

  sel_par <- if (mt == "copas") "rho" else sprintf("omega[%d]", seq_along(x$meta$bias$steps))
  sel_summ <- x$fit$summary(sel_par, "median", ~ posterior::quantile2(.x, c(0.025, 0.975))) |>
    tibble::as_tibble() |>
    dplyr::mutate(label = if (mt == "copas") "rho" else selmix_omega_labels(x$meta$bias))

  structure(
    list(
      D = D,
      magnitude = magnitude,
      par = par,
      selection = sel_summ,
      draws = tibble::tibble(
        model = rep(c(sprintf("After bias correction (%s)", model_nm), sprintf("Before bias correction (%s)", ref_nm)),
                    c(length(a), length(b))),
        value = c(a, b)),
      ref = ref,
      measure_props = x$meta$measure_props),
    class = "bayesma_pub_bias_d")
}

#' @export
print.bayesma_pub_bias_d <- function(x, digits = 2, ...) {
  cat("Publication bias magnitude (Hellinger distance, ", x$par, ")\n", sep = "")
  cat("  D = ", sprintf(paste0("%.", digits, "f"), x$D), " (", x$magnitude, ")\n", sep = "")
  x$selection |>
    dplyr::select(label, median, q2.5, q97.5) |>
    purrr::pwalk(\(label, median, q2.5, q97.5) cat(sprintf("  %s: %.2f [%.2f, %.2f]\n", label, median, q2.5, q97.5)))
  cat("  Cutoffs: 0.25 / 0.5 / 0.75 = moderate / high / very high.\n")
  invisible(x)
}

#' @export
plot.bayesma_pub_bias_d <- function(x, ...) {

  lab <- if (x$par == "mu" && x$measure_props$log_scale) paste0("log ", x$measure_props$label) else x$par

  ggplot2::ggplot(x$draws, ggplot2::aes(x = value, colour = model, linetype = model)) +
    ggplot2::geom_density(linewidth = 0.8) +
    ggplot2::scale_colour_manual(values = c("#B2182B", "#2166AC")) +
    ggplot2::scale_linetype_manual(values = c("solid", "dashed")) +
    ggplot2::labs(
      title = sprintf("Posterior of %s before and after bias correction", x$par),
      subtitle = sprintf("D = %.2f (%s publication bias)", x$D, x$magnitude),
      x = lab, y = "Posterior density", colour = NULL, linetype = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

# ---- Display helpers ---------------------------------------------------------

model_label <- function(model_type, meta = NULL) {
  switch(
    model_type,
    random_effect = "Random Effects",
    common_effect = "Common Effect",
    pet_peese = paste0("PET-PEESE (", meta$pet_peese$selected %||% "PET", ")"),
    bc_verde = "Bias-Corrected (Verde)",
    bc_jung = "Bias-Adjusted (Jung & Aloe)",
    copas = "Robust Bayesian Copas Selection",
    selection = "Step-Function Selection (Vevea-Hedges)",
    mixture = paste0(
      meta$bias$components %||% 2, "-Component Mixture",
      if (isTRUE(meta$bias$selection)) " with Selection"),
    outlier = paste0("Outlier Mixture", if (isTRUE(meta$bias$selection)) " with Selection"))
}

bias_prior_lines <- function(meta) {

  ctrl <- meta$bias
  mt <- meta$model_type

  out <- switch(
    mt,
    pet_peese = c(b = paste(
      format_prior(if (identical(meta$pet_peese$selected, "PEESE")) ctrl$peese_prior else ctrl$pet_prior),
      "(slope)")),
    bc_verde = ,
    bc_jung = c(
      mu_beta = format_prior(ctrl$mu_beta_prior, lower_bound = TRUE),
      pi_bias = if (!is.null(meta$bias_mods_info)) {
        paste0("inv_logit(a0 + x_i'a), a ~ ", format_prior(ctrl$alpha_prior))
      } else if (is.numeric(ctrl$p_unclear)) {
        paste0("fixed at ", ctrl$p_unclear)
      } else {
        format_prior(ctrl$pi_prior)
      },
      q_i = paste0("Beta(nu, 1), nu ", if (is.numeric(ctrl$nu)) paste("=", ctrl$nu) else paste("~", format_prior(ctrl$nu)))),
    copas = c(
      gamma0 = ctrl$gamma0_prior %||% sprintf("Uniform(%g, %g)", ctrl$gamma0_range[1], ctrl$gamma0_range[2]),
      gamma1 = ctrl$gamma1_prior %||% sprintf("Uniform(0, %.3g)", ctrl$gamma1_max),
      rho = ctrl$rho_prior %||% "Uniform(-1, 1)"),
    selection = ,
    mixture = ,
    outlier = c(
      pi = if (mt == "outlier") paste(format_prior(ctrl$pi_prior), "(outlier proportion)"),
      delta = if (mt == "outlier") paste(format_prior(ctrl$delta_prior, lower_bound = TRUE), "(tau_out - tau)"),
      mu_gap = if (!is.null(ctrl$gap_prior)) paste(format_prior(ctrl$gap_prior, lower_bound = TRUE), "(gaps between means)"),
      w = if (mt == "mixture" && ctrl$components > 1) sprintf("Dirichlet(%g)", ctrl$dirichlet_alpha %||% 1),
      omega = if (isTRUE(ctrl$selection)) {
        if (ctrl$omega == "monotone") "cumulative sum of Dirichlet(1) (monotone)" else "Uniform(0, 1)"
      }),
    NULL)

  if (!is.null(meta$bias_mods_info)) names(out)[names(out) == "pi_bias"] <- "pi_i"
  out
}

print_bias_notes <- function(x) {

  m <- x$meta
  props <- m$measure_props
  tf <- if (props$log_scale) exp else identity

  switch(
    m$model_type,
    pet_peese = {
      pp <- m$pet_peese
      if (pp$method == "conditional") {
        cat(sprintf("  PET intercept non-zero: Pr = %.3f (threshold %.2f) -> %s used.\n",
                    pp$p_pet, pp$threshold, pp$selected))
      } else {
        cat("  ", pp$selected, " requested (no conditional selection).\n", sep = "")
      }
      pp$estimates |>
        dplyr::filter(variable == "intercept") |>
        purrr::pwalk(\(model, variable, median, q2.5, q97.5) {
          cat(sprintf("  %-5s intercept: %.2f [%.2f, %.2f]\n", model, tf(median), tf(q2.5), tf(q97.5)))
        })
    },
    bc_verde = ,
    bc_jung = {
      cat("  Bias direction: ", m$bias$direction, " (mu_biased = mu ",
          if (m$bias$sign > 0) "+" else "-", " mu_beta); mu_beta is on the analysis scale.\n", sep = "")
      cat("  Per-study Pr(biased) is in `forest_df$pr_bias`.\n")
    },
    selection = ,
    mixture = ,
    outlier = print_selmix_notes(x),
    copas = cat("  rho > 0: larger effects more likely published; rho < 0: smaller effects more likely published.\n",
                "  See pub_bias_d() for the D measure.\n", sep = ""),
    invisible(NULL))
}

# Section heading of each bias parameter (models without a `group` column
# report everything under one heading)
bias_var_groups <- function(bias_vars, default = "Bias Model") {
  if ("group" %in% names(bias_vars)) bias_vars$group else rep(default, nrow(bias_vars))
}
