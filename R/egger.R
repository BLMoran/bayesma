# ---- Bayesian Egger's regression test ---------------------------------------
# Shi, Chu & Lin (2020). Egger-type regression y_i = alpha + beta * s_i + e_i,
# where a slope beta away from 0 indicates small-study effects.
#
# method = "latent" (OR only): s_i is the latent "true" SE of the log OR,
#   sigma_i = sqrt(1 / (n0 p0 (1 - p0)) + 1 / (n1 p1 (1 - p1))), with the
#   true event rates p0, p1 from a Bayesian random-effects model of the 2x2
#   tables (Smith et al., 1995). This removes the intrinsic association
#   between log ORs and their sample SEs that inflates Egger's false positive
#   rate when ORs are away from 1.
# method = "sample": s_i is the reported (sample) SE; any measure.
#
# heterogeneity = "multiplicative": e_i ~ N(0, kappa^2 s_i^2) (classic Egger)
#                 "additive":       e_i ~ N(0, s_i^2 + gamma^2)
# Shi et al. found the multiplicative version better powered.

#' Bayesian Egger's regression test
#'
#' Tests for small-study effects with the Bayesian Egger regression of Shi, Chu
#' & Lin (2020), \eqn{y_i = \alpha + \beta s_i + e_i}, where a slope
#' \eqn{\beta} away from zero indicates small-study effects.
#'
#' With `method = "latent"` (OR only, the default for OR), \eqn{s_i} is the
#' latent true standard error of the log OR, computed from the true event rates
#' of a Bayesian random-effects model of the 2x2 tables. This removes the
#' intrinsic correlation between log ORs and their sample standard errors that
#' inflates the false-positive rate of the classic test. With
#' `method = "sample"`, \eqn{s_i} is the reported standard error.
#'
#' With `arm_var`, the data have one row per study and arm, each intervention arm
#' gives one contrast, and contrasts of a study keep their within-study
#' covariance. This uses `method = "sample"`.
#'
#' @inheritParams bayesma
#' @param data A data frame with one row per study, or a `bayesma` fit, whose
#'   data and column mapping are reused.
#' @param method `"latent"` or `"sample"`. `NULL` (default) uses `"latent"`
#'   for OR and `"sample"` otherwise, or when `design_effect` or `arm_var` is
#'   given.
#' @param heterogeneity Residual model: `"multiplicative"`
#'   (\eqn{e_i \sim N(0, \kappa^2 s_i^2)}, the classic Egger form) or
#'   `"additive"` (\eqn{e_i \sim N(0, s_i^2 + \gamma^2)}).
#' @param level Credible level used to decide whether the slope excludes zero.
#' @param alpha_prior,beta_prior Priors for the intercept and slope.
#' @param kappa_prior Prior for the multiplicative dispersion.
#' @param gamma_prior Prior for the additive heterogeneity SD.
#' @param d_prior,tau_prior,baseline_prior `method = "latent"` only: priors for
#'   the mean log OR, its between-study SD and the control-arm log odds in the
#'   random-effects model of the 2x2 tables.
#' @param backend Stan interface used to sample; see [bayesma()]. For a
#'   `bayesma` fit, defaults to the backend that fit used.
#' @param ... Sampler arguments passed to the backend, e.g. `chains`,
#'   `iter_sampling`, `adapt_delta`, `seed`.
#'
#' @returns An object of class `bayesma_egger` with the fit, a summary of the
#'   intercept and slope, and a one-line conclusion. It has `print()` and
#'   `plot()` methods.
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
#' eg <- egger(fit)
#' eg
#' plot(eg)
#' }
#' @export
egger <- function(data,
                  measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
                  study_var,
                  year_var = NULL,
                  method = NULL,
                  heterogeneity = c("multiplicative", "additive"),
                  level = 0.90,
                  alpha_prior = "normal(0, 10)",
                  beta_prior = "normal(0, 10)",
                  kappa_prior = "normal(0, 2)",
                  gamma_prior = "normal(0, 1)",
                  d_prior = "normal(0, 10)",
                  tau_prior = "normal(0, 1)",
                  baseline_prior = "normal(0, 10)",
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
                  ...) {

  # ---- bayesma fit: reuse its data and column mapping ----
  if (inherits(data, "bayesma")) {
    x <- data
    keep <- setdiff(names(x$settings$cols), "rob_var")
    extra <- as.list(match.call())[-1]
    extra <- extra[setdiff(names(extra), c("data", "measure", "control", keep))]
    extra$backend <- extra$backend %||% x$meta$backend
    call <- rlang::call2(egger, data = x$input_data, measure = x$meta$measure,
                         control = x$settings$args$control, !!!x$settings$cols[keep], !!!extra)
    return(eval(call, parent.frame()))
  }

  measure <- rlang::arg_match(measure)
  heterogeneity <- rlang::arg_match(heterogeneity)
  backend <- rlang::arg_match(backend)
  check_backend(backend)
  deff_q <- rlang::enquo(design_effect)
  has_deff <- !rlang::quo_is_null(deff_q)
  arm_q <- rlang::enquo(arm_var)
  has_arms <- !rlang::quo_is_null(arm_q)
  method <- method %||% (if (measure == "OR" && !has_deff && !has_arms) "latent" else "sample")
  method <- rlang::arg_match(method, c("latent", "sample"))

  if (method == "latent" && measure != "OR") {
    cli::cli_abort("{.code method = \"latent\"} is only available for {.code measure = \"OR\"}.")
  }
  if (method == "latent" && has_arms) {
    cli::cli_abort(c(
      "{.code method = \"latent\"} cannot use {.arg arm_var}.",
      "i" = "Use {.code method = \"sample\"}."))
  }
  if (method == "latent" && has_deff) {
    cli::cli_abort(c(
      "{.code method = \"latent\"} cannot use {.arg design_effect}.",
      "i" = "Effective counts are not whole numbers. Use {.code method = \"sample\"}."))
  }
  if (!is.numeric(level) || length(level) != 1 || level <= 0 || level >= 1) {
    cli::cli_abort("{.arg level} must be a single number in (0, 1).")
  }

  props <- get_measure_properties(measure)

  if (has_arms) {
    if (!measure %in% multiarm_measures) {
      cli::cli_abort("{.arg arm_var} is available for {.val {multiarm_measures}}, not {.val {measure}}.")
    }
    if (is.null(control)) {
      cli::cli_abort("{.arg arm_var} needs {.arg control}, the value that identifies the control arm.")
    }
    setup <- multiarm_setup(
      data, measure,
      study = rlang::enquo(study_var), year = rlang::enquo(year_var), arm = arm_q, control = control,
      events = rlang::enquo(events), n = rlang::enquo(n), mean = rlang::enquo(mean),
      sd = rlang::enquo(sd), exposure = rlang::enquo(exposure), design_effect = deff_q)
    es <- setup$es
    arm_data <- multiarm_stan_data(setup$arms, setup$contrasts, es, setup$V, "two_stage", NULL)
    S <- arm_data$S
    if (S < 10) {
      cli::cli_warn("Only {S} studies; tests for small-study effects have low power with fewer than 10 studies.")
    }
    stan_data <- arm_data
    code <- build_egger_arm_code(heterogeneity, alpha_prior, beta_prior, kappa_prior, gamma_prior)
    fit <- fit_stan(code, stan_data, ..., backend = backend)
  } else {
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

    year_q <- rlang::enquo(year_var)
    author_nm <- rlang::as_name(cols$study_var)
    year_nm <- if (rlang::quo_is_null(year_q)) NULL else rlang::as_name(year_q)
    data <- make_authors_unique(data, study_var = author_nm, year_var = year_nm)
    cols$study_var <- rlang::quo(study_label)

    if (has_deff) {
      adjusted <- apply_design_effect(data, cols, deff_q)
      data <- adjusted$data
      cols <- adjusted$cols
    }

    es <- rlang::inject(compute_es(data, measure, !!!cols))
    S <- nrow(es)
    if (S < 10) {
      cli::cli_warn("Only {S} studies; tests for small-study effects have low power with fewer than 10 studies.")
    }

    stan_data <- c(
      list(S = S, y = es$yi),
      if (method == "latent") {
        ev <- \(q) as.array(as.integer(rlang::eval_tidy(cols[[q]], data)))
        list(e0 = ev("event_ctrl"), n0 = ev("n_ctrl"), e1 = ev("event_int"), n1 = ev("n_int"))
      } else {
        list(se = es$sei)
      })

    code <- build_egger_code(method, heterogeneity, alpha_prior, beta_prior, kappa_prior,
                             gamma_prior, d_prior, tau_prior, baseline_prior)
    fit <- fit_stan(code, stan_data, ..., backend = backend)
  }

  # ---- Summaries ----
  probs <- c((1 - level) / 2, (1 + level) / 2)
  q_names <- paste0("q", 100 * probs)

  pars <- c("beta", "alpha", if (heterogeneity == "multiplicative") "kappa" else "gamma",
            if (method == "latent") c("d", "tau"))

  estimates <- fit$summary(
    pars,
    mean = base::mean,
    median = stats::median,
    sd = stats::sd,
    ~ stats::setNames(stats::quantile(.x, probs, names = FALSE), q_names),
    "rhat", "ess_bulk", "ess_tail") |>
    tibble::as_tibble()

  beta_draws <- as.vector(posterior::extract_variable(fit$draws("beta"), "beta"))
  ci <- stats::quantile(beta_draws, probs, names = FALSE)

  side <- if (ci[1] > 0) "left" else if (ci[2] < 0) "right" else NA_character_
  conclusion <- if (is.na(side)) {
    glue::glue("No evidence of small-study effects: the {100 * level}% CrI for the slope includes 0.")
  } else {
    glue::glue("Evidence of small-study effects: the {100 * level}% CrI for the slope excludes 0 ",
               "(smaller studies show {if (side == 'left') 'larger' else 'smaller'} effects; ",
               "studies may be missing on the {side} of the funnel plot).")
  }

  funnel <- es |>
    dplyr::transmute(study = study_label, y = yi, se = sei)
  if (method == "latent") {
    sig <- fit$summary("sigma", "mean") |> tibble::as_tibble()
    funnel$sigma <- sig$mean
  }

  structure(
    list(
      fit = fit,
      estimates = estimates,
      slope = tibble::tibble(
        median = stats::median(beta_draws),
        lower = ci[1],
        upper = ci[2],
        pr_positive = base::mean(beta_draws > 0),
        pr_negative = base::mean(beta_draws < 0)),
      small_study_effects = !is.na(side),
      missing_side = side,
      conclusion = as.character(conclusion),
      funnel = funnel,
      stan_data = stan_data,
      stan_code = code,
      meta = list(
        measure = measure,
        measure_props = props,
        method = method,
        heterogeneity = heterogeneity,
        level = level,
        S = S,
        priors = list(
          alpha = alpha_prior,
          beta = beta_prior,
          kappa = if (heterogeneity == "multiplicative") kappa_prior,
          gamma = if (heterogeneity == "additive") gamma_prior,
          d = if (method == "latent") d_prior,
          tau = if (method == "latent") tau_prior,
          baseline = if (method == "latent") baseline_prior))),
    class = "bayesma_egger")
}

# ---- Stan code ---------------------------------------------------------------

# Multi-arm: contrasts of a study keep their within-study covariance
build_egger_arm_code <- function(heterogeneity, alpha_prior, beta_prior, kappa_prior, gamma_prior) {

  mult <- heterogeneity == "multiplicative"

  list(
    data = c(
      "int<lower=1> S;",
      "int<lower=1> C;",
      "array[C] int<lower=1, upper=S> contrast_study;",
      "array[S] int<lower=1> start;",
      "array[S] int<lower=1> len;",
      "vector[C] y;",
      "vector<lower=0>[C] se;",
      "matrix[C, C] V;"),
    `transformed data` = c(
      "matrix[C, C] L_V = rep_matrix(0, C, C);",
      "for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      "  L_V[a:b, a:b] = cholesky_decompose(V[a:b, a:b]);",
      "}"),
    parameters = c(
      "real alpha;",
      "real beta;",
      if (mult) "real<lower=0> kappa;" else "real<lower=0> gamma;"),
    model = c(
      glue::glue("alpha ~ {alpha_prior};"),
      glue::glue("beta ~ {beta_prior};"),
      if (mult) glue::glue("kappa ~ {kappa_prior};") else glue::glue("gamma ~ {gamma_prior};"),
      "for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      if (mult) {
        "  y[a:b] ~ multi_normal_cholesky(alpha + beta * se[a:b], kappa * L_V[a:b, a:b]);"
      } else {
        "  y[a:b] ~ multi_normal(alpha + beta * se[a:b], add_diag(V[a:b, a:b], square(gamma)));"
      },
      "}")) |>
    purrr::imap_chr(\(lines, nm) paste0(nm, " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}

build_egger_code <- function(method, heterogeneity, alpha_prior, beta_prior, kappa_prior,
                             gamma_prior, d_prior, tau_prior, baseline_prior) {

  latent <- method == "latent"
  mult <- heterogeneity == "multiplicative"
  s <- if (latent) "sigma" else "se"

  data <- c(
    "int<lower=1> S;",
    "vector[S] y;",
    if (latent) c(
      "array[S] int<lower=0> e0;",
      "array[S] int<lower=1> n0;",
      "array[S] int<lower=0> e1;",
      "array[S] int<lower=1> n1;")
    else "vector<lower=0>[S] se;")

  parameters <- c(
    "real alpha;",
    "real beta;",
    if (mult) "real<lower=0> kappa;" else "real<lower=0> gamma;",
    if (latent) c(
      "vector[S] base;                     // control-arm log odds",
      "real d;                             // overall log OR",
      "real<lower=0> tau;",
      "vector[S] eta;"))

  tp <- c(
    if (latent) c(
      "vector[S] delta = d + tau * eta;  // true log ORs",
      "vector[S] p0 = inv_logit(base);",
      "vector[S] p1 = inv_logit(base + delta);",
      "// 1 / (n p (1 - p)) on the log scale, finite for extreme log odds",
      "vector[S] sigma = sqrt(exp(-(log(to_vector(n0)) + log_inv_logit(base) + log1m_inv_logit(base)))",
      "                     + exp(-(log(to_vector(n1)) + log_inv_logit(base + delta) + log1m_inv_logit(base + delta))));"),
    if (mult) glue::glue("vector[S] s_reg = kappa * {s};")
    else glue::glue("vector[S] s_reg = sqrt(square({s}) + square(gamma));"))

  model <- c(
    glue::glue("alpha ~ {alpha_prior};"),
    glue::glue("beta ~ {beta_prior};"),
    if (mult) glue::glue("kappa ~ {kappa_prior};") else glue::glue("gamma ~ {gamma_prior};"),
    if (latent) c(
      glue::glue("base ~ {baseline_prior};"),
      glue::glue("d ~ {d_prior};"),
      glue::glue("tau ~ {tau_prior};"),
      "eta ~ std_normal();",
      "e0 ~ binomial_logit(n0, base);",
      "e1 ~ binomial_logit(n1, base + delta);"),
    glue::glue("y ~ normal(alpha + beta * {s}, s_reg);"))

  list(
    data = data,
    parameters = parameters,
    transformed_parameters = tp,
    model = model) |>
    purrr::imap_chr(\(lines, nm) paste0(gsub("_", " ", nm), " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}

# ---- Print / plot ------------------------------------------------------------

#' @export
print.bayesma_egger <- function(x, digits = 3, ...) {

  m <- x$meta
  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)
  q_cols <- grep("^q", names(x$estimates), value = TRUE)

  cat("Bayesian Egger's regression test for small-study effects\n")
  cat("    Measure:", m$measure, "\n")
  cat("    Studies:", m$S, "\n")
  cat("  Predictor:", if (m$method == "latent") "latent true SE (Shi, Chu & Lin, 2020)" else "sample SE", "\n")
  cat("     Errors:", if (m$heterogeneity == "multiplicative") "multiplicative, N(0, kappa^2 s_i^2)" else "additive, N(0, s_i^2 + gamma^2)", "\n\n")

  labels <- c(
    beta = "Slope (small-study effect)",
    alpha = "Intercept (effect at s = 0)",
    kappa = "kappa (multiplicative SD)",
    gamma = "gamma (additive SD)",
    d = "Pooled log OR (latent model)",
    tau = "tau (latent model)")

  x$estimates |>
    dplyr::transmute(
      Parameter = unname(labels[variable]),
      Median = fmt(median),
      `CrI` = paste0("[", fmt(.data[[q_cols[1]]]), ", ", fmt(.data[[q_cols[2]]]), "]"),
      Rhat = sprintf("%.2f", rhat),
      Bulk_ESS = as.integer(round(ess_bulk))) |>
    dplyr::rename(!!paste0(100 * m$level, "% CrI") := CrI) |>
    format(n = Inf) |>
    cat(sep = "\n")

  cat("\nPr(slope > 0) ", format_prob_relation(x$slope$pr_positive),
      " | Pr(slope < 0) ", format_prob_relation(x$slope$pr_negative), "\n", sep = "")
  cat(x$conclusion, "\n")

  invisible(x)
}

#' @export
plot.bayesma_egger <- function(x, ndraws = 200, ...) {

  m <- x$meta
  dr <- posterior::as_draws_df(x$fit$draws(c("alpha", "beta"))) |>
    tibble::as_tibble()
  dr <- dr[sample(nrow(dr), min(ndraws, nrow(dr))), ]

  pts <- x$funnel |>
    dplyr::select(study, y, dplyr::any_of(c("se", "sigma"))) |>
    tidyr::pivot_longer(dplyr::any_of(c("se", "sigma")), names_to = "type", values_to = "s") |>
    dplyr::mutate(type = dplyr::if_else(type == "se", "Sample SE", "Posterior latent SE"))

  s_grid <- seq(0, max(pts$s) * 1.05, length.out = 50)
  band <- purrr::map(s_grid, \(s) {
    v <- dr$alpha + dr$beta * s
    tibble::tibble(
      s = s,
      fit = stats::median(v),
      lower = stats::quantile(v, (1 - m$level) / 2, names = FALSE),
      upper = stats::quantile(v, (1 + m$level) / 2, names = FALSE))
  }) |>
    purrr::list_rbind()

  ggplot2::ggplot() +
    ggplot2::geom_ribbon(data = band, ggplot2::aes(x = s, ymin = lower, ymax = upper),
                         fill = "grey80", alpha = 0.6) +
    ggplot2::geom_line(data = band, ggplot2::aes(x = s, y = fit), linewidth = 0.8) +
    ggplot2::geom_point(data = pts, ggplot2::aes(x = s, y = y, shape = type), size = 2) +
    ggplot2::scale_shape_manual(values = c(`Sample SE` = 17, `Posterior latent SE` = 6)) +
    ggplot2::coord_flip() +
    ggplot2::scale_x_reverse() +
    ggplot2::labs(
      title = "Bayesian Egger regression",
      subtitle = x$conclusion,
      x = "Standard error",
      y = if (m$measure_props$log_scale) paste0("log ", m$measure) else m$measure,
      shape = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom", plot.subtitle = ggplot2::element_text(size = 9))
}
