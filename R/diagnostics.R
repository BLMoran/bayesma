# ---- Diagnostics -------------------------------------------------------------
# NAMESPACE needs:
#   importFrom(bayesplot, pp_check)
#   export(pp_check)
#   S3method(pp_check, bayesma)
# DESCRIPTION Imports: bayesplot, patchwork

default_pars <- function(x) {
  mt <- x$meta$model_type
  if (inherits(x, "bayesma_multi")) {
    re <- has_re(mt)
    return(c(
      "mu",
      if (re) "tau_k",
      if (x$meta$cov_type == 2) "phi"))
  }
  c("mu",
    if (has_re(mt)) "tau",
    switch(
      x$meta$re_dist %||% "normal",
      normal = NULL,
      student_t = "nu",
      skew_normal = "alpha",
      two_cluster = c("w", "lambda")),
    if (identical(x$meta$small_sample, "hksj")) "phi",
    if (!is.null(x$meta$mods_info) || mt == "pet_peese") "beta",
    if (is_bc(mt)) {
      c("mu_beta",
        if (!is.null(x$meta$bias_mods_info)) c("alpha0", "alpha_b")
        else if (!is.numeric(x$meta$bias$p_unclear)) "pi_bias",
        if (!is.numeric(x$meta$bias$nu)) "nu_q")
    },
    if (mt == "copas") c("rho", "gamma0", "gamma1"),
    if (is_selmix(mt)) {
      ctrl <- x$meta$bias
      c(if (mt == "mixture") c("mu_k", "tau_k"),
        if (mt == "mixture" && ctrl$components > 1) "w_k",
        if (mt == "outlier") c("pi_out", "delta"),
        if (isTRUE(ctrl$selection)) sprintf("omega[%d]", seq_along(ctrl$steps)))
    })
}

obs_info <- function(x) {

  props <- x$meta$measure_props
  sd <- x$stan_data

  if (inherits(x, "bayesma_multi")) {
    if (x$meta$stage == "two_stage") {
      return(list(
        y = sd$y,
        denom = rep(1, length(sd$y)),
        labels = x$meta$contrast_labels,
        x_lab = paste0(if (props$log_scale) "log ", x$meta$measure)))
    }
    denom <- switch(
      x$meta$likelihood,
      gaussian = rep(1, sd$N_arm),
      binomial = sd$n,
      poisson = sd$exposure)
    return(list(
      y = (if (x$meta$likelihood == "gaussian") sd$y_arm else sd$events) / denom,
      denom = denom,
      labels = x$meta$arm_labels,
      x_lab = switch(
        x$meta$likelihood,
        gaussian = "Arm mean",
        binomial = "Proportion (events / n)",
        poisson = "Rate (events / exposure)")))
  }

  if (x$meta$stage == "two_stage") {
    return(list(
      y = sd$y,
      denom = rep(1, length(sd$y)),
      labels = x$meta$study_labels,
      x_lab = paste0(if (props$log_scale) "log ", x$meta$measure)))
  }

  arm <- dplyr::if_else(sd$treat == 1, "Int", "Ctrl")

  # Counts are put on the proportion / rate scale so arms of different size are comparable
  denom <- switch(
    x$meta$likelihood,
    gaussian = rep(1, sd$N),
    binomial = sd$n,
    poisson = sd$exposure)

  list(
    y = (if (x$meta$likelihood == "gaussian") sd$y else sd$events) / denom,
    denom = denom,
    labels = x$meta$arm_labels %||% paste0(x$meta$study_labels[sd$study], " [", arm, "]"),
    x_lab = switch(
      x$meta$likelihood,
      gaussian = "Arm mean",
      binomial = "Proportion (events / n)",
      poisson = "Rate (events / exposure)"))
}

# ---- Posterior predictive check ----

#' Posterior predictive checks
#'
#' Compares observed arm- or study-level data with replicated data drawn from
#' the posterior predictive distribution, using 'bayesplot'.
#'
#' @param object A `bayesma` object.
#' @param type Type of check: `"dens_overlay"`, `"ecdf_overlay"`,
#'   `"intervals"` (per study) or `"stat"`.
#' @param ndraws Number of replicated datasets to overlay.
#' @param stat Summary statistic for `type = "stat"`.
#' @param ... Passed to the underlying `bayesplot::ppc_*()` function.
#'
#' @returns A ggplot object.
#' @seealso [diagnostics()].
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
#' pp_check(fit)
#' pp_check(fit, type = "intervals")
#' }
#' @export
pp_check.bayesma <- function(object,
                             type = c("dens_overlay", "ecdf_overlay", "intervals", "stat"),
                             ndraws = 50,
                             stat = "mean",
                             ...) {

  type <- rlang::arg_match(type)
  obs <- obs_info(object)

  yrep <- object$fit$draws("y_rep", format = "matrix") |>
    unclass() |>
    sweep(2, obs$denom, "/")

  sub <- yrep[sample(nrow(yrep), min(ndraws, nrow(yrep))), , drop = FALSE]

  switch(
    type,
    dens_overlay = bayesplot::ppc_dens_overlay(obs$y, sub, ...),
    ecdf_overlay = bayesplot::ppc_ecdf_overlay(obs$y, sub, ...),
    intervals = bayesplot::ppc_intervals(obs$y, yrep, x = seq_along(obs$y), ...) +
      ggplot2::scale_x_continuous(breaks = seq_along(obs$y), labels = obs$labels) +
      ggplot2::coord_flip() +
      ggplot2::labs(x = NULL, y = obs$x_lab),
    stat = bayesplot::ppc_stat(obs$y, yrep, stat = stat, ...)) +
    if (type %in% c("dens_overlay", "ecdf_overlay", "stat")) ggplot2::labs(x = obs$x_lab)
}

#' @rdname pp_check.bayesma
#' @export
pp_check.bayesma_multi <- pp_check.bayesma

# ---- MCMC diagnostics ----

#' MCMC trace and autocorrelation plots
#'
#' `trace_plot()` draws trace plots and `acf_plot()` autocorrelation plots of
#' the main model parameters, using 'bayesplot'.
#'
#' @param x A fit from [bayesma()], [bayesma_mv()] or [bayesma_long()].
#' @param pars Parameters to plot. `NULL` (default) picks the main parameters
#'   of the model (e.g. `mu`, `tau` and any shape or bias parameters).
#' @param lags Number of lags for `acf_plot()`.
#' @param combine_chains If `TRUE`, `acf_plot()` merges the chains first.
#' @param ... Passed to [bayesplot::mcmc_trace()] or [bayesplot::mcmc_acf()].
#'
#' @returns A ggplot object.
#' @seealso [diagnostics()].
#' @rdname trace_plot
#' @export
trace_plot <- function(x, pars = NULL, ...) {
  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))
  bayesplot::mcmc_trace(x$fit$draws(pars %||% default_pars(x)), ...)
}

#' @rdname trace_plot
#' @export
acf_plot <- function(x, pars = NULL, lags = 20, combine_chains = FALSE, ...) {
  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))
  dr <- x$fit$draws(pars %||% default_pars(x))
  if (combine_chains) dr <- posterior::merge_chains(dr)
  p <- bayesplot::mcmc_acf(dr, lags = lags, ...)
  if (combine_chains) p <- p + ggplot2::theme(strip.text.y = ggplot2::element_blank())
  p
}

# ---- Convergence checks ------------------------------------------------------

model_par_names <- function(x) {
  base <- c("mu", "beta", "tau", "z", "nu", "alpha", "phi", "gamma", "w", "lambda",
            "mu_beta", "pi_bias", "q", "nu_q", "alpha0", "alpha_b", "rho", "gamma0", "gamma1",
            "mu1", "mu_gap", "tau_k", "w_k", "omega_raw", "omega_free",
            "tau1", "delta", "pi_out", "L_Omega")
  vars <- posterior::variables(x$fit$draws())
  vars[sub("\\[.*$", "", vars) %in% base]
}

diagnostic_checks <- function(x) {

  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))

  fit <- x$fit
  n_draws <- posterior::ndraws(fit$draws())

  summ <- fit$summary(model_par_names(x), "rhat", "ess_bulk", "ess_tail")
  sampler <- fit$diagnostic_summary(quiet = TRUE)

  max_rhat <- max(summ$rhat, na.rm = TRUE)
  min_ess_ratio <- min(c(summ$ess_bulk, summ$ess_tail), na.rm = TRUE) / n_draws
  n_div <- sum(sampler$num_divergent)
  n_tree <- sum(sampler$num_max_treedepth)
  min_ebfmi <- min(sampler$ebfmi)

  tibble::tibble(
    check = c(
      "Rhat (all < 1.01)",
      "ESS ratio (all >= 0.1)",
      "Divergent transitions",
      "Max treedepth hits",
      "E-BFMI (all > 0.3)"),
    value = c(
      sprintf("max = %.3f", max_rhat),
      sprintf("min = %.2f", min_ess_ratio),
      if (is.na(n_div)) "n/a" else as.character(n_div),
      if (is.na(n_tree)) "n/a" else as.character(n_tree),
      if (is.na(min_ebfmi)) "n/a" else sprintf("min = %.2f", min_ebfmi)),
    pass = c(
      max_rhat < 1.01,
      min_ess_ratio >= 0.1,
      n_div == 0,
      n_tree == 0,
      min_ebfmi > 0.3))
}

checks_plot <- function(checks, engine = "nuts") {

  df <- checks |>
    dplyr::mutate(
      y = rev(seq_len(dplyr::n())),
      status = dplyr::case_when(is.na(pass) ~ "n/a", pass ~ "Pass", .default = "Fail"))

  ggplot2::ggplot(df, ggplot2::aes(y = y)) +
    ggplot2::geom_text(ggplot2::aes(x = 0, label = check), hjust = 0, size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(x = 0.55, label = value), hjust = 0, size = 3.5) +
    ggplot2::geom_text(ggplot2::aes(x = 0.82, label = status, colour = status),
                       hjust = 0, size = 3.5, fontface = "bold") +
    ggplot2::annotate("text", x = c(0, 0.55, 0.82), y = nrow(df) + 1,
                      label = c("Check", "Value", "Status"),
                      hjust = 0, size = 3.8, fontface = "bold") +
    ggplot2::annotate("segment", x = 0, xend = 1, y = nrow(df) + 0.5, yend = nrow(df) + 0.5) +
    ggplot2::scale_colour_manual(values = c(Pass = "#1B7837", Fail = "#B2182B", `n/a` = "grey50"), guide = "none") +
    ggplot2::scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::scale_y_continuous(limits = c(0.5, nrow(df) + 1.5)) +
    ggplot2::labs(title = paste0("Sampler diagnostics (", engine_label(engine), ")")) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.margin = ggplot2::margin(5, 10, 5, 10),
      plot.title = ggplot2::element_text(size = 12))
}

# ---- All diagnostics ---------------------------------------------------------

#' Model diagnostics
#'
#' Combines trace plots, a posterior predictive check, autocorrelation plots and
#' a table of sampler checks into one 'patchwork' figure. The checks are
#' \eqn{\hat{R}} < 1.01, bulk and tail ESS of at least 10% of the draws,
#' no divergent transitions, no maximum-treedepth hits and E-BFMI > 0.3.
#'
#' @param x A fit from [bayesma()], [bayesma_mv()] or [bayesma_long()].
#' @param pars Parameters for the trace and autocorrelation plots. `NULL`
#'   (default) picks the main parameters.
#' @param pp_type Type of posterior predictive check; see [pp_check.bayesma()].
#' @param lags Number of autocorrelation lags.
#' @param ndraws Number of replicated datasets in the predictive check.
#'
#' @returns A patchwork object. The sampler checks are attached as a tibble in
#'   the `"checks"` attribute.
#' @seealso [trace_plot()], [acf_plot()], [pp_check.bayesma()].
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
#' diagnostics(fit)
#' attr(diagnostics(fit), "checks")
#' }
#' @export
diagnostics <- function(x,
                        pars = NULL,
                        pp_type = c("dens_overlay", "ecdf_overlay", "intervals", "stat"),
                        lags = 20,
                        ndraws = 50) {

  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))
  pp_type <- rlang::arg_match(pp_type)

  checks <- diagnostic_checks(x)

  # bayesplot themes use a serif font; reset to the default sans used by the annotation
  font <- ggplot2::theme(
    text = ggplot2::element_text(family = ""),
    plot.title = ggplot2::element_text(family = "", size = 12))

  p_trace <- suppressMessages(trace_plot(x, pars) + ggplot2::scale_x_continuous(breaks = scales::breaks_pretty(3))) +
    ggplot2::labs(title = "Trace plots") + font
  p_pp <- pp_check.bayesma(x, type = pp_type, ndraws = ndraws) +
    ggplot2::labs(title = "Posterior predictive check") + font
  p_acf <- acf_plot(x, pars, lags = lags, combine_chains = TRUE) +
    ggplot2::labs(title = "Autocorrelation (chains combined)") + font
  p_tab <- checks_plot(checks, x$fit$metadata()$engine)

  out <- patchwork::wrap_plots(p_trace, p_pp, p_acf, p_tab, ncol = 2) +
    patchwork::plot_annotation(
      title = "Model diagnostics",
      subtitle = model_subtitle(x),
      caption = dplyr::case_when(
        any(!checks$pass, na.rm = TRUE) ~ "One or more sampler checks failed.",
        anyNA(checks$pass) ~ "All recorded sampler checks passed; some are not recorded by this engine.",
        .default = "All sampler checks passed."))

  attr(out, "checks") <- checks
  out
}
