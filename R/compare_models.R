# ---- Model comparison --------------------------------------------------------
# Primary: LOSO-CV on the effect-size scale (comparable across stages and
# likelihoods). Secondary: within-stage PSIS-LOO.

#' Compare bayesma models
#'
#' Compares two or more fits to the same studies. The primary criterion is
#' leave-one-study-out cross-validation (LOSO-CV) on the effect-size scale,
#' which is comparable across one- and two-stage models and different
#' likelihoods: each study is held out in turn, the model is refitted, and the
#' held-out effect is scored with the CRPS, the log predictive density and the
#' coverage of its predictive interval. PSIS-LOO is also reported, but only
#' compared within a stage.
#'
#' @param ... Two or more `bayesma` objects, ideally named
#'   (e.g. `re = fit_re, ce = fit_ce`).
#' @param criterion Ranking criterion: `"loso"` (mean CRPS, lower is better) or
#'   `"loo"` (ELPD, within stage).
#' @param loso If `TRUE` (default), run LOSO-CV. This refits every model once
#'   per study, so it can be slow.
#' @param coverage_levels Nominal levels for the LOSO calibration check.
#' @param moment_match Passed to the `$loo()` method of the fits.
#' @param quiet If `TRUE`, suppress progress messages.
#'
#' @returns An object of class `bayesma_comparison` with a `comparison` tibble
#'   (one row per model, ranked), the per-model LOSO and LOO results and Pareto
#'   \eqn{k} diagnostics.
#' @seealso [compare_table()], [compare_plot()].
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
#' cmp <- compare_models(random = fit, common = fit_ce)
#' cmp
#' compare_table(cmp)
#' compare_plot(cmp, type = "calibration")
#' }
#' @export
compare_models <- function(...,
                           criterion = c("loso", "loo"),
                           loso = TRUE,
                           coverage_levels = c(0.50, 0.80, 0.90, 0.95),
                           moment_match = FALSE,
                           quiet = FALSE) {

  criterion <- rlang::arg_match(criterion)
  inform <- if (quiet) \(...) invisible(NULL) else cli::cli_inform

  models <- rlang::list2(...)

  if (length(models) < 2 || !all(purrr::map_lgl(models, \(m) inherits(m, "bayesma")))) {
    cli::cli_abort("Supply at least 2 {.cls bayesma} objects.")
  }
  if (criterion == "loso" && !loso) {
    cli::cli_abort("{.code criterion = \"loso\"} requires {.code loso = TRUE}.")
  }

  nms <- names(models) %||% rep("", length(models))
  names(models) <- dplyr::if_else(nms == "", paste("Model", seq_along(models)), nms)
  model_names <- names(models)

  n_studies <- purrr::map_int(models, \(m) nrow(m$input_data))
  if (dplyr::n_distinct(n_studies) > 1) {
    cli::cli_abort("All models must be fitted to the same studies (got {.val {unique(n_studies)}} studies).")
  }

  stages <- purrr::map_chr(models, \(m) m$meta$stage)
  mixed_stages <- dplyr::n_distinct(stages) > 1

  if (mixed_stages && !loso) {
    cli::cli_warn("LOO is not comparable across one-stage and two-stage models; set {.code loso = TRUE}.")
  }

  # ---- Within-stage LOO ----
  inform("Computing LOO-CV...")
  loo_list <- purrr::map(models, \(m) m$fit$loo(moment_match = moment_match))

  loo_compare_list <- unique(stages) |>
    rlang::set_names() |>
    purrr::map(\(stg) {
      ids <- model_names[stages == stg]
      if (length(ids) >= 2) loo_compare_named(loo_list[ids])
    }) |>
    purrr::compact()

  diagnostics <- loo_list |>
    purrr::imap(\(l, nm) {
      k <- l$diagnostics$pareto_k
      tibble::tibble(
        model = nm,
        n_high_k = sum(k > 0.7),
        n_very_high_k = sum(k > 1),
        max_k = max(k))
    }) |>
    purrr::list_rbind()

  # ---- LOSO-CV ----
  loso_list <- NULL
  if (loso) {
    inform("Running LOSO-CV: {length(models)} models \u00d7 {n_studies[[1]]} studies = {length(models) * n_studies[[1]]} refits.")
    loso_list <- purrr::imap(models, \(m, nm) {
      inform("LOSO-CV for {.val {nm}}")
      run_loso_cv(m, coverage_levels, quiet)
    })
  }

  # ---- Comparison table ----
  comparison <- purrr::map(model_names, \(nm) {
    est <- loo_list[[nm]]$estimates
    row <- tibble::tibble(
      model = nm,
      stage = stages[[nm]],
      elpd_loo = est["elpd_loo", "Estimate"],
      se_elpd_loo = est["elpd_loo", "SE"],
      p_loo = est["p_loo", "Estimate"])

    if (!is.null(loso_list)) {
      ls <- loso_list[[nm]]
      cal95 <- dplyr::filter(ls$calibration, nominal == 0.95)
      row <- dplyr::mutate(
        row,
        loso_crps = ls$mean_crps,
        loso_elpd = ls$mean_log_pd,
        loso_miscal = ls$miscalibration,
        loso_cover_95 = if (nrow(cal95) > 0) cal95$empirical else NA_real_,
        loso_width_95 = if (nrow(cal95) > 0) cal95$mean_interval_width else NA_real_)
    }
    row
  }) |>
    purrr::list_rbind()

  elpd_diffs <- loo_compare_list |>
    purrr::map(\(lc) dplyr::select(lc, model, elpd_diff, se_diff)) |>
    purrr::list_rbind(ptype = tibble::tibble(model = character(), elpd_diff = double(), se_diff = double()))

  comparison <- comparison |>
    dplyr::left_join(elpd_diffs, by = "model") |>
    dplyr::left_join(diagnostics, by = "model")

  comparison <- switch(
    criterion,
    loso = comparison |>
      dplyr::arrange(loso_crps) |>
      dplyr::mutate(rank = dplyr::row_number()),
    loo = comparison |>
      dplyr::mutate(rank = dplyr::row_number(dplyr::desc(elpd_loo)), .by = stage) |>
      dplyr::arrange(stage, rank))

  structure(
    list(
      comparison = comparison,
      loso_list = loso_list,
      loo_compare = loo_compare_list,
      loo_list = loo_list,
      diagnostics = diagnostics,
      model_names = model_names,
      stages = stages,
      mixed_stages = mixed_stages,
      criterion = criterion,
      n_models = length(models)),
    class = "bayesma_comparison")
}

# ---- Helpers -----------------------------------------------------------------

# loo_compare() can drop list names; match rows back by elpd_loo
loo_compare_named <- function(loos) {
  elpd <- purrr::map_dbl(loos, \(l) l$estimates["elpd_loo", "Estimate"])
  loo::loo_compare(loos) |>
    as.data.frame() |>
    tibble::as_tibble() |>
    dplyr::mutate(model = names(elpd)[match(round(elpd_loo, 8), round(elpd, 8))]) |>
    dplyr::select(model, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo)
}

# CRPS from a predictive sample (sorted-sample form; O(n log n))
crps_sample <- function(y, draws) {
  n <- length(draws)
  x <- sort(draws)
  mean(abs(x - y)) - sum((2 * seq_len(n) - n - 1) * x) / n^2
}

log_mean_exp <- function(lp) {
  m <- max(lp)
  m + log(mean(exp(lp - m)))
}

# Predictive draws for a held-out study on the effect-size scale, given its
# SE (and moderators / risk of bias where the model uses them):
#   RE / CE:     theta_new (or mu) [+ x'beta] + sampling error
#   pet_peese:   theta_new + b * se (PET) or b * se^2 (PEESE) + sampling error
#   bc_*:        mixture of the unbiased N(mu, tau^2 + se^2) and the biased
#                N(mu_biased, tau^2 / q + se^2) components, q ~ Beta(nu, 1)
#   copas:       theta_new + error, conditional on the study being published
#   selection /
#   metamix:     mixture component, then N(mu_m, tau_m^2 + se^2) kept with
#                probability omega (selection_models.R)
loso_predictive <- function(refit, yi, sei, newdata = NULL, rob = NULL) {

  mt <- refit$meta$model_type
  re <- has_re(mt)
  hksj <- identical(refit$meta$small_sample, "hksj")

  draw <- \(v) as.vector(posterior::extract_variable(refit$fit$draws(v), v))

  # ---- Selection / mixture models ----
  if (is_selmix(mt)) return(selmix_predictive(refit, yi, sei))

  # ---- Bias-corrected mixture ----
  if (is_bc(mt)) {
    ctrl <- refit$meta$bias
    mu <- draw("mu")
    mu_b <- draw("mu_biased")
    tau <- draw("tau")
    n <- length(mu)

    p_bias <- if (!is.null(refit$meta$bias_mods_info)) {
      x_new <- mods_matrix(refit, newdata, m = refit$meta$bias_mods_info)
      a <- posterior::as_draws_matrix(refit$fit$draws("alpha_b")) |> unclass()
      stats::plogis(draw("alpha0") + as.vector(a %*% t(x_new)))
    } else if (is.numeric(ctrl$p_unclear)) {
      rep(ctrl$p_unclear, n)
    } else {
      draw("pi_bias")
    }
    if (mt == "bc_jung") p_bias <- switch(as.character(rob), `0` = rep(0, n), `2` = rep(1, n), p_bias)

    nu <- if (is.numeric(ctrl$nu)) rep(ctrl$nu, n) else draw("nu_q")
    q <- stats::rbeta(n, nu, 1)

    sd0 <- sqrt(tau^2 + sei^2)
    sd1 <- sqrt(tau^2 / q + sei^2)
    I <- stats::runif(n) < p_bias
    y_draws <- ifelse(I, stats::rnorm(n, mu_b, sd1), stats::rnorm(n, mu, sd0))
    lp <- log(p_bias * stats::dnorm(yi, mu_b, sd1) + (1 - p_bias) * stats::dnorm(yi, mu, sd0))

    return(list(y_draws = y_draws, log_pd = log_mean_exp(lp)))
  }

  theta <- draw(if (re) "theta_new" else "mu")
  n <- length(theta)

  if (!is.null(refit$meta$mods_info)) {
    x_new <- mods_matrix(refit, newdata)
    beta <- posterior::as_draws_matrix(refit$fit$draws("beta")) |> unclass()
    theta <- theta + as.vector(beta %*% t(x_new))
  }

  if (mt == "pet_peese") {
    x_new <- if (identical(refit$meta$pet_peese$selected, "PEESE")) sei^2 else sei
    theta <- theta + draw("beta[1]") * x_new
  }

  if (mt == "copas") {
    rho <- draw("rho")
    mz <- draw("gamma0") + draw("gamma1") / sei
    u <- stats::runif(n, stats::pnorm(-mz), 1) |> pmin(1 - 1e-12)
    e <- stats::qnorm(u)
    y_draws <- theta + rho * sei * e + sei * sqrt(1 - rho^2) * stats::rnorm(n)
    v <- (mz + rho * (yi - theta) / sei) / sqrt(1 - rho^2)
    lp <- stats::dnorm(yi, theta, sei, log = TRUE) +
      stats::pnorm(v, log.p = TRUE) - stats::pnorm(mz, log.p = TRUE)
    return(list(y_draws = y_draws, log_pd = log_mean_exp(lp)))
  }

  if (hksj) {
    df <- refit$stan_data$S - 1
    scale <- draw("phi") * sei
    y_draws <- theta + scale * stats::rt(n, df)
    lp <- stats::dt((yi - theta) / scale, df, log = TRUE) - log(scale)
  } else {
    y_draws <- stats::rnorm(n, theta, sei)
    lp <- stats::dnorm(yi, theta, sei, log = TRUE)
  }

  list(y_draws = y_draws, log_pd = log_mean_exp(lp))
}

# ---- LOSO-CV -----------------------------------------------------------------

run_loso_cv <- function(model,
                        coverage_levels = c(0.50, 0.80, 0.90, 0.95),
                        quiet = FALSE) {

  inform <- if (quiet) \(...) invisible(NULL) else cli::cli_inform

  es <- model$es
  labels <- model$meta$study_labels
  multi_arm <- !is.null(model$meta$arm_var)

  # A fold holds out one study, which can have several contrasts
  folds <- if (multi_arm) {
    unname(split(seq_along(labels), model$data$study_id))
  } else {
    as.list(seq_len(nrow(model$input_data)))
  }
  S <- length(folds)

  held_out_data <- \(fold) {
    if (!multi_arm) return(model$input_data[-fold, , drop = FALSE])
    studies <- as.character(model$input_data[[model$meta$study_var]])
    held_out <- unique(model$data$study[fold])
    model$input_data[!studies %in% held_out, , drop = FALSE]
  }

  new_row <- \(s) {
    if (multi_arm) model$input_data[model$data$.input_row[s], , drop = FALSE] else model$data[s, , drop = FALSE]
  }

  per_study <- purrr::imap(folds, \(fold, f) {
    fold_label <- if (multi_arm) model$data$study[fold[1]] else labels[fold[1]]
    inform("  Fold {f}/{S}: holding out {.val {fold_label}}")

    refit <- tryCatch(
      refit_bayesma(model, newdata = held_out_data(fold)),
      error = \(e) {
        cli::cli_warn("Refit failed for {.val {fold_label}}: {conditionMessage(e)}")
        NULL
      })

    purrr::map(fold, \(s) {
      base <- tibble::tibble(study = labels[s], yi = es$yi[s], sei = es$sei[s])

      if (is.null(refit)) {
        return(dplyr::mutate(base, crps = NA_real_, log_pd = NA_real_))
      }

      pred <- tryCatch(
        loso_predictive(refit, es$yi[s], es$sei[s], newdata = new_row(s),
                        rob = model$meta$rob[s]),
        error = \(e) {
          cli::cli_warn("Prediction failed for {.val {labels[s]}}: {conditionMessage(e)}")
          NULL
        })

      if (is.null(pred)) {
        return(dplyr::mutate(base, crps = NA_real_, log_pd = NA_real_))
      }

      coverage <- coverage_levels |>
        purrr::map(\(lvl) {
          q <- stats::quantile(pred$y_draws, c((1 - lvl) / 2, (1 + lvl) / 2), names = FALSE)
          tibble::tibble(
            nominal = lvl,
            covered = es$yi[s] >= q[1] & es$yi[s] <= q[2],
            width = q[2] - q[1])
        }) |>
        purrr::list_rbind()

      dplyr::mutate(
        base,
        crps = crps_sample(es$yi[s], pred$y_draws),
        log_pd = pred$log_pd,
        coverage = list(coverage))
    }) |>
      purrr::list_rbind()
  }) |>
    purrr::list_rbind()

  calibration <- per_study |>
    dplyr::filter(!is.na(crps)) |>
    dplyr::select(study, coverage) |>
    tidyr::unnest(coverage) |>
    dplyr::summarise(
      empirical = mean(covered),
      n_covered = sum(covered),
      n_total = dplyr::n(),
      mean_interval_width = mean(width),
      .by = nominal)

  structure(
    list(
      per_study = dplyr::select(per_study, -dplyr::any_of("coverage")),
      mean_crps = mean(per_study$crps, na.rm = TRUE),
      median_crps = stats::median(per_study$crps, na.rm = TRUE),
      mean_log_pd = mean(per_study$log_pd, na.rm = TRUE),
      calibration = calibration,
      miscalibration = mean(abs(calibration$empirical - calibration$nominal)),
      n_failed = sum(is.na(per_study$crps)),
      S = S),
    class = "bayesma_loso")
}

# ---- Print -------------------------------------------------------------------

show_tbl <- function(df, digits = 3, ...) {
  df |>
    dplyr::mutate(dplyr::across(dplyr::where(is.numeric), \(v) round(v, digits))) |>
    format(n = Inf, ...) |>
    cat(sep = "\n")
}

#' @export
print.bayesma_loso <- function(x, digits = 3, ...) {
  cat("LOSO cross-validation\n")
  cat("  Studies:        ", x$S, " (", x$n_failed, " refit failures)\n", sep = "")
  cat("  Mean CRPS:      ", round(x$mean_crps, digits), "\n", sep = "")
  cat("  LOSO-ELPD:      ", round(x$mean_log_pd, digits), "\n", sep = "")
  cat("  Miscalibration: ", round(x$miscalibration, digits), "\n\n", sep = "")
  cat("Calibration\n")
  show_tbl(x$calibration, digits)
  invisible(x)
}

#' @export
print.bayesma_comparison <- function(x, digits = 3, ...) {

  cat("Bayesian Meta-Analysis Model Comparison\n")
  cat(x$n_models, " models | Ranked by: ", toupper(x$criterion), "\n", sep = "")

  if (!is.null(x$loso_list)) {
    cat("\nLOSO-CV (effect-size scale; comparable across stages)\n")
    x$comparison |>
      dplyr::arrange(rank) |>
      dplyr::select(dplyr::any_of(c(
        "rank", "model", "stage", "loso_crps", "loso_elpd",
        "loso_cover_95", "loso_width_95", "loso_miscal"))) |>
      show_tbl(digits)
    cat("  CRPS: lower is better. ELPD: higher is better.\n")
    cat("  Coverage near nominal and miscalibration near 0 = well calibrated.\n")
  }

  purrr::walk(unique(x$stages), \(stg) {
    stg_df <- dplyr::filter(x$comparison, stage == stg)
    if (nrow(stg_df) < 2) return(invisible(NULL))
    cat("\n", stringr::str_to_title(gsub("_", "-", stg)), " models (within-stage LOO)\n", sep = "")
    stg_df |>
      dplyr::arrange(dplyr::desc(elpd_loo)) |>
      dplyr::select(dplyr::any_of(c(
        "model", "elpd_loo", "se_elpd_loo", "elpd_diff", "se_diff", "p_loo", "n_high_k"))) |>
      show_tbl(digits)
  })

  best <- x$comparison$model[which.min(x$comparison$rank)]
  cat("\nBest model: ", best, "\n", sep = "")

  if (any(x$diagnostics$n_high_k > 0)) {
    cat("Note: some models have observations with Pareto k > 0.7; LOO is approximate.\n")
  }

  invisible(x)
}

# ---- Plots -------------------------------------------------------------------

#' Plot a model comparison
#'
#' @param x A `bayesma_comparison` object from [compare_models()].
#' @param type Plot to draw:
#'   * `"loso_crps"`: held-out CRPS per study and model.
#'   * `"calibration"`: empirical versus nominal LOSO interval coverage.
#'   * `"elpd"`: PSIS-LOO ELPD with standard errors.
#'   * `"pareto_k"`: Pareto \eqn{k} per observation.
#'
#' @returns A ggplot object.
#' @seealso [compare_models()].
#' @export
compare_plot <- function(x, type = c("loso_crps", "calibration", "elpd", "pareto_k")) {

  type <- rlang::arg_match(type)

  if (type %in% c("loso_crps", "calibration") && is.null(x$loso_list)) {
    cli::cli_abort("No LOSO results; refit with {.code loso = TRUE}.")
  }

  switch(
    type,
    loso_crps = plot_loso_crps(x),
    calibration = plot_loso_calibration(x),
    elpd = plot_elpd_comparison(x),
    pareto_k = plot_pareto_k(x))
}

plot_loso_crps <- function(x) {

  crps_df <- x$loso_list |>
    purrr::map(\(ls) dplyr::select(ls$per_study, study, crps)) |>
    purrr::list_rbind(names_to = "model")

  summary_df <- dplyr::summarise(crps_df, mean_crps = mean(crps, na.rm = TRUE), .by = model)
  lvls <- summary_df$model[order(summary_df$mean_crps, decreasing = TRUE)]

  crps_df <- dplyr::mutate(crps_df, model = factor(model, lvls))
  summary_df <- dplyr::mutate(summary_df, model = factor(model, lvls))

  ggplot2::ggplot(crps_df, ggplot2::aes(x = crps, y = model)) +
    ggplot2::geom_jitter(height = 0.15, alpha = 0.4, size = 2) +
    ggplot2::geom_point(data = summary_df, ggplot2::aes(x = mean_crps), shape = 124, size = 8, colour = "firebrick") +
    ggplot2::labs(
      title = "LOSO-CV: per-study CRPS",
      subtitle = "Lower is better. Red bar = mean.",
      x = "CRPS", y = NULL) +
    ggplot2::theme_minimal()
}

plot_loso_calibration <- function(x) {

  cal_df <- x$loso_list |>
    purrr::map(\(ls) ls$calibration) |>
    purrr::list_rbind(names_to = "model")

  ggplot2::ggplot(cal_df, ggplot2::aes(x = nominal, y = empirical, colour = model)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::scale_x_continuous(labels = scales::percent, limits = c(0, 1)) +
    ggplot2::scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
    ggplot2::labs(
      title = "LOSO-CV: prediction calibration",
      subtitle = "Points on the diagonal = well calibrated.",
      x = "Nominal coverage", y = "Empirical coverage", colour = "Model") +
    ggplot2::theme_minimal() +
    ggplot2::theme(legend.position = "bottom")
}

plot_elpd_comparison <- function(x) {

  plot_df <- dplyr::mutate(x$comparison, model = stats::reorder(model, elpd_loo))

  ggplot2::ggplot(plot_df, ggplot2::aes(x = elpd_loo, y = model)) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = elpd_loo - 2 * se_elpd_loo, xmax = elpd_loo + 2 * se_elpd_loo),
      width = 0.2, orientation = "y") +
    ggplot2::geom_point(size = 3) +
    ggplot2::facet_wrap(ggplot2::vars(stage), scales = "free") +
    ggplot2::labs(
      title = "ELPD comparison (within stage only)",
      subtitle = "Higher is better. Do not compare across panels.",
      x = "ELPD (LOO-CV)", y = NULL) +
    ggplot2::theme_minimal()
}

plot_pareto_k <- function(x) {

  pareto_df <- x$loo_list |>
    purrr::map(\(l) tibble::tibble(
      observation = seq_along(l$diagnostics$pareto_k),
      pareto_k = l$diagnostics$pareto_k)) |>
    purrr::list_rbind(names_to = "model")

  ggplot2::ggplot(pareto_df, ggplot2::aes(x = observation, y = pareto_k)) +
    ggplot2::geom_point(alpha = 0.6) +
    ggplot2::geom_hline(yintercept = 0.7, linetype = "dashed", colour = "orange") +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "red") +
    ggplot2::facet_wrap(ggplot2::vars(model), scales = "free_x") +
    ggplot2::labs(
      title = "Pareto k diagnostics",
      subtitle = "> 0.7 (orange): influential; > 1 (red): very problematic",
      x = "Observation", y = "Pareto k") +
    ggplot2::theme_minimal()
}

# ---- Table -------------------------------------------------------------------

#' Table of a model comparison
#'
#' @param x A `bayesma_comparison` object from [compare_models()].
#' @param digits Number of decimal places.
#' @param include_loo If `TRUE`, include PSIS-LOO columns.
#' @param include_diagnostics If `TRUE`, include Pareto \eqn{k} diagnostics.
#'
#' @returns A [gt::gt()] table.
#' @seealso [compare_models()].
#' @export
compare_table <- function(x,
                          digits = 2,
                          include_loo = TRUE,
                          include_diagnostics = TRUE) {

  stopifnot(inherits(x, "bayesma_comparison"))

  f1 <- \(v) sprintf(paste0("%.", digits, "f"), v)
  f2 <- \(v, se) sprintf(paste0("%.", digits, "f (%.", digits, "f)"), v, se)

  tbl_df <- x$comparison |>
    dplyr::arrange(rank) |>
    dplyr::mutate(stage = stringr::str_to_title(gsub("_", "-", stage)))

  cols <- c(rank = "Rank", model = "Model", stage = "Stage")
  loso_cols <- character()
  loo_cols <- character()

  if (!is.null(x$loso_list)) {
    tbl_df <- dplyr::mutate(
      tbl_df,
      loso_crps_fmt = f1(loso_crps),
      loso_elpd_fmt = f1(loso_elpd),
      loso_cover_fmt = sprintf("%.0f%%", loso_cover_95 * 100),
      loso_width_fmt = f1(loso_width_95),
      loso_miscal_fmt = f1(loso_miscal))
    loso_cols <- c(
      loso_crps_fmt = "CRPS", loso_elpd_fmt = "ELPD", loso_cover_fmt = "95% Cov.",
      loso_width_fmt = "95% Width", loso_miscal_fmt = "Miscal.")
  }

  if (include_loo) {
    tbl_df <- dplyr::mutate(
      tbl_df,
      elpd_loo_fmt = f2(elpd_loo, se_elpd_loo),
      elpd_diff_fmt = dplyr::if_else(is.na(elpd_diff) | elpd_diff == 0, "\u2014", f2(elpd_diff, se_diff)))
    loo_cols <- c(elpd_loo_fmt = "ELPD (SE)", elpd_diff_fmt = "\u0394ELPD (SE)")
  }

  k_col <- character()
  if (include_diagnostics) {
    tbl_df <- dplyr::mutate(
      tbl_df,
      pareto_k_fmt = dplyr::if_else(n_high_k == 0, "\u2714", sprintf("%d high", n_high_k)))
    k_col <- c(pareto_k_fmt = "Pareto k")
  }

  all_cols <- c(cols, loso_cols, loo_cols, k_col)

  gt_tbl <- tbl_df |>
    dplyr::select(dplyr::all_of(names(all_cols))) |>
    gt::gt() |>
    gt::cols_label(.list = as.list(all_cols)) |>
    gt::tab_header(
      title = gt::md("**Bayesian Meta-Analysis Model Comparison**"),
      subtitle = paste("Ranked by", toupper(x$criterion))) |>
    gt::opt_align_table_header(align = "left")

  if (length(loso_cols) > 0) {
    gt_tbl <- gt::tab_spanner(gt_tbl, "LOSO-CV (out-of-sample)", columns = dplyr::all_of(names(loso_cols)))
  }
  if (length(loo_cols) > 0) {
    gt_tbl <- gt::tab_spanner(gt_tbl, "Within-Stage LOO", columns = dplyr::all_of(names(loo_cols)))
    if (x$mixed_stages) {
      gt_tbl <- gt::tab_footnote(
        gt_tbl,
        footnote = "ELPD and \u0394ELPD are only comparable within the same stage.",
        locations = gt::cells_column_spanners(spanners = "Within-Stage LOO"))
    }
  }

  gt_tbl <- gt_tbl |>
    gt::tab_source_note(gt::md(paste0(
      "*LOSO*: leave-one-study-out CV on the effect-size scale. ",
      "*CRPS*: lower is better. *ELPD*: higher is better. ",
      "*Miscal.*: mean |empirical \u2212 nominal| coverage (0 = perfect)."))) |>
    gt::tab_style(
      style = list(gt::cell_text(weight = "bold"), gt::cell_fill(color = "#EEF2F7")),
      locations = gt::cells_body(rows = rank == min(rank))) |>
    gt::cols_align(align = "center", columns = -model) |>
    gt::cols_align(align = "left", columns = model) |>
    gt::tab_options(
      table.border.top.style = "solid",
      table.border.top.width = gt::px(2),
      table.border.top.color = "black",
      table.border.bottom.style = "solid",
      table.border.bottom.width = gt::px(2),
      table.border.bottom.color = "black",
      heading.border.bottom.style = "solid",
      heading.border.bottom.width = gt::px(2),
      heading.border.bottom.color = "black",
      table_body.border.bottom.style = "solid",
      table_body.border.bottom.width = gt::px(2),
      table_body.border.bottom.color = "black",
      data_row.padding = gt::px(8))

  high_k_rows <- which(tbl_df$n_high_k > 0)
  if (include_diagnostics && length(high_k_rows) > 0) {
    gt_tbl <- gt::tab_style(
      gt_tbl,
      style = gt::cell_text(color = "#CC0000"),
      locations = gt::cells_body(columns = pareto_k_fmt, rows = high_k_rows))
  }

  gt_tbl
}
