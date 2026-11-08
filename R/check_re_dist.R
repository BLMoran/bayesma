# ---- Random-effects distribution check ---------------------------------------
# Refits `x` under each re_dist, then:
#   1. Posterior predictive discrepancies T(z) - T(z_rep) (skewness, kurtosis, max |z|)
#   2. LOO comparison + Pareto k per observation
#   3. Shape parameters (nu, alpha)
#   4. Impact on mu, tau, prediction

#' Check the random-effects distribution
#'
#' Refits a model under several random-effects distributions and compares them
#' with posterior predictive discrepancies (skewness, kurtosis and maximum
#' \eqn{|z|} of the standardised study effects), PSIS-LOO with Pareto
#' \eqn{k} diagnostics, the shape parameters, and the impact on `mu`, `tau`
#' and the prediction.
#'
#' @param x A `bayesma` fit with `model_type` `"random_effect"`, `"pet_peese"`
#'   or `"copas"`.
#' @param re_dist Distributions to compare. Defaults to all four.
#'
#' @returns An object of class `bayesma_re_check` with the fits and one tibble
#'   per check (`ppc`, `loo`, `pareto_k`, `shape`, `re_summary`, `inference`),
#'   plus a plain-language `interpretation`.
#' @seealso [compare_models()].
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
#' check_re_dist(fit, re_dist = c("normal", "student_t"))
#' }
#' @export
check_re_dist <- function(x,
                          re_dist = c("normal", "student_t", "skew_normal", "two_cluster")) {

  stopifnot(inherits(x, "bayesma"))

  if (!is.null(x$meta$arm_var)) {
    cli::cli_abort("{.fn check_re_dist} is not available for multi-arm fits from {.arg arm_var}.")
  }

  if (!has_z(x$meta$model_type)) {
    cli::cli_abort("{.fn check_re_dist} requires {.code model_type} = {.val random_effect}, {.val pet_peese} or {.val copas}.")
  }

  re_dist <- rlang::arg_match(re_dist, multiple = TRUE)
  current <- x$meta$re_dist %||% "normal"

  # ---- Fits ----
  fits <- re_dist |>
    rlang::set_names() |>
    purrr::map(\(d) {
      if (identical(d, current)) return(x)
      cli::cli_inform("Fitting {.val {d}} random effects.")
      refit_bayesma(x, re_dist = d)
    })

  # ---- 1. Posterior predictive discrepancies: D = T(z) - T(z_rep) ----
  ppc <- fits |>
    purrr::map(\(f) {
      f$fit$draws(
        c("skew_obs", "skew_rep", "kurt_obs", "kurt_rep", "maxz_obs", "maxz_rep"),
        format = "draws_df") |>
        tibble::as_tibble() |>
        dplyr::transmute(
          skewness = skew_obs - skew_rep,
          kurtosis = kurt_obs - kurt_rep,
          max_abs_z = maxz_obs - maxz_rep) |>
        tidyr::pivot_longer(dplyr::everything(), names_to = "statistic", values_to = "d") |>
        dplyr::summarise(
          median = stats::median(d),
          q2.5 = stats::quantile(d, 0.025, names = FALSE),
          q97.5 = stats::quantile(d, 0.975, names = FALSE),
          .by = statistic)
    }) |>
    purrr::list_rbind(names_to = "re_dist")

  # ---- 2. LOO ----
  loos <- purrr::map(fits, \(f) f$fit$loo())

  elpd <- purrr::map_dbl(loos, \(l) l$estimates["elpd_loo", "Estimate"])

  loo_compare <- loo::loo_compare(loos) |>
    as.data.frame() |>
    tibble::as_tibble() |>
    dplyr::mutate(re_dist = names(elpd)[match(round(elpd_loo, 8), round(elpd, 8))]) |>
    dplyr::select(re_dist, elpd_diff, se_diff, elpd_loo, se_elpd_loo, p_loo)

  obs_labels <- if (x$meta$stage == "two_stage") {
    x$meta$study_labels
  } else {
    x$meta$study_labels[x$stan_data$study]
  }

  pareto_k <- loos |>
    purrr::map(\(l) tibble::tibble(study = obs_labels, pareto_k = l$diagnostics$pareto_k)) |>
    purrr::list_rbind(names_to = "re_dist") |>
    tidyr::pivot_wider(names_from = re_dist, values_from = pareto_k, values_fn = max)

  # ---- 3. Shape parameters ----
  shape <- fits |>
    purrr::imap(\(f, d) {
      v <- re_dist_props(d)$shape
      if (is.null(v)) return(NULL)
      f$fit$summary(v, "median", ~ posterior::quantile2(.x, c(0.025, 0.975))) |>
        tibble::as_tibble()
    }) |>
    purrr::compact() |>
    purrr::list_rbind(names_to = "re_dist")

  # Readable version for print(): labelled, effect-scale shape summaries
  re_summary <- fits |>
    purrr::imap(\(f, d) {
      v <- re_vars_tbl(d)
      if (is.null(v)) return(NULL)
      f$summary$estimates |>
        dplyr::filter(variable %in% v$variable) |>
        dplyr::transmute(
          quantity = v$label[match(variable, v$variable)],
          # 0/1 indicator: report the posterior probability, not quantiles
          median = dplyr::if_else(variable == "re_sep", mean, median),
          q2.5 = dplyr::if_else(variable == "re_sep", NA_real_, q2.5),
          q97.5 = dplyr::if_else(variable == "re_sep", NA_real_, q97.5))
    }) |>
    purrr::compact() |>
    purrr::list_rbind(names_to = "re_dist")

  # ---- 4. Impact on inference ----
  inference <- fits |>
    purrr::map(\(f) {
      f$summary$estimates |>
        tibble::as_tibble() |>
        dplyr::filter(variable %in% c("mu", "tau", "theta_new")) |>
        dplyr::select(variable, median, q2.5, q97.5)
    }) |>
    purrr::list_rbind(names_to = "re_dist") |>
    dplyr::arrange(factor(variable, c("mu", "tau", "theta_new")), re_dist)

  out <- structure(
    list(
      fits = fits,
      ppc = ppc,
      loo = loo_compare,
      pareto_k = pareto_k,
      shape = shape,
      re_summary = re_summary,
      inference = inference),
    class = "bayesma_re_check")

  out$interpretation <- interpret_re_check(out)
  out
}

# ---- Interpretation ----------------------------------------------------------

interpret_re_check <- function(x,
                               elpd_threshold = 4,
                               shift_threshold = 0.1,
                               k_threshold = 0.7) {

  S <- x$fits[[1]]$stan_data$S
  pct <- \(v) paste0(round(100 * v), "%")
  misfit <- FALSE
  msgs <- character()

  # ---- PPC (normal model) ----
  # Misfit = 95% CrI of T(z) - T(z_rep) excludes 0
  ppc_n <- dplyr::filter(x$ppc, re_dist == "normal")
  if (nrow(ppc_n) > 0) {
    bad <- ppc_n |>
      dplyr::filter(q2.5 > 0 | q97.5 < 0) |>
      dplyr::pull(statistic)
    if (length(bad) > 0) misfit <- TRUE
    msgs <- c(msgs, PPC = if (length(bad) == 0) {
      "No evidence of misfit for the normal model (all 95% CrIs of T(z) - T(z_rep) include 0)."
    } else {
      glue::glue("Normal model misfits on {paste(bad, collapse = ', ')} (95% CrI of T(z) - T(z_rep) excludes 0).")
    })
  }

  # ---- LOO ----
  loo_n <- dplyr::filter(x$loo, re_dist == "normal")
  best <- x$loo$re_dist[1]
  if (nrow(loo_n) == 1 && nrow(x$loo) > 1) {
    d <- abs(loo_n$elpd_diff)
    se <- loo_n$se_diff
    meaningful <- best != "normal" && d > elpd_threshold && d > 2 * se
    if (meaningful) misfit <- TRUE
    msgs <- c(msgs, LOO = if (meaningful) {
      glue::glue("{best} predicts better than normal (elpd_diff = {round(d, 1)}, SE = {round(se, 1)}).")
    } else {
      glue::glue("No meaningful difference between distributions (max |elpd_diff| = {round(max(abs(x$loo$elpd_diff)), 1)}).")
    })
  }

  n_k <- sum(x$pareto_k$normal > k_threshold, na.rm = TRUE)
  if (n_k > 0) {
    msgs <- c(msgs, `Pareto k` = glue::glue(
      "{n_k} observation(s) with k > {k_threshold} under the normal model; LOO estimates are approximate."))
  }

  # ---- Shape parameters ----
  nu <- dplyr::filter(x$shape, variable == "nu")
  if (nrow(nu) == 1) {
    if (nu$q97.5 < 10) misfit <- TRUE
    msgs <- c(msgs, nu = if (nu$q97.5 < 10) {
      glue::glue("Strong evidence of heavy tails (nu 95% CrI: {round(nu$q2.5, 1)} to {round(nu$q97.5, 1)}).")
    } else if (nu$median < 10) {
      glue::glue("Weak evidence of heavy tails (nu median = {round(nu$median, 1)}).")
    } else {
      glue::glue("No evidence of heavy tails; nu is weakly identified (95% CrI: {round(nu$q2.5, 1)} to {round(nu$q97.5, 1)}).")
    })
  }

  al <- dplyr::filter(x$shape, variable == "alpha")
  if (nrow(al) == 1) {
    skewed <- al$q2.5 > 0 || al$q97.5 < 0
    if (skewed) misfit <- TRUE
    msgs <- c(msgs, alpha = if (skewed) {
      glue::glue("Evidence of {if (al$median > 0) 'right' else 'left'} skew (alpha 95% CrI excludes 0).")
    } else {
      glue::glue("No evidence of skew (alpha 95% CrI: {round(al$q2.5, 2)} to {round(al$q97.5, 2)}).")
    })
  }

  # Mixture: posterior probability that the RE density is bimodal
  if (!is.null(x$fits$two_cluster)) {
    est <- x$fits$two_cluster$summary$estimates
    p2 <- est$mean[est$variable == "re_sep"]
    if (p2 > 0.5) misfit <- TRUE
    msgs <- c(msgs, clusters = if (p2 > 0.9) {
      glue::glue("Strong evidence of two distinct clusters of study effects (Pr(two clusters) {format_prob_relation(p2)}).")
    } else if (p2 > 0.5) {
      glue::glue("Two distinct clusters more likely than not (Pr(two clusters) {format_prob_relation(p2)}).")
    } else {
      glue::glue("No clear evidence of two distinct clusters (Pr(two clusters) {format_prob_relation(p2)}).")
    })
  }

  # ---- Sensitivity of inference ----
  ref <- x$inference |>
    dplyr::filter(re_dist == "normal") |>
    dplyr::transmute(variable, med_n = median, width_n = q97.5 - q2.5)

  shifts <- x$inference |>
    dplyr::filter(re_dist != "normal") |>
    dplyr::left_join(ref, by = "variable") |>
    dplyr::mutate(
      shift = pmax(
        abs(median - med_n) / abs(med_n),
        abs((q97.5 - q2.5) - width_n) / width_n))

  max_shift <- max(shifts$shift, na.rm = TRUE)
  sensitive <- max_shift > shift_threshold

  msgs <- c(msgs, Inference = if (sensitive) {
    worst <- dplyr::slice_max(shifts, shift, n = 1, with_ties = FALSE)
    glue::glue("Sensitive to re_dist: {worst$variable} changes by {pct(worst$shift)} under {worst$re_dist}.")
  } else {
    glue::glue("Robust: mu, tau and prediction change by <= {pct(max_shift)} across distributions.")
  })

  # ---- Overall ----
  overall <- if (!misfit && !sensitive) {
    "The normal random-effects distribution is adequate. Report the alternatives as a sensitivity analysis."
  } else if (!sensitive) {
    "Some evidence against normality, but conclusions are robust to the random-effects distribution."
  } else {
    glue::glue("Conclusions depend on the random-effects distribution. Consider reporting the {best} model alongside the normal model.")
  }

  power <- if (S < 20) {
    glue::glue("With {S} studies, these checks have low power; absence of evidence is not evidence of normality.")
  }

  list(checks = msgs, overall = overall, power = power)
}

# ---- Print -------------------------------------------------------------------

#' @export
print.bayesma_re_check <- function(x, digits = 2, ...) {

  rnd <- \(df) dplyr::mutate(df, dplyr::across(dplyr::where(is.numeric), \(v) round(v, digits)))
  show <- \(df, ...) cat(format(df, ...), sep = "\n")

  cat("1. Posterior predictive discrepancies: T(z) - T(z_rep)\n")
  show(rnd(x$ppc))
  cat("\n2. LOO comparison\n")
  show(rnd(x$loo))
  cat("\n   Pareto k (> 0.7 flagged)\n")
  x$pareto_k |>
    dplyr::filter(dplyr::if_any(-study, \(k) k > 0.7)) |>
    rnd() |>
    show()
  if (nrow(x$re_summary) > 0) {
    cat("\n3. Shape of the random-effects distribution\n")
    x$re_summary |>
      rnd() |>
      dplyr::mutate(median = dplyr::if_else(
        quantity == "Pr(two clusters)",
        format_prob(x$re_summary$median),
        as.character(median))) |>
      show()
    if (x$fits[[1]]$meta$measure_props$log_scale) cat("   Cluster means exponentiated.\n")
  }
  cat("\n4. Inference by re_dist\n")
  show(rnd(x$inference), n = Inf)

  if (!is.null(x$interpretation)) {
    cat("\n5. Interpretation\n")
    x$interpretation$checks |>
      purrr::iwalk(\(m, nm) cat("  - ", nm, ": ", m, "\n", sep = ""))
    cat("\n  Overall: ", x$interpretation$overall, "\n", sep = "")
    if (!is.null(x$interpretation$power)) cat("  Note: ", x$interpretation$power, "\n", sep = "")
  }

  invisible(x)
}
