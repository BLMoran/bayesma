#' Marginal estimands from a fitted model
#'
#' Post-processes the posterior draws of a [bayesma()] fit to give a marginal
#' estimand on the absolute scale: the risk difference, absolute risk reduction,
#' average treatment effect (ATE) or average treatment effect on the treated
#' (ATT). No model is refitted.
#'
#' @section Methods:
#' \describe{
#'   \item{One-stage OR}{Marginal standardisation over the posterior of each
#'     study's baseline \eqn{\gamma_s} and effect \eqn{\theta_s}:
#'     \eqn{\mathrm{logit}^{-1}(\gamma_s + \theta_s) - \mathrm{logit}^{-1}(\gamma_s)},
#'     averaged across studies. `"RD"`, `"ARR"` and `"ATE"` weight studies by
#'     the harmonic mean of their arm sizes; `"ATT"` weights them by the
#'     intervention arm size.}
#'   \item{Two-stage OR and RR}{Each draw of the pooled effect is applied to
#'     every study's observed control-arm risk, and the risk differences are
#'     averaged across studies with the weights above. Studies with no events or
#'     only events in the control arm use \eqn{(e + 0.5) / (n + 1)} as their
#'     baseline. Baselines are treated as known. Weights use the observed arm
#'     sizes, also when a design effect is given.}
#'   \item{`baseline_risk`}{A number replaces these with a single fixed baseline
#'     risk, in one-stage and two-stage models.}
#'   \item{MD and SMD}{`"ATE"` and `"ATT"` are the pooled effect.}
#' }
#'
#' Without individual participant data, `"ATT"` is an arm-size-weighted average
#' and not a causal ATT, so interpret it with caution.
#'
#' With `arm_var`, each intervention-versus-control contrast counts as one
#' comparison, using the baseline of its study.
#'
#' Meta-regression fits are not supported. Use [mreg_effects()] for effects at
#' chosen moderator values.
#'
#' @param x A fit from [bayesma()].
#' @param estimand `"RD"` (intervention risk minus control risk), `"ARR"`
#'   (control risk minus intervention risk), `"ATE"` or `"ATT"`.
#' @param baseline_risk Optional control-arm risk, a single number in (0, 1).
#'   See Methods.
#' @param prob_delta Optional threshold on the scale of the estimand; adds
#'   `pr_delta`, the probability that the estimand is better than the threshold.
#'
#' @returns An object of class `bayesma_marginal` with a `summary` tibble
#'   (median, 95% CrI and `pr_benefit` for the pooled estimand, and for a new
#'   study in random-effects models), `draws` and `meta`.
#' @seealso [marginal_table()], [mreg_effects()], and
#'   `vignette("marginal-effects")`.
#' @export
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
#'
#' bayesma_marginal(fit, "RD", baseline_risk = 0.3)
#' }
bayesma_marginal <- function(x, estimand, baseline_risk = NULL, prob_delta = NULL) {

  if (!inherits(x, "bayesma")) {
    cli::cli_abort("{.arg x} must be a fit from {.fn bayesma}.")
  }

  estimand <- rlang::arg_match(estimand, c("RD", "ARR", "ATE", "ATT"))
  check_marginal_inputs(x, estimand, baseline_risk, prob_delta)

  ids <- x$fit$draws("mu", format = "draws_df") |>
    tibble::as_tibble() |>
    dplyr::select(.chain, .iteration, .draw)

  absolute <- if (x$meta$measure %in% c("OR", "RR")) {
    risk_difference_draws(x, estimand, baseline_risk)
  } else {
    list(
      estimate = stan_draws(x, "mu"),
      prediction = if (has_re(x$meta$model_type)) stan_draws(x, "theta_new"),
      method = "Pooled effect")
  }

  draw_sign <- if (estimand == "ARR") -1 else 1
  draws <- ids |>
    dplyr::mutate(
      estimate = draw_sign * absolute$estimate,
      prediction = if (!is.null(absolute$prediction)) draw_sign * absolute$prediction)

  benefit <- x$summary$settings$benefit
  higher_is_better <- (benefit == "higher") != (estimand == "ARR")
  better <- \(v, ref) if (higher_is_better) v > ref else v < ref

  summarise_draws <- \(v, type) {
    tibble::tibble(
      type = type,
      median = stats::median(v),
      lower = stats::quantile(v, 0.025, names = FALSE),
      upper = stats::quantile(v, 0.975, names = FALSE),
      pr_benefit = mean(better(v, 0)),
      pr_delta = if (!is.null(prob_delta)) mean(better(v, prob_delta)))
  }

  structure(
    list(
      estimand = estimand,
      summary = dplyr::bind_rows(
        summarise_draws(draws$estimate, "Pooled"),
        if (!is.null(absolute$prediction)) summarise_draws(draws$prediction, "New study")),
      draws = draws,
      meta = list(
        label = marginal_label(estimand, x$meta$measure),
        method = absolute$method,
        measure = x$meta$measure,
        stage = x$meta$stage,
        model_type = x$meta$model_type,
        benefit = benefit,
        baseline_risk = baseline_risk,
        prob_delta = prob_delta)),
    class = "bayesma_marginal")
}

check_marginal_inputs <- function(x, estimand, baseline_risk, prob_delta, call = rlang::caller_env()) {

  measure <- x$meta$measure

  if (inherits(x, "bayesma_mreg")) {
    cli::cli_abort(c(
      "Marginal estimands are not available from meta-regression fits.",
      "i" = "Use {.fn mreg_effects} for effects at chosen moderator values."),
      call = call)
  }
  if (measure %in% c("IRR", "MedD")) {
    cli::cli_abort("Marginal estimands are not available for {.arg measure} = {.val {measure}}.", call = call)
  }
  if (estimand %in% c("RD", "ARR") && !measure %in% c("OR", "RR")) {
    cli::cli_abort(c(
      "{.code estimand = \"{estimand}\"} needs a binary outcome ({.val OR} or {.val RR}).",
      "i" = "This fit uses {.val {measure}}. Use {.val ATE} or {.val ATT}."),
      call = call)
  }
  if (!is.null(baseline_risk)) {
    if (!is.numeric(baseline_risk) || length(baseline_risk) != 1 || is.na(baseline_risk) ||
        baseline_risk <= 0 || baseline_risk >= 1) {
      cli::cli_abort("{.arg baseline_risk} must be a single number in (0, 1).", call = call)
    }
    if (!measure %in% c("OR", "RR")) {
      cli::cli_abort("{.arg baseline_risk} is only used for {.val OR} and {.val RR} fits.", call = call)
    }
  }
  if (!is.null(prob_delta) && (!is.numeric(prob_delta) || length(prob_delta) != 1 || is.na(prob_delta))) {
    cli::cli_abort("{.arg prob_delta} must be a single number.", call = call)
  }
  invisible(x)
}

stan_draws <- function(x, variable) {
  as.vector(posterior::extract_variable(x$fit$draws(variable), variable))
}

stan_draws_matrix <- function(x, variable) {
  unclass(posterior::as_draws_matrix(x$fit$draws(variable)))
}

fit_column <- function(x, arg) {
  if (!is.null(x$meta$arm_var)) return(x$data[[arg]])
  rlang::eval_tidy(x$settings$cols[[arg]], x$data, env = rlang::fn_env(bayesma))
}

risk_difference_draws <- function(x, estimand, baseline_risk) {

  if (x$meta$stage == "one_stage" && is.null(baseline_risk)) {
    return(standardised_risk_difference(x, estimand))
  }

  baselines <- baseline_risk %||% observed_baselines(x)
  weights <- if (is.null(baseline_risk)) marginal_weights(x, estimand) else 1

  convert <- \(variable) {
    average_risk_difference(stan_draws(x, variable), baselines, weights, x$meta$measure)
  }

  list(
    estimate = convert("mu"),
    prediction = if (has_re(x$meta$model_type)) convert("theta_new"),
    method = if (is.null(baseline_risk)) {
      paste0("Pooled effect averaged over observed control-arm risks, weighted by ", weight_label(estimand))
    } else {
      paste0("Pooled effect applied to a fixed baseline risk of ", baseline_risk)
    })
}

standardised_risk_difference <- function(x, estimand) {

  weights <- marginal_weights(x, estimand)
  theta <- stan_draws_matrix(x, "theta")
  gamma <- stan_draws_matrix(x, "gamma")[, x$stan_data$contrast_study %||% seq_len(ncol(theta)), drop = FALSE]
  baseline <- stats::plogis(gamma)

  average <- \(effect) as.vector((stats::plogis(gamma + effect) - baseline) %*% weights)

  list(
    estimate = average(theta),
    prediction = if (has_re(x$meta$model_type)) average(stan_draws(x, "theta_new")),
    method = paste0("Marginal standardisation over study baselines and effects, weighted by ", weight_label(estimand)))
}

marginal_weights <- function(x, estimand) {
  n_ctrl <- fit_column(x, "n_ctrl")
  n_int <- fit_column(x, "n_int")
  weights <- if (estimand == "ATT") n_int else 2 / (1 / n_ctrl + 1 / n_int)
  weights / sum(weights)
}

weight_label <- function(estimand) {
  if (estimand == "ATT") "intervention arm size" else "the harmonic mean of arm sizes"
}

observed_baselines <- function(x) {
  events <- fit_column(x, "event_ctrl")
  n <- fit_column(x, "n_ctrl")
  dplyr::if_else(events == 0 | events == n, (events + 0.5) / (n + 1), events / n)
}

# One row per draw and one column per baseline, averaged to one value per draw
average_risk_difference <- function(effect, baselines, weights, measure) {

  ratio <- exp(effect)
  risk <- if (measure == "OR") {
    outer(ratio, baselines, \(r, b) b * r / (1 - b + b * r))
  } else {
    outer(ratio, baselines, \(r, b) b * r)
  }

  if (any(risk > 1)) {
    share <- mean(risk > 1)
    share_label <- if (share < 0.001) "Under 0.1%" else paste0(round(100 * share, 1), "%")
    cli::cli_warn("{share_label} of risks implied by the draws are above 1 and were capped at 1.")
    risk[risk > 1] <- 1
  }

  as.vector(sweep(risk, 2, baselines) %*% weights)
}

marginal_label <- function(estimand, measure) {
  scale_label <- dplyr::recode_values(
    measure,
    c("OR", "RR") ~ "risk difference",
    "MD" ~ "mean difference",
    "SMD" ~ "standardised mean difference",
    unmatched = "error")

  dplyr::recode_values(
    estimand,
    "RD" ~ "Risk difference",
    "ARR" ~ "Absolute risk reduction",
    "ATE" ~ paste0("Average treatment effect (", scale_label, ")"),
    "ATT" ~ paste0("Average treatment effect on the treated (", scale_label, ")"),
    unmatched = "error")
}

#' @export
print.bayesma_marginal <- function(x, digits = 3, ...) {

  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)

  cat(x$meta$label, "\n", sep = "")
  cat("  Method: ", x$meta$method, "\n", sep = "")
  cat("  Fit: ", x$meta$measure, ", ", gsub("_", " ", x$meta$stage), ", ", gsub("_", " ", x$meta$model_type), "\n\n", sep = "")

  x$summary |>
    dplyr::transmute(
      type,
      `Estimate [95% CrI]` = paste0(fmt(median), " [", fmt(lower), ", ", fmt(upper), "]"),
      `Pr(Benefit)` = format_prob(pr_benefit),
      dplyr::across(dplyr::any_of("pr_delta"), format_prob, .names = "Pr(Benefit > delta)")) |>
    as.data.frame() |>
    print(row.names = FALSE, right = FALSE)

  invisible(x)
}

#' Table of a marginal estimand
#'
#' @param x A `bayesma_marginal` object from [bayesma_marginal()].
#' @param digits Number of decimal places for the estimates.
#' @param title Optional table title. Defaults to the estimand.
#'
#' @returns A [gt::gt()] table.
#' @seealso [bayesma_marginal()].
#' @export
marginal_table <- function(x, digits = 3, title = NULL) {

  if (!inherits(x, "bayesma_marginal")) {
    cli::cli_abort("{.arg x} must be an object from {.fn bayesma_marginal}.")
  }

  has_delta <- "pr_delta" %in% names(x$summary)

  tbl <- x$summary |>
    dplyr::mutate(dplyr::across(dplyr::starts_with("pr_"), format_prob)) |>
    gt::gt(rowname_col = "type") |>
    gt::fmt_number(columns = c(median, lower, upper), decimals = digits) |>
    gt::cols_align("right", columns = dplyr::starts_with("pr_")) |>
    gt::cols_label(median = "Median", lower = "2.5%", upper = "97.5%", pr_benefit = "Pr(Benefit)") |>
    gt::tab_header(title = title %||% x$meta$label) |>
    gt::tab_source_note(paste0("Method: ", x$meta$method, ".")) |>
    gt::tab_source_note(paste0("Benefit = ", x$meta$benefit, " values of ", x$meta$measure, "."))

  if (has_delta) {
    tbl <- tbl |>
      gt::cols_label(pr_delta = paste0("Pr(Benefit > ", x$meta$prob_delta, ")"))
  }
  tbl
}
