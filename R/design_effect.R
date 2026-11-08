#' Design effect for clustered and crossover trials
#'
#' Computes the design effect of each study from its trial design. Pass the
#' result to the `design_effect` argument of [bayesma()], which divides each
#' study's counts by it to give effective sample sizes.
#'
#' The design effects are:
#'
#' | `design` | Design effect | Needs |
#' |---|---|---|
#' | `"parallel"` | \eqn{1} | |
#' | `"cluster"` | \eqn{1 + (m - 1)\rho_w} | `m`, `rho_w` |
#' | `"crossover"` | \eqn{(1 - \rho_{wp}) / 2} | `rho_wp` |
#' | `"cluster_crossover"` | \eqn{1 + (m - 1)\rho_w - m\rho_b} | `m`, `rho_w`, `rho_b` |
#'
#' A design effect below 1 raises the effective sample size. This is usual for
#' crossover trials, and the formula assumes that the arm sizes count each
#' participant once: `n_ctrl + n_int` must equal the number of participants, so
#' a trial of 40 participants is entered as 20 and 20. Entering 40 in both arms
#' gives a standard error that is too small by a factor of \eqn{\sqrt{2}}.
#'
#' For cluster crossover trials, `n_ctrl + n_int` is the total number of
#' observations across both periods.
#'
#' @param design Trial design of each study: `"parallel"` (individually
#'   randomised), `"cluster"`, `"crossover"` or `"cluster_crossover"`.
#' @param m Mean number of participants per cluster, or per cluster-period for
#'   cluster crossover trials.
#' @param rho_w Within-period intracluster correlation.
#' @param rho_b Between-period intracluster correlation.
#' @param rho_wp Within-person correlation across periods.
#'
#' @details `m`, `rho_w`, `rho_b` and `rho_wp` have length 1 or the length of
#'   `design`, and can be `NA` for studies whose design does not use them.
#'
#' @returns A numeric vector the same length as `design`.
#' @seealso [bayesma()], and `vignette("design-effects")`.
#' @export
#' @examples
#' design_effect("cluster", m = 20, rho_w = 0.05)
#' design_effect("crossover", rho_wp = 0.6)
#' design_effect("cluster_crossover", m = 20, rho_w = 0.05, rho_b = 0.02)
#'
#' trials <- tibble::tibble(
#'   design = c("parallel", "cluster", "crossover"),
#'   m = c(NA, 15, NA),
#'   rho_w = c(NA, 0.04, NA),
#'   rho_wp = c(NA, NA, 0.7)
#' )
#' dplyr::mutate(trials, deff = design_effect(design, m = m, rho_w = rho_w, rho_wp = rho_wp))
design_effect <- function(design, m = NULL, rho_w = NULL, rho_b = NULL, rho_wp = NULL) {

  designs <- c("parallel", "cluster", "crossover", "cluster_crossover")
  if (!is.character(design) || length(design) == 0 || !all(design %in% designs)) {
    bad <- setdiff(as.character(design), designs)
    cli::cli_abort(c(
      "{.arg design} must only contain {.or {.val {designs}}}.",
      "x" = if (length(bad) > 0) "Found {.val {bad}}."))
  }

  n <- length(design)
  check_design_input(m, n, lower = 1)
  check_design_input(rho_w, n, lower = -1, upper = 1)
  check_design_input(rho_b, n, lower = -1, upper = 1)
  check_design_input(rho_wp, n, lower = -1, upper = 1)

  m <- rep_len(m %||% NA_real_, n)
  rho_w <- rep_len(rho_w %||% NA_real_, n)
  rho_b <- rep_len(rho_b %||% NA_real_, n)
  rho_wp <- rep_len(rho_wp %||% NA_real_, n)

  check_design_needs(design == "cluster", "cluster", list(m = m, rho_w = rho_w))
  check_design_needs(design == "crossover", "crossover", list(rho_wp = rho_wp))
  check_design_needs(design == "cluster_crossover", "cluster_crossover",
                     list(m = m, rho_w = rho_w, rho_b = rho_b))

  deff <- dplyr::case_when(
    design == "parallel" ~ 1,
    design == "cluster" ~ 1 + (m - 1) * rho_w,
    design == "crossover" ~ (1 - rho_wp) / 2,
    design == "cluster_crossover" ~ 1 + (m - 1) * rho_w - m * rho_b)

  if (any(deff <= 0)) {
    cli::cli_abort(c(
      "The design effect must be positive, but is not at position{?s} {which(deff <= 0)}.",
      "i" = "For cluster crossover trials, {.arg rho_b} is usually smaller than {.arg rho_w}; for crossover trials, {.arg rho_wp} must be below 1."))
  }

  deff
}

check_design_input <- function(x,
                               n,
                               lower = -Inf,
                               upper = Inf,
                               arg = rlang::caller_arg(x),
                               call = rlang::caller_env()) {
  if (is.null(x)) return(invisible(x))
  if (!is.numeric(x) && !all(is.na(x))) {
    cli::cli_abort("{.arg {arg}} must be numeric.", call = call)
  }
  if (!length(x) %in% c(1L, n)) {
    cli::cli_abort("{.arg {arg}} must have length 1 or {n}, not {length(x)}.", call = call)
  }
  if (any(x < lower | x > upper, na.rm = TRUE)) {
    cli::cli_abort("{.arg {arg}} must be between {lower} and {upper}.", call = call)
  }
  invisible(x)
}

check_design_needs <- function(rows, design, inputs, call = rlang::caller_env()) {
  missing_args <- names(purrr::keep(inputs, \(x) any(is.na(x[rows]))))
  if (length(missing_args) > 0) {
    cli::cli_abort("{.val {design}} trials need {.arg {missing_args}}, with no missing values for those trials.", call = call)
  }
  invisible(rows)
}

# ---- Effective sample sizes ---------------------------------------------------
# Counts become `.eff_*` columns and `cols` is pointed at them, so every later
# step uses the effective sizes while the observed columns stay in the data.

design_scaled_args <- c("event_ctrl", "event_int", "n_ctrl", "n_int", "time_ctrl", "time_int")

validate_design_effect <- function(deff, labels, call) {

  if (!is.numeric(deff) || !length(deff) %in% c(1L, length(labels))) {
    cli::cli_abort("{.arg design_effect} must be numeric with length 1 or one value per row.", call = call)
  }
  deff <- rep_len(deff, length(labels))

  bad <- unique(labels[is.na(deff) | deff <= 0])
  if (length(bad) > 0) {
    cli::cli_abort(c(
      "{.arg design_effect} must be positive and not missing.",
      "x" = "Check {length(bad)} stud{?y/ies}: {.val {bad}}.",
      "i" = "Use 1 for individually randomised parallel trials."), call = call)
  }

  below_one <- unique(labels[deff < 1])
  if (length(below_one) > 0) {
    cli::cli_inform(c(
      "i" = "{length(below_one)} stud{?y has/ies have} a design effect below 1, which raises the effective sample size.",
      "i" = "For crossover trials, the arm sizes must add up to the number of participants. See {.fn design_effect}."),
      .frequency = "once", .frequency_id = "bayesma_design_effect_below_one")
  }

  deff
}

apply_design_effect <- function(data, cols, design_effect, call = rlang::caller_env()) {

  deff <- validate_design_effect(rlang::eval_tidy(design_effect, data), data$study_label, call)

  scaled <- cols[design_scaled_args] |>
    purrr::discard(rlang::quo_is_null)

  observed <- purrr::map(scaled, \(q) rlang::eval_tidy(q, data))
  effective <- purrr::map(observed, \(x) x / deff)
  eff_names <- paste0(".eff_", names(scaled))

  too_small <- effective[intersect(names(effective), c("n_ctrl", "n_int"))] |>
    purrr::map(\(n) n <= 1) |>
    purrr::reduce(`|`, .init = rep(FALSE, nrow(data)))
  if (any(too_small)) {
    cli::cli_abort(c(
      "The effective sample size is 1 or less in an arm of {sum(too_small)} stud{?y/ies}: {.val {data$study_label[too_small]}}.",
      "i" = "Check {.arg design_effect} and the arm sizes."), call = call)
  }

  data[eff_names] <- effective
  cols[names(scaled)] <- purrr::map(eff_names, \(nm) rlang::new_quosure(rlang::sym(nm)))

  list(
    data = data,
    cols = cols,
    adjustment = tibble::tibble(
      study_label = data$study_label,
      design_effect = deff,
      !!!observed,
      !!!rlang::set_names(effective, paste0(names(scaled), "_eff"))))
}
