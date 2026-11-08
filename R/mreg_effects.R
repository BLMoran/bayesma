# ---- Moderator effects and contrasts (meta-regression) ------------------------
# Effects are built on the link scale from the posterior draws:
#   effect(group) = mu + x_group' beta
# where only the chosen moderator varies; all other moderators are held at
# their mean (continuous) or reference level (factors). Ratio measures are
# exponentiated at the end, so differences become ratios (e.g. ratio of ORs).

#' Effects and contrasts at moderator values from a meta-regression
#'
#' Builds the pooled effect at chosen values of one moderator,
#' \eqn{\mu + x^\top\beta}, holding the other moderators at their means
#' (continuous) or reference levels (factors), and the contrasts between them.
#' Ratio measures are exponentiated, so contrasts become ratios (e.g. ratios of
#' ORs).
#'
#' @param x A meta-regression fit from [bayesma_mreg()].
#' @param moderator Name of the moderator, as a string.
#' @param at Values of the moderator. For factors, defaults to all levels; for
#'   continuous moderators it is required.
#' @param labels Optional labels for the subgroups.
#' @param comparisons `"pairwise"` (all pairs) or `"reference"` (each subgroup
#'   versus the first).
#'
#' @returns An object of class `bayesma_mreg_effects` with a `summary` tibble
#'   (median, 95% CrI and `Pr(Benefit)` per subgroup and contrast) and the
#'   `draws`.
#' @seealso [mreg_table()], [mreg_plot()].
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
#' sg <- mreg_effects(fit_reg, "Surgery", comparisons = "reference")
#' mreg_table(sg)
#' mreg_plot(sg)
#' }
#' @export
mreg_effects <- function(x,
                         moderator,
                         at = NULL,
                         labels = NULL,
                         comparisons = c("pairwise", "reference")) {

  if (!inherits(x, "bayesma_mreg")) {
    cli::cli_abort("{.arg x} must be a meta-regression fit from {.fn bayesma_mreg}.")
  }

  comparisons <- rlang::arg_match(comparisons)
  m <- x$meta$mods_info
  props <- x$meta$measure_props
  tf <- if (props$log_scale) exp else identity

  # ---- Moderator values -> rows of the (scaled) design matrix ----
  is_factor <- moderator %in% names(m$xlev)

  if (is_factor) {
    lvls <- m$xlev[[moderator]]
    groups <- at %||% lvls
    if (!all(groups %in% lvls)) {
      cli::cli_abort("{.arg at} must be levels of {.val {moderator}}: {.val {lvls}}.")
    }
    X <- purrr::map(groups, \(g) {
      row <- rlang::set_names(rep(0, length(m$names)), m$names)
      col <- paste0(moderator, g)
      if (col %in% m$names) row[[col]] <- 1
      row
    })
  } else {
    if (!moderator %in% m$names) {
      cli::cli_abort(c(
        "{.val {moderator}} is not a moderator in this model.",
        "i" = "Moderators: {.val {all.vars(m$formula)}}."))
    }
    if (is.null(at)) {
      cli::cli_abort("{.arg at} is required for continuous moderator {.val {moderator}}, e.g. {.code at = c(1, 5)}.")
    }
    groups <- at
    X <- purrr::map(at, \(v) {
      row <- rlang::set_names(rep(0, length(m$names)), m$names)
      row[[moderator]] <- (v - m$center[[moderator]]) / m$scale[[moderator]]
      row
    })
  }

  labels <- labels %||% (if (is_factor) as.character(groups) else paste0(moderator, " = ", groups))
  if (length(labels) != length(groups)) {
    cli::cli_abort("{.arg labels} must have length {length(groups)}.")
  }

  # ---- Draws (link scale) ----
  mu <- as.vector(posterior::extract_variable(x$fit$draws("mu"), "mu"))
  beta <- unclass(posterior::as_draws_matrix(x$fit$draws("beta")))

  effects <- purrr::map(X, \(row) mu + as.vector(beta %*% row)) |>
    rlang::set_names(labels)

  # ---- Contrasts ----
  pairs <- switch(
    comparisons,
    pairwise = utils::combn(seq_along(labels), 2, simplify = FALSE),
    reference = purrr::map(seq_along(labels)[-1], \(j) c(1, j)))

  sep <- if (props$log_scale) " / " else " \u2212 "

  diffs <- pairs |>
    purrr::map(\(p) effects[[p[2]]] - effects[[p[1]]]) |>
    rlang::set_names(purrr::map_chr(pairs, \(p) paste0(labels[p[2]], sep, labels[p[1]])))

  # ---- Summaries ----
  better <- switch(
    x$summary$settings$benefit,
    lower = \(v) v < 0,
    higher = \(v) v > 0)

  summarise_group <- \(draws, type) {
    draws |>
      purrr::imap(\(v, nm) tibble::tibble(
        group = nm,
        type = type,
        median = tf(stats::median(v)),
        lower = tf(stats::quantile(v, 0.025, names = FALSE)),
        upper = tf(stats::quantile(v, 0.975, names = FALSE)),
        pr_benefit = mean(better(v)))) |>
      purrr::list_rbind()
  }

  summary <- dplyr::bind_rows(
    summarise_group(effects, "Effect"),
    summarise_group(diffs, "Difference"))

  draws <- c(effects, diffs) |>
    purrr::imap(\(v, nm) tibble::tibble(.draw = seq_along(v), group = nm, value = tf(v))) |>
    purrr::list_rbind() |>
    dplyr::mutate(type = dplyr::if_else(group %in% names(diffs), "Difference", "Effect"))

  structure(
    list(
      summary = summary,
      draws = draws,
      meta = list(
        moderator = moderator,
        labels = labels,
        is_factor = is_factor,
        measure = x$meta$measure,
        measure_props = props,
        benefit = x$summary$settings$benefit,
        model_type = x$meta$model_type,
        other_mods = setdiff(all.vars(m$formula), moderator))),
    class = "bayesma_mreg_effects")
}

# ---- Print -------------------------------------------------------------------

#' @export
print.bayesma_mreg_effects <- function(x, digits = 2, ...) {

  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)
  props <- x$meta$measure_props

  cat("Effects by ", x$meta$moderator, " (", props$label, ")\n", sep = "")

  x$summary |>
    dplyr::transmute(
      type,
      group,
      `Estimate [95% CrI]` = paste0(fmt(median), " [", fmt(lower), ", ", fmt(upper), "]"),
      `Pr(Benefit)` = format_prob(pr_benefit)) |>
    format(n = Inf) |>
    cat(sep = "\n")

  if (props$log_scale) cat("  Differences are ratios (", x$meta$measure, " ratio).\n", sep = "")
  cat("  Difference rows: Pr(first group better than second).\n")
  if (length(x$meta$other_mods) > 0) {
    cat("  Other moderators held at their mean / reference level: ",
        paste(x$meta$other_mods, collapse = ", "), "\n", sep = "")
  }

  invisible(x)
}

# ---- Table -------------------------------------------------------------------

#' Table of meta-regression effects
#'
#' @param x A `bayesma_mreg_effects` object from [mreg_effects()].
#' @param digits Number of decimal places.
#' @param title Optional table title.
#' @param units Optional units appended to the estimate column label.
#'
#' @returns A [gt::gt()] table.
#' @seealso [mreg_effects()].
#' @export
mreg_table <- function(x, digits = 2, title = NULL, units = NULL) {

  stopifnot(inherits(x, "bayesma_mreg_effects"))

  props <- x$meta$measure_props
  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)
  est_label <- paste0(x$meta$measure, if (!is.null(units)) paste0(", ", units), " [95% CrI]")

  tbl_df <- x$summary |>
    dplyr::transmute(
      type = dplyr::if_else(type == "Effect", "Effects", "Differences"),
      group,
      estimate = paste0(fmt(median), " [", fmt(lower), ", ", fmt(upper), "]"),
      pr_benefit = format_prob(pr_benefit))

  model_note <- paste0(
    "Bayesian ",
    if (x$meta$model_type == "random_effect") "random-effects" else "common-effect",
    " meta-regression with ", x$meta$moderator, " as a moderator",
    if (x$meta$model_type == "random_effect") "; between-study heterogeneity (\u03c4) shared across subgroups",
    if (length(x$meta$other_mods) > 0) {
      paste0("; other moderators (", paste(x$meta$other_mods, collapse = ", "),
             ") held at their mean / reference level")
    },
    ".")

  diff_note <- paste0(
    "For difference rows: posterior probability that the first-named subgroup has a ",
    if (x$meta$benefit == "lower") "lower" else "higher",
    " ", x$meta$measure, " than the second",
    if (props$log_scale) " (ratio below 1)" else "", ".")

  tbl_df |>
    gt::gt(groupname_col = "type", rowname_col = "group") |>
    gt::cols_label(estimate = est_label, pr_benefit = "Pr(Benefit)") |>
    gt::cols_align("center", columns = c(estimate, pr_benefit)) |>
    gt::tab_header(
      title = gt::md(paste0("**", title %||% paste("Effects by", x$meta$moderator), "**"))) |>
    gt::opt_align_table_header(align = "left") |>
    gt::tab_style(
      style = list(gt::cell_fill(color = "#EEF2F7"), gt::cell_text(weight = "bold")),
      locations = gt::cells_row_groups()) |>
    gt::tab_style(
      style = gt::cell_text(style = "italic"),
      locations = gt::cells_body(rows = type == "Differences")) |>
    gt::tab_footnote(model_note, locations = gt::cells_title("title")) |>
    gt::tab_footnote(diff_note, locations = gt::cells_row_groups(groups = "Differences")) |>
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
}

# ---- Plot --------------------------------------------------------------------

#' Plot meta-regression effects
#'
#' Plots the posterior of the effect at each moderator value and of the
#' contrasts between them.
#'
#' @param x A `bayesma_mreg_effects` object from [mreg_effects()].
#'
#' @returns A ggplot object.
#' @seealso [mreg_effects()].
#' @export
mreg_plot <- function(x) {

  stopifnot(inherits(x, "bayesma_mreg_effects"))

  props <- x$meta$measure_props
  null <- if (props$log_scale) 1 else 0

  df <- x$draws |>
    dplyr::mutate(
      type = factor(type, c("Effect", "Difference")),
      group = factor(group, unique(x$summary$group)))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = value, fill = group)) +
    ggplot2::geom_density(alpha = 0.5, colour = NA) +
    ggplot2::geom_vline(xintercept = null, linetype = "dashed", colour = "grey40") +
    ggplot2::facet_wrap(ggplot2::vars(type), ncol = 1, scales = "free_y") +
    ggplot2::labs(
      title = paste("Effects by", x$meta$moderator),
      x = if (props$log_scale) paste0(x$meta$measure, " (log scale)") else x$meta$measure,
      y = NULL, fill = NULL) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      legend.position = "bottom",
      axis.text.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank())

  if (props$log_scale) p <- p + ggplot2::scale_x_log10()
  p
}
