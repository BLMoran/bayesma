model_formula_html <- function(stage, likelihood, model_type, re_dist = "normal", small_sample = "none",
                               has_mods = FALSE, meta = NULL) {
  sub <- \(x, s) glue::glue("{x}<sub>{s}</sub>")
  re_lab <- switch(re_dist, normal = "N", student_t = "t<sub>\u03bd</sub>", skew_normal = "SN<sub>\u03b1</sub>",
                   two_cluster = "Mix<sub>w,\u03bb</sub>")
  y_i <- sub("y", "i")
  th_i <- sub("\u03b8", "i")
  sg_i <- sub("\u03c3", "i")

  if (model_type == "pet_peese") {
    x_i <- if (identical(meta$pet_peese$selected, "PEESE")) paste0(sg_i, "<sup>2</sup>") else sg_i
    return(paste(c(
      glue::glue("{y_i} ~ N({th_i}, {sg_i}<sup>2</sup>)"),
      glue::glue("{th_i} ~ {re_lab}(\u03bc + b{x_i}, \u03c4<sup>2</sup>)")), collapse = "<br>"))
  }

  if (is_selmix(model_type)) return(paste(selmix_formula(meta, html = TRUE), collapse = "<br>"))

  if (model_type == "copas") {
    return(paste(c(
      glue::glue("{y_i} | {sub('z', 'i')} > 0 ~ N({th_i}, {sg_i}<sup>2</sup>)"),
      glue::glue("{sub('z', 'i')} = \u03b3<sub>0</sub> + \u03b3<sub>1</sub>/{sg_i} + {sub('\u03b4', 'i')}, Cor({y_i}, {sub('z', 'i')}) = \u03c1"),
      glue::glue("{th_i} ~ {re_lab}(\u03bc, \u03c4<sup>2</sup>)")), collapse = "<br>"))
  }

  if (is_bc(model_type)) {
    s <- if (identical(meta$bias$direction, "negative")) "\u2212" else ""
    I_i <- sub("I", "i")
    bias_ind <- if (model_type == "bc_jung") {
      glue::glue("{I_i} = 0 (low RoB), 1 (high RoB), ~ Bern(\u03c0) (unclear RoB)")
    } else if (!is.null(meta$bias_mods_info)) {
      glue::glue("{I_i} ~ Bern({sub('\u03c0', 'i')}), logit({sub('\u03c0', 'i')}) = a<sub>0</sub> + {sub('x', 'i')}\u2032a")
    } else {
      glue::glue("{I_i} ~ Bern(\u03c0)")
    }
    return(paste(c(
      glue::glue("{y_i} ~ N({th_i}<sup>B</sup>, {sg_i}<sup>2</sup>), {th_i}<sup>B</sup> = {th_i} + {I_i}{sub('\u03b2', 'i')}"),
      glue::glue("{th_i} ~ N(\u03bc, \u03c4<sup>2</sup>), {sub('\u03b2', 'i')} ~ N({s}\u03bc<sub>\u03b2</sub>, \u03c4<sup>2</sup>(1/{sub('q', 'i')} \u2212 1))"),
      glue::glue("{bias_ind}, {sub('q', 'i')} ~ Beta(\u03bd, 1)")), collapse = "<br>"))
  }

  re <- has_re(model_type)
  loc <- if (has_mods) glue::glue("\u03bc + {sub('x', 'i')}\u2032\u03b2") else "\u03bc"
  eff <- if (re) th_i else if (has_mods) glue::glue("({loc})") else "\u03bc"
  lin <- glue::glue("{sub('\u03b3', 'i')} + {eff}\u00b7j")

  lik <- if (stage == "two_stage") {
    if (small_sample == "hksj") {
      glue::glue("{y_i} ~ t<sub>S\u22121</sub>({eff}, \u03c6<sup>2</sup>{sg_i}<sup>2</sup>)")
    } else {
      glue::glue("{y_i} ~ N({eff}, {sg_i}<sup>2</sup>)")
    }
  } else {
    switch(
      likelihood,
      gaussian = glue::glue("{sub('\u0233', 'ij')} ~ N({lin}, {sub('\u03c3', 'ij')}<sup>2</sup>)"),
      binomial = c(
        glue::glue("{sub('r', 'ij')} ~ Bin({sub('n', 'ij')}, {sub('\u03c0', 'ij')})"),
        glue::glue("logit({sub('\u03c0', 'ij')}) = {lin}")),
      poisson = c(
        glue::glue("{sub('e', 'ij')} ~ Poisson({sub('t', 'ij')}{sub('\u03bb', 'ij')})"),
        glue::glue("log({sub('\u03bb', 'ij')}) = {lin}")))
  }

  c(lik, if (re) glue::glue("{th_i} ~ {re_lab}({loc}, \u03c4<sup>2</sup>)")) |>
    paste(collapse = "<br>")
}

model_subtitle <- function(x) {
  c(paste0(
    if (x$meta$stage == "one_stage") "One-Stage " else "Two-Stage ",
    model_label(x$meta$model_type, x$meta),
    " Model"),
    if (has_z(x$meta$model_type) && !identical(x$meta$re_dist, "normal")) {
      paste(re_dist_props(x$meta$re_dist)$label, "Random Effects")
    },
    paste(
      if (x$meta$stage == "one_stage") stringr::str_to_title(x$meta$likelihood) else "Gaussian",
      "Likelihood"),
    switch(
      x$meta$small_sample %||% "none",
      none = NULL,
      hksj = "HKSJ Adjustment",
      t_approx = "t-Approximation")) |>
    paste(collapse = " | ")
}

#' Summary table for a bayesma fit
#'
#' Builds a publication-ready `gt` table of the pooled effect, prediction,
#' heterogeneity, moderator and bias-model parameters and posterior
#' probabilities, with the model formula and priors in the header.
#'
#' @param x A `bayesma` object.
#' @param digits Number of decimal places for estimates.
#' @param study_label Noun used for the number of studies in the subtitle.
#'   Defaults to `"Studies"`.
#'
#' @returns A [gt::gt()] table.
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
#' bayesma_table(fit)
#' }
#' @export
bayesma_table <- function(x,
                          digits = 2,
                          study_label = NULL) {
  stopifnot(inherits(x, "bayesma"))

  props <- x$meta$measure_props
  settings <- x$summary$settings
  re <- has_re(x$meta$model_type)
  bias_vars <- x$summary$bias_vars
  re_vars <- x$summary$re_vars
  study_label <- if (is.null(study_label)) "Studies" else study_label
  fmt <- \(v) sprintf(paste0("%.", digits, "f"), v)
  fmt_val <- \(v) format(v, digits = 3)

  mods <- x$meta$mods_info
  pooled_group <- paste0(pooled_heading(x$meta), " (", props$label, ")")
  bias_group <- "Bias Model"
  bias_group_of <- if (!is.null(bias_vars)) {
    rlang::set_names(bias_var_groups(bias_vars, bias_group), bias_vars$variable)
  } else {
    rlang::set_names(character(), character())
  }
  bias_groups <- unique(unname(bias_group_of))
  re_group <- if (!is.null(re_vars)) paste0("Random-Effects Distribution (", re_dist_props(x$meta$re_dist)$label, ")")
  het_group <- if (is.null(mods)) "Heterogeneity" else "Residual Heterogeneity"
  mods_group <- "Moderators (per unit increase)"
  param_labels <- c(
    mu = "\u03bc", theta_new = "Prediction", tau = "\u03c4",
    if (!is.null(mods)) rlang::set_names(mods$names, paste0("b_", mods$names)),
    if (!is.null(bias_vars)) rlang::set_names(bias_vars$label, bias_vars$variable),
    if (!is.null(re_vars)) rlang::set_names(re_vars$label, re_vars$variable))

  est <- x$summary$estimates |>
    dplyr::filter(variable %in% names(param_labels)) |>
    dplyr::transmute(
      stat = variable,
      group = dplyr::case_when(
        variable == "tau" ~ het_group,
        variable %in% bias_vars$variable ~ unname(bias_group_of[variable]),
        variable %in% re_vars$variable ~ re_group %||% NA_character_,
        startsWith(variable, "b_") ~ mods_group,
        .default = pooled_group),
      parameter = unname(param_labels[variable]),
      estimate = dplyr::if_else(
        variable %in% c("bimodal", "re_sep"),
        sprintf("%.2f", mean),
        paste0(fmt(mean), " [", fmt(q2.5), ", ", fmt(q97.5), "]")),
      rhat = sprintf("%.2f", rhat),
      bulk_ess = as.character(round(ess_bulk)),
      tail_ess = as.character(round(ess_tail)))

  null_txt <- fmt_val(props$null_value)

  prob_labels <- c(
    benefit = paste0("Pr(Benefit > ", null_txt, ")"),
    delta = "Pr(Benefit > \u03b4)",
    rope_below = paste0("Pr(", x$meta$measure, " < ROPE)"),
    rope_within = paste0("Pr(", x$meta$measure, " within ROPE)"),
    rope_above = paste0("Pr(", x$meta$measure, " > ROPE)"),
    two_clusters = "Pr(Two clusters)")

  prob <- x$summary$probabilities |>
    dplyr::transmute(
      stat,
      group = "Probabilities",
      parameter = unname(prob_labels[stat]),
      estimate = format_prob(value))

  subtitle <- paste0(model_subtitle(x), " | ", x$stan_data$S, " ", study_label)

  prior_note <- c(
    paste0(prior_par_labels(x$meta, html = TRUE)[["mu"]], " ~ ", format_prior(x$meta$mu_prior)),
    if (!is.null(mods)) paste0("\u03b2 ~ ", format_prior(x$meta$beta_prior), " (scaled)"),
    if (re) paste0(prior_par_labels(x$meta, html = TRUE)[["tau"]], " ~ ", format_prior(x$meta$tau_prior, lower_bound = TRUE)),
    if (!is.null(x$meta$nu_prior)) paste0("\u03bd ~ ", format_prior(x$meta$nu_prior), " T[2, ]"),
    if (!is.null(x$meta$alpha_prior)) paste0("\u03b1 ~ ", format_prior(x$meta$alpha_prior)),
    if (!is.null(x$meta$w_prior)) paste0("w ~ ", format_prior(x$meta$w_prior)),
    if (!is.null(x$meta$lambda_prior)) paste0("\u03bb ~ ", format_prior(x$meta$lambda_prior)),
    purrr::imap_chr(bias_prior_lines(x$meta) %||% character(), \(v, nm) paste0(nm, " ~ ", v)),
    if (!is.null(x$meta$phi_prior)) paste0("\u03c6 ~ ", format_prior(x$meta$phi_prior, lower_bound = TRUE)),
    if (!is.null(x$meta$gamma_prior)) paste0("\u03b3 ~ ", format_prior(x$meta$gamma_prior))) |>
    paste(collapse = "<br>")

  model_note <- model_formula_html(x$meta$stage, x$meta$likelihood, x$meta$model_type,
                                   x$meta$re_dist %||% "normal", x$meta$small_sample %||% "none",
                                   has_mods = !is.null(mods), meta = x$meta)
  if (!is.null(mods)) {
    model_note <- paste0(model_note, "<br>", "x<sub>i</sub>: ", deparse(mods$formula[[2]]))
  }

  notes_html <- paste0(
    "<div style='display:flex; gap:2em; text-align:left; margin-top:0.6em; padding-top:0.6em; ",
    "border-top:1px solid #D3D3D3; font-size:90%;'>",
    "<div style='flex:1; text-align:left;'><b>Model:</b><br>", model_note, "</div>",
    "<div style='flex:1; text-align:left;'><b>Priors:</b><br>", prior_note, "</div>",
    "</div>")

  groups <- c(pooled_group, if (!is.null(mods)) mods_group, if (re) het_group, re_group,
              bias_groups, "Probabilities")

  tbl <- dplyr::bind_rows(est, prob) |>
    gt::gt(groupname_col = "group", rowname_col = "parameter") |>
    gt::row_group_order(groups = groups) |>
    gt::cols_hide(columns = stat) |>
    gt::cols_label(
      estimate = "Estimate [95% CrI]",
      rhat = "Rhat",
      bulk_ess = "Bulk ESS",
      tail_ess = "Tail ESS") |>
    gt::cols_align(align = "center", columns = c(estimate, rhat, bulk_ess, tail_ess)) |>
    gt::sub_missing(missing_text = "") |>
    gt::tab_header(
      title = gt::md(dplyr::case_when(
        !is.null(mods) ~ "**Bayesian Meta-Regression**",
        x$meta$model_type %in% bias_model_types ~ "**Bayesian Bias-Adjusted Meta-Analysis**",
        .default = "**Bayesian Meta-Analysis**")),
      subtitle = gt::html(paste0(subtitle, notes_html))) |>
    gt::opt_align_table_header(align = "left") |>
    gt::tab_options(
      table.border.bottom.style = "solid",
      table.border.bottom.width = gt::px(2),
      table.border.bottom.color = "black",
      table.border.top.style = "solid",
      table.border.top.width = gt::px(2),
      table.border.top.color = "black",
      heading.border.bottom.style = "solid",
      heading.border.bottom.width = gt::px(2),
      heading.border.bottom.color = "black",
      table_body.border.bottom.style = "solid",
      table_body.border.bottom.width = gt::px(2),
      table_body.border.bottom.color = "black",
      table.width = gt::px(750),
      data_row.padding = gt::px(8),
      data_row.padding.horizontal = gt::px(16),
      column_labels.padding.horizontal = gt::px(16)) |>
    gt::cols_width(
      parameter ~ gt::pct(28),
      estimate ~ gt::pct(30),
      c(rhat, bulk_ess, tail_ess) ~ gt::pct(14)) |>
    gt::tab_style(
      style = list(
        gt::cell_fill(color = "#EEF2F7"),
        gt::cell_text(weight = "bold")),
      locations = gt::cells_row_groups()) |>
    gt::tab_footnote(
      footnote = paste0("Benefit = ", settings$benefit, " values of ", x$meta$measure, "."),
      locations = gt::cells_row_groups(groups = "Probabilities"))

  if (props$log_scale) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = "Estimates and CrI exponentiated.",
        locations = gt::cells_column_labels(columns = estimate))
  }

  if (!is.null(mods)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          "Change in ", x$meta$measure, " per one-unit increase in the moderator",
          if (props$log_scale) paste0(" (ratio of ", x$meta$measure, "s)"),
          "; continuous moderators centred at their mean."),
        locations = gt::cells_row_groups(groups = mods_group))
  }

  if (!is.null(re_vars)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          switch(
            x$meta$re_dist,
            student_t = "nu < 10: heavy tails; large nu: close to normal.",
            skew_normal = "alpha > 0: right-skewed study effects; alpha < 0: left-skewed.",
            two_cluster = paste0(
              "Two clusters of study effects with a common within-cluster SD",
              if (props$log_scale) "; cluster means exponentiated",
              ". Pr(two clusters) = posterior probability that the distribution has two peaks (> 0.5 more likely than not; > 0.9 strong evidence).")),
          " \u03bc and \u03c4 are the overall mean and SD of the study effects."),
        locations = gt::cells_row_groups(groups = re_group))
  }

  if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0(
          model_label(x$meta$model_type, x$meta), ". ",
          if (props$log_scale && any(bias_vars$effect)) {
            if (x$meta$model_type == "mixture") "Component means exponentiated; other parameters on the analysis scale. "
            else "Biased-component mean exponentiated; other bias parameters on the analysis scale. "
          },
          if (is_bc(x$meta$model_type)) paste0("Bias direction: ", x$meta$bias$direction, "."),
          if (is_selmix(x$meta$model_type)) selmix_table_note(x$meta)),
        locations = gt::cells_row_groups(groups = bias_groups[1]))
  }

  if (!is.null(settings$prob_delta)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0("\u03b4 = ", fmt_val(settings$prob_delta)),
        locations = gt::cells_stub(rows = stat == "delta"))
  }

  if (!is.null(settings$rope_level)) {
    tbl <- tbl |>
      gt::tab_footnote(
        footnote = paste0("ROPE = [", fmt_val(settings$rope_level[1]), ", ",
                          fmt_val(settings$rope_level[2]), "]"),
        locations = gt::cells_stub(rows = startsWith(stat, "rope")))
  }

  if (!is.null(x$meta$design_adjustment)) {
    tbl <- tbl |>
      gt::tab_source_note("Effect sizes and standard errors use effective sample sizes (observed sizes divided by each study's design effect).")
  }
  tbl
}
