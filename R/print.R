model_formula <- function(stage, likelihood, model_type, re_dist = "normal", small_sample = "none",
                          has_mods = FALSE, meta = NULL) {
  re_lab <- re_dist_props(re_dist)$label

  if (model_type == "pet_peese") {
    x_i <- if (identical(meta$pet_peese$selected, "PEESE")) "sigma_i^2" else "sigma_i"
    return(c(
      "y_i ~ Normal(theta_i, sigma_i^2)",
      glue::glue("theta_i ~ {re_lab}(mu + b * {x_i}, tau^2)"),
      "mu = effect in a study with sigma_i = 0"))
  }

  if (is_selmix(model_type)) return(selmix_formula(meta, html = FALSE))

  if (model_type == "copas") {
    return(c(
      "y_i | z_i > 0 ~ Normal(theta_i, sigma_i^2)",
      "z_i = gamma0 + gamma1 / sigma_i + delta_i, Cor(y_i, z_i) = rho",
      glue::glue("theta_i ~ {re_lab}(mu, tau^2)")))
  }

  if (is_bc(model_type)) {
    s <- if (identical(meta$bias$direction, "negative")) "-" else ""
    bias_ind <- if (model_type == "bc_jung") {
      "I_i = 0 (low RoB), 1 (high RoB), ~ Bernoulli(pi_bias) (unclear RoB)"
    } else if (!is.null(meta$bias_mods_info)) {
      "I_i ~ Bernoulli(pi_i), logit(pi_i) = a0 + x_i'a"
    } else {
      "I_i ~ Bernoulli(pi_bias)"
    }
    return(c(
      "y_i ~ Normal(theta_i^B, sigma_i^2)",
      "theta_i^B = theta_i + I_i * beta_i",
      "theta_i ~ Normal(mu, tau^2)",
      glue::glue("beta_i ~ Normal({s}mu_beta, tau^2 (1 / q_i - 1)), q_i ~ Beta(nu, 1)"),
      bias_ind))
  }

  re <- has_re(model_type)
  loc <- if (has_mods) "mu + x_i'beta" else "mu"
  eff <- if (re) "theta_i" else if (has_mods) "(mu + x_i'beta)" else "mu"

  lik <- if (stage == "two_stage") {
    if (small_sample == "hksj") {
      glue::glue("y_i ~ Student-t(S - 1, {eff}, phi^2 * sigma_i^2)")
    } else {
      glue::glue("y_i ~ Normal({eff}, sigma_i^2)")
    }
  } else {
    switch(
      likelihood,
      gaussian = c(
        "y_ij ~ Normal(eta_ij, sigma_ij^2)",
        glue::glue("eta_ij = gamma_i + {eff} * treat_ij")),
      binomial = c(
        "r_ij ~ Binomial(n_ij, p_ij)",
        glue::glue("logit(p_ij) = gamma_i + {eff} * treat_ij")),
      poisson = c(
        "e_ij ~ Poisson(t_ij * lambda_ij)",
        glue::glue("log(lambda_ij) = gamma_i + {eff} * treat_ij")))
  }

  c(lik, if (re) glue::glue("theta_i ~ {re_lab}({loc}, tau^2)"))
}

format_prior <- function(prior, lower_bound = FALSE) {
  labels <- c(
    normal = "Normal",
    student_t = "Student-t",
    cauchy = "Cauchy",
    double_exponential = "Laplace",
    logistic = "Logistic",
    exponential = "Exponential",
    lognormal = "Log-normal",
    gamma = "Gamma",
    inv_gamma = "Inverse-Gamma",
    uniform = "Uniform",
    beta = "Beta")

  dist <- stringr::str_extract(prior, "^\\s*[a-z_]+") |> trimws()
  args <- stringr::str_extract(prior, "\\(.*\\)") |>
    stringr::str_replace_all("\\s*,\\s*", ", ")
  arg_vals <- args |>
    stringr::str_remove_all("[()]") |>
    stringr::str_split(",\\s*") |>
    purrr::pluck(1) |>
    as.numeric()

  label <- if (dist %in% names(labels)) labels[[dist]] else stringr::str_to_title(dist)

  if (lower_bound && dist %in% c("normal", "student_t", "cauchy", "double_exponential", "logistic")) {
    loc <- if (dist == "student_t") arg_vals[2] else arg_vals[1]
    label <- if (isTRUE(loc == 0)) paste0("Half-", label) else paste0("Truncated ", label)
  }

  paste0(label, args)
}

pooled_heading <- function(meta) {
  if (!is.null(meta$mods_info)) return("Effect at Moderator Means/Reference")
  switch(
    meta$model_type,
    pet_peese = "Pooled Effect at SE = 0",
    bc_verde = ,
    bc_jung = "Bias-Corrected Pooled Effect",
    copas = ,
    selection = "Selection-Adjusted Pooled Effect",
    mixture = if (isTRUE(meta$bias$selection)) "Selection-Adjusted Mixture Mean" else "Mixture Mean",
    outlier = if (isTRUE(meta$bias$selection)) "Outlier-Robust, Selection-Adjusted Pooled Effect" else "Outlier-Robust Pooled Effect",
    "Pooled Effect")
}

print_draws_info <- function(fit) {
  md <- fit$metadata()
  chains <- fit$num_chains()
  cat(
    "      Draws: ", chains, " chains, each with iter_sampling = ", md$iter_sampling,
    "; warmup = ", md$iter_warmup, ";\n",
    "             total post-warmup draws = ", chains * (md$iter_sampling %/% md$thin), "\n",
    "    Backend: ", backend_label(md$backend), "\n",
    "    Sampler: ", engine_label(md$engine), "\n",
    sep = "")
  invisible(fit)
}

print_sampler_note <- function(fit, ess = c("bulk_tail", "bulk")) {
  ess <- rlang::arg_match(ess)
  ess_text <- switch(ess,
    bulk_tail = "Bulk_ESS\nand Tail_ESS are effective sample size measures",
    bulk = "Bulk_ESS\nis an effective sample size measure")
  cat(
    "Draws were sampled using ", engine_label(fit$metadata()$engine), ". For each parameter, ", ess_text, ", and Rhat is the\n",
    "potential scale reduction factor on split chains (at convergence, Rhat = 1).\n",
    sep = "")
  invisible(fit)
}

#' @export
print.bayesma <- function(x, digits = 2, ...) {
  digits <- as.integer(digits)

  props <- x$meta$measure_props
  re <- has_re(x$meta$model_type)
  mods <- x$meta$mods_info
  bias_vars <- x$summary$bias_vars
  re_vars <- x$summary$re_vars

  tab <- x$summary$estimates |>
    dplyr::transmute(
      variable,
      Estimate = mean,
      Est.Error = sd,
      `l-95% CI` = q2.5,
      `u-95% CI` = q97.5,
      Rhat = rhat,
      Bulk_ESS = ess_bulk,
      Tail_ESS = ess_tail) |>
    dplyr::mutate(
      dplyr::across(Estimate:`u-95% CI`, \(v) round(v, digits)),
      Rhat = round(Rhat, 2),
      dplyr::across(c(Bulk_ESS, Tail_ESS), \(v) as.integer(round(v))))

  print_rows <- function(labels) {
    tab |>
      dplyr::filter(variable %in% names(labels)) |>
      dplyr::mutate(variable = unname(labels[variable])) |>
      as.data.frame() |>
      tibble::column_to_rownames("variable") |>
      format() |>
      as.matrix() |>
      print(quote = FALSE, right = TRUE)
  }

  cat("      Model:", model_label(x$meta$model_type, x$meta), "\n")
  if (has_z(x$meta$model_type) && !identical(x$meta$re_dist, "normal")) {
    cat("  RE dist.:", re_dist_props(x$meta$re_dist)$label, "\n")
  }
  cat("      Stage:", stringr::str_to_title(gsub("_", " ", x$meta$stage)), "\n")
  cat(" Likelihood:", if (x$meta$stage == "one_stage") stringr::str_to_title(x$meta$likelihood) else "Gaussian", "\n")
  cat("    Measure:", x$meta$measure, "\n")
  ss <- x$meta$small_sample %||% "none"
  if (ss != "none") cat("     Adjust:", c(hksj = "HKSJ", t_approx = "t-approximation")[[ss]], "\n")
  cat("    Studies:", x$stan_data$S, "\n")
  if (!is.null(x$meta$arm_var)) {
    cat("  Contrasts: ", x$meta$n_contrasts, " (multi-arm",
        if (has_re(x$meta$model_type)) "; random effects correlated 0.5 within a study", ")\n", sep = "")
  }
  if (!is.null(x$meta$design_adjustment)) {
    deff_range <- round(range(x$meta$design_adjustment$design_effect), 2)
    cat("     Design: Effective sample sizes (design effects ", deff_range[1], " to ", deff_range[2], ")\n", sep = "")
  }
  print_draws_info(x$fit)
  cat("\n")

  cat("Formula:\n")
  model_formula(x$meta$stage, x$meta$likelihood, x$meta$model_type,
                x$meta$re_dist %||% "normal", x$meta$small_sample %||% "none",
                has_mods = !is.null(mods), meta = x$meta) |>
    purrr::walk(\(l) cat("  ", l, "\n", sep = ""))
  if (!is.null(mods)) cat("  x_i: ", deparse(mods$formula[[2]]), "\n", sep = "")
  cat("\n")

  cat("Priors:\n")
  pl <- prior_par_labels(x$meta)
  cat(sprintf("  %-5s ~", pl[["mu"]]), format_prior(x$meta$mu_prior), "\n")
  if (!is.null(mods)) cat("  beta  ~", format_prior(x$meta$beta_prior), "(scaled moderators)\n")
  if (re) cat(sprintf("  %-5s ~", pl[["tau"]]), format_prior(x$meta$tau_prior, lower_bound = TRUE), "\n")
  if (!is.null(x$meta$nu_prior)) cat("  nu    ~", format_prior(x$meta$nu_prior), "(truncated at 2)\n")
  if (!is.null(x$meta$alpha_prior)) cat("  alpha ~", format_prior(x$meta$alpha_prior), "\n")
  if (!is.null(x$meta$w_prior)) cat("  w     ~", format_prior(x$meta$w_prior), "(mixture weight)\n")
  if (!is.null(x$meta$lambda_prior)) cat("  lambda ~", format_prior(x$meta$lambda_prior), "(mixture separation)\n")
  if (!is.null(x$meta$phi_prior)) cat("  phi   ~", format_prior(x$meta$phi_prior, lower_bound = TRUE), "\n")
  if (!is.null(x$meta$gamma_prior)) cat("  gamma ~", format_prior(x$meta$gamma_prior), "\n")
  bias_prior_lines(x$meta) |>
    purrr::iwalk(\(v, nm) cat("  ", stringr::str_pad(nm, 5, side = "right"), " ~ ", v, "\n", sep = ""))
  cat("\n")

  cat(pooled_heading(x$meta), " (", props$label, "):\n", sep = "")
  print_rows(c(mu = "mu", if (re) c(theta_new = "prediction")))
  if (props$log_scale) cat("  Estimates exponentiated; Est.Error is on the log scale.\n")
  cat("\n")

  if (!is.null(mods)) {
    cat("Moderators (per unit increase):\n")
    print_rows(rlang::set_names(mods$names, paste0("b_", mods$names)))
    if (props$log_scale) cat("  Estimates are ratios of ", x$meta$measure, "s.\n", sep = "")
    cat("\n")
  }

  if (re) {
    cat(if (is.null(mods)) "Heterogeneity:\n" else "Residual Heterogeneity:\n")
    print_rows(c(tau = "tau"))
    cat("\n")
  }

  if (!is.null(re_vars)) {
    cat("Random-Effects Distribution (", re_dist_props(x$meta$re_dist)$label, "):\n", sep = "")
    print_rows(rlang::set_names(re_vars$label, re_vars$variable))
    print_re_dist_notes(x)
    cat("\n")
  }

  if (!is.null(bias_vars) && nrow(bias_vars) > 0) {
    bias_groups <- bias_var_groups(bias_vars)
    unique(bias_groups) |>
      purrr::walk(\(g) {
        bv <- bias_vars[bias_groups == g, ]
        if (g != bias_groups[1]) cat("\n")
        cat(g, ":\n", sep = "")
        print_rows(rlang::set_names(bv$label, bv$variable))
      })
    print_bias_notes(x)
    cat("\n")
  }

  cat("Probabilities:\n", sep = "")
  x$summary$probabilities |>
    dplyr::transmute(
      label = stringr::str_pad(label, max(nchar(label)), side = "right"),
      value = format_prob(value)) |>
    purrr::pwalk(\(label, value) cat("  ", label, "  ", value, "\n", sep = ""))
  print_re_clusters(x)
  cat("\n")

  print_sampler_note(x$fit)

  invisible(x)
}

prior_par_labels <- function(meta, html = FALSE) {
  mu <- if (html) "\u03bc" else "mu"
  tau <- if (html) "\u03c4" else "tau"
  sub <- \(x, s) if (html) paste0(x, "<sub>", s, "</sub>") else paste0(x, "_", s)
  mix <- identical(meta$model_type, "mixture") && (meta$bias$components %||% 1) > 1
  if (!mix) return(c(mu = mu, tau = tau))
  c(mu = sub(mu, if (is.null(meta$bias$gap_prior)) "m" else "1"), tau = sub(tau, "m"))
}
