pkg_path <- path.expand("~/Documents/Research/Projects/Current Projects/R Packages/bayesma")

backends <- c("cmdstanr", "stanr", "rstan", "stanli")

models <- list(
  `NNHM Two-Stage` = list(),
  `Binomial One-Stage RE` = list(stage = "one_stage"),
  `Two-Cluster RE Mixture` = list(re_dist = "two_cluster"),
  `Bias-Corrected (Jung)` = list(model_type = "bc_jung", rob_var = quote(Overall)))

sampler <- list(
  chains = 4,
  parallel_chains = 4,
  iter_warmup = 1000,
  iter_sampling = 1000,
  seed = 1,
  adapt_delta = 0.8,
  max_treedepth = 10)

# each backend runs in a fresh R process: rstan and stanr load clashing TBB libraries
run_backend <- function(backend, models, sampler, pkg_path) {
  pkgload::load_all(pkg_path, quiet = TRUE)

  base_args <- list(
    bayesma::binary_outcome,
    measure = "OR",
    study_var = quote(Author),
    year_var = quote(Year),
    event_ctrl = quote(Event_Control),
    n_ctrl = quote(N_Control),
    event_int = quote(Event_Intervention),
    n_int = quote(N_Intervention),
    mu_prior = "normal(0, 1)",
    tau_prior = "normal(0, 0.5)")

  fit_one <- function(args, model) {
    start <- Sys.time()
    fit <- do.call(bayesma::bayesma, c(base_args, args, list(backend = backend), sampler))
    seconds <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    divergences <- sum(fit$fit$diagnostic_summary()$num_divergent)

    fit$summary$estimates |>
      dplyr::filter(variable %in% c("mu", "tau")) |>
      dplyr::transmute(
        model = model,
        backend = backend,
        seconds = seconds,
        parameter = variable,
        median,
        lower = q2.5,
        upper = q97.5,
        rhat,
        ess_bulk,
        divergences = divergences,
        error = NA_character_)
  }

  purrr::imap(models, \(args, model) {
    tryCatch(
      fit_one(args, model),
      error = \(e) tibble::tibble(model = model, backend = backend, error = conditionMessage(e)))
  }) |>
    purrr::list_rbind()
}

results <- backends |>
  purrr::map(\(backend) {
    tryCatch(
      callr::r(run_backend, args = list(backend, models, sampler, pkg_path), show = TRUE),
      error = \(e) tibble::tibble(model = names(models), backend = backend, error = conditionMessage(e)))
  }) |>
  purrr::list_rbind()

failures <- results |>
  dplyr::filter(!is.na(error)) |>
  dplyr::distinct(model, backend, error)

if (nrow(failures) > 0) print(failures)

fmt_interval <- function(m, l, u, digits = 2) {
  fmt <- paste0("%.", digits, "f")
  paste0(sprintf(fmt, m), " [", sprintf(fmt, l), ", ", sprintf(fmt, u), "]")
}

comparison <- results |>
  dplyr::filter(is.na(error)) |>
  dplyr::mutate(estimate = fmt_interval(median, lower, upper)) |>
  dplyr::summarise(
    seconds = dplyr::first(seconds),
    mu = estimate[parameter == "mu"],
    tau = estimate[parameter == "tau"],
    max_rhat = max(rhat),
    min_ess = min(ess_bulk),
    divergences = dplyr::first(divergences),
    .by = c(model, backend)) |>
  dplyr::mutate(
    model = factor(model, names(models)),
    backend = factor(backend, backends)) |>
  dplyr::arrange(model, backend)

tbl_comparison <- comparison |>
  dplyr::mutate(dplyr::across(c(model, backend), as.character)) |>
  gt::gt(groupname_col = "model", rowname_col = "backend") |>
  gt::cols_label(
    seconds = "Run time (s)",
    mu = "μ (OR) [95% CrI]",
    tau = "τ [95% CrI]",
    max_rhat = "Max Rhat",
    min_ess = "Min Bulk ESS",
    divergences = "Divergences") |>
  gt::fmt_number(columns = seconds, decimals = 1) |>
  gt::fmt_number(columns = max_rhat, decimals = 3) |>
  gt::fmt_integer(columns = c(min_ess, divergences)) |>
  gt::cols_align(align = "center") |>
  gt::tab_footnote(
    footnote = "Includes compiling the Stan program.",
    locations = gt::cells_column_labels(columns = seconds))

if ("Bias-Corrected (Jung)" %in% comparison$model) {
  tbl_comparison <- gt::tab_footnote(
    tbl_comparison,
    footnote = "Bias-corrected pooled effect.",
    locations = gt::cells_row_groups(groups = "Bias-Corrected (Jung)"))
}

tbl_comparison
