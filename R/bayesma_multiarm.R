multiarm_setup <- function(data,
                           measure,
                           study,
                           year,
                           arm,
                           control,
                           events,
                           n,
                           mean,
                           sd,
                           exposure,
                           design_effect,
                           call = rlang::caller_env()) {
  study_nm <- rlang::as_name(study)
  year_nm <- if (rlang::quo_is_null(year)) NULL else rlang::as_name(year)

  design_adjustment <- NULL
  if (!rlang::quo_is_null(design_effect)) {
    adjusted <- apply_arm_design_effect(data, study, arm, list(events = events, n = n, exposure = exposure), design_effect, call)
    data <- adjusted$data
    events <- adjusted$cols$events
    n <- adjusted$cols$n
    exposure <- adjusted$cols$exposure
    design_adjustment <- adjusted$adjustment
  }

  arms <- multi_arm_data(
    data, measure,
    study = study, arm = arm, control = control,
    outcome = rlang::quo(NULL), time = rlang::quo(NULL),
    events = events, n = n, mean = mean, sd = sd, exposure = exposure) |>
    dplyr::arrange(study_id, !is_control, arm_id)

  control_arms <- dplyr::summarise(arms, n_control = sum(is_control), .by = study_id)
  if (any(control_arms$n_control != 1)) {
    cli::cli_abort("Each study needs one control arm.", call = call)
  }

  contrasts <- multiarm_contrasts(arms, data, study, year, year_nm, call)
  within_study <- multi_contrasts(arms, matrix(1, 1, 1), measure)

  list(
    arms = arms,
    contrasts = contrasts,
    es = tibble::tibble(
      study_label = contrasts$study_label,
      yi = within_study$y,
      sei = sqrt(diag(attr(within_study, "V")))),
    V = attr(within_study, "V"),
    study_var = study_nm,
    year_var = year_nm,
    design_adjustment = design_adjustment)
}

apply_arm_design_effect <- function(data, study, arm, count_cols, design_effect, call) {
  labels <- as.character(rlang::eval_tidy(study, data))
  deff <- validate_design_effect(rlang::eval_tidy(design_effect, data), labels, call)

  by_study <- dplyr::distinct(tibble::tibble(study = labels, deff = deff))
  if (anyDuplicated(by_study$study)) {
    cli::cli_abort("{.arg design_effect} must have one value per study.", call = call)
  }

  given <- purrr::discard(count_cols, rlang::quo_is_null)
  observed <- purrr::map(given, \(q) rlang::eval_tidy(q, data))
  effective <- purrr::map(observed, \(x) x / deff)

  eff_names <- paste0(".eff_", names(given))
  data[eff_names] <- effective
  count_cols[names(given)] <- purrr::map(eff_names, \(nm) rlang::new_quosure(rlang::sym(nm)))

  if ("n" %in% names(effective) && any(effective$n <= 1)) {
    too_small <- unique(labels[effective$n <= 1])
    cli::cli_abort(c(
      "The effective sample size is 1 or less in an arm of {length(too_small)} stud{?y/ies}: {.val {too_small}}.",
      "i" = "Check {.arg design_effect} and the arm sizes."), call = call)
  }

  list(
    data = data,
    cols = count_cols,
    adjustment = tibble::tibble(
      study = labels,
      arm = as.character(rlang::eval_tidy(arm, data)),
      design_effect = deff,
      !!!observed,
      !!!rlang::set_names(effective, paste0(names(given), "_eff"))))
}

multiarm_contrasts <- function(arms, data, study, year, year_nm, call) {
  arm_columns <- intersect(c("events", "n", "mean", "sd", "exposure"), names(arms))
  wide_names <- c(events = "event", n = "n", mean = "mean", sd = "sd", exposure = "time")

  select_arm <- \(rows, suffix) {
    rows |>
      dplyr::select(study, arm, study_id, arm_id, .input_row, dplyr::all_of(arm_columns)) |>
      dplyr::rename_with(\(x) paste0(wide_names[x], "_", suffix), dplyr::all_of(arm_columns))
  }

  ctrl <- arms |>
    dplyr::filter(is_control) |>
    select_arm("ctrl") |>
    dplyr::select(-arm, -study, -arm_id, -.input_row)

  contrasts <- arms |>
    dplyr::filter(!is_control) |>
    select_arm("int") |>
    dplyr::inner_join(ctrl, by = dplyr::join_by(study_id), relationship = "many-to-one") |>
    dplyr::arrange(study_id, arm_id) |>
    dplyr::mutate(several_arms = dplyr::n() > 1, .by = study_id)

  arm_suffix <- dplyr::if_else(contrasts$several_arms, paste0(": ", contrasts$arm), "")

  if (!is.null(year_nm)) {
    years <- dplyr::distinct(tibble::tibble(
      study = as.character(rlang::eval_tidy(study, data)),
      !!year_nm := rlang::eval_tidy(year, data)))
    if (anyDuplicated(years$study)) {
      cli::cli_abort("Each study in {.arg study_var} needs one value of {.arg year_var}.", call = call)
    }
    contrasts <- dplyr::left_join(contrasts, years, by = dplyr::join_by(study))
  }

  year_text <- if (!is.null(year_nm)) paste0(" (", contrasts[[year_nm]], ")") else ""

  contrasts |>
    dplyr::mutate(
      Author_original = paste0(study, arm_suffix),
      study_label = paste0(study, year_text, arm_suffix)) |>
    dplyr::select(-several_arms)
}

multiarm_stan_data <- function(arms, contrasts, es, V, stage, likelihood) {
  by_contrast <- contrasts |>
    dplyr::mutate(row = dplyr::row_number()) |>
    dplyr::summarise(start = min(row), len = dplyr::n(), .by = study_id)

  common <- list(
    S = nrow(by_contrast),
    C = nrow(contrasts),
    contrast_study = as.array(contrasts$study_id),
    start = as.array(by_contrast$start),
    len = as.array(by_contrast$len))

  if (stage == "two_stage") {
    return(c(common, list(y = as.array(es$yi), se = as.array(es$sei), V = V)))
  }

  contrast_index <- contrasts |>
    dplyr::mutate(cidx = dplyr::row_number()) |>
    dplyr::select(study_id, arm_id, cidx)

  rows <- arms |>
    dplyr::left_join(contrast_index, by = dplyr::join_by(study_id, arm_id)) |>
    dplyr::mutate(row = dplyr::row_number())

  by_arm <- dplyr::summarise(rows, arm_start = min(row), arm_len = dplyr::n(), .by = study_id)

  c(
    common,
    list(
      N = nrow(rows),
      study = rows$study_id,
      treat = as.integer(!rows$is_control),
      cidx = dplyr::coalesce(rows$cidx, 0L),
      arm_start = as.array(by_arm$arm_start),
      arm_len = as.array(by_arm$arm_len)),
    multiarm_outcome(likelihood, rows),
    baseline_scaling(likelihood, multiarm_outcome(likelihood, dplyr::filter(rows, is_control))))
}

multiarm_outcome <- function(likelihood, rows) {
  col <- \(nm) if (nm %in% names(rows)) rows[[nm]]
  arm_outcome(likelihood, events = col("events"), n = col("n"), mean = col("mean"), sd = col("sd"), exposure = col("exposure"))
}

multiarm_stan_code <- function(spec) {
  p <- spec$priors
  re <- has_re(spec$model_type)
  one_stage <- spec$stage == "one_stage"
  hksj <- spec$small_sample == "hksj"
  likelihood <- spec$likelihood

  outcome_data <- if (one_stage) {
    arm_data_lines(likelihood)
  } else {
    c("vector[C] y;", "vector<lower=0>[C] se;", "matrix[C, C] V;")
  }

  transformed_data <- if (one_stage) {
    if (likelihood == "poisson") "vector[N] log_exposure = log(exposure);"
  } else {
    c("matrix[C, C] L_V = rep_matrix(0, C, C);",
      "for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      "  L_V[a:b, a:b] = cholesky_decompose(V[a:b, a:b]);",
      "}")
  }

  fixed_part <- if (spec$has_mods) "mu + X * beta" else "rep_vector(mu, C)"
  theta <- if (re) {
    paste0(fixed_part, " + tau * sqrt(0.5) * (z_study[contrast_study] + z_contrast)")
  } else {
    fixed_part
  }

  two_stage_density <- \(fn, ending) {
    if (hksj) {
      glue::glue("multi_student_t_cholesky{fn}(S - 1, theta[a:b], phi * L_V[a:b, a:b]){ending}")
    } else {
      glue::glue("multi_normal_cholesky{fn}(theta[a:b], L_V[a:b, a:b]){ending}")
    }
  }

  likelihood_lines <- if (one_stage) {
    one_stage_likelihood(likelihood)
  } else {
    c("for (s in 1:S) {",
      "  int a = start[s];",
      "  int b = start[s] + len[s] - 1;",
      paste0("  y[a:b] ~ ", two_stage_density("", ";")),
      "}")
  }

  y_rep <- if (one_stage) one_stage_yrep(likelihood) else "vector[C] y_rep;"

  log_lik_lines <- if (one_stage) {
    density <- switch(likelihood,
      gaussian = "normal_lpdf(y[a:b] | eta[a:b], se[a:b])",
      binomial = "binomial_logit_lpmf(events[a:b] | n[a:b], eta[a:b])",
      poisson = "poisson_log_lpmf(events[a:b] | log_exposure[a:b] + eta[a:b])")
    c("int a = arm_start[s];",
      "int b = arm_start[s] + arm_len[s] - 1;",
      glue::glue("log_lik[s] = {density};"))
  } else {
    density <- if (hksj) {
      "multi_student_t_cholesky_lpdf(y[a:b] | S - 1, theta[a:b], phi * L_V[a:b, a:b])"
    } else {
      "multi_normal_cholesky_lpdf(y[a:b] | theta[a:b], L_V[a:b, a:b])"
    }
    c("int a = start[s];",
      "int b = start[s] + len[s] - 1;",
      glue::glue("log_lik[s] = {density};"),
      paste0("y_rep[a:b] = ", two_stage_density("_rng", ";")))
  }

  assemble_stan(list(
    data = c(
      "int<lower=1> S;",
      "int<lower=1> C;",
      "array[C] int<lower=1, upper=S> contrast_study;",
      "array[S] int<lower=1> start;",
      "array[S] int<lower=1> len;",
      if (spec$has_mods) c("int<lower=1> K;", "matrix[C, K] X;"),
      if (one_stage) c(
        "int<lower=1> N;",
        "array[N] int<lower=1, upper=S> study;",
        "array[N] int<lower=0, upper=1> treat;",
        "array[N] int<lower=0, upper=C> cidx;",
        "array[S] int<lower=1> arm_start;",
        "array[S] int<lower=1> arm_len;",
        "vector[S] gamma_offset;",
        "vector<lower=0>[S] gamma_multiplier;"),
      outcome_data),
    `transformed data` = transformed_data,
    parameters = c(
      "real mu;",
      if (spec$has_mods) "vector[K] beta;",
      if (re) c("real<lower=0> tau;", "vector[S] z_study;", "vector[C] z_contrast;"),
      if (hksj) "real<lower=0> phi;",
      if (one_stage) "vector<offset=gamma_offset, multiplier=gamma_multiplier>[S] gamma;"),
    `transformed parameters` = c(
      glue::glue("vector[C] theta = {theta};"),
      if (one_stage) c(
        "vector[N] eta = gamma[study];",
        "for (r in 1:N) {",
        "  if (cidx[r] > 0) eta[r] += theta[cidx[r]];",
        "}")),
    model = c(
      glue::glue("mu ~ {p$mu};"),
      if (spec$has_mods) glue::glue("beta ~ {p$beta};"),
      if (re) c(
        glue::glue("tau ~ {p$tau};"),
        "z_study ~ std_normal();",
        "z_contrast ~ std_normal();"),
      if (hksj) glue::glue("phi ~ {p$phi};"),
      if (one_stage) glue::glue("gamma ~ {p$gamma};"),
      likelihood_lines),
    `generated quantities` = c(
      if (re) "real theta_new = mu + tau * normal_rng(0, 1);",
      y_rep,
      "vector[S] log_lik;",
      "for (s in 1:S) {",
      paste0("  ", log_lik_lines),
      "}")))
}
