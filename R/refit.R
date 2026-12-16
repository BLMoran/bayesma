column_args <- c(
  "data", "study_var", "year_var", "rob_var",
  "event_ctrl", "event_int", "mean_ctrl", "mean_int",
  "sd_ctrl", "sd_int", "n_ctrl", "n_int", "time_ctrl", "time_int",
  "median_ctrl", "median_int", "q1_ctrl", "q1_int", "q3_ctrl", "q3_int",
  "min_ctrl", "min_int", "max_ctrl", "max_int", "design_effect",
  "arm_var", "events", "n", "mean", "sd", "exposure", "outcome_var", "time_var")

capture_cols <- function(env) {
  setdiff(column_args, "data") |>
    rlang::set_names() |>
    purrr::map(\(arg) {
      if (!exists(arg, envir = env, inherits = FALSE)) return(rlang::quo(NULL))
      eval(rlang::call2(rlang::enquo, rlang::sym(arg)), env)
    })
}

capture_settings <- function(fn, env, cols, dots) {
  fmls <- setdiff(names(formals(fitting_fn(fn))), c(column_args, "..."))

  args <- fmls |>
    rlang::set_names() |>
    purrr::map(\(nm) tryCatch(get(nm, envir = env), error = \(e) rlang::zap())) |>
    purrr::discard(rlang::is_zap) |>
    strip_env()

  col_exprs <- cols |>
    purrr::discard(\(q) rlang::quo_is_null(q) || rlang::quo_is_missing(q)) |>
    purrr::map(rlang::quo_get_expr)

  list(fn = fn, args = args, cols = col_exprs, dots = strip_env(dots))
}

fitting_fn <- function(fn) get(fn, envir = rlang::fn_env(capture_settings))

strip_env <- function(x) {
  if (rlang::is_formula(x)) {
    environment(x) <- baseenv()
    return(x)
  }
  if (is.list(x) && !is.object(x)) return(purrr::modify(x, strip_env))
  x
}

trim_input_data <- function(data, settings) {
  used <- c(
    purrr::map(settings$cols, all.vars),
    list(all.vars(settings$args$mods), all.vars(settings$args$bias_control$mods))) |>
    unlist() |>
    unique()
  data[intersect(names(data), used)]
}

#' Refit a bayesma model with changed arguments
#'
#' Refits a [bayesma()], [bayesma_mv()] or [bayesma_long()] model from the
#' settings stored on the fit, optionally on new data or with some arguments
#' changed. Used internally for leave-one-study-out cross-validation,
#' sensitivity checks and reference models.
#'
#' @param x A `bayesma` or `bayesma_multi` object.
#' @param newdata Optional data frame to refit on. Defaults to the data stored
#'   on the fit (the columns the model used); must contain the same columns.
#' @param ... Arguments to change, e.g. `model_type = "common_effect"` or
#'   `tau_prior = "normal(0, 1)"`. Column arguments such as `rob_var` take bare
#'   column names, as in [bayesma()]; `NULL` removes one. Sampler arguments
#'   such as `seed` can also be changed.
#'
#' @returns A new fit of the same class.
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
#' }
#' @export
refit_bayesma <- function(x, newdata = NULL, ...) {
  stopifnot(inherits(x, c("bayesma", "bayesma_multi")))
  settings <- x$settings
  if (is.null(settings)) {
    cli::cli_abort("This fit has no stored settings, so it cannot be refitted. Fit it again with this version of {.pkg bayesma}.")
  }

  changes <- rlang::enquos(...)
  fn <- fitting_fn(settings$fn)
  is_col <- names(changes) %in% column_args
  is_arg <- !is_col & names(changes) %in% names(formals(fn))

  cols <- settings$cols
  cols[names(changes)[is_col]] <- purrr::map(changes[is_col], rlang::quo_get_expr)
  args <- settings$args
  args[names(changes)[is_arg]] <- purrr::map(changes[is_arg], rlang::eval_tidy)
  dots <- settings$dots
  dots[names(changes)[!is_col & !is_arg]] <- purrr::map(changes[!is_col & !is_arg], rlang::eval_tidy)

  call <- rlang::call2(
    fn,
    newdata %||% x$input_data,
    !!!args,
    !!!purrr::compact(cols),
    !!!purrr::compact(dots))
  eval(call, rlang::fn_env(refit_bayesma))
}
