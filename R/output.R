assemble_output <- function(spec, data, fitted, results, settings) UseMethod("assemble_output")

#' @export
assemble_output.mod_spec <- function(spec, data, fitted, results, settings) {
  new_bayesma(spec, data, fitted, results, settings)
}

new_bayesma <- function(spec, data, fitted, results, settings) {
  structure(
    list(
      fit = fitted$fit,
      summary = results$summary,
      forest_df = results$forest_df,
      draws = results$draws,
      es = data$es,
      data = data$data,
      stan_data = fitted$stan_data,
      stan_code = fitted$stan_code,
      input_data = trim_input_data(data$input_data, settings),
      settings = settings,
      meta = results$meta),
    class = c(
      if (!is.null(data$mods_info)) "bayesma_mreg",
      if (is_bias_model(spec$model_type)) "bayesma_bias",
      "bayesma"))
}

#' Print the Stan code of a fitted model
#'
#' @param fit A fit from [bayesma()], [bayesma_mv()] or [bayesma_long()].
#'
#' @returns The Stan program as a single string, invisibly. Called for the side
#'   effect of printing it.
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
#' stan_code(fit)
#' }
#' @export
stan_code <- function(fit) {
  cat(fit$stan_code)
  invisible(fit$stan_code)
}
