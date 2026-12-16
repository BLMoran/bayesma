#' Model specification
#'
#' Collects every modelling choice in one object. Fits from [bayesma()] are
#' classed `mod_<family>`, `mod_<layout>`, `mod_spec`, so each pipeline step
#' dispatches on the model family (`standard`, `pet_peese`, `bc`, `selmix`) and
#' the data layout (`two_stage`, `one_stage`, `multiarm`). Fits from
#' [bayesma_mv()] and [bayesma_long()] are classed `mod_multi`, `mod_spec`.
#'
#' @noRd
mod_spec <- function(measure,
                     model_type = "random_effect",
                     stage = "two_stage",
                     likelihood = NULL,
                     re_dist = "normal",
                     small_sample = "none",
                     priors = list(),
                     mods = NULL,
                     scale_mods = TRUE,
                     benefit = "lower",
                     prob_delta = NULL,
                     rope_level = NULL,
                     bias_control = list(),
                     multiarm = FALSE,
                     control = NULL,
                     multi = NULL,
                     backend = "cmdstanr",
                     engine = "nuts") {
  props <- get_measure_properties(measure)

  if (!has_z(model_type) && re_dist != "normal") {
    if (model_type != "common_effect") {
      cli::cli_warn("{.arg re_dist} is not used by {.val {model_type}}; using {.val normal}.")
    }
    re_dist <- "normal"
  }

  layout <- if (multiarm) "multiarm" else stage
  class <- if (!is.null(multi)) {
    c("mod_multi", "mod_spec")
  } else {
    c(paste0("mod_", model_family(model_type)), paste0("mod_", layout), "mod_spec")
  }

  structure(
    list(
      measure = measure,
      props = props,
      model_type = model_type,
      stage = stage,
      likelihood = if (stage == "one_stage") likelihood %||% props$likelihood,
      re_dist = re_dist,
      small_sample = small_sample,
      priors = utils::modifyList(default_priors(), priors, keep.null = TRUE),
      mods = mods,
      has_mods = !is.null(mods),
      scale_mods = scale_mods,
      benefit = benefit,
      prob_delta = prob_delta,
      rope_level = rope_level,
      bias_control = bias_control,
      bias = NULL,
      multiarm = multiarm,
      control = control,
      multi = multi,
      backend = backend,
      engine = engine),
    class = class)
}

default_priors <- function() {
  list(
    mu = "normal(0, 1)",
    tau = "normal(0, 0.5)",
    gamma = NULL,
    nu = "gamma(2, 0.1)",
    alpha = "normal(0, 2)",
    w = "beta(2, 2)",
    lambda = "beta(1, 2)",
    phi = "student_t(3, 0, 1)",
    beta = "normal(0, 1)",
    omega = "lkj_corr_cholesky(2)",
    ar = "beta(2, 2)")
}

#' @export
print.mod_spec <- function(x, ...) {
  cli::cli_text("{.cls mod_spec}: {x$model_type} | {x$stage} | {x$measure} | {x$backend} ({x$engine})")
  invisible(x)
}

bias_model_types <- c("pet_peese", "bc_verde", "bc_jung", "copas", "selection", "mixture", "outlier")

is_bias_model <- function(model_type) model_type %in% bias_model_types

is_selmix <- function(model_type) model_type %in% c("selection", "mixture", "outlier")

is_bc <- function(model_type) model_type %in% c("bc_verde", "bc_jung")

has_re <- function(model_type) model_type != "common_effect"

has_z <- function(model_type) model_type %in% c("random_effect", "pet_peese", "copas")

model_family <- function(model_type) {
  if (model_type == "pet_peese") return("pet_peese")
  if (is_bc(model_type)) return("bc")
  if (is_selmix(model_type)) return("selmix")
  "standard"
}
