fit_model <- function(spec, stan_code, stan_data, ...) UseMethod("fit_model")

#' @export
fit_model.mod_spec <- function(spec, stan_code, stan_data, ...) {
  new_mod_fit(fit_stan(stan_code, stan_data, ..., backend = spec$backend, engine = spec$engine), stan_code, stan_data)
}

#' @export
fit_model.mod_selmix <- function(spec, stan_code, stan_data, ...) {
  dots <- rlang::list2(...)
  dots$init <- dots$init %||% selmix_inits(stan_data, spec$bias)
  new_mod_fit(rlang::exec(fit_stan, stan_code, stan_data, !!!dots, backend = spec$backend, engine = spec$engine), stan_code, stan_data)
}

#' @export
fit_model.mod_pet_peese <- function(spec, stan_code, stan_data, ...) {
  ctrl <- spec$bias
  run <- \(type) new_mod_fit(fit_stan(stan_code[[type]], stan_data[[type]], ..., backend = spec$backend, engine = spec$engine), stan_code[[type]], stan_data[[type]])

  pet <- if (ctrl$method != "peese") run("PET")

  p_pet <- if (!is.null(pet)) {
    mu <- as.vector(posterior::extract_variable(pet$fit$draws("mu"), "mu"))
    max(mean(mu > 0), mean(mu < 0))
  } else {
    NA_real_
  }

  selected <- switch(ctrl$method,
    pet = "PET",
    peese = "PEESE",
    conditional = if (p_pet > ctrl$threshold) "PEESE" else "PET")

  peese <- if (selected == "PEESE") run("PEESE")

  intercepts <- list(PET = pet, PEESE = peese) |>
    purrr::compact() |>
    purrr::map(\(m) {
      m$fit$summary(c("mu", "beta[1]"), "median", ~ posterior::quantile2(.x, c(0.025, 0.975))) |>
        tibble::as_tibble() |>
        dplyr::mutate(variable = dplyr::if_else(variable == "mu", "intercept", "slope"))
    }) |>
    purrr::list_rbind(names_to = "model")

  chosen <- if (selected == "PET") pet else peese
  chosen$pet_peese <- list(
    selected = selected,
    method = ctrl$method,
    p_pet = p_pet,
    threshold = ctrl$threshold,
    estimates = intercepts,
    fits = list(PET = pet$fit, PEESE = peese$fit))
  chosen
}

new_mod_fit <- function(fit, stan_code, stan_data, pet_peese = NULL) {
  structure(
    list(fit = fit, stan_code = stan_code, stan_data = stan_data, pet_peese = pet_peese),
    class = "mod_fit")
}

fit_stan <- function(stan_code, stan_data, ..., backend = "cmdstanr", engine = "nuts") {
  sample_stan(new_backend(backend, engine), stan_code, stan_data, rlang::list2(...))
}
