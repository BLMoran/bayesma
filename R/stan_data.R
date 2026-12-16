build_stan_data <- function(spec, data) UseMethod("build_stan_data")

#' @export
build_stan_data.mod_spec <- function(spec, data) {
  c(stan_data_layout(spec, data), mods_stan_data(data$mods_info))
}

#' @export
build_stan_data.mod_standard <- function(spec, data) {
  stan_data <- NextMethod()
  if (spec$model_type != "copas") return(stan_data)
  c(stan_data, list(
    gamma0_lo = spec$bias$gamma0_range[1],
    gamma0_hi = spec$bias$gamma0_range[2],
    gamma1_hi = spec$bias$gamma1_max))
}

#' @export
build_stan_data.mod_pet_peese <- function(spec, data) {
  stan_data <- NextMethod()
  list(
    PET = c(stan_data, list(K = 1L, X = matrix(stan_data$se, ncol = 1))),
    PEESE = c(stan_data, list(K = 1L, X = matrix(stan_data$se^2, ncol = 1))))
}

#' @export
build_stan_data.mod_bc <- function(spec, data) {
  stan_data <- NextMethod()
  c(stan_data, bc_stan_data(spec$model_type, spec$bias, data$rob, stan_data$S, data$bias_mods_info))
}

#' @export
build_stan_data.mod_selmix <- function(spec, data) {
  stan_data <- NextMethod()
  c(stan_data, selmix_stan_data(spec$bias, stan_data$y, stan_data$se))
}

mods_stan_data <- function(mods_info) {
  if (is.null(mods_info)) return(list())
  list(K = ncol(mods_info$X), X = mods_info$X)
}

stan_data_layout <- function(spec, data) UseMethod("stan_data_layout")

#' @export
stan_data_layout.mod_two_stage <- function(spec, data) {
  list(S = nrow(data$es), y = data$es$yi, se = data$es$sei)
}

#' @export
stan_data_layout.mod_one_stage <- function(spec, data) {
  value <- \(col) rlang::eval_tidy(data$cols[[col]], data$data)
  side <- \(s) {
    arm_outcome(
      spec$likelihood,
      events = value(paste0("event_", s)),
      n = value(paste0("n_", s)),
      mean = value(paste0("mean_", s)),
      sd = value(paste0("sd_", s)),
      exposure = value(paste0("time_", s)))
  }

  S <- nrow(data$data)
  ctrl <- side("ctrl")
  arms <- dplyr::bind_rows(
    tibble::tibble(study = seq_len(S), treat = 0L, !!!ctrl),
    tibble::tibble(study = seq_len(S), treat = 1L, !!!side("int")))

  c(list(N = nrow(arms), S = S), as.list(arms), baseline_scaling(spec$likelihood, ctrl))
}

#' @export
stan_data_layout.mod_multiarm <- function(spec, data) {
  multiarm_stan_data(data$arms, data$data, data$es, data$V, spec$stage, spec$likelihood)
}

arm_outcome <- function(likelihood, events = NULL, n = NULL, mean = NULL, sd = NULL, exposure = NULL) {
  switch(likelihood,
    gaussian = list(y = mean, se = sd / sqrt(n)),
    binomial = list(events = as.integer(events), n = as.integer(n)),
    poisson = list(events = as.integer(events), exposure = as.numeric(exposure)))
}

baseline_scaling <- function(likelihood, ctrl) {
  scaling <- switch(likelihood,
    gaussian = list(
      gamma_offset = ctrl$y,
      gamma_multiplier = ctrl$se),
    binomial = list(
      gamma_offset = stats::qlogis((ctrl$events + 0.5) / (ctrl$n + 1)),
      gamma_multiplier = sqrt(1 / (ctrl$events + 0.5) + 1 / (ctrl$n - ctrl$events + 0.5))),
    poisson = list(
      gamma_offset = log((ctrl$events + 0.5) / ctrl$exposure),
      gamma_multiplier = 1 / sqrt(ctrl$events + 0.5)))
  purrr::map(scaling, as.array)
}
