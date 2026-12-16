stan_backends <- c("cmdstanr", "rstan", "stanli", "stanr")

backend_label <- function(backend) {
  c(cmdstanr = "CmdStanR", rstan = "RStan", stanli = "Stanli", stanr = "StanR")[[backend %||% "cmdstanr"]]
}

check_backend <- function(backend, call = rlang::caller_env()) {
  check_tbb_clash(backend, call)
  if (requireNamespace(backend, quietly = TRUE)) return(invisible(backend))

  err <- tryCatch(loadNamespace(backend), error = identity)
  if (inherits(err, "packageNotFoundError")) {
    rlang::check_installed(backend, reason = glue::glue("for `backend = \"{backend}\"`."), call = call)
    return(invisible(backend))
  }

  msg <- conditionMessage(err)
  others <- intersect(setdiff(stan_backends, backend), loadedNamespaces())
  cli::cli_abort(c(
    "{.pkg {backend}} is installed but could not be loaded.",
    "x" = msg,
    "i" = if (grepl("tbb", msg, ignore.case = TRUE) && length(others) > 0) {
      "{.pkg {others}} already loaded a different TBB library in this session. Restart R and use {.code backend = \"{backend}\"} before loading {.pkg {others}}."
    }), call = call)
}

check_tbb_clash <- function(backend, call) {
  if (backend != "rstan" || !"stanr" %in% loadedNamespaces() || "rstan" %in% loadedNamespaces()) return(invisible())
  cli::cli_abort(c(
    "{.pkg stanr} is already loaded, and its TBB library stops {.pkg rstan} from loading.",
    "i" = "Use {.code backend = \"cmdstanr\"} or {.code backend = \"stanli\"} in this session, or restart R and use {.pkg rstan} before {.pkg stanr}."), call = call)
}

engine_backends <- list(nuts = stan_backends, walnuts = c("stanli", "stanr"))

check_engine <- function(engine, backend, call = rlang::caller_env()) {
  ok <- engine_backends[[engine]]
  if (!backend %in% ok) {
    cli::cli_abort(c(
      "{.code engine = \"{engine}\"} is not available with {.code backend = \"{backend}\"}.",
      "i" = "It is available with {.val {ok}}."), call = call)
  }
  if (engine == "walnuts" && backend == "stanli" && !exists("sample_walnuts", envir = asNamespace("stanli"))) {
    cli::cli_abort("{.code engine = \"walnuts\"} needs {.pkg stanli} 0.30.0 or later.", call = call)
  }
  invisible(engine)
}

engine_label <- function(engine) c(nuts = "NUTS", walnuts = "WALNUTS")[[engine %||% "nuts"]]

new_backend <- function(name, engine = "nuts") {
  structure(list(name = name, engine = engine), class = c(paste0("backend_", name), "stan_backend"))
}

sample_stan <- function(backend, stan_code, stan_data, args) UseMethod("sample_stan")

#' @export
sample_stan.stan_backend <- function(backend, stan_code, stan_data, args) {
  cli::cli_abort("{.code backend = \"{backend$name}\"} is not implemented yet.")
}

#' @export
sample_stan.backend_cmdstanr <- function(backend, stan_code, stan_data, args) {
  mod <- cmdstanr::cmdstan_model(cmdstanr::write_stan_file(stan_code), quiet = TRUE)

  # unique basename: cmdstanr names CSVs with R's RNG, so seeded fits can collide
  args <- utils::modifyList(
    list(
      refresh = 0,
      show_messages = FALSE,
      show_exceptions = FALSE,
      output_basename = basename(tempfile("bayesma-"))),
    args,
    keep.null = TRUE)

  fit <- rlang::exec(mod$sample, data = stan_data, !!!args)
  md <- fit$metadata()

  new_mod_draws(
    draws = fit$draws(format = "draws_array"),
    sampler = fit$sampler_diagnostics(format = "draws_array"),
    metadata = list(
      iter_sampling = md$iter_sampling,
      iter_warmup = md$iter_warmup,
      thin = md$thin,
      max_treedepth = md$max_treedepth),
    backend = "cmdstanr",
    engine = backend$engine,
    raw = fit)
}

#' @export
sample_stan.backend_stanr <- function(backend, stan_code, stan_data, args) {
  mod <- stanr::stan_model(code = stan_code)
  args <- utils::modifyList(
    list(refresh = 0, show_messages = FALSE, show_exceptions = FALSE),
    args,
    keep.null = TRUE)
  args$engine <- backend$engine
  args <- stanr_args(args, mod$sample)
  run <- \(a) rlang::exec(mod$sample, data = stan_data, !!!a)

  if (!is.function(args$init)) return(stanr_draws(list(run(args)), args))

  fits <- purrr::map(seq_len(args$chains %||% 4), \(id) {
    a <- args
    a$chains <- 1
    a$chain_ids <- id
    a$init <- call_init(args$init, id)
    run(a)
  })
  stanr_draws(fits, args)
}

stanr_args <- function(args, sample_fn) {
  if (!is.null(args$parallel_chains)) args$num_threads <- args$num_threads %||% args$parallel_chains
  args$parallel_chains <- NULL

  keep_known_args(args, names(formals(sample_fn)), "stanr")
}

stanr_draws <- function(fits, args) {
  bind <- \(get) {
    parts <- purrr::map(fits, \(fit) posterior::as_draws_array(get(fit)))
    if (length(parts) == 1) parts[[1]] else rlang::exec(posterior::bind_draws, !!!parts, along = "chain")
  }

  engine <- args$engine %||% "nuts"

  new_mod_draws(
    draws = bind(\(fit) fit$draws()),
    sampler = if (engine != "walnuts") bind(\(fit) fit$sampler_diagnostics()),
    metadata = sampler_metadata(args),
    backend = "stanr",
    engine = engine,
    raw = if (length(fits) == 1) fits[[1]] else fits)
}

call_init <- function(init, id) {
  if ("chain_id" %in% names(formals(init))) init(chain_id = id) else init()
}

nuts_vars <- c("accept_stat__", "stepsize__", "treedepth__", "n_leapfrog__", "divergent__", "energy__")

#' @export
sample_stan.backend_stanli <- function(backend, stan_code, stan_data, args) {
  mod <- stanli::stanli_model(code = stan_code, data = stan_data)
  sampler_fn <- if (backend$engine == "walnuts") stanli::sample_walnuts else stanli::sample_model
  fit <- rlang::exec(sampler_fn, mod, !!!stanli_args(args, mod, sampler_fn))

  all <- tryCatch(
    stanli::as_draws_array(fit, include_sampler = TRUE),
    error = \(e) stanli::as_draws_array(fit))
  vars <- posterior::variables(all)
  sampler_vars <- intersect(nuts_vars, vars)

  new_mod_draws(
    draws = posterior::subset_draws(all, variable = setdiff(vars, sampler_vars)),
    sampler = if (length(sampler_vars) > 0) posterior::subset_draws(all, variable = sampler_vars),
    metadata = sampler_metadata(args),
    backend = "stanli",
    engine = backend$engine,
    raw = fit)
}

stanli_args <- function(args, mod, sampler_fn) {
  renames <- c(iter_warmup = "warmup", iter_sampling = "samples", adapt_delta = "delta", max_treedepth = "max_depth")
  known <- names(formals(sampler_fn))[-1]

  if ("refresh" %in% known) args$refresh <- args$refresh %||% 0
  args$seed <- args$seed %||% sample.int(.Machine$integer.max, 1)
  chains <- args$chains %||% 4
  init <- args$init
  args$init <- NULL

  args <- keep_known_args(args, c(known, names(renames)[renames %in% known]), "stanli")
  hit <- names(args) %in% names(renames)
  names(args)[hit] <- renames[names(args)[hit]]

  if (is.numeric(init) && length(init) == 1) {
    args$init_radius <- init
  } else if (is.function(init)) {
    args$init <- do.call(rbind, purrr::map(seq_len(chains), \(id) stanli::unconstrain(mod, call_init(init, id))))
  } else if (is.list(init) && is.null(names(init))) {
    args$init <- do.call(rbind, purrr::map(init, \(i) stanli::unconstrain(mod, i)))
  } else if (is.list(init)) {
    args$init <- stanli::unconstrain(mod, init)
  }

  args
}

rstan_cache <- new.env(parent = emptyenv())

#' @export
sample_stan.backend_rstan <- function(backend, stan_code, stan_data, args) {
  key <- rlang::hash(stan_code)
  mod <- rstan_cache[[key]] %||% rstan_compile(stan_code)
  rstan_cache[[key]] <- mod

  fit <- rlang::exec(rstan::sampling, mod, data = stan_data, !!!rstan_args(args))

  draws <- rstan::extract(fit, permuted = FALSE, inc_warmup = FALSE)
  dimnames(draws)[1:2] <- list(NULL, NULL)
  sampler <- rstan::get_sampler_params(fit, inc_warmup = FALSE) |>
    simplify2array() |>
    aperm(c(1, 3, 2))

  new_mod_draws(
    draws = draws,
    sampler = sampler,
    metadata = sampler_metadata(args),
    backend = "rstan",
    engine = backend$engine,
    raw = fit)
}

rstan_compile <- function(stan_code) {
  tryCatch(
    rstan::stan_model(model_code = stan_code),
    error = \(e) {
      msg <- conditionMessage(e)
      cli::cli_abort(c(
        "{.pkg rstan} compiled the model but could not load it.",
        "x" = msg,
        "i" = if (grepl("tbb", msg, ignore.case = TRUE)) {
          "The TBB library loaded in this session does not match the one {.pkg rstan} and {.pkg StanHeaders} were built against. Check that {.pkg stanr} is not loaded, then reinstall {.pkg RcppParallel}, {.pkg StanHeaders} and {.pkg rstan}."
        }), parent = e, call = NULL)
    })
}

rstan_args <- function(args) {
  warmup <- args$iter_warmup %||% 1000
  control <- purrr::compact(list(
    adapt_delta = args$adapt_delta,
    max_treedepth = args$max_treedepth,
    metric = args$metric,
    stepsize = args$step_size,
    adapt_engaged = args$adapt_engaged))

  out <- purrr::compact(list(
    chains = args$chains,
    iter = warmup + (args$iter_sampling %||% 1000),
    warmup = warmup,
    thin = args$thin,
    seed = args$seed,
    refresh = args$refresh %||% 0,
    cores = args$parallel_chains,
    save_warmup = args$save_warmup,
    show_messages = args$show_messages %||% FALSE,
    control = if (length(control) > 0) control))

  init <- args$init
  if (is.numeric(init) && length(init) == 1) {
    out$init <- if (init == 0) "0" else "random"
    if (init != 0) out$init_r <- init
  } else if (!is.null(init)) {
    out$init <- init
  }

  translated <- c(
    "chains", "iter_warmup", "iter_sampling", "thin", "seed", "refresh", "parallel_chains", "save_warmup",
    "show_messages", "adapt_delta", "max_treedepth", "metric", "step_size", "adapt_engaged", "init")
  dropped <- setdiff(names(args), translated)
  if (length(dropped) > 0) cli::cli_warn("Ignoring sampler argument{?s} not used by {.pkg rstan}: {.arg {dropped}}.")
  out
}

keep_known_args <- function(args, known, pkg) {
  dropped <- setdiff(names(args), known)
  if (length(dropped) > 0) {
    cli::cli_warn("Ignoring sampler argument{?s} not used by {.pkg {pkg}}: {.arg {dropped}}.")
  }
  args[intersect(names(args), known)]
}

sampler_metadata <- function(args) {
  list(
    iter_sampling = args$iter_sampling %||% 1000,
    iter_warmup = args$iter_warmup %||% 1000,
    thin = args$thin %||% 1,
    max_treedepth = args$max_treedepth %||% 10)
}

new_mod_draws <- function(draws, sampler = NULL, metadata = list(), backend, engine = "nuts", raw = NULL, diagnostics = NULL) {
  draws <- posterior::as_draws_array(draws)
  sampler <- if (!is.null(sampler)) posterior::as_draws_array(sampler)
  metadata <- c(metadata, list(backend = backend, engine = engine, chains = posterior::nchains(draws)))
  diagnostics <- diagnostics %||% sampler_summary(sampler, metadata$max_treedepth)

  structure(
    list(
      backend = backend,
      raw = raw,
      draws = \(variables = NULL, format = "draws_array") format_draws(subset_vars(draws, variables), format),
      summary = \(variables = NULL, ...) posterior::summarise_draws(subset_vars(draws, variables), ...),
      metadata = \() metadata,
      num_chains = \() metadata$chains,
      diagnostic_summary = \(...) diagnostics,
      sampler_diagnostics = \(format = "draws_array") format_draws(sampler, format),
      loo = \(variables = "log_lik", moment_match = FALSE, ...) draws_loo(draws, variables, moment_match, raw, backend, ...)),
    class = "mod_draws")
}

#' @export
print.mod_draws <- function(x, ...) {
  md <- x$metadata()
  cli::cli_text(
    "{.cls mod_draws}: {backend_label(x$backend)} ({engine_label(md$engine)}), {md$chains} chain{?s} x {md$iter_sampling %/% md$thin} draws, ",
    "{posterior::nvariables(x$draws())} variables")
  invisible(x)
}

subset_vars <- function(draws, variables) {
  if (is.null(variables)) return(draws)
  posterior::subset_draws(draws, variable = variables)
}

format_draws <- function(x, format) {
  if (is.null(x)) return(NULL)
  switch(sub("^draws_", "", format),
    array = posterior::as_draws_array(x),
    df = posterior::as_draws_df(x),
    matrix = posterior::as_draws_matrix(x),
    list = posterior::as_draws_list(x),
    rvars = posterior::as_draws_rvars(x),
    cli::cli_abort("Unknown draws format {.val {format}}."))
}

sampler_summary <- function(sampler, max_treedepth = 10) {
  needed <- c("divergent__", "treedepth__", "energy__")
  if (is.null(sampler) || !all(needed %in% posterior::variables(sampler))) {
    return(list(num_divergent = NA_integer_, num_max_treedepth = NA_integer_, ebfmi = NA_real_))
  }
  by_chain <- \(v) posterior::extract_variable_matrix(sampler, v)

  list(
    num_divergent = as.integer(colSums(by_chain("divergent__"))),
    num_max_treedepth = as.integer(colSums(by_chain("treedepth__") >= max_treedepth)),
    ebfmi = apply(by_chain("energy__"), 2, \(e) sum(diff(e)^2) / length(e) / stats::var(e)))
}

draws_loo <- function(draws, variables, moment_match, raw, backend, ...) {
  if (isTRUE(moment_match)) {
    if (backend == "cmdstanr") return(raw$loo(variables = variables, moment_match = TRUE, ...))
    cli::cli_warn("Moment matching needs {.code backend = \"cmdstanr\"}; using standard PSIS-LOO.")
  }
  ll <- unclass(posterior::subset_draws(draws, variable = variables))
  loo::loo(ll, r_eff = loo::relative_eff(exp(ll)), ...)
}
