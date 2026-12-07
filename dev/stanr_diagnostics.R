# Run from a fresh R session. Each test runs in its own R process via callr.

code <- "
data {
  int<lower=1> N;
  int<lower=1> K;
  matrix[N, K] X;
  vector[N] y;
}
parameters {
  real alpha;
  vector[K] beta;
  real<lower=0> sigma;
}
model {
  alpha ~ normal(20, 10);
  beta ~ normal(0, 5);
  sigma ~ exponential(0.2);
  y ~ normal(alpha + X * beta, sigma);
}
"

cars <- list(
  N = nrow(mtcars),
  K = 2L,
  X = unname(as.matrix(scale(mtcars[, c("wt", "hp")]))),
  y = mtcars$mpg)

fit_stanr <- function(code, data) {
  mod <- stanr::stan_model(code = code)
  mod$sample(data = data, chains = 2, iter_warmup = 500, iter_sampling = 500, seed = 1, refresh = 0, show_messages = FALSE)
}

fit_rstan <- function(code, data) {
  mod <- rstan::stan_model(model_code = code)
  rstan::sampling(mod, data = data, chains = 2, iter = 1000, seed = 1, refresh = 0)
}

fit_brms <- function(code, data) {
  brms::brm(mpg ~ wt + hp, data = mtcars, backend = "cmdstanr", chains = 2, iter = 1000, seed = 1, refresh = 0, silent = 2)
}

load_rstan <- function(code, data) loadNamespace("rstan")

stanr_in_child <- function(code, data) {
  callr::r(
    \(code, data) {
      mod <- stanr::stan_model(code = code)
      mod$sample(data = data, chains = 2, iter_warmup = 500, iter_sampling = 500, seed = 1, refresh = 0, show_messages = FALSE)
      TRUE
    },
    args = list(code, data))
}

run_steps <- function(steps, code, data) {
  current <- NA_character_
  tryCatch(
    {
      purrr::iwalk(steps, \(step, name) {
        current <<- name
        step(code, data)
      })
      list(ok = TRUE, step = NA_character_, message = NA_character_)
    },
    error = \(e) list(ok = FALSE, step = current, message = conditionMessage(e)))
}

tests <- list(
  `1. stanr alone` = list(`stanr fit` = fit_stanr),
  `2. rstan alone` = list(`rstan fit` = fit_rstan),
  `3. stanr, then rstan` = list(`stanr fit` = fit_stanr, `load rstan` = load_rstan),
  `4. rstan, then stanr` = list(`rstan fit` = fit_rstan, `stanr fit` = fit_stanr),
  `5. stanr, then brms` = list(`stanr fit` = fit_stanr, `brms fit` = fit_brms),
  `6. stanr in a callr child, clean parent` = list(`stanr fit in child` = stanr_in_child),
  `7. stanr in a callr child, parent has rstan loaded` = list(`load rstan` = load_rstan, `stanr fit in child` = stanr_in_child))

versions <- c("stanr", "rstan", "StanHeaders", "RcppParallel", "brms", "cmdstanr", "callr") |>
  rlang::set_names() |>
  purrr::map_chr(\(pkg) tryCatch(as.character(utils::packageVersion(pkg)), error = \(e) "not installed"))

results <- purrr::imap(tests, \(steps, test) {
  cli::cli_inform("Running {test}")
  res <- tryCatch(
    callr::r(run_steps, args = list(steps, code, cars)),
    error = \(e) list(ok = FALSE, step = "process", message = conditionMessage(e)))

  tibble::tibble(
    test = test,
    result = if (res$ok) "Pass" else "Fail",
    failed_step = res$step,
    message = res$message)
}) |>
  purrr::list_rbind()

rstan_env <- callr::r(\() {
  before <- Sys.getenv()
  loadNamespace("rstan")
  after <- Sys.getenv()
  old <- before[names(after)]
  changed <- names(after)[is.na(old) | after != old]
  as.list(after[changed])
})

print(versions)

results |>
  dplyr::select(test, result, failed_step) |>
  print(n = Inf)

results |>
  dplyr::filter(result == "Fail") |>
  purrr::pwalk(\(test, result, failed_step, message) {
    cat("\n====", test, "| failed at:", failed_step, "====\n", message, "\n")
  })

cat("\n==== Environment variables set or changed by loading rstan ====\n")
if (length(rstan_env) == 0) cat("None\n") else utils::str(rstan_env)
