# ---- Non-normal random-effects distributions: summaries and plot -------------
# z is standardised for every re_dist (mean 0, SD 1), so mu and tau keep their
# meaning. These helpers turn the shape parameters into interpretable
# quantities on the effect scale.
#
#   student_t:   nu (tail weight)
#   skew_normal: alpha, skewness of the RE distribution
#   two_cluster:     weight, mean and common SD of each cluster:
#                  d = sqrt(lambda / (w (1 - w))), s = sqrt(1 - lambda)
#                  cluster 1 (weight w):     mu - tau (1 - w) d
#                  cluster 2 (weight 1 - w): mu + tau w d
#                  within-cluster SD:        tau s
#                Pr(two clusters): posterior probability that the RE density
#                is bimodal (exact criterion, any weights; see is_bimodal())

re_vars_tbl <- function(re_dist) {
  switch(
    re_dist,
    student_t = tibble::tibble(
      variable = "re_nu",
      label = "Degrees of freedom (nu)",
      effect = FALSE),
    skew_normal = tibble::tibble(
      variable = c("re_alpha", "re_skew"),
      label = c("Shape (alpha)", "Skewness"),
      effect = FALSE),
    two_cluster = tibble::tibble(
      variable = c("re_w", "re_mu1", "re_w2", "re_mu2", "re_sd", "re_lambda", "re_sep"),
      label = c(
        "Lower-cluster weight (w)",
        "Lower-cluster mean",
        "Upper-cluster weight (1 - w)",
        "Upper-cluster mean",
        "Within-cluster SD",
        "Share of tau^2 from separation (lambda)",
        "Pr(two clusters)"),
      effect = c(FALSE, TRUE, FALSE, TRUE, FALSE, FALSE, FALSE)),
    NULL)
}

# Shape parameters of each re_dist (as named in the Stan programs)
re_shape_vars <- function(re_dist) {
  switch(
    re_dist,
    normal = character(),
    student_t = "nu",
    skew_normal = "alpha",
    two_cluster = c("w", "lambda"))
}

# mu, tau and the shape parameters as a tibble (one column each, plus the
# .chain / .iteration / .draw ids). Each variable is extracted on its own so a
# missing one gives a clear error.
re_par_draws <- function(fit, re_dist) {

  ids <- fit$draws("mu", format = "draws_df") |>
    tibble::as_tibble() |>
    dplyr::select(.chain, .iteration, .draw)

  vars <- c("mu", "tau", re_shape_vars(re_dist))
  missing <- setdiff(vars, posterior::variables(fit$draws()))
  if (length(missing) > 0) {
    cli::cli_abort("The fitted model has no {.val {missing}} parameter{?s} for {.code re_dist = \"{re_dist}\"}.")
  }

  pars <- vars |>
    rlang::set_names() |>
    purrr::map(\(v) as.vector(posterior::extract_variable(fit$draws(v), v)))

  dplyr::bind_cols(ids, tibble::as_tibble(pars))
}

# Is w N(0, 1) + (1 - w) N(D, 1) bimodal? (D = separation of the cluster
# means in within-cluster SDs.) Writing x = u D, the density's slope has the
# sign of
#   h(u) = log(w / (1 - w)) + log(u / (1 - u)) + D^2 (1/2 - u),  0 < u < 1,
# which is negative near u = 0 and positive near u = 1. Two modes need three
# sign changes: h must have a local max (at u-) above 0 and a local min (at
# u+) below 0, where u-/u+ = (1 -/+ sqrt(1 - 4 / D^2)) / 2. This needs D > 2;
# for unequal weights it needs more (e.g. w = 0.7: D > ~2.7).
is_bimodal <- function(w, D) {

  out <- rep(FALSE, length(D))
  ok <- !is.na(D) & D > 2
  if (!any(ok)) return(out)

  w <- rep_len(w, length(D))[ok]
  D <- D[ok]
  r <- sqrt(1 - 4 / D^2)
  h <- \(u) log(w / (1 - w)) + log(u / (1 - u)) + D^2 * (0.5 - u)

  out[ok] <- h((1 - r) / 2) > 0 & h((1 + r) / 2) < 0
  out
}

# Derived draws (analysis scale), as a draws_df. Computed from plain vectors
# (no data masking).
re_dist_draws <- function(fit, re_dist) {

  if (identical(re_dist, "normal")) return(NULL)

  dr <- re_par_draws(fit, re_dist)
  ids <- dplyr::select(dr, .chain, .iteration, .draw)
  mu <- dr[["mu"]]
  tau <- dr[["tau"]]

  derived <- switch(
    re_dist,
    student_t = list(re_nu = dr[["nu"]]),
    skew_normal = {
      alpha <- dr[["alpha"]]
      delta <- alpha / sqrt(1 + alpha^2)
      list(
        re_alpha = alpha,
        re_skew = (4 - pi) / 2 * (delta * sqrt(2 / pi))^3 / (1 - 2 * delta^2 / pi)^1.5)
    },
    two_cluster = {
      w <- dr[["w"]]
      lambda <- dr[["lambda"]]
      d <- sqrt(lambda / (w * (1 - w)))
      s <- sqrt(1 - lambda)
      list(
        re_w = w,
        re_mu1 = mu - tau * (1 - w) * d,
        re_w2 = 1 - w,
        re_mu2 = mu + tau * w * d,
        re_sd = tau * s,
        re_lambda = lambda,
        re_sep = as.numeric(is_bimodal(w, d / s)))
    })

  dplyr::bind_cols(ids, tibble::as_tibble(derived)) |>
    posterior::as_draws_df()
}

summarise_re_dist <- function(fit, re_dist) {

  dd <- re_dist_draws(fit, re_dist)
  if (is.null(dd)) return(NULL)

  posterior::summarise_draws(
    dd,
    mean = mean,
    median = stats::median,
    sd = stats::sd,
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
    "rhat", "ess_bulk", "ess_tail") |>
    tibble::as_tibble()
}

# One-line interpretation for print()
print_re_dist_notes <- function(x) {

  m <- x$meta
  props <- m$measure_props
  est <- x$summary$estimates
  get <- \(v) est$median[est$variable == v]
  lab <- if (props$log_scale) props$label else m$measure

  switch(
    m$re_dist,
    student_t = cat("  nu < 10: heavy tails (outlying studies down-weighted); large nu: close to normal.\n"),
    skew_normal = cat("  alpha > 0: right-skewed study effects; alpha < 0: left-skewed; alpha = 0: normal.\n"),
    invisible(NULL))
}

# Mixture: cluster lines and note, printed under Probabilities
print_re_clusters <- function(x) {

  if (!identical(x$meta$re_dist, "two_cluster") || !has_z(x$meta$model_type)) return(invisible(NULL))

  est <- x$summary$estimates
  get <- \(v) est$median[est$variable == v]
  w <- get("re_w")

  cat(sprintf("  Lower cluster: %.0f%% of studies centred at %s = %.2f\n", 100 * w, x$meta$measure, get("re_mu1")))
  cat(sprintf("  Upper cluster: %.0f%% of studies centred at %s = %.2f\n", 100 * (1 - w), x$meta$measure, get("re_mu2")))
  cat("\nNOTE: Pr(Two clusters) = posterior probability that the random-effects distribution has two peaks;\n",
      "      > 0.5 more likely than not, > 0.9 strong evidence of two distinct clusters.\n", sep = "")
}
