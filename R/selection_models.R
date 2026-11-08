# ---- Selection and mixture models (two-stage) ---------------------------------
#
#   selection  Vevea & Hedges (1995) step-function selection model: normal
#              random effects, and the probability that a study is published
#              depends on its p-value through step weights omega (1 for the
#              most significant interval, <= 1 elsewhere).
#   mixture    Maier (2025) meta-analytic mixture model (as in metamix): M normal
#              components with their own mean and tau, mixing weights w, and
#              optionally the same step-function selection.
#   outlier    Outlier mixture (cf. Beath, 2014): a typical population
#              N(mu, tau^2) with weight 1 - pi and an outlier population
#              N(mu, tau_out^2), tau_out = tau + delta, with weight pi; mu and
#              tau describe the typical population. Optional selection.
#
# All use one engine: a selection model is a one-component mixture with
# selection switched on; the outlier model is a two-component mixture with a
# shared mean and ordered taus.
#
# Published-study likelihood for component m:
#   f_m(y_i) = N(y_i | mu_m, tau_m^2 + se_i^2) * omega[I_i] / A_m(se_i)
#   A_m(se)  = sum_k omega[k] * Pr(y in p-value interval k | mu_m, tau_m, se)
# and y_i ~ sum_m w_m f_m(y_i). Intervals are indexed from least (1) to most
# (J + 1) significant; omega[J + 1] = 1. One-sided p-values are taken in the
# favoured direction (default: the benefit direction).

selmix_defaults <- function(model_type) {
  c(
    if (model_type == "outlier") list(
      pi_prior = "beta(1, 9)",
      delta_prior = "normal(0, 1)",
      selection = FALSE),
    if (model_type == "mixture") list(
      components = 2,
      selection = FALSE,
      gap_prior = NULL,
      gap_min = 0,
      dirichlet_alpha = 1),
    list(
      steps = 0.025,
      sides = "one",
      omega = "monotone",
      direction = NULL))
}

resolve_selmix_control <- function(ctrl, model_type, benefit) {

  if (model_type == "selection") ctrl$selection <- TRUE
  if (model_type == "selection") ctrl$components <- 1
  if (model_type == "outlier") ctrl$components <- 2
  ctrl$outlier <- model_type == "outlier"

  ctrl$sides <- rlang::arg_match0(ctrl$sides, c("one", "two"), arg_nm = "bias_control$sides")
  ctrl$omega <- rlang::arg_match0(ctrl$omega, c("monotone", "free"), arg_nm = "bias_control$omega")
  ctrl$direction <- ctrl$direction %||% (if (benefit == "higher") "positive" else "negative")
  ctrl$direction <- rlang::arg_match0(ctrl$direction, c("positive", "negative"), arg_nm = "bias_control$direction")
  ctrl$sign <- if (ctrl$direction == "positive") 1 else -1

  if (!is.numeric(ctrl$steps) || any(ctrl$steps <= 0 | ctrl$steps >= 1) || anyDuplicated(ctrl$steps)) {
    cli::cli_abort("{.code bias_control$steps} must be distinct p-value cut-points in (0, 1), e.g. {.code c(0.025, 0.5)}.")
  }
  ctrl$steps <- sort(ctrl$steps)

  if (!is.numeric(ctrl$components) || ctrl$components < 1 || ctrl$components != round(ctrl$components)) {
    cli::cli_abort("{.code bias_control$components} must be a whole number >= 1.")
  }
  ctrl$components <- as.integer(ctrl$components)

  ctrl
}

# z-value cut-points (ascending) and each study's interval index
selmix_stan_data <- function(ctrl, y, se) {

  J <- if (isTRUE(ctrl$selection)) length(ctrl$steps) else 0L
  cuts <- rev(ctrl$steps)                        # least -> most significant boundary
  zc <- if (J == 0) numeric() else if (ctrl$sides == "one") stats::qnorm(1 - cuts) else stats::qnorm(1 - cuts / 2)

  z <- if (ctrl$sides == "one") ctrl$sign * y / se else abs(y) / se
  I <- if (J == 0) rep(1L, length(y)) else 1L + purrr::map_int(z, \(zi) sum(zi > zc))

  list(
    M = ctrl$components,
    J = J,
    zc = as.array(zc),
    I = as.array(I),
    two_sided = as.integer(ctrl$sides == "two"),
    sel_sign = ctrl$sign,
    gap_min = ctrl$gap_min %||% 0)
}

# Labels for omega[1..J] (omega[J + 1] = 1 is the reference)
selmix_omega_labels <- function(ctrl) {
  cs <- ctrl$steps
  J <- length(cs)
  side <- if (ctrl$sides == "one") "one-sided" else "two-sided"
  purrr::map_chr(seq_len(J), \(k) {
    lo <- cs[J - k + 1]
    hi <- if (k == 1) 1 else cs[J - k + 2]
    sprintf("Selection weight: %s p in (%g, %g]", side, lo, hi)
  })
}

# ---- Stan code ---------------------------------------------------------------

build_selmix_code <- function(ctrl, mu_prior, tau_prior) {

  M <- ctrl$components
  sel <- isTRUE(ctrl$selection)
  gap <- !is.null(ctrl$gap_prior)
  out <- isTRUE(ctrl$outlier)

  functions <- c(
    "// log Pr(published | mean m, SD sd, SE se): sum_k omega[k] Pr(interval k)",
    "real sel_logA(real m, real sd, real se, vector zc, vector omega, int two_sided) {",
    "  int J = rows(zc);",
    "  vector[J + 1] lp;",
    "  for (k in 1:(J + 1)) {",
    "    if (two_sided == 0) {",
    "      if (k == 1) lp[k] = normal_lcdf(se * zc[1] | m, sd);",
    "      else if (k == J + 1) lp[k] = normal_lccdf(se * zc[J] | m, sd);",
    "      else lp[k] = log_diff_exp(normal_lcdf(se * zc[k] | m, sd), normal_lcdf(se * zc[k - 1] | m, sd));",
    "    } else {",
    "      real lo = k == 1 ? 0 : se * zc[k - 1];",
    "      real up;",
    "      real dn;",
    "      if (k == J + 1) {",
    "        up = normal_lccdf(lo | m, sd);",
    "        dn = normal_lcdf(-lo | m, sd);",
    "      } else {",
    "        up = log_diff_exp(normal_lcdf(se * zc[k] | m, sd), normal_lcdf(lo | m, sd));",
    "        dn = log_diff_exp(normal_lcdf(-lo | m, sd), normal_lcdf(-se * zc[k] | m, sd));",
    "      }",
    "      lp[k] = log_sum_exp(up, dn);",
    "    }",
    "  }",
    "  return log_sum_exp(log(omega) + lp);",
    "}",
    "// log w_m + log f_m(y) for each component (selection-weighted if J > 0)",
    "vector comp_logp(real y, real se, int Ii, vector mu_k, vector tau_k, vector w_k,",
    "               vector zc, vector omega, int two_sided, real s) {",
    "  int M = rows(mu_k);",
    "  vector[M] lp;",
    "  for (m in 1:M) {",
    "    real sd = sqrt(square(tau_k[m]) + square(se));",
    "    lp[m] = log(w_k[m]) + normal_lpdf(y | mu_k[m], sd);",
    "    if (rows(zc) > 0) lp[m] += log(omega[Ii]) - sel_logA(s * mu_k[m], sd, se, zc, omega, two_sided);",
    "  }",
    "  return lp;",
    "}")

  data <- c(
    "int<lower=1> S;",
    "vector[S] y;",
    "vector<lower=0>[S] se;",
    "int<lower=1> M;                        // mixture components",
    "int<lower=0> J;                        // selection cut-points (0 = no selection)",
    "vector[J] zc;                          // z cut-points, ascending",
    "array[S] int<lower=1, upper=J + 1> I;  // p-value interval of each study",
    "int<lower=0, upper=1> two_sided;",
    "real sel_sign;                         // favoured direction: +1 or -1",
    "real<lower=0> gap_min;")

  omega_par <- if (sel) {
    if (ctrl$omega == "monotone") "simplex[J + 1] omega_raw;" else "vector<lower=0, upper=1>[J] omega_free;"
  }
  omega_tp <- if (sel) {
    if (ctrl$omega == "monotone") "omega = cumulative_sum(omega_raw);" else "omega = append_row(omega_free, 1);"
  }
  omega_prior <- if (sel && ctrl$omega == "monotone") "omega_raw ~ dirichlet(rep_vector(1, J + 1));"

  parameters <- if (out) c(
    "real mu1;                              // shared mean",
    "real<lower=0> tau1;                    // tau of the typical population",
    "real<lower=0> delta;                   // tau_out - tau",
    "real<lower=0, upper=1> pi_out;         // outlier proportion (published studies)",
    omega_par) else c(
      "real mu1;                              // smallest component mean",
      "vector<lower=gap_min>[M - 1] mu_gap;   // gaps between ordered means",
      "vector<lower=0>[M] tau_k;",
      "simplex[M] w_k;                        // mixing weights (published studies)",
      if (sel) {
        if (ctrl$omega == "monotone") "simplex[J + 1] omega_raw;" else "vector<lower=0, upper=1>[J] omega_free;"
      })

  tp <- if (out) c(
    "vector[M] mu_k = rep_vector(mu1, M);",
    "vector[M] tau_k = [tau1, tau1 + delta]';",
    "vector[M] w_k = [1 - pi_out, pi_out]';",
    "vector[J + 1] omega = rep_vector(1, J + 1);",
    omega_tp) else c(
      "vector[M] mu_k;",
      "vector[J + 1] omega = rep_vector(1, J + 1);",
      "mu_k[1] = mu1;",
      "for (m in 2:M) mu_k[m] = mu_k[m - 1] + mu_gap[m - 1];",
      if (sel) {
        if (ctrl$omega == "monotone") "omega = cumulative_sum(omega_raw);" else "omega = append_row(omega_free, 1);"
      })

  model <- if (out) c(
    glue::glue("mu1 ~ {mu_prior};"),
    glue::glue("tau1 ~ {tau_prior};"),
    glue::glue("delta ~ {ctrl$delta_prior};"),
    glue::glue("pi_out ~ {ctrl$pi_prior};"),
    omega_prior,
    "for (i in 1:S) {",
    "  target += log_sum_exp(comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign));",
    "}") else c(
      if (gap) c(
        glue::glue("mu1 ~ {mu_prior};"),
        glue::glue("mu_gap ~ {ctrl$gap_prior};"))
      else glue::glue("mu_k ~ {mu_prior};"),
      glue::glue("tau_k ~ {tau_prior};"),
      if (M > 1) glue::glue("w_k ~ dirichlet(rep_vector({ctrl$dirichlet_alpha %||% 1}, M));"),
      if (sel && ctrl$omega == "monotone") "omega_raw ~ dirichlet(rep_vector(1, J + 1));",
      "for (i in 1:S) {",
      "  target += log_sum_exp(comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign));",
      "}")

  gq <- c(
    "vector[M] w_pre = w_k;                 // mixing weights before selection",
    "real mu;                               // mean of the (pre-selection) effect distribution",
    "real tau;                              // SD of the (pre-selection) effect distribution",
    "real theta_new;",
    "vector[S] theta;",
    "vector[S] y_rep;",
    "vector[S] log_lik;",
    "matrix[S, M] p_comp;                   // Pr(study i in component m | data)",
    if (out) c(
      "real tau_out = tau_k[2];",
      "real n_outlier;                        // expected number of outlier studies"),
    "for (i in 1:S) {",
    "  vector[M] lp = comp_logp(y[i], se[i], I[i], mu_k, tau_k, w_k, zc, omega, two_sided, sel_sign);",
    "  log_lik[i] = log_sum_exp(lp);",
    "  p_comp[i] = softmax(lp)';",
    "}",
    "if (J > 0) {",
    "  // undo selection: inverse-omega weighting of each component's studies",
    "  for (m in 1:M) {",
    "    real num = 0;",
    "    real den = 0;",
    "    for (i in 1:S) {",
    "      num += p_comp[i, m];",
    "      den += p_comp[i, m] / omega[I[i]];",
    "    }",
    "    w_pre[m] = w_k[m] / (num / den);",
    "  }",
    "  w_pre = w_pre / sum(w_pre);",
    "}",
    if (out) "n_outlier = sum(col(p_comp, 2));",
    if (out) c(
      "// typical population",
      "mu = mu1;",
      "tau = tau1;",
      "theta_new = normal_rng(mu1, tau1);")
    else c(
      "mu = dot_product(w_pre, mu_k);",
      "tau = sqrt(fmax(dot_product(w_pre, square(tau_k) + square(mu_k)) - square(mu), 0));",
      "{",
      "  int c = categorical_rng(w_pre);",
      "  theta_new = mu_k[c] + tau_k[c] * normal_rng(0, 1);",
      "}"),
    "for (i in 1:S) {",
    "  // study effect: component from its posterior probabilities, then the",
    "  // normal-normal conditional (selection depends on y only, so it does not",
    "  // change theta | y)",
    "  int c = categorical_rng(p_comp[i]');",
    "  real v = square(tau_k[c]) + square(se[i]);",
    "  real k = square(tau_k[c]) / v;",
    "  theta[i] = mu_k[c] + k * (y[i] - mu_k[c]) + sqrt(fmax(square(tau_k[c]) * (1 - k), 0)) * normal_rng(0, 1);",
    "  // replicated published study: draw, keep with probability omega (rejection)",
    "  y_rep[i] = normal_rng(theta[i], se[i]);",
    "  if (J > 0) {",
    "    for (t in 1:100) {",
    "      real z = two_sided == 1 ? abs(y_rep[i]) / se[i] : sel_sign * y_rep[i] / se[i];",
    "      int idx = 1;",
    "      for (j in 1:J) idx += z > zc[j];",
    "      if (uniform_rng(0, 1) < omega[idx]) break;",
    "      y_rep[i] = normal_rng(theta[i], se[i]);",
    "    }",
    "  }",
    "}")

  list(
    functions = functions,
    data = data,
    parameters = parameters,
    transformed_parameters = tp,
    model = model,
    generated_quantities = gq) |>
    purrr::imap_chr(\(lines, nm) paste0(gsub("_", " ", nm), " {\n", indent_lines(lines), "\n}")) |>
    paste(collapse = "\n\n")
}

# ---- Summary rows --------------------------------------------------------------

selmix_vars_tbl <- function(model_type, ctrl) {

  M <- ctrl$components
  sel <- isTRUE(ctrl$selection)
  m <- seq_len(M)

  comps <- if (model_type == "mixture") {
    dplyr::bind_rows(
      tibble::tibble(
        stan = sprintf("w_k[%d]", m),
        variable = sprintf("w_%d", m),
        label = sprintf("Component %d: weight%s", m, if (sel) " (published)" else ""),
        effect = FALSE, order = m * 10 + 1),
      if (sel) tibble::tibble(
        stan = sprintf("w_pre[%d]", m),
        variable = sprintf("w_pre_%d", m),
        label = sprintf("Component %d: weight (pre-selection)", m),
        effect = FALSE, order = m * 10 + 2),
      tibble::tibble(
        stan = sprintf("mu_k[%d]", m),
        variable = sprintf("mu_%d", m),
        label = sprintf("Component %d: mean", m),
        effect = TRUE, order = m * 10 + 3),
      tibble::tibble(
        stan = sprintf("tau_k[%d]", m),
        variable = sprintf("tau_%d", m),
        label = sprintf("Component %d: tau", m),
        effect = FALSE, order = m * 10 + 4)) |>
      dplyr::arrange(order) |>
      dplyr::select(-order) |>
      dplyr::mutate(group = "Mixture Components")
  }

  if (model_type == "outlier") {
    comps <- tibble::tibble(
      stan = c("pi_out", if (sel) "w_pre[2]", "tau_out", "n_outlier"),
      variable = c("pi_out", if (sel) "pi_out_pre", "tau_out", "n_outlier"),
      label = c(
        paste0("Outlier proportion (pi)", if (sel) " (published)"),
        if (sel) "Outlier proportion (pre-selection)",
        "Outlier tau (tau_out)",
        "Expected number of outliers"),
      effect = FALSE,
      group = "Outlier Model")
  }

  omegas <- if (sel) {
    tibble::tibble(
      stan = sprintf("omega[%d]", seq_along(ctrl$steps)),
      variable = sprintf("omega_%d", seq_along(ctrl$steps)),
      label = selmix_omega_labels(ctrl),
      effect = FALSE,
      group = "Selection Model")
  }

  dplyr::bind_rows(comps, omegas)
}

# Most probable component per study, for forest_df
selmix_assignments <- function(fit, S) {
  pc <- tibble::as_tibble(fit$summary("p_comp", "mean"))
  idx <- stringr::str_match(pc$variable, "\\[(\\d+),(\\d+)\\]")
  mat <- matrix(NA_real_, S, max(as.integer(idx[, 3])))
  mat[cbind(as.integer(idx[, 2]), as.integer(idx[, 3]))] <- pc$mean
  tibble::tibble(
    component = max.col(mat, ties.method = "first"),
    pr_component = apply(mat, 1, max))
}

# Posterior Pr(outlier) per study (outlier model)
outlier_probs <- function(fit, S) {
  tibble::as_tibble(fit$summary(sprintf("p_comp[%d,2]", seq_len(S)), "mean"))$mean
}

# ---- LOSO predictive -----------------------------------------------------------

selmix_interval_logp <- function(m, sd, se, zc, two_sided) {
  # n x (J + 1) matrix of log Pr(interval k) for vectors m, sd (one SE)
  J <- length(zc)
  if (J == 0) return(matrix(0, length(m), 1))
  bounds <- c(-Inf, se * zc, Inf)
  purrr::map(seq_len(J + 1), \(k) {
    if (two_sided == 0) {
      log(pmax(stats::pnorm(bounds[k + 1], m, sd) - stats::pnorm(bounds[k], m, sd), 1e-300))
    } else {
      lo <- if (k == 1) 0 else se * zc[k - 1]
      hi <- if (k == J + 1) Inf else se * zc[k]
      log(pmax(stats::pnorm(hi, m, sd) - stats::pnorm(lo, m, sd) +
                 stats::pnorm(-lo, m, sd) - stats::pnorm(-hi, m, sd), 1e-300))
    }
  }) |>
    do.call(what = cbind)
}

selmix_predictive <- function(refit, yi, sei) {

  sd_ <- refit$stan_data
  M <- sd_$M
  J <- sd_$J
  mat <- \(v) unclass(posterior::as_draws_matrix(refit$fit$draws(v)))
  mu_k <- mat("mu_k")
  tau_k <- mat("tau_k")
  w_k <- mat("w_k")
  omega <- mat("omega")
  n <- nrow(mu_k)

  interval <- \(y) {
    z <- if (sd_$two_sided == 1) abs(y) / sei else sd_$sel_sign * y / sei
    1L + vapply(z, \(zi) sum(zi > sd_$zc), integer(1))
  }

  # density of the held-out published study
  I_obs <- interval(yi)
  dens <- purrr::map(seq_len(M), \(m) {
    sd_m <- sqrt(tau_k[, m]^2 + sei^2)
    lA <- if (J > 0) {
      lp <- selmix_interval_logp(sd_$sel_sign * mu_k[, m], sd_m, sei, sd_$zc, sd_$two_sided)
      matrixStats_logsumexp_rows(log(omega) + lp)
    } else 0
    log(w_k[, m]) + stats::dnorm(yi, mu_k[, m], sd_m, log = TRUE) +
      (if (J > 0) log(omega[cbind(seq_len(n), I_obs)]) else 0) - lA
  }) |>
    do.call(what = cbind)
  lp <- matrixStats_logsumexp_rows(dens)

  # draws: component, effect, then keep with probability omega (rejection)
  comp <- apply(w_k, 1, \(p) sample.int(M, 1, prob = p))
  mean_ <- mu_k[cbind(seq_len(n), comp)]
  sd_c <- sqrt(tau_k[cbind(seq_len(n), comp)]^2 + sei^2)
  y_draws <- stats::rnorm(n, mean_, sd_c)
  if (J > 0) {
    # rejection: redraw rejected values until accepted (at most 100 rounds)
    redraw <- \(y, round) {
      rej <- stats::runif(n) >= omega[cbind(seq_len(n), interval(y))]
      if (!any(rej) || round >= 100) return(y)
      y[rej] <- stats::rnorm(sum(rej), mean_[rej], sd_c[rej])
      redraw(y, round + 1)
    }
    y_draws <- redraw(y_draws, 1)
  }

  list(y_draws = y_draws, log_pd = log_mean_exp(lp))
}

matrixStats_logsumexp_rows <- function(x) {
  mx <- apply(x, 1, max)
  mx + log(rowSums(exp(x - mx)))
}

# ---- Display -------------------------------------------------------------------

selmix_side_txt <- function(ctrl) {
  if (ctrl$sides == "one") sprintf("one-sided p (%s direction)", ctrl$direction) else "two-sided p"
}

selmix_formula <- function(meta, html = FALSE) {

  ctrl <- meta$bias
  sel <- isTRUE(ctrl$selection)
  M <- ctrl$components
  sub <- \(x, s) if (html) glue::glue("{x}<sub>{s}</sub>") else paste0(x, "_", s)
  sq <- \(x) if (html) paste0(x, "<sup>2</sup>") else paste0(x, "^2")
  g <- \(plain, uni) if (html) uni else plain
  y_i <- sub("y", "i")
  sg_i <- sub(g("sigma", "\u03c3"), "i")
  om <- g("omega", "\u03c9")
  sel_txt <- if (sel) paste0(g(" * ", " \u00d7 "), om, "(", sub("p", "i"), ") / A(", sg_i, ")") else ""

  if (isTRUE(ctrl$outlier)) {
    mu <- g("mu", "\u03bc")
    tau <- g("tau", "\u03c4")
    tau_o <- sub(tau, "out")
    pi <- g("pi", "\u03c0")
    sel_txt_o <- if (sel) paste0(g(" * ", " \u00d7 "), om, "(", sub("p", "i"), ") / A") else ""
    return(c(
      glue::glue("{y_i} ~ (1 \u2212 {pi}) N({mu}, {sq(tau)} + {sq(sg_i)}){sel_txt_o} + {pi} N({mu}, {sq(tau_o)} + {sq(sg_i)}){sel_txt_o}"),
      glue::glue("{tau_o} = {tau} + {g('delta', '\u03b4')}, {g('delta', '\u03b4')} > 0"),
      if (sel) glue::glue("{om} = 1 for {selmix_side_txt(ctrl)} < {min(ctrl$steps)}")))
  }

  if (M == 1) {
    return(c(
      glue::glue("{y_i} ~ N({g('mu', '\u03bc')}, {sq(g('tau', '\u03c4'))} + {sq(sg_i)}){sel_txt}"),
      if (sel) glue::glue("{om} = 1 for {selmix_side_txt(ctrl)} < {min(ctrl$steps)}; A = Pr(published)")))
  }

  mu_m <- sub(g("mu", "\u03bc"), "m")
  tau_m <- sub(g("tau", "\u03c4"), "m")
  c(
    glue::glue("{y_i} ~ {g('sum_m', '\u03a3<sub>m</sub>')} {sub('w', 'm')} N({mu_m}, {sq(tau_m)} + {sq(sg_i)}){sel_txt}"),
    glue::glue("{paste(purrr::map_chr(seq_len(M), \\(m) sub(g('mu', '\u03bc'), m)), collapse = ' < ')}, {g('mu', '\u03bc')} = {g('sum_m', '\u03a3<sub>m</sub>')} {sub('w', 'm')}{if (sel) '(pre)' else ''} {mu_m}"),
    if (sel) glue::glue("{om} = 1 for {selmix_side_txt(ctrl)} < {min(ctrl$steps)}"))
}

selmix_table_note <- function(meta) {
  ctrl <- meta$bias
  c(
    if (isTRUE(ctrl$selection)) paste0(
      "Selection weights are publication probabilities relative to ", selmix_side_txt(ctrl),
      " < ", min(ctrl$steps), " (weight 1); < 1 means those results are under-published. "),
    if (meta$model_type == "mixture") paste0(
      "\u03bc and \u03c4 are the mean and SD of the whole mixture",
      if (isTRUE(ctrl$selection)) " before selection", "."),
    if (meta$model_type == "outlier") paste0(
      "\u03bc and \u03c4 describe the typical (non-outlier) population; outliers share \u03bc with a wider SD \u03c4_out.")) |>
    paste(collapse = "")
}

print_selmix_notes <- function(x) {

  ctrl <- x$meta$bias

  if (isTRUE(ctrl$selection)) {
    cat("  Selection weights: publication probability relative to ", selmix_side_txt(ctrl),
        " < ", min(ctrl$steps), " (= 1);\n",
        "  < 1: results in that p-value interval are under-published.\n", sep = "")
  }
  if (x$meta$model_type == "outlier") {
    cat("  mu and tau describe the typical (non-outlier) population; outliers share mu with SD tau_out.\n",
        "  Per-study Pr(outlier) in `forest_df$pr_outlier`.\n", sep = "")
    pr <- outlier_probs(x$fit, length(x$meta$study_labels))
    flag <- x$meta$study_labels[pr > 0.5]
    if (length(flag) > 0) {
      cat("  Probable outliers (Pr > 0.5): ", paste(flag, collapse = ", "), "\n", sep = "")
    } else {
      cat("  No study has Pr(outlier) > 0.5.\n")
    }
  } else if (x$meta$model_type == "mixture") {
    cat("  Components ordered by mean; mu and tau are the mean and SD of the whole mixture",
        if (isTRUE(ctrl$selection)) " (pre-selection weights)", ".\n",
        "  Per-study component in `forest_df$component`. Compare numbers of components with compare_models().\n",
        sep = "")
  } else {
    cat("  mu and tau describe the effect distribution before selection.\n")
  }
}

# ---- Initial values -------------------------------------------------------------
# Stan's default inits (uniform(-2, 2) on the unconstrained scale) can put the
# gaps / taus at exp(2) and the selection probabilities near 0, where the
# normal CDFs underflow. Start from the data instead (jittered per chain).
selmix_inits <- function(stan_data, ctrl) {
  y <- stan_data$y
  M <- stan_data$M
  J <- stan_data$J
  mu0 <- if (M == 1) stats::weighted.mean(y, 1 / stan_data$se^2) else stats::quantile(y, seq(0.2, 0.8, length.out = M), names = FALSE)
  gap_min <- stan_data$gap_min

  if (isTRUE(ctrl$outlier)) {
    m0 <- stats::median(y)
    return(\(chain_id = 1) c(
      list(
        mu1 = m0 + stats::runif(1, -0.05, 0.05),
        tau1 = stats::runif(1, 0.05, 0.2),
        delta = stats::runif(1, 0.3, 0.8),
        pi_out = stats::runif(1, 0.05, 0.15)),
      if (J > 0 && ctrl$omega == "monotone") list(omega_raw = as.array(rep(1 / (J + 1), J + 1))),
      if (J > 0 && ctrl$omega == "free") list(omega_free = as.array(stats::runif(J, 0.3, 0.7)))))
  }

  \(chain_id = 1) {
    jit <- stats::runif(M, -0.05, 0.05)
    mu_k <- sort(mu0 + jit)
    w <- stats::runif(M, 0.8, 1.2)
    om <- stats::runif(J + 1, 0.8, 1.2)
    c(
      list(
        mu1 = mu_k[1],
        mu_gap = as.array(pmax(diff(mu_k), gap_min + 0.05)),
        tau_k = as.array(stats::runif(M, 0.05, 0.2)),
        w_k = as.array(w / sum(w))),
      if (J > 0 && ctrl$omega == "monotone") list(omega_raw = as.array(om / sum(om))),
      if (J > 0 && ctrl$omega == "free") list(omega_free = as.array(stats::runif(J, 0.3, 0.7))))
  }
}
