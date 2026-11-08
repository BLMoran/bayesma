set.seed(1404)

S <- 20
year <- sample(2005:2024, S)
authors <- paste0("Author_", LETTERS[seq_len(S)], " (", year, ")")

# ---- Moderators (shared by df_bin and df_pois) ----
# Known effects to recover (log scale):
#   dose:         -0.15 per unit (higher dose = larger benefit)
#   risk_of_bias: +0.30 for "High" (high-RoB studies show less benefit)
#   year:          0 (null moderator, should be ~0)
dose         <- round(stats::runif(S, 1, 5), 1)
risk_of_bias <- factor(sample(c("Low", "High"), S, replace = TRUE), levels = c("Low", "High"))

theta <- -0.4 +
  -0.15 * (dose - mean(dose)) +
  0.30 * (risk_of_bias == "High") +
  stats::rnorm(S, 0, 0.1)

# Binomial (OR / RR)
df_bin <- tibble::tibble(
  Author       = authors,
  year         = year,
  dose         = dose,
  risk_of_bias = risk_of_bias,
  n_ctrl       = sample(50:300, S),
  n_int        = sample(50:300, S),
  p_ctrl       = stats::runif(S, 0.15, 0.4),
  p_int        = stats::plogis(stats::qlogis(p_ctrl) + theta),
  event_ctrl   = stats::rbinom(S, n_ctrl, p_ctrl),
  event_int    = stats::rbinom(S, n_int,  p_int)
) |>
  dplyr::select(-p_ctrl, -p_int)

# Gaussian (MD / SMD)
# Known effects (MD scale): dose -1.5 per unit; "High" RoB +2
dose_cont <- round(stats::runif(10, 1, 5), 1)
rob_cont  <- factor(c("Low", "High", "Low", "Low", "High",
                      "Low", "High", "Low", "Low", "High"), levels = c("Low", "High"))

df_cont <- tibble::tibble(
  Author       = c("Smith", "Smith", "Smith", "Jones", "Jones",
                   "Lee", "Patel", "Nguyen", "Garcia", "Brown"),
  Year         = c(2010, 2010, 2015, 2012, 2018,
                   2014, 2016, 2019, 2020, 2021),
  dose         = dose_cont,
  risk_of_bias = rob_cont,
  n_ctrl       = sample(30:200, 10),
  n_int        = sample(30:200, 10),
  sd_ctrl      = stats::runif(10, 8, 12),
  sd_int       = stats::runif(10, 8, 12),
  mean_ctrl    = stats::rnorm(10, 50, 3),
  mean_int     = mean_ctrl - 3 - 1.5 * (dose - mean(dose)) +
    2 * (risk_of_bias == "High") + stats::rnorm(10, 0, 0.5)
)

# Poisson (IRR)
df_pois <- tibble::tibble(
  Author       = authors,
  year         = year,
  dose         = dose,
  risk_of_bias = risk_of_bias,
  time_ctrl    = stats::runif(S, 100, 1000),
  time_int     = stats::runif(S, 100, 1000),
  rate_ctrl    = stats::runif(S, 0.02, 0.08),
  event_ctrl   = stats::rpois(S, time_ctrl * rate_ctrl),
  event_int    = stats::rpois(S, time_int * rate_ctrl * exp(theta))
) |>
  dplyr::select(-rate_ctrl)


# ---- Test data for arm-level models ----------------------------------------------
# Long format: one row per study x arm (x outcome / time point).
# Every third study is three-armed (two interventions sharing a control).

set.seed(2026)

sim_re <- function(idx, mu, tau, Omega) {
  # idx: tibble of (arm, k) contrasts for one study
  C <- outer(seq_len(nrow(idx)), seq_len(nrow(idx)), \(i, j) {
    Omega[cbind(idx$k[i], idx$k[j])] * dplyr::if_else(idx$arm[i] == idx$arm[j], 1, 0.5)
  })
  mu[idx$k] + tau[idx$k] * as.vector(t(chol(C + diag(1e-12, nrow(C)))) %*% stats::rnorm(nrow(C)))
}

sim_long <- function(S, comps, mu, tau, Omega, type = c("binary", "continuous"), p_missing = 0.2) {
  type <- rlang::arg_match(type)
  K <- length(comps)

  purrr::map(seq_len(S), \(s) {
    int_arms <- if (s %% 3 == 0) c("Low dose", "High dose") else "High dose"
    ks <- if (K == 1) 1 else {
      keep <- which(stats::runif(K) > p_missing)
      if (length(keep) == 0) 1 else keep
    }

    idx <- tidyr::expand_grid(arm = int_arms, k = ks)
    idx$theta <- sim_re(idx, mu, tau, Omega)

    arms <- tidyr::expand_grid(arm = c("Placebo", int_arms), k = ks) |>
      dplyr::left_join(idx, by = c("arm", "k")) |>
      dplyr::mutate(
        theta = dplyr::coalesce(theta, 0),
        n = sample(40:250, 1 + length(int_arms))[match(arm, c("Placebo", int_arms))])

    out <- if (type == "binary") {
      base <- stats::rnorm(K, -1, 0.5)
      dplyr::mutate(arms, events = stats::rbinom(dplyr::n(), n, stats::plogis(base[k] + theta)))
    } else {
      base <- stats::rnorm(K, 50, 5)
      dplyr::mutate(arms, sd = 10, mean = base[k] + theta + stats::rnorm(dplyr::n(), 0, sd / sqrt(n)))
    }

    dplyr::mutate(out, study = sprintf("Study %02d", s), component = comps[k], .before = 1) |>
      dplyr::select(-theta, -k)
  }) |>
    purrr::list_rbind()
}

# Multi-arm, single binary outcome: true log OR -0.4, tau 0.25
df_multiarm <- sim_long(30, "Mortality", mu = -0.4, tau = 0.25, Omega = matrix(1), type = "binary") |>
  dplyr::select(-component)

# Multivariate, 3 continuous outcomes: true MD (-2, -1, 0.5), tau (1, 0.8, 0.5)
df_mv <- sim_long(
  40, c("Pain", "Function", "QoL"),
  mu = c(-2, -1, 0.5), tau = c(1, 0.8, 0.5),
  Omega = matrix(c(1, .6, .3, .6, 1, .5, .3, .5, 1), 3),
  type = "continuous") |>
  dplyr::rename(outcome = component)

# Longitudinal, binary outcome at 6/12/18/24 weeks: true log OR (-0.2, -0.4, -0.5, -0.5),
# tau 0.25, AR(1) between-study correlation 0.8 per 6 weeks
weeks <- c(6, 12, 18, 24)
df_long <- sim_long(
  40, as.character(weeks),
  mu = c(-0.2, -0.4, -0.5, -0.5), tau = rep(0.25, 4),
  Omega = 0.8^abs(outer(seq_along(weeks), seq_along(weeks), "-")),
  type = "binary") |>
  dplyr::mutate(week = as.numeric(component), .keep = "unused")


# ---- Test data for bias / small-study-effect models ---------------------------
# All binary datasets: lower log OR = benefit (as above). `true_theta` and
# `biased` columns are the simulation truth, for checking only.

set.seed(3030)

# Arm counts from true log ORs; yi / sei as in compute_es() (0.5 cc if any zero cell)
sim_bin_arms <- function(theta, n_ctrl, n_int, p_ctrl) {
  S <- length(theta)
  tibble::tibble(
    n_ctrl = n_ctrl,
    n_int = n_int,
    event_ctrl = stats::rbinom(S, n_ctrl, p_ctrl),
    event_int = stats::rbinom(S, n_int, stats::plogis(stats::qlogis(p_ctrl) + theta))) |>
    dplyr::mutate(
      cc = dplyr::if_else(event_int == 0 | event_int == n_int | event_ctrl == 0 | event_ctrl == n_ctrl, 0.5, 0),
      yi = log(((event_int + cc) * (n_ctrl - event_ctrl + cc)) / ((n_int - event_int + cc) * (event_ctrl + cc))),
      sei = sqrt(1 / (event_int + cc) + 1 / (n_int - event_int + cc) +
                   1 / (event_ctrl + cc) + 1 / (n_ctrl - event_ctrl + cc))) |>
    dplyr::select(-cc)
}

# Log-uniform arm sizes: many small studies, few large ones
sim_n <- function(S, lo, hi) round(exp(stats::runif(S, log(lo), log(hi))))

study_ids <- function(prefix, S) {
  tibble::tibble(
    Author = sprintf("%s_%03d", prefix, seq_len(S)),
    year = sample(2000:2024, S, replace = TRUE))
}

# ---- 1. Two-cluster random effects: re_dist = "two_cluster" ----
# 70% of studies at log OR -0.5, 30% at +0.2 (SD 0.15 within cluster)
# Truth: mu = -0.29, tau = 0.35, w = 0.7, lambda = 0.82
S_mix <- 40
cluster <- sample(c("A", "B"), S_mix, replace = TRUE, prob = c(0.7, 0.3))
theta_mix <- dplyr::if_else(cluster == "A", -0.5, 0.2) + stats::rnorm(S_mix, 0, 0.15)

df_mix <- dplyr::bind_cols(
  study_ids("Mix", S_mix),
  cluster = cluster,
  true_theta = theta_mix,
  sim_bin_arms(theta_mix, sample(80:400, S_mix), sample(80:400, S_mix), stats::runif(S_mix, 0.2, 0.5))) |>
  dplyr::select(-yi, -sei)

# ---- 2. Publication bias by p-value: pet_peese, egger() ----
# 500 studies run (10-300 per arm); significant benefit (one-sided p < 0.05)
# always published, others with probability 0.05 (~65 published).
# Truth: mu = -0.1, tau = 0.05. Naive RE is pulled to about -0.4; PET-PEESE
# should move back towards -0.1; egger() should find a negative slope
# (small studies report lower log ORs; studies missing on the right).
S_pb <- 500
theta_pb <- stats::rnorm(S_pb, -0.1, 0.05)
n_pb <- sim_n(S_pb, 10, 300)

df_pubbias_all <- dplyr::bind_cols(
  study_ids("PB", S_pb),
  true_theta = theta_pb,
  sim_bin_arms(theta_pb, n_pb, n_pb, stats::runif(S_pb, 0.2, 0.5))) |>
  dplyr::mutate(
    p_one_sided = stats::pnorm(yi / sei),
    published = p_one_sided < 0.05 | stats::runif(dplyr::n()) < 0.05)

df_pubbias <- df_pubbias_all |>
  dplyr::filter(published) |>
  dplyr::select(-yi, -sei, -p_one_sided, -published)

# ---- 3. Copas selection with heavy-tailed RE: copas ----
# z_i = gamma0 + gamma1 / se_i + delta_i, Cor(within-study error, delta) = rho;
# published if z_i > 0. rho < 0 because benefit = lower (more negative
# results are more likely published). Study effects: t_3 scaled to SD tau.
# Truth: mu = -0.3, tau = 0.15, rho = -0.7, gamma0 = -1, gamma1 = 0.3.
# Compare re_dist = "normal" vs "student_t"; pub_bias_d() should be > 0.25.
S_cp <- 150
theta_cp <- -0.3 + 0.15 * stats::rt(S_cp, 3) / sqrt(3)
rho_cp <- -0.7

df_copas_all <- dplyr::bind_cols(
  study_ids("Copas", S_cp),
  true_theta = theta_cp,
  sim_bin_arms(theta_cp, sim_n(S_cp, 20, 400), sim_n(S_cp, 20, 400), stats::runif(S_cp, 0.2, 0.5))) |>
  dplyr::mutate(
    delta = rho_cp * (yi - true_theta) / sei + sqrt(1 - rho_cp^2) * stats::rnorm(dplyr::n()),
    z = -1 + 0.3 / sei + delta,
    published = z > 0)

df_copas <- df_copas_all |>
  dplyr::filter(published) |>
  dplyr::select(-yi, -sei, -delta, -z, -published)

# ---- 4. No small-study effects, OR far from 1: egger() false positives ----
# Small trials, common events, true log OR -1, no selection.
# Truth: no small-study effects. egger(method = "sample") tends to flag
# (intrinsic OR-SE correlation); egger(method = "latent") should not.
S_null <- 60
theta_null <- stats::rnorm(S_null, -1, 0.1)

df_null_or <- dplyr::bind_cols(
  study_ids("Null", S_null),
  true_theta = theta_null,
  sim_bin_arms(theta_null, sample(10:50, S_null, replace = TRUE), sample(10:50, S_null, replace = TRUE),
               stats::runif(S_null, 0.3, 0.7))) |>
  dplyr::select(-yi, -sei)

# ---- 5. Internal-validity bias driven by discrepancies: bc_verde ----
# Pr(biased) = plogis(-2.5 + 0.15 * discrepancies); biased studies exaggerate
# benefit by beta_i ~ N(-0.8, 0.3^2).
# Truth: mu = -0.3, tau = 0.1, mu_biased ~ -1.1, bias logit slope = 0.15 per
# discrepancy. Use bias_control = list(mods = ~ discrepancies).
S_vd <- 35
disc <- round(stats::rexp(S_vd, 1 / 8))
biased_vd <- stats::runif(S_vd) < stats::plogis(-2.5 + 0.15 * disc)
theta_vd <- stats::rnorm(S_vd, -0.3, 0.1)
theta_vd_b <- theta_vd + biased_vd * stats::rnorm(S_vd, -0.8, 0.3)

df_verde <- dplyr::bind_cols(
  study_ids("Verde", S_vd),
  discrepancies = disc,
  biased = biased_vd,
  true_theta = theta_vd,
  sim_bin_arms(theta_vd_b, sample(50:300, S_vd), sample(50:300, S_vd), stats::runif(S_vd, 0.2, 0.5))) |>
  dplyr::select(-yi, -sei)

# ---- 6. Risk-of-bias ratings, continuous outcome: bc_jung ----
# RoB: Low = unbiased, High = biased, Some concerns = biased with prob 0.5.
# Biased studies exaggerate benefit (lower = better) by beta_i ~ N(-0.4, 0.15^2) SDs.
# Truth (SMD): mu = -0.1, tau = 0.15, mu_biased ~ -0.5, Pr(biased | unclear) = 0.5.
# (MD scale: multiply by ~10.)
S_jg <- 60
rob_jg <- sample(c("Low", "Some concerns", "High"), S_jg, replace = TRUE, prob = c(0.2, 0.4, 0.4))
biased_jg <- dplyr::case_when(
  rob_jg == "Low" ~ FALSE,
  rob_jg == "High" ~ TRUE,
  .default = stats::runif(S_jg) < 0.5)
theta_jg <- stats::rnorm(S_jg, -0.1, 0.15)
theta_jg_b <- theta_jg + biased_jg * stats::rnorm(S_jg, -0.4, 0.15)

df_jung <- tibble::tibble(
  study_ids("Jung", S_jg),
  risk_of_bias = rob_jg,
  biased = biased_jg,
  true_theta = theta_jg,
  n_ctrl = sample(20:150, S_jg, replace = TRUE),
  n_int = sample(20:150, S_jg, replace = TRUE),
  sd_ctrl = stats::runif(S_jg, 8, 12),
  sd_int = stats::runif(S_jg, 8, 12),
  mu_c = stats::rnorm(S_jg, 50, 3),
  mean_ctrl = mu_c + stats::rnorm(S_jg, 0, sd_ctrl / sqrt(n_ctrl)),
  mean_int = mu_c + theta_jg_b * sqrt((sd_ctrl^2 + sd_int^2) / 2) + stats::rnorm(S_jg, 0, sd_int / sqrt(n_int))) |>
  dplyr::select(-mu_c)

# ---- 7. Step-function selection: model_type = "selection" ----
# Publication probability by one-sided p (benefit = lower log OR):
#   p < 0.025: 1;  0.025-0.5: 0.4;  p > 0.5 (wrong direction): 0.15
# Truth: mu = -0.15, tau = 0.1, omega = (0.15, 0.4) for steps c(0.025, 0.5).
S_sel <- 300
theta_sel <- stats::rnorm(S_sel, -0.15, 0.1)

df_selection_all <- dplyr::bind_cols(
  study_ids("Sel", S_sel),
  true_theta = theta_sel,
  sim_bin_arms(theta_sel, sim_n(S_sel, 20, 300), sim_n(S_sel, 20, 300), stats::runif(S_sel, 0.2, 0.5))) |>
  dplyr::mutate(
    p_one_sided = stats::pnorm(yi / sei),
    pr_pub = dplyr::case_when(p_one_sided < 0.025 ~ 1, p_one_sided < 0.5 ~ 0.4, .default = 0.15),
    published = stats::runif(dplyr::n()) < pr_pub)

df_selection <- df_selection_all |>
  dplyr::filter(published) |>
  dplyr::select(-yi, -sei, -p_one_sided, -pr_pub, -published)

# ---- 8. Mixture + selection: model_type = "mixture" ----
# 60% of studies with no effect (log OR 0, tau 0.05), 40% with a real benefit
# (log OR -0.6, tau 0.1). Significant benefit (one-sided p < 0.025) always
# published, others with probability 0.3.
# Truth (pre-selection): w = (0.4, 0.6) for components ordered by mean
# (-0.6, 0), mixture mean -0.24, omega = 0.3.
S_mm <- 300
comp_mm <- sample(c("benefit", "null"), S_mm, replace = TRUE, prob = c(0.4, 0.6))
theta_mm <- dplyr::if_else(comp_mm == "benefit", stats::rnorm(S_mm, -0.6, 0.1), stats::rnorm(S_mm, 0, 0.05))

df_metamix_all <- dplyr::bind_cols(
  study_ids("MM", S_mm),
  component = comp_mm,
  true_theta = theta_mm,
  sim_bin_arms(theta_mm, sim_n(S_mm, 20, 300), sim_n(S_mm, 20, 300), stats::runif(S_mm, 0.2, 0.5))) |>
  dplyr::mutate(
    p_one_sided = stats::pnorm(yi / sei),
    published = p_one_sided < 0.025 | stats::runif(dplyr::n()) < 0.3)

df_metamix <- df_metamix_all |>
  dplyr::filter(published) |>
  dplyr::select(-yi, -sei, -p_one_sided, -published)

# ---- 9. Outlying studies: model_type = "outlier" ----
# 90% typical studies (log OR -0.3, tau 0.1), 10% outliers (log OR -0.3,
# SD 1). Truth: mu = -0.3, tau = 0.1, pi = 0.1, tau_out = 1.
# Naive RE mean / tau are distorted by the outliers; flagged studies should
# mostly have outlier == TRUE.
S_out <- 60
is_out <- stats::runif(S_out) < 0.1
theta_out <- stats::rnorm(S_out, -0.3, dplyr::if_else(is_out, 1, 0.1))

df_outlier <- dplyr::bind_cols(
  study_ids("Out", S_out),
  outlier = is_out,
  true_theta = theta_out,
  sim_bin_arms(theta_out, sim_n(S_out, 30, 400), sim_n(S_out, 30, 400), stats::runif(S_out, 0.2, 0.5))) |>
  dplyr::select(-yi, -sei)
