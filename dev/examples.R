# ---- Usage examples (not part of the package) ----------------------------------
# source data_gen.R and data_gen_multi.R first

start_time <- Sys.time()
# Standard (wide, two-arm) - unchanged calls
fit <- bayesma(df_bin, measure = "OR", study_var = Author,
               event_ctrl = event_ctrl, n_ctrl = n_ctrl,
               event_int = event_int, n_int = n_int)
end_time <- Sys.time()
runtime <- end_time - start_time

bayesma_table(fit)
diagnostics(fit)

# Standard with multi-arm trials (long format: one row per study x arm)
fit_ma <- bayesma(df_multiarm, measure = "OR", study_var = study,
                  arm_var = arm, control = "Placebo", events = events, n = n)

# Meta-regression
fit_reg <- bayesma_mreg(df_bin, mods = ~ dose + risk_of_bias, measure = "OR",
                        study_var = Author, event_ctrl = event_ctrl, n_ctrl = n_ctrl,
                        event_int = event_int, n_int = n_int)

mreg_table(fit_reg)

# Multivariate (outcomes) and longitudinal (time points)
fit_mv <- bayesma_mv(df_mv, measure = "MD", study_var = study, arm_var = arm,
                     control = "Placebo", outcome_var = outcome,
                     mean = mean, sd = sd, n = n, rho_w = 0.5)

fit_long <- bayesma_long(df_long, measure = "OR", stage = "one_stage",
                         study_var = study, arm_var = arm, control = "Placebo",
                         time_var = week, events = events, n = n)

# ---- Running the pipeline stage by stage ----
spec <- bayesma_spec(df_multiarm, measure = "OR", study_var = study,
                     arm_var = arm, control = "Placebo", events = events, n = n)
spec                                  # 1. validated specification
code <- bayesma_stan_code(spec)       # 2. Stan program (code$model, code$full, ...)
sdat <- bayesma_stan_data(spec)       # 3. data list
fitd <- bayesma_fit(spec, code, sdat, chains = 4, parallel_chains = 4)   # 4. sample
eff  <- bayesma_extract(fitd, spec)   # 5. summaries, forest data, draws
out  <- bayesma_output(spec, fitd, eff)  # 6. final bayesma object

# Custom Stan model / extra data
spec2 <- bayesma_spec(df_bin, measure = "OR", study_var = Author,
                      event_ctrl = event_ctrl, n_ctrl = n_ctrl,
                      event_int = event_int, n_int = n_int,
                      custom_model = edited_stan_code, custom_data = list(extra = 1))
