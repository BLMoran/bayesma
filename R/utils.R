format_prob <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x > 0.99 ~ ">0.99",
    x < 0.01 ~ "<0.01",
    .default = sprintf("%.2f", x))
}

format_prob_relation <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x > 0.99 ~ "> 0.99",
    x < 0.01 ~ "< 0.01",
    .default = sprintf("= %.2f", x))
}

get_measure_properties <- function(measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD")) {
  measure <- rlang::arg_match(measure)

  switch(
    measure,
    OR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Odds Ratio",
      x_label = "Odds Ratio (log scale)",
      likelihood = "binomial",
      required = c("event_ctrl", "n_ctrl", "event_int", "n_int")),
    RR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Risk Ratio",
      x_label = "Risk Ratio (log scale)",
      likelihood = NA_character_,
      required = c("event_ctrl", "n_ctrl", "event_int", "n_int")),
    IRR = list(
      null_value = 1,
      log_scale = TRUE,
      label = "Incidence Rate Ratio",
      x_label = "Incidence Rate Ratio (log scale)",
      likelihood = "poisson",
      required = c("event_ctrl", "time_ctrl", "event_int", "time_int")),
    MD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Mean Difference",
      x_label = "Mean Difference",
      likelihood = "gaussian",
      required = c("mean_ctrl", "sd_ctrl", "n_ctrl", "mean_int", "sd_int", "n_int")),
    SMD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Standardised Mean Difference",
      x_label = "Standardised Mean Difference",
      likelihood = NA_character_,
      required = c("mean_ctrl", "sd_ctrl", "n_ctrl", "mean_int", "sd_int", "n_int")),
    MedD = list(
      null_value = 0,
      log_scale = FALSE,
      label = "Difference in Medians",
      x_label = "Difference in Medians",
      likelihood = NA_character_,
      required = c("n_ctrl", "n_int")))
}

make_authors_unique <- function(data,
                                study_var = "Author",
                                year_var = NULL) {
  data <- dplyr::mutate(data, Author_original = as.character(.data[[study_var]]))

  if (!is.null(year_var)) {
    data <- data |>
      dplyr::mutate(!!year_var := as.character(.data[[year_var]])) |>
      dplyr::mutate(
        !!year_var := if (dplyr::n() > 1) {
          paste0(.data[[year_var]], letters[dplyr::row_number()])
        } else {
          .data[[year_var]]
        },
        .by = c("Author_original", dplyr::all_of(year_var)))
  }

  data |>
    dplyr::mutate(
      !!study_var := if (dplyr::n() > 1) {
        paste0(.data$Author_original, "_", letters[dplyr::row_number()])
      } else {
        .data$Author_original
      },
      .by = "Author_original") |>
    dplyr::mutate(
      study_label = if (is.null(year_var)) {
        .data[[study_var]]
      } else {
        paste0(.data$Author_original, " (", .data[[year_var]], ")")
      })
}
