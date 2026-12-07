compute_es <- function(data,
                       measure = c("OR", "RR", "IRR", "MD", "SMD", "MedD"),
                       study_var,
                       event_ctrl = NULL,
                       event_int = NULL,
                       mean_ctrl = NULL,
                       mean_int = NULL,
                       sd_ctrl = NULL,
                       sd_int = NULL,
                       n_ctrl = NULL,
                       n_int = NULL,
                       time_ctrl = NULL,
                       time_int = NULL,
                       median_ctrl = NULL,
                       median_int = NULL,
                       q1_ctrl = NULL,
                       q1_int = NULL,
                       q3_ctrl = NULL,
                       q3_int = NULL,
                       min_ctrl = NULL,
                       min_int = NULL,
                       max_ctrl = NULL,
                       max_int = NULL) {
  measure <- rlang::arg_match(measure)

  if (measure == "MedD") {
    summaries <- dplyr::transmute(
      data,
      min.g1 = {{ min_int }}, q1.g1 = {{ q1_int }}, med.g1 = {{ median_int }},
      q3.g1 = {{ q3_int }}, max.g1 = {{ max_int }}, n.g1 = {{ n_int }},
      mean.g1 = {{ mean_int }}, sd.g1 = {{ sd_int }},
      min.g2 = {{ min_ctrl }}, q1.g2 = {{ q1_ctrl }}, med.g2 = {{ median_ctrl }},
      q3.g2 = {{ q3_ctrl }}, max.g2 = {{ max_ctrl }}, n.g2 = {{ n_ctrl }},
      mean.g2 = {{ mean_ctrl }}, sd.g2 = {{ sd_ctrl }})

    return(
      data |>
        dplyr::select({{ study_var }}) |>
        dplyr::bind_cols(median_difference_es(summaries, dplyr::pull(data, {{ study_var }}))))
  }

  switch(
    measure,
    OR = data |>
      dplyr::transmute(
        {{ study_var }},
        a = {{ event_int }},
        b = {{ n_int }} - {{ event_int }},
        c = {{ event_ctrl }},
        d = {{ n_ctrl }} - {{ event_ctrl }},
        cc = dplyr::if_else(a == 0 | b == 0 | c == 0 | d == 0, 0.5, 0),
        yi = log(((a + cc) * (d + cc)) / ((b + cc) * (c + cc))),
        sei = sqrt(1 / (a + cc) + 1 / (b + cc) + 1 / (c + cc) + 1 / (d + cc))),

    RR = data |>
      dplyr::transmute(
        {{ study_var }},
        a = {{ event_int }},
        c = {{ event_ctrl }},
        n_t = {{ n_int }},
        n_c = {{ n_ctrl }},
        cc = dplyr::if_else(a == 0 | c == 0 | a == n_t | c == n_c, 0.5, 0),
        yi = log(((a + cc) / (n_t + 2 * cc)) / ((c + cc) / (n_c + 2 * cc))),
        sei = sqrt(1 / (a + cc) - 1 / (n_t + 2 * cc) + 1 / (c + cc) - 1 / (n_c + 2 * cc))),

    IRR = data |>
      dplyr::transmute(
        {{ study_var }},
        e_t = {{ event_int }},
        e_c = {{ event_ctrl }},
        cc = dplyr::if_else(e_t == 0 | e_c == 0, 0.5, 0),
        yi = log(((e_t + cc) / {{ time_int }}) / ((e_c + cc) / {{ time_ctrl }})),
        sei = sqrt(1 / (e_t + cc) + 1 / (e_c + cc))),

    MD = data |>
      dplyr::transmute(
        {{ study_var }},
        yi = {{ mean_int }} - {{ mean_ctrl }},
        sei = sqrt({{ sd_int }}^2 / {{ n_int }} + {{ sd_ctrl }}^2 / {{ n_ctrl }})),

    SMD = data |>
      dplyr::transmute(
        {{ study_var }},
        n_t = {{ n_int }},
        n_c = {{ n_ctrl }},
        sp = sqrt(((n_c - 1) * {{ sd_ctrl }}^2 + (n_t - 1) * {{ sd_int }}^2) / (n_c + n_t - 2)),
        j = 1 - 3 / (4 * (n_c + n_t) - 9),
        yi = j * ({{ mean_int }} - {{ mean_ctrl }}) / sp,
        sei = sqrt((n_c + n_t) / (n_c * n_t) + yi^2 / (2 * (n_c + n_t))))) |>
    dplyr::select({{ study_var }}, yi, sei)
}

median_difference_es <- function(summaries, labels, call = rlang::caller_env()) {
  rlang::check_installed("metamedian", reason = "for `measure = \"MedD\"`.", call = call)

  fits <- purrr::map(seq_len(nrow(summaries)), \(i) {
    tryCatch(
      metamedian::metamedian(as.data.frame(summaries[i, ]), median_method = "qe", pool_studies = FALSE),
      error = \(e) list(yi = NA_real_, sei = NA_real_))
  })

  es <- tibble::tibble(
    yi = purrr::map_dbl(fits, "yi"),
    sei = purrr::map_dbl(fits, "sei"))

  failed <- labels[!is.finite(es$yi) | !is.finite(es$sei) | es$sei <= 0]
  if (length(failed) > 0) {
    cli::cli_abort(
      c("Could not estimate the difference in medians for {length(failed)} stud{?y/ies}: {.val {failed}}.",
        "i" = "Each arm needs {.arg n} and one of: minimum, median, maximum; first quartile, median, third quartile; all five; or mean and SD."),
      call = call)
  }

  es
}
