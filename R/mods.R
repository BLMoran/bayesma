build_mods <- function(mods, data, scale = TRUE) {
  if (!rlang::is_formula(mods, lhs = FALSE)) {
    cli::cli_abort("{.arg mods} must be a one-sided formula, e.g. {.code mods = ~ year + dose}.")
  }

  tt <- stats::delete.response(stats::terms(mods))
  mf <- tryCatch(
    stats::model.frame(tt, data, na.action = stats::na.fail),
    error = \(e) cli::cli_abort("Moderators must be columns in {.arg data} with no missing values: {conditionMessage(e)}"))

  X <- stats::model.matrix(tt, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]

  if (ncol(X) == 0) cli::cli_abort("{.arg mods} produced no moderator columns.")

  binary <- apply(X, 2, \(v) all(v %in% c(0, 1)))
  center <- dplyr::if_else(binary, 0, colMeans(X))
  scl <- dplyr::if_else(binary | !scale, 1, apply(X, 2, stats::sd))

  if (any(scl == 0)) {
    cli::cli_abort("Moderator(s) with no variation: {.val {colnames(X)[scl == 0]}}.")
  }

  list(
    X = sweep(sweep(X, 2, center), 2, scl, "/"),
    formula = strip_env(mods),
    terms = structure(tt, .Environment = baseenv()),
    xlev = stats::.getXlevels(tt, mf),
    names = colnames(X),
    center = rlang::set_names(center, colnames(X)),
    scale = rlang::set_names(scl, colnames(X)))
}

mods_matrix <- function(x, newdata, m = x$meta$mods_info) {
  if (is.null(m)) cli::cli_abort("Model has no moderators.")

  mf <- stats::model.frame(m$terms, newdata, xlev = m$xlev, na.action = stats::na.fail)
  X <- stats::model.matrix(m$terms, mf, xlev = m$xlev)[, m$names, drop = FALSE]

  sweep(sweep(X, 2, m$center), 2, m$scale, "/")
}
