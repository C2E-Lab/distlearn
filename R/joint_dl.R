#' Joint model via distributional learning
#'
#' The conditional distribution `f(y | x)` is a distributional learning model
#' (see [dl_model_registry()]) with an optional tail treatment (see
#' [dl_apply_tail()]). The marginal of `Y` is derived from the conditionals: it
#' is the mixture of the predictive distributions over the observed drivers
#' (the law of total probability, with the empirical distribution of `X`).
#'
#' Usually called through [fit_joint()] with `spec$type = "dl"`.
#'
#' @param data Data frame with the response and predictor columns, no missing
#'   values.
#' @param spec A list with `conditional` (itself a list with `type`, a name in
#'   [dl_model_registry()], and optional `args` passed to the fitting
#'   function) and optional `tail` (see [dl_apply_tail()]; defaults to a GP
#'   graft with `adaptive_threshold = 0.5`, fitted by the learner's default
#'   `method` in [dl_model_registry()]).
#' @param yname,xnames Response and predictor names.
#' @param drivers A `"drivers"` object from [fit_drivers()].
#' @returns An object of class `c("joint_dl", "joint")` with, in addition to
#'   the fields of every joint model, `conditional` (the `"dstlrn"` object),
#'   `tail` and `training` (the drivers at which the marginal mixture is
#'   formed).
#' @export
fit_joint_dl <- function(data, spec, yname, xnames, drivers) {
  cond <- spec$conditional
  checkmate::assert_list(cond)
  checkmate::assert_choice(cond$type, names(dl_model_registry()))
  entry <- dl_model_registry()[[cond$type]]
  if (length(xnames) > entry$max_p) {
    rlang::abort(paste0(
      "Distributional learning model '", cond$type, "' supports at most ",
      entry$max_p, " predictor(s); got ", length(xnames), "."
    ))
  }
  conditional <- do.call(
    entry$fit,
    c(list(data = data, yname = yname, xnames = xnames), cond$args %||% list())
  )
  new_joint(
    yname = yname, xnames = xnames, drivers = drivers,
    conditional = conditional,
    tail = dl_tail_spec(spec$tail, cond$type),
    training = data[xnames],
    subclass = "joint_dl"
  )
}

#' Tail specification with defaults filled in
#'
#' @param tail The `tail` block as given, or `NULL`.
#' @param conditional_type Name in [dl_model_registry()], which sets the
#'   default fitting `method`.
#' @noRd
dl_tail_spec <- function(tail = NULL, conditional_type) {
  defaults <- list(
    type = "gp",
    adaptive_threshold = 0.5,
    method = dl_model_registry()[[conditional_type]]$tail_method
  )
  out <- utils::modifyList(defaults, tail %||% list())
  checkmate::assert_choice(out$type, c("gp", "none"), .var.name = "tail: type")
  checkmate::assert_choice(out$method, c("ml", "quantiles"), .var.name = "tail: method")
  out
}

#' Predictive distributions of a DL joint model, with its tail treatment
#'
#' @param object A `"joint_dl"` model.
#' @param newdata Data frame of driver values. Defaults to the training
#'   drivers.
#' @param tail If `FALSE`, return the raw distributional learning predictions.
#' @returns A list of distributions, one per row of `newdata`.
#' @export
joint_dl_predict <- function(object, newdata = object$training, tail = TRUE) {
  checkmate::assert_class(object, "joint_dl")
  raw <- predict(object$conditional, newdata = newdata)
  if (!tail) {
    return(raw)
  }
  dl_apply_tail(raw, object$tail)
}

#' @rdname joint_cond_survival
#' @param dsts For `"joint_dl"` models, predictive distributions at `newdata`
#'   already computed with [joint_dl_predict()], to avoid recomputing them.
#' @export
joint_cond_survival.joint_dl <- function(object, at, newdata, ..., dsts = NULL) {
  if (is.null(dsts)) {
    dsts <- joint_dl_predict(object, newdata)
  }
  dsts_survival(dsts, at)
}

#' @rdname joint_return_level
#' @param dsts For `"joint_dl"` models, the predictive distributions at the
#'   training drivers, already computed with [joint_dl_predict()], to avoid
#'   recomputing them.
#' @export
joint_return_level.joint_dl <- function(object, return_periods, rate, ..., dsts = NULL) {
  if (is.null(dsts)) {
    dsts <- joint_dl_predict(object)
  }
  mixture_return_levels(dsts, return_periods, rate)
}

#' @rdname joint_pit
#' @param dsts For `"joint_dl"` models, predictive distributions at `newdata`
#'   already computed with [joint_dl_predict()].
#' @export
joint_pit.joint_dl <- function(object, newdata, ..., dsts = NULL) {
  if (is.null(dsts)) {
    dsts <- joint_dl_predict(object, newdata)
  }
  y <- newdata[[object$yname]]
  vapply(seq_along(dsts), function(i) {
    if (identical(distionary::pretty_name(dsts[[i]]), "Null")) return(NA_real_)
    as.numeric(distionary::eval_cdf(dsts[[i]], at = y[i]))
  }, numeric(1))
}

#' @rdname joint_cond_quantile
#' @param dsts For `"joint_dl"` models, predictive distributions at `newdata`
#'   already computed with [joint_dl_predict()].
#' @export
joint_cond_quantile.joint_dl <- function(object, p, newdata, ..., dsts = NULL) {
  if (is.null(dsts)) {
    dsts <- joint_dl_predict(object, newdata)
  }
  q <- vapply(dsts, function(d) {
    if (identical(distionary::pretty_name(d), "Null")) return(rep(NA_real_, length(p)))
    graft_quantile(d, p)
  }, numeric(length(p)))
  matrix(q, nrow = length(dsts), ncol = length(p), byrow = TRUE)
}

#' Quantiles of a grafted distribution, in closed form
#'
#' A graft from [fit_and_graft_gp()] is the body below `u` (mass `F(u)`)
#' mixed with the GP tail above it, so its quantile is the body's quantile at
#' `p / F(u)` or the GP's at `(1 - p) / (1 - F(u))`. Same values as
#' `distionary::eval_quantile()`, about 50 times faster. Other distributions
#' fall through to `eval_quantile()`.
#'
#' @param d A distribution.
#' @param p Probabilities.
#' @noRd
graft_quantile <- function(d, p) {
  tail <- attr(d, "gp_tail")
  pars <- if (!is.null(tail)) distionary::parameters(d)
  if (is.null(tail) || !identical(names(pars), c("distributions", "probs"))) {
    return(as.numeric(distionary::eval_quantile(d, at = p)))
  }
  f_u <- pars$probs[1]
  out <- numeric(length(p))
  low <- p <= f_u
  if (any(low)) {
    out[low] <- as.numeric(distionary::eval_quantile(pars$distributions[[1]], at = p[low] / f_u))
  }
  if (any(!low)) {
    out[!low] <- tail$location +
      gpd_quantile_upper((1 - p[!low]) / (1 - f_u), tail$scale, tail$shape)
  }
  out
}

#' Survival of each of a list of distributions at common points
#'
#' @param dsts List of distributions.
#' @param at Points.
#' @returns Matrix, one row per distribution and one column per point; rows
#'   are `NA` for null distributions.
#' @noRd
dsts_survival <- function(dsts, at) {
  surv <- vapply(dsts, function(d) {
    if (identical(distionary::pretty_name(d), "Null")) {
      return(rep(NA_real_, length(at)))
    }
    as.numeric(distionary::eval_survival(d, at = at))
  }, numeric(length(at)))
  matrix(surv, nrow = length(dsts), ncol = length(at), byrow = TRUE)
}
