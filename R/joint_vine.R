#' Joint model via a vine copula
#'
#' The standard approach, used as a benchmark for distributional learning. The
#' marginal of `Y` is fitted directly to the observed responses, and the
#' dependence between `Y` and the drivers comes from pair copulas. The
#' conditional `f(y | x)` then follows from the marginal and the copulas.
#'
#' * **Marginal of `Y`**: the empirical distribution of the responses with a
#'   generalized Pareto tail grafted above its `tail_from` quantile
#'   ([fit_and_graft_gp()] on [distionary::dst_empirical()]).
#' * **One predictor**: one pair copula for `(X, Y)`.
#' * **Two predictors**: a vine in which `Y` is a leaf. Tree 1 holds the
#'   drivers' own copula (from [fit_drivers()], unchanged) and a copula between
#'   `Y` and one driver, the *centre*; tree 2 holds the copula between `Y` and
#'   the other driver given the centre. Keeping `Y` at a leaf is what lets the
#'   drivers density be exactly the [fit_drivers()] model shared with every
#'   other approach.
#'
#' The drivers enter the copulas through their [fit_drivers()] marginals, and
#' `Y` through its fitted marginal. Pair-copula families are selected by
#' [rvinecopulib::bicop()] from `family_set`.
#'
#' Usually called through [fit_joint()] with `spec$type = "vine"`.
#'
#' @inheritParams fit_joint_dl
#' @param spec A list with optional `marginal` (a list with `tail_from`, the
#'   quantile above which the GP tail is grafted, default 0.9), `family_set`
#'   (default `"parametric"`) and, for two predictors, `centre` (the driver
#'   paired with `Y` in tree 1; default: the one with the larger absolute
#'   Kendall's tau with `Y`).
#' @returns An object of class `c("joint_vine", "joint")` with, in addition to
#'   the fields of every joint model, `marginal` (the fitted distribution of
#'   `Y`), `centre`, `other` (`NULL` with one predictor), `cop_y_centre` and
#'   `cop_y_other` (the pair copulas; the latter `NULL` with one predictor).
#' @export
fit_joint_vine <- function(data, spec, yname, xnames, drivers) {
  if (length(xnames) > 2) {
    rlang::abort("Vine joint models support one or two predictors for now.")
  }
  family_set <- spec$family_set %||% "parametric"
  tail_from <- spec$marginal$tail_from %||% 0.9
  y <- data[[yname]]
  marginal <- fit_and_graft_gp(distionary::dst_empirical(y), adaptive_threshold = tail_from)
  v <- interiorize_margin_cdf(distionary::eval_cdf(marginal, at = y))
  u <- list()
  for (p in xnames) {
    u[[p]] <- interiorize_margin_cdf(distionary::eval_cdf(drivers$marginals[[p]], at = data[[p]]))
  }
  centre <- spec$centre %||% xnames[[which.max(vapply(xnames, function(p) {
    abs(stats::cor(u[[p]], v, method = "kendall"))
  }, numeric(1)))]]
  checkmate::assert_choice(centre, xnames)
  other <- setdiff(xnames, centre)
  if (length(other) == 0) other <- NULL
  cop_y_centre <- rvinecopulib::bicop(cbind(u[[centre]], v), family_set = family_set)
  cop_y_other <- NULL
  if (!is.null(other)) {
    if (is.null(drivers$copula)) {
      rlang::abort("The drivers model has no copula to put in the vine's first tree.")
    }
    # Tree 2 works with both variables conditioned on the centre.
    y_given_c <- rvinecopulib::hbicop(cbind(u[[centre]], v), 1, cop_y_centre)
    o_given_c <- h_drivers(drivers, u, given = centre)
    cop_y_other <- rvinecopulib::bicop(cbind(o_given_c, y_given_c), family_set = family_set)
  }
  new_joint(
    yname = yname, xnames = xnames, drivers = drivers,
    marginal = marginal, centre = centre, other = other,
    cop_y_centre = cop_y_centre, cop_y_other = cop_y_other,
    subclass = "joint_vine"
  )
}

#' Conditional distribution of one driver given the other, on the copula scale
#'
#' `P(U_other <= u_other | U_given = u_given)` under the drivers' copula,
#' respecting the column order the copula was fitted with.
#'
#' @param drivers A `"drivers"` object with two predictors.
#' @param u Named list of copula-scale values for both predictors.
#' @param given Name of the conditioning predictor.
#' @noRd
h_drivers <- function(drivers, u, given) {
  preds <- drivers$predictors
  uv <- cbind(u[[preds[1]]], u[[preds[2]]])
  rvinecopulib::hbicop(uv, match(given, preds), drivers$copula)
}

# Copula-scale values of the drivers in `newdata`, and of the other driver
# given the centre. A fixed clamp (not interiorize_margin_cdf(), whose bounds
# depend on the other values passed) keeps each row's answer independent of
# the rest.
vine_clamp <- function(p) pmin(pmax(as.numeric(p), 1e-12), 1 - 1e-12)
vine_driver_scores <- function(object, newdata) {
  u <- list()
  for (p in object$xnames) {
    u[[p]] <- vine_clamp(distionary::eval_cdf(object$drivers$marginals[[p]], at = newdata[[p]]))
  }
  list(
    centre = u[[object$centre]],
    other_given_centre = if (!is.null(object$other)) h_drivers(object$drivers, u, given = object$centre)
  )
}

# P(V <= v | drivers), paired row by row, with v = F_Y(y) on the copula scale.
vine_cond_cdf_v <- function(object, v, scores) {
  cdf <- rvinecopulib::hbicop(cbind(scores$centre, v), 1, object$cop_y_centre)
  if (!is.null(object$other)) {
    cdf <- rvinecopulib::hbicop(cbind(scores$other_given_centre, cdf), 1, object$cop_y_other)
  }
  cdf
}

#' @rdname joint_cond_survival
#' @export
joint_cond_survival.joint_vine <- function(object, at, newdata, ...) {
  n <- nrow(newdata)
  scores <- vine_driver_scores(object, newdata)
  v <- vine_clamp(distionary::eval_cdf(object$marginal, at = at))
  out <- matrix(NA_real_, nrow = n, ncol = length(at))
  for (j in seq_along(at)) {
    out[, j] <- 1 - vine_cond_cdf_v(object, rep(v[j], n), scores)
  }
  # Beyond the support of the marginal the survival is exactly 0 or 1.
  s_marg <- as.numeric(distionary::eval_survival(object$marginal, at = at))
  out[, s_marg <= 0] <- 0
  out[, s_marg >= 1] <- 1
  out
}

#' @rdname joint_pit
#' @export
joint_pit.joint_vine <- function(object, newdata, ...) {
  y <- newdata[[object$yname]]
  v <- as.numeric(distionary::eval_cdf(object$marginal, at = y))
  out <- vine_cond_cdf_v(object, vine_clamp(v), vine_driver_scores(object, newdata))
  out[v <= 0] <- 0
  out[v >= 1] <- 1
  out
}

#' @rdname joint_cond_quantile
#' @export
joint_cond_quantile.joint_vine <- function(object, p, newdata, ...) {
  n <- nrow(newdata)
  scores <- vine_driver_scores(object, newdata)
  out <- matrix(NA_real_, nrow = n, ncol = length(p))
  for (j in seq_along(p)) {
    # Undo the vine from the top: tree 2, then tree 1, then the marginal.
    w <- rep(vine_clamp(p[j]), n)
    if (!is.null(object$other)) {
      w <- rvinecopulib::hbicop(cbind(scores$other_given_centre, w), 1, object$cop_y_other,
        inverse = TRUE)
    }
    v <- rvinecopulib::hbicop(cbind(scores$centre, w), 1, object$cop_y_centre, inverse = TRUE)
    out[, j] <- graft_quantile(object$marginal, v)
  }
  out
}

#' @rdname joint_return_level
#' @export
joint_return_level.joint_vine <- function(object, return_periods, rate, ...) {
  p_exceed <- 1 / (rate * return_periods)
  out <- rep(NA_real_, length(return_periods))
  ok <- p_exceed < 1
  out[ok] <- graft_quantile(object$marginal, 1 - p_exceed[ok])
  out
}
