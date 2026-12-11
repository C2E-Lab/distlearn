#' Apply the configured tail treatment to predictive distributions
#'
#' With `tail: type: gp`, a generalized Pareto tail is grafted onto each step
#' distribution (see [fit_and_graft_gp()]), so that exceedance probabilities
#' beyond the largest training value are not forced to zero. Null or
#' non-finite distributions, and grafts that fail, are passed through as null
#' distributions.
#'
#' @param dsts List of predictive distributions.
#' @param tail The `tail` block of a model specification: `type` (`"gp"` or
#'   `"none"`), `adaptive_threshold` and `method` (see [fit_and_graft_gp()]).
#' @returns A list of distributions the same length as `dsts`.
#' @export
dl_apply_tail <- function(dsts, tail) {
  if (identical(tail$type, "none")) {
    return(dsts)
  }
  lapply(dsts, function(d) {
    if (!identical(distionary::pretty_name(d), "Finite")) {
      return(distionary::dst_null())
    }
    tryCatch(
      suppressWarnings(fit_and_graft_gp(d,
        adaptive_threshold = tail$adaptive_threshold, method = tail$method %||% "ml")),
      error = function(e) distionary::dst_null()
    )
  })
}

#' Fit and graft a generalized Pareto tail onto an empirical distribution
#'
#' Above a threshold `u`, the empirical distribution is replaced by a
#' generalized Pareto distribution starting at `u`, fitted to the outcomes
#' strictly above `u`. How it is fitted depends on what the outcomes are:
#'
#' * `method = "ml"`: the outcomes are a **weighted sample** (e.g. the
#'   observations a quantile regression forest puts weight on). Weighted
#'   maximum likelihood, [fit_gpd_weighted()], each excess weighted by its
#'   probability.
#' * `method = "quantiles"`: the outcomes are **quantiles at known levels**
#'   (e.g. the knots of local linear quantile regression). Least-squares
#'   quantile matching, [fit_gpd_quantiles()], with each outcome (and `u`)
#'   at its midpoint level `F(x-) + p / 2`. Maximum likelihood would treat
#'   evenly spaced knots as a sample and bias the shape low. The GP is then
#'   exact on knots that are exact GP quantiles; the graft attaches it with
#'   mass `1 - F(u)`, half an atom less than its fit assumed, which shifts
#'   the tail's probabilities by that much (0.5% for 100 knots).
#'
#' Either way the shape is limited to `shape_bounds`: distributional learning
#' predictions often carry little information in their upper tails, and an
#' unconstrained fit then returns shapes below -1, where the likelihood has no
#' maximum.
#'
#' @param dst An empirical distribution: the object returned by
#'   `distionary::dst_empirical()`.
#' @param adaptive_threshold Number between 0 and 1. The threshold `u` is the
#'   smaller of the `adaptive_threshold` quantile of `dst` (with its weights)
#'   and the same quantile of its outcomes as if all weights were equal. (This
#'   prevents situations where the empirical tail is dominated by a few
#'   outcomes.)
#' @param method `"ml"` or `"quantiles"`; see above.
#' @param shape_bounds Search range for the GP shape.
#'
#' @returns A distionary distribution with the GP grafted on, carrying the tail
#'   parameters in attribute `gp_tail` (`of`, `location`, `scale`, `shape`).
#'   Errors if fewer than two outcomes lie above `u`.
#' @export
fit_and_graft_gp <- function(dst, adaptive_threshold, method = c("ml", "quantiles"),
                             shape_bounds = c(-0.45, 1)) {
  checkmate::assert_class(dst, "dst")
  checkmate::assert_number(adaptive_threshold, lower = 0, upper = 1)
  checkmate::assert_true(distionary::pretty_name(dst) == "Finite")
  method <- rlang::arg_match(method)
  parms <- distionary::parameters(dst)
  x <- parms$outcomes
  p <- parms$probs
  u <- unname(min(
    distionary::eval_quantile(dst, at = adaptive_threshold),
    stats::quantile(x, adaptive_threshold)
  ))
  above <- x > u
  fit <- if (method == "ml") {
    fit_gpd_weighted(x[above] - u, p[above], shape_bounds = shape_bounds)
  } else {
    # Every outcome sits at its midpoint level, u included when it is an
    # outcome (it usually is), so exceedance probabilities are measured from
    # u's own level. Measuring them from F(u) instead, which counts all of
    # u's atom as below it, biases the shape by half an atom.
    level <- cumsum(p) - p / 2
    i_u <- match(u, x)
    level_u <- if (is.na(i_u)) sum(p[x <= u]) else level[i_u]
    fit_gpd_quantiles(x[above] - u, (1 - level[above]) / (1 - level_u),
      shape_bounds = shape_bounds)
  }
  if (!is.finite(fit$shape) || !is.finite(fit$scale)) {
    rlang::abort("Too few outcomes above the threshold to fit a GP tail.")
  }
  # shift(), not `+`: the arithmetic operators for distributions are only
  # registered once distplyr is loaded, which `::` does on first use.
  tail <- distplyr::shift(distionary::dst_gp(fit$scale, fit$shape), u)
  res <- distplyr::graft_right(dst, of = u, tail_absolute = tail)
  attr(res, "gp_tail") <- list(of = u, location = u, scale = fit$scale, shape = fit$shape)
  res
}
