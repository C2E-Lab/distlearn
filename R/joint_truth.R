#' A known data-generating process as a joint model
#'
#' Wraps a process whose conditional and marginal distributions are known
#' exactly so that it answers the same generics as a fitted model
#' ([joint_cond_survival()], [joint_return_level()], [joint_drivers_density()],
#' [joint_pit()], [joint_cond_quantile()]). Queries, plots and [eval_vs_truth()]
#' then treat the truth and the estimates alike, which is what a simulation
#' study needs.
#'
#' @param yname,xnames Response and predictor names used in `newdata`.
#' @param cond_survival `function(y, newdata)`: `P(Y > y_i | X = x_i)`, with
#'   `y` paired row by row with `newdata`.
#' @param marginal_quantile `function(s)`: the level exceeded with probability
#'   `s` by one observation of `Y`.
#' @param drivers_density `function(newdata, given = NULL)`: the density of
#'   the drivers (conditional on the `given` one, as in
#'   [eval_drivers_density()]).
#' @param simulate Optional `function(n)` returning a data frame of `n`
#'   observations with columns `yname` and `xnames`.
#' @param label Optional description, printed.
#' @returns An object of class `c("joint_truth", "joint")`.
#' @seealso [joint_truth_two_process()]
#' @export
joint_truth <- function(yname, xnames, cond_survival, marginal_quantile, drivers_density,
                        simulate = NULL, label = NULL) {
  checkmate::assert_function(cond_survival)
  checkmate::assert_function(marginal_quantile)
  checkmate::assert_function(drivers_density)
  structure(
    list(
      yname = yname, xnames = xnames,
      cond_survival = cond_survival, marginal_quantile = marginal_quantile,
      drivers_density = drivers_density, simulate = simulate, label = label
    ),
    class = c("joint_truth", "joint")
  )
}

#' The two-driver process of [two_process_dgp()] as a joint model
#'
#' @param dgp A [two_process_dgp()].
#' @param yname,xname Column names for the peak and the rainfall.
#' @returns A [joint_truth()]. Its `simulate(n)` draws `n` annual peaks.
#' @examples
#' truth <- joint_truth_two_process(two_process_dgp())
#' joint_return_level(truth, c(10, 100), rate = 1)
#' @export
joint_truth_two_process <- function(dgp, yname = "y", xname = "x") {
  checkmate::assert_class(dgp, "two_process_dgp")
  joint_truth(
    yname = yname, xnames = xname,
    cond_survival = function(y, newdata) tp_conditional_survival(dgp, y, newdata[[xname]]),
    marginal_quantile = function(s) tp_marginal_quantile(dgp, s),
    drivers_density = function(newdata, given = NULL) {
      gpd_density(newdata[[xname]], dgp$scale_x, dgp$shape_x)
    },
    simulate = function(n) {
      s <- tp_simulate(dgp, n)
      stats::setNames(data.frame(s$x, s$y), c(xname, yname))
    },
    label = "two_process_dgp()"
  )
}

#' @export
print.joint_truth <- function(x, ...) {
  cat(sprintf(
    "Known joint distribution of %s given %s%s\n",
    x$yname, paste(x$xnames, collapse = " + "),
    if (is.null(x$label)) "" else paste0(": ", x$label)
  ))
  invisible(x)
}

#' @rdname joint_cond_survival
#' @export
joint_cond_survival.joint_truth <- function(object, at, newdata, ...) {
  n <- nrow(newdata)
  vapply(at, function(y) object$cond_survival(rep(y, n), newdata), numeric(n)) |>
    matrix(nrow = n, ncol = length(at))
}

#' @rdname joint_return_level
#' @export
joint_return_level.joint_truth <- function(object, return_periods, rate, ...) {
  p_exceed <- 1 / (rate * return_periods)
  out <- rep(NA_real_, length(return_periods))
  ok <- p_exceed < 1
  out[ok] <- object$marginal_quantile(p_exceed[ok])
  out
}

#' @export
joint_drivers_density.joint_truth <- function(object, newdata, given = NULL) {
  object$drivers_density(newdata, given = given)
}

#' @rdname joint_pit
#' @export
joint_pit.joint_truth <- function(object, newdata, ...) {
  1 - object$cond_survival(newdata[[object$yname]], newdata)
}

#' @rdname joint_cond_quantile
#' @param bisect_steps For `"joint_truth"`, bisection steps (on `log y`) per
#'   quantile; the truth only supplies a survival function.
#' @export
joint_cond_quantile.joint_truth <- function(object, p, newdata, ..., bisect_steps = 80L) {
  n <- nrow(newdata)
  out <- matrix(NA_real_, nrow = n, ncol = length(p))
  for (j in seq_along(p)) {
    lo <- rep(-30, n)
    hi <- rep(40, n)
    for (k in seq_len(bisect_steps)) {
      mid <- (lo + hi) / 2
      above <- object$cond_survival(exp(mid), newdata) > 1 - p[j]
      lo[above] <- mid[above]
      hi[!above] <- mid[!above]
    }
    out[, j] <- exp((lo + hi) / 2)
  }
  out
}
