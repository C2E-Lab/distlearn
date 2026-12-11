#' Evaluate a joint model
#'
#' Diagnostics that work for any joint model, because they only use the
#' generics every model implements:
#'
#' * [eval_calibration()]: probability integral transform (PIT) values and a
#'   Kolmogorov-Smirnov statistic against the uniform distribution.
#' * [eval_quantile_skill()]: quantile (pinball) scores against an
#'   unconditional reference.
#' * [eval_return_level_points()]: the observed peaks on a return-period axis,
#'   to plot beside each model's return levels.
#' * [eval_support()]: whether query points lie inside the observed drivers.
#' * [eval_vs_truth()]: errors against a known [joint_truth()].
#'
#' @name eval
NULL

#' Calibration of a joint model
#'
#' The PIT values `F(y_i | x_i)` from [joint_pit()], with their empirical
#' probabilities for a P-P plot, and the Kolmogorov-Smirnov distance of the
#' PIT values from the uniform distribution. In-sample, a flexible model looks
#' better calibrated than it is.
#'
#' @param model A `"joint"` model.
#' @param data Data frame with the response and predictor columns.
#' @param ... Passed to [joint_pit()] (e.g. `dsts` for DL models).
#' @returns A list with `pp` (a tibble with `p_model`, the PIT value, and
#'   `p_empirical`, its plotting position) and `ks` (a one-row tibble with
#'   `ks_stat` and `ks_p_value`).
#' @export
eval_calibration <- function(model, data, ...) {
  pit <- joint_pit(model, data, ...)
  pit <- pit[is.finite(pit)]
  pp <- tibble::tibble(p_model = sort(pit), p_empirical = (seq_along(pit) - 0.5) / length(pit))
  ks <- suppressWarnings(stats::ks.test(pit, "punif"))
  list(
    pp = pp,
    ks = tibble::tibble(ks_stat = unname(ks$statistic), ks_p_value = ks$p.value, n = length(pit))
  )
}

#' Quantile skill of a joint model
#'
#' Mean pinball loss of the model's conditional quantiles at each level `tau`,
#' against that of a reference that ignores the drivers: the empirical
#' quantiles of the response. Skill is `1 - loss_model / loss_reference`, so 0
#' means no better than ignoring the drivers and 1 is perfect.
#'
#' @inheritParams eval_calibration
#' @param taus Quantile levels.
#' @param ... Passed to [joint_cond_quantile()].
#' @returns A tibble with `tau`, `qscore_model`, `qscore_null` and
#'   `skill_score`.
#' @export
eval_quantile_skill <- function(model, data, taus = 1:99 / 100, ...) {
  y <- data[[model$yname]]
  q_model <- joint_cond_quantile(model, taus, data, ...)
  q_null <- stats::quantile(y, taus, type = 1, names = FALSE)
  pinball <- function(q, tau) mean((y - q) * (tau - (y < q)), na.rm = TRUE)
  score_model <- vapply(seq_along(taus), function(j) pinball(q_model[, j], taus[j]), numeric(1))
  score_null <- vapply(seq_along(taus), function(j) pinball(q_null[j], taus[j]), numeric(1))
  tibble::tibble(
    tau = taus, qscore_model = score_model, qscore_null = score_null,
    skill_score = 1 - score_model / score_null
  )
}

#' Observed peaks on a return-period axis
#'
#' The `k`-th largest of `n` peaks over `n_years` years is exceeded about
#' `k - 0.5` times in that record (Hazen plotting position), so it is plotted
#' at return period `n_years / (k - 0.5)`.
#'
#' @param y Observed peaks.
#' @param n_years Length of the record in years.
#' @returns A tibble with `return_period` and `return_level`, largest first.
#' @examples
#' eval_return_level_points(c(3, 1, 2), n_years = 3)
#' @export
eval_return_level_points <- function(y, n_years) {
  y <- sort(y[is.finite(y)], decreasing = TRUE)
  tibble::tibble(return_period = n_years / (seq_along(y) - 0.5), return_level = y)
}

#' Which query points lie inside the observed drivers
#'
#' A distributional learning model has little to go on outside the drivers it
#' was trained on. This flags query points inside the observed range (one
#' predictor) or the convex hull of the observed points (two predictors).
#'
#' @param data Data frame of observed drivers.
#' @param newdata Data frame of query points.
#' @param xnames Predictor names (one or two).
#' @returns A logical vector, one per row of `newdata`.
#' @examples
#' obs <- data.frame(a = c(0, 1, 0, 1), b = c(0, 0, 1, 1))
#' eval_support(obs, data.frame(a = c(0.5, 2), b = c(0.5, 0.5)), c("a", "b"))
#' @export
eval_support <- function(data, newdata, xnames) {
  checkmate::assert_character(xnames, min.len = 1, max.len = 2)
  if (length(xnames) == 1) {
    r <- range(data[[xnames]], na.rm = TRUE)
    x <- newdata[[xnames]]
    return(x >= r[1] & x <= r[2])
  }
  pts <- stats::na.omit(as.matrix(data[xnames]))
  hull <- pts[grDevices::chull(pts), , drop = FALSE]
  point_in_polygon(newdata[[xnames[1]]], newdata[[xnames[2]]], hull[, 1], hull[, 2])
}

# Ray casting, with points on the boundary counted as inside.
point_in_polygon <- function(x, y, px, py) {
  n <- length(px)
  inside <- rep(FALSE, length(x))
  on_edge <- rep(FALSE, length(x))
  j <- n
  for (i in seq_len(n)) {
    xi <- px[i]; yi <- py[i]; xj <- px[j]; yj <- py[j]
    crosses <- ((yi > y) != (yj > y)) &
      (x < (xj - xi) * (y - yi) / (yj - yi) + xi)
    inside <- xor(inside, crosses)
    cross_prod <- (xj - xi) * (y - yi) - (yj - yi) * (x - xi)
    within <- x >= min(xi, xj) & x <= max(xi, xj) & y >= min(yi, yj) & y <= max(yi, yj)
    on_edge <- on_edge | (abs(cross_prod) < 1e-12 & within)
    j <- i
  }
  inside | on_edge
}

#' Compare a joint model with a known truth
#'
#' @param model A `"joint"` model.
#' @param truth A [joint_truth()].
#' @param newdata Driver values at which to compare the conditionals.
#' @param at Response values at which to compare conditional survival.
#' @param return_periods Return periods at which to compare the marginals.
#' @param rate Observations of the response per year.
#' @returns A tibble with `quantity` (`"cond_survival"` or `"return_level"`),
#'   `row` (the row of `newdata`) and `at` for conditional survival,
#'   `return_period` for return levels, `est`, `truth`, and `log_ratio`
#'   (`log2(est / truth)`).
#' @examples
#' truth <- joint_truth_two_process(two_process_dgp())
#' set.seed(1)
#' d <- truth$simulate(300)
#' jm <- fit_joint(d, list(type = "vine"), "y", "x")
#' eval_vs_truth(jm, truth, data.frame(x = c(1, 3)), at = c(2, 5),
#'   return_periods = c(10, 100))
#' @export
eval_vs_truth <- function(model, truth, newdata, at, return_periods, rate = 1) {
  checkmate::assert_class(truth, "joint_truth")
  n <- nrow(newdata)
  s_est <- joint_cond_survival(model, at, newdata)
  s_true <- joint_cond_survival(truth, at, newdata)
  cond <- tibble::tibble(
    quantity = "cond_survival",
    row = rep(seq_len(n), times = length(at)),
    at = rep(at, each = n),
    return_period = NA_real_,
    est = as.numeric(s_est),
    truth = as.numeric(s_true)
  )
  rl <- tibble::tibble(
    quantity = "return_level", row = NA_integer_, at = NA_real_,
    return_period = return_periods,
    est = joint_return_level(model, return_periods, rate),
    truth = joint_return_level(truth, return_periods, rate)
  )
  out <- dplyr::bind_rows(cond, rl)
  out$log_ratio <- log2(out$est / out$truth)
  out
}
