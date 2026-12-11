#' Return levels of an equal-weight mixture of distributions
#'
#' The marginal runoff distribution implied by a distributional learning model
#' is the average of its predictive distributions over the observed peaks (the
#' law of total probability). Its survival function is therefore the average
#' of the component survival functions. Each level is bracketed on a grid and
#' then refined by bisection, without building a mixture object (see the note
#' on [distplyr::mix()] below). The result is the smallest level whose
#' exceedance rate is at most `1 / T`, to within `hi / (n_grid * 2^bisect_steps)`.
#'
#' A level the mixture does not reach below `max_level` is returned as `Inf`.
#' That happens when a few components have very heavy tails: their survival
#' keeps the mixture's exceedance rate above `1 / T` far beyond the data.
#'
#' `distplyr::mix()` gives the same answer, but building a mixture of `k`
#' grafted distributions costs time quadratic in `k` (about 30 s for 40), too
#' slow for one component per peak.
#'
#' @param dsts List of distributions (null distributions are ignored).
#' @param return_periods Return periods in years.
#' @param rate Peaks per year.
#' @param n_grid Grid size for bracketing.
#' @param bisect_steps Bisection steps after bracketing.
#' @param max_level Largest level searched.
#' @returns Numeric vector of return levels (`NA` where `rate * T <= 1`).
#' @export
mixture_return_levels <- function(dsts, return_periods, rate, n_grid = 2000L,
                                  bisect_steps = 30L, max_level = 1e6) {
  keep <- vapply(dsts, function(d) !identical(distionary::pretty_name(d), "Null"), logical(1))
  dsts <- dsts[keep]
  p_exceed <- 1 / (rate * return_periods)
  out <- rep(NA_real_, length(return_periods))
  ok <- p_exceed < 1
  if (!any(ok) || length(dsts) == 0) {
    return(out)
  }
  surv_mix <- function(z) {
    Reduce(`+`, lapply(dsts, function(d) as.numeric(distionary::eval_survival(d, at = z)))) / length(dsts)
  }
  hi <- 1
  target <- min(p_exceed[ok])
  while (surv_mix(hi) > target && hi < max_level) {
    hi <- hi * 2
  }
  zs <- seq(0, hi, length.out = n_grid)
  s <- surv_mix(zs)
  p <- p_exceed[ok]
  i <- vapply(p, function(pp) which(s <= pp)[1], integer(1))
  res <- rep(Inf, length(p))
  res[!is.na(i) & i == 1L] <- zs[1]
  # Bisect every bracketed level at once: one survival evaluation per step.
  b <- which(!is.na(i) & i > 1L)
  if (length(b) > 0) {
    lo <- zs[i[b] - 1L]
    up <- zs[i[b]]
    for (step in seq_len(bisect_steps)) {
      mid <- (lo + up) / 2
      below <- surv_mix(mid) <= p[b]
      up[below] <- mid[below]
      lo[!below] <- mid[!below]
    }
    res[b] <- up
  }
  out[ok] <- res
  out
}
