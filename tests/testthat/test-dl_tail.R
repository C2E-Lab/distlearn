test_that("the grafted tail starts at the threshold with a bounded shape", {
  set.seed(1)
  # A short upper tail, where an unconstrained fit runs past shape -1.
  dst <- distionary::dst_empirical(stats::runif(100))
  g <- fit_and_graft_gp(dst, adaptive_threshold = 0.5)
  tail <- attr(g, "gp_tail")
  expect_equal(tail$of, tail$location)
  expect_gte(tail$shape, -0.45)
  expect_lte(tail$shape, 1)
  # Below the threshold the body is untouched.
  expect_equal(
    distionary::eval_cdf(g, at = tail$of - 0.1),
    distionary::eval_cdf(dst, at = tail$of - 0.1)
  )
})

test_that("failed grafts become null distributions in dl_apply_tail()", {
  dst <- distionary::dst_empirical(c(1, 2))
  out <- dl_apply_tail(list(dst), list(type = "gp", adaptive_threshold = 0.5))
  expect_identical(distionary::pretty_name(out[[1]]), "Null")
})

test_that("quantile matching recovers the shape from exact quantile knots", {
  # llqr-style prediction: 100 knots at the midpoint levels of a known GP.
  levels <- (seq_len(100) - 0.5) / 100
  knots <- gpd_quantile_upper(1 - levels, scale = 1, shape = 0.25)
  dst <- distionary::dst_empirical(knots)
  qm <- attr(fit_and_graft_gp(dst, 0.5, method = "quantiles"), "gp_tail")
  ml <- attr(fit_and_graft_gp(dst, 0.5, method = "ml"), "gp_tail")
  expect_equal(qm$shape, 0.25, tolerance = 1e-3)
  # Above the median of a GP, excesses are again GP with the same shape and
  # scale 1 + shape * median.
  expect_equal(qm$scale, 1 + 0.25 * qm$of, tolerance = 1e-3)
  # Maximum likelihood treats the knots as a sample and is biased low.
  expect_lt(ml$shape, 0.22)
})

test_that("fit_gpd_quantiles() is exact on GP quantiles", {
  s <- 1 - (seq_len(30) - 0.5) / 30
  for (xi in c(-0.3, 0, 0.4)) {
    f <- fit_gpd_quantiles(gpd_quantile_upper(s, scale = 2, shape = xi), s)
    expect_equal(f$shape, xi, tolerance = 1e-3)
    expect_equal(f$scale, 2, tolerance = 1e-3)
  }
  expect_true(is.na(fit_gpd_quantiles(1, 0.5)$shape))
})

test_that("closed-form graft quantiles match distionary's", {
  set.seed(7)
  for (method in c("ml", "quantiles")) {
    g <- fit_and_graft_gp(distionary::dst_empirical(stats::rexp(100)), 0.5, method = method)
    p <- c(0.01, 0.3, 0.5, 0.51, 0.9, 0.999)
    expect_equal(graft_quantile(g, p), as.numeric(distionary::eval_quantile(g, at = p)))
  }
  # Anything that is not a graft falls through.
  e <- distionary::dst_empirical(1:10)
  expect_equal(graft_quantile(e, 0.35), as.numeric(distionary::eval_quantile(e, at = 0.35)))
})
