truth <- joint_truth_two_process(two_process_dgp())

test_that("the truth answers the joint generics exactly", {
  nd <- data.frame(x = c(0.5, 2, 6))
  s <- joint_cond_survival(truth, at = c(1, 3), newdata = nd)
  expect_equal(s[, 2], tp_conditional_survival(two_process_dgp(), 3, nd$x))
  expect_equal(
    joint_return_level(truth, c(0.5, 10, 100), rate = 1),
    c(NA, tp_marginal_quantile(two_process_dgp(), c(0.1, 0.01)))
  )
  # Conditional quantiles invert the conditional survival.
  q <- joint_cond_quantile(truth, c(0.5, 0.99), nd)
  expect_equal(
    tp_conditional_survival(two_process_dgp(), q[, 2], nd$x),
    rep(0.01, 3), tolerance = 1e-6
  )
})

test_that("simulated data are calibrated under the truth", {
  set.seed(4)
  d <- truth$simulate(2000)
  cal <- eval_calibration(truth, d)
  expect_gt(cal$ks$ks_p_value, 0.01)
  expect_lt(cal$ks$ks_stat, 0.05)
  # Knowing the rainfall beats ignoring it.
  sk <- eval_quantile_skill(truth, d, taus = c(0.5, 0.9))
  expect_true(all(sk$skill_score > 0))
})

test_that("vine quantiles and PIT agree with its conditional survival", {
  set.seed(5)
  d <- truth$simulate(800)
  jm <- fit_joint(d, list(type = "vine"), "y", "x")
  nd <- d[1:6, ]
  q <- joint_cond_quantile(jm, c(0.3, 0.9), nd)
  # The marginal's body is empirical, with atoms of 1 / 800, so inverting
  # lands on a step: exact up to one atom.
  for (i in seq_len(nrow(nd))) {
    s <- joint_cond_survival(jm, at = q[i, ], newdata = nd[i, , drop = FALSE])
    expect_true(all(abs(as.numeric(s) - c(0.7, 0.1)) <= 1.01 / 800))
  }
  pit <- joint_pit(jm, nd)
  s_obs <- vapply(seq_len(nrow(nd)), function(i) {
    joint_cond_survival(jm, at = nd$y[i], newdata = nd[i, , drop = FALSE])[1, 1]
  }, numeric(1))
  expect_equal(pit, 1 - s_obs, tolerance = 1e-10)
})

test_that("a model compared with itself has no error", {
  ev <- eval_vs_truth(truth, truth, data.frame(x = c(1, 4)), at = c(2, 5),
    return_periods = c(10, 100))
  expect_setequal(ev$quantity, c("cond_survival", "return_level"))
  expect_true(all(abs(ev$log_ratio) < 1e-12))
})

test_that("DL models give PIT values and quantiles from their predictions", {
  set.seed(6)
  d <- truth$simulate(300)
  jm <- fit_joint(d, list(type = "dl", conditional = list(type = "llqr")), "y", "x")
  nd <- d[1:4, ]
  dsts <- joint_dl_predict(jm, nd)
  expect_equal(
    joint_pit(jm, nd),
    vapply(1:4, function(i) distionary::eval_cdf(dsts[[i]], at = nd$y[i]), numeric(1))
  )
  q <- joint_cond_quantile(jm, c(0.1, 0.5), nd, dsts = dsts)
  expect_equal(dim(q), c(4L, 2L))
  expect_true(all(q[, 2] >= q[, 1]))
})

test_that("observed peaks get Hazen return periods", {
  pts <- eval_return_level_points(c(3, 1, 2), n_years = 3)
  expect_equal(pts$return_level, c(3, 2, 1))
  expect_equal(pts$return_period, 3 / c(0.5, 1.5, 2.5))
})

test_that("support is the observed range or convex hull", {
  obs1 <- data.frame(a = c(1, 3, 2))
  expect_equal(eval_support(obs1, data.frame(a = c(0.5, 1, 2.5, 4)), "a"),
    c(FALSE, TRUE, TRUE, FALSE))
  obs2 <- data.frame(a = c(0, 2, 0, 2, 1), b = c(0, 0, 2, 2, 1))
  nd <- data.frame(a = c(1, 3, 0, 1, -0.1), b = c(1, 1, 0, 2, 1))
  expect_equal(eval_support(obs2, nd, c("a", "b")), c(TRUE, FALSE, TRUE, TRUE, FALSE))
})
