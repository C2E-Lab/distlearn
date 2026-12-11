make_data <- function(n = 150, seed = 1) {
  set.seed(seed)
  rain <- stats::rgamma(n, shape = 2, rate = 1)
  melt <- stats::rgamma(n, shape = 1.5, rate = 2)
  data.frame(rain = rain, melt = melt, runoff = rain + melt + stats::rexp(n))
}

fit_llqr <- function(d = make_data()) {
  spec <- list(type = "dl", conditional = list(type = "llqr"))
  fit_joint(d, spec, yname = "runoff", xnames = "rain")
}

test_that("a DL joint model carries its pieces and shares fit_drivers()", {
  d <- make_data()
  jm <- fit_llqr(d)
  expect_s3_class(jm, c("joint_dl", "joint"))
  expect_s3_class(jm$conditional, "dl_llqr")
  expect_identical(jm$xnames, "rain")
  expect_equal(jm$tail, list(type = "gp", adaptive_threshold = 0.5, method = "quantiles"))
  drv <- fit_drivers(d, "rain")
  nd <- data.frame(rain = c(0.5, 2, 5))
  expect_equal(joint_drivers_density(jm, nd), eval_drivers_density(drv, nd))
})

test_that("conditional survival is a row-per-x matrix matching the predictions", {
  jm <- fit_llqr()
  nd <- data.frame(rain = c(0.5, 2, 5))
  at <- c(1, 3, 6, 10)
  s <- joint_cond_survival(jm, at = at, newdata = nd)
  expect_equal(dim(s), c(3L, 4L))
  expect_true(all(s >= 0 & s <= 1))
  expect_true(all(apply(s, 1, function(r) all(diff(r) <= 0))))
  dsts <- joint_dl_predict(jm, nd)
  for (i in seq_len(nrow(nd))) {
    expect_equal(s[i, ], distionary::eval_survival(dsts[[i]], at = at))
  }
  # One evaluation point still gives a matrix.
  expect_equal(dim(joint_cond_survival(jm, at = 3, newdata = nd)), c(3L, 1L))
})

test_that("return levels increase with T and reuse precomputed predictions", {
  jm <- fit_llqr()
  rps <- c(0.2, 2, 10, 50)
  rate <- 3
  z <- joint_return_level(jm, rps, rate)
  expect_true(is.na(z[1]))
  expect_true(all(diff(z[-1]) > 0))
  dsts <- joint_dl_predict(jm)
  expect_equal(joint_return_level(jm, rps, rate, dsts = dsts), z)
})

test_that("event probabilities line up with conditional survival", {
  jm <- fit_llqr()
  grid <- query_grid(make_data(), "rain", n = 5)
  lv <- data.frame(return_period = c(2, 10), return_level = c(4, 7))
  ev <- query_event_probability(jm, grid, lv)
  s <- joint_cond_survival(jm, at = lv$return_level, newdata = grid)
  expect_equal(nrow(ev), nrow(grid) * 2)
  expect_equal(ev$p_event[ev$return_period == 2], s[, 1])
  expect_equal(ev$p_event[ev$return_period == 10], s[, 2])
  lk <- query_likeliest(ev, jm, "rain")
  expect_equal(
    lk$f_prior[lk$return_period == 2],
    joint_drivers_density(jm, grid)
  )
})

test_that("two-predictor DL models work end to end", {
  d <- make_data()
  spec <- list(type = "dl", conditional = list(type = "rqforest", args = list(ntree = 50)))
  set.seed(2)
  jm <- fit_joint(d, spec, yname = "runoff", xnames = c("rain", "melt"))
  expect_s3_class(jm$drivers$copula, "bicop_dist")
  grid <- query_grid(d, c("rain", "melt"), n = 4)
  lv <- data.frame(return_period = 5, return_level = 5)
  ev <- query_event_probability(jm, grid, lv)
  lk <- query_likeliest(ev, jm, "rain")
  expect_true(all(c("f_given_event", "f_given_event_cond") %in% names(lk)))
})
