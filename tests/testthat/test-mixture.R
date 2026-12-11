test_that("mixture return levels solve the averaged survival exactly", {
  dsts <- list(distionary::dst_exp(1), distionary::dst_exp(0.5))
  rate <- 4
  rps <- c(0.1, 2, 10, 100)
  z <- mixture_return_levels(dsts, rps, rate)
  expect_true(is.na(z[1]))
  s <- function(x) (exp(-x) + exp(-0.5 * x)) / 2
  expect_equal(rate * s(z[-1]), 1 / rps[-1], tolerance = 1e-8)
})

test_that("levels a heavy-tailed mixture never reaches come back as Inf", {
  # One component whose survival barely decays keeps the mixture's exceedance
  # rate above 1 / T everywhere; the old grid inversion returned the grid end.
  dsts <- list(distionary::dst_unif(0, 5), distionary::dst_gp(1, 50))
  z <- mixture_return_levels(dsts, c(1.5, 100), rate = 1)
  expect_true(is.finite(z[1]))
  expect_equal(z[2], Inf)
})
