# Known truth: a Gaussian copula with gamma drivers and an exponential response.
sim_gauss <- function(n, R, seed = 1) {
  set.seed(seed)
  z <- matrix(stats::rnorm(n * ncol(R)), n) %*% chol(R)
  u <- stats::pnorm(z)
  d <- data.frame(y = stats::qexp(u[, 1]))
  if (ncol(R) >= 2) d$x1 <- stats::qgamma(u[, 2], 2)
  if (ncol(R) >= 3) d$x2 <- stats::qgamma(u[, 3], 3)
  d
}

test_that("one predictor: conditional survival matches the Gaussian copula truth", {
  rho <- 0.7
  d <- sim_gauss(3000, matrix(c(1, rho, rho, 1), 2))
  spec <- list(type = "vine", family_set = "gaussian")
  jm <- fit_joint(d, spec, "y", "x1")
  expect_s3_class(jm, c("joint_vine", "joint"))
  expect_equal(as.numeric(jm$cop_y_centre$parameters), rho, tolerance = 0.05)
  x0 <- c(0.5, 2, 6)
  at <- c(0.5, 1, 3)
  s <- joint_cond_survival(jm, at = at, newdata = data.frame(x1 = x0))
  expect_equal(dim(s), c(3L, 3L))
  truth <- outer(x0, at, function(x, y) {
    zx <- stats::qnorm(stats::pgamma(x, 2))
    zy <- stats::qnorm(stats::pexp(y))
    stats::pnorm((zy - rho * zx) / sqrt(1 - rho^2), lower.tail = FALSE)
  })
  expect_equal(s, truth, tolerance = 0.05)
})

test_that("two predictors: the vine keeps the drivers model and is self-consistent", {
  R <- matrix(c(1, 0.6, 0.4, 0.6, 1, 0.3, 0.4, 0.3, 1), 3)
  d <- sim_gauss(3000, R, seed = 2)
  spec <- list(type = "vine")
  jm <- fit_joint(d, spec, "y", c("x1", "x2"))
  expect_identical(jm$centre, "x1") # the stronger dependence
  expect_false(is.null(jm$cop_y_other))
  nd <- d[1:5, c("x1", "x2")]
  expect_equal(joint_drivers_density(jm, nd), eval_drivers_density(fit_drivers(d, c("x1", "x2")), nd))
  at <- c(0.2, 1, 2, 4)
  s <- joint_cond_survival(jm, at = at, newdata = d[c("x1", "x2")])
  expect_true(all(s >= 0 & s <= 1))
  expect_true(all(apply(s, 1, function(r) all(diff(r) <= 0))))
  # Law of total probability: averaging the conditionals over the observed
  # drivers gives back the marginal.
  expect_equal(colMeans(s), as.numeric(distionary::eval_survival(jm$marginal, at = at)),
    tolerance = 0.03)
})

test_that("the vine's return levels are its marginal's quantiles", {
  d <- sim_gauss(1000, matrix(c(1, 0.5, 0.5, 1), 2), seed = 3)
  jm <- fit_joint(d, list(type = "vine"), "y", "x1")
  z <- joint_return_level(jm, c(0.1, 2, 10), rate = 3)
  expect_true(is.na(z[1]))
  expect_equal(
    z[-1],
    as.numeric(distionary::eval_quantile(jm$marginal, at = 1 - 1 / (3 * c(2, 10))))
  )
})
