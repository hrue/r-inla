context("test 'tidy extractors for the plot methods'")

test_that("Prior curves match the closed-form prior densities", {
  set.seed(123)
  n <- 50
  dat <- data.frame(x = rnorm(n))
  dat$y <- 1 + 0.5 * dat$x + rnorm(n)
  hyper <- list(prec = list(prior = "loggamma", param = c(2, 1)))
  r <- inla(
    y ~ x,
    data = dat,
    control.fixed = list(mean = 0, prec = 0.01),
    control.family = list(hyper = hyper)
  )

  # Fixed effect, N(0, 1 / 0.01)
  fixed <- inla_tidy_marginals(r, "fixed", prior = TRUE)
  pr <- fixed[fixed$parameter == "x" & fixed$curve == "prior", ]
  expect_true(nrow(pr) > 0)
  expect_equal(pr$density, dnorm(pr$x, 0, sqrt(1 / 0.01)), tolerance = 1e-6)

  # Precision on the user scale, Gamma(2, 1)
  hyp <- inla_tidy_marginals(r, "hyper", prior = TRUE)
  pr <- hyp[hyp$curve == "prior", ]
  expect_true(nrow(pr) > 0)
  expect_equal(pr$density, dgamma(pr$x, 2, 1), tolerance = 1e-6)

  # Log precision on the internal scale
  hyp <- inla_tidy_marginals(r, "hyper", prior = TRUE, intern = TRUE)
  pr <- hyp[hyp$curve == "prior", ]
  expect_true(nrow(pr) > 0)
  expect_equal(
    pr$density,
    dgamma(exp(pr$x), 2, 1) * exp(pr$x),
    tolerance = 1e-6
  )
})
