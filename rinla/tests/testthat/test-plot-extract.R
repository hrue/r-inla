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

test_that("Random effects map to the right replicate and group", {
  set.seed(1)
  n_id <- 4
  n_rep <- 2
  n_group <- 3
  u <- array(rnorm(n_id * n_rep * n_group), c(n_id, n_rep, n_group))
  dat <- expand.grid(id = 1:n_id, r = 1:n_rep, g = 1:n_group, k = 1:5)
  dat$y <- u[cbind(dat$id, dat$r, dat$g)] + rnorm(nrow(dat), sd = 0.05)
  r <- inla(
    y ~ -1 + f(id, model = "iid", replicate = r, group = g),
    data = dat
  )

  re <- inla_tidy_random(r, "id")
  expect_equal(nrow(re), n_id * n_rep * n_group)
  expect_equal(
    sort(unique(paste(re$ID, re$replicate, re$group))),
    sort(unique(paste(dat$id, dat$r, dat$g)))
  )

  # A wrong mapping pairs each estimate with an unrelated effect
  truth <- u[cbind(re$ID, re$replicate, re$group)]
  expect_true(cor(truth, re$mean) > 0.99)
  expect_true(all(re$lower < re$mean & re$mean < re$upper))
})

test_that("PIT is modified for discrete likelihoods only", {
  set.seed(4)
  n <- 60
  x <- rnorm(n)
  y <- cbind(
    c(rpois(n, exp(1 + 0.5 * x)), rep(NA, n)),
    c(rep(NA, n), 2 + x + rnorm(n))
  )
  dat <- list(y = y, xx = c(x, x), mu = rep(1:2, each = n))
  r <- inla(
    y ~ 0 + factor(mu) + xx,
    data = dat,
    family = c("poisson", "gaussian"),
    control.compute = list(cpo = TRUE)
  )

  cp <- inla_tidy_cpo(r)
  pois <- cp$index[cp$family == "poisson[1]"]
  gaus <- cp$index[cp$family == "gaussian[2]"]
  expect_equal(sort(pois), 1:n)
  expect_equal(sort(gaus), n + 1:n)
  expect_equal(
    cp$pit[match(pois, cp$index)],
    r$cpo$pit[pois] - 0.5 * r$cpo$cpo[pois]
  )
  expect_equal(cp$pit[match(gaus, cp$index)], r$cpo$pit[gaus])
  expect_equal(cp$failure, r$cpo$failure[cp$index] > 0)
})

test_that("Observed responses are on the scale of the fitted values", {
  set.seed(5)
  n <- 100
  x <- rnorm(n)
  e <- runif(n, 1, 10)
  y <- rpois(n, e * exp(0.5 + 0.3 * x))
  y[1:5] <- NA
  r <- inla(
    y ~ x,
    family = "poisson",
    E = e,
    data = data.frame(y = y, x = x, e = e),
    control.predictor = list(compute = TRUE)
  )

  ob <- inla_tidy_observed(r)
  expect_equal(ob$index, 6:n)
  expect_equal(ob$observed, y[6:n] / e[6:n])
  expect_equal(ob$mean, r$summary.fitted.values$mean[6:n])
})
