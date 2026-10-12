test_that(".truncated_pareto_moments() matches numerical integration", {
  tau <- 50
  for (alpha in c(0.5, 1, 1.5, 2, 3)) {
    dens <- function(x) alpha * x^(-alpha - 1) / (1 - tau^-alpha)
    m1 <- integrate(function(x) x * dens(x), 1, tau)$value
    m2 <- integrate(function(x) x^2 * dens(x), 1, tau)$value
    moments <- .truncated_pareto_moments(alpha, log(tau))
    expect_equal(moments$mean, m1, tolerance = 1e-6)
    expect_equal(moments$var, m2 - m1^2, tolerance = 1e-6)
  }

  moments <- .truncated_pareto_moments(3, log(1e12))
  expect_equal(moments$mean, 3 / 2)
  expect_equal(moments$var, 3 / 4)
})

test_that(".truncated_gpd_moments() tends to the exponential tail as k -> 0", {
  exponential <- .truncated_exponential_moments(1, 0, Inf)
  for (k in c(-2e-3, 2e-3)) {
    moments <- .truncated_gpd_moments(k, 1, 0, Inf, 1e6)
    expect_equal(moments$mean, exponential$mean, tolerance = 0.01)
    expect_equal(moments$var, exponential$var, tolerance = 0.01)
  }

  exponential <- .truncated_exponential_moments(1, 0, 3)
  moments <- .truncated_gpd_moments(2e-3, 1, 0, 3, 1e6)
  expect_equal(moments$mean, exponential$mean, tolerance = 0.01)
  expect_equal(moments$var, exponential$var, tolerance = 0.01)
})

test_that(".truncated_gpd_moments() truncates a bounded tail at upper", {
  k <- -0.2
  upper <- 3
  dens <- function(x) (1 + k * x)^(-1 / k - 1)
  mass <- integrate(dens, 0, upper)$value
  m1 <- integrate(function(x) x * dens(x), 0, upper)$value / mass
  m2 <- integrate(function(x) x^2 * dens(x), 0, upper)$value / mass
  moments <- .truncated_gpd_moments(k, 1, 0, upper, 1000)
  expect_equal(moments$mean, m1, tolerance = 1e-6)
  expect_equal(moments$var, m2 - m1^2, tolerance = 1e-6)
})

test_that(".log_mean_diags() gives the delta-method MCSE for a light tail", {
  set.seed(1)
  S <- 4000
  z <- rexp(S)
  diags <- .log_mean_diags(z)
  expect_equal(diags$mcse, 1 / sqrt(S), tolerance = 0.05)
  expect_equal(diags$bias, -diags$mcse^2 / 2)
  expect_equal(.log_mean_diags(log(z) + 10, are_log = TRUE), diags)
})

test_that(".log_mean_diags() truncates a heavy tail at S^k", {
  skip_on_cran()
  set.seed(2)
  S <- 1000
  runs <- replicate(200, {
    z <- (1 - runif(S))^(-0.7)
    diags <- .log_mean_diags(z)
    c(log(mean(z)), diags$mcse, sd(z) / sqrt(S) / mean(z),
      diags$truncation == "sample_size")
  })
  spread <- diff(quantile(runs[1, ], c(0.16, 0.84))) / 2
  expect_true(all(runs[4, ] == 1))
  expect_gt(median(runs[2, ]) / spread, 0.7)
  expect_lt(median(runs[2, ]) / spread, 1.33)
  expect_gt(median(runs[2, ]), median(runs[3, ]))
})

test_that(".log_mean_diags() uses a physical bound above the threshold", {
  skip_on_cran()
  set.seed(3)
  S <- 1000
  k <- 0.7
  bound <- 30
  draws <- function() (1 - runif(S) * (1 - bound^(-1 / k)))^(-k)
  runs <- replicate(200, {
    z <- draws()
    bounded <- .log_mean_diags(z, upper = bound)
    c(log(mean(z)), bounded$mcse, .log_mean_diags(z)$mcse,
      bounded$truncation == "physical")
  })
  expect_gt(mean(runs[4, ]), 0.9)
  expect_true(all(runs[2, ] <= runs[3, ]))
  expect_equal(mean(runs[2, ]) / sd(runs[1, ]), 1, tolerance = 0.25)

  z <- draws()
  unbounded <- .log_mean_diags(z)
  below_threshold <- 0.999 * unbounded$threshold * max(z)
  expect_identical(.log_mean_diags(z, upper = below_threshold), unbounded)
})

test_that(".ij_variance() accounts for autocorrelation within chains", {
  set.seed(4)
  rho <- 0.8
  n_iter <- 2000
  psi <- as.vector(replicate(4, as.vector(arima.sim(list(ar = rho), n_iter))))
  psi <- psi - mean(psi)
  chain_id <- rep(1:4, each = n_iter)
  expect_equal(.ij_variance(psi, chain_id) / .ij_variance(psi, NULL),
               (1 + rho) / (1 - rho), tolerance = 0.15)
})

test_that(".mc_error_summary() widens the interval on the side of the bias", {
  overshoot <- .mc_error_summary(1, 0.5)
  expect_equal(overshoot$rmse_pred, sqrt(1.25))
  expect_equal(overshoot$interval, c(lower = -1.96 - 0.5, upper = 1.96))
  undershoot <- .mc_error_summary(1, -0.5)
  expect_equal(undershoot$interval, c(lower = -1.96, upper = 1.96 + 0.5))
})

test_that(".assert_chain_id() rejects malformed chains", {
  expect_error(.assert_chain_id(rep(1:2, times = c(400, 600)), 1000),
               "same number of draws")
  expect_error(.assert_chain_id(rep(0:1, each = 500), 1000),
               "values 1 to the number of chains")
})

test_that("print.cv_diags() output is stable", {
  LLmat <- example_loglik_matrix()
  expect_snapshot(print(psis_diags(LLmat, chain_id = rep(1:2, each = 500))))
})
