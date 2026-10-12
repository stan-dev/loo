test_that("brute_force_diags() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_diags_calibration(case, function() {
    brute_force_diags(normal_log_lik_fold(case, 1000))
  }))
})

test_that("brute_force_diags() adds the independent refits in quadrature", {
  case <- normal_loo_case()
  set.seed(3)
  diags <- brute_force_diags(normal_log_lik_fold(case, 1000))
  expect_equal(diags$mc_error$mcse_total, sqrt(sum(diags$pointwise$mcse_elpd^2)))
  expect_true(all(diags$pointwise$bias_elpd < 0))
})

test_that("brute_force_diags() full-data bound can only lower the MCSE", {
  case <- normal_loo_case(y_outlier = 8)
  set.seed(4)
  S <- 1000
  log_lik_fold <- normal_log_lik_fold(case, S)
  log_lik_full <- normal_log_lik(case, normal_draws_full(case, S))
  unbounded <- brute_force_diags(log_lik_fold)$pointwise$mcse_elpd
  bounded <- brute_force_diags(log_lik_fold, log_lik_full)$pointwise$mcse_elpd
  expect_true(all(bounded <= unbounded))

  log_lik_full[, case$N] <- max(log_lik_fold[, case$N]) + 0.01
  tight <- brute_force_diags(log_lik_fold, log_lik_full)$pointwise$mcse_elpd
  expect_lt(tight[case$N], bounded[case$N])
  expect_equal(tight[-case$N], bounded[-case$N])
})

test_that("brute_force_diags() keeps each fold's draws together across chains", {
  case <- normal_loo_case()
  set.seed(5)
  S <- 1000
  log_lik_fold <- normal_log_lik_fold(case, S)
  with_chains <- brute_force_diags(log_lik_fold, chain_id = rep(1:4, each = S / 4))
  without <- brute_force_diags(log_lik_fold)
  expect_equal(with_chains$pointwise$elpd, without$pointwise$elpd)
  expect_equal(with_chains$pointwise$mcse_elpd, without$pointwise$mcse_elpd,
               tolerance = 0.02)
})
