test_that("cv_bridge_diags() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_diags_calibration(case, function() {
    cv_bridge_diags(normal_log_lik_fold(case, 1000),
                    normal_log_lik(case, normal_draws_full(case, 1000)))
  }))
})

test_that(".cv_bridge_i() returns the fixed point of the bridge iteration", {
  case <- normal_loo_case()
  set.seed(3)
  S <- 1000
  log_rho_fold <- normal_log_lik_fold(case, S)[, case$N]
  log_rho_full <- normal_log_lik(case, normal_draws_full(case, S))[, case$N]
  fold <- .cv_bridge_i(log_rho_fold, log_rho_full, NULL, NULL, gap_na = 500)
  log_s1 <- log(1 / 2)
  terms <- .bridge_terms(log_rho_fold, log_rho_full, fold$elpd, log_s1, log_s1)
  expect_true(fold$converged)
  expect_equal(logMeanExp(terms$log_n), logMeanExp(terms$log_d), tolerance = 1e-8)
})

test_that(".cv_bridge_diags() gives NA for a fold with a wide gap", {
  case <- normal_loo_case(y_outlier = 8)
  set.seed(4)
  S <- 1000
  log_lik_fold <- normal_log_lik_fold(case, S)
  log_lik_full <- normal_log_lik(case, normal_draws_full(case, S))
  gap <- cv_bridge_diags(log_lik_fold, log_lik_full)$pointwise$gap
  gap_na <- mean(sort(gap, decreasing = TRUE)[1:2])

  diags <- .cv_bridge_diags(log_lik_fold, log_lik_full, gap_na = gap_na)
  wide <- gap > gap_na
  expect_equal(sum(wide), 1)
  expect_true(all(is.na(diags$pointwise$elpd[wide])))
  expect_true(all(is.finite(diags$pointwise$elpd[!wide])))
  expect_false(diags$pointwise$converged[wide])
  expect_true(is.na(diags$mc_error$mcse_total))
})
