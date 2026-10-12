test_that("mixis_diags() MCSE is calibrated for plain and balanced weights", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_diags_calibration(case, function() {
    mixis_diags(normal_log_lik(case, normal_draws_mixis(case, 1000)))
  }))

  alpha <- mixis_alpha(psis_diags(normal_log_lik(case, normal_draws_full(case, 4000))))
  expect_calibrated(cv_diags_calibration(case, function() {
    draws <- normal_draws_mixis(case, 1000, alpha)
    mixis_diags(normal_log_lik(case, draws), alpha = alpha)
  }))
})

test_that("mixis_diags() matches the estimator of the MixIS vignette", {
  case <- normal_loo_case()
  set.seed(3)
  log_lik_mix <- normal_log_lik(case, normal_draws_mixis(case, 1000))
  l_common_mix <- matrixStats::rowLogSumExps(-log_lik_mix)
  log_weights <- -log_lik_mix - l_common_mix
  elpd_mixis <- matrixStats::logSumExp(-l_common_mix) -
    matrixStats::rowLogSumExps(t(log_weights))
  expect_equal(mixis_diags(log_lik_mix)$pointwise$elpd, elpd_mixis)
})

test_that("mixis_diags() rejects invalid mixture weights", {
  LLmat <- example_loglik_matrix()
  expect_error(mixis_diags(LLmat, alpha = rep(0, ncol(LLmat))), "must be positive")
  expect_error(mixis_diags(LLmat, alpha = rep(1, ncol(LLmat) - 1)), "length")
})

test_that("mixis_alpha() gives weights proportional to exp(elpd)", {
  LLmat <- example_loglik_matrix()
  diags <- psis_diags(LLmat)
  alpha <- mixis_alpha(diags)
  expect_equal(max(alpha), 1)
  expect_equal(log(alpha) - log(alpha[1]),
               diags$pointwise$elpd - diags$pointwise$elpd[1])
  expect_equal(mixis_alpha(loo(LLmat, r_eff = 1)), alpha)
  expect_error(mixis_alpha(LLmat), "psis_diags\\(\\) or a loo\\(\\) result")
})

test_that("mixis_n_eff() predicts the n_eff of the mixture draws", {
  case <- normal_loo_case()
  set.seed(4)
  S <- 4000
  log_lik <- normal_log_lik(case, normal_draws_full(case, S))
  alpha <- mixis_alpha(psis_diags(log_lik))
  predicted <- mixis_n_eff(log_lik, alpha)
  realized <- mixis_diags(normal_log_lik(case, normal_draws_mixis(case, S, alpha)),
                          alpha = alpha)
  expect_equal(predicted$n_eff_u, realized$diagnostics$n_eff_u, tolerance = 0.1)
  expect_lte(predicted$r_eff, 1)
  expect_gt(predicted$ratio, 1)
})
