LLmat <- example_loglik_matrix()
chain_id <- rep(1:2, each = nrow(LLmat) / 2)

test_that("psis_diags() matches the PSIS-LOO of loo()", {
  diags <- psis_diags(LLmat)
  loo_result <- loo(LLmat, r_eff = 1)
  expect_equal(diags$pointwise$elpd, loo_result$pointwise[, "elpd_loo"],
               ignore_attr = TRUE)
  expect_equal(diags$pointwise$pareto_k, loo_result$diagnostics$pareto_k)
  expect_true(all(diags$pointwise$bias_elpd > 0))
})

test_that("psis_diags() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_diags_calibration(case, function() {
    psis_diags(normal_log_lik(case, normal_draws_full(case, 1000)))
  }))
})

test_that("psis_diags() total MCSE keeps the covariance of shared draws", {
  single <- psis_diags(LLmat[, 1:3], chain_id = chain_id)
  double <- psis_diags(cbind(LLmat[, 1:3], LLmat[, 1:3]), chain_id = chain_id)
  expect_equal(double$mc_error$mcse_total, 2 * single$mc_error$mcse_total)
})

test_that("psis_diags() accepts an existing psis object", {
  expect_equal(psis_diags(LLmat, psis_object = psis(-LLmat, r_eff = 1)),
               psis_diags(LLmat))
  expect_error(psis_diags(LLmat, psis_object = psis(-LLmat[, 1:5], r_eff = 1)),
               "dimensions of 'x'")
})
