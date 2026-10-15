LLmat <- example_loglik_matrix()
chain_id <- rep(1:2, each = nrow(LLmat) / 2)

test_that("cv_psis() matches the PSIS-LOO of loo()", {
  diags <- cv_psis(LLmat)
  loo_result <- loo(LLmat, r_eff = 1)
  expect_equal(
    diags$pointwise[, "elpd"], loo_result$pointwise[, "elpd_loo"],
    ignore_attr = TRUE
  )
  expect_equal(diags$diagnostics$pareto_k, loo_result$diagnostics$pareto_k)
  expect_true(all(diags$pointwise[, "bias_elpd"] > 0))
})

test_that("cv_psis() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_elpd_calibration(case, function() {
    cv_psis(normal_log_lik(case, normal_draws_full(case, 1000)))
  }))
})

test_that("cv_psis() total MCSE keeps the covariance of shared draws", {
  single <- cv_psis(LLmat[, 1:3], chain_id = chain_id)
  double <- cv_psis(cbind(LLmat[, 1:3], LLmat[, 1:3]), chain_id = chain_id)
  expect_equal(
    double$estimates["mcse", "Estimate"],
    2 * single$estimates["mcse", "Estimate"]
  )
})

test_that("cv_psis() accepts an existing psis object", {
  expect_equal(
    cv_psis(LLmat, psis_object = psis(-LLmat, r_eff = 1)),
    cv_psis(LLmat)
  )
  expect_error(
    cv_psis(LLmat, psis_object = psis(-LLmat[, 1:5], r_eff = 1)),
    "dimensions of 'x'"
  )
})

test_that("the PSIS decision rule gives a warning, print() only text", {
  diags <- cv_psis(LLmat)
  expect_no_warning(.throw_cv_elpd_warnings(diags))
  diags$estimates["rmse", "Estimate"] <- 2
  expect_warning(
    .throw_cv_elpd_warnings(diags), "The predicted RMSE is 2 nat",
    fixed = TRUE
  )
  expect_no_warning(out <- capture.output(print(diags)))
  expect_match(out, "See help('cv_psis')", fixed = TRUE, all = FALSE)
})
