test_that("cv_bridge() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_elpd_calibration(case, function() {
    cv_bridge(
      normal_log_lik_fold(case, 1000),
      normal_log_lik(case, normal_draws_full(case, 1000))
    )
  }))
})

test_that(".cv_bridge_i() returns the fixed point of the bridge iteration", {
  case <- normal_loo_case()
  set.seed(3)
  S <- 1000
  log_rho_fold <- normal_log_lik_fold(case, S)[, case$N]
  log_rho_full <- normal_log_lik(case, normal_draws_full(case, S))[, case$N]
  fold <- .cv_bridge_i(log_rho_fold, log_rho_full, NULL, NULL, gap_na = 500)
  n_eff_full <- .n_eff_of_mean(log_rho_full, NULL)
  n_eff_fold <- .n_eff_of_mean(log_rho_fold, NULL)
  log_s1 <- log(n_eff_full / (n_eff_full + n_eff_fold))
  log_s2 <- log(n_eff_fold / (n_eff_full + n_eff_fold))
  terms <- .bridge_terms(log_rho_fold, log_rho_full, fold$elpd, log_s1, log_s2)
  expect_true(fold$converged)
  expect_equal(
    logMeanExp(terms$log_n), logMeanExp(terms$log_d), tolerance = 1e-8
  )
})

test_that(".cv_bridge() gives NA for a fold with a wide gap", {
  case <- normal_loo_case(y_outlier = 8)
  set.seed(4)
  S <- 1000
  log_lik_fold <- normal_log_lik_fold(case, S)
  log_lik_full <- normal_log_lik(case, normal_draws_full(case, S))
  gap <- cv_bridge(log_lik_fold, log_lik_full)$diagnostics$gap
  gap_na <- mean(sort(gap, decreasing = TRUE)[1:2])

  expect_warning(
    diags <- .cv_bridge(log_lik_fold, log_lik_full, gap_na = gap_na),
    "1 of 20 folds have a non-finite elpd"
  )
  wide <- gap > gap_na
  expect_equal(sum(wide), 1)
  expect_true(all(is.na(diags$pointwise[, "elpd"][wide])))
  expect_true(all(is.finite(diags$pointwise[, "elpd"][!wide])))
  expect_false(diags$diagnostics$converged[wide])
  expect_true(is.na(diags$estimates["mcse", "Estimate"]))
})

test_that("the CV bridge decision rule gives a warning, print() only text", {
  case <- normal_loo_case()
  set.seed(3)
  diags <- cv_bridge(
    normal_log_lik_fold(case, 1000),
    normal_log_lik(case, normal_draws_full(case, 1000))
  )
  expect_no_warning(.throw_cv_elpd_warnings(diags))
  diags$pointwise[2, "mcse_elpd"] <- 0.5
  expect_warning(
    .throw_cv_elpd_warnings(diags), "1 of 20 folds have an MCSE >= 0.3",
    fixed = TRUE
  )
  expect_no_warning(out <- capture.output(print(diags)))
  expect_match(out, "See help('cv_bridge')", fixed = TRUE, all = FALSE)
})
