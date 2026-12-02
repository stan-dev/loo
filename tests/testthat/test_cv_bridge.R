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
  fold <- .cv_bridge_i(log_rho_fold, log_rho_full, gap_na = Inf)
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

test_that(".cv_bridge_i() MCSE is the IJ of the fold influences", {
  case <- normal_loo_case()
  set.seed(3)
  S <- 1000
  log_rho_fold <- normal_log_lik_fold(case, S)[, case$N]
  log_rho_full <- normal_log_lik(case, normal_draws_full(case, S))[, case$N]
  fold <- .cv_bridge_i(log_rho_fold, log_rho_full, gap_na = Inf)
  ij <- .ij_variance(fold$influence$full, NULL) +
    .ij_variance(fold$influence$fold, NULL)
  expect_equal(fold$mcse, sqrt(ij), tolerance = 1e-6)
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

test_that("the CV bridge trust rule gives a warning, print() only text", {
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
  expect_match(out, "help('cv_bridge')", fixed = TRUE, all = FALSE)
})

test_that("cv_bridge() rejects a non-finite log_lik_full", {
  LLmat <- example_loglik_matrix()
  ll_full <- LLmat
  ll_full[1, 1] <- NA
  expect_error(cv_bridge(LLmat, ll_full), "NAs not allowed")
})

test_that("cv_bridge() uses the chains only for the total MCSE", {
  case <- normal_loo_case()
  set.seed(6)
  ll_fold <- normal_log_lik_fold(case, 1000)
  ll_full <- normal_log_lik(case, normal_draws_full(case, 1000))
  chain_id <- rep(1:4, each = 250)
  mcse_total <- function(fit) fit$estimates["mcse", "Estimate"]
  plain <- cv_bridge(ll_fold, ll_full)
  both <- cv_bridge(ll_fold, ll_full, chain_id = chain_id)
  full_only <- cv_bridge(ll_fold, ll_full, chain_id_full = chain_id)
  expect_equal(both$pointwise, plain$pointwise)
  expect_equal(both, cv_bridge(ll_fold, ll_full, chain_id, chain_id))
  expect_false(isTRUE(all.equal(mcse_total(both), mcse_total(plain))))
  expect_false(isTRUE(all.equal(mcse_total(full_only), mcse_total(both))))
})
