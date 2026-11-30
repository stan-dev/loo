test_that("cv_brute_force() MCSE is calibrated against the exact elpd", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_elpd_calibration(case, function() {
    cv_brute_force(normal_log_lik_fold(case, 1000))
  }))
})

test_that("cv_brute_force() adds the independent refits in quadrature", {
  case <- normal_loo_case()
  set.seed(3)
  diags <- cv_brute_force(normal_log_lik_fold(case, 1000))
  expect_equal(
    diags$estimates["mcse", "Estimate"],
    sqrt(sum(diags$pointwise[, "mcse_elpd"]^2))
  )
  expect_true(all(diags$pointwise[, "bias_elpd"] < 0))
})

test_that("cv_brute_force() divides the variance by the ESS", {
  case <- normal_loo_case()
  set.seed(5)
  ll_fold <- normal_log_lik_fold(case, 1000)[rep(seq_len(1000), each = 4), ]
  diags <- cv_brute_force(ll_fold, chain_id = rep(1:4, each = 1000))
  r_eff <- diags$diagnostics$r_eff
  expect_true(all(r_eff < 0.4))
  plain <- vapply(seq_len(case$N), function(i) {
    .log_mean_diags(ll_fold[, i], are_log = TRUE)$mcse
  }, numeric(1))
  expect_equal(diags$pointwise[, "mcse_elpd"], plain / sqrt(r_eff))
})

test_that("cv_brute_force() full-data bound can only lower the MCSE", {
  case <- normal_loo_case(y_outlier = 8)
  set.seed(4)
  S <- 1000
  log_lik_fold <- normal_log_lik_fold(case, S)
  log_lik_full <- normal_log_lik(case, normal_draws_full(case, S))
  unbounded <- cv_brute_force(log_lik_fold)$pointwise[, "mcse_elpd"]
  bounded <- cv_brute_force(log_lik_fold, log_lik_full)$pointwise[, "mcse_elpd"]
  expect_true(all(bounded <= unbounded))

  log_lik_full[, case$N] <- max(log_lik_fold[, case$N]) + 0.01
  tight <- cv_brute_force(log_lik_fold, log_lik_full)$pointwise[, "mcse_elpd"]
  expect_lt(tight[case$N], bounded[case$N])
  expect_equal(tight[-case$N], bounded[-case$N])
})

test_that("the brute-force trust rule gives a warning, print() only text", {
  case <- normal_loo_case()
  set.seed(3)
  diags <- cv_brute_force(normal_log_lik_fold(case, 1000))
  expect_no_warning(.throw_cv_elpd_warnings(diags))
  diags$estimates["rmse", "Estimate"] <- 2
  expect_warning(
    .throw_cv_elpd_warnings(diags), "the predicted RMSE is 2 nat",
    fixed = TRUE
  )
  expect_no_warning(out <- capture.output(print(diags)))
  expect_match(out, "help('cv_brute_force')", fixed = TRUE, all = FALSE)
})

test_that("cv_brute_force() rejects a non-finite log_lik_full", {
  LLmat <- example_loglik_matrix()
  ll_full <- LLmat
  ll_full[1, 1] <- NA
  expect_error(cv_brute_force(LLmat, ll_full), "NAs not allowed")
})
