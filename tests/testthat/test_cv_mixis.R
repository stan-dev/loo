test_that("cv_mixis() MCSE is calibrated for plain and balanced weights", {
  skip_on_cran()
  case <- normal_loo_case()
  set.seed(2)
  expect_calibrated(cv_elpd_calibration(case, function() {
    cv_mixis(normal_log_lik(case, normal_draws_mixis(case, 1000)))
  }))

  alpha <- mixis_alpha(
    cv_psis(normal_log_lik(case, normal_draws_full(case, 4000)))
  )
  expect_calibrated(cv_elpd_calibration(case, function() {
    draws <- normal_draws_mixis(case, 1000, alpha)
    cv_mixis(normal_log_lik(case, draws), alpha = alpha)
  }, R = 300))
})

test_that("cv_mixis() matches the estimator of the MixIS vignette", {
  case <- normal_loo_case()
  set.seed(3)
  log_lik_mix <- normal_log_lik(case, normal_draws_mixis(case, 1000))
  l_common_mix <- matrixStats::rowLogSumExps(-log_lik_mix)
  log_weights <- -log_lik_mix - l_common_mix
  elpd_mixis <- matrixStats::logSumExp(-l_common_mix) -
    matrixStats::rowLogSumExps(t(log_weights))
  expect_equal(cv_mixis(log_lik_mix)$pointwise[, "elpd"], elpd_mixis)
})

test_that("cv_mixis() rejects invalid mixture weights", {
  LLmat <- example_loglik_matrix()
  expect_error(cv_mixis(LLmat, alpha = rep(0, ncol(LLmat))), "must be positive")
  expect_error(cv_mixis(LLmat, alpha = rep(1, ncol(LLmat) - 1)), "length")
})

test_that("mixis_alpha() gives weights proportional to exp(elpd)", {
  LLmat <- example_loglik_matrix()
  diags <- cv_psis(LLmat)
  alpha <- mixis_alpha(diags)
  expect_equal(max(alpha), 1)
  expect_equal(
    log(alpha) - log(alpha[1]),
    diags$pointwise[, "elpd"] - diags$pointwise[, "elpd"][1]
  )
  expect_equal(mixis_alpha(loo(LLmat, r_eff = 1)), alpha)
  expect_error(mixis_alpha(LLmat), "cv_psis\\(\\) or a loo\\(\\) result")
})

test_that("mixis_n_eff() predicts the n_eff of the mixture draws", {
  case <- normal_loo_case()
  set.seed(4)
  S <- 4000
  log_lik <- normal_log_lik(case, normal_draws_full(case, S))
  alpha <- mixis_alpha(cv_psis(log_lik))
  predicted <- mixis_n_eff(log_lik, alpha)
  realized <- cv_mixis(
    normal_log_lik(case, normal_draws_mixis(case, S, alpha)),
    alpha = alpha
  )
  expect_equal(predicted$n_eff_u, realized$diagnostics$n_eff_u, tolerance = 0.1)
  expect_lte(predicted$r_eff, 1)
  expect_gt(predicted$ratio, 1)
})

test_that("the MixIS trust rule gives a warning, print() only text", {
  case <- normal_loo_case()
  set.seed(3)
  diags <- cv_mixis(normal_log_lik(case, normal_draws_mixis(case, 1000)))
  expect_no_warning(.throw_cv_elpd_warnings(diags))
  diags$diagnostics$pareto_k_u <- 0.8
  expect_warning(
    .throw_cv_elpd_warnings(diags),
    "The Pareto k of the common weights u is 0.8",
    fixed = TRUE
  )
  expect_no_warning(out <- capture.output(print(diags)))
  expect_match(out, "help('cv_mixis')", fixed = TRUE, all = FALSE)
})

test_that("cv_mixis() gives NA when the common term loses its precision", {
  case <- normal_loo_case()
  set.seed(3)
  ll <- normal_log_lik(case, normal_draws_mixis(case, 1000))
  ll[1, 1] <- -1e11
  expect_warning(
    diags <- cv_mixis(ll),
    paste0(ncol(ll), " of ", ncol(ll), " folds have a non-finite elpd"),
    fixed = TRUE
  )
  expect_true(all(is.na(diags$pointwise)))
  expect_true(is.na(diags$estimates["mcse", "Estimate"]))
})

test_that("cv_mixis() gives NA when the ESS cannot be computed", {
  ll <- matrix(rep(c(-1, -2, -3), each = 100), 100, 3)
  diags <- suppressWarnings(cv_mixis(ll))
  expect_equal(diags$pointwise[, "elpd"], c(-1, -2, -3))
  expect_true(all(is.na(diags$pointwise[, c("mcse_elpd", "bias_elpd")])))
  expect_true(is.na(diags$estimates["mcse", "Estimate"]))
})

test_that("cv_mixis() uses chain_id for the MCSE, not the elpd", {
  LLmat <- example_loglik_matrix()
  chain_id <- rep(1:2, each = nrow(LLmat) / 2)
  plain <- cv_mixis(LLmat)
  chains <- cv_mixis(LLmat, chain_id = chain_id)
  expect_equal(chains$pointwise[, "elpd"], plain$pointwise[, "elpd"])
  expect_false(isTRUE(all.equal(
    chains$pointwise[, "mcse_elpd"], plain$pointwise[, "mcse_elpd"]
  )))
})

test_that("mixis_n_eff() scales n_eff_u by ndraws and needs alpha", {
  LLmat <- example_loglik_matrix()
  alpha <- mixis_alpha(cv_psis(LLmat))
  default <- mixis_n_eff(LLmat, alpha)
  expect_equal(default$n_eff_u, nrow(LLmat) * default$r_eff)
  expect_equal(
    mixis_n_eff(LLmat, alpha, ndraws = 100)$n_eff_u, 100 * default$r_eff
  )
  expect_error(mixis_n_eff(LLmat, NULL), "alpha")
})
