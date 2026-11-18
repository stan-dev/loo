# Extracted from test_cv_elpd.R:190

# setup ------------------------------------------------------------------------
library(testthat)
test_env <- simulate_test_env(package = "loo", path = "..")
attach(test_env, warn.conflicts = FALSE)

# test -------------------------------------------------------------------------
case <- normal_loo_case(y_outlier = 20)
set.seed(3)
ll_full <- normal_log_lik(case, normal_draws_full(case, 100))
ll_fold <- normal_log_lik_fold(case, 100)
fits <- suppressWarnings(list(
    psis = cv_psis(ll_full),
    mixis = cv_mixis(ll_full),
    brute_force = cv_brute_force(ll_fold),
    cv_bridge = cv_bridge(ll_fold, ll_full)
  ))
fits <- lapply(fits, passing_fit)
rules <- function(fit, ...) {
    .throw_cv_elpd_warnings(set_rule_inputs(fit, ...))
  }
expect_silent(rules(fits$psis, rmse = 0.99))
expect_silent(rules(fits$mixis, rmse = 0.99))
expect_silent(rules(fits$brute_force, rmse = 0.99))
expect_snapshot({
    rules(fits$psis, rmse = 1)
    rules(fits$psis, rmse = NA)
    rules(fits$brute_force, rmse = 1)
    rules(fits$mixis, rmse = 1)
  })
