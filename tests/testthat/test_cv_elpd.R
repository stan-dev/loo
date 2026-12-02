test_that(".truncated_pareto_moments() matches numerical integration", {
  tau <- 50
  for (alpha in c(0.5, 1, 1.5, 2, 3)) {
    dens <- function(x) alpha * x^(-alpha - 1) / (1 - tau^-alpha)
    m1 <- integrate(function(x) x * dens(x), 1, tau)$value
    m2 <- integrate(function(x) x^2 * dens(x), 1, tau)$value
    moments <- .truncated_pareto_moments(alpha, log(tau))
    expect_equal(moments$mean * tau, m1, tolerance = 1e-6)
    expect_equal(moments$var * tau^2, m2 - m1^2, tolerance = 1e-6)
  }

  moments <- .truncated_pareto_moments(3, log(1e12))
  expect_equal(moments$mean * 1e12, 3 / 2)
  expect_equal(moments$var * 1e24, 3 / 4)
})

test_that(".truncated_gpd_moments() tends to the exponential tail as k -> 0", {
  unscale <- function(m) {
    list(mean = m$mean * exp(m$log_scale), var = m$var * exp(2 * m$log_scale))
  }
  exponential <- .truncated_exponential_moments(1, 0, Inf)
  for (k in c(-2e-3, 2e-3)) {
    moments <- unscale(.truncated_gpd_moments(k, 1, 0, Inf, 1e6))
    expect_equal(moments$mean, exponential$mean, tolerance = 0.01)
    expect_equal(moments$var, exponential$var, tolerance = 0.01)
  }

  exponential <- .truncated_exponential_moments(1, 0, 3)
  moments <- unscale(.truncated_gpd_moments(2e-3, 1, 0, 3, 1e6))
  expect_equal(moments$mean, exponential$mean, tolerance = 0.01)
  expect_equal(moments$var, exponential$var, tolerance = 0.01)
})

test_that(".truncated_gpd_moments() does not truncate a bounded tail", {
  k <- -0.2
  moments <- .truncated_gpd_moments(k, 1, 0, 3, 1000)
  expect_equal(moments$mean, 1 / (1 - k))
  expect_equal(moments$var, 1 / ((1 - k)^2 * (1 - 2 * k)))
  expect_identical(moments$truncation, "none")
})

test_that(".log_mean_diags() gives a finite MCSE at a very large k", {
  set.seed(1)
  diags <- .log_mean_diags(60 * rexp(4000), are_log = TRUE)
  expect_gt(diags$pareto_k, 43)
  expect_true(is.finite(diags$mcse))
})

test_that(".log_mean_diags() gives the delta-method MCSE for a light tail", {
  set.seed(1)
  S <- 4000
  z <- rexp(S)
  diags <- .log_mean_diags(z)
  expect_equal(diags$mcse, 1 / sqrt(S), tolerance = 0.05)
  expect_equal(diags$bias, -diags$mcse^2 / 2)
  expect_equal(.log_mean_diags(log(z) + 10, are_log = TRUE), diags)
})

test_that(".log_mean_diags() truncates a heavy tail at tau_M", {
  skip_on_cran()
  set.seed(2)
  S <- 1000
  runs <- replicate(200, {
    z <- (1 - runif(S))^(-0.7)
    diags <- .log_mean_diags(z)
    c(log(mean(z)), diags$mcse, sd(z) / sqrt(S) / mean(z),
      diags$truncation == "tail_quantile")
  })
  spread <- diff(quantile(runs[1, ], c(0.16, 0.84))) / 2
  expect_true(all(runs[4, ] == 1))
  expect_gt(median(runs[2, ]) / spread, 0.7)
  expect_lt(median(runs[2, ]) / spread, 1.33)
  expect_gt(median(runs[2, ]), median(runs[3, ]))
})

test_that(".log_mean_diags() uses a physical bound above the threshold", {
  skip_on_cran()
  set.seed(3)
  S <- 1000
  k <- 0.7
  bound <- 30
  draws <- function() (1 - runif(S) * (1 - bound^(-1 / k)))^(-k)
  runs <- replicate(200, {
    z <- draws()
    bounded <- .log_mean_diags(z, upper = bound)
    c(log(mean(z)), bounded$mcse, .log_mean_diags(z)$mcse,
      bounded$truncation == "physical")
  })
  expect_gt(mean(runs[4, ]), 0.9)
  expect_true(all(runs[2, ] <= runs[3, ]))
  expect_equal(mean(runs[2, ]) / sd(runs[1, ]), 1, tolerance = 0.25)

  z <- draws()
  unbounded <- .log_mean_diags(z)
  below_threshold <- 0.999 * unbounded$threshold * max(z)
  expect_identical(.log_mean_diags(z, upper = below_threshold), unbounded)
})

test_that(".log_mean_diags() keeps the tail of a likelihood near 1", {
  set.seed(1)
  log_lik <- -log1p(exp(-rnorm(4000, 40, 1)))
  for (log_z in list(log_lik, -log_lik)) {
    diags <- .log_mean_diags(log_z, are_log = TRUE)
    expect_true(is.finite(diags$pareto_k))
    expect_gt(diags$mcse, 0)
    expect_lt(diags$bias, 0)
  }
})

test_that(".log_mean_diags() drops a bound below the largest draw", {
  set.seed(3)
  z <- (1 - runif(1000) * (1 - 30^(-1 / 0.7)))^(-0.7)
  unbounded <- .log_mean_diags(z)
  expect_identical(.log_mean_diags(z, upper = exp(-1) * max(z)), unbounded)
  expect_identical(.log_mean_diags(z, upper = max(z))$truncation, "physical")
})

test_that(".ij_variance() accounts for autocorrelation within chains", {
  set.seed(4)
  rho <- 0.8
  n_iter <- 2000
  psi <- as.vector(replicate(4, as.vector(arima.sim(list(ar = rho), n_iter))))
  psi <- psi - mean(psi)
  chain_id <- rep(1:4, each = n_iter)
  expect_equal(
    .ij_variance(psi, chain_id) / sum(psi^2),
    (1 + rho) / (1 - rho), tolerance = 0.15
  )
})

test_that(".mc_error_summary() widens the interval on the side of the bias", {
  overshoot <- .mc_error_summary(1, 0.5)
  expect_equal(overshoot$rmse_pred, sqrt(1.25))
  expect_equal(overshoot$interval, c(lower = -1.96 - 0.5, upper = 1.96))
  undershoot <- .mc_error_summary(1, -0.5)
  expect_equal(undershoot$interval, c(lower = -1.96, upper = 1.96 + 0.5))
})

test_that(".assert_chain_id() rejects malformed chains", {
  expect_error(
    .assert_chain_id(rep(1:2, times = c(400, 600)), 1000),
    "same number of draws"
  )
  expect_error(
    .assert_chain_id(rep(0:1, each = 500), 1000),
    "values 1 to the number of chains"
  )
})

test_that("cv_psis() applies the Pareto k rule to a given psis_object", {
  case <- normal_loo_case(y_outlier = 20)
  set.seed(3)
  ll_full <- normal_log_lik(case, normal_draws_full(case, 100))
  psis_object <- suppressWarnings(psis(-ll_full))
  expect_warning(
    cv_psis(ll_full, psis_object = psis_object),
    "1 of 20 folds have a Pareto k > 0.5"
  )

  LLmat <- example_loglik_matrix()
  expect_no_warning(cv_psis(LLmat, psis_object = psis(-LLmat)))
})

test_that("cv_psis() gives one warning for a high Pareto k", {
  case <- normal_loo_case(y_outlier = 15)
  set.seed(4)
  ll <- normal_log_lik(case, normal_draws_full(case, 100))
  psis_object <- suppressWarnings(psis(-ll, r_eff = 1))
  expect_true(any(pareto_k_values(psis_object) > ps_khat_threshold(100)))
  calls <- list(
    function() cv_psis(ll),
    function() cv_psis(ll, psis_object = psis_object)
  )
  classes <- c("loo_warning_pareto_k_high", "loo_warning_cv_elpd_untrusted")
  for (call in calls) {
    diag_warnings <- list()
    withCallingHandlers(call(), loo_warning_diagnostic = function(w) {
      diag_warnings[[length(diag_warnings) + 1]] <<- w
      invokeRestart("muffleWarning")
    })
    expect_length(diag_warnings, 1)
    for (cls in classes) {
      expect_true(all(vapply(diag_warnings, inherits, logical(1), cls)))
    }
  }
})

test_that("print.cv_elpd() output is stable", {
  LLmat <- example_loglik_matrix()
  expect_snapshot(print(cv_psis(LLmat, chain_id = rep(1:2, each = 500))))
})

test_that("cv_elpd warnings are stable for the call and print()", {
  case <- normal_loo_case(y_outlier = 20)
  set.seed(3)
  ll_full <- normal_log_lik(case, normal_draws_full(case, 100))
  ll_fold <- normal_log_lik_fold(case, 100)
  # Example 1: the toy data fails the rule
  expect_snapshot({ fit <- cv_brute_force(ll_fold); print(fit) })
  expect_snapshot({ fit <- cv_mixis(ll_full); print(fit) })
  expect_snapshot({ fit <- cv_bridge(ll_fold, ll_full); print(fit) })
  # Example 2: a forced RMSE of 2 nat
  fit <- suppressWarnings(cv_psis(ll_full))
  fit$estimates["rmse", "Estimate"] <- 2
  expect_snapshot({ .throw_cv_elpd_warnings(fit); print(fit) })
})

test_that("cv_elpd trust rules fire at their thresholds", {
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

  # RMSE < 1 nat: psis, mixis, brute_force
  expect_silent(rules(fits$psis, rmse = 0.99))
  expect_silent(rules(fits$mixis, rmse = 0.99))
  expect_silent(rules(fits$brute_force, rmse = 0.99))
  expect_snapshot({
    rules(fits$psis, rmse = 1)
    rules(fits$psis, rmse = NA)
    rules(fits$brute_force, rmse = 1)
    rules(fits$mixis, rmse = 1)
  })

  # Pareto k <= ps_khat_threshold(S) on every fold: psis only
  expect_silent(rules(fits$psis, k = ps_khat_threshold(100)))
  expect_silent(rules(fits$mixis, k = 0.9))
  expect_snapshot({
    rules(fits$psis, fold = 1:2, k = 0.51)
    rules(fits$psis, k = 0.51, rmse = 1)
  })

  # Pareto k of u <= ps_khat_threshold(S): mixis only, a reliability check
  expect_silent(rules(fits$mixis, k_u = ps_khat_threshold(100)))
  expect_silent(rules(fits$psis, k_u = 0.9))
  expect_warning(
    rules(fits$mixis, k_u = 0.51), class = "loo_warning_pareto_k_high"
  )
  expect_snapshot({
    rules(fits$mixis, k_u = 0.51)
    rules(fits$mixis, k_u = 0.51, rmse = 1)
  })

  # Finite elpd, MCSE < 0.3, gap <= 50 nat: cv_bridge only, no RMSE rule
  expect_silent(rules(fits$cv_bridge, mcse = 0.29, gap = 50, rmse = 2))
  expect_warning(
    rules(fits$cv_bridge, mcse = NA), "1 of 20 folds have a non-finite MCSE"
  )
  expect_snapshot({
    rules(fits$cv_bridge, mcse = 0.3)
    rules(fits$cv_bridge, fold = 1:3, mcse = 0.5)
    rules(fits$cv_bridge, gap = 50.01)
    rules(fits$cv_bridge, elpd = -Inf)
    rules(fits$cv_bridge, elpd = NA, mcse = NA)
    rules(fits$cv_bridge, elpd = NA, mcse = 0.5, gap = 600)
  })
})

test_that("cv_elpd functions signal each posterior warning class once", {
  local_mocked_bindings(.n_eff_of_mean = function(x, chain_id, ...) {
    warning(structure(
      class = c(
        "posterior_warning_ess_capped", "posterior_warning", "warning",
        "condition"
      ),
      list(message = "The ESS has been capped.", call = NULL)
    ))
    length(x)
  })
  case <- normal_loo_case()
  set.seed(3)
  ll_full <- normal_log_lik(case, normal_draws_full(case, 100))
  ll_fold <- normal_log_lik_fold(case, 100)
  # the ESS calls: psis N + 1, mixis 2 N + 2, brute force N, bridge 5 N + 1
  N <- case$N
  calls <- list(
    list(function() cv_psis(ll_full), N + 1),
    list(function() cv_mixis(ll_full), 2 * N + 2),
    list(function() cv_brute_force(ll_fold), N),
    list(function() cv_bridge(ll_fold, ll_full), 5 * N + 1)
  )
  for (call in calls) {
    capped <- grep("capped", capture_warnings(call[[1]]()), value = TRUE)
    expect_length(capped, 1)
    expect_match(capped, paste0("(", call[[2]], " times)"), fixed = TRUE)
  }
})

test_that(".log_mean_diags() gives NA below 50 draws", {
  set.seed(1)
  expect_true(all(is.na(unlist(.log_mean_diags(rexp(49))))))
  expect_true(is.finite(.log_mean_diags(rexp(50))$mcse))
})
