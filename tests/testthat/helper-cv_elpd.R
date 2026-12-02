# Normal model with known sigma = 1 and a flat prior on the mean: the exact
# LOO elpd and every set of draws the cv_elpd functions need are available
# in closed form.
normal_loo_case <- function(y_outlier = 4, seed = 1) {
  set.seed(seed)
  y <- c(stats::rnorm(19), y_outlier)
  N <- length(y)
  mean_loo <- (sum(y) - y) / (N - 1)
  list(
    y = y,
    N = N,
    mean_loo = mean_loo,
    elpd = stats::dnorm(y, mean_loo, sqrt(1 + 1 / (N - 1)), log = TRUE)
  )
}

normal_log_lik <- function(case, mu) {
  outer(mu, case$y, function(m, y) stats::dnorm(y, m, log = TRUE))
}

normal_draws_full <- function(case, S) {
  stats::rnorm(S, mean(case$y), sqrt(1 / case$N))
}

normal_log_lik_fold <- function(case, S) {
  sapply(seq_len(case$N), function(i) {
    mu <- stats::rnorm(S, case$mean_loo[i], sqrt(1 / (case$N - 1)))
    stats::dnorm(case$y[i], mu, log = TRUE)
  })
}

# The MixIS proposal is a mixture of the LOO posteriors with component
# weights proportional to alpha_j / p(y_j | y_-j).
normal_draws_mixis <- function(case, S, alpha = rep(1, case$N)) {
  j <- sample.int(case$N, S, replace = TRUE, prob = alpha * exp(-case$elpd))
  stats::rnorm(S, case$mean_loo[j], sqrt(1 / (case$N - 1)))
}

# Repeat `diags_fun()` and compare the reported MCSE with the spread of the
# estimates around the exact elpd.
cv_elpd_calibration <- function(case, diags_fun, R = 100) {
  runs <- replicate(R, {
    d <- diags_fun()
    c(
      d$estimates["mcse", "Estimate"], d$pointwise[, "elpd"],
      d$pointwise[, "mcse_elpd"]
    )
  })
  N <- case$N
  elpd <- runs[1 + seq_len(N), , drop = FALSE]
  mcse <- runs[1 + N + seq_len(N), , drop = FALSE]
  total <- colSums(elpd)
  sd_fold <- apply(elpd, 1, stats::sd)
  list(
    ratio_total = mean(runs[1, ]) / stats::sd(total),
    z_total = (mean(total) - sum(case$elpd)) / (stats::sd(total) / sqrt(R)),
    ratio_fold = rowMeans(mcse) / sd_fold,
    z_fold = (rowMeans(elpd) - case$elpd) / (sd_fold / sqrt(R))
  )
}

expect_calibrated <- function(calibration) {
  expect_gt(calibration$ratio_total, 0.85)
  expect_lt(calibration$ratio_total, 1.15)
  expect_lt(abs(calibration$z_total), 4)
  expect_true(all(
    calibration$ratio_fold > 0.75 & calibration$ratio_fold < 1.33
  ))
  expect_true(all(abs(calibration$z_fold) < 4))
}

# Set the inputs of the trust rules on the folds in `fold`.
set_rule_inputs <- function(
  fit, rmse = NULL, k = NULL, k_u = NULL, fold = 1,
  elpd = NULL, mcse = NULL, gap = NULL
) {
  if (!is.null(rmse)) fit$estimates["rmse", "Estimate"] <- rmse
  if (!is.null(k)) fit$diagnostics$pareto_k[fold] <- k
  if (!is.null(k_u)) fit$diagnostics$pareto_k_u <- k_u
  if (!is.null(elpd)) fit$pointwise[fold, "elpd"] <- elpd
  if (!is.null(mcse)) fit$pointwise[fold, "mcse_elpd"] <- mcse
  if (!is.null(gap)) fit$diagnostics$gap[fold] <- gap
  fit
}

# A fit that passes the rule of its method.
passing_fit <- function(fit) {
  fit$estimates["rmse", "Estimate"] <- 0.5
  if (fit$method == "psis") fit$diagnostics$pareto_k[] <- 0
  if (fit$method == "mixis") fit$diagnostics$pareto_k_u <- 0
  if (fit$method == "cv_bridge") {
    fit$pointwise[, "mcse_elpd"] <- 0.1
    fit$diagnostics$gap[] <- 0
  }
  fit
}
