#' Truncated-GPD MCSE and Jensen bias of a log mean
#'
#' The estimate is \eqn{\log \bar z} with \eqn{\bar z = S^{-1} \sum_s z^s}.
#' The upper tail of \eqn{z^s} gets a generalized Pareto fit. The variance
#' of \eqn{z} combines the empirical bulk with the moments of the fitted
#' tail, truncated at the smaller of the bound `upper` and the 95%
#' quantile \eqn{\tau_M} of the largest of the \eqn{M} tail draws.
#'
#' @noRd
#' @param x A vector of draws of \eqn{z^s}.
#' @param are_log `TRUE` if `x` holds \eqn{\log z^s}.
#' @param upper Upper bound of \eqn{z^s}, on the scale of \eqn{z}. `Inf`
#'   leaves only \eqn{\tau_M}. A bound below the largest draw is dropped.
#' @param r_eff Relative ESS of \eqn{z}; divides \eqn{S} in the variance.
#' @return A list with `mcse`, `bias` (\eqn{-\mathrm{mcse}^2/2}), `pareto_k`,
#'   `sigma`, `threshold`, `tau_eff` and `truncation` (`"none"`,
#'   `"tail_quantile"` or `"physical"`). `sigma` and `threshold` are on the
#'   scale of \eqn{z / \max_s z^s}. All values are `NA` when \eqn{S < 50},
#'   when `x` is not finite, or when the tail cannot be fitted.
#'
.log_mean_diags <- function(x, are_log = FALSE, upper = Inf, r_eff = 1) {
  log_z <- if (are_log) x else log(x)
  S <- length(log_z)
  if (S < 50 || !all(is.finite(log_z))) {
    return(.log_mean_diags_na())
  }

  log_z <- sort(as.vector(log_z))
  log_max <- log_z[S]
  tail_len <- min(floor(0.2 * S), floor(3 * sqrt(S)))
  log_u <- log_z[max(S - tail_len, 1)]
  y <- .exceed_log(log_z, log_u, log_max)
  fit <- .fit_right_tail(y, tail_len)
  if (is.null(fit)) {
    return(.log_mean_diags_na())
  }
  if (log(upper) < log_max - 1e-12 * max(1, abs(log_max))) {
    upper <- Inf
  }
  upper <- .exceed_log(log(upper), log_u, log_max)
  tail_moments <- .truncated_gpd_moments(
    fit$k, fit$sigma, 0, upper, fit$tail_len
  )

  share <- fit$tail_len / S
  bulk <- y[seq_len(S - fit$tail_len)] * exp(-tail_moments$log_scale)
  mean_bulk <- mean(bulk)
  var_bulk <- mean((bulk - mean_bulk)^2)
  mean_y <- (1 - share) * mean_bulk + share * tail_moments$mean
  var_z <- (1 - share) * var_bulk + share * tail_moments$var +
    share * (1 - share) * (mean_bulk - tail_moments$mean)^2
  mean_z <- exp(log_u - log_max - tail_moments$log_scale) + mean_y

  mcse <- sqrt(var_z / (S * r_eff)) / mean_z
  if (!is.finite(mcse) || mean_z <= 0) {
    return(.log_mean_diags_na())
  }
  list(
    mcse = mcse,
    bias = -mcse^2 / 2,
    pareto_k = fit$k,
    sigma = fit$sigma,
    threshold = exp(log_u - log_max),
    tau_eff = tail_moments$tau_eff,
    truncation = tail_moments$truncation
  )
}

#' Difference exp(l - l_max) - exp(l_u - l_max), computed from log values
#' @noRd
.exceed_log <- function(l, l_u, l_max) {
  a <- exp(l_u - l_max)
  d <- l - l_u
  out <- exp(l - l_max) - a
  near <- is.finite(d) & d < 1 & a > 0
  out[near] <- a * expm1(d[near])
  out
}

#' The `NA` result of `.log_mean_diags()`
#' @noRd
.log_mean_diags_na <- function() {
  list(
    mcse = NA_real_, bias = NA_real_, pareto_k = NA_real_, sigma = NA_real_,
    threshold = NA_real_, tau_eff = NA_real_, truncation = NA_character_
  )
}

#' GPD fit to the largest draws
#'
#' @noRd
#' @param z Draws, sorted in increasing order.
#' @param tail_len Number of draws in the tail.
#' @return A list with `k`, `sigma`, `threshold` and `tail_len`; `NULL` when
#'   the tail is too short or the fit fails.
#'
.fit_right_tail <- function(z, tail_len) {
  S <- length(z)
  if (!enough_tail_samples(tail_len) || tail_len >= S) {
    return(NULL)
  }
  threshold <- z[S - tail_len]
  exceedances <- z[seq(S - tail_len + 1, S)] - threshold
  exceedances <- exceedances[exceedances > 0]
  if (!enough_tail_samples(length(exceedances))) {
    return(NULL)
  }
  fit <- tryCatch(
    posterior::gpdfit(exceedances, sort_x = FALSE),
    error = function(e) NULL
  )
  if (
    is.null(fit) || !is.finite(fit$k) || !is.finite(fit$sigma) ||
      fit$sigma <= 0
  ) {
    return(NULL)
  }
  list(
    k = fit$k, sigma = fit$sigma, threshold = threshold, tail_len = tail_len
  )
}

#' Mean and variance of a GPD tail, truncated at an upper bound
#'
#' On the standardized scale \eqn{X = 1 + k (z - u) / \sigma}, the tail is
#' \eqn{\mathrm{Pareto}(1, 1/k)}. The truncation point is
#' \eqn{\tau_{\mathrm{eff}} = \min(1 + k (\mathrm{upper} - u) / \sigma,\
#' \tau_M)} with \eqn{\tau_M = (1 - 0.95^{1/M})^{-k}}.
#' Near \eqn{k = 0} the tail is exponential, truncated at `upper`. For a
#' clearly negative \eqn{k} the tail ends at \eqn{u + \sigma / |k|} and is not
#' truncated.
#'
#' @noRd
#' @param k,sigma GPD shape and scale.
#' @param threshold The threshold \eqn{u}.
#' @param upper Upper bound of \eqn{z}, above the threshold, or `Inf`.
#' @param tail_len Number of draws \eqn{M} in the tail.
#' @return A list with `mean` and `var` in units of `exp(log_scale)`,
#'   `log_scale`, `tau_eff` and `truncation`.
#'
.truncated_gpd_moments <- function(k, sigma, threshold, upper, tail_len) {
  if (abs(k) < 1e-3) {
    return(.truncated_exponential_moments(sigma, threshold, upper))
  }
  if (k < 0) {
    return(list(
      mean = threshold + sigma / (1 - k),
      var = sigma^2 / ((1 - k)^2 * (1 - 2 * k)),
      log_scale = 0,
      tau_eff = Inf,
      truncation = "none"
    ))
  }
  log_tau_physical <- log1p(k * (upper - threshold) / sigma)
  log_tau_cap <- -k * log(-expm1(log(0.95) / tail_len))
  log_tau <- min(log_tau_physical, log_tau_cap)
  truncation <- if (log_tau_physical < log_tau_cap) {
    "physical"
  } else {
    "tail_quantile"
  }
  moments <- .truncated_pareto_moments(alpha = 1 / k, log_tau = log_tau)
  log_scale <- log(sigma / k) + log_tau
  list(
    mean = threshold * exp(-log_scale) + moments$mean - exp(-log_tau),
    var = moments$var,
    log_scale = log_scale,
    tau_eff = exp(log_tau),
    truncation = truncation
  )
}

#' Mean and variance of an exponential tail, truncated at `upper`
#'
#' The limit \eqn{k \to 0} of the GPD. With \eqn{a = (\mathrm{upper} - u) /
#' \sigma}, the excess has mean \eqn{\sigma (1 - (1 + a) e^{-a}) / (1 - e^{-a})}.
#' For \eqn{a > 700} the truncation has no effect.
#'
#' @noRd
#'
.truncated_exponential_moments <- function(sigma, threshold, upper) {
  a <- (upper - threshold) / sigma
  if (!is.finite(a) || a > 700) {
    return(list(
      mean = threshold + sigma, var = sigma^2, log_scale = 0,
      tau_eff = Inf, truncation = "none"
    ))
  }
  mass <- -expm1(-a)
  m1 <- sigma * (1 - (1 + a) * exp(-a)) / mass
  m2 <- sigma^2 * (2 - (2 + 2 * a + a^2) * exp(-a)) / mass
  list(
    mean = threshold + m1, var = max(m2 - m1^2, 0), log_scale = 0,
    tau_eff = Inf, truncation = "physical"
  )
}

#' Mean and variance of X / tau, with X ~ Pareto(1, alpha) truncated at tau
#'
#' \eqn{E[(X/\tau)^m \mid X \le \tau] = \alpha (\tau^{-m} - \tau^{-\alpha}) /
#' ((\alpha - m)(1 - \tau^{-\alpha}))}, and
#' \eqn{\alpha \tau^{-m} \log \tau / (1 - \tau^{-\alpha})} at \eqn{\alpha = m}.
#'
#' @noRd
#' @param alpha Pareto shape, \eqn{1 / k}.
#' @param log_tau \eqn{\log \tau}, finite and positive.
#' @return A list with `mean` and `var` of \eqn{X / \tau}.
#'
.truncated_pareto_moments <- function(alpha, log_tau) {
  scaled_moment <- function(m) {
    a <- alpha - m
    if (abs(a * log_tau) < 1e-8) {
      exp(-m * log_tau) * log_tau
    } else if (a > 0) {
      exp(-m * log_tau) * -expm1(-a * log_tau) / a
    } else {
      exp(-alpha * log_tau) * expm1(a * log_tau) / a
    }
  }
  mass <- -expm1(-alpha * log_tau)
  m1 <- alpha * scaled_moment(1) / mass
  m2 <- alpha * scaled_moment(2) / mass
  list(mean = m1, var = max(m2 - m1^2, 0))
}
