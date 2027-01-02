#' Monte Carlo diagnostics of mixture importance sampling (MixIS)
#'
#' The draws come from the mixture \eqn{q(\theta) \propto p(\theta \mid y)
#' \sum_j \alpha_j / p(y_j \mid \theta)}. With \eqn{m_s = \sum_j \alpha_j /
#' p(y_j \mid \theta^s)}, the weights are \eqn{u_s = 1 / m_s} for the
#' posterior and \eqn{v_{i,s} = u_s / p(y_i \mid \theta^s)} for fold \eqn{i}.
#' The estimate is \eqn{\widehat{\mathrm{elpd}}_i = \log \bar u - \log \bar v_i}.
#'
#' @template cv-diagnostics-reference
#' @export
#' @param x An \eqn{S \times N} matrix of the log-likelihood at the
#'   mixture draws.
#' @param alpha The mixture weights that sampled `x`. `NULL`:
#'   \eqn{\alpha_j = 1}.
#' @param chain_id The chain of each draw. `NULL`: the draws are one chain.
#' @return A `cv_elpd` object, a list with the elements:
#'   * `estimates`: a matrix with the rows `elpd`, `mcse`, `bias` and `rmse`
#'     of the total.
#'   * `pointwise`: a matrix with one row per fold and the columns `elpd`,
#'     `mcse_elpd` and `bias_elpd`.
#'   * `diagnostics`: a list with `pareto_k_u` and `n_eff_u`, the
#'     importance sampling ESS of \eqn{u} (see [mixis_n_eff()]).
#'   * `mc_error`: a list with the 95% `interval` of the exact total elpd.
#'   * `method`: `"mixis"`.
#'
#'   The per-fold MCSE is \eqn{\mathrm{sd}(d_i) / \sqrt{\mathrm{ESS}(d_i)}}
#'   with \eqn{d_{i,s} = u_s / \bar u - v_{i,s} / \bar v_i}. The per-fold
#'   bias is \eqn{(\mathrm{mcse}_{v_i}^2 - \mathrm{mcse}_u^2) / 2}.
#'   The total MCSE is the joint total of
#'   \eqn{u} and all \eqn{v_i}. When an ESS cannot be computed, the MCSE
#'   or the bias that uses it is `NA`. The exception is the ESS of
#'   \eqn{v_i}: the bias then uses \eqn{S}.
#'
#'   When \eqn{\max_s |\log u_s| > 10^{10}}, the mixture fit is degenerate.
#'   The elpd then keeps less than \eqn{10^{-6}} nat of precision. All
#'   values in `pointwise` and the total MCSE are then `NA`.
#'
#' @details Trust rule: the estimate is reliable when the predicted RMSE is
#'   below 1 nat. The function warns when the rule fails.
#'
#'   Reliability check: the function also warns when the Pareto \eqn{k} of
#'   the common weights \eqn{u} is above the sample size dependent threshold
#'   [ps_khat_threshold()]. This warning is not part of the trust rule.
#'
#'   Check the MCMC convergence of the mixture fit first.
#'
#' @examples
#' # real use needs draws from the mixture fitted with `alpha`
#' LLmat <- example_loglik_matrix()
#' chain_id <- rep(1:2, each = nrow(LLmat) / 2)
#' cv_mixis(LLmat, chain_id = chain_id)
#'
cv_mixis <- function(x, alpha = NULL, chain_id = NULL) {
  ll <- .assert_log_lik(x)
  S <- nrow(ll)
  N <- ncol(ll)
  .assert_chain_id(chain_id, S)
  alpha <- .validate_alpha(alpha, N)

  log_u <- -.mixis_log_m(ll, alpha)
  log_v <- log_u - ll
  elpd <- logMeanExp(log_u) - colLogMeanExps(log_v)

  u <- exp(log_u - max(log_u))
  v <- exp(sweep(log_v, 2, matrixStats::colMaxs(log_v)))
  rel_u <- (u - mean(u)) / mean(u)
  rel_v <- sweep(sweep(v, 2, colMeans(v)), 2, colMeans(v), "/")

  .collect_warnings({
    var_u <- .ij_variance(rel_u / S, chain_id, fallback = NA_real_)
    var_v <- apply(rel_v, 2, function(x) .ij_variance(x / S, chain_id))
    mcse <- apply(rel_u - rel_v, 2, function(x) {
      sqrt(.ij_variance(x / S, chain_id, fallback = NA_real_))
    })
    mcse_total <- sqrt(.ij_variance(
      (N * rel_u - rowSums(rel_v)) / S, chain_id, fallback = NA_real_
    ))
  })

  pointwise <- cbind(
    elpd = elpd, mcse_elpd = mcse, bias_elpd = var_v / 2 - var_u / 2
  )
  if (max(abs(log_u)) > 1e10) {
    pointwise[] <- NA_real_
    mcse_total <- NA_real_
  }
  diagnostics <- list(
    pareto_k_u = posterior::pareto_khat(
      log_u, tail = "right", r_eff = 1, are_log_weights = TRUE
    ),
    n_eff_u = psis_n_eff(exp(log_u - matrixStats::logSumExp(log_u)))
  )
  out <- .cv_elpd_object(pointwise, mcse_total, diagnostics, "mixis", S)
  .throw_cv_elpd_warnings(out)
  out
}

#' Balanced mixture weights from a PSIS result
#'
#' \eqn{\alpha_j = \exp(e_j - \max_k e_k)} with the PSIS elpd \eqn{e_j}.
#'
#' @template cv-diagnostics-reference
#' @export
#' @param x A [cv_psis()] result, or a [loo()] result.
#' @return A vector of \eqn{N} weights; the largest is 1.
#'
#' @examples
#' LLmat <- example_loglik_matrix()
#' summary(mixis_alpha(cv_psis(LLmat)))
#'
mixis_alpha <- function(x) {
  elpd <- if (inherits(x, "cv_elpd") && identical(x$method, "psis")) {
    x$pointwise[, "elpd"]
  } else if (inherits(x, "psis_loo")) {
    x$pointwise[, "elpd_loo"]
  } else {
    stop("'x' must be a cv_psis() or a loo() result.", call. = FALSE)
  }
  exp(elpd - max(elpd))
}

#' Predicted ESS of the MixIS weights
#'
#' The draws come from the mixture, and the weights \eqn{u = 1 / m_\alpha}
#' target the posterior. The relative ESS of these weights is
#' \eqn{1 / (E[m_\alpha]\, E[1 / m_\alpha])}, with both expectations over
#' the posterior draws.
#'
#' @template cv-diagnostics-reference
#' @export
#' @param x An \eqn{S \times N} matrix of the log-likelihood at the
#'   posterior draws.
#' @param alpha The candidate mixture weights.
#' @param ndraws The number of mixture draws to sample. `NULL`: \eqn{S}.
#' @return A list: `r_eff`, `n_eff_u`, `pareto_k` (above
#'   [ps_khat_threshold()] of \eqn{S} the prediction is not reliable) and
#'   `ratio` (`r_eff` of `alpha` over that of \eqn{\alpha_j = 1}).
#'
#' @examples
#' LLmat <- example_loglik_matrix()
#' mixis_n_eff(LLmat, alpha = mixis_alpha(cv_psis(LLmat)))
#'
mixis_n_eff <- function(x, alpha, ndraws = NULL) {
  .assert_log_lik(x)
  checkmate::assert_numeric(alpha)
  checkmate::assert_count(ndraws, positive = TRUE, null.ok = TRUE)
  N <- ncol(x)
  alpha <- .validate_alpha(alpha, N)
  if (is.null(ndraws)) {
    ndraws <- nrow(x)
  }
  balanced <- .predicted_mixis_n_eff(x, alpha, ndraws)
  plain <- .predicted_mixis_n_eff(x, rep(1, N), ndraws)
  c(balanced, list(ratio = balanced$r_eff / plain$r_eff))
}

#' \eqn{\log m_s = \log \sum_j \alpha_j / p(y_j \mid \theta^s)}
#' @noRd
.mixis_log_m <- function(ll, alpha) {
  matrixStats::rowLogSumExps(sweep(-ll, 2, log(alpha), "+"))
}

#' Predicted relative ESS, ESS and Pareto k of the MixIS weights
#' @noRd
.predicted_mixis_n_eff <- function(ll, alpha, ndraws) {
  log_m <- .mixis_log_m(ll, alpha)
  r_eff <- exp(-(logMeanExp(log_m) + logMeanExp(-log_m)))
  list(
    r_eff = r_eff, n_eff_u = ndraws * r_eff,
    pareto_k = posterior::pareto_khat(
      log_m, tail = "right", r_eff = 1, are_log_weights = TRUE
    )
  )
}

#' Check the mixture weights; `NULL` gives \eqn{\alpha_j = 1}
#' @noRd
.validate_alpha <- function(alpha, N) {
  if (is.null(alpha)) {
    return(rep(1, N))
  }
  checkmate::assert_numeric(
    alpha, lower = 0, finite = TRUE, any.missing = FALSE, len = N
  )
  if (!any(alpha > 0)) {
    stop("At least one value of 'alpha' must be positive.", call. = FALSE)
  }
  alpha
}
