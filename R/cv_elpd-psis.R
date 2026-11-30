#' Monte Carlo diagnostics of PSIS-LOO
#'
#' @export
#' @param x An \eqn{S \times N} matrix of the log-likelihood at the
#'   posterior draws. A column is a fold: one observation (LOO) or the sum
#'   over a group (LOGO).
#' @param chain_id The chain of each draw. `NULL`: the draws are one chain.
#' @param psis_object An existing [psis()] result for `-x`, with
#'   `r_eff = 1`.
#' @return A `cv_elpd` object, a list with the elements:
#'   * `estimates`: a matrix with the rows `elpd`, `mcse`, `bias` and `rmse`
#'     of the total.
#'   * `pointwise`: a matrix with one row per fold and the columns `elpd`,
#'     `mcse_elpd` and `bias_elpd`.
#'   * `diagnostics`: a list with `pareto_k`, `n_eff` and `r_eff`, the
#'     relative ESS of the influences of each fold, limited to
#'     \eqn{[0.001, 1]}.
#'   * `mc_error`: a list with the 95% `interval` of the exact total elpd.
#'   * `method`: `"psis"`.
#'
#'   The per-fold MCSE is the delta method on the influences of the fold,
#'   divided by `r_eff`. The total MCSE is the infinitesimal jackknife (IJ).
#'   The per-fold bias is \eqn{\mathrm{mcse}_{\mathrm{trunc}}^2 /
#'   (2\, r_{\mathrm{eff}})}, with the truncated-GPD MCSE of the raw ratios.
#'   Their tail is truncated at the 95% quantile of the largest tail draw.
#'
#' @details Trust rule: the estimate is reliable when the predicted RMSE is
#'   below 1 nat and every fold passes the reliability check. The function
#'   warns when the rule fails.
#'
#'   Reliability check: no Pareto \eqn{k} is above the sample size
#'   dependent threshold [ps_khat_threshold()]. The function gives the
#'   Pareto \eqn{k} warning of [psis()], also when `psis_object` is given.
#'
#' @examples
#' LLmat <- example_loglik_matrix()
#' chain_id <- rep(1:2, each = nrow(LLmat) / 2)
#' cv_psis(LLmat, chain_id = chain_id)
#'
cv_psis <- function(x, chain_id = NULL, psis_object = NULL) {
  ll <- .assert_log_lik(x)
  S <- nrow(ll)
  N <- ncol(ll)
  .assert_chain_id(chain_id, S)
  if (is.null(psis_object)) {
    psis_object <- psis(-ll, r_eff = 1)
  } else if (!identical(as.integer(dim(psis_object)), as.integer(dim(ll)))) {
    stop("'psis_object' must have the dimensions of 'x'.", call. = FALSE)
  } else {
    throw_pareto_warnings(pareto_k_values(psis_object), ps_khat_threshold(S))
  }

  lw <- weights(psis_object, log = TRUE)
  elpd <- matrixStats::colLogSumExps(ll + lw)

  per_fold <- lapply(seq_len(N), function(i) {
    .log_mean_diags(-ll[, i], are_log = TRUE)
  })
  mcse_trunc <- vapply(per_fold, `[[`, numeric(1), "mcse")

  # influence of draw s on elpd_i: w_is * (p_is / p_i - 1), summed over folds
  influence <- exp(sweep(ll + lw, 2, elpd)) - exp(lw)
  .collect_warnings({
    r_eff <- apply(influence, 2, .n_eff_of_mean, chain_id = chain_id) / S
    mcse_total <- sqrt(.ij_variance(rowSums(influence), chain_id))
  })
  r_eff <- pmin(pmax(r_eff, 1e-3), 1)
  mcse <- sqrt(colSums(influence^2) / r_eff)

  pointwise <- cbind(
    elpd = elpd, mcse_elpd = mcse, bias_elpd = mcse_trunc^2 / (2 * r_eff)
  )
  diagnostics <- list(
    pareto_k = psis_object$diagnostics$pareto_k,
    n_eff = psis_object$diagnostics$n_eff, r_eff = r_eff
  )
  out <- .cv_elpd_object(pointwise, mcse_total, diagnostics, "psis", S)
  .throw_cv_elpd_warnings(out)
  out
}
