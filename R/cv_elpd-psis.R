#' Monte Carlo diagnostics of PSIS-LOO
#'
#' @export
#' @param x An \eqn{S \times N} matrix of the log-likelihood at the
#'   posterior draws. A column is a fold: one observation (LOO) or the sum
#'   over a group (LOGO).
#' @param chain_id The chain of each draw. `NULL`: the draws are one chain.
#' @param r_eff Relative efficiency of each fold, for the per-fold MCSE and
#'   bias only. `NULL`: the ESS of the likelihood over \eqn{S}, limited to
#'   \eqn{[0.001, 1]}.
#' @param psis_object An existing [psis()] result for `-x`, with
#'   `r_eff = 1`.
#' @return A `cv_elpd` object, a list with the elements:
#'   * `estimates`: a matrix with the rows `elpd`, `mcse`, `bias` and `rmse`
#'     of the total.
#'   * `pointwise`: a matrix with one row per fold and the columns `elpd`,
#'     `mcse_elpd` and `bias_elpd`.
#'   * `diagnostics`: a list with `pareto_k`, `n_eff` and `r_eff`.
#'   * `mc_error`: a list with the 95% `interval` of the exact total elpd.
#'   * `method`: `"psis"`.
#'
#'   The per-fold MCSE and the total MCSE are the infinitesimal jackknife
#'   (IJ). The per-fold bias uses the truncated-GPD MCSE of the raw ratios.
#'
#' @details Decision rule: the estimate is reliable when the predicted RMSE
#'   is below 1 nat and no Pareto \eqn{k} is above the sample size
#'   dependent threshold [ps_khat_threshold()]. The function warns about
#'   Pareto \eqn{k}, also when `psis_object` is given, and about the RMSE.
#'
#' @examples
#' LLmat <- example_loglik_matrix()
#' chain_id <- rep(1:2, each = nrow(LLmat) / 2)
#' cv_psis(LLmat, chain_id = chain_id)
#'
cv_psis <- function(x, chain_id = NULL, r_eff = NULL, psis_object = NULL) {
  ll <- .assert_log_lik(x)
  S <- nrow(ll)
  N <- ncol(ll)
  .assert_chain_id(chain_id, S)
  if (is.null(r_eff)) {
    likelihood <- exp(sweep(ll, 2, matrixStats::colMaxs(ll)))
    r_eff <- apply(likelihood, 2, .n_eff_of_mean, chain_id = chain_id) / S
    r_eff <- pmin(pmax(r_eff, 1e-3), 1)
  }
  checkmate::assert_numeric(
    r_eff, lower = 0, finite = TRUE, any.missing = FALSE
  )
  if (!length(r_eff) %in% c(1, N)) {
    stop("'r_eff' must have length 1 or ncol(x).", call. = FALSE)
  }
  r_eff <- rep_len(r_eff, N)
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
  mcse <- sqrt(log1p(colSums(influence^2) / r_eff))
  mcse_total <- sqrt(.ij_variance(rowSums(influence), chain_id))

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
