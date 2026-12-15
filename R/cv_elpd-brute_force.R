#' Monte Carlo diagnostics of brute-force LOO
#'
#' @template cv-diagnostics-reference
#' @export
#' @param x An \eqn{S \times N} matrix. Column \eqn{i} is the
#'   log-likelihood of fold \eqn{i} at the draws of the fit without fold
#'   \eqn{i}.
#' @param log_lik_full An optional \eqn{S \times N} matrix of the
#'   log-likelihood at the full-data draws. Its largest density per fold
#'   truncates the GPD tail in the MCSE, unless it is below the largest
#'   refit draw.
#' @param chain_id The chain of each draw of a refit; the same for every
#'   refit. `NULL`: the draws are one chain.
#' @return A `cv_elpd` object, a list with the elements:
#'   * `estimates`: a matrix with the rows `elpd`, `mcse`, `bias` and `rmse`
#'     of the total.
#'   * `pointwise`: a matrix with one row per fold and the columns `elpd`,
#'     `mcse_elpd` and `bias_elpd`.
#'   * `diagnostics`: a list with `pareto_k` and `r_eff`, the relative ESS
#'     of the likelihood of each fold, limited to \eqn{[0.001, 1]}.
#'   * `mc_error`: a list with the 95% `interval` of the exact total elpd.
#'   * `method`: `"brute_force"`.
#'
#'   The total MCSE is the root sum of squares:
#'   the refits have independent draws.
#'   The per-fold MCSE is the truncated-GPD MCSE, and the per-fold bias is
#'   \eqn{-\mathrm{mcse}^2 / 2}. Without `log_lik_full`, the tail is
#'   truncated only at the 95% quantile of the largest tail draw.
#'
#' @details Trust rule: the estimate is reliable when the predicted RMSE
#'   is below 1 nat. The function warns when the rule fails.
#'
#' @examples
#' set.seed(1)
#' y <- c(rnorm(19), 4)
#' N <- length(y)
#' S <- 1000
#' mu_full <- rnorm(S, mean(y), sqrt(1 / N))
#' log_lik_full <- sapply(y, function(y_i) dnorm(y_i, mu_full, log = TRUE))
#' log_lik_fold <- sapply(seq_len(N), function(i) {
#'   mu_i <- rnorm(S, mean(y[-i]), sqrt(1 / (N - 1)))
#'   dnorm(y[i], mu_i, log = TRUE)
#' })
#' cv_brute_force(log_lik_fold, log_lik_full)
#'
cv_brute_force <- function(x, log_lik_full = NULL, chain_id = NULL) {
  .cv_brute_force(
    x, log_lik_full = log_lik_full, chain_id = chain_id, upper = Inf
  )
}

#' Brute-force core with the family bound
#'
#' @noRd
#' @param upper Bound of \eqn{p(y_i \mid \theta)} per fold, or `Inf`.
#'
.cv_brute_force <- function(
  x, log_lik_full = NULL, chain_id = NULL, upper = Inf
) {
  ll <- .assert_log_lik(x)
  S <- nrow(ll)
  N <- ncol(ll)
  .assert_chain_id(chain_id, S)
  if (!is.null(log_lik_full)) {
    .assert_log_lik(log_lik_full)
    checkmate::assert_matrix(log_lik_full, nrows = S, ncols = N)
  }
  checkmate::assert_numeric(upper, lower = 0, any.missing = FALSE)
  upper <- rep_len(upper, N)
  if (!is.null(log_lik_full)) {
    upper <- pmin(upper, exp(matrixStats::colMaxs(log_lik_full)))
  }

  likelihood <- exp(sweep(ll, 2, matrixStats::colMaxs(ll)))
  r_eff <- .collect_warnings(
    apply(likelihood, 2, .n_eff_of_mean, chain_id = chain_id)
  ) / S
  r_eff <- pmin(pmax(r_eff, 1e-3), 1)
  per_fold <- lapply(seq_len(N), function(i) {
    .log_mean_diags(
      ll[, i], are_log = TRUE, upper = upper[i], r_eff = r_eff[i]
    )
  })
  mcse <- vapply(per_fold, `[[`, numeric(1), "mcse")
  pointwise <- cbind(
    elpd = colLogMeanExps(ll), mcse_elpd = mcse,
    bias_elpd = vapply(per_fold, `[[`, numeric(1), "bias")
  )
  diagnostics <- list(
    pareto_k = vapply(per_fold, `[[`, numeric(1), "pareto_k"),
    r_eff = r_eff
  )
  out <- .cv_elpd_object(
    pointwise, sqrt(sum(mcse^2)), diagnostics, "brute_force", S
  )
  .throw_cv_elpd_warnings(out)
  out
}
