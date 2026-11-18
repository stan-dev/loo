#' Build a validated `cv_elpd` object from the per-fold results
#'
#' @noRd
#' @param pointwise Matrix with the columns `elpd`, `mcse_elpd`, `bias_elpd`.
#' @param mcse_total Total MCSE of the method.
#' @param diagnostics Method-specific list.
#' @param method One of `"psis"`, `"mixis"`, `"brute_force"`, `"cv_bridge"`.
#' @param S Number of draws.
#'
.cv_elpd_object <- function(pointwise, mcse_total, diagnostics, method, S) {
  rownames(pointwise) <- NULL
  mc_error <- .mc_error_summary(mcse_total, sum(pointwise[, "bias_elpd"]))
  estimates <- matrix(
    c(
      sum(pointwise[, "elpd"]), mc_error$mcse_total, mc_error$bias_total,
      mc_error$rmse_pred
    ),
    dimnames = list(c("elpd", "mcse", "bias", "rmse"), "Estimate")
  )
  .validate_cv_elpd(.new_cv_elpd(
    estimates, pointwise, diagnostics,
    list(interval = mc_error$interval), method, c(S, nrow(pointwise))
  ))
}

#' Low-level constructor: no checks
#' @noRd
.new_cv_elpd <- function(
  estimates, pointwise, diagnostics, mc_error, method, dims
) {
  structure(
    list(
      estimates = estimates, pointwise = pointwise,
      diagnostics = diagnostics, mc_error = mc_error, method = method
    ),
    dims = as.integer(dims),
    class = "cv_elpd"
  )
}

#' Check the invariants of a `cv_elpd` object
#' @noRd
.validate_cv_elpd <- function(x) {
  checkmate::assert_matrix(x$pointwise, mode = "numeric")
  required <- c("elpd", "mcse_elpd", "bias_elpd")
  missing <- setdiff(required, colnames(x$pointwise))
  if (length(missing) > 0) {
    stop(
      "Internal error: 'pointwise' lacks ", toString(missing), ".",
      call. = FALSE
    )
  }
  checkmate::assert_choice(
    x$method, c("psis", "mixis", "brute_force", "cv_bridge")
  )
  if (nrow(x$pointwise) != dim(x)[2]) {
    stop(
      "Internal error: 'pointwise' must have one row per fold.",
      call. = FALSE
    )
  }
  x
}

#' Totals of the Monte Carlo error
#'
#' The interval is for the exact elpd, as offsets from the estimate. A
#' positive bias widens it downward.
#'
#' @noRd
#'
.mc_error_summary <- function(mcse_total, bias_total) {
  list(
    mcse_total = mcse_total,
    bias_total = bias_total,
    rmse_pred = sqrt(bias_total^2 + mcse_total^2),
    interval = c(
      lower = -1.96 * mcse_total - max(0, bias_total),
      upper = 1.96 * mcse_total - min(0, bias_total)
    )
  )
}

#' @export
dim.cv_elpd <- function(x) {
  attr(x, "dims")
}

#' @export
print.cv_elpd <- function(x, digits = 2, ...) {
  cat("\n")
  print_dims(x)
  cat("\n")
  print(.fr(as.data.frame(x$estimates), digits), quote = FALSE)
  interval <- round(x$mc_error$interval, digits)
  cat(
    "MC interval of elpd: [", interval[["lower"]], ", ",
    interval[["upper"]], "]\n", sep = ""
  )
  msg <- .cv_elpd_warning_msg(x)
  is_psis <- identical(x$method, "psis")
  if (!is.null(msg) || is_psis) cat("------\n")
  if (!is.null(msg)) cat(msg, "\n", sep = "")
  if (is_psis) {
    k_table <- pareto_k_table(x)
    if (!is.null(msg) && sum(k_table[2:3, "Count"]) > 0) cat("\n")
    print(k_table, digits = digits)
    cat(.k_help())
  }
  invisible(x)
}

#' Warn when the decision rule of the method fails
#' @noRd
.throw_cv_elpd_warnings <- function(x) {
  msg <- .cv_elpd_warning_msg(x)
  if (!is.null(msg)) .warn(msg)
  invisible(x)
}

#' The message for the failed decision rules, or `NULL`
#' @noRd
.cv_elpd_warning_msg <- function(x) {
  N <- dim(x)[2]
  n_of <- function(fails, what) {
    n <- sum(fails, na.rm = TRUE)
    if (n > 0) paste0(n, " of ", N, " folds have ", what)
  }
  rmse <- x$estimates["rmse", "Estimate"]
  rmse_msg <- if (is.na(rmse)) {
    "the predicted RMSE cannot be computed"
  } else if (rmse >= 1) {
    paste0("the predicted RMSE is ", round(rmse, 2), " nat (>= 1)")
  }
  k_u <- x$diagnostics$pareto_k_u
  k_thr <- ps_khat_threshold(dim(x)[1])
  pw <- x$pointwise
  problems <- switch(
    x$method,
    psis = rmse_msg,
    mixis = c(
      n_of(!is.finite(pw[, "elpd"]), "a non-finite elpd"),
      if (isTRUE(k_u > k_thr)) {
        paste0(
          "the Pareto k of the common weights u is ", round(k_u, 2),
          " (> ", round(k_thr, 2), ")"
        )
      },
      rmse_msg
    ),
    brute_force = rmse_msg,
    cv_bridge = c(
      n_of(!is.finite(pw[, "elpd"]), "a non-finite elpd"),
      n_of(pw[, "mcse_elpd"] >= 0.3, "an MCSE >= 0.3"),
      n_of(x$diagnostics$gap > 50, "a cross-density gap > 50 nat")
    )
  )
  if (length(problems) > 0) {
    topic <- paste0("cv_", sub("^cv_", "", x$method))
    msg <- paste0(
      paste(problems, collapse = "; "),
      ". See help('", topic, "') for details."
    )
    msg <- paste0(toupper(substr(msg, 1, 1)), substring(msg, 2))
    paste(strwrap(msg, width = 80), collapse = "\n")
  }
}

#' @export
as.data.frame.cv_elpd <- function(x, ...) {
  as.data.frame(x$pointwise)
}

#' @noRd
.assert_log_lik <- function(x, name = deparse(substitute(x))) {
  checkmate::assert_matrix(
    x, mode = "numeric", min.rows = 1, min.cols = 1, .var.name = name
  )
  validate_log_lik(x)
}

#' A valid `chain_id`: `NULL`, or chains 1 to C of equal length
#' @noRd
.assert_chain_id <- function(
  chain_id, S, name = deparse(substitute(chain_id))
) {
  if (is.null(chain_id)) {
    return(invisible(NULL))
  }
  checkmate::assert_integerish(
    chain_id, len = S, any.missing = FALSE, .var.name = name
  )
  counts <- table(chain_id)
  if (any(counts != counts[[1]])) {
    stop(
      "All chains in '", name, "' must have the same number of draws.",
      call. = FALSE
    )
  }
  if (!setequal(chain_id, seq_along(counts))) {
    stop(
      "'", name, "' must hold the values 1 to the number of chains.",
      call. = FALSE
    )
  }
  invisible(chain_id)
}

#' ESS of the mean of a draw sequence
#'
#' Without `chain_id`, the draws are independent (loo's `r_eff = 1`) and
#' get the number of draws. A constant finite sequence gets the number of
#' draws; its variance is 0 for any ESS. A failed sequence gets `NA`, so
#' that the MCSE is `NA` and not too small.
#'
#' @noRd
.n_eff_of_mean <- function(x, chain_id) {
  if (is.null(chain_id)) {
    return(length(x))
  }
  n_eff <- tryCatch(
    relative_eff(x, chain_id) * length(x),
    error = function(e) NA_real_
  )
  if (is.finite(n_eff) && n_eff > 0) {
    n_eff
  } else if (all(is.finite(x)) && diff(range(x)) < .Machine$double.eps) {
    length(x)
  } else {
    NA_real_
  }
}

#' Variance of an estimate from the influence of each draw
#'
#' \eqn{\mathrm{Var} \approx (S / \mathrm{ESS}(\psi)) \sum_s \psi_s^2}.
#' The ESS accounts for the autocorrelation within the chains.
#'
#' @noRd
#' @param psi Influence of each draw on the estimate; sums to 0.
#' @param chain_id `NULL` or a valid `chain_id`.
#'
.ij_variance <- function(psi, chain_id) {
  sum(psi^2) * length(psi) / .n_eff_of_mean(psi, chain_id)
}
