#' In-sample predictive performance measures
#'
#' @description
#' Compute predictive performance measures on the same data used to fit the
#' model. This is the simplest entry point when you want density scores
#' (`elpd`) and optional distributional or point-prediction metrics in
#' one call.
#'
#' In-sample `elpd` sums the expected log pointwise predictive density (ELPD)
#' over the training observations. Because the model has already seen these
#' data, in-sample scores are **optimistically biased** for predicting future
#' or otherwise unseen observations. For out-of-sample performance, use
#' [loo_pred_measure()], [kfold_pred_measure()], or [test_pred_measure()]
#' instead; see Vehtari's
#' [Cross-validation FAQ](https://users.aalto.fi/~ave/CV-FAQ.html) (Section 4).
#'
#' @inheritParams pred_measure_params
#'
#' @return
#' An object of class `"insample_pred_measure"` and `"pred_measure"`: a list
#' with:
#' \describe{
#'   \item{`estimates`}{Matrix of summary estimates and standard errors (rows
#'     are measures, columns are `Estimate` and `SE`). The row `elpd` is
#'     present when `measures` is `NULL` (default) or names "elpd".}
#'   \item{`pointwise`}{Matrix of observation-level contributions (one column
#'     per measure).}
#' }
#'
#' The attribute `source` is `"insample"`. Attribute `dims` gives posterior
#' draws × observations. Attribute `measure_info` records what `model_compare()`
#' needs to know about each measure; see section below. Use [print()]
#' for a readable summary table.
#'
#' @template measure-info-attribute
#'
#' @details
#' **Input requirements by measure.** Supply only the inputs each measure
#' needs:
#'
#' | Measure | `log_lik` | `y` | `yrep` | `epred` |
#' |:---|:---:|:---:|:---:|:---:|
#' | `elpd`, `mlpd`, `ic` | ✓ | | | |
#' | `rps`, `srps`, `brier` | | ✓ | ✓ | |
#' | `acc`, `bacc` | | ✓ | | ✓ |
#' | `mae`, `mse`, `rmse`, `r2` | | ✓ | | ✓ |
#'
#' "elpd" is the default measure. `mlpd` and `ic` are derived from `elpd`, but
#' requesting them does not add an `elpd` row. Request `ic`, `mlpd`, or other
#' density scores via `measures`, or supply a custom function;
#' see [supported_measures_list] and the
#' [Predictive model performance: Overview of measures](https://mc-stan.org/loo/articles/articles-online-only/overview-measures.html)
#' article for definitions and orientation (higher vs lower is better).
#'
#' **Custom measures.** Build a custom measure with [custom_measure()]. The
#' function must return `estimate`, `se`, and `pointwise`. Only arguments
#' declared in the function signature among `y`, `yrep`, `epred`, `log_lik`, and
#' `log_weights` are supplied automatically.
#'
#' Custom measures are assumed to be on a utility scale (higher is better) in
#' [model_compare()]. Declare a custom loss with `loss = TRUE` in
#' [custom_measure()] so that [model_compare()] converts and ranks it in the
#' right direction.
#'
#' Declare how the standard error of a difference between two models is
#' computed with `se_diff_fun` in [custom_measure()]. It accepts a function,
#' `"sum"`, or `"mean"`. For a measure that declares nothing,
#' [model_compare()] reports an `NA` standard error.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   fit <- brms::brm(
#'     Reaction ~ Days, data = lme4::sleepstudy,
#'     refresh = 0, chains = 2, iter = 1000
#'   )
#'   insample_pred_measure(
#'     log_lik = brms::log_lik(fit),
#'     y = fit$data$Reaction,
#'     yrep = brms::posterior_predict(fit),
#'     epred = brms::posterior_epred(fit),
#'     measures = c("rmse", "r2")
#'   )
#' }
#' }
#' \dontrun{
#' # Custom measure (same contract as built-in point-prediction metrics)
#' my_abs_err <- function(y, epred, log_weights = NULL) {
#'   mu <- colMeans(epred)
#'   pw <- abs(y - mu)
#'   list(
#'     estimate = mean(pw),
#'     se = sd(pw) / sqrt(length(pw)),
#'     pointwise = pw
#'   )
#' }
#' # the estimate is the mean of the pointwise values, so declare "mean"
#' my_abs_err <- custom_measure(my_abs_err, name = "my_abs_err", se_diff_fun = "mean")
#' # insample_pred_measure(
#' #   y = y, epred = epred, log_lik = log_lik, measures = my_abs_err
#' # )
#' }
#'
#' @seealso [pred_measure()] to add measures incrementally,
#'   [loo_pred_measure()], [kfold_pred_measure()], [test_pred_measure()],
#'   [supported_measures_list],
#'   [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html)
#'
#' @export
insample_pred_measure <- function(y = NULL, yrep = NULL, epred = NULL,
                                  log_lik = NULL, measures = NULL) {
  do_pred_measure(
    y = y,
    yrep = yrep,
    epred = epred,
    log_lik = log_lik,
    measures = measures,
    predperf = NULL,
    loo = NULL,
    kfold = NULL,
    psis_object = NULL,
    save_psis = FALSE,
    source = "insample"
  )
}

#' PSIS-LOO predictive performance measures
#'
#' @description
#' Estimate out-of-sample predictive performance with **PSIS-LOO**
#' (Pareto-smoothed importance sampling leave-one-out cross-validation).
#' PSIS-LOO approximates exact LOO-CV without refitting the model once per
#' observation: each held-out point is scored by reweighting the full-data
#' posterior draws.
#'
#' With the default `measures = NULL`, the result holds `elpd_loo`, the LOO
#' estimate of expected log pointwise predictive density (ELPD), and `p_loo`
#' (effective number of parameters, the difference between in-sample and LOO
#' log predictive density). `p_loo` is reported together with `elpd_loo`.
#' See [loo::loo()] and the
#' [Cross-validation FAQ](https://users.aalto.fi/~ave/CV-FAQ.html) for
#' interpretation.
#'
#' @inheritParams pred_measure_params
#'
#' @return
#' An object of class `"loo_pred_measure"`, `"pred_measure"`, and `"loo"`.
#' When a `loo` object is supplied, additional classes from that object are
#' inherited (e.g. `"psis_loo"`). In addition to `estimates` and
#' `pointwise`, the list may contain:
#' \describe{
#'   \item{`diagnostics`}{PSIS diagnostics, including Pareto \eqn{\hat{k}} in
#'     `diagnostics$pareto_k`. A value above the sample-size dependent
#'     threshold \eqn{\min(1 - 1 / \log_{10}(S), 0.7)}, where \eqn{S} is the
#'     number of draws, suggests an unreliable LOO estimate for that
#'     observation. The `print()` method reports the threshold it used.}
#'   \item{`log_weights`}{Normalized log importance weights used for LOO
#'     scoring.}
#'   \item{`psis_object`}{Stored when `save_psis = TRUE`; needed to add
#'     further measures with [pred_measure()] without recomputing weights.}
#' }
#'
#' Measure names carry a `_loo` suffix (e.g. `elpd_loo`, `rps_loo`).
#'
#' @template measure-info-attribute
#'
#' @details
#' **Three input patterns:**
#'
#' \describe{
#'   \item{Precomputed `loo` object}{`loo_pred_measure(loo = loo_fit, ...)`.
#'     Run [loo::loo()] with `save_psis = TRUE`.}
#'   \item{`log_lik` + `psis_object`}{Pass both when you have already computed
#'     PSIS weights separately.}
#'   \item{`log_lik` only}{PSIS weights are computed internally from `log_lik`.}
#' }
#'
#' If you corrected the `loo` object after PSIS, pass it as `loo`.
#' For example, `loo_moment_match()` or `brms::reloo()`.
#'
#' For distributional and point-prediction measures (`rps`, `r2`, etc.),
#' supply `y`, `yrep`, and/or `epred` as for [insample_pred_measure()]. When
#' adding measures incrementally, call [pred_measure()] with `x` set to
#' an existing result; use `save_psis = TRUE` on the initial call so weights
#' are stored.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   fit <- brms::brm(
#'     Reaction ~ Days, data = lme4::sleepstudy,
#'     refresh = 0, chains = 2, iter = 1000
#'   )
#'   loo_fit <- loo::loo(fit, save_psis = TRUE)
#'   loo_pred_measure(
#'     loo = loo_fit,
#'     y = fit$data$Reaction,
#'     yrep = brms::posterior_predict(fit),
#'     measures = c("rmse", "r2")
#'   )
#' }
#' }
#'
#' @seealso [insample_pred_measure()], [pred_measure()], [loo::loo()],
#'   [supported_measures_list],
#'   [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html)
#'
#' @export
loo_pred_measure <- function(y = NULL, yrep = NULL, epred = NULL,
                             log_lik = NULL, measures = NULL, loo = NULL,
                             psis_object = NULL, save_psis = FALSE) {
  .validate_psis_object(psis_object)
  do_pred_measure(
    y = y,
    yrep = yrep,
    epred = epred,
    log_lik = log_lik,
    log_lik_test = NULL,
    measures = measures,
    predperf = NULL,
    loo = loo,
    kfold = NULL,
    psis_object = psis_object,
    save_psis = save_psis,
    source = "loo"
  )
}

#' K-fold cross-validation predictive performance measures
#'
#' @description
#' Compute predictive performance measures under **k-fold cross-validation**.
#' K-fold CV holds out groups of observations, refits (or reuses stored fits),
#' and scores the held-out folds.
#'
#' Pass a `kfold` object from [brms::kfold()] (with `save_fits = TRUE` when
#' you need posterior predictions on held-out folds). `elpd_kfold` and
#' `p_kfold` come from the `kfold` object and are reported by default or when
#' `measures` names "elpd";
#' additional measures require the same optional inputs as
#' [insample_pred_measure()]. Pass training `log_lik` only for a custom measure
#' with a `log_lik` argument.
#'
#' @inheritParams pred_measure_params
#'
#' @return
#' An object of class `"kfold_pred_measure"` and `"pred_measure"`, inheriting
#' attributes from the `kfold` object (`K`, `folds`, `fold_type`, etc.). The
#' list contains `estimates` and `pointwise`; measure names carry a `_kfold`
#' suffix (e.g. `elpd_kfold`, `rps_kfold`).
#'
#' @template measure-info-attribute
#'
#' @details
#' For distributional measures on held-out folds, obtain posterior predictions
#' with `brms::kfold_predict()` and pass the resulting `yrep` matrices as
#' `yrep` and/or `epred`. See the sleep-study workflow in
#' [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html).
#'
#' @examples
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   fit <- brms::brm(
#'     Reaction ~ Days, data = lme4::sleepstudy,
#'     refresh = 0, chains = 2, iter = 1000
#'   )
#'   kf <- brms::kfold(fit, K = 5, save_fits = TRUE)
#'   yrep_kf <- brms::kfold_predict(kf, method = "predict")$yrep
#'   epred_kf <- brms::kfold_predict(kf, method = "fitted")$yrep
#'   kfold_pred_measure(
#'     y = fit$data$Reaction,
#'     yrep = yrep_kf,
#'     epred = epred_kf,
#'     kfold = kf,
#'     measures = "rmse"
#'   )
#' }
#' }
#'
#' @seealso [loo_pred_measure()], [insample_pred_measure()], [pred_measure()],
#'   [brms::kfold()], [supported_measures_list],
#'   [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html)
#'
#' @export
kfold_pred_measure <- function(y = NULL, yrep = NULL, epred = NULL,
                               log_lik = NULL, measures = NULL, kfold = NULL) {
  do_pred_measure(
    y = y,
    yrep = yrep,
    epred = epred,
    log_lik = log_lik,
    log_lik_test = NULL,
    measures = measures,
    predperf = NULL,
    loo = NULL,
    kfold = kfold,
    psis_object = NULL,
    save_psis = FALSE,
    source = "kfold"
  )
}

#' Holdout predictive performance measures
#'
#' @description
#' Score predictive performance on **genuinely new (holdout) data** that was
#' not used to fit the model. This mirrors the cross-validation goal of
#' assessing how well a model predicts unseen observations, but with an
#' explicit train/test split rather than LOO or k-fold reweighting.
#'
#' Supply `log_lik_test` from log predictive densities evaluated on the holdout
#' set (e.g. `brms::log_lik(fit, newdata = test_data)`). This is required for
#' `elpd_test`, `mlpd_test` and `ic_test`. Optional distributional and
#' point-prediction measures use observed and predicted values on the test set
#' only. Pass training `log_lik` only for a custom measure with a `log_lik`
#' argument.
#'
#' @inheritParams pred_measure_params
#'
#' @return
#' An object of class `"test_pred_measure"` and `"pred_measure"` with
#' `estimates` and `pointwise`. Measure names carry a `_test` suffix (e.g.
#' `elpd_test`, `rps_test`). Attribute `dims` reflects the test-set size
#' (from `log_lik_test`), not the training data.
#'
#' @template measure-info-attribute
#'
#' @details
#' `elpd_test` is computed from `log_lik_test` on the holdout
#' observations only.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   data <- lme4::sleepstudy
#'   train <- data[1:150, ]
#'   test <- data[151:nrow(data), ]
#'   fit <- brms::brm(
#'     Reaction ~ Days, data = train,
#'     refresh = 0, chains = 2, iter = 1000
#'   )
#'   test_pred_measure(
#'     y = test$Reaction,
#'     yrep = brms::posterior_predict(fit, newdata = test),
#'     epred = brms::posterior_epred(fit, newdata = test),
#'     log_lik_test = brms::log_lik(fit, newdata = test),
#'     measures = c("rmse", "r2")
#'   )
#' }
#' }
#'
#' @seealso [insample_pred_measure()], [loo_pred_measure()],
#'   [kfold_pred_measure()], [pred_measure()], [supported_measures_list],
#'   [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html)
#'
#' @export
test_pred_measure <- function(y = NULL, yrep = NULL, epred = NULL,
                              log_lik = NULL, log_lik_test = NULL,
                              measures = NULL) {
  do_pred_measure(
    y = y,
    yrep = yrep,
    epred = epred,
    log_lik = log_lik,
    log_lik_test = log_lik_test,
    measures = measures,
    predperf = NULL,
    loo = NULL,
    kfold = NULL,
    psis_object = NULL,
    save_psis = FALSE,
    source = "test"
  )
}

#' Add predictive performance measures to an existing result
#'
#' @description
#' Extend a `"pred_measure"` object with additional measures **without
#' recomputing** what is already stored. Use this for interactive exploration
#' or when you first compute `elpd` and later add distributional
#' or point-prediction metrics.
#'
#' Pass the existing object as `x` and supply any inputs newly required
#' by the requested measures (see the input table in
#' [insample_pred_measure()]). The evaluation mode (`"insample"`, `"loo"`,
#' `"kfold"`, or `"test"`) is taken from `x`; LOO paths reuse stored
#' PSIS weights when available.
#'
#' @param x An existing `"pred_measure"` object to update.
#' @inheritParams pred_measure_params
#'
#' @return
#' An updated object of the same class as `x`, with new rows in
#' `estimates` and columns in `pointwise` for each requested measure. Rows
#' already in `x` are not recomputed. If `mlpd` or `ic` needs `elpd` and
#' `x` has no `elpd` column, `elpd` is recomputed from `log_lik` for
#' insample and LOO results. For k-fold and test results this is an error.
#'
#' @details
#' **Typical workflow:**
#'
#' \preformatted{
#' result <- loo_pred_measure(loo = loo_fit, save_psis = TRUE)
#' pred_measure(result, c("rmse", "r2"), y = y, epred = epred)
#' }
#'
#' When extending a LOO result, ensure the initial call used `save_psis = TRUE`
#' (or that `x` already contains a `psis_object`) so LOO weights are
#' available for additional measures.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("brms", quietly = TRUE)) {
#'   fit <- brms::brm(
#'     Reaction ~ Days, data = lme4::sleepstudy,
#'     refresh = 0, chains = 2, iter = 1000
#'   )
#'   result <- insample_pred_measure(
#'     log_lik = brms::log_lik(fit),
#'     y = fit$data$Reaction,
#'     yrep = brms::posterior_predict(fit)
#'   )
#'   pred_measure(
#'     result,
#'     c("rmse", "r2"),
#'     y = fit$data$Reaction,
#'     epred = brms::posterior_epred(fit)
#'   )
#' }
#' }
#'
#' @seealso [insample_pred_measure()], [loo_pred_measure()],
#'   [kfold_pred_measure()], [test_pred_measure()], [supported_measures_list],
#'   [Predictive model performance: Predictive schemes with `pred_measure()`](https://mc-stan.org/loo/articles/articles-online-only/pred-measure-workflow.html)
#'
#' @export
pred_measure <- function(x, measures = NULL, y = NULL, yrep = NULL,
                         epred = NULL, log_lik = NULL, psis_object = NULL,
                         save_psis = FALSE) {
  if (!inherits(x, "pred_measure")) {
    cli::cli_abort(c(
      "{.arg x} must be a {.cls pred_measure} object.",
      "i" = "Got an object of class {.cls {class(x)[1]}}."
    ))
  }
  .validate_psis_object(psis_object)

  do_pred_measure(
    y = y,
    yrep = yrep,
    epred = epred,
    log_lik = log_lik,
    log_lik_test = NULL,
    measures = measures,
    predperf = x,
    loo = NULL,
    kfold = NULL,
    psis_object = psis_object,
    save_psis = save_psis,
    source = attr(x, "source")
  )
}

#' @export
dim.pred_measure <- function(x) {
  attr(x, "dims")
}


#' Define a custom predictive measure
#'
#' Attaches the name, the orientation, and the standard error of the
#' difference to a measure function. Pass the result to the `measures`
#' argument of the `*_pred_measure()` functions.
#'
#' @param fun A function that returns `estimate`, `se`, and `pointwise`. Only
#'   the arguments `y`, `yrep`, `epred`, `log_lik`, and `log_weights` that are
#'   in its signature are supplied. To use other arguments, build `fun` in a
#'   closure (see the examples).
#' @param name A character string. The measure is reported under this name.
#' @param se_diff_fun How [model_compare()] computes the standard error of a
#'   difference: a function `(ref, cmp)`, `"sum"`, `"mean"`, or `NULL`. With
#'   `NULL` (the default), the standard error of the difference is `NA`.
#' @param loss `TRUE` if lower values are better. The default `FALSE` treats
#'   the measure as a utility.
#'
#' @return `fun` with the attributes `measure_name`, `measure_loss`, and
#'   `measure_se_diff`.
#'
#' @examples
#' my_abs_err <- custom_measure(
#'   function(y, epred) {
#'     pw <- abs(y - colMeans(epred))
#'     list(
#'       estimate = mean(pw),
#'       se = sd(pw) / sqrt(length(pw)),
#'       pointwise = pw
#'     )
#'   },
#'   name = "my_abs_err", se_diff_fun = "mean", loss = TRUE
#' )
#'
#' # Extra arguments: create the measure in a closure
#' huber_loss <- function(delta) {
#'   custom_measure(
#'     function(y, epred) {
#'       r <- abs(y - colMeans(epred))
#'       pw <- ifelse(r <= delta, r^2 / 2, delta * (r - delta / 2))
#'       list(
#'         estimate = mean(pw),
#'         se = sd(pw) / sqrt(length(pw)),
#'         pointwise = pw
#'       )
#'     },
#'     name = paste0("huber_", delta), se_diff_fun = "mean", loss = TRUE
#'   )
#' }
#' huber_2 <- huber_loss(delta = 2)
#'
#' @seealso [pred_measure()], [model_compare()]
#' @export
custom_measure <- function(fun, name, se_diff_fun = NULL, loss = FALSE) {
  if (!is.function(fun)) {
    cli::cli_abort("{.arg fun} must be a function.")
  }
  attr(fun, "measure_name") <- name
  attr(fun, "measure_loss") <- loss
  attr(fun, "measure_se_diff") <- se_diff_fun
  .measure_entry_custom(fun)
  fun
}
