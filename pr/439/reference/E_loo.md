# Compute weighted expectations

The `E_loo()` function computes weighted expectations (means, variances,
quantiles) using the importance weights obtained from the
[PSIS](https://mc-stan.org/loo/pr/439/reference/psis.md) smoothing
procedure. The expectations estimated by the `E_loo()` function assume
that the PSIS approximation is working well. **A small [Pareto
k](https://mc-stan.org/loo/pr/439/reference/pareto-k-diagnostic.md)
estimate is necessary, but not sufficient, for `E_loo()` to give
reliable estimates**. `E_loo()` also computes a function specific Pareto
k diagnostic, which must also be small for a reliable estimate. This
diagnostic is more accurate if the `log_ratios` argument is provided.
See more details below.

## Usage

``` r
E_loo(x, psis_object, ...)

# Default S3 method
E_loo(
  x,
  psis_object,
  ...,
  type = c("mean", "variance", "sd", "quantile"),
  probs = NULL,
  log_ratios = NULL
)

# S3 method for class 'matrix'
E_loo(
  x,
  psis_object,
  ...,
  type = c("mean", "variance", "sd", "quantile"),
  probs = NULL,
  log_ratios = NULL
)
```

## Arguments

- x:

  A numeric vector or matrix.

- psis_object:

  An object returned by
  [`psis()`](https://mc-stan.org/loo/pr/439/reference/psis.md).

- ...:

  Arguments passed to individual methods.

- type:

  The type of expectation to compute. The options are `"mean"`,
  `"variance"`, `"sd"`, and `"quantile"`.

- probs:

  For computing quantiles, a vector of probabilities.

- log_ratios:

  Optionally, a vector or matrix (the same dimensions as `x`) of the raw
  (not smoothed) log ratios from which `psis_object` was computed. If
  working with log-likelihood values, the log ratios are the
  **negative** of those values. If `log_ratios` is specified we are able
  to compute more accurate [Pareto
  k](https://mc-stan.org/loo/pr/439/reference/pareto-k-diagnostic.md)
  diagnostics specific to `E_loo()`. `NA`, `NaN` and `Inf` values give
  an error. `-Inf` values (zero ratios) are allowed.

## Value

A named list with the following components:

- `value`:

  The result of the computation.

  For the matrix method, `value` is a vector with `ncol(x)` elements,
  with one exception: when `type="quantile"` and multiple values are
  specified in `probs` the `value` component of the returned object is a
  `length(probs)` by `ncol(x)` matrix.

  For the default/vector method the `value` component is scalar, with
  one exception: when `type="quantile"` and multiple values are
  specified in `probs` the `value` component is a vector with
  `length(probs)` elements.

- `pareto_k`:

  Function-specific diagnostic.

  For the matrix method it will be a vector of length `ncol(x)`
  containing estimates of the shape parameter \\k\\ of the generalized
  Pareto distribution. For the default/vector method, the estimate is a
  scalar.

  For `type="mean"`, `type="var"`, and `type="sd"`, the returned
  Pareto-k is usually the maximum of the Pareto-k's for the left and
  right tail of \\hr\\ and the right tail of \\r\\, where \\r\\ is the
  importance ratio and \\h=x\\ for `type="mean"` and \\h=x^2\\ for
  `type="var"` and `type="sd"`. If \\h\\ is binary, constant, or not
  finite, or if `type="quantile"`, the returned Pareto-k is the Pareto-k
  for the right tail of \\r\\.

  The Pareto-k for the right tail of \\r\\ is the Pareto-k of
  `psis_object`. If `log_ratios` is not specified when calling
  `E_loo()`, the smoothed log-weights are used to estimate the
  Pareto-k's for the tails of \\hr\\, which may produce optimistic
  estimates.

## Examples

``` r
# \donttest{
if (requireNamespace("rstanarm", quietly = TRUE)) {
# Use rstanarm package to quickly fit a model and get both a log-likelihood
# matrix and draws from the posterior predictive distribution
library("rstanarm")

# data from help("lm")
ctl <- c(4.17,5.58,5.18,6.11,4.50,4.61,5.17,4.53,5.33,5.14)
trt <- c(4.81,4.17,4.41,3.59,5.87,3.83,6.03,4.89,4.32,4.69)
d <- data.frame(
  weight = c(ctl, trt),
  group = gl(2, 10, 20, labels = c("Ctl","Trt"))
)
fit <- stan_glm(weight ~ group, data = d, refresh = 0)
yrep <- posterior_predict(fit)
dim(yrep)

log_ratios <- -1 * log_lik(fit)
dim(log_ratios)

r_eff <- relative_eff(exp(-log_ratios), chain_id = rep(1:4, each = 1000))
psis_object <- psis(log_ratios, r_eff = r_eff, cores = 2)

E_loo(yrep, psis_object, type = "mean")
E_loo(yrep, psis_object, type = "var")
E_loo(yrep, psis_object, type = "sd")
E_loo(yrep, psis_object, type = "quantile", probs = 0.5) # median
E_loo(yrep, psis_object, type = "quantile", probs = c(0.1, 0.9))

# We can get more accurate Pareto k diagnostic if we also provide
# the log_ratios argument
E_loo(yrep, psis_object, type = "mean", log_ratios = log_ratios)
}
#> Loading required package: Rcpp
#> This is rstanarm version 2.32.2
#> - See https://mc-stan.org/rstanarm/articles/priors for changes to default priors!
#> - Default priors may change, so it's safest to specify priors, even if equivalent to the defaults.
#> - For execution on a local, multicore CPU with excess RAM we recommend calling
#>   options(mc.cores = parallel::detectCores())
#> $value
#>  [1] 5.144502 4.963727 5.032725 4.903080 5.083651 5.077839 5.014097 5.105227
#>  [9] 5.013958 5.021728 4.620998 4.728424 4.682842 4.776445 4.531177 4.723500
#> [17] 4.499077 4.643711 4.697261 4.648381
#> 
#> $pareto_k
#>  [1]  0.0711849119  0.1023173025  0.0685845307  0.3689684399  0.0381877650
#>  [6]  0.1088385616  0.1907622232  0.0032792128  0.1050995354  0.0610153946
#> [11]  0.1719028551  0.0025564938  0.0349043191  0.3468166103  0.2606850057
#> [16]  0.1748273609  0.2873260184  0.1013970019 -0.0002869586  0.0986138139
#> 
# }
```
