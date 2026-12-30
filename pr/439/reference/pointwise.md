# Convenience function for extracting pointwise estimates

Convenience function for extracting pointwise estimates

## Usage

``` r
pointwise(x, estimate, ...)

# S3 method for class 'loo'
pointwise(x, estimate, ...)
```

## Arguments

- x:

  A `loo` object, for example one returned by
  [`loo()`](https://mc-stan.org/loo/pr/439/reference/loo.md),
  [`loo_subsample()`](https://mc-stan.org/loo/pr/439/reference/loo_subsample.md),
  [`loo_approximate_posterior()`](https://mc-stan.org/loo/pr/439/reference/loo_approximate_posterior.md),
  [`loo_moment_match()`](https://mc-stan.org/loo/pr/439/reference/loo_moment_match.md),
  etc.

- estimate:

  Which pointwise estimate to return. By default all are returned. The
  objects returned by the different functions
  ([`loo()`](https://mc-stan.org/loo/pr/439/reference/loo.md),
  [`loo_subsample()`](https://mc-stan.org/loo/pr/439/reference/loo_subsample.md),
  etc.) have slightly different estimates available. Typically at a
  minimum the estimates `elpd_loo`, `looic`, `mcse_elpd_loo`, `p_loo`,
  and `influence_pareto_k` will be available, but there may be others.

- ...:

  Currently ignored.

## Value

A vector of length equal to the number of observations.

## Examples

``` r
x <- loo(example_loglik_array())
pointwise(x, "elpd_loo")
#>  [1] -2.372061 -2.132753 -2.337115 -2.177559 -2.088853 -2.112026 -2.920077
#>  [8] -3.038145 -2.385515 -2.091878 -2.150377 -2.138015 -2.090225 -2.281842
#> [15] -2.241433 -2.448016 -4.517322 -4.989847 -2.330263 -4.711314 -2.466251
#> [22] -2.562429 -2.840078 -2.749285 -2.420631 -2.129354 -2.112638 -2.240633
#> [29] -3.220385 -2.505158 -2.642827 -2.145286
```
