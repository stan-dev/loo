LLarr <- example_loglik_array()
LLmat <- example_loglik_matrix()
LLvec <- LLmat[, 1]
chain_id <- rep(1:2, each = dim(LLarr)[1])
r_eff_mat <- relative_eff(exp(LLmat), chain_id)
r_eff_vec <- relative_eff(exp(LLvec), chain_id = chain_id)
# cores = 1 because forked processes can segfault on CRAN's macOS machines if
# R is linked to Apple's Accelerate/vecLib BLAS, which is not fork-safe
psis_mat <- psis(-LLmat, r_eff = r_eff_mat, cores = 1)
psis_vec <- psis(-LLvec, r_eff = r_eff_vec)

set.seed(123)
x <- matrix(rnorm(length(LLmat)), nrow = nrow(LLmat), ncol = ncol(LLmat))
log_rats <- -LLmat

# matrix method
E_test_mean <- E_loo(x, psis_mat, type = "mean", log_ratios = log_rats)
E_test_var <- E_loo(x, psis_mat, type = "var", log_ratios = log_rats)
E_test_sd <- E_loo(x, psis_mat, type = "sd", log_ratios = log_rats)
E_test_quant <- E_loo(
  x,
  psis_mat,
  type = "quantile",
  probs = 0.5,
  log_ratios = log_rats
)
E_test_quant2 <- E_loo(
  x,
  psis_mat,
  type = "quantile",
  probs = c(0.1, 0.9),
  log_ratios = log_rats
)

# vector method
E_test_mean_vec <- E_loo(
  x[, 1],
  psis_vec,
  type = "mean",
  log_ratios = log_rats[, 1]
)
E_test_var_vec <- E_loo(
  x[, 1],
  psis_vec,
  type = "var",
  log_ratios = log_rats[, 1]
)
E_test_sd_vec <- E_loo(
  x[, 1],
  psis_vec,
  type = "sd",
  log_ratios = log_rats[, 1]
)
E_test_quant_vec <- E_loo(
  x[, 1],
  psis_vec,
  type = "quant",
  probs = 0.5,
  log_ratios = log_rats[, 1]
)
E_test_quant_vec2 <- E_loo(
  x[, 1],
  psis_vec,
  type = "quant",
  probs = c(0.1, 0.5, 0.9),
  log_ratios = log_rats[, 1]
)

# E_loo_khat
khat <- loo:::E_loo_khat.matrix(x, psis_mat, log_rats)

test_that("E_loo return types correct for matrix method", {
  expect_type(E_test_mean, "list")
  expect_named(E_test_mean, c("value", "pareto_k"))
  expect_length(E_test_mean, 2)
  expect_length(E_test_mean$value, ncol(x))
  expect_length(E_test_mean$pareto_k, ncol(x))

  expect_type(E_test_var, "list")
  expect_named(E_test_var, c("value", "pareto_k"))
  expect_length(E_test_var, 2)
  expect_length(E_test_var$value, ncol(x))
  expect_length(E_test_var$pareto_k, ncol(x))

  expect_type(E_test_sd, "list")
  expect_named(E_test_sd, c("value", "pareto_k"))
  expect_length(E_test_sd, 2)
  expect_length(E_test_sd$value, ncol(x))
  expect_length(E_test_sd$pareto_k, ncol(x))

  expect_type(E_test_quant, "list")
  expect_named(E_test_quant, c("value", "pareto_k"))
  expect_length(E_test_quant, 2)
  expect_length(E_test_quant$value, ncol(x))
  expect_length(E_test_quant$pareto_k, ncol(x))

  expect_type(E_test_quant2, "list")
  expect_named(E_test_quant2, c("value", "pareto_k"))
  expect_length(E_test_quant2, 2)
  expect_equal(dim(E_test_quant2$value), c(2, ncol(x)))
  expect_length(E_test_quant2$pareto_k, ncol(x))
})

test_that("E_loo return types correct for default/vector method", {
  expect_type(E_test_mean_vec, "list")
  expect_named(E_test_mean_vec, c("value", "pareto_k"))
  expect_length(E_test_mean_vec, 2)
  expect_length(E_test_mean_vec$value, 1)
  expect_length(E_test_mean_vec$pareto_k, 1)

  expect_type(E_test_var_vec, "list")
  expect_named(E_test_var_vec, c("value", "pareto_k"))
  expect_length(E_test_var_vec, 2)
  expect_length(E_test_var_vec$value, 1)
  expect_length(E_test_var_vec$pareto_k, 1)

  expect_type(E_test_sd_vec, "list")
  expect_named(E_test_sd_vec, c("value", "pareto_k"))
  expect_length(E_test_sd_vec, 2)
  expect_length(E_test_sd_vec$value, 1)
  expect_length(E_test_sd_vec$pareto_k, 1)

  expect_type(E_test_quant_vec, "list")
  expect_named(E_test_quant_vec, c("value", "pareto_k"))
  expect_length(E_test_quant_vec, 2)
  expect_length(E_test_quant_vec$value, 1)
  expect_length(E_test_quant_vec$pareto_k, 1)

  expect_type(E_test_quant_vec2, "list")
  expect_named(E_test_quant_vec2, c("value", "pareto_k"))
  expect_length(E_test_quant_vec2, 2)
  expect_length(E_test_quant_vec2$value, 3)
  expect_length(E_test_quant_vec2$pareto_k, 1)
})

test_that("E_loo.default equal to snapshots", {
  expect_snapshot_value(E_test_mean_vec, style = "serialize")
  expect_snapshot_value(E_test_var_vec, style = "serialize")
  expect_snapshot_value(E_test_sd_vec, style = "serialize")
  expect_snapshot_value(E_test_quant_vec, style = "serialize")
  expect_snapshot_value(E_test_quant_vec2, style = "serialize")
})

test_that("E_loo.matrix equal to snapshots", {
  expect_snapshot_value(E_test_mean, style = "serialize")
  expect_snapshot_value(E_test_var, style = "serialize")
  expect_snapshot_value(E_test_sd, style = "serialize")
  expect_snapshot_value(E_test_quant, style = "serialize")
  expect_snapshot_value(E_test_quant2, style = "serialize")
  expect_equal(
    E_test_mean$pareto_k[1:3],
    c(0.1409299810663230, 0.0425316772687217, 0.1247972184852460),
    tolerance = 1e-6
  )
})

test_that("E_loo throws correct errors and warnings", {
  # warnings
  expect_no_warning(E_loo.matrix(x, psis_mat))
  # no warnings if x is constant, binary, NA, NaN, Inf
  expect_no_warning(E_loo.matrix(x * 0, psis_mat))
  expect_no_warning(E_loo.matrix(0 + (x > 0), psis_mat))
  expect_no_warning(E_loo.matrix(x + NA, psis_mat))
  expect_no_warning(E_loo.matrix(x * NaN, psis_mat))
  expect_no_warning(E_loo.matrix(x * Inf, psis_mat))
  expect_no_warning(E_test <- E_loo.default(x[, 1], psis_vec))
  expect_length(E_test$pareto_k, 1)

  # errors
  expect_error(E_loo(x, 1), "is.psis")
  expect_error(
    E_loo(x, psis_mat, type = "quantile", probs = 2),
    "all(probs > 0 & probs < 1) is not TRUE",
    fixed = TRUE
  )
  expect_error(
    E_loo(rep("a", nrow(x)), psis_vec),
    "is.numeric(x) is not TRUE",
    fixed = TRUE
  )
  expect_error(
    E_loo(1:10, psis_vec),
    "length(x) == dim(psis_object)[1] is not TRUE",
    fixed = TRUE
  )
  expect_error(
    E_loo(cbind(1:10, 1:10), psis_mat),
    "identical(dim(x), dim(psis_object)) is not TRUE",
    fixed = TRUE
  )
})


test_that("weighted quantiles work", {
  .wquant_rapprox <- function(x, w, probs) {
    stopifnot(all(probs > 0 & probs < 1))
    ord <- order(x)
    d <- x[ord]
    ww <- w[ord]
    p <- cumsum(ww) / sum(ww)
    stats::approx(p, d, probs, rule = 2)$y
  }
  .wquant_sim <- function(x, w, probs, n_sims) {
    xx <- sample(x, size = n_sims, replace = TRUE, prob = w / sum(w))
    quantile(xx, probs, names = FALSE)
  }

  set.seed(123)
  pr <- seq(0.025, 0.975, 0.025)

  x1 <- rnorm(100)
  w1 <- rlnorm(100)
  expect_equal(
    .wquant(x1, w1, pr),
    .wquant_rapprox(x1, w1, pr)
  )

  x1 <- rnorm(1e4)
  w1 <- rlnorm(1e4)
  # expect_equal(
  #   .wquant(x1, w1, pr),
  #   .wquant_sim(x1, w1, pr, n_sim = 5e6),
  #   tol = 0.005
  # )

  expect_equal(
    .wquant(x1, rep(1, length(x1)), pr),
    quantile(x1, probs = pr, names = FALSE, type = 4)
  )
})

test_that("E_loo quantiles agree for equal and nearly equal weights", {
  x <- matrix(as.numeric(1:10))
  quantiles <- function(log_ratios) {
    psis_object <- suppressWarnings(psis(log_ratios, r_eff = 1))
    E_loo(x, psis_object, type = "quantile", probs = c(0.1, 0.5, 0.9))$value
  }
  equal <- matrix(0, 10, 1)
  nearly_equal <- equal
  nearly_equal[1] <- -1e-9

  expect_equal(quantiles(equal), matrix(c(1, 5, 9)))
  expect_equal(quantiles(nearly_equal), matrix(c(1, 5, 9)))
})

test_that("E_loo handles negative infinite log ratios", {
  log_ratios <- c(-Inf, seq(-9, 0, length.out = 99))
  psis_object <- suppressWarnings(psis(log_ratios))
  x <- seq_along(log_ratios)

  expect_no_error(out <- E_loo(x, psis_object, log_ratios = log_ratios))
  expect_equal(out$value, sum(weights(psis_object, log = FALSE) * x))
})

test_that("weighted variance works", {
  x <- rnorm(100)
  w <- rep(0.01, 100)
  expect_equal(.wvar(x, w), var(x))
  expect_equal(.wsd(x, w), sqrt(.wvar(x, w)))

  w <- c(rep(0.1, 10), rep(0, 90))
  expect_equal(.wvar(x, w), var(x[w > 0]))

  x <- 1e8 + c(-1, 0, 1)
  expect_equal(.wvar(x, rep(1 / 3, 3)), 1)
})

test_that("E_loo pareto_k does not depend on the scale of x", {
  # posterior::pareto_khat() of h * r also needs the relative tolerance
  k <- E_loo(x, psis_mat, type = "mean", log_ratios = log_rats)$pareto_k
  # with 1e-307, h * r underflows unless the scaling includes h
  for (s in c(1e-20, 1e-200, 1e-307)) {
    k_s <- E_loo(s * x, psis_mat, type = "mean", log_ratios = log_rats)$pareto_k
    expect_equal(k_s, k, tolerance = 1e-10)
  }
})

test_that("E_loo pareto_k for the ratios is the psis() pareto_k", {
  k_psis <- pareto_k_values(psis_mat)
  # quantiles and a binary x use only the k for the ratios
  expect_identical(E_test_quant$pareto_k, k_psis)
  expect_identical(E_test_quant_vec$pareto_k, pareto_k_values(psis_vec))
  k_bin <- E_loo(0 + (x > 0), psis_mat, log_ratios = log_rats)$pareto_k
  expect_identical(k_bin, k_psis)
  # also without log_ratios
  k_quant <- E_loo(x, psis_mat, type = "quantile", probs = 0.5)$pareto_k
  expect_identical(k_quant, k_psis)
  # the k for h * r can only increase the result
  expect_true(all(E_test_mean$pareto_k >= k_psis))
  expect_true(any(E_test_mean$pareto_k > k_psis))
})

test_that("E_loo pareto_k is Inf if the psis() pareto_k is Inf", {
  S <- 1000
  set.seed(1)
  x_cont <- rnorm(S)
  x_bin <- rbinom(S, 1, 0.5)
  lrs <- list(
    # 30 draws have log ratios near the maximum. For the other draws,
    # exp(log_ratios - max(log_ratios)) underflows to 0, so the generalized
    # Pareto fit of the tail fails
    underflow = c(rnorm(30), rnorm(S - 30) - 1e6),
    constant = rep(0, S)
  )
  k_of <- function(...) suppressWarnings(E_loo(...))$pareto_k
  for (nm in names(lrs)) {
    lr <- lrs[[nm]]
    ps <- suppressWarnings(psis(lr, r_eff = 1))
    expect_identical(pareto_k_values(ps), Inf, info = nm)
    expect_identical(k_of(x_cont, ps, log_ratios = lr), Inf, info = nm)
    expect_identical(k_of(x_bin, ps, log_ratios = lr), Inf, info = nm)
    expect_identical(k_of(x_cont, ps), Inf, info = nm)
    expect_identical(
      k_of(x_cont, ps, type = "quantile", probs = 0.5, log_ratios = lr),
      Inf,
      info = nm
    )
  }

  # matrix method: only the first column has an Inf k
  lr_mat <- cbind(lrs$underflow, rnorm(S))
  ps_mat <- suppressWarnings(psis(lr_mat, r_eff = c(1, 1)))
  k_mat <- k_of(cbind(x_cont, x_cont), ps_mat, log_ratios = lr_mat)
  expect_identical(is.finite(k_mat), c(FALSE, TRUE))
  expect_gte(k_mat[2], pareto_k_values(ps_mat)[2])

  # tail too short for the generalized Pareto fit
  lr_short <- rnorm(20)
  ps_short <- suppressWarnings(psis(lr_short, r_eff = 1))
  expect_identical(pareto_k_values(ps_short), Inf)
  expect_identical(k_of(rnorm(20), ps_short, log_ratios = lr_short), Inf)
})

test_that("E_loo pareto_k is the psis() pareto_k if h * r is constant", {
  S <- 1000
  set.seed(1)
  lr <- c(rep(-Inf, S / 2), rnorm(S / 2))
  ps <- suppressWarnings(psis(lr, r_eff = 1))
  # x is not constant, but x * r is 0 for all draws
  x_zero <- c(rnorm(S / 2), rep(0, S / 2))
  expect_no_warning(k <- E_loo(x_zero, ps, log_ratios = lr)$pareto_k)
  expect_true(is.finite(k))
  expect_identical(k, pareto_k_values(ps))
})

test_that("E_loo gives an error if log_ratios has NA, NaN or +Inf", {
  S <- 1000
  set.seed(3)
  lr <- 2 * rexp(S)
  x_cont <- rnorm(S)
  ps <- suppressWarnings(psis(lr, r_eff = 1))
  ps_mat <- suppressWarnings(psis(cbind(lr, lr), r_eff = c(1, 1)))
  x_mat <- cbind(x_cont, x_cont)
  # the errors of psis() for such log ratios
  msg <- "NAs not allowed|finite or -Inf"
  for (v in c(NA, NaN, Inf)) {
    lr_v <- replace(lr, 1, v)
    expect_error(psis(lr_v, r_eff = 1), msg, info = format(v))
    expect_error(E_loo(x_cont, ps, log_ratios = lr_v), msg, info = format(v))
    # matrix method: only the first column has the value
    expect_error(E_loo(x_mat, ps_mat, log_ratios = cbind(lr_v, lr)), msg,
                 info = format(v))
  }
})
