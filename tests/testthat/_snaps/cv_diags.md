# print.cv_diags() output is stable

    Code
      print(psis_diags(LLmat, chain_id = rep(1:2, each = 500)))
    Output
      Monte Carlo diagnostics (psis): 1000 draws, 32 folds
        elpd total     -83.589
        mcse_total       0.144
        bias_total       0.004
        rmse_pred        0.144
        interval    [-0.287, 0.283]
      First 5 folds:
          elpd mcse_elpd bias_elpd pareto_k
      1 -2.372     0.006     0.000    0.049
      2 -2.133     0.004     0.000   -0.059
      3 -2.337     0.007     0.000    0.069
      4 -2.178     0.004     0.000   -0.051
      5 -2.089     0.004     0.000   -0.116

