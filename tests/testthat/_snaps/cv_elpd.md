# print.cv_elpd() output is stable

    Code
      print(cv_psis(LLmat, chain_id = rep(1:2, each = 500)))
    Output
      
      Computed from 1000 posterior draws and 32 folds using psis.
      
           Estimate
      elpd   -83.59
      mcse     0.14
      bias     0.01
      rmse     0.14
      95% MC interval of elpd: [-83.88, -83.31]
      ------
      
      All Pareto k estimates are good (k < 0.67).
      See help('pareto-k-diagnostic') for details.

# cv_elpd warnings are stable for the call and print()

    Code
      fit <- cv_brute_force(ll_fold)
    Condition
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE is 2.41 nat (>= 1). See
      help('cv_brute_force') for details.
    Code
      print(fit)
    Output
      
      Computed from 100 posterior draws and 20 folds using brute_force.
      
           Estimate
      elpd  -222.66
      mcse     1.79
      bias    -1.61
      rmse     2.41
      95% MC interval of elpd: [-226.17, -217.53]
      ------
      The elpd estimate cannot be trusted: the predicted RMSE is 2.41 nat (>= 1). See
      help('cv_brute_force') for details.

---

    Code
      fit <- cv_mixis(ll_full)
    Condition
      Warning:
      The Pareto k of the common weights u is 0.65 (> 0.5): the common weights have a
      heavy tail. See help('cv_mixis') for details.
    Code
      print(fit)
    Output
      
      Computed from 100 posterior draws and 20 folds using mixis.
      
           Estimate
      elpd  -216.21
      mcse     0.34
      bias     0.14
      rmse     0.36
      95% MC interval of elpd: [-217.01, -215.55]
      ------
      The Pareto k of the common weights u is 0.65 (> 0.5): the common weights have a
      heavy tail. See help('cv_mixis') for details.

---

    Code
      fit <- cv_bridge(ll_fold, ll_full)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have an MCSE >= 0.3. See
      help('cv_bridge') for details.
    Code
      print(fit)
    Output
      
      Computed from 100 posterior draws and 20 folds using cv_bridge.
      
           Estimate
      elpd  -222.51
      mcse     0.70
      bias     0.00
      rmse     0.70
      95% MC interval of elpd: [-223.88, -221.14]
      ------
      The elpd estimate cannot be trusted: 1 of 20 folds have an MCSE >= 0.3. See
      help('cv_bridge') for details.

---

    Code
      .throw_cv_elpd_warnings(fit)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a Pareto k > 0.5; the
      predicted RMSE is 2 nat (>= 1). See help('cv_psis') for details.
    Code
      print(fit)
    Output
      
      Computed from 100 posterior draws and 20 folds using psis.
      
           Estimate
      elpd  -218.15
      mcse     0.48
      bias     0.35
      rmse     2.00
      95% MC interval of elpd: [-219.45, -217.21]
      ------
      The elpd estimate cannot be trusted: 1 of 20 folds have a Pareto k > 0.5; the
      predicted RMSE is 2 nat (>= 1). See help('cv_psis') for details.
      
      Pareto k diagnostic values:
                               Count Pct.    Min. ESS
      (-Inf, 0.5]   (good)     19    95.00%  70      
         (0.5, 1]   (bad)       0     0.00%  <NA>    
         (1, Inf)   (very bad)  1     5.00%  <NA>    
      See help('pareto-k-diagnostic') for details.

# cv_elpd trust rules fire at their thresholds

    Code
      rules(fits$psis, rmse = 1)
    Condition
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE is 1 nat (>= 1). See
      help('cv_psis') for details.
    Code
      rules(fits$psis, rmse = NA)
    Condition
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE cannot be computed. See
      help('cv_psis') for details.
    Code
      rules(fits$brute_force, rmse = 1)
    Condition
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE is 1 nat (>= 1). See
      help('cv_brute_force') for details.
    Code
      rules(fits$mixis, rmse = 1)
    Condition
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE is 1 nat (>= 1). See
      help('cv_mixis') for details.

---

    Code
      rules(fits$psis, fold = 1:2, k = 0.51)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 2 of 20 folds have a Pareto k > 0.5. See
      help('cv_psis') for details.
    Code
      rules(fits$psis, k = 0.51, rmse = 1)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a Pareto k > 0.5; the
      predicted RMSE is 1 nat (>= 1). See help('cv_psis') for details.

---

    Code
      rules(fits$mixis, k_u = 0.51)
    Condition
      Warning:
      The Pareto k of the common weights u is 0.51 (> 0.5): the common weights have a
      heavy tail. See help('cv_mixis') for details.
    Code
      rules(fits$mixis, k_u = 0.51, rmse = 1)
    Condition
      Warning:
      The Pareto k of the common weights u is 0.51 (> 0.5): the common weights have a
      heavy tail. See help('cv_mixis') for details.
      Warning:
      The elpd estimate cannot be trusted: the predicted RMSE is 1 nat (>= 1). See
      help('cv_mixis') for details.

---

    Code
      rules(fits$cv_bridge, mcse = 0.3)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have an MCSE >= 0.3. See
      help('cv_bridge') for details.
    Code
      rules(fits$cv_bridge, fold = 1:3, mcse = 0.5)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 3 of 20 folds have an MCSE >= 0.3. See
      help('cv_bridge') for details.
    Code
      rules(fits$cv_bridge, gap = 50.01)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a cross-density gap >
      50 nat. See help('cv_bridge') for details.
    Code
      rules(fits$cv_bridge, elpd = -Inf)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a non-finite elpd. See
      help('cv_bridge') for details.
    Code
      rules(fits$cv_bridge, elpd = NA, mcse = NA)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a non-finite elpd. See
      help('cv_bridge') for details.
    Code
      rules(fits$cv_bridge, elpd = NA, mcse = 0.5, gap = 600)
    Condition
      Warning:
      The elpd estimate cannot be trusted: 1 of 20 folds have a non-finite elpd; 1 of
      20 folds have an MCSE >= 0.3; 1 of 20 folds have a cross-density gap > 50 nat.
      See help('cv_bridge') for details.

