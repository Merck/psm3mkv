# Calculate probability of having progressed disease under the state transition clock forward model

Calculates membership probability of the progressed disease state at a
given time (vectorized). This probability is from the state transition
clock forward model, according to the given statistical distributions
and parameters.

## Usage

``` r
prob_pd_stm_cf(time, dpam, starting = c(1, 0, 0))
```

## Arguments

- time:

  Time (numeric and vectorized) from baseline.

- dpam:

  List of survival regressions for model endpoints. This must include
  pre-progression death (PPD), time to progression (TTP) and post
  progression survival calculated under the clock forward model
  (PPS-CF).

- starting:

  Vector of membership probabilities (PF, PD, death) at time zero.

## Value

Numeric value

## Examples

``` r
# \donttest{
bosonc <- create_dummydata("flexbosms")
fits <- fit_ends_mods_spl(bosonc)
# Pick out best distribution according to min AIC
params <- list(
  ppd = find_bestfit(fits$ppd, "aic")$fit,
  ttp = find_bestfit(fits$ttp, "aic")$fit,
  pfs = find_bestfit(fits$pfs, "aic")$fit,
  os = find_bestfit(fits$os, "aic")$fit,
  pps_cf = find_bestfit(fits$pps_cf, "aic")$fit,
  pps_cr = find_bestfit(fits$pps_cr, "aic")$fit
)
prob_pd_stm_cf(0:100, params)
#>   [1] 0.000000000 0.057565814 0.102501282 0.140011807 0.171674407 0.198397060
#>   [7] 0.220826314 0.239465930 0.254685037 0.266784766 0.276064683 0.282811536
#>  [13] 0.287293154 0.289761224 0.290444828 0.289555097 0.287285118 0.283812583
#>  [19] 0.279300008 0.273906078 0.267784672 0.261061977 0.253857217 0.246277697
#>  [25] 0.238415816 0.230354187 0.222166013 0.213914934 0.205656094 0.197436960
#>  [31] 0.189298111 0.181273905 0.173393256 0.165680281 0.158154561 0.150831954
#>  [37] 0.143724812 0.136842599 0.130191978 0.123777541 0.117601708 0.111665226
#>  [43] 0.105967334 0.100506018 0.095278434 0.090280061 0.085506349 0.080951915
#>  [49] 0.076610854 0.072476891 0.068543435 0.064818168 0.061264310 0.057890251
#>  [55] 0.054688833 0.051652782 0.048764318 0.046038394 0.043456511 0.041012223
#>  [61] 0.038699059 0.036510765 0.034441297 0.032484820 0.030635716 0.028888589
#>  [67] 0.027238254 0.025679734 0.024208273 0.022819316 0.021508508 0.020271878
#>  [73] 0.019105085 0.018004546 0.016966664 0.015988018 0.015065356 0.014195585
#>  [79] 0.013376699 0.012603990 0.011875814 0.011189667 0.010543176 0.009934096
#>  [85] 0.009360300 0.008819777 0.008310621 0.007831037 0.007379322 0.006953870
#>  [91] 0.006553166 0.006175776 0.005820348 0.005485939 0.005170645 0.004873701
#>  [97] 0.004594040 0.004330667 0.004082608 0.003848972 0.003628914
# }
```
