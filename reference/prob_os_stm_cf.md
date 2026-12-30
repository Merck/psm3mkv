# Calculate probability of being alive under the state transition clock forward model

Calculates membership probability of being alive at a given time
(vectorized). This probability is from the state transition clock
forward model, according to the given statistical distributions and
parameters.

## Usage

``` r
prob_os_stm_cf(time, dpam, starting = c(1, 0, 0))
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
prob_os_stm_cf(0:100, params)
#>   [1] 1.00000000 0.99438184 0.98388719 0.97045959 0.95480239 0.93736452
#>   [7] 0.91847527 0.89839301 0.87733229 0.85547567 0.83298492 0.81000183
#>  [13] 0.78664814 0.76303558 0.73926237 0.71541839 0.69158510 0.66783778
#>  [19] 0.64424511 0.62087991 0.59781748 0.57511207 0.55281702 0.53097920
#>  [25] 0.50963554 0.48881711 0.46854895 0.44885064 0.42973693 0.41121821
#>  [31] 0.39330098 0.37598816 0.35927961 0.34317261 0.32766182 0.31273998
#>  [37] 0.29839795 0.28462518 0.27140965 0.25873851 0.24659790 0.23497328
#>  [43] 0.22384961 0.21321143 0.20304331 0.19332887 0.18405241 0.17519804
#>  [49] 0.16674995 0.15869253 0.15101038 0.14370288 0.13672540 0.13007888
#>  [55] 0.12374913 0.11772220 0.11197396 0.10651337 0.10131621 0.09637061
#>  [61] 0.09166496 0.08718810 0.08292933 0.07887837 0.07502540 0.07136098
#>  [67] 0.06787612 0.06456217 0.06141092 0.05841449 0.05556536 0.05285654
#>  [73] 0.05028081 0.04783185 0.04550343 0.04328962 0.04118479 0.03918355
#>  [79] 0.03728171 0.03547249 0.03375223 0.03211653 0.03056120 0.02908224
#>  [85] 0.02767587 0.02633848 0.02506663 0.02385708 0.02270672 0.02161262
#>  [91] 0.02057197 0.01958214 0.01864058 0.01774524 0.01689314 0.01608250
#>  [97] 0.01531125 0.01457747 0.01387928 0.01321493 0.01258274
# }
```
