# Calculate probability of post progression survival under the state transition clock forward model

Calculates probability of post progression survival at a given time from
progression (vectorized). This probability is from the state transition
clock forward model, according to the given statistical distributions
and parameters.

## Usage

``` r
prob_pps_cf(ttptimes, ppstimes, dpam)
```

## Arguments

- ttptimes:

  Time (numeric and vectorized) from progression - not time from
  baseline.

- ppstimes:

  Time (numeric and vectorized) of progression

- dpam:

  List of survival regressions for model endpoints. This must include
  post progression survival calculated under the clock forward state
  transition model.

## Value

Vector of the mean probabilities of post-progression survival at each
PPS time, averaged over TTP times.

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
prob_pps_cf(0:100, 0:100, params)
#>   [1] 1.0000000000 0.9269276176 0.8595237789 0.7969373901 0.7387649386
#>   [6] 0.6846795145 0.6343924422 0.5876413769 0.5441848880 0.5037993614
#>  [11] 0.4662769334 0.4314239591 0.3990597917 0.3690157609 0.3411342873
#>  [16] 0.3152680998 0.2912795290 0.2690398660 0.2484287708 0.2293337054
#>  [21] 0.2116493141 0.1952769604 0.1801243594 0.1661052232 0.1531389201
#>  [26] 0.1411501479 0.1300686211 0.1198287734 0.1103694729 0.1016337524
#>  [31] 0.0935685521 0.0861244767 0.0792555639 0.0729190666 0.0670752460
#>  [36] 0.0616871766 0.0567205625 0.0521435633 0.0479266312 0.0440423572
#>  [41] 0.0404653262 0.0371719814 0.0341404970 0.0313506583 0.0287837499
#>  [46] 0.0264224504 0.0242507344 0.0222537809 0.0204178865 0.0187303863
#>  [51] 0.0171795782 0.0157546533 0.0144456308 0.0132432974 0.0121391506
#>  [56] 0.0111253467 0.0101946524 0.0093403990 0.0085564393 0.0078371086
#>  [61] 0.0071771874 0.0065718679 0.0060167221 0.0055076728 0.0050409667
#>  [66] 0.0046131490 0.0042210408 0.0038617170 0.0035324874 0.0032308774
#>  [71] 0.0029546119 0.0027015992 0.0024699168 0.0022577977 0.0020636186
#>  [76] 0.0018858882 0.0017232365 0.0015744058 0.0014382411 0.0013136820
#>  [81] 0.0011997555 0.0010955685 0.0010003015 0.0009132029 0.0008335831
#>  [86] 0.0007608100 0.0006943037 0.0006335326 0.0005780097 0.0005272884
#>  [91] 0.0004809595 0.0004386482 0.0004000111 0.0003647337 0.0003325279
#>  [96] 0.0003031301 0.0002762989 0.0002518132 0.0002294707 0.0002090865
#> [101] 0.0001904912
# }
```
