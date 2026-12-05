# Summarise study results with Monte Carlo standard errors

`summarise_study()` averages measurement or comparison values over
replicates, by condition, method, measurement and target. Each estimate
comes with its Monte Carlo standard error (MCSE).

## Usage

``` r
summarise_study(
  x,
  what = c("measurements", "comparisons"),
  by = NULL,
  target_mcse = NULL
)
```

## Arguments

- x:

  A
  [`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md)
  or
  [`assess_study()`](https://sims1253.github.io/bayesim/reference/assess_study.md)
  result.

- what:

  `"measurements"` or `"comparisons"`.

- by:

  Further columns to group by.

- target_mcse:

  Optional MCSE to aim for. The summary then adds `n_needed`, an
  estimate of the number of replicates that gives this MCSE, and `done`,
  which is `TRUE` when the MCSE is already at most `target_mcse`.

## Value

A data frame with the group columns and `n`, `estimate` and `mcse`.

## Details

For a measurement whose summary is `"rmse"` (see
[`measure_rmse()`](https://sims1253.github.io/bayesim/reference/study-measures.md)),
the values are squared errors; the estimate is the root of their mean,
and its MCSE comes from the delta method. For other measurements, the
estimate is the mean.

Comparisons are summarised per condition. When a comparison returns one
paired difference per dataset, as
[`compare_paired()`](https://sims1253.github.io/bayesim/reference/compare_paired.md)
does, the MCSE is the paired MCSE: the standard deviation of the
differences divided by the square root of their number.
