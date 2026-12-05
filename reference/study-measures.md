# Built-in measurements

Measurements of parameter recovery for
[`with_measure()`](https://sims1253.github.io/bayesim/reference/with_measure.md).
Each one needs the artifacts `draws` (posterior draws, with one column
per parameter) and `data` (a dataset with a named `truth`, as
[`prior_draws()`](https://sims1253.github.io/bayesim/reference/prior_draws.md)
makes it). It returns one row per parameter, with columns `target` and
`value`.

## Usage

``` r
measure_coverage(level = 0.9)

measure_bias()

measure_rmse()

measure_sbc_rank()
```

## Arguments

- level:

  Interval probability.

## Value

A measurement function with default `needs`.

## Details

- `measure_coverage(level)`: `value` is 1 when the central posterior
  interval holds the truth, otherwise 0.

- `measure_bias()`: `value` is the posterior mean minus the truth.

- `measure_rmse()`: `value` is the squared error of the posterior mean.
  [`summarise_study()`](https://sims1253.github.io/bayesim/reference/summarise_study.md)
  reports the root of its mean.

- `measure_sbc_rank()`: `value` is the rank of the truth among the draws
  divided by the number of draws. When the method is calibrated, it is
  uniform on 0 to 1 and its mean is 0.5. The columns `rank` and `draws`
  hold the rank and the number of draws.
