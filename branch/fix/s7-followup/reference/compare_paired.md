# Paired difference between methods

`compare_paired()` makes a comparison for
[`with_comparison()`](https://sims1253.github.io/bayesim/reference/with_comparison.md).
Within each group, usually one dataset, it subtracts the reference
method's measurement from each other method's, target by target. Because
both methods saw the same data, the differences have a smaller Monte
Carlo error than the difference of two separate means.
[`summarise_study()`](https://sims1253.github.io/bayesim/reference/summarise_study.md)
reports that paired error.

## Usage

``` r
compare_paired(measurement, reference)
```

## Arguments

- measurement:

  Name of the measurement to compare.

- reference:

  Method ID of the reference method.

## Value

A comparison function. Its rows have the columns `method_id`,
`reference`, `target` and `value`. A dataset where the reference failed
gives no rows.
