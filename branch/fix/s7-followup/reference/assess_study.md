# Apply an analysis policy to a study run

A policy keeps or drops measurement rows, for example fits with poor
convergence. `assess_study()` then runs the comparisons of saved
measurements again on the rows that remain. Attempts, including failed
ones, stay visible.

## Usage

``` r
assess_study(run, policy = NULL)
```

## Arguments

- run:

  A
  [`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md)
  result.

- policy:

  `NULL` to keep every row, or `function(measurements, attempts)` that
  returns one `TRUE` or `FALSE` per measurement row.

## Value

A `bayesim_study_assessment`: a list with `measurements` (kept rows),
`excluded`, `attempts`, `comparisons` (computed on the kept rows),
`execution_comparisons` (the stored artifact comparisons) and `study`.
