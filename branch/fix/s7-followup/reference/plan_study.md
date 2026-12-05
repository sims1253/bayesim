# Check a study and describe the work

`plan_study()` runs no data generation, fits or measurements. It checks
that every method can supply the artifacts that measurements,
comparisons and retention need, that comparison groups use columns that
results will have, and that every function can be sent to another R
process.

## Usage

``` r
plan_study(study, replicates, seed = 1L, path = NULL)
```

## Arguments

- study:

  A [`study()`](https://sims1253.github.io/bayesim/reference/study.md)
  declaration.

- replicates:

  Number of replicates per condition.

- seed:

  Study seed, a whole number.

- path:

  Optional store directory. When it is given, the plan also counts the
  fits that are done, failed and still to run.

## Value

A `bayesim_study_plan`.
