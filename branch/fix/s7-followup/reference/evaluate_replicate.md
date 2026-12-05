# Run one dataset of a study

`evaluate_replicate()` runs all methods on the dataset of one condition
and replicate, in this R process. An external scheduler can call it for
each dataset, with one shared store. The records are the same that
[`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md)
writes, so either function can continue the other's work.

## Usage

``` r
evaluate_replicate(study, condition_id, replicate, seed = 1L, path = NULL)
```

## Arguments

- study:

  A [`study()`](https://sims1253.github.io/bayesim/reference/study.md)
  declaration.

- condition_id:

  A condition ID of the study.

- replicate:

  A replicate number.

- seed:

  Study seed, a whole number.

- path:

  Store directory. With `NULL`, the run uses a temporary store that is
  deleted when the run ends.

## Value

A list with `attempts`, `measurements` and `comparisons`. The
comparisons are the artifact comparisons only; comparisons of saved
measurements need all datasets, so use
[`assess_study()`](https://sims1253.github.io/bayesim/reference/assess_study.md)
on a full run for them.
