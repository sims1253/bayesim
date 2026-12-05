# Add a comparison to a study

A comparison runs once for each group of attempts defined by `by`.

## Usage

``` r
with_comparison(
  study,
  name,
  compute,
  by = "dataset_id",
  needs = character(),
  version = "1"
)
```

## Arguments

- study:

  A [`study()`](https://sims1253.github.io/bayesim/reference/study.md)
  declaration.

- name:

  Comparison name.

- compute:

  `function(results, artifacts, context)`. `results` holds the
  measurement rows of the group. `artifacts` is a list by method ID of
  the artifacts in `needs`, for successful fits only. `context$attempts`
  lists every attempt in the group, including failed ones, and
  `context$group` holds the values of `by`.

- by:

  Result columns that define the groups.

- needs:

  Names of the artifacts that `compute` uses.

- version:

  Version of `compute`.

## Value

The declaration with the comparison added.

## Details

A comparison without `needs` uses only measurements. It runs after the
fits, and
[`assess_study()`](https://sims1253.github.io/bayesim/reference/assess_study.md)
runs it again on the measurements that an analysis policy keeps. A
comparison with `needs` uses artifacts. It runs as soon as every method
has been fitted to a dataset, so `by` must include `dataset_id`. Its
result is stored, and artifacts that only it needs are deleted
afterwards.
