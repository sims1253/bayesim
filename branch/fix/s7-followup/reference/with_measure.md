# Add a measurement to a study

A measurement runs once for each successful fit. It returns a data
frame, usually with columns `target` and `value`. bayesim adds the
condition, dataset, replicate and method columns and the column
`measurement`.

## Usage

``` r
with_measure(
  study,
  name,
  compute,
  needs = attr(compute, "needs") %||% character(),
  version = "1"
)
```

## Arguments

- study:

  A [`study()`](https://sims1253.github.io/bayesim/reference/study.md)
  declaration.

- name:

  Measurement name.

- compute:

  `function(artifacts, context)`. `artifacts` is a named list with the
  artifacts in `needs`. Each measurement has its own random stream.

- needs:

  Names of the artifacts that `compute` uses: `fit`, `data` or an
  extractor name. Built-in measurements such as
  [`measure_coverage()`](https://sims1253.github.io/bayesim/reference/study-measures.md)
  supply their own default.

- version:

  Version of `compute`.

## Value

The declaration with the measurement added.
