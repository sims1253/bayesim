# Declare a study method

A method fits a model to one dataset and names the artifacts that
measurements and comparisons may use.

## Usage

``` r
study_method(fit, extract = list(), settings = list(), version = "1")
```

## Arguments

- fit:

  `function(data, context)` that returns a fitted model. `context` adds
  `method_id` and `settings` to the generator's context. An error in
  `fit` is recorded as a failed attempt; the study continues.

- extract:

  A named list of `function(fit, data, context)`. Each one computes an
  artifact from the fit. The names `fit` and `data` are reserved for the
  fit and the dataset.

- settings:

  A named list. It is available as `context$settings`. Atomic settings
  of length one appear in results with the prefix `method_`. A setting
  named `id` is not allowed, because it would appear as `method_id`.

- version:

  Version of `fit` and `extract`. Change it when they depend on
  something that bayesim cannot see, such as a file or a compiled model.

## Value

A `bayesim_study_method`.

## Details

The fit runs on its own random stream. The stream depends on the seed,
the dataset and the method ID, so two methods never share random numbers
and a method gets the same numbers in every run. Functions can run in
other R processes: bayesim copies the values they use from outside
packages, and
[`plan_study()`](https://sims1253.github.io/bayesim/reference/plan_study.md)
stops if a value cannot be copied or is too large.
