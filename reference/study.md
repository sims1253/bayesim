# Declare a simulation study

`study()` starts a study declaration. Add methods with
[`with_methods()`](https://sims1253.github.io/bayesim/reference/with_methods.md),
per-fit measurements with
[`with_measure()`](https://sims1253.github.io/bayesim/reference/with_measure.md),
comparisons with
[`with_comparison()`](https://sims1253.github.io/bayesim/reference/with_comparison.md)
and artifacts to keep with
[`with_retention()`](https://sims1253.github.io/bayesim/reference/with_retention.md).
Check the declaration with
[`plan_study()`](https://sims1253.github.io/bayesim/reference/plan_study.md)
and run it with
[`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md).

## Usage

``` r
study(name, conditions, generate, prepare = NULL, version = "1")
```

## Arguments

- name:

  Study name, for printing and reports. The functions of the study do
  not see it, so studies that differ only in name share results in one
  store.

- conditions:

  A data frame with one row per condition. It must have a unique,
  nonempty character column `condition_id`. Atomic columns appear in
  results with the prefix `condition_`. A column named `id` is not
  allowed, because it would appear as `condition_id`.

- generate:

  `function(condition, context)` that returns one dataset. `condition`
  is the condition row as a list. `context` holds `condition`,
  `dataset_id`, `replicate`, `prepared` and `seed`, the first word of
  the function's random stream.

- prepare:

  Optional `function(condition, context)` that runs once per condition.
  Its value is available as `context$prepared` to every other function.

- version:

  Version of `generate` and `prepare`. Change it when they depend on
  something that bayesim cannot see, such as a file.

## Value

A `bayesim_study_declaration`.

## Details

Each dataset is identified by the seed, the condition row, the replicate
number, the value of `prepare` and the generator. All methods see the
same dataset for a condition and replicate.

## Callbacks

Every function of a study (`generate`, `prepare`, methods, extractors,
measurements and comparisons) runs on its own random stream. A function
cannot see what another function did to its inputs: a change that one
function makes to an environment, a closure, a data.table or another
reference object that it was given does not reach any other function, on
any backend.

A key names one result. The store keeps the first value published under
a key, and later runs use it instead of calling the function again. A
function should therefore depend only on its arguments and its random
stream. A generator that reads the clock, a file or a random state of
other software is not deterministic: when the store does not keep the
data (see
[`with_retention()`](https://sims1253.github.io/bayesim/reference/with_retention.md)),
each fit generates its dataset again, so two methods of one dataset can
see different data. Keep `"data"` for such a generator, or change
`version` when what it reads changes.

## See also

[`study_method()`](https://sims1253.github.io/bayesim/reference/study_method.md),
[`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md)

## Examples

``` r
s <- study(
  "normal mean",
  data.frame(condition_id = c("small", "large"), n = c(10, 100)),
  prior_draws(
    prior = function(condition) c(mu = rnorm(1)),
    simulate = function(truth, condition) {
      X <- matrix(1, condition$n, 1, dimnames = list(NULL, "mu"))
      list(X = X, y = rnorm(condition$n, truth[["mu"]]))
    }
  )
)
s <- with_methods(s, conjugate = conjugate_lm())
s <- with_measure(s, "coverage", measure_coverage(0.9))
run <- run_study(s, replicates = 20)
summarise_study(run)
#>   condition_id method_id measurement target  n estimate mcse
#> 1        small conjugate    coverage     mu 20     0.95 0.05
#> 2        large conjugate    coverage     mu 20     1.00 0.00
```
