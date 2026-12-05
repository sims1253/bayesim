# Run a study

`run_study()` generates the datasets, fits every method, computes the
measurements and comparisons, and returns the results. Each fit is
written to the store as soon as it finishes. A later call with the same
store runs only the work that is missing: new replicates, new methods,
or new measurements on kept artifacts.

## Usage

``` r
run_study(
  study,
  replicates,
  seed = 1L,
  path = NULL,
  backend = sequential_backend(),
  retry = FALSE,
  progress = interactive()
)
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

  Store directory. With `NULL`, the run uses a temporary store that is
  deleted when the run ends.

- backend:

  Where jobs run:
  [`sequential_backend()`](https://sims1253.github.io/bayesim/reference/study-backends.md)
  (the default) or
  [`mirai_backend()`](https://sims1253.github.io/bayesim/reference/study-backends.md).

- retry:

  If `TRUE`, fit failed attempts again.

- progress:

  If `TRUE`, show a progress bar.

## Value

A `bayesim_study_run`: a list with the data frames `attempts`,
`measurements` and `comparisons`, the `study`, the `plan`, the `path`
and `executed`, a data frame of the jobs that this call ran.

## Details

Results do not depend on the backend, the number of workers or the order
in which jobs finish. Several R processes can run the same study on one
store at the same time. A process claims each job before it runs it, so
that the others do other work, and usually each job runs once. A process
that finds a job claimed uses the other process's record as soon as it
is written. When a claim is older than
`getOption("bayesim.claim_timeout")` seconds (default one day), another
process takes the job over. The process that calls `run_study()` reads
the option and passes it to its workers. Taking over a job that is still
running costs only duplicate work: the first record written wins, and
every run uses it.

An error in a method's `fit` is recorded as a failed attempt and the
study continues. A failed attempt is fitted again only by a run with
`retry = TRUE`; a run without it uses the latest failed attempt. A
successful attempt replaces failed ones for every later run. A run
decides at its start which record each fit uses, and reports those
records, also when another process retries a failed fit meanwhile. An
error in any other function stops the run. Records that finished before
the error stay in the store.

A new measurement or comparison of an existing fit needs its artifacts.
When the store did not keep them, the fit runs again on its own stream;
this gives the same fit when the fit depends only on its seed.

## See also

[`summarise_study()`](https://sims1253.github.io/bayesim/reference/summarise_study.md),
[`assess_study()`](https://sims1253.github.io/bayesim/reference/assess_study.md)
