# Study backends

A backend runs the jobs of
[`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md).
`sequential_backend()` runs them one at a time in this R process.
`mirai_backend()` runs them in parallel on
[mirai](https://mirai.r-lib.org) daemons.

## Usage

``` r
sequential_backend()

mirai_backend(n = NULL, ...)
```

## Arguments

- n:

  Number of daemons to start. With `NULL`, use the daemons that are
  already set with
  [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html).

- ...:

  Further arguments for
  [`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html)
  when `n` is given.

## Value

A `bayesim_backend`.

## Details

With `mirai_backend()`, the study keeps at most two jobs per worker
submitted at a time, and submits the next job as soon as one finishes.
There is no barrier between batches. Each worker writes its record to
the store when its job finishes.

`mirai_backend(n)` starts its daemons with a dispatcher. mirai documents
that a dispatcher queues tasks and sends each to a daemon as the daemon
becomes available, and that without a dispatcher tasks go to the daemons
round-robin and can queue at one daemon while others are idle (see the
section "Dispatcher" of
[`mirai::daemons()`](https://mirai.r-lib.org/reference/daemons.html)).
With daemons that you start yourself without a dispatcher, a job can
therefore wait behind a slow fit. mirai cancels a task only with a
dispatcher
([`mirai::stop_mirai()`](https://mirai.r-lib.org/reference/stop_mirai.html)),
so without one [`close()`](https://rdrr.io/r/base/connections.html)
cannot stop jobs that were submitted.

## Backend contract

A backend is a list of class `bayesim_backend` with a `name` and a
function `open(worker)`. `worker` is a function of one job; it returns a
short list and writes all results to the store itself.
[`open()`](https://rdrr.io/r/base/connections.html) returns a list of:

- `capacity`: the number of jobs that may be submitted at a time.

- `submit(id, job)`: start `worker(job)`. `id` is a string.

- `poll()`: wait until at least one submitted job finishes, then return
  a list of `list(id = , value = )` for the finished jobs. `value` is
  the value of `worker(job)`, or an error object when the job could not
  run.

- [`close()`](https://rdrr.io/r/base/connections.html): stop unfinished
  jobs and free resources.
  [`run_study()`](https://sims1253.github.io/bayesim/reference/run_study.md)
  calls it once, also after an error or an interrupt. Stopping is best
  effort: a job that is already running can finish after
  [`close()`](https://rdrr.io/r/base/connections.html) returns. The
  store stays correct, because every file is written once: a job that
  finishes late publishes a complete result or loses to the one that is
  already there.

A backend must send `worker` to each process once, not with each job: it
contains all the study's functions.
