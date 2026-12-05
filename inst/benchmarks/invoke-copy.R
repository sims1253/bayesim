# Cost of the input copy in .invoke().
#
# .invoke() calls every function of a study with copies of its inputs. An
# input without a reference object is duplicated in memory; the inputs that
# hold one are copied together in one serialize() and unserialize() round
# trip. .holds_reference() decides. This script measures what .invoke()
# costs on inputs of realistic size, and the share of one study's run time
# that it takes.
#
# Run manually from the package root, against an installed bayesim:
#   R_LIBS=<library> Rscript inst/benchmarks/invoke-copy.R [part]
#
# `part` is "copy" (the cost per input, the default), "study" (one
# end-to-end run) or "all". To compare builds, install each into its own
# library, for example one that serializes every input, and run the script
# with each library.
#
# Columns of the "copy" part:
#   size_mb       serialized size of the input, which counts what an
#                 environment holds
#   invoke_s      median elapsed time of `reps` calls of .invoke() with the
#                 input and a function that does nothing
#   peak_mb       largest R heap use during one such call, beyond the input
#                 itself, as gc() reports it
#   predicate_us  median time of .holds_reference() on the input, in
#                 microseconds, when the build has it
#   reference     what .holds_reference() says of it: TRUE takes the
#                 serialize() path, FALSE the memory copy (or, in a build
#                 before e24c4a0, no copy at all)
#
# On a loaded machine the times say little: compare runs on the same idle
# machine.

args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args)) args[[1L]] else "copy"
library(bayesim)

draws <- function(p) array(rnorm(4 * 1000 * p), c(1000, 4, p))

holder <- function(payload) {
  # An empty parent, so that only the payload travels with the environment.
  e <- new.env(parent = emptyenv())
  e$payload <- payload
  list(env = e)
}

invoke_fn <- get(".invoke", asNamespace("bayesim"))
invoke <- function(x) invoke_fn("benchmark", function(v) NULL, v = x)
predicate <- if (exists(".holds_reference", asNamespace("bayesim"))) {
  get(".holds_reference", asNamespace("bayesim"))
}

measure_copy <- function(label, make, reps = 5L) {
  x <- make()
  if (is.null(x)) {
    return(NULL)
  }
  size <- as.numeric(length(serialize(x, NULL)))
  gc(reset = TRUE)
  base <- sum(gc()[, 2L])
  gc(reset = TRUE)
  invoke(x)
  peak <- sum(gc()[, 6L]) - base
  times <- vapply(
    seq_len(reps),
    function(i) {
      system.time(invoke(x), gcFirst = TRUE)[["elapsed"]]
    },
    numeric(1)
  )
  us <- NA_real_
  copied <- NA
  if (!is.null(predicate)) {
    n <- 1000L
    us <- stats::median(vapply(
      1:5,
      function(i) {
        system.time(
          for (j in seq_len(n)) {
            predicate(x)
          }
        )[["elapsed"]] /
          n *
          1e6
      },
      numeric(1)
    ))
    copied <- predicate(x)
  }
  data.frame(
    input = label,
    size_mb = round(size / 1e6, 1),
    invoke_s = round(stats::median(times), 4),
    peak_mb = round(peak),
    predicate_us = round(us, 1),
    reference = copied
  )
}

if (part %in% c("copy", "all")) {
  cases <- list(
    "draws 4 x 1000 x 100" = function() draws(100),
    "draws 4 x 1000 x 1000" = function() draws(1000),
    "draws 4 x 1000 x 10000" = function() draws(10000),
    "list of 10 draws x 100" = function() {
      replicate(10, draws(100), simplify = FALSE)
    },
    "list of 10 draws x 1000" = function() {
      replicate(10, draws(1000), simplify = FALSE)
    },
    "data frame 1e6 x 10" = function() {
      as.data.frame(
        replicate(10, rnorm(1e6), simplify = FALSE),
        col.names = paste0("v", 1:10)
      )
    },
    "data.table 1e6 x 10" = function() {
      if (!requireNamespace("data.table", quietly = TRUE)) {
        return(NULL)
      }
      data.table::as.data.table(replicate(10, rnorm(1e6), simplify = FALSE))
    },
    "env holding draws x 1000" = function() holder(draws(1000)),
    "env holding data frame 1e6 x 10" = function() {
      holder(as.data.frame(
        replicate(10, rnorm(1e6), simplify = FALSE),
        col.names = paste0("v", 1:10)
      ))
    }
  )
  rows <- lapply(names(cases), function(nm) measure_copy(nm, cases[[nm]]))
  print(do.call(rbind, rows), row.names = FALSE)
}

# One study: 100 fit jobs. Each fit draws an array of 1,000 parameters, and
# five measurements read it, so each run copies the array 500 times
# besides the data and the contexts. The fit here only draws random numbers; a real fit
# takes longer, so the share of the copy in a real study is smaller.
if (part %in% c("study", "all")) {
  s <- study(
    "copy",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  s <- with_methods(
    s,
    m = study_method(function(data, context) {
      list(draws = array(rnorm(4e6), c(1000, 4, 1000)))
    })
  )
  for (i in 1:5) {
    s <- with_measure(
      s,
      paste0("m", i),
      function(artifacts, context) {
        data.frame(value = mean(artifacts$fit$draws))
      },
      needs = "fit"
    )
  }
  times <- vapply(
    1:3,
    function(i) {
      path <- tempfile()
      on.exit(unlink(path, recursive = TRUE))
      system.time(
        run_study(s, 100, path = path, progress = FALSE),
        gcFirst = TRUE
      )[["elapsed"]]
    },
    numeric(1)
  )
  cat(sprintf(
    "study: 100 jobs x 5 measurements, bayesim from %s: runs %s s, median %.2f s\n",
    dirname(find.package("bayesim")),
    paste(sprintf("%.2f", times), collapse = ", "),
    stats::median(times)
  ))
}
