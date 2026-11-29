# Cost of the input copy in .invoke().
#
# .invoke() calls every function of a study with copies of its inputs, made
# by a serialize() and unserialize() round trip. This script measures that
# copy on inputs of realistic size, and the share of one study's run time
# that it takes.
#
# Run manually from the package root, against an installed bayesim:
#   R_LIBS=<library> Rscript inst/benchmarks/invoke-copy.R [part]
#
# `part` is "copy" (the round trip alone, the default), "study" (one
# end-to-end run) or "all". To compare the study with the copy switched off,
# install a build whose .invoke() passes list(...) unchanged into a second
# library and run the "study" part with each library.
#
# Size is the serialized size of the input. Time is the median elapsed time of `reps` round trips. Peak memory is the
# largest R heap use during one round trip, beyond the input itself, as
# gc() reports it. On a loaded machine the times say little: compare runs on
# the same idle machine.

args <- commandArgs(trailingOnly = TRUE)
part <- if (length(args)) args[[1L]] else "copy"
library(bayesim)

round_trip <- function(x) unserialize(serialize(list(x), NULL))

draws <- function(p) array(rnorm(4 * 1000 * p), c(1000, 4, p))

holder <- function(payload) {
  # An empty parent, so that only the payload travels with the environment.
  e <- new.env(parent = emptyenv())
  e$payload <- payload
  list(env = e)
}

measure_copy <- function(label, make, reps = 5L) {
  x <- make()
  # The serialized size, which counts what an environment holds.
  size <- as.numeric(length(serialize(x, NULL)))
  gc(reset = TRUE)
  base <- sum(gc()[, 2L])
  gc(reset = TRUE)
  y <- round_trip(x)
  peak <- sum(gc()[, 6L]) - base
  rm(y)
  times <- vapply(seq_len(reps), function(i) {
    system.time(round_trip(x), gcFirst = TRUE)[["elapsed"]]
  }, numeric(1))
  data.frame(
    input = label,
    size_mb = round(size / 1e6, 1),
    copy_s = round(stats::median(times), 4),
    mb_per_s = round(size / 1e6 / stats::median(times)),
    peak_mb = round(peak)
  )
}

if (part %in% c("copy", "all")) {
  cases <- list(
    "draws 4 x 1000 x 100" = function() draws(100),
    "draws 4 x 1000 x 1000" = function() draws(1000),
    "draws 4 x 1000 x 10000" = function() draws(10000),
    "list of 10 draws x 100" = function() replicate(10, draws(100), simplify = FALSE),
    "list of 10 draws x 1000" = function() replicate(10, draws(1000), simplify = FALSE),
    "data frame 1e6 x 10" = function() {
      as.data.frame(replicate(10, rnorm(1e6), simplify = FALSE),
                    col.names = paste0("v", 1:10))
    },
    "env holding draws x 1000" = function() holder(draws(1000)),
    "env holding data frame 1e6 x 10" = function() {
      holder(as.data.frame(replicate(10, rnorm(1e6), simplify = FALSE),
                           col.names = paste0("v", 1:10)))
    }
  )
  rows <- lapply(names(cases), function(nm) measure_copy(nm, cases[[nm]]))
  print(do.call(rbind, rows), row.names = FALSE)
}

# One study: 100 fit jobs. Each fit draws an array of 1,000 parameters, and
# five measurements read it. Each measurement call copies the array once,
# so a run with the copy makes 500 copies of 32 MB besides the copies of the
# data and the contexts. The fit here only draws random numbers; a real fit
# takes longer, so the share of the copy in a real study is smaller.
if (part %in% c("study", "all")) {
  s <- study("copy", data.frame(condition_id = "a"), function(condition, context) 1)
  s <- with_methods(s, m = study_method(function(data, context) {
    list(draws = array(rnorm(4e6), c(1000, 4, 1000)))
  }))
  for (i in 1:5) {
    s <- with_measure(s, paste0("m", i), function(artifacts, context) {
      data.frame(value = mean(artifacts$fit$draws))
    }, needs = "fit")
  }
  times <- vapply(1:3, function(i) {
    path <- tempfile()
    on.exit(unlink(path, recursive = TRUE))
    system.time(run_study(s, 100, path = path, progress = FALSE), gcFirst = TRUE)[["elapsed"]]
  }, numeric(1))
  cat(sprintf(
    "study: 100 jobs x 5 measurements, bayesim from %s: runs %s s, median %.2f s\n",
    dirname(find.package("bayesim")),
    paste(sprintf("%.2f", times), collapse = ", "),
    stats::median(times)
  ))
}
