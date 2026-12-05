# Properties of the two seams, on random values and closures from
# property-gen.R. Each case is fixed by its seed; a failure names the seed,
# and gen_case(seed) rebuilds it.
#
# 1. Planning refuses a callback with a message that names the binding, or
#    the callback computes the same result locally, through the capture on
#    the sequential backend, and in a fresh R process.
# 2. Callbacks whose results differ get different keys; one callback built
#    twice gets one key, in this session, in fresh sessions and under the
#    collation locales C and C.UTF-8.
# 3. After .invoke(), nothing the callback did to an input, by R code or by
#    data.table::setattr(), reaches the caller or the next callback, and
#    aliases among the arguments stay aliases inside the call.
#
# The default run is small enough for the core tier. BAYESIM_TEST_TIER=full
# runs many more cases and more fresh processes.

gen_env <- new.env(parent = globalenv())
sys.source(testthat::test_path("property-gen.R"), envir = gen_env)

full <- identical(tolower(Sys.getenv("BAYESIM_TEST_TIER")), "full")
n_cases <- if (full) 600L else 80L
n_backend <- if (full) 60L else 4L
n_fresh <- if (full) 40L else 3L
n_sessions <- if (full) 80L else 12L
base_seed <- 20261129L
seeds <- base_seed + seq_len(n_cases)

case <- function(seed) gen_env$gen_case(seed)

# The message names the callback and the binding; cli may wrap its lines.
refusal <- "Method\\s+\"m\"\\s+\\(fit\\)\\s+captures\\s+`[^`]+`,\\s+which\\s+(cannot\\s+be\\s+sent|is\\s+[0-9,]+\\s+bytes)"

plan_case <- function(c) {
  tryCatch(
    list(
      ok = TRUE,
      cap = bayesim:::.capture_function(c$callback, "Method \"m\" (fit)")
    ),
    error = function(e) list(ok = FALSE, message = conditionMessage(e))
  )
}

test_that("planning refuses a callback by name, or every path computes the same", {
  planned <- list()
  for (seed in seeds) {
    c <- case(seed)
    p <- plan_case(c)
    if (c$expect_refuse) {
      expect_false(p$ok, label = paste("expected refusal of seed", seed))
      expect_match(p$message, refusal, label = paste("refusal of seed", seed))
      next
    }
    expect_true(
      p$ok,
      label = paste("unexpected refusal of seed", seed, ":", p$message)
    )
    local <- c$callback(NULL, NULL)
    captured <- p$cap$fn(NULL, NULL)
    expect_identical(
      captured,
      local,
      label = paste("captured result of seed", seed)
    )
    planned[[length(planned) + 1L]] <- list(seed = seed, local = local)
  }
  # Most shapes are supported, and some are refused.
  expect_gt(length(planned), n_cases / 2)
  expect_lt(length(planned), n_cases)
  for (x in planned[seq_len(min(n_backend, length(planned)))]) {
    c <- case(x$seed)
    s <- study(
      "prop",
      data.frame(condition_id = "a"),
      function(condition, context) 1
    )
    s <- with_methods(s, m = study_method(c$callback))
    s <- with_measure(
      s,
      "p",
      function(artifacts, context) {
        data.frame(value = 1, p = artifacts$fit$p)
      },
      needs = "fit"
    )
    run <- run_study(s, 1, backend = sequential_backend())
    expect_identical(
      run$measurements$p,
      x$local$p,
      label = paste("sequential result of seed", x$seed)
    )
  }
  skip_if_not_installed("callr")
  fresh <- planned[seq_len(min(n_fresh, length(planned)))]
  fns <- lapply(fresh, function(x) {
    bayesim:::.capture_function(case(x$seed)$callback, "f")$fn
  })
  got <- callr::r(
    function(fns, path) {
      library(bayesim)
      e <- new.env(parent = globalenv())
      sys.source(path, envir = e)
      lapply(fns, function(f) f(NULL, NULL))
    },
    list(fns, testthat::test_path("property-gen.R"))
  )
  for (i in seq_along(fresh)) {
    expect_identical(
      got[[i]],
      fresh[[i]]$local,
      label = paste("fresh-process result of seed", fresh[[i]]$seed)
    )
  }
})

key_of <- function(seed) {
  p <- plan_case(case(seed))
  if (p$ok) p$cap$id else NA_character_
}

test_that("callbacks with different results get different keys", {
  results <- character()
  keys <- character()
  for (seed in seeds) {
    c <- case(seed)
    p <- plan_case(c)
    if (!p$ok) {
      next
    }
    results[[as.character(seed)]] <- c$callback(NULL, NULL)$p
    keys[[as.character(seed)]] <- p$cap$id
    # One callback built twice gets one key.
    expect_identical(
      key_of(seed),
      p$cap$id,
      label = paste("second key of seed", seed)
    )
  }
  # Every pair of different results has different keys.
  by_key <- split(results, keys)
  for (k in names(by_key)) {
    expect_length(unique(by_key[[k]]), 1L)
  }
})

test_that("a callback gets the same key in fresh sessions under C and C.UTF-8", {
  skip_if_not_installed("callr")
  some <- seeds[seq_len(n_sessions)]
  here <- vapply(some, key_of, "")
  in_session <- function(locale) {
    callr::r(
      function(seeds, path) {
        library(bayesim)
        e <- new.env(parent = globalenv())
        sys.source(path, envir = e)
        vapply(
          seeds,
          function(seed) {
            c <- e$gen_case(seed)
            tryCatch(
              bayesim:::.capture_function(c$callback, "Method \"m\" (fit)")$id,
              error = function(err) NA_character_
            )
          },
          ""
        )
      },
      list(some, testthat::test_path("property-gen.R")),
      env = c(callr::rcmd_safe_env(), LC_ALL = locale)
    )
  }
  expect_identical(in_session("C"), here)
  expect_identical(in_session("C.UTF-8"), here)
})

test_that("a callback cannot change its inputs for the caller or the next callback, and aliases stay", {
  for (seed in seeds) {
    v <- case(seed)$value
    before <- gen_env$gen_probe(v)
    seen <- bayesim:::.invoke(
      "prop",
      function(a, b) {
        gen_env$gen_mutate(a)
        list(
          same_addr = identical(
            rlang::obj_address(a),
            rlang::obj_address(b$inner)
          ),
          probe_a = gen_env$gen_probe(a),
          probe_b = gen_env$gen_probe(b$inner)
        )
      },
      a = v,
      b = list(inner = v)
    )
    expect_true(
      seen$same_addr,
      label = paste("alias address inside the call for seed", seed)
    )
    expect_identical(
      seen$probe_b,
      seen$probe_a,
      label = paste("alias mutation visibility for seed", seed)
    )
    expect_identical(
      gen_env$gen_probe(v),
      before,
      label = paste("caller's value after the call for seed", seed)
    )
    after <- bayesim:::.invoke("prop", function(a) gen_env$gen_probe(a), a = v)
    expect_identical(
      after,
      before,
      label = paste("next callback's value for seed", seed)
    )
  }
  if (requireNamespace("data.table", quietly = TRUE)) {
    dt <- data.table::data.table(x = 1:3, y = c("a", "b", "c"))
    before_dt <- gen_env$gen_probe(dt)
    seen_dt <- bayesim:::.invoke(
      "prop",
      function(a, b) {
        data.table::set(a, 1L, "x", 99L)
        list(
          same_addr = identical(
            rlang::obj_address(a),
            rlang::obj_address(b$inner)
          ),
          b_x1 = b$inner$x[[1L]]
        )
      },
      a = dt,
      b = list(inner = dt)
    )
    expect_true(seen_dt$same_addr)
    expect_identical(seen_dt$b_x1, 99L)
    expect_identical(gen_env$gen_probe(dt), before_dt)
  }
})
