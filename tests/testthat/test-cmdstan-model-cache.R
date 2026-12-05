# Session model cache for CmdStanFitter. The compiler is mocked, so these
# tests need cmdstanr installed but never compile a Stan program.
skip_if_not_installed("cmdstanr")

test_that("editing a Stan file invalidates the session model cache", {
  withr::local_options(list(bayesim.cmdstan_models = NULL))
  path <- withr::local_tempfile(fileext = ".stan")
  writeLines("parameters { real theta; } model { theta ~ normal(0, 1); }", path)
  compiled <- character()
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL, ...) {
      compiled <<- c(compiled, paste(readLines(stan_file), collapse = "\n"))
      list(code = compiled[[length(compiled)]])
    },
    .package = "cmdstanr"
  )
  fitter <- CmdStanFitter(
    stan_file = path,
    stan_data = function(data_bundle, fit_spec) list()
  )

  first <- bayesim:::.cmdstan_model(fitter)
  # Identical contents are a cache hit: no second compile.
  again <- bayesim:::.cmdstan_model(fitter)
  expect_identical(again, first)
  expect_length(compiled, 1L)

  # Changed contents at the same path must compile the new program.
  writeLines(
    "parameters { real theta; } model { theta ~ normal(10, 1); }",
    path
  )
  second <- bayesim:::.cmdstan_model(fitter)
  expect_length(compiled, 2L)
  expect_false(identical(first$code, second$code))
  expect_match(second$code, "normal(10, 1)", fixed = TRUE)
})

test_that("restoring an earlier Stan file compiles it again (A -> B -> A)", {
  withr::local_options(list(bayesim.cmdstan_models = NULL))
  path <- withr::local_tempfile(fileext = ".stan")
  code_a <- "parameters { real theta; } model { theta ~ normal(0, 1); }"
  code_b <- "parameters { real theta; } model { theta ~ normal(10, 1); }"
  calls <- list()
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL, ...) {
      calls[[length(calls) + 1L]] <<- list(
        code = paste(readLines(stan_file), collapse = "\n"),
        force_recompile = isTRUE(list(...)$force_recompile)
      )
      list(id = length(calls), code = calls[[length(calls)]]$code)
    },
    .package = "cmdstanr"
  )
  fitter <- CmdStanFitter(
    stan_file = path,
    stan_data = function(data_bundle, fit_spec) list()
  )

  writeLines(code_a, path)
  bayesim:::.cmdstan_model(fitter)
  writeLines(code_b, path)
  bayesim:::.cmdstan_model(fitter)
  writeLines(code_a, path)
  third <- bayesim:::.cmdstan_model(fitter)

  expect_length(calls, 3L)
  expect_identical(third$id, 3L)
  expect_identical(third$code, code_a)
  # Each recompile of a changed file must rebuild the shared executable.
  expect_identical(
    vapply(calls, `[[`, logical(1), "force_recompile"),
    c(FALSE, TRUE, TRUE)
  )
  # Unchanged contents stay a cache hit.
  expect_identical(bayesim:::.cmdstan_model(fitter)$id, 3L)
  expect_length(calls, 3L)
})

test_that("a first compile leaves force_recompile to the cmdstanr default", {
  withr::local_options(list(bayesim.cmdstan_models = NULL))
  path <- withr::local_tempfile(fileext = ".stan")
  writeLines("parameters { real theta; } model { theta ~ normal(0, 1); }", path)
  dots <- list()
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL, ...) {
      dots[[length(dots) + 1L]] <<- list(...)
      list(id = length(dots))
    },
    .package = "cmdstanr"
  )
  fitter <- CmdStanFitter(
    stan_file = path,
    stan_data = function(data_bundle, fit_spec) list()
  )

  bayesim:::.cmdstan_model(fitter)
  # Absent, not FALSE, so options(cmdstanr_force_recompile = TRUE) applies.
  expect_false("force_recompile" %in% names(dots[[1]]))

  writeLines(
    "parameters { real theta; } model { theta ~ normal(10, 1); }",
    path
  )
  bayesim:::.cmdstan_model(fitter)
  expect_length(dots, 2L)
  expect_identical(dots[[2]]$force_recompile, TRUE)
})

test_that("inline stan_code is compiled from a written Stan file", {
  withr::local_options(list(bayesim.cmdstan_models = NULL))
  code <- "parameters { real theta; } model { theta ~ normal(0, 1); }"
  calls <- list()
  local_mocked_bindings(
    cmdstan_model = function(stan_file = NULL, ...) {
      calls[[length(calls) + 1L]] <<- list(
        stan_file = stan_file,
        dots = list(...)
      )
      list(stan_file = stan_file)
    },
    .package = "cmdstanr"
  )
  fitter <- CmdStanFitter(
    stan_code = code,
    stan_data = function(data_bundle, fit_spec) list()
  )

  bayesim:::.cmdstan_model(fitter)
  expect_length(calls, 1L)
  expect_false("stan_code" %in% names(calls[[1]]$dots))
  expect_type(calls[[1]]$stan_file, "character")
  expect_true(file.exists(calls[[1]]$stan_file))
  expect_identical(
    paste(readLines(calls[[1]]$stan_file), collapse = "\n"),
    code
  )

  # A repeat call reuses the cached model.
  bayesim:::.cmdstan_model(fitter)
  expect_length(calls, 1L)
})
