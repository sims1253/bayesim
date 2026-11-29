library(bayesim)

test_that("formula list-columns participate in the public config fingerprint", {
  generator <- function(data_spec, task_ctx) {
    list(
      train = data.frame(y = 1, x = 1),
      test = NULL,
      response = "y",
      true_params = c(x = 1),
      vars_of_interest = "x"
    )
  }
  make_config <- function(formula) {
    fit_grid <- data.frame(model = "gaussian")
    fit_grid$formula <- list(formula)
    simulation_config(
      data_grid = data.frame(n = 1L),
      fit_grid = fit_grid,
      data_generator = generator,
      fitter = LinearRegressionFitter(n_draws = 10L),
      metrics = list(),
      n_replicates = 1L,
      seed = 101L
    )
  }

  expect_false(identical(
    config_fingerprint(make_config(y ~ x)),
    config_fingerprint(make_config(y ~ 1))
  ))
})

test_that("checkpoint recovery falls back after checksum corruption", {
  result_path <- file.path(withr::local_tempdir(), "checksum-fallback")
  fingerprint <- "focused-corruption-test"
  init_checkpoint_dir(result_path, config_fingerprint = fingerprint)

  first <- new_task_result(
    task_id = "d001_f001_r00001",
    status = "success",
    metrics = list(value = 1)
  )
  first_grid <- data.frame(
    task_id = first$task_id,
    status = first$status,
    stop_reason = NA_character_
  )
  write_checkpoint(
    result_path,
    task_grid = first_grid,
    task_results = list(first),
    config_fingerprint = fingerprint
  )

  second <- new_task_result(
    task_id = "d001_f001_r00002",
    status = "success",
    metrics = list(value = 2)
  )
  second_grid <- rbind(
    first_grid,
    data.frame(
      task_id = second$task_id,
      status = second$status,
      stop_reason = NA_character_
    )
  )
  write_checkpoint(
    result_path,
    task_grid = second_grid,
    task_results = list(second),
    config_fingerprint = fingerprint
  )

  latest_meta <- file.path(
    result_path,
    "checkpoints",
    "cp_000002",
    "meta.json"
  )
  expect_true(file.remove(latest_meta))

  recovered <- NULL
  expect_warning(
    recovered <- get_latest_valid_checkpoint(
      result_path,
      config_fingerprint = fingerprint
    ),
    "invalid checksums"
  )
  expect_equal(recovered$checkpoint_id, 1L)
  expect_equal(recovered$results_df$value, 1)
})

test_that("component specs hold only the declared S7 properties", {
  fitter <- LinearRegressionFitter(n_draws = 10L)
  metric <- coverage_metric()
  fitter_spec <- bayesim:::capture_fitter_spec(fitter)
  metric_spec <- bayesim:::capture_metrics_spec(list(metric))[[1]]

  # S7's own bookkeeping attributes differ between S7 versions and must not
  # reach the fingerprint or the run manifest.
  expect_identical(names(fitter_spec$properties), names(S7::props(fitter)))
  expect_identical(names(metric_spec$properties), names(S7::props(metric)))
  expect_no_error(jsonlite::toJSON(
    list(fitter_spec = fitter_spec, metrics_spec = list(metric_spec)),
    auto_unbox = TRUE
  ))

  # A NULL property has no stored value and stays out, as before S7 1.0.0.
  inline <- CmdStanFitter(
    stan_code = "parameters { real theta; } model { theta ~ normal(0, 1); }",
    stan_data = function(data_bundle, fit_spec) list()
  )
  expect_false(
    "stan_file" %in% names(bayesim:::capture_fitter_spec(inline)$properties)
  )
})
