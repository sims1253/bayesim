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

test_that("generator default arguments participate in the config fingerprint", {
  gen1 <- function(data_spec, task_ctx, sigma = 1) {
    x <- stats::rnorm(data_spec$n)
    y <- x + stats::rnorm(data_spec$n, sd = sigma)
    list(train = data.frame(y = y, x = x), response = "y")
  }
  gen2 <- gen1
  formals(gen2)$sigma <- 10 # same body, same arg names, different default
  gen3 <- function(data_spec, task_ctx, sigma = 1) {
    x <- stats::rnorm(data_spec$n)
    y <- x + stats::rnorm(data_spec$n, sd = sigma)
    list(train = data.frame(y = y, x = x), response = "y")
  }
  gen4 <- local({
    mu <- 1
    function(data_spec, task_ctx, center = mu) stats::rnorm(data_spec$n, center)
  })
  gen5 <- local({
    mu <- 5
    function(data_spec, task_ctx, center = mu) stats::rnorm(data_spec$n, center)
  })
  make_config <- function(generator) {
    simulation_config(
      data_grid = data.frame(n = 20L),
      fit_grid = data.frame(model = "lm"),
      data_generator = generator,
      fitter = LinearRegressionFitter(n_draws = 10L),
      metrics = list(),
      n_replicates = 1L,
      seed = 42L
    )
  }

  gen_body <- function(data_spec, task_ctx, sigma = 1) {
    x <- stats::rnorm(data_spec$n)
    y <- 2 * x + stats::rnorm(data_spec$n, sd = sigma)
    list(train = data.frame(y = y, x = x), response = "y")
  }

  # A different body must not share a fingerprint...
  expect_false(identical(
    config_fingerprint(make_config(gen1)),
    config_fingerprint(make_config(gen_body))
  ))
  # ...nor may differing default arguments...
  expect_false(identical(
    config_fingerprint(make_config(gen1)),
    config_fingerprint(make_config(gen2))
  ))
  # ...and a closure binding used only as a default value must participate
  # like a body free variable.
  expect_false(identical(
    config_fingerprint(make_config(gen4)),
    config_fingerprint(make_config(gen5))
  ))
  # The same definition yields the same fingerprint across calls.
  expect_identical(
    config_fingerprint(make_config(gen1)),
    config_fingerprint(make_config(gen3))
  )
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

test_that("generator defaults are fingerprinted by exact value and type", {
  make_config <- function(generator) {
    simulation_config(
      data_grid = data.frame(n = 20L),
      fit_grid = data.frame(model = "lm"),
      data_generator = generator,
      fitter = LinearRegressionFitter(n_draws = 10L),
      metrics = list(),
      n_replicates = 1L,
      seed = 42L
    )
  }
  gen <- function(data_spec, task_ctx, sigma = 1) {
    stats::rnorm(data_spec$n, sd = sigma)
  }
  close1 <- gen
  formals(close1)$sigma <- 1.0000001
  close2 <- gen
  formals(close2)$sigma <- 1.0000002
  as_integer <- gen
  formals(as_integer)$sigma <- 1L

  expect_false(identical(
    config_fingerprint(make_config(close1)),
    config_fingerprint(make_config(close2))
  ))
  expect_false(identical(
    config_fingerprint(make_config(gen)),
    config_fingerprint(make_config(as_integer))
  ))
})

test_that("component specs hold no S7 bookkeeping attributes", {
  fitter <- LinearRegressionFitter(n_draws = 10L)
  metric <- coverage_metric()
  fitter_spec <- bayesim:::capture_fitter_spec(fitter)
  metric_spec <- bayesim:::capture_metrics_spec(list(metric))[[1]]

  # S7's own attributes differ between S7 versions and must not reach the
  # fingerprint or the run manifest.
  for (spec in list(fitter_spec, metric_spec)) {
    nms <- names(spec$properties)
    expect_false(any(nms %in% c("class", "S7_class")))
    expect_false(any(startsWith(nms, "_S7_")))
  }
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

test_that("a property stored under another attribute name reaches the spec", {
  # A custom getter and setter may keep a property's value in an attribute
  # that is not named like the property; two settings must stay apart.
  BackedFitter <- S7::new_class(
    "BackedFitter",
    parent = Fitter,
    properties = list(
      scale = S7::new_property(
        S7::class_double,
        getter = function(self) attr(self, "scale_store"),
        setter = function(self, value) {
          attr(self, "scale_store") <- value
          self
        },
        default = 1
      )
    )
  )
  narrow <- BackedFitter(scale = 1)
  wide <- BackedFitter(scale = 5)
  make_config <- function(fitter) {
    simulation_config(
      data_grid = data.frame(n = 20L),
      fit_grid = data.frame(model = "lm"),
      data_generator = function(data_spec, task_ctx) {
        list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
      },
      fitter = fitter,
      metrics = list(),
      n_replicates = 1L,
      seed = 42L
    )
  }

  expect_false(identical(
    bayesim:::capture_fitter_spec(narrow),
    bayesim:::capture_fitter_spec(wide)
  ))
  expect_false(identical(
    config_fingerprint(make_config(narrow)),
    config_fingerprint(make_config(wide))
  ))
})

test_that("a property set to NULL after construction is left out of the spec", {
  # S7 >= 1.0.0 stores a NULL assigned to a property as a marker symbol,
  # where S7 0.2.2 removed the attribute; the spec must not tell them apart.
  stan_code <- "parameters { real theta; } model { theta ~ normal(0, 1); }"
  stan_data <- function(data_bundle, fit_spec) list()
  built <- CmdStanFitter(stan_code = stan_code, stan_data = stan_data)
  assigned <- CmdStanFitter(
    stan_code = stan_code,
    stan_data = stan_data,
    init = 0.5
  )
  assigned@init <- NULL
  via_set_props <- S7::set_props(
    CmdStanFitter(stan_code = stan_code, stan_data = stan_data, init = 0.5),
    init = NULL
  )

  OffsetMetric <- S7::new_class(
    "OffsetMetric",
    parent = Metric,
    properties = list(
      name = S7::new_property(S7::class_character, default = "offset"),
      offset = S7::new_property(S7::class_any, default = NULL)
    )
  )
  metric_built <- OffsetMetric()
  metric_assigned <- OffsetMetric(offset = 1)
  metric_assigned@offset <- NULL

  make_config <- function(fitter, metric) {
    simulation_config(
      data_grid = data.frame(n = 20L),
      fit_grid = data.frame(model = "m"),
      data_generator = function(data_spec, task_ctx) {
        list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
      },
      fitter = fitter,
      metrics = list(metric),
      n_replicates = 1L,
      seed = 42L
    )
  }
  as_json <- function(spec) {
    jsonlite::toJSON(spec, auto_unbox = TRUE, digits = NA, null = "null")
  }
  fitter_spec <- function(x) bayesim:::capture_fitter_spec(x)
  metric_spec <- function(x) bayesim:::capture_metrics_spec(list(x))

  for (fitter in list(assigned, via_set_props)) {
    expect_identical(fitter_spec(fitter), fitter_spec(built))
    expect_identical(as_json(fitter_spec(fitter)), as_json(fitter_spec(built)))
  }
  expect_identical(metric_spec(metric_assigned), metric_spec(metric_built))
  expect_identical(
    as_json(metric_spec(metric_assigned)),
    as_json(metric_spec(metric_built))
  )
  expected <- config_fingerprint(make_config(built, metric_built))
  expect_identical(
    config_fingerprint(make_config(assigned, metric_assigned)),
    expected
  )
  expect_identical(
    config_fingerprint(make_config(via_set_props, metric_assigned)),
    expected
  )
})
