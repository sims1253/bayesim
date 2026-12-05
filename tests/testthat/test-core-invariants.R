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

test_that("clearing a property to NULL and restoring it preserves spec JSON order", {
  # Under S7 0.2.2, assigning NULL removes the attribute so re-assigning appends
  # it at the end; under S7 1.0.0, it updates in place. Ordering by declared
  # property order keeps spec JSON and fingerprints identical on both versions.
  stan_code <- "parameters { real theta; } model { theta ~ normal(0, 1); }"
  stan_data <- function(data_bundle, fit_spec) list()
  built <- CmdStanFitter(
    stan_code = stan_code,
    stan_data = stan_data,
    init = 0.5
  )
  cycled <- CmdStanFitter(
    stan_code = stan_code,
    stan_data = stan_data,
    init = 0.5
  )
  cycled@init <- NULL
  cycled@init <- 0.5

  OffsetMetric <- S7::new_class(
    "OffsetMetric",
    parent = Metric,
    properties = list(
      name = S7::new_property(S7::class_character, default = "offset"),
      offset = S7::new_property(S7::class_any, default = NULL)
    )
  )
  metric_built <- OffsetMetric(offset = 1)
  metric_cycled <- OffsetMetric(offset = 1)
  metric_cycled@offset <- NULL
  metric_cycled@offset <- 1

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
    as.character(jsonlite::toJSON(
      spec,
      auto_unbox = TRUE,
      digits = NA,
      null = "null"
    ))
  }

  expect_identical(
    bayesim:::capture_fitter_spec(cycled),
    bayesim:::capture_fitter_spec(built)
  )
  expect_identical(
    as_json(bayesim:::capture_fitter_spec(cycled)),
    as_json(bayesim:::capture_fitter_spec(built))
  )
  expect_identical(
    as_json(bayesim:::capture_metrics_spec(list(metric_cycled))),
    as_json(bayesim:::capture_metrics_spec(list(metric_built)))
  )
  expect_identical(
    config_fingerprint(make_config(cycled, metric_cycled)),
    config_fingerprint(make_config(built, metric_built))
  )
})

test_that("generator fingerprinting hashes closure-captured and formals-embedded S7 objects", {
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

  # 1. Closure-captured S7 default (`fitter = f`)
  make_captured <- function(n_draws, cycle_init = FALSE) {
    f <- LinearRegressionFitter(n_draws = n_draws)
    if (cycle_init) {
      f@n_draws <- 99L
      f@n_draws <- n_draws
    }
    function(data_spec, task_ctx, fitter = f) {
      list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
    }
  }
  fp_cap_10 <- config_fingerprint(make_config(make_captured(10L)))
  fp_cap_10_cycled <- config_fingerprint(make_config(make_captured(10L, TRUE)))
  fp_cap_25 <- config_fingerprint(make_config(make_captured(25L)))

  expect_identical(fp_cap_10, fp_cap_10_cycled)
  expect_false(identical(fp_cap_10, fp_cap_25))

  # 2. forward_sim_generator() captures an S7 fitter and pilot fit result
  set.seed(1)
  pilot <- list(
    train = data.frame(x = stats::rnorm(20), y = stats::rnorm(20)),
    response = "y"
  )
  pred_gen <- function(ds, ctx) data.frame(x = stats::rnorm(ds$n))
  fsg_10_a <- forward_sim_generator(
    fitter = LinearRegressionFitter(n_draws = 10L),
    fit_spec = list(formula = y ~ x),
    pilot_bundle = pilot,
    predictor_generator = pred_gen
  )
  fsg_10_b <- forward_sim_generator(
    fitter = LinearRegressionFitter(n_draws = 10L),
    fit_spec = list(formula = y ~ x),
    pilot_bundle = pilot,
    predictor_generator = pred_gen
  )
  fsg_25 <- forward_sim_generator(
    fitter = LinearRegressionFitter(n_draws = 25L),
    fit_spec = list(formula = y ~ x),
    pilot_bundle = pilot,
    predictor_generator = pred_gen
  )
  expect_identical(
    config_fingerprint(make_config(fsg_10_a)),
    config_fingerprint(make_config(fsg_10_b))
  )
  expect_false(identical(
    config_fingerprint(make_config(fsg_10_a)),
    config_fingerprint(make_config(fsg_25))
  ))

  # 3. S7 objects embedded directly in default arguments via `formals<-`
  # Previously deparse() printed `<object>` for every S7 object, colliding
  # distinct fitters onto the same defaults_hash and config_fingerprint.
  base_gen <- function(data_spec, task_ctx, fitter = NULL) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }
  emb_10 <- base_gen
  formals(emb_10)$fitter <- LinearRegressionFitter(n_draws = 10L)
  emb_25 <- base_gen
  formals(emb_25)$fitter <- LinearRegressionFitter(n_draws = 25L)
  emb_other_class <- base_gen
  formals(emb_other_class)$fitter <- BrmsFitter()

  fp_emb_10 <- config_fingerprint(make_config(emb_10))
  fp_emb_25 <- config_fingerprint(make_config(emb_25))
  fp_emb_brms <- config_fingerprint(make_config(emb_other_class))

  expect_false(identical(fp_emb_10, fp_emb_25))
  expect_false(identical(fp_emb_10, fp_emb_brms))

  # List of S7 objects embedded via `formals<-`
  emb_m1 <- base_gen
  formals(emb_m1)$fitter <- list(pred_rmse_metric())
  emb_m2 <- base_gen
  formals(emb_m2)$fitter <- list(pred_bias_metric())
  expect_false(identical(
    config_fingerprint(make_config(emb_m1)),
    config_fingerprint(make_config(emb_m2))
  ))
})

test_that("canonicalize_s7 preserves base-type S7 payloads (S1)", {
  PayloadInt <- S7::new_class("PayloadInt", parent = S7::class_integer)
  PayloadList <- S7::new_class(
    "PayloadList",
    parent = S7::class_list,
    properties = list(
      tag = S7::new_property(S7::class_character, default = "t")
    )
  )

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

  make_int_gen <- function(val) {
    p <- PayloadInt(val)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + as.integer(p)),
        response = "y"
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_int_gen(1L))),
    config_fingerprint(make_config(make_int_gen(2L)))
  ))

  make_list_gen <- function(val) {
    p <- PayloadList(list(a = val))
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + p[[1L]]),
        response = "y"
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_list_gen(1L))),
    config_fingerprint(make_config(make_list_gen(2L)))
  ))
})

test_that("canonicalize_s7 handles S3 list classes with custom [[ without S3 dispatch (S2)", {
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

  pv1 <- package_version("1.2.3")
  pv2 <- package_version("2.3.4")

  # Non-S7 object must be returned untouched
  expect_identical(bayesim:::canonicalize_s7(pv1), pv1)

  make_pv_gen <- function(pv) {
    force(pv)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n)),
        response = "y",
        ver = as.character(pv)
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_pv_gen(pv1))),
    config_fingerprint(make_config(make_pv_gen(pv2)))
  ))
})

test_that("pilot fits preserve valid bayesim_fit_result contract for extract_draws() (S3)", {
  ValidatingLinearFitter <- S7::new_class(
    "ValidatingLinearFitter",
    parent = LinearRegressionFitter
  )
  S7::method(extract_draws, ValidatingLinearFitter) <- function(
    fitter,
    fit_result,
    variables = NULL
  ) {
    bayesim:::validate_bayesim_fit_result(fit_result)
    S7::super(fitter, LinearRegressionFitter) |>
      extract_draws(fit_result, variables = variables)
  }

  set.seed(1)
  pilot <- list(
    train = data.frame(x = stats::rnorm(20), y = stats::rnorm(20)),
    response = "y"
  )
  pred_gen <- function(ds, ctx) data.frame(x = stats::rnorm(ds$n))

  fsg <- forward_sim_generator(
    fitter = ValidatingLinearFitter(n_draws = 10L),
    fit_spec = list(formula = y ~ x),
    pilot_bundle = pilot,
    predictor_generator = pred_gen
  )
  expect_true(is.function(fsg))
  sim_out <- fsg(list(n = 5L), list(task_id = "t1", rep_idx = 1L))
  expect_true(is.list(sim_out) && is.data.frame(sim_out$train))

  pdg <- prior_draws_generator(
    fitter = ValidatingLinearFitter(n_draws = 10L),
    fit_spec = list(formula = y ~ x),
    pilot_bundle = pilot,
    predictor_generator = pred_gen
  )
  expect_true(is.function(pdg))
  prior_out <- pdg(list(n = 5L), list(task_id = "t1", rep_idx = 1L))
  expect_true(is.list(prior_out) && is.data.frame(prior_out$train))

  # Live pilot fit_result inside closure must remain valid while fingerprint is deterministic
  fr_live <- environment(fsg)$fr
  expect_no_error(bayesim:::validate_bayesim_fit_result(fr_live))
})

test_that("s7_object_state preserves extra stored attribute order for custom setters (S4)", {
  CustomStoreFitter <- S7::new_class(
    "CustomStoreFitter",
    parent = Fitter,
    properties = list(
      name = S7::new_property(S7::class_character, default = "custom_store"),
      first_prop = S7::new_property(
        S7::class_integer,
        default = 1L,
        getter = function(self) attr(self, "z_store", exact = TRUE),
        setter = function(self, value) {
          attr(self, "z_store") <- value
          self
        }
      ),
      second_prop = S7::new_property(
        S7::class_integer,
        default = 2L,
        getter = function(self) attr(self, "a_store", exact = TRUE),
        setter = function(self, value) {
          attr(self, "a_store") <- value
          self
        }
      )
    )
  )

  f <- CustomStoreFitter(first_prop = 10L, second_prop = 20L)
  state <- bayesim:::s7_object_state(f)
  expect_identical(
    names(state),
    c(
      "name",
      "supports_predictions",
      "supports_log_lik",
      "supports_loo",
      "supports_epred",
      "z_store",
      "a_store"
    )
  )
})

test_that("canonicalize_s7 handles attributes, expressions, functions, and environments (S5)", {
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

  # 1. Formal default with S7 in attribute
  base_gen <- function(data_spec, task_ctx, cfg = NULL) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }
  attr_10 <- base_gen
  formals(attr_10)$cfg <- structure(
    list(),
    fitter = LinearRegressionFitter(n_draws = 10L)
  )
  attr_25 <- base_gen
  formals(attr_25)$cfg <- structure(
    list(),
    fitter = LinearRegressionFitter(n_draws = 25L)
  )
  expect_false(identical(
    config_fingerprint(make_config(attr_10)),
    config_fingerprint(make_config(attr_25))
  ))

  # 2. Atomic vector with S7 attribute
  make_atomic_attr_gen <- function(n_draws) {
    x <- structure(1L, fitter = LinearRegressionFitter(n_draws = n_draws))
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + as.integer(x)),
        response = "y"
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_atomic_attr_gen(10L))),
    config_fingerprint(make_config(make_atomic_attr_gen(25L)))
  ))

  # 3. Expression vector containing an S7 object
  make_expr_gen <- function(n_draws) {
    ex <- expression(NULL)
    ex[[1L]] <- LinearRegressionFitter(n_draws = n_draws)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n)),
        response = "y",
        ex = ex
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_expr_gen(10L))),
    config_fingerprint(make_config(make_expr_gen(25L)))
  ))

  # 4. Captured function whose closure/formals/attributes contain S7
  make_fn_gen <- function(n_draws) {
    helper <- local({
      f <- LinearRegressionFitter(n_draws = n_draws)
      function(n) stats::rnorm(n) + f@n_draws * 0
    })
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = do.call(helper, list(data_spec$n))),
        response = "y"
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_fn_gen(10L))),
    config_fingerprint(make_config(make_fn_gen(25L)))
  ))

  # 5. Captured user environment (including cyclic self-reference & active binding)
  active_called <- FALSE
  make_env_gen <- function(n_draws) {
    box <- new.env(parent = emptyenv())
    box$fitter <- LinearRegressionFitter(n_draws = n_draws)
    box$self <- box
    makeActiveBinding(
      "lazy",
      function() {
        active_called <<- TRUE
        1L
      },
      box
    )
    function(data_spec, task_ctx) {
      list(
        train = data.frame(
          y = stats::rnorm(data_spec$n) + box$fitter@n_draws * 0
        ),
        response = "y"
      )
    }
  }
  fp_env_10 <- config_fingerprint(make_config(make_env_gen(10L)))
  fp_env_25 <- config_fingerprint(make_config(make_env_gen(25L)))
  expect_false(active_called)
  expect_false(identical(fp_env_10, fp_env_25))

  # 6. Cyclic environment without S7 objects is returned untouched
  plain_env <- new.env(parent = emptyenv())
  plain_env$a <- 1L
  plain_env$self <- plain_env
  expect_identical(bayesim:::canonicalize_s7(plain_env), plain_env)

  # 7. Structural check: S7 objects inside attributes, expressions, functions,
  # and cyclic environments are replaced by bayesim_s7_state
  x_can <- bayesim:::canonicalize_s7(structure(
    1L,
    fitter = LinearRegressionFitter(n_draws = 10L)
  ))
  expect_s3_class(attr(x_can, "fitter"), "bayesim_s7_state")

  ex_raw <- expression(NULL)
  ex_raw[[1L]] <- LinearRegressionFitter(n_draws = 10L)
  ex_can <- bayesim:::canonicalize_s7(ex_raw)
  expect_true(is.expression(ex_can))
  expect_s3_class(ex_can[[1L]], "bayesim_s7_state")

  fn_raw <- local({
    f <- LinearRegressionFitter(n_draws = 10L)
    function(x) x
  })
  attr(fn_raw, "extra") <- LinearRegressionFitter(n_draws = 5L)
  fn_can <- bayesim:::canonicalize_s7(fn_raw)
  expect_s3_class(environment(fn_can)$f, "bayesim_s7_state")
  expect_s3_class(attr(fn_can, "extra"), "bayesim_s7_state")

  cyc <- new.env(parent = emptyenv())
  cyc$fitter <- LinearRegressionFitter(n_draws = 10L)
  cyc$self <- cyc
  cyc_can <- bayesim:::canonicalize_s7(cyc)
  expect_true(is.environment(cyc_can))
  expect_true(identical(cyc_can$self, cyc_can))
  expect_s3_class(cyc_can$fitter, "bayesim_s7_state")
})

test_that("canonicalize_s7 preserves active bindings without invoking them (S7)", {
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

  active_calls <- 0L
  make_active_sibling_gen <- function(k) {
    force(k)
    box <- new.env(parent = emptyenv())
    box$fitter <- LinearRegressionFitter(n_draws = 10L)
    makeActiveBinding(
      "value",
      function() {
        active_calls <<- active_calls + 1L
        k
      },
      box
    )
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + box$value),
        response = "y"
      )
    }
  }

  fp1 <- config_fingerprint(make_config(make_active_sibling_gen(1L)))
  fp2 <- config_fingerprint(make_config(make_active_sibling_gen(2L)))
  expect_identical(active_calls, 0L)
  expect_false(identical(fp1, fp2))

  # Active binding whose function itself captures an S7 object
  make_active_s7_gen <- function(n_draws) {
    box <- new.env(parent = emptyenv())
    f <- LinearRegressionFitter(n_draws = n_draws)
    makeActiveBinding(
      "value",
      function() {
        active_calls <<- active_calls + 1L
        f@n_draws
      },
      box
    )
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + box$value),
        response = "y"
      )
    }
  }

  fp_s7_1 <- config_fingerprint(make_config(make_active_s7_gen(10L)))
  fp_s7_2 <- config_fingerprint(make_config(make_active_s7_gen(25L)))
  expect_identical(active_calls, 0L)
  expect_false(identical(fp_s7_1, fp_s7_2))
})

test_that("canonicalize_s7 does not force delayedAssign promises (S8)", {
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

  # 1. Environment with no S7 objects: returned untouched, promise unforced
  cnt_plain <- new.env(parent = emptyenv())
  cnt_plain$n <- 0L
  plain_box <- new.env(parent = emptyenv())
  plain_box$x <- 1L
  delayedAssign(
    "lazy_val",
    {
      cnt_plain$n <- cnt_plain$n + 1L
      42L
    },
    assign.env = plain_box
  )
  expect_identical(bayesim:::canonicalize_s7(plain_box), plain_box)
  expect_identical(cnt_plain$n, 0L)

  plain_gen <- local({
    box <- plain_box
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + box$x),
        response = "y"
      )
    }
  })
  expect_type(config_fingerprint(make_config(plain_gen)), "character")
  expect_identical(cnt_plain$n, 0L)

  # 2. Environment with both a delayedAssign promise and an S7 object
  cnt_s7 <- new.env(parent = emptyenv())
  cnt_s7$n <- 0L
  make_lazy_s7_gen <- function(n_draws) {
    box <- new.env(parent = emptyenv())
    box$fitter <- LinearRegressionFitter(n_draws = n_draws)
    delayedAssign(
      "lazy_val",
      {
        cnt_s7$n <- cnt_s7$n + 1L
        99L
      },
      assign.env = box
    )
    function(data_spec, task_ctx) {
      list(
        train = data.frame(
          y = stats::rnorm(data_spec$n) + box$fitter@n_draws * 0
        ),
        response = "y"
      )
    }
  }

  fp1 <- config_fingerprint(make_config(make_lazy_s7_gen(10L)))
  fp2 <- config_fingerprint(make_config(make_lazy_s7_gen(25L)))
  expect_identical(cnt_s7$n, 0L)
  expect_false(identical(fp1, fp2))
})

test_that("formals<- closures capturing S7 objects have distinct defaults_hash (S9)", {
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

  make_formal_closure_gen <- function(n_draws) {
    fn <- function(data_spec, task_ctx, helper = NULL) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + helper()),
        response = "y"
      )
    }
    formals(fn)$helper <- local({
      f <- LinearRegressionFitter(n_draws = n_draws)
      function() f@n_draws
    })
    fn
  }

  g1 <- make_formal_closure_gen(10L)
  g2 <- make_formal_closure_gen(25L)
  sig1 <- bayesim:::capture_function_signature(g1)
  sig2 <- bayesim:::capture_function_signature(g2)
  expect_false(identical(sig1$defaults_hash, sig2$defaults_hash))
  expect_false(identical(
    config_fingerprint(make_config(g1)),
    config_fingerprint(make_config(g2))
  ))

  # Stripping srcref on embedded formal closures must not change defaults_hash
  g1_nosrc <- g1
  h <- formals(g1_nosrc)$helper
  attr(h, "srcref") <- NULL
  formals(g1_nosrc)$helper <- h
  expect_identical(
    bayesim:::capture_function_signature(g1)$defaults_hash,
    bayesim:::capture_function_signature(g1_nosrc)$defaults_hash
  )
})

test_that("canonicalize_s7 handles S7 class_environment property cycles and closure envs (S10, S11)", {
  skip_if(
    utils::packageVersion("S7") < "1.0.0",
    "S7 class_environment subclasses require S7 >= 1.0.0"
  )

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

  EnvBox <- S7::new_class(
    "EnvBox",
    parent = S7::class_environment,
    properties = list(
      tag = S7::class_character,
      link = S7::class_any
    )
  )

  # S10: self-referential S7 environment property cycle
  make_cycle_box <- function(tag) {
    box <- EnvBox(new.env(parent = emptyenv()), tag = tag)
    S7::prop(box, "link") <- box
    box$k <- 1L
    box
  }

  b1 <- make_cycle_box("alpha")
  b2 <- make_cycle_box("beta")
  c1 <- bayesim:::canonicalize_s7(b1)
  expect_true(is.environment(c1))
  expect_false(S7::S7_inherits(c1))
  expect_true(identical(attr(c1, "bayesim_s7_state")$properties$link, c1))

  make_box_gen <- function(box) {
    force(box)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + box$k),
        response = "y"
      )
    }
  }
  expect_false(identical(
    config_fingerprint(make_config(make_box_gen(b1))),
    config_fingerprint(make_config(make_box_gen(b2)))
  ))

  # S11: closure whose environment(fn) is an S7 class_environment subclass
  make_s7_env_fn <- function(tag, k) {
    box <- EnvBox(new.env(parent = emptyenv()), tag = tag)
    box$k <- k
    fn <- function() k
    environment(fn) <- box
    fn
  }

  fn_a1 <- make_s7_env_fn("a", 1L)
  fn_a2 <- make_s7_env_fn("a", 2L)
  fn_b1 <- make_s7_env_fn("b", 1L)

  fn_can <- bayesim:::canonicalize_s7(fn_a1)
  expect_true(is.function(fn_can))
  expect_true(is.environment(environment(fn_can)))

  make_closure_gen <- function(helper) {
    force(helper)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(
          y = stats::rnorm(data_spec$n) + do.call(helper, list())
        ),
        response = "y"
      )
    }
  }
  fp_a1 <- config_fingerprint(make_config(make_closure_gen(fn_a1)))
  fp_a2 <- config_fingerprint(make_config(make_closure_gen(fn_a2)))
  fp_b1 <- config_fingerprint(make_config(make_closure_gen(fn_b1)))
  expect_false(identical(fp_a1, fp_a2))
  expect_false(identical(fp_a1, fp_b1))
})

test_that("canonicalize_s7 handles classed pairlists without S3 length() dispatch (S12)", {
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

  cls <- "bayesim_test_throwing_pairlist"
  registerS3method(
    "length",
    cls,
    function(x) stop("S3 length() must not be dispatched"),
    envir = asNamespace("base")
  )

  make_pl_gen <- function(n_draws) {
    pl <- structure(
      pairlist(fitter = LinearRegressionFitter(n_draws = n_draws)),
      class = cls
    )
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n)),
        response = "y",
        pl = pl
      )
    }
  }

  pl_can <- bayesim:::canonicalize_s7(structure(
    pairlist(fitter = LinearRegressionFitter(n_draws = 10L)),
    class = cls
  ))
  expect_true(is.pairlist(pl_can))
  expect_s3_class(.subset2(unclass(pl_can), 1L), "bayesim_s7_state")

  expect_false(identical(
    config_fingerprint(make_config(make_pl_gen(10L))),
    config_fingerprint(make_config(make_pl_gen(25L)))
  ))
})

test_that("nested S7 objects in fitter and metric properties serialize cleanly to JSON (S13)", {
  NestedOpt <- S7::new_class(
    "NestedOpt",
    properties = list(
      alpha = S7::new_property(S7::class_double, default = 0.5)
    )
  )

  NestedFitter <- S7::new_class(
    "NestedFitter",
    parent = LinearRegressionFitter,
    properties = list(
      extra = S7::class_any
    )
  )

  NestedMetric <- S7::new_class(
    "NestedMetric",
    parent = Metric,
    properties = list(
      name = S7::new_property(S7::class_character, default = "nested_metric"),
      extra = S7::class_any
    )
  )

  gen <- function(data_spec, task_ctx) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }

  cfg1 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = NestedFitter(n_draws = 10L, extra = NestedOpt(alpha = 0.5)),
    metrics = list(NestedMetric(extra = NestedOpt(alpha = 0.1))),
    n_replicates = 1L,
    seed = 42L
  )
  cfg2 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = NestedFitter(n_draws = 10L, extra = NestedOpt(alpha = 0.9)),
    metrics = list(NestedMetric(extra = NestedOpt(alpha = 0.1))),
    n_replicates = 1L,
    seed = 42L
  )
  cfg3 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = NestedFitter(n_draws = 10L, extra = NestedOpt(alpha = 0.5)),
    metrics = list(NestedMetric(extra = NestedOpt(alpha = 0.2))),
    n_replicates = 1L,
    seed = 42L
  )

  spec1 <- bayesim:::as_config_spec(cfg1)
  expect_no_error(jsonlite::toJSON(
    spec1,
    auto_unbox = TRUE,
    digits = NA,
    null = "null"
  ))
  expect_false(identical(config_fingerprint(cfg1), config_fingerprint(cfg2)))
  expect_false(identical(config_fingerprint(cfg1), config_fingerprint(cfg3)))

  # S18: nested S7 object must not collide with an ordinary list of the same shape
  cfg_plain_list <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = NestedFitter(
      n_draws = 10L,
      extra = list(class = "NestedOpt", properties = list(alpha = 0.5))
    ),
    metrics = list(NestedMetric(extra = NestedOpt(alpha = 0.1))),
    n_replicates = 1L,
    seed = 42L
  )
  expect_false(identical(
    config_fingerprint(cfg1),
    config_fingerprint(cfg_plain_list)
  ))
})

test_that("direct active and delayed closure bindings are fingerprinted without invoking them (S14)", {
  cnt <- 0L
  make_gen <- function(k) {
    e <- new.env(parent = globalenv())
    makeActiveBinding(
      "act_v",
      function() {
        cnt <<- cnt + 1L
        k
      },
      e
    )
    delayedAssign(
      "lazy_v",
      {
        cnt <<- cnt + 1L
        k + 10L
      },
      assign.env = e
    )
    fn <- function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n) + act_v + lazy_v),
        response = "y"
      )
    }
    environment(fn) <- e
    fn
  }

  g1 <- make_gen(1L)
  g2 <- make_gen(2L)
  sig1 <- bayesim:::capture_function_signature(g1)
  sig2 <- bayesim:::capture_function_signature(g2)
  expect_identical(cnt, 0L)
  expect_false(identical(sig1$closure_hash, sig2$closure_hash))
})

test_that("source-only edits inside formals list or env helpers do not change defaults_hash (S16)", {
  parse_fn <- function(src) {
    eval(parse(text = src, keep.source = TRUE), envir = globalenv())
  }
  h1 <- parse_fn("function(x) x + 1")
  h2 <- parse_fn("\n\nfunction(x) x + 1")
  e1 <- new.env(parent = emptyenv())
  e1$h <- h1
  e2 <- new.env(parent = emptyenv())
  e2$h <- h2

  g1 <- function(data_spec, task_ctx, f = NULL, helpers = NULL) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }
  g2 <- function(data_spec, task_ctx, f = NULL, helpers = NULL) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }
  formals(g1)$f <- LinearRegressionFitter(n_draws = 10L)
  formals(g2)$f <- LinearRegressionFitter(n_draws = 10L)
  formals(g1)$helpers <- list(helper = h1, env = e1)
  formals(g2)$helpers <- list(helper = h2, env = e2)

  expect_identical(
    bayesim:::capture_function_signature(g1)$defaults_hash,
    bayesim:::capture_function_signature(g2)$defaults_hash
  )
})

test_that("canonicalized environments preserve binding locks (S20)", {
  make_gen <- function(lock_it) {
    box <- new.env(parent = emptyenv())
    box$s7 <- LinearRegressionFitter(n_draws = 10L)
    delayedAssign("p", 1L, assign.env = box)
    if (lock_it) {
      lockBinding("s7", box)
    }
    force(box)
    function(data_spec, task_ctx) {
      list(
        train = data.frame(y = stats::rnorm(data_spec$n)),
        response = "y",
        locked = bindingIsLocked("s7", box)
      )
    }
  }

  expect_false(identical(
    bayesim:::capture_function_signature(make_gen(TRUE))$closure_hash,
    bayesim:::capture_function_signature(make_gen(FALSE))$closure_hash
  ))
})

test_that("S7 environments embedded in body or fitter properties hash and serialize cleanly (S17, S19)", {
  skip_if(
    utils::packageVersion("S7") < "1.0.0",
    "S7::class_environment inheritance requires S7 >= 1.0.0"
  )

  BoxEnv <- S7::new_class(
    "BoxEnv",
    parent = S7::class_environment,
    properties = list(tag = S7::class_character)
  )
  b1 <- BoxEnv(new.env(parent = emptyenv()), tag = "x")
  b2 <- BoxEnv(new.env(parent = emptyenv()), tag = "y")

  gb1 <- function(data_spec, task_ctx) NULL
  gb2 <- function(data_spec, task_ctx) NULL
  body(gb1) <- call("prop", b1, "tag")
  body(gb2) <- call("prop", b2, "tag")
  expect_false(identical(
    bayesim:::capture_function_signature(gb1)$body_hash,
    bayesim:::capture_function_signature(gb2)$body_hash
  ))

  EnvFitter <- S7::new_class(
    "EnvFitter",
    parent = LinearRegressionFitter,
    properties = list(extra = S7::class_any)
  )
  gen <- function(data_spec, task_ctx) {
    list(train = data.frame(y = stats::rnorm(data_spec$n)), response = "y")
  }
  cfg1 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b1),
    n_replicates = 1L,
    seed = 42L
  )
  cfg2 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b2),
    n_replicates = 1L,
    seed = 42L
  )
  expect_no_error(jsonlite::toJSON(
    bayesim:::as_config_spec(cfg1),
    auto_unbox = TRUE,
    digits = NA,
    null = "null"
  ))
  expect_false(identical(config_fingerprint(cfg1), config_fingerprint(cfg2)))

  # S19 edge cases: child env/closure referencing parent S7 env, NULL binding,
  # and distinct active bindings inside nested S7 env
  b_child <- BoxEnv(new.env(parent = emptyenv()), tag = "c")
  child_env <- new.env(parent = b_child)
  child_env$k <- 1L
  b_child$child <- child_env
  fn_in <- function() 1L
  environment(fn_in) <- b_child
  b_child$fn <- fn_in
  cfg_child <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b_child),
    n_replicates = 1L,
    seed = 42L
  )
  expect_no_error(config_fingerprint(cfg_child))

  b_null <- BoxEnv(new.env(parent = emptyenv()), tag = "n")
  b_null$x <- NULL
  b_empty <- BoxEnv(new.env(parent = emptyenv()), tag = "n")
  cfg_null <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b_null),
    n_replicates = 1L,
    seed = 42L
  )
  cfg_empty <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b_empty),
    n_replicates = 1L,
    seed = 42L
  )
  expect_false(identical(
    config_fingerprint(cfg_null),
    config_fingerprint(cfg_empty)
  ))

  b_act1 <- BoxEnv(new.env(parent = emptyenv()), tag = "a")
  makeActiveBinding("v", function() 1L, b_act1)
  b_act2 <- BoxEnv(new.env(parent = emptyenv()), tag = "a")
  makeActiveBinding("v", function() 2L, b_act2)
  cfg_act1 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b_act1),
    n_replicates = 1L,
    seed = 42L
  )
  cfg_act2 <- simulation_config(
    data_grid = data.frame(n = 20L),
    fit_grid = data.frame(model = "lm"),
    data_generator = gen,
    fitter = EnvFitter(n_draws = 10L, extra = b_act2),
    n_replicates = 1L,
    seed = 42L
  )
  expect_false(identical(
    config_fingerprint(cfg_act1),
    config_fingerprint(cfg_act2)
  ))
})
