#' @noRd
#' @importFrom S7 new_class new_property class_character class_function
#' @importFrom S7 class_numeric class_logical
NULL

VALID_CHECKPOINT_FORMATS <- c("rds")

# valid formats for the optional summary sidecar. "rds" is the default and
# writes nothing extra (the canonical rds checkpoint carries the summary). When
# set to "parquet", the final summary is ALSO written to
# `<result_path>/summary.parquet` for downstream (pandas/arrow/polars) use. The
# rds checkpoint remains the canonical resume artifact either way.
VALID_SUMMARY_FORMATS <- c("rds", "parquet")

# S7 class definition for SimulationConfig
SimulationConfig <- S7::new_class(
  name = "SimulationConfig",
  properties = list(
    data_grid = S7::new_property(
      class = S7::new_union(S7::class_data.frame, NULL),
      validator = function(value) {
        if (!is.null(value) && nrow(value) < 1) {
          "data_grid must have at least 1 row"
        }
      }
    ),
    fit_grid = S7::new_property(
      class = S7::new_union(S7::class_data.frame, NULL),
      validator = function(value) {
        if (!is.null(value) && nrow(value) < 1) {
          "fit_grid must have at least 1 row"
        }
      }
    ),
    task_grid = S7::new_property(
      class = S7::new_union(S7::class_data.frame, NULL),
      validator = function(value) {
        if (!is.null(value) && nrow(value) < 1) {
          "task_grid must have at least 1 row"
        }
      }
    ),
    data_generator = S7::new_property(
      class = S7::class_function,
      validator = function(value) {
        # Check function signature has at least 2 arguments
        args <- names(formals(value))
        if (length(args) < 2) {
          "data_generator must accept at least 2 arguments: (data_spec, task_ctx)"
        }
      }
    ),
    fitter = S7::new_property(
      class = S7::new_union(S7::class_any, NULL),
      validator = function(value) {
        if (!is.null(value) && !S7::S7_inherits(value)) {
          "fitter must be an S7 object or NULL"
        }
      }
    ),
    metrics = S7::new_property(
      class = S7::new_union(S7::class_list, NULL),
      validator = function(value) {
        if (!is.list(value) && !is.null(value)) {
          "metrics must be a list of Metric objects or NULL"
        }
      }
    ),
    n_replicates = S7::new_property(
      class = S7::class_integer,
      validator = validate_positive_integer(
        message = "n_replicates must be a positive integer"
      )
    ),
    seed = S7::new_property(
      class = S7::class_integer,
      validator = function(value) {
        if (length(value) != 1 || is.na(value)) {
          "seed must be a single integer"
        }
      }
    ),
    result_path = S7::new_property(
      class = S7::new_union(S7::class_character, NULL),
      validator = function(value) {
        if (!is.null(value) && (length(value) != 1 || is.na(value))) {
          "result_path must be NULL or a single character string"
        }
      }
    ),
    checkpoint_every = S7::new_property(
      class = S7::class_integer,
      validator = validate_positive_integer(
        message = "checkpoint_every must be a positive integer"
      )
    ),
    checkpoint_format = S7::new_property(
      class = S7::class_character,
      validator = function(value) {
        if (length(value) != 1 || is.na(value)) {
          "checkpoint_format must be a single character string"
        }
        if (!value %in% VALID_CHECKPOINT_FORMATS) {
          paste0(
            "checkpoint_format must be one of: ",
            paste(VALID_CHECKPOINT_FORMATS, collapse = ", ")
          )
        }
      }
    ),
    keep_checkpoints = S7::new_property(
      class = S7::class_integer,
      validator = validate_positive_integer(
        message = "keep_checkpoints must be a positive integer"
      )
    ),
    retain = S7::new_property(
      class = S7::class_list,
      validator = function(value) {
        msg <- validate_resolved_retention_spec(value)
        if (!isTRUE(msg)) {
          msg
        }
      }
    ),
    max_errors = S7::new_property(
      class = S7::class_numeric,
      validator = function(value) {
        if (length(value) != 1 || is.na(value)) {
          "max_errors must be a single numeric value"
        } else if (!is.infinite(value) && value < 0) {
          "max_errors must be Inf or a non-negative number"
        }
      }
    ),
    daemon_setup = S7::new_property(
      class = S7::new_union(S7::class_function, NULL),
      default = NULL
    ),
    # optional adaptive stopping policy. NULL = run all tasks.
    # When non-NULL a list with: estimand (character), measure (one of
    # bias/coverage/emp_se/mse/model_se), target_mcse (numeric > 0),
    # min_reps (integer, default 50), check_every (integer, default 50).
    stop_on = S7::new_property(
      class = S7::new_union(S7::class_any, NULL),
      default = NULL
    ),
    # optional parquet sidecar for the summary. Default "rds" writes nothing
    # extra. "parquet" additionally writes `<result_path>/summary.parquet` for
    # downstream consumption. Runtime policy: excluded from the config fingerprint.
    summary_format = S7::new_property(
      class = S7::class_character,
      default = "rds",
      validator = function(value) {
        if (length(value) != 1 || is.na(value)) {
          "summary_format must be a single character string"
        } else if (!value %in% VALID_SUMMARY_FORMATS) {
          paste0(
            "summary_format must be one of: ",
            paste(VALID_SUMMARY_FORMATS, collapse = ", ")
          )
        }
      }
    )
  )
)

#' Create a Simulation Configuration
#'
#' Creates a SimulationConfig S7 object that fully specifies a simulation study.
#' This configuration defines the data generation grid, fitting grid, metrics,
#' and execution parameters.
#'
#' @param data_grid A data.frame with data generation specifications.
#'   Each row represents a distinct data configuration to simulate.
#' @param fit_grid A data.frame with model fitting specifications.
#'   Each row represents a distinct model configuration to fit.
#' @param task_grid Optional pre-computed task grid. If provided, overrides
#'   data_grid and fit_grid. Must contain either data_spec/fit_spec list-columns
#'   or data_idx/fit_idx index columns.
#' @param data_generator A function with signature `(data_spec, task_ctx) -> data_bundle`.
#'   Generates data for a single replicate given a data specification row.
#'   `task_ctx$seed` carries the per-task integer seed for backends that need one.
#' @param fitter An S7 Fitter object that handles model fitting.
#' @param metrics A list of Metric objects.
#' @param n_replicates Positive integer. Number of replicates per data/fit combination.
#' @param seed Integer. Base seed for reproducible random number generation.
#' @param result_path NULL or character path. If provided, results are saved here.
#' @param checkpoint_format Character scalar. Checkpoint storage format.
#'   Currently only `"rds"` is implemented. Excluded from the config fingerprint.
#' @param checkpoint_every Positive integer. Save progress every N tasks. This
#'   also bounds the number of task results held in memory at once.
#' @param keep_checkpoints Positive integer. Number of checkpoint commit
#'   directories to retain. Defaults to 2, preserving the newest commit plus
#'   one older fallback for corruption recovery. Pruning removes old commit
#'   directories only; the immutable outcome shards and ledger history are
#'   never pruned, so durable storage grows roughly linearly with completed
#'   tasks. Runtime policy; excluded from the config fingerprint.
#' @param retain Character vector. What to retain in results. Must be subset of
#'   `c("metrics", "diagnostics", "draws", "predictions", "fit", "data", "warnings")`.
#'   A single profile name is also accepted: `"minimal"` (metrics only),
#'   `"standard"` (metrics, diagnostics, warnings), or `"debug"` (everything).
#'   Alternatively, a named list with `success`, `warning`, and `error`
#'   entries to retain more for tasks that warn or fail. `"metrics"` is always
#'   retained.
#'   (excluded from the config fingerprint, but exclusion does not make
#'   every retention change legal on resume: a compatible resume may narrow
#'   retention, while widening is rejected once completed outcomes lack the
#'   requested artifacts — discarded artifacts cannot be recreated.)
#' @param max_errors Numeric. Maximum errors before stopping. Use `Inf` for no
#'   limit. (excluded from the config fingerprint.)
#' @param daemon_setup Optional function run once per mirai daemon (via
#'   `mirai::everywhere()`) before tasks start, e.g. to configure cmdstan
#'   paths or load a model bank. Ignored when no daemons are set. Default NULL.
#' @param stop_on Optional adaptive stopping policy (experimental). `NULL`
#'   (default) runs all tasks. Otherwise a list with elements: `estimand`
#'   (character parameter name), `measure` (one of `"bias"`, `"coverage"`,
#'   `"emp_se"`, `"mse"`, `"model_se"`), `target_mcse` (numeric > 0),
#'   `min_reps` (integer, default 50), `check_every` (integer, default 50).
#'   Once the MCSE of `measure` for `estimand` falls below `target_mcse` AND
#'   at least `min_reps` replicates have completed, remaining pending tasks
#'   are marked `"skipped"` and the run stops. (excluded from the config
#'   fingerprint — it is runtime policy.)
#' @param summary_format Character scalar. Output format for the final summary.
#'   `"rds"` (default) writes nothing extra -- the durable run store (outcome
#'   shards plus ledger) carries the results and remains the resume artifact.
#'   `"parquet"`
#'   additionally writes `<result_path>/summary.parquet` using the suggested
#'   `nanoparquet` package, for downstream consumption (pandas, arrow, polars).
#'   (excluded from the config fingerprint -- runtime policy.)
#'
#' @return An S7 SimulationConfig object.
#'
#' @seealso [config_fingerprint()] and `vignette("reproducibility")` for
#'   fingerprint inputs and limits on resume compatibility.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' config <- simulation_config(
#'   data_grid = data.frame(n = c(100, 500), effect = c(0.5, 1.0)),
#'   fit_grid = data.frame(model = c("baseline", "full")),
#'   data_generator = my_data_gen,
#'   fitter = my_fitter,
#'   metrics = list(pred_rmse_metric(), pred_bias_metric()),
#'   n_replicates = 100L,
#'   seed = 42L,
#'   checkpoint_format = "rds"
#' )
#' }
simulation_config <- function(
  data_grid = NULL,
  fit_grid = NULL,
  task_grid = NULL,
  data_generator,
  fitter = NULL,
  metrics = NULL,
  n_replicates = 1L,
  seed,
  result_path = NULL,
  checkpoint_format = c("rds"),
  checkpoint_every = 50L,
  keep_checkpoints = 2L,
  retain = c("metrics", "diagnostics"),
  max_errors = Inf,
  daemon_setup = NULL,
  stop_on = NULL,
  summary_format = c("rds", "parquet")
) {
  if (!is.null(task_grid)) {
    if (!is.data.frame(task_grid)) {
      cli::cli_abort("task_grid must be a data.frame")
    }
    if (nrow(task_grid) < 1) {
      cli::cli_abort("task_grid must have at least 1 row")
    }

    has_explicit_specs <- all(c("data_spec", "fit_spec") %in% names(task_grid))
    has_index_specs <- all(c("data_idx", "fit_idx") %in% names(task_grid))

    if (!has_explicit_specs && !has_index_specs) {
      cli::cli_abort(
        paste(
          "task_grid must contain either list-columns data_spec/fit_spec or index columns data_idx/fit_idx"
        )
      )
    }
  }

  if (
    is.null(task_grid) || !all(c("data_spec", "fit_spec") %in% names(task_grid))
  ) {
    if (!is.data.frame(data_grid)) {
      cli::cli_abort("data_grid must be a data.frame")
    }
    if (nrow(data_grid) < 1) {
      cli::cli_abort("data_grid must have at least 1 row")
    }

    if (!is.data.frame(fit_grid)) {
      cli::cli_abort("fit_grid must be a data.frame")
    }
    if (nrow(fit_grid) < 1) {
      cli::cli_abort("fit_grid must have at least 1 row")
    }
  } else {
    # task_grid carries explicit data_spec/fit_spec list-columns; the optional
    # data_grid/fit_grid are kept as-is (used for summary enrichment only).
  }

  # Validate data_generator
  if (!is.function(data_generator)) {
    cli::cli_abort("data_generator must be a function")
  }
  gen_formals <- names(formals(data_generator))
  required_args <- c("data_spec", "task_ctx")
  if (length(gen_formals) < 2) {
    cli::cli_abort(c(
      "data_generator must accept at least 2 arguments",
      "Required signature: (data_spec, task_ctx)"
    ))
  }

  # Validate fitter
  if (!is.null(fitter)) {
    # Check if fitter is an S7 object (Fitter class check deferred to when Fitter is defined)
    if (!S7::S7_inherits(fitter)) {
      cli::cli_abort("fitter must be an S7 Fitter object")
    }
  }

  # Resolve metrics
  resolved_metrics <- resolve_metrics(metrics)

  # Validate n_replicates
  n_replicates <- as.integer(n_replicates)
  if (length(n_replicates) != 1 || is.na(n_replicates) || n_replicates < 1) {
    cli::cli_abort("n_replicates must be a positive integer >= 1")
  }

  # Validate seed
  if (missing(seed)) {
    cli::cli_abort(c(
      "{.arg seed} is required.",
      i = "bayesim derives every task's RNG stream from this one seed, so an explicit value is required for reproducibility."
    ))
  }
  seed <- as.integer(seed)
  if (length(seed) != 1 || is.na(seed)) {
    cli::cli_abort(c(
      "seed must be a single integer.",
      i = "bayesim derives every task's RNG stream from this one seed."
    ))
  }

  # Validate result_path
  if (!is.null(result_path)) {
    if (
      !is.character(result_path) ||
        length(result_path) != 1 ||
        is.na(result_path)
    ) {
      cli::cli_abort("result_path must be NULL or a single character string")
    }
  }

  checkpoint_format <- match.arg(checkpoint_format, VALID_CHECKPOINT_FORMATS)

  # Validate checkpoint_every
  checkpoint_every <- as.integer(checkpoint_every)
  if (
    length(checkpoint_every) != 1 ||
      is.na(checkpoint_every) ||
      checkpoint_every < 1
  ) {
    cli::cli_abort("checkpoint_every must be a positive integer >= 1")
  }

  keep_checkpoints <- as.integer(keep_checkpoints)
  if (
    length(keep_checkpoints) != 1L ||
      is.na(keep_checkpoints) ||
      keep_checkpoints < 1L
  ) {
    cli::cli_abort("keep_checkpoints must be a positive integer >= 1")
  }

  retain <- resolve_retention_spec(retain)

  # Validate max_errors
  if (length(max_errors) != 1 || is.na(max_errors)) {
    cli::cli_abort("max_errors must be a single numeric value")
  }
  if (!is.infinite(max_errors) && max_errors < 0) {
    cli::cli_abort("max_errors must be Inf or a non-negative number")
  }

  # validate optional adaptive-stopping policy.
  stop_on <- validate_stop_on(stop_on)

  # resolve summary_format.
  summary_format <- match.arg(summary_format, VALID_SUMMARY_FORMATS)

  # Create and return S7 object
  SimulationConfig(
    data_grid = data_grid,
    fit_grid = fit_grid,
    task_grid = task_grid,
    data_generator = data_generator,
    fitter = fitter,
    metrics = resolved_metrics,
    n_replicates = n_replicates,
    seed = seed,
    result_path = result_path,
    checkpoint_every = checkpoint_every,
    checkpoint_format = checkpoint_format,
    keep_checkpoints = keep_checkpoints,
    retain = retain,
    max_errors = max_errors,
    daemon_setup = daemon_setup,
    stop_on = stop_on,
    summary_format = summary_format
  )
}

#' Resolve Metrics to List of Metric Objects
#'
#' Internal helper to convert character metric names or Metric objects
#' into a standardized list of Metric objects.
#'
#' @param metrics Character vector of metric names, list of Metric objects,
#'   or NULL.
#'
#' @return A list of Metric objects, or NULL if input was NULL.
#'
#' @noRd
resolve_metrics <- function(metrics) {
  if (is.null(metrics)) {
    return(list())
  }

  if (S7::S7_inherits(metrics, Metric)) {
    return(list(metrics))
  }

  if (is.character(metrics)) {
    cli::cli_abort(
      paste(
        "metrics must be Metric objects, not character names.",
        "Use metric constructors such as list(pred_rmse_metric(), pred_bias_metric())."
      )
    )
  }

  if (!is.list(metrics)) {
    cli::cli_abort(
      "metrics must be NULL, a Metric object, or a list of Metric objects"
    )
  }

  for (i in seq_along(metrics)) {
    metric <- metrics[[i]]
    if (!S7::S7_inherits(metric, Metric)) {
      cli::cli_abort("metrics[[{i}]] is not an S7 Metric object")
    }
  }

  metrics
}

# validate the optional adaptive-stopping policy ----------------------

# Valid performance measures (must match those produced by performance_measures).
VALID_STOP_MEASURES <- c("bias", "coverage", "emp_se", "mse", "model_se")

#' Validate the optional adaptive-stopping policy
#'
#' `NULL` is valid (no adaptive stopping). Otherwise the input must be a list
#' with: `estimand` (character), `measure` (one of `VALID_STOP_MEASURES`),
#' `target_mcse` (numeric > 0), and optional `min_reps` (integer, default 50)
#' and `check_every` (integer, default 50). Returns a normalized list.
#'
#' @param stop_on NULL or a list.
#' @return NULL or a normalized list.
#' @noRd
validate_stop_on <- function(stop_on) {
  if (is.null(stop_on)) {
    return(NULL)
  }
  if (!is.list(stop_on)) {
    stop(bayesim_config_error("stop_on must be NULL or a list"))
  }
  need <- c("estimand", "measure", "target_mcse")
  missing <- setdiff(need, names(stop_on))
  if (length(missing) > 0L) {
    stop(bayesim_config_error(paste(
      "stop_on is missing required element(s):",
      paste(missing, collapse = ", ")
    )))
  }
  estimand <- stop_on$estimand
  if (
    !is.character(estimand) ||
      length(estimand) != 1L ||
      is.na(estimand) ||
      !nzchar(estimand)
  ) {
    stop(bayesim_config_error(
      "stop_on$estimand must be a single non-empty character string"
    ))
  }
  measure <- stop_on$measure
  if (
    !is.character(measure) ||
      length(measure) != 1L ||
      is.na(measure) ||
      !measure %in% VALID_STOP_MEASURES
  ) {
    stop(bayesim_config_error(paste(
      "stop_on$measure must be one of:",
      paste(VALID_STOP_MEASURES, collapse = ", ")
    )))
  }
  target_mcse <- stop_on$target_mcse
  if (
    !is.numeric(target_mcse) ||
      length(target_mcse) != 1L ||
      is.na(target_mcse) ||
      target_mcse <= 0
  ) {
    stop(bayesim_config_error(
      "stop_on$target_mcse must be a single positive numeric value"
    ))
  }
  min_reps <- as.integer(stop_on$min_reps %||% 50L)
  if (length(min_reps) != 1L || is.na(min_reps) || min_reps < 1L) {
    stop(bayesim_config_error(
      "stop_on$min_reps must be a single positive integer"
    ))
  }
  check_every <- as.integer(stop_on$check_every %||% 50L)
  if (length(check_every) != 1L || is.na(check_every) || check_every < 1L) {
    stop(bayesim_config_error(
      "stop_on$check_every must be a single positive integer"
    ))
  }
  list(
    estimand = estimand,
    measure = measure,
    target_mcse = target_mcse,
    min_reps = min_reps,
    check_every = check_every
  )
}

#' Convert SimulationConfig to Plain List for Hashing
#'
#' Converts an S7 SimulationConfig object to a plain list suitable for
#' hashing or serialization. Excludes runtime-specific fields like
#' result_path and checkpoint_every.
#'
#' @param config An S7 SimulationConfig object or a `StudySpec` created by
#'   [new_study_spec()].
#'
#' @return A named list containing the configuration specification.
#'
#' @noRd
#'
#' @examples
#' \dontrun{
#' config <- simulation_config(...)
#' spec <- as_config_spec(config)
#' # spec can now be serialized or hashed
#' }
as_config_spec <- function(config) {
  if (is_study_spec(config)) {
    study <- config
  } else {
    if (!S7::S7_inherits(config, SimulationConfig)) {
      cli::cli_abort(
        "config must be a SimulationConfig object"
      )
    }
    # Extract properties that define the simulation identity. exclude
    # runtime policy (result_path, checkpoint_every, checkpoint_format, retain,
    # max_errors) — changing retention or error tolerance must not invalidate
    # resume. stop_on (adaptive stopping) is also runtime policy and
    # excluded here.
    study <- new_study_spec(config)
  }

  spec <- list(
    data_grid = study$data_grid,
    fit_grid = study$fit_grid,
    task_grid = study$task_grid,
    data_generator_spec = capture_function_signature(
      study$data_generator
    ),
    fitter_spec = capture_fitter_spec(study$fitter),
    metrics_spec = capture_metrics_spec(study$metrics),
    n_replicates = study$n_replicates,
    seed = study$seed
  )

  spec
}

#' Capture Function Signature as String
#'
#' Creates a hashable representation of a function's signature.
#'
#' @param fn A function.
#'
#' @return A character string representing the function signature.
#'
#' @noRd
capture_function_signature <- function(fn) {
  if (!is.function(fn)) {
    return(NA_character_)
  }

  tryCatch(
    {
      env <- environment(fn)
      env_name <- if (is.null(env)) "" else environmentName(env)
      reference <- NULL

      namespace_name <- NULL
      if (grepl("^namespace:", env_name)) {
        namespace_name <- sub("^namespace:", "", env_name)
      } else if (nzchar(env_name) && env_name %in% loadedNamespaces()) {
        namespace_name <- env_name
      }

      if (!is.null(namespace_name)) {
        ns <- namespace_name
        ns_env <- asNamespace(ns)
        candidates <- ls(ns_env, all.names = TRUE)
        matches <- candidates[vapply(
          candidates,
          function(name) {
            identical(get(name, envir = ns_env), fn)
          },
          logical(1)
        )]

        if (length(matches) == 1) {
          reference <- list(
            package = ns,
            name = matches[[1]],
            version = as.character(getNamespaceVersion(ns))
          )
        }
      }

      args <- formals(fn)
      bdy <- body(fn)
      body_hash <- if (needs_canonicalization(bdy)) {
        digest::digest(
          canonicalize_s7(bdy, strip_srcref = TRUE),
          algo = "xxhash64"
        )
      } else {
        digest::digest(capture.output(print(bdy)))
      }

      # Hash the default expressions as well (#102): two generators that
      # differ only in a default argument generate different data but used
      # to share a fingerprint, so resume accepted the stored outcomes as if
      # generated under the new configuration. A formal without a default is
      # stored as the empty symbol and deparses distinctly from an explicit
      # default. Deparse exactly (hex doubles, 1L vs 1) so a change below
      # print precision or of type still changes the hash; deparse ignores
      # srcref, so the text is stable across sessions. Any S7 object embedded
      # directly in formals (e.g. via `formals<-`) is canonicalized first so
      # deparse() does not collapse distinct objects to `<object>` and stays
      # stable across S7 versions.
      args_hash <- if (needs_canonicalization(args)) {
        digest::digest(
          canonicalize_s7(args, strip_srcref = TRUE),
          algo = "xxhash64"
        )
      } else {
        digest::digest(
          deparse(
            args,
            control = c(
              "keepInteger",
              "keepNA",
              "niceNames",
              "showAttributes",
              "hexNumeric"
            )
          ),
          algo = "xxhash64"
        )
      }

      # Hash the values of closure-captured free variables. The body hash
      # alone is identical for two functions whose bodies match but whose
      # captured environments bind different values (e.g. `f <- local({
      # n <- 50; function(ds, ctx) rnorm(n, sd = n) })` with different `n`),
      # which would silently equate genuinely different generators at resume
      # time. Only user-defined closure environments are hashed: namespaced
      # functions are pinned by `reference` (package/name/version), and
      # base/global environments cannot be fingerprinted meaningfully.
      closure_hash <- NA_character_
      if (
        !is.null(env) &&
          !isNamespace(env) &&
          !identical(env, globalenv()) &&
          !identical(env, baseenv()) &&
          !identical(env, emptyenv())
      ) {
        free_vars <- setdiff(
          all.vars(as.call(c(
            quote(list),
            c(
              list(body(fn)),
              Filter(function(d) !identical(d, quote(expr = )), as.list(args))
            )
          ))),
          names(args)
        )
        captured <- free_vars[vapply(
          free_vars,
          exists,
          logical(1),
          envir = env,
          inherits = FALSE
        )]
        if (length(captured) > 0) {
          active_map <- rlang::env_binding_are_active(env, captured)
          lazy_map <- rlang::env_binding_are_lazy(env, captured)
          hashes <- vapply(
            captured,
            function(name) {
              tryCatch(
                {
                  if (isTRUE(active_map[[name]])) {
                    digest::digest(
                      canonicalize_s7(
                        activeBindingFunction(name, env),
                        strip_srcref = TRUE
                      ),
                      algo = "xxhash64"
                    )
                  } else if (isTRUE(lazy_map[[name]])) {
                    # Isolate the single unevaluated promise without forcing it.
                    c_env <- rlang::env_clone(env, parent = emptyenv())
                    attributes(c_env) <- NULL
                    other <- setdiff(ls(c_env, all.names = TRUE), name)
                    if (length(other) > 0L) {
                      rm(list = other, envir = c_env)
                    }
                    digest::digest(c_env, algo = "xxhash64")
                  } else {
                    digest::digest(
                      canonicalize_s7(
                        get(name, envir = env, inherits = FALSE)
                      ),
                      algo = "xxhash64"
                    )
                  }
                },
                error = function(e) NA_character_
              )
            },
            character(1)
          )
          # Unhashable bindings (environments, external pointers) are
          # omitted rather than poisoning the fingerprint.
          hashes <- hashes[!is.na(hashes)]
          if (length(hashes) > 0) {
            closure_hash <- digest::digest(
              sort(paste(names(hashes), hashes, sep = "=")),
              algo = "xxhash64"
            )
          }
        }
      }

      list(
        rehydratable = !is.null(reference),
        reference = reference,
        environment = env_name,
        args = names(args),
        defaults_hash = args_hash,
        body_hash = body_hash,
        closure_hash = closure_hash
      )
    },
    error = function(e) {
      NA_character_
    }
  )
}

#' Stored state of an S7 object
#'
#' Every attribute of the object except `class` and S7's own bookkeeping:
#' `S7_class` before S7 1.0.0, and from 1.0.0 everything under S7's `_S7_`
#' prefix (`_S7_class`, `_S7_version`). The prefix rather than a list of names
#' keeps attributes that a later S7 adds under it out of component specs too.
#' Attributes are kept rather than declared property names because a property
#' with a custom getter and setter may store its value under another attribute
#' name. Attributes matching declared properties are ordered by the class's
#' declared property order (`S7::prop_names(x)`), followed by any extra stored
#' attributes in their existing stored order, so clearing a declared property
#' to `NULL` and setting it again produces the same attribute order under both
#' S7 0.2.2 and S7 1.0.0 without changing the order of freshly constructed
#' objects (including custom-setter classes). Keeps component specs, and with
#' them the fingerprint and the run manifest, the same across S7 versions.
#'
#' A property set to `NULL` after construction is dropped too. S7 0.2.2
#' removed its attribute; S7 1.0.0 stores the marker symbol `\001NULL\001`
#' instead (`pseudo_null()` in S7's `src/prop.c`, which S7 does not export).
#' Only that exact symbol is dropped, not symbols in general.
#'
#' @param x An S7 object.
#'
#' @return A named list of attribute values.
#'
#' @noRd
s7_object_state <- function(x) {
  attrs <- attributes(x)
  nms <- names(attrs)
  attrs <- attrs[!(nms %in% c("class", "S7_class") | startsWith(nms, "_S7_"))]
  s7_null <- as.name("\001NULL\001")
  attrs <- Filter(function(value) !identical(value, s7_null), attrs)
  if (length(attrs) == 0L) {
    return(attrs)
  }
  declared <- S7::prop_names(x)
  ordered_names <- c(
    intersect(declared, names(attrs)),
    setdiff(names(attrs), declared)
  )
  attrs[ordered_names]
}

#' Check whether an environment is a user-defined environment
#'
#' Excludes namespaces, `globalenv()`, `baseenv()`, `emptyenv()`, and attached
#' package environments.
#'
#' @param e An object to check.
#' @return Logical scalar.
#' @noRd
is_user_env <- function(e) {
  is.environment(e) &&
    !isNamespace(e) &&
    !identical(e, globalenv()) &&
    !identical(e, baseenv()) &&
    !identical(e, emptyenv()) &&
    !startsWith(environmentName(e), "package:")
}

SRCREF_ATTR_NAMES <- c("srcref", "srcfile", "wholeSrcref")
MISSING_BINDING_SENTINEL <- new.env(parent = emptyenv())

#' Check whether any attribute of `x` needs canonicalization
#' @noRd
attrs_need_canonicalization <- function(x, seen) {
  attrs <- attributes(x)
  if (is.null(attrs)) {
    return(FALSE)
  }
  nms <- names(attrs)
  for (i in seq_along(attrs)) {
    if (!is.null(nms) && nms[i] %in% SRCREF_ATTR_NAMES) {
      next
    }
    if (identical(.subset2(attrs, i), quote(expr = ))) {
      next
    }
    if (needs_canonicalization(.subset2(attrs, i), seen)) {
      return(TRUE)
    }
  }
  FALSE
}

#' Cycle-safe predicate checking whether `x` contains any S7 object or
#' unnormalized `bayesim_fit_result` timing
#' @noRd
needs_canonicalization <- function(x, seen = NULL) {
  if (missing(x) || identical(x, quote(expr = )) || is.null(x)) {
    return(FALSE)
  }
  if (S7::S7_inherits(x)) {
    return(TRUE)
  }
  if (is_bayesim_fit_result(x) && is.list(x)) {
    raw <- unclass(x)
    raw_names <- names(raw)
    if (!is.null(raw_names)) {
      timing_idx <- match("timing", raw_names, nomatch = 0L)
      if (timing_idx > 0L && !is.null(.subset2(raw, timing_idx))) {
        return(TRUE)
      }
    }
  }
  if (is.null(seen)) {
    seen <- new.env(parent = emptyenv())
  }
  if (is.environment(x)) {
    if (!is_user_env(x)) {
      return(FALSE)
    }
    addr <- rlang::obj_address(x)
    if (exists(addr, envir = seen, inherits = FALSE)) {
      return(FALSE)
    }
    assign(addr, TRUE, envir = seen)
    if (attrs_need_canonicalization(x, seen)) {
      return(TRUE)
    }
    nms <- ls(x, all.names = TRUE)
    if (length(nms) > 0L) {
      active <- rlang::env_binding_are_active(x, nms)
      lazy <- rlang::env_binding_are_lazy(x, nms)
      for (i in seq_along(nms)) {
        nm <- nms[[i]]
        if (active[[i]]) {
          if (needs_canonicalization(activeBindingFunction(nm, x), seen)) {
            return(TRUE)
          }
          next
        }
        if (lazy[[i]]) {
          next
        }
        val <- tryCatch(
          {
            if (
              identical(get(nm, envir = x, inherits = FALSE), quote(expr = ))
            ) {
              MISSING_BINDING_SENTINEL
            } else {
              get(nm, envir = x, inherits = FALSE)
            }
          },
          error = function(e) MISSING_BINDING_SENTINEL
        )
        if (
          !identical(val, MISSING_BINDING_SENTINEL) &&
            needs_canonicalization(val, seen)
        ) {
          return(TRUE)
        }
      }
    }
    par <- parent.env(x)
    if (is_user_env(par) && needs_canonicalization(par, seen)) {
      return(TRUE)
    }
    return(FALSE)
  }
  if (attrs_need_canonicalization(x, seen)) {
    return(TRUE)
  }
  if (is.function(x)) {
    if (is.primitive(x)) {
      return(FALSE)
    }
    if (needs_canonicalization(formals(x), seen)) {
      return(TRUE)
    }
    if (needs_canonicalization(body(x), seen)) {
      return(TRUE)
    }
    env <- environment(x)
    if (is_user_env(env) && needs_canonicalization(env, seen)) {
      return(TRUE)
    }
    return(FALSE)
  }
  if (is.pairlist(x) || is.call(x) || is.expression(x) || is.list(x)) {
    raw <- if (is.object(x)) unclass(x) else x
    for (i in seq_along(raw)) {
      if (identical(.subset2(raw, i), quote(expr = ))) {
        next
      }
      if (needs_canonicalization(.subset2(raw, i), seen)) {
        return(TRUE)
      }
    }
    return(FALSE)
  }
  FALSE
}

#' Look up an already-canonicalized environment in `seen`
#' @noRd
find_seen_env <- function(x, seen) {
  addr <- rlang::obj_address(x)
  if (exists(addr, envir = seen, inherits = FALSE)) {
    get(addr, envir = seen, inherits = FALSE)
  } else {
    NULL
  }
}

#' Canonicalize attributes of `x` without S3 dispatch
#' @noRd
canonicalize_attrs_build <- function(
  x,
  seen,
  drop_srcref = FALSE,
  strip_srcref = FALSE,
  plain_s7_state = FALSE
) {
  attrs <- attributes(x)
  if (is.null(attrs)) {
    return(NULL)
  }
  nms <- names(attrs)
  drop <- drop_srcref || strip_srcref
  if (drop && !is.null(nms)) {
    keep <- !(nms %in% SRCREF_ATTR_NAMES)
    attrs <- attrs[keep]
    nms <- names(attrs)
    if (length(attrs) == 0L) {
      return(NULL)
    }
  }
  out <- vector("list", length(attrs))
  names(out) <- nms
  for (i in seq_along(attrs)) {
    if (identical(.subset2(attrs, i), quote(expr = ))) {
      out[i] <- list(quote(expr = ))
    } else if (!is.null(nms) && nms[i] %in% SRCREF_ATTR_NAMES) {
      out[i] <- list(.subset2(attrs, i))
    } else {
      out[i] <- list(canonicalize_s7_build(
        .subset2(attrs, i),
        seen,
        strip_srcref = strip_srcref,
        plain_s7_state = plain_s7_state
      ))
    }
  }
  out
}

#' Build a canonicalized copy of a user environment (cycle-safe, sorted keys)
#' @noRd
canonicalize_env_build <- function(
  x,
  seen,
  include_attrs = TRUE,
  s7_env = FALSE,
  strip_srcref = FALSE,
  plain_s7_state = FALSE
) {
  existing <- find_seen_env(x, seen)
  if (!is.null(existing)) {
    return(existing)
  }

  nms <- sort(ls(x, all.names = TRUE), method = "radix")
  active <- if (length(nms) > 0L) {
    rlang::env_binding_are_active(x, nms)
  } else {
    logical(0)
  }
  lazy <- if (length(nms) > 0L) {
    rlang::env_binding_are_lazy(x, nms)
  } else {
    logical(0)
  }
  has_lazy <- any(lazy)

  # Note: unevaluated promises (delayedAssign) are preserved via env_clone()
  # without forcing them. R provides no public API to inspect or rewrite an
  # unforced promise's evaluation environment, so an unforced promise whose own
  # evaluation environment captures an S7 object remains S7-version-dependent.
  out_env <- if (has_lazy) {
    cloned <- rlang::env_clone(x, parent = emptyenv())
    attributes(cloned) <- NULL
    cloned
  } else {
    new.env(parent = emptyenv())
  }

  assign(rlang::obj_address(x), out_env, envir = seen)

  par <- parent.env(x)
  new_par <- if (is_user_env(par)) {
    if (
      !is.null(find_seen_env(par, seen)) ||
        strip_srcref ||
        needs_canonicalization(par)
    ) {
      canonicalize_s7_build(
        par,
        seen,
        strip_srcref = strip_srcref,
        plain_s7_state = FALSE
      )
    } else {
      par
    }
  } else {
    par
  }
  parent.env(out_env) <- new_par

  for (i in seq_along(nms)) {
    nm <- nms[[i]]
    if (lazy[[i]]) {
      next
    }
    if (active[[i]]) {
      if (has_lazy) {
        rm(list = nm, envir = out_env)
      }
      makeActiveBinding(
        nm,
        canonicalize_s7_build(
          activeBindingFunction(nm, x),
          seen,
          strip_srcref = strip_srcref,
          plain_s7_state = plain_s7_state
        ),
        out_env
      )
      next
    }
    val <- tryCatch(
      {
        if (identical(get(nm, envir = x, inherits = FALSE), quote(expr = ))) {
          MISSING_BINDING_SENTINEL
        } else {
          get(nm, envir = x, inherits = FALSE)
        }
      },
      error = function(e) MISSING_BINDING_SENTINEL
    )
    if (identical(val, MISSING_BINDING_SENTINEL)) {
      if (!has_lazy) {
        assign(nm, quote(expr = ), envir = out_env)
      }
    } else {
      new_val <- canonicalize_s7_build(
        val,
        seen,
        strip_srcref = strip_srcref,
        plain_s7_state = plain_s7_state
      )
      if (!has_lazy || !identical(new_val, val, ignore.srcref = FALSE)) {
        assign(nm, new_val, envir = out_env)
      }
    }
  }

  if (s7_env) {
    state <- s7_object_state(x)
    props <- lapply(
      state,
      canonicalize_s7_build,
      seen = seen,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    attr(out_env, "bayesim_s7_state") <- list(
      class = class(x)[1],
      properties = props
    )
    attr(out_env, "class") <- NULL
  } else if (include_attrs) {
    new_attrs <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    if (!is.null(new_attrs)) {
      attributes(out_env) <- new_attrs
    }
  }
  for (nm in nms) {
    if (bindingIsLocked(nm, x)) {
      lockBinding(nm, out_env)
    }
  }
  if (environmentIsLocked(x)) {
    lockEnvironment(out_env)
  }
  out_env
}

#' Recursive builder for [canonicalize_s7()]
#' @noRd
canonicalize_s7_build <- function(
  x,
  seen,
  strip_srcref = FALSE,
  plain_s7_state = FALSE
) {
  if (missing(x) || identical(x, quote(expr = ))) {
    return(quote(expr = ))
  }
  if (is.null(x)) {
    return(NULL)
  }
  if (S7::S7_inherits(x)) {
    if (is.environment(x)) {
      if (plain_s7_state) {
        plain_key <- paste0("plain:", rlang::obj_address(x))
        if (exists(plain_key, envir = seen, inherits = FALSE)) {
          return(list("__bayesim_s7_cycle__" = TRUE))
        }
        assign(plain_key, TRUE, envir = seen)
        nms <- sort(ls(x, all.names = TRUE), method = "radix")
        active <- if (length(nms) > 0L) {
          rlang::env_binding_are_active(x, nms)
        } else {
          logical(0)
        }
        lazy <- if (length(nms) > 0L) {
          rlang::env_binding_are_lazy(x, nms)
        } else {
          logical(0)
        }
        bindings <- list()
        for (i in seq_along(nms)) {
          nm <- nms[[i]]
          if (lazy[[i]]) {
            bindings[nm] <- list(list("__bayesim_lazy_binding__" = TRUE))
          } else if (active[[i]]) {
            act_hash <- tryCatch(
              digest::digest(
                canonicalize_s7(
                  activeBindingFunction(nm, x),
                  strip_srcref = TRUE
                ),
                algo = "xxhash64"
              ),
              error = function(e) NA_character_
            )
            bindings[nm] <- list(list(
              "__bayesim_active_binding__" = act_hash
            ))
          } else {
            val <- tryCatch(
              {
                if (
                  identical(
                    get(nm, envir = x, inherits = FALSE),
                    quote(expr = )
                  )
                ) {
                  MISSING_BINDING_SENTINEL
                } else {
                  get(nm, envir = x, inherits = FALSE)
                }
              },
              error = function(e) MISSING_BINDING_SENTINEL
            )
            bindings[nm] <- if (identical(val, MISSING_BINDING_SENTINEL)) {
              list(list("__bayesim_missing_binding__" = TRUE))
            } else {
              list(canonicalize_s7_build(
                val,
                seen,
                strip_srcref = strip_srcref,
                plain_s7_state = TRUE
              ))
            }
          }
        }
        state <- s7_object_state(x)
        return(list(
          "__bayesim_s7_object__" = TRUE,
          class = class(x)[1],
          properties = lapply(
            state,
            canonicalize_s7_build,
            seen = seen,
            strip_srcref = strip_srcref,
            plain_s7_state = TRUE
          ),
          bindings = bindings
        ))
      }
      return(canonicalize_env_build(
        x,
        seen,
        include_attrs = FALSE,
        s7_env = TRUE,
        strip_srcref = strip_srcref,
        plain_s7_state = FALSE
      ))
    }
    state <- s7_object_state(x)
    res <- list(
      class = class(x)[1],
      properties = lapply(
        state,
        canonicalize_s7_build,
        seen = seen,
        strip_srcref = strip_srcref,
        plain_s7_state = plain_s7_state
      )
    )
    if (!identical(typeof(x), typeof(S7::S7_object()))) {
      base_data <- S7::S7_data(x)
      if (!is.null(base_data) && !is.null(attributes(base_data))) {
        attributes(base_data) <- NULL
      }
      res$data <- canonicalize_s7_build(
        base_data,
        seen,
        strip_srcref = strip_srcref,
        plain_s7_state = plain_s7_state
      )
    }
    if (plain_s7_state) {
      return(c(list("__bayesim_s7_object__" = TRUE), res))
    }
    return(structure(res, class = "bayesim_s7_state"))
  }
  if (is.environment(x)) {
    if (!is_user_env(x)) {
      return(x)
    }
    existing <- find_seen_env(x, seen)
    if (!is.null(existing)) {
      return(existing)
    }
    if (!strip_srcref && !needs_canonicalization(x)) {
      return(x)
    }
    return(canonicalize_env_build(
      x,
      seen,
      include_attrs = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    ))
  }
  if (is.function(x)) {
    if (is.primitive(x)) {
      return(x)
    }
    needs_can <- needs_canonicalization(x)
    if (!needs_can && !strip_srcref) {
      return(x)
    }
    out <- x
    new_fmls <- canonicalize_s7_build(
      formals(x),
      seen,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    new_bdy <- canonicalize_s7_build(
      body(x),
      seen,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    env <- environment(x)
    new_env <- if (
      is_user_env(env) &&
        (needs_can || strip_srcref || !is.null(find_seen_env(env, seen)))
    ) {
      canonicalize_s7_build(
        env,
        seen,
        strip_srcref = strip_srcref,
        plain_s7_state = FALSE
      )
    } else {
      env
    }
    new_attrs <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    if (!identical(new_fmls, formals(x), ignore.srcref = FALSE)) {
      formals(out) <- new_fmls
    }
    if (!identical(new_bdy, body(x), ignore.srcref = FALSE)) {
      body(out) <- new_bdy
    }
    environment(out) <- new_env
    attributes(out) <- new_attrs
    return(out)
  }
  if (is.pairlist(x)) {
    raw <- if (is.object(x)) unclass(x) else x
    out <- vector("list", length(raw))
    for (i in seq_along(raw)) {
      if (identical(.subset2(raw, i), quote(expr = ))) {
        out[i] <- list(quote(expr = ))
      } else {
        out[i] <- list(canonicalize_s7_build(
          .subset2(raw, i),
          seen,
          strip_srcref = strip_srcref,
          plain_s7_state = plain_s7_state
        ))
      }
    }
    res <- as.pairlist(out)
    attributes(res) <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    return(res)
  }
  if (is.call(x)) {
    raw <- if (is.object(x)) unclass(x) else x
    out <- raw
    for (i in seq_along(raw)) {
      if (!identical(.subset2(raw, i), quote(expr = ))) {
        el <- .subset2(raw, i)
        new_el <- canonicalize_s7_build(
          el,
          seen,
          strip_srcref = strip_srcref,
          plain_s7_state = plain_s7_state
        )
        if (!identical(new_el, el, ignore.srcref = FALSE)) {
          out[i] <- list(new_el)
        }
      }
    }
    attributes(out) <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    return(out)
  }
  if (is.expression(x)) {
    raw <- if (is.object(x)) unclass(x) else x
    out <- vector("list", length(raw))
    for (i in seq_along(raw)) {
      if (identical(.subset2(raw, i), quote(expr = ))) {
        out[i] <- list(quote(expr = ))
      } else {
        out[i] <- list(canonicalize_s7_build(
          .subset2(raw, i),
          seen,
          strip_srcref = strip_srcref,
          plain_s7_state = plain_s7_state
        ))
      }
    }
    res <- as.expression(out)
    attributes(res) <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = TRUE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    return(res)
  }
  if (is.list(x)) {
    is_fit_res <- is_bayesim_fit_result(x)
    raw <- if (is.object(x)) unclass(x) else x
    raw_names <- names(raw)
    out <- raw
    for (i in seq_along(raw)) {
      if (
        is_fit_res && !is.null(raw_names) && identical(raw_names[i], "timing")
      ) {
        out[i] <- list(NULL)
      } else if (!identical(.subset2(raw, i), quote(expr = ))) {
        el <- .subset2(raw, i)
        new_el <- canonicalize_s7_build(
          el,
          seen,
          strip_srcref = strip_srcref,
          plain_s7_state = plain_s7_state
        )
        if (!identical(new_el, el, ignore.srcref = FALSE)) {
          out[i] <- list(new_el)
        }
      }
    }
    attributes(out) <- canonicalize_attrs_build(
      x,
      seen,
      drop_srcref = FALSE,
      strip_srcref = strip_srcref,
      plain_s7_state = plain_s7_state
    )
    return(out)
  }
  if (is.null(attributes(x))) {
    return(x)
  }
  out <- x
  attributes(out) <- canonicalize_attrs_build(
    x,
    seen,
    drop_srcref = FALSE,
    strip_srcref = strip_srcref,
    plain_s7_state = plain_s7_state
  )
  out
}

#' Canonicalize S7 objects for version-independent hashing
#'
#' Recursively replaces any S7 object with a plain S3 list holding its primary
#' class name, [s7_object_state()], and (for classes extending a base type)
#' canonicalized underlying base payload. Also normalizes wall-clock `timing`
#' on `bayesim_fit_result` objects in the hash-only copy without mutating live
#' runtime objects. Walks lists, pairlists, calls, expressions, functions,
#' user environments (cycle-safe, preserving active bindings and unevaluated
#' promises), and attributes without S3 dispatch. Values containing no S7
#' objects (and no `bayesim_fit_result` timing to normalize) are returned
#' untouched so existing hashes remain byte-identical.
#'
#' @param x Any R object, expression, or pairlist.
#' @param strip_srcref Logical; if `TRUE`, strip `srcref`/`srcfile`/`wholeSrcref`
#'   attributes recursively even on nested closures without S7 objects.
#' @param plain_s7_state Logical; if `TRUE`, omit the `"bayesim_s7_state"` S3
#'   class from canonicalized S7 lists so `jsonlite::toJSON()` can serialize
#'   nested S7 properties.
#'
#' @return A version-independent representation of `x`.
#'
#' @noRd
canonicalize_s7 <- function(x, strip_srcref = FALSE, plain_s7_state = FALSE) {
  if (missing(x) || identical(x, quote(expr = ))) {
    return(quote(expr = ))
  }
  if (is.null(x)) {
    return(NULL)
  }
  if (!strip_srcref && !needs_canonicalization(x)) {
    return(x)
  }
  seen <- new.env(parent = emptyenv())
  canonicalize_s7_build(
    x,
    seen,
    strip_srcref = strip_srcref,
    plain_s7_state = plain_s7_state
  )
}

#' Capture Fitter Specification
#'
#' Creates a hashable representation of a fitter's configuration.
#'
#' @param fitter An S7 Fitter object or NULL.
#'
#' @return A list or NA if NULL.
#'
#' @noRd
capture_fitter_spec <- function(fitter) {
  if (is.null(fitter)) {
    return(NA)
  }

  if (S7::S7_inherits(fitter)) {
    props <- s7_object_state(fitter)
    if (needs_canonicalization(props)) {
      props <- canonicalize_s7(props, plain_s7_state = TRUE)
    }

    return(list(
      class = class(fitter)[1],
      package_version = namespaced_object_version(class(fitter)[1]),
      properties = props,
      rehydratable = grepl("::", class(fitter)[1], fixed = TRUE)
    ))
  }

  NA
}

#' Capture Metrics Specification
#'
#' Creates a hashable representation of metrics configuration.
#'
#' @param metrics A list of Metric objects or NULL.
#'
#' @return A list or NA if NULL.
#'
#' @noRd
capture_metrics_spec <- function(metrics) {
  if (is.null(metrics)) {
    return(list())
  }

  specs <- lapply(metrics, function(m) {
    if (S7::S7_inherits(m)) {
      props <- s7_object_state(m)
      if (needs_canonicalization(props)) {
        props <- canonicalize_s7(props, plain_s7_state = TRUE)
      }

      list(
        class = class(m)[1],
        package_version = namespaced_object_version(class(m)[1]),
        properties = props,
        rehydratable = grepl("::", class(m)[1], fixed = TRUE)
      )
    } else {
      NA_character_
    }
  })

  specs
}

#' Compute Configuration Fingerprint
#'
#' Computes a cryptographic hash of the simulation configuration.
#' The fingerprint uniquely identifies a simulation configuration
#' for caching and deduplication purposes.
#'
#' The fingerprint excludes runtime policy settings:
#' - `result_path`: Output location doesn't affect simulation identity
#' - `checkpoint_every` / `checkpoint_format`: checkpoint cadence/format is runtime optimization
#' - `retain`: retention is runtime policy; fingerprint exclusion does not
#'   make every retention change legal on resume (a compatible resume may
#'   narrow retention; widening is rejected once completed outcomes lack the
#'   requested artifacts)
#' - `max_errors`: error tolerance is runtime policy
#'
#' @param config An S7 SimulationConfig object or a `StudySpec` created by
#'   [new_study_spec()].
#'
#' @return A character string containing the SHA256 hash of the study design.
#'
#' @noRd
#'
#' @examples
#' \dontrun{
#' config <- simulation_config(
#'   data_grid = data.frame(n = 100),
#'   fit_grid = data.frame(model = "baseline"),
#'   data_generator = my_data_gen,
#'   n_replicates = 10L,
#'   seed = 42L
#' )
#'
#' fingerprint <- compute_config_fingerprint(config)
#' # Use fingerprint for caching or deduplication
#' }
compute_config_fingerprint <- function(config) {
  if (!S7::S7_inherits(config, SimulationConfig) && !is_study_spec(config)) {
    cli::cli_abort(
      "config must be a SimulationConfig object"
    )
  }

  spec <- as_config_spec(config)

  # Convert to JSON for stable serialization, then hash. JSON cannot encode
  # arbitrary R objects (e.g. brms formula/family objects in fit_grid), so fall
  # back to a serialized digest when toJSON fails. The serialized digest is
  # still stable across sessions for the same object structure.
  json_str <- tryCatch(
    jsonlite::toJSON(
      spec,
      auto_unbox = TRUE,
      digits = NA,
      null = "null"
    ),
    error = function(e) NULL
  )

  if (is.null(json_str)) {
    return(digest::digest(spec, algo = "sha256"))
  }

  digest::digest(json_str, algo = "sha256", serialize = FALSE)
}

#' Stable simulation-design fingerprint
#'
#' Returns the stable hash bayesim uses to validate checkpoint compatibility.
#' The fingerprint covers the study design (grids, generator, fitter, metrics,
#' replicate count, and seed) and intentionally excludes runtime policy such as
#' output paths, retention, checkpoint cadence, and adaptive stopping.
#'
#' @param config A simulation configuration created by [simulation_config()].
#' @return A scalar SHA-256 character string.
#' @export
#' @seealso [simulation_config()], [run_simulation()]
#' @examples
#' \dontrun{
#' config_fingerprint(config)
#' }
config_fingerprint <- function(config) {
  compute_config_fingerprint(config)
}

#' Check if Object is a SimulationConfig
#'
#' @param x An object to check.
#'
#' @return TRUE if x is a SimulationConfig, FALSE otherwise.
#'
#' @noRd
is_simulation_config <- function(x) {
  S7::S7_inherits(x, SimulationConfig)
}


#' Get Total Number of Tasks in Configuration
#'
#' Calculates the total number of simulation tasks based on the configuration.
#' Each task is one (data_spec, fit_spec, replicate) combination.
#'
#' @param config An S7 SimulationConfig object.
#'
#' @return Integer. Total number of tasks.
#'
#' @noRd
#'
#' @examples
#' \dontrun{
#' config <- simulation_config(
#'   data_grid = data.frame(n = c(100, 500)),  # 2 rows
#'   fit_grid = data.frame(model = c("A", "B")),  # 2 rows
#'   n_replicates = 100L,
#'   ...
#' )
#' get_total_tasks(config)  # Returns 400 (2 * 2 * 100)
#' }
get_total_tasks <- function(config) {
  if (!S7::S7_inherits(config, SimulationConfig)) {
    cli::cli_abort("config must be a SimulationConfig object")
  }

  if (!is.null(config@task_grid)) {
    return(nrow(config@task_grid))
  }

  nrow(config@data_grid) * nrow(config@fit_grid) * config@n_replicates
}

namespaced_object_version <- function(class_name) {
  if (!is.character(class_name) || length(class_name) != 1) {
    return(NULL)
  }

  parts <- strsplit(class_name, "::", fixed = TRUE)[[1]]
  if (length(parts) != 2) {
    return(NULL)
  }

  as.character(getNamespaceVersion(parts[[1]]))
}
