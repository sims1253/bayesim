# CmdStanFitter -----------------------------------------------------------
#
# A fitter for user-supplied Stan programs, for researchers who want their own
# Stan models without brms. See D2. cmdstanr caches compiled binaries by file
# hash natively, so there is no model-bank integration; each daemon
# compiles-or-cache-hits on first use.

# The S7 class. The public constructor (below, same name) auto-derives
# supports_* from the generated-quantity capabilities. Raw Stan has no
# generic newdata prediction contract, so supports_predictions remains FALSE;
# an `epred` GQ is exposed through predict_epred() for LOO-based metrics.
CmdStanFitter_class <- S7::new_class(
  "CmdStanFitter",
  parent = Fitter,
  properties = list(
    name = S7::new_property(S7::class_character, default = "cmdstan"),
    supports_predictions = S7::new_property(S7::class_logical, default = FALSE),
    supports_log_lik = S7::new_property(S7::class_logical, default = FALSE),
    supports_loo = S7::new_property(S7::class_logical, default = FALSE),
    # TRUE when the constructor receives an `epred` GQ name (see below).
    supports_epred = S7::new_property(S7::class_logical, default = FALSE),
    stan_file = S7::new_property(
      S7::new_union(S7::class_character, NULL),
      default = NULL
    ),
    stan_code = S7::new_property(
      S7::new_union(S7::class_character, NULL),
      default = NULL
    ),
    stan_data = S7::new_property(S7::class_function),
    log_lik_name = S7::new_property(
      S7::new_union(S7::class_character, NULL),
      default = NULL
    ),
    epred_name = S7::new_property(
      S7::new_union(S7::class_character, NULL),
      default = NULL
    ),
    chains = S7::new_property(S7::class_integer, default = 4L),
    iter_warmup = S7::new_property(S7::class_integer, default = 1000L),
    iter_sampling = S7::new_property(S7::class_integer, default = 1000L),
    adapt_delta = S7::new_property(
      S7::new_union(S7::class_numeric, NULL),
      default = NULL
    ),
    max_treedepth = S7::new_property(
      S7::new_union(S7::class_integer, NULL),
      default = NULL
    ),
    parallel_chains = S7::new_property(S7::class_integer, default = 1L),
    init = S7::new_property(S7::class_any, default = NULL),
    extra_args = S7::new_property(
      S7::new_union(S7::class_list, NULL),
      default = NULL
    )
  )
)

#' @title CmdStan Fitter (user-supplied Stan programs)
#' @description
#' Run user-supplied Stan programs via cmdstanr without brms. Compilation is
#' cached by cmdstanr (by file hash); each daemon compiles-or-cache-hits on
#' first use, so there is no model-bank integration.
#'
#' The Stan program may declare generated-quantities blocks for `log_lik` (a
#' vector of pointwise log-likelihoods) and optionally `epred` (the expectation
#' `mu`). Declare their names via the `log_lik` / `epred` arguments.
#'
#' **Newdata prediction is out of scope** (raw Stan has no newdata semantics):
#' `supports_predictions` is always FALSE. When `epred` is supplied,
#' `predict_epred` returns the in-sample GQ matrix for LOO-based metrics, while
#' `predict_fit` remains unsupported. Test-set metrics require brms or a custom
#' fitter.
#'
#' @param stan_file Path to a `.stan` file, or NULL if `stan_code` is supplied.
#' @param stan_code Character string of Stan code (used when `stan_file` is
#'   NULL). Either `stan_file` or `stan_code` is required.
#' @param stan_data Function `function(data_bundle, fit_spec) -> list` mapping a
#'   bayesim data bundle + fit spec to the Stan `data` list. Required.
#' @param log_lik Name of the generated-quantities log-lik vector in the Stan
#'   program, or NULL if the program has no log_lik GQ. When NULL,
#'   `supports_log_lik`/`supports_loo` are FALSE and elpd metrics degrade.
#' @param epred Optional name of an epred/mu GQ matrix or vector. When supplied,
#'   `predict_epred` returns the in-sample GQ matrix (S x N) for LOO-based
#'   metrics; it does not enable newdata predictions.
#' @param chains Integer number of MCMC chains.
#' @param iter_warmup Integer warmup iterations per chain.
#' @param iter_sampling Integer sampling iterations per chain.
#' @param adapt_delta Numeric adapt_delta control parameter, or NULL for Stan
#'   default.
#' @param max_treedepth Integer max_treedepth control parameter, or NULL.
#' @param parallel_chains Integer number of chains to run in parallel.
#' @param init Passed through to `$sample()` (NULL, "random", "0", or a list).
#' @param ... Additional named arguments passed through to cmdstanr's `$sample()`.
#'
#' @return An S7 `CmdStanFitter` object.
#' @export
#' @seealso [Fitter], [BrmsFitter], [LinearRegressionFitter]
#' @examples
#' \dontrun{
#' fitter <- CmdStanFitter(
#'   stan_file = "model.stan",
#'   stan_data = function(bundle, spec) list(N = nrow(bundle$train), y = bundle$train$y),
#'   log_lik = "log_lik"
#' )
#' }
CmdStanFitter <- function(
  stan_file = NULL,
  stan_code = NULL,
  stan_data,
  log_lik = NULL,
  epred = NULL,
  chains = 4L,
  iter_warmup = 1000L,
  iter_sampling = 1000L,
  adapt_delta = NULL,
  max_treedepth = NULL,
  parallel_chains = 1L,
  init = NULL,
  ...
) {
  if (is.null(stan_file) && is.null(stan_code)) {
    stop(bayesim_config_error("One of stan_file or stan_code must be supplied"))
  }
  if (!is.function(stan_data)) {
    stop(bayesim_config_error(
      "stan_data must be a function(data_bundle, fit_spec) -> list"
    ))
  }
  dots <- list(...)
  CmdStanFitter_class(
    stan_file = stan_file,
    stan_code = stan_code,
    stan_data = stan_data,
    log_lik_name = log_lik,
    epred_name = epred,
    chains = as.integer(chains),
    iter_warmup = as.integer(iter_warmup),
    iter_sampling = as.integer(iter_sampling),
    adapt_delta = adapt_delta,
    max_treedepth = if (is.null(max_treedepth)) {
      NULL
    } else {
      as.integer(max_treedepth)
    },
    parallel_chains = as.integer(parallel_chains),
    init = init,
    extra_args = if (length(dots)) dots else NULL,
    # `predict_fit()` is intentionally unsupported for raw Stan because the
    # fitter cannot define newdata semantics. `epred` only enables the separate
    # in-sample predict_epred() path used by LOO metrics.
    supports_predictions = FALSE,
    supports_log_lik = !is.null(log_lik),
    supports_loo = !is.null(log_lik),
    supports_epred = !is.null(epred)
  )
}

# Internal: drop lp__ and the declared GQ variables from a cmdstan variable
# set. posterior::variables() returns element-wise names ("log_lik[1]", ...),
# so a plain setdiff against the bare GQ name would keep every element; match
# the bare name and its indexed elements.
.cmdstan_keep_vars <- function(vars_all, drop_names) {
  drop_names <- drop_names[!vapply(drop_names, is.null, logical(1))]
  drop_names <- unique(c("lp__", unlist(drop_names)))
  pattern <- paste0(
    "^(",
    paste(vapply(drop_names, .escape_regex, character(1)), collapse = "|"),
    ")(\\[|$)"
  )
  vars_all[!grepl(pattern, vars_all)]
}

.escape_regex <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x)

# Internal: compile-or-cache a cmdstan_model. Memoised in a session option
# keyed by file/code hash so each daemon compiles once per distinct stan input.
.cmdstan_model <- function(fitter) {
  cached <- getOption("bayesim.cmdstan_models")
  if (!is.null(fitter@stan_file)) {
    # One entry per path, holding the hash of the contents it was compiled
    # from (#104). Models for one path share one executable, so when the
    # contents change the executable is rebuilt and the entry replaced;
    # otherwise A -> B -> A would reuse A's model running B's executable.
    # Edited `#include` files are not tracked.
    key <- digest::digest(list(
      file = normalizePath(fitter@stan_file, mustWork = FALSE)
    ))
    code <- if (file.exists(fitter@stan_file)) {
      digest::digest(file = fitter@stan_file)
    }
  } else {
    key <- digest::digest(list(file = NULL, code = fitter@stan_code))
    code <- NULL
  }
  entry <- cached[[key]]
  if (!is.null(entry) && identical(entry$code, code)) {
    return(entry$model)
  }
  mod <- if (!is.null(entry)) {
    cmdstanr::cmdstan_model(
      stan_file = fitter@stan_file,
      force_recompile = TRUE
    )
  } else if (!is.null(fitter@stan_file)) {
    # No force_recompile here, so cmdstanr applies its configured default.
    cmdstanr::cmdstan_model(stan_file = fitter@stan_file)
  } else {
    # cmdstan_model() has no stan_code argument (#106).
    cmdstanr::cmdstan_model(
      stan_file = cmdstanr::write_stan_file(fitter@stan_code)
    )
  }
  cached[[key]] <- list(code = code, model = mod)
  options(bayesim.cmdstan_models = cached)
  mod
}

# fit_model ----------------------------------------------------------------
S7::method(fit_model, CmdStanFitter_class) <- function(
  fitter,
  data_bundle,
  fit_spec,
  seed,
  task_ctx
) {
  timer <- make_timer()
  timer$start()
  warnings <- character()

  if (is.null(cmdstanr::cmdstan_version())) {
    stop(bayesim_config_error(
      "cmdstan is not installed; run cmdstanr::install_cmdstan()"
    ))
  }

  # Allow per-task stan_file override via a fit_spec column.
  stan_file <- fit_spec$stan_file %||% fitter@stan_file
  stan_data_list <- fitter@stan_data(data_bundle, fit_spec)
  if (!is.list(stan_data_list)) {
    stop(bayesim_contract_error(
      "stan_data must return a list suitable for cmdstanr"
    ))
  }

  mod <- if (!is.null(stan_file) && !identical(stan_file, fitter@stan_file)) {
    cmdstanr::cmdstan_model(stan_file = stan_file)
  } else {
    .cmdstan_model(fitter)
  }

  sample_args <- list(
    data = stan_data_list,
    seed = seed %||% 0L,
    chains = as.integer(fitter@chains),
    parallel_chains = as.integer(fitter@parallel_chains),
    iter_warmup = as.integer(fitter@iter_warmup),
    iter_sampling = as.integer(fitter@iter_sampling),
    refresh = 0L
  )
  # cmdstanr takes sampler controls as direct $sample() arguments (there is no
  # rstan-style `control` list).
  if (!is.null(fitter@adapt_delta)) {
    sample_args$adapt_delta <- fitter@adapt_delta
  }
  if (!is.null(fitter@max_treedepth)) {
    sample_args$max_treedepth <- as.integer(fitter@max_treedepth)
  }
  if (!is.null(fitter@init)) {
    sample_args$init <- fitter@init
  }
  if (!is.null(fitter@extra_args)) {
    sample_args <- c(sample_args, fitter@extra_args)
  }

  fit <- tryCatch(
    {
      withCallingHandlers(
        do.call(mod$sample, sample_args),
        warning = function(w) {
          warnings <<- c(warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
    },
    error = function(e) {
      stop(bayesim_fit_error(message = conditionMessage(e)))
    }
  )

  timer$stop()

  # Build the S x P draws matrix (exclude lp__ and declared GQ names).
  draws_obj <- fit$draws()
  vars_all <- posterior::variables(draws_obj)
  keep_vars <- .cmdstan_keep_vars(
    vars_all,
    list(fitter@log_lik_name, fitter@epred_name)
  )
  draws_mat <- if (length(keep_vars)) {
    posterior::as_draws_matrix(posterior::subset_draws(
      draws_obj,
      variable = keep_vars
    ))
  } else {
    posterior::as_draws_matrix(draws_obj)
  }

  fit_obj <- list(
    fitter = "cmdstan",
    data_bundle = data_bundle,
    fit = fit,
    stan_data = stan_data_list,
    log_lik_name = fitter@log_lik_name,
    epred_name = fitter@epred_name,
    n_draws = as.integer(fitter@chains * fitter@iter_sampling),
    seed = seed %||% 0L
  )

  fit_result <- new_fit_result(
    success = TRUE,
    fit = fit_obj,
    draws = draws_mat,
    timing = list(
      total = timer$elapsed(),
      warmup = NA_real_,
      sample = NA_real_
    ),
    warnings = warnings,
    error = NULL,
    data_bundle = data_bundle
  )

  # Compute diagnostics against the real result object (consistent with the
  # fitter contract) rather than a bare ad-hoc list.
  fit_result$diagnostics <- fit_diagnostics(fitter, fit_result)

  fit_result
}

# extract_draws -----------------------------------------------------------
S7::method(extract_draws, CmdStanFitter_class) <- function(
  fitter,
  fit_result,
  variables = NULL
) {
  fit_obj <- fit_result$fit
  cmdstan_fit <- fit_obj$fit
  draws_obj <- cmdstan_fit$draws()
  vars_all <- posterior::variables(draws_obj)
  keep <- .cmdstan_keep_vars(
    vars_all,
    list(fitter@log_lik_name, fitter@epred_name)
  )
  if (!is.null(variables)) {
    keep <- intersect(keep, variables)
  }
  if (!length(keep)) {
    return(NULL)
  }
  posterior::as_draws_matrix(posterior::subset_draws(
    draws_obj,
    variable = keep
  ))
}

# log_lik_matrix ----------------------------------------------------------
S7::method(log_lik_matrix, CmdStanFitter_class) <- function(
  fitter,
  fit_result,
  newdata = NULL
) {
  if (is.null(fitter@log_lik_name)) {
    stop(bayesim_config_error(paste(
      "This CmdStanFitter has no log_lik GQ declared. Provide log_lik = '<name>'",
      "in CmdStanFitter() if a metric needs pointwise log-likelihoods."
    )))
  }
  fit_obj <- fit_result$fit
  draws_obj <- fit_obj$fit$draws()
  ll <- posterior::as_draws_matrix(
    posterior::subset_draws(draws_obj, variable = fitter@log_lik_name)
  )
  if (is.null(dim(ll))) {
    # Scalar GQ (no per-observation dimension): pointwise log-likelihoods are
    # unavailable, which silently degrades LOO-based metrics to NA. Alert once
    # per run so the cause is discoverable.
    .warn_once(
      "cmdstan_log_lik_scalar",
      "log_lik_name '{fitter@log_lik_name}' is not vectorized over observations; pointwise log-likelihood is unavailable and LOO-based metrics will return NA."
    )
    return(NULL)
  }
  ll
}

# predict_epred: in-sample GQ matrix (S x N) --------------------------------
S7::method(predict_epred, CmdStanFitter_class) <- function(
  fitter,
  fit_result,
  newdata = NULL
) {
  if (is.null(fitter@epred_name)) {
    return(NULL)
  }
  fit_obj <- fit_result$fit
  draws_obj <- fit_obj$fit$draws()
  ep <- posterior::as_draws_matrix(
    posterior::subset_draws(draws_obj, variable = fitter@epred_name)
  )
  if (is.null(dim(ep))) {
    return(NULL)
  }
  ep
}

# loo_fit ------------------------------------------------------------------
S7::method(loo_fit, CmdStanFitter_class) <- function(
  fitter,
  fit_result,
  log_lik = NULL,
  save_psis = FALSE
) {
  if (is.null(fitter@log_lik_name)) {
    return(list(
      elpd = NA_real_,
      p_loo = NA_real_,
      elpd_se = NA_real_,
      pareto_k = numeric(),
      r_eff = NULL,
      psis_object = NULL
    ))
  }
  # #73: reuse a caller-supplied train-set matrix; standalone callers pass
  # NULL and pay the single computation here.
  ll <- log_lik %||%
    tryCatch(log_lik_matrix(fitter, fit_result), error = function(e) NULL)
  if (is.null(ll)) {
    return(list(
      elpd = NA_real_,
      p_loo = NA_real_,
      elpd_se = NA_real_,
      pareto_k = numeric(),
      r_eff = NULL,
      psis_object = NULL
    ))
  }

  # Account for MCMC autocorrelation via loo::relative_eff(), matching the
  # BrmsFitter path. Without r_eff, loo() assumes i.i.d. draws and the
  # resulting ELPD/CV estimates are not comparable across fitters.
  r_eff <- NULL
  draws_df <- tryCatch(
    posterior::as_draws_df(fit_result$fit$fit$draws()),
    error = function(e) NULL
  )
  if (!is.null(draws_df) && nrow(draws_df) == nrow(ll)) {
    r_eff <- tryCatch(
      loo::relative_eff(exp(ll), chain_id = draws_df$.chain),
      error = function(e) NULL
    )
  }

  loo_args <- list(x = ll)
  if (!is.null(r_eff)) {
    loo_args$r_eff <- r_eff
  }
  # #76: save_psis keeps the PSIS object loo::loo() fits internally (NULL
  # when FALSE), so the caller can reuse it instead of re-smoothing.
  loo_args$save_psis <- save_psis
  loo_result <- tryCatch(
    suppressWarnings(do.call(loo::loo, loo_args)),
    error = function(e) NULL
  )
  if (is.null(loo_result)) {
    return(list(
      elpd = NA_real_,
      p_loo = NA_real_,
      elpd_se = NA_real_,
      pareto_k = numeric(),
      r_eff = NULL,
      psis_object = NULL
    ))
  }
  list(
    elpd = loo_result$estimates["elpd_loo", "Estimate"],
    p_loo = loo_result$estimates["p_loo", "Estimate"],
    elpd_se = loo_result$estimates["elpd_loo", "SE"],
    pareto_k = loo::pareto_k_values(loo_result),
    # Returned so build_loo_context() can reuse it for the PSIS object (#73).
    r_eff = r_eff,
    psis_object = loo_result$psis_object
  )
}

# fit_diagnostics ----------------------------------------------------------
S7::method(fit_diagnostics, CmdStanFitter_class) <- function(
  fitter,
  fit_result
) {
  fit_obj <- fit_result$fit
  cmdstan_fit <- fit_obj$fit

  # Sampler diagnostics (divergences, treedepth, ebfmi).
  sampler_diag <- tryCatch(
    cmdstan_fit$diagnostic_summary(),
    error = function(e) NULL
  )
  divergent <- if (!is.null(sampler_diag)) {
    sum(sampler_diag$divergent %||% 0L)
  } else {
    NA_integer_
  }
  max_treedepth <- if (!is.null(sampler_diag)) {
    sum(sampler_diag$max_treedepth %||% 0L)
  } else {
    NA_integer_
  }

  # rhat/ESS extrema over all parameters (excluding lp__ and GQs).
  rhat_max <- NA_real_
  ess_bulk_min <- NA_real_
  ess_tail_min <- NA_real_
  draw_summary <- tryCatch(
    {
      draws_obj <- cmdstan_fit$draws()
      vars_all <- posterior::variables(draws_obj)
      keep <- .cmdstan_keep_vars(
        vars_all,
        list(fitter@log_lik_name, fitter@epred_name)
      )
      if (length(keep)) {
        posterior::summarise_draws(
          posterior::subset_draws(draws_obj, variable = keep),
          rhat = posterior::rhat,
          ess_bulk = posterior::ess_bulk,
          ess_tail = posterior::ess_tail
        )
      } else {
        NULL
      }
    },
    error = function(e) NULL
  )
  if (!is.null(draw_summary) && nrow(draw_summary)) {
    rhat_max <- max(draw_summary$rhat, na.rm = TRUE)
    ess_bulk_min <- min(draw_summary$ess_bulk, na.rm = TRUE)
    ess_tail_min <- min(draw_summary$ess_tail, na.rm = TRUE)
  }

  list(
    rhat_max = rhat_max,
    ess_bulk_min = ess_bulk_min,
    ess_tail_min = ess_tail_min,
    divergent = divergent,
    max_treedepth = max_treedepth
  )
}

# predict_fit: unsupported for raw Stan (no newdata semantics) -------------
# Aligned with the package contract: an unsupported capability returns NULL
# and the metric-context seam warns once (see build_metric_context()); raw
# Stan has no newdata prediction semantics, so epred GQs via predict_epred()
# or BrmsFitter / a custom fitter are the supported alternatives.
S7::method(predict_fit, CmdStanFitter_class) <- function(
  fitter,
  fit_result,
  newdata = NULL,
  seed = NULL
) {
  NULL
}
