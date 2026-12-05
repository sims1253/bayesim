# Capture: what a callback takes to its worker, and what its identity
# counts. One function, .capture() in R/study-capture.R, decides both, so a
# binding is in both or in neither.

identity_of <- function(f) bayesim:::.capture_function(f, "f")$id
transport <- function(f) bayesim:::.capture_function(f, "f")$fn

# A callback that returns `x`.
returning <- function(x) {
  force(x)
  function() x
}

one_method <- function(fit) {
  s <- study(
    "capture",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  with_methods(s, m = study_method(fit))
}

# Bind values in the global environment for one test, as a user's script
# does. A worker's global environment does not hold them.
local_globals <- function(..., env = parent.frame()) {
  values <- list(...)
  list2env(values, globalenv())
  withr::defer(rm(list = names(values), envir = globalenv()), envir = env)
}

in_global <- function(expr) eval(substitute(expr), globalenv())

# Call a transported callback in a new R process.
on_worker <- function(fn, ...) {
  callr::r(function(fn, args) do.call(fn, args), list(fn, list(...)))
}

# S20 --------------------------------------------------------------------------------

test_that("an S4 object counts with its data part", {
  make <- function(v) returning(asS4(structure(v, tag = "a")))
  expect_false(identical(identity_of(make(1:3)), identity_of(make(4:6))))
})

test_that("the order of attributes is part of the identity", {
  ab <- structure(1, a = 1, b = 2)
  ba <- structure(1, b = 2, a = 1)
  expect_false(identical(
    identity_of(returning(ab)),
    identity_of(returning(ba))
  ))
})

test_that("planning refuses an active binding and names it and the callback", {
  e <- new.env()
  makeActiveBinding("now", function() Sys.time(), e)
  fit <- local(function(data, context) list(t = now), envir = e)
  expect_error(
    plan_study(one_method(fit), 1),
    "Method \"m\" \\(fit\\) captures .now.*active binding"
  )
})

test_that("planning refuses a promise that is not forced and names it and the callback", {
  make <- function(k) function(data, context) list(k = k)
  # The callback would read `k` when it first runs, after `k` has changed.
  k <- 1
  fit <- make(k)
  k <- 2
  expect_error(
    plan_study(one_method(fit), 1),
    "Method \"m\" \\(fit\\) captures .k.*not forced"
  )
  # A promise of a value gives that value whenever it is forced.
  expect_s3_class(plan_study(one_method(make(1)), 1), "bayesim_study_plan")
  # A forced argument travels.
  make_forced <- function(k) {
    force(k)
    function(data, context) list(k = k)
  }
  expect_s3_class(
    plan_study(one_method(make_forced(1)), 1),
    "bayesim_study_plan"
  )
})

test_that("the refusal of a promise tells the user to force the factory argument", {
  make <- function(k) function(data, context) list(k = k)
  fits <- list()
  for (k in 1:3) {
    fits[[k]] <- make(k)
  }
  # Forcing at planning would give every fit k = 3.
  err <- tryCatch(plan_study(one_method(fits[[1]]), 1), error = identity)
  msg <- cli::ansi_strip(conditionMessage(err))
  expect_match(msg, "Method \"m\" (fit) captures `k`", fixed = TRUE)
  expect_match(msg, "reads `k` when the callback first runs", fixed = TRUE)
  expect_match(
    msg,
    "Call `force(k)` in the function that makes the callback.",
    fixed = TRUE
  )
})

test_that("planning takes a promise of a quoted value, as do.call() and callr pass it", {
  make <- function(k) function(data, context) list(k = k)
  # do.call(quote = TRUE) passes each argument as `base::quote(<value>)`.
  fit <- do.call(make, list("p"), quote = TRUE)
  expect_s3_class(plan_study(one_method(fit), 1), "bayesim_study_plan")
  expect_identical(transport(fit)(NULL, NULL)$k, "p")
  # A quoted call is a value too: forcing it reads nothing.
  fit <- do.call(make, list(quote(a + b)), quote = TRUE)
  expect_identical(transport(fit)(NULL, NULL)$k, quote(a + b))
  fit <- make(quote(a))
  expect_identical(transport(fit)(NULL, NULL)$k, quote(a))
})

test_that("planning still refuses a promise of a call that is not quote()", {
  make <- function(k) function(data, context) list(k = k)
  k <- 1
  expect_error(
    plan_study(one_method(make(k + 1)), 1),
    "Method \"m\" \\(fit\\) captures .k.*not forced"
  )
  # do.call() without quote = TRUE passes the call itself.
  expect_error(
    plan_study(one_method(do.call(make, list(quote(k + 1)))), 1),
    "Method \"m\" \\(fit\\) captures .k.*not forced"
  )
})

# S21 --------------------------------------------------------------------------------

test_that("a formula whose environment holds the formula ends the walk", {
  e <- new.env(parent = baseenv())
  f <- as.formula("~ f", env = e)
  e$f <- f
  cb <- function() f
  expect_type(identity_of(cb), "character")
  # The copy keeps the cycle.
  fo <- get("f", environment(transport(cb)))
  expect_identical(environment(fo)$f, fo)
})

# S22 --------------------------------------------------------------------------------

test_that("a closure in a list travels with what it reads", {
  skip_if_not_installed("callr")
  local_globals(x = 5)
  local_globals(helpers = in_global(list(f = function() x)))
  fit <- in_global(function(data, context) list(v = helpers$f()))
  expect_equal(on_worker(transport(fit), NULL, NULL)$v, 5)
  # What travels is what counts.
  before <- identity_of(fit)
  assign("x", 6, globalenv())
  expect_false(identical(identity_of(fit), before))
})

# S23 --------------------------------------------------------------------------------

test_that("keys and column orders do not depend on the collation locale", {
  skip_if_not_installed("callr")
  in_locale <- function(locale) {
    callr::r(
      function() {
        B <- 1
        a <- 2
        `_z` <- 3
        Z <- 4
        reads <- function() c(B, a, `_z`, Z)
        s <- bayesim::study(
          "locale",
          data.frame(condition_id = "c", B = 1, a = 2),
          function(condition, context) reads()
        )
        s <- bayesim::with_methods(
          s,
          m = bayesim::study_method(
            function(data, context) list(v = data),
            settings = list(B = 1, a = 2)
          )
        )
        s <- bayesim::with_measure(
          s,
          "B",
          function(artifacts, context) {
            data.frame(value = 1)
          },
          needs = "fit"
        )
        s <- bayesim::with_measure(
          s,
          "a",
          function(artifacts, context) {
            data.frame(value = 2)
          },
          needs = "fit"
        )
        setup <- bayesim:::.sg_setup(s, 1, 1)
        run <- bayesim::run_study(s, 1)
        list(
          keys = c(setup$datasets$dataset_id, setup$fits$record),
          columns = names(run$measurements)
        )
      },
      env = c(callr::rcmd_safe_env(), LC_ALL = locale)
    )
  }
  expect_identical(in_locale("C.UTF-8"), in_locale("C"))
})

# S31 --------------------------------------------------------------------------------

test_that("a replacement of a free variable reads and counts the variable", {
  make <- function(b) {
    x <- list(b = b)
    function() {
      x$a <- 1
      x$b
    }
  }
  expect_false(identical(identity_of(make(2)), identity_of(make(3))))
  skip_if_not_installed("callr")
  local_globals(x = list(b = 2))
  cb <- in_global(function() {
    x$a <- 1
    x$b
  })
  expect_equal(on_worker(transport(cb)), 2)
})

test_that("planning refuses the dots of an enclosing function", {
  make <- function(...) function(data, context) list(...)
  expect_error(
    plan_study(one_method(make(1)), 1),
    "Method \"m\" \\(fit\\) captures .*\\.\\.\\..*enclosing function"
  )
})

# S34 --------------------------------------------------------------------------------

test_that("the name after $ or @ and both sides of :: are not variables", {
  # `x` is a promise that would fail; the fit never reads it.
  make <- function(x) function(data, context) data$x
  expect_s3_class(
    plan_study(one_method(make(stop("unused"))), 1),
    "bayesim_study_plan"
  )
  # A field name that matches a variable of the factory does not count.
  field <- function(x) {
    force(x)
    function(data, context) list(v = data$x)
  }
  expect_identical(identity_of(field(1)), identity_of(field(2)))
  slot <- function(x) {
    force(x)
    function(data, context) list(v = data@x)
  }
  expect_identical(identity_of(slot(1)), identity_of(slot(2)))
  qualified <- function(stats, median) {
    force(stats)
    force(median)
    function(data, context) list(v = stats::median(data))
  }
  expect_identical(identity_of(qualified(1, 2)), identity_of(qualified(3, 4)))
})

test_that("the field of a replacement is not a variable, its object is", {
  make <- function(y, fld) {
    force(y)
    function(data, context) {
      y$fld <- 1
      y
    }
  }
  # `fld` is never forced and never read.
  expect_identical(
    transport(make(list(a = 2), stop("unused")))(),
    list(a = 2, fld = 1)
  )
  expect_false(identical(
    identity_of(make(list(a = 2))),
    identity_of(make(list(a = 3)))
  ))
})

test_that("argument names and formal names are not variables", {
  make <- function(arg, ff) {
    force(arg)
    force(ff)
    function(data, context) list(v = list(arg = 1), g = function(ff = 2) ff)
  }
  expect_identical(identity_of(make(1, 1)), identity_of(make(2, 2)))
})

# S33 --------------------------------------------------------------------------------

test_that("a quote() promise counts as a value only when quote is base::quote", {
  make <- function(k) function(data, context) list(k = k)
  fit <- local({
    quote <- function(x) k
    k <- 5
    make(quote(k))
  })
  expect_error(
    plan_study(one_method(fit), 1),
    "Method \"m\" \\(fit\\) captures .k.*not forced"
  )
  # A qualified quote whose `::` is not base's is refused too.
  fit <- local({
    `::` <- function(pkg, name) function(x) 7
    make(base::quote(1))
  })
  expect_error(plan_study(one_method(fit), 1), "not forced")
})

test_that("an accepted promise is its value on every backend", {
  skip_if_not_installed("callr")
  # The callback inspects its factory's promise. The capture replaces the
  # promise by its value, so the sequential backend, which runs the
  # captured callback, and a fresh process see the same value.
  make <- function(x) {
    function(data, context) {
      list(v = substitute(x, parent.env(environment())))
    }
  }
  fit <- do.call(make, list(5), quote = TRUE)
  s <- study(
    "promise",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  s <- with_methods(s, m = study_method(fit))
  s <- with_measure(
    s,
    "v",
    function(artifacts, context) {
      data.frame(value = artifacts$fit$v)
    },
    needs = "fit"
  )
  expect_equal(
    run_study(s, 1, backend = sequential_backend())$measurements$value,
    5
  )
  expect_identical(on_worker(transport(fit), NULL, NULL)$v, 5)
})

# S22, S20, S35: one traversal ---------------------------------------------------------

test_that("a closure in a pairlist travels with what it reads", {
  skip_if_not_installed("callr")
  local_globals(x = 5)
  local_globals(
    p = in_global(pairlist(fn = function() x, gap = quote(expr = )))
  )
  fit <- in_global(function(data, context) list(v = p$fn()))
  expect_equal(on_worker(transport(fit), NULL, NULL)$v, 5)
  # The missing entry stays.
  copy <- get("p", environment(transport(fit)))
  expect_true(is.pairlist(copy))
  expect_identical(names(copy), c("fn", "gap"))
  before <- identity_of(fit)
  assign("x", 6, globalenv())
  expect_false(identical(identity_of(fit), before))
})

test_that("the order of a formula's attributes is part of the identity", {
  e <- new.env(parent = baseenv())
  a <- stats::as.formula("y ~ x", env = e)
  b <- a
  attributes(b) <- rev(attributes(a))
  expect_false(identical(attributes(a), attributes(b)))
  expect_false(identical(identity_of(returning(a)), identity_of(returning(b))))
})

test_that("an environment captured as a value keeps its private parents", {
  p <- list2env(list(x = 1L), parent = baseenv())
  e <- new.env(parent = p)
  cb <- returning(e)
  copy <- transport(cb)()
  expect_identical(get("x", envir = copy), 1L)
  expect_false(identical(parent.env(copy), p))
  before <- identity_of(cb)
  p$x <- 2L
  expect_false(identical(identity_of(cb), before))
  skip_if_not_installed("callr")
  reads <- function(env) {
    force(env)
    function() get("x", envir = env)
  }
  expect_identical(on_worker(transport(reads(e))), 2L)
})

# S39 --------------------------------------------------------------------------------

test_that("capture handles POSIXlt values in settings and callbacks without overflowing", {
  lt <- as.POSIXlt("2026-01-01 12:34:56", tz = "UTC")
  cap <- bayesim:::.capture(lt, "Method \"m\"", "settings")
  expect_identical(cap$value, lt)
  expect_type(cap$id, "character")
  s <- study(
    "posixlt",
    data.frame(condition_id = "a"),
    function(condition, context) lt
  )
  s <- with_methods(
    s,
    m = study_method(
      function(data, context) list(t = data, s = context$settings$t),
      settings = list(t = lt)
    )
  )
  s <- with_measure(
    s,
    "ok",
    function(artifacts, context) {
      data.frame(
        value = as.numeric(identical(artifacts$fit$t, artifacts$fit$s))
      )
    },
    needs = "fit"
  )
  expect_equal(
    run_study(s, 1, backend = sequential_backend())$measurements$value,
    1
  )
})

test_that("capture inspects list/call/pairlist parts without S3 dispatch", {
  e <- new.env(parent = baseenv())
  e$x <- 1L
  x <- structure(
    list(secret = e, ptr = new("externalptr")),
    class = "bayesim_hidden_s39"
  )
  registerS3method(
    "as.list",
    "bayesim_hidden_s39",
    function(x, ...) list(),
    envir = globalenv()
  )
  registerS3method(
    "[[",
    "bayesim_hidden_s39",
    function(x, i, ...) NULL,
    envir = globalenv()
  )
  registerS3method(
    "length",
    "bayesim_hidden_s39",
    function(x) 0L,
    envir = globalenv()
  )
  registerS3method(
    "names",
    "bayesim_hidden_s39",
    function(x) character(),
    envir = globalenv()
  )
  withr::defer({
    tbl <- get(".__S3MethodsTable__.", envir = baseenv())
    for (m in c("as.list", "[[", "length", "names")) {
      nm <- paste0(m, ".bayesim_hidden_s39")
      if (exists(nm, envir = globalenv(), inherits = FALSE)) {
        rm(list = nm, envir = globalenv())
      }
      if (exists(nm, envir = tbl, inherits = FALSE)) rm(list = nm, envir = tbl)
    }
  })
  # The hidden externalptr must still be refused.
  expect_error(bayesim:::.capture(x, "f", "x"), "external pointer")
  # A hidden environment without externalptr must still be copied and counted.
  y <- structure(list(secret = e), class = "bayesim_hidden_s39")
  cap <- bayesim:::.capture(y, "f", "y")
  expect_false(identical(.subset2(cap$value, 1L), e))
  expect_identical(.subset2(cap$value, 1L)$x, 1L)
  id1 <- cap$id
  e$x <- 2L
  expect_false(identical(bayesim:::.capture(y, "f", "y")$id, id1))
})

# S40 --------------------------------------------------------------------------------

test_that("closure defaults and body are captured as values", {
  p <- new.env(parent = baseenv())
  p$v <- 1L
  f <- function(e = NULL) e$v
  formals(f) <- list(e = p)
  cap <- bayesim:::.capture_function(f, "f")
  expect_false(identical(formals(cap$fn)$e, p))
  expect_identical(cap$fn(), 1L)
  p$v <- 2L
  expect_identical(cap$fn(), 1L)
  expect_false(identical(identity_of(f), cap$id))

  # External pointer in a closure default is refused.
  g <- function(ptr = NULL) ptr
  formals(g) <- list(ptr = new("externalptr"))
  expect_error(bayesim:::.capture_function(g, "g"), "external pointer")

  # Environment literal embedded directly in closure body is captured.
  q <- new.env(parent = baseenv())
  q$v <- 10L
  h <- function() NULL
  body(h) <- call("$", q, quote(v))
  cap_h <- bayesim:::.capture_function(h, "h")
  expect_identical(cap_h$fn(), 10L)
  q$v <- 20L
  expect_identical(cap_h$fn(), 10L)
  expect_false(identical(identity_of(h), cap_h$id))
})

test_that("namespace dependencies in closure defaults are counted in identity", {
  f <- function(x = stats::median(1:3)) x
  # Changing the package version of a package only referenced in a default
  # must change the closure identity.
  local_mocked_bindings(
    .package_version = function(pkg) if (pkg == "stats") "1.0.0" else "0.0.0",
    .package = "bayesim"
  )
  id1 <- identity_of(f)
  local_mocked_bindings(
    .package_version = function(pkg) if (pkg == "stats") "2.0.0" else "0.0.0",
    .package = "bayesim"
  )
  id2 <- identity_of(f)
  expect_false(identical(id1, id2))
})

# S41 --------------------------------------------------------------------------------

test_that("recursive closure copies are finalized with captured attributes and formals", {
  e <- new.env(parent = baseenv())
  payload <- new.env(parent = baseenv())
  payload$x <- 1L
  f <- eval(
    quote(function(p = NULL) {
      wrapped
      self
    }),
    e
  )
  formals(f) <- list(p = payload)
  attr(f, "payload") <- payload
  e$self <- f
  e$wrapped <- list(f = f)

  cap <- bayesim:::.capture_function(f, "f")

  # Mutating the original payload must not affect the recursive closure copy
  # directly or after serialize/unserialize.
  payload$x <- 99L
  got_direct <- cap$fn()
  got_rt <- unserialize(serialize(cap$fn, NULL))()
  expect_false(identical(attr(got_direct, "payload"), payload))
  expect_identical(attr(got_direct, "payload")$x, 1L)
  expect_identical(formals(got_direct)$p$x, 1L)
  expect_identical(attr(got_rt, "payload")$x, 1L)
  expect_identical(formals(got_rt)$p$x, 1L)
  # Also when reached through a list in the environment.
  wrapped_fn <- environment(cap$fn)$wrapped$f
  expect_identical(attr(wrapped_fn, "payload")$x, 1L)
})

# S42 --------------------------------------------------------------------------------

test_that("package functions capture and count their custom attributes", {
  f1 <- stats::median
  attr(f1, "tag") <- 1L
  f2 <- stats::median
  attr(f2, "tag") <- 2L
  expect_false(identical(identity_of(f1), identity_of(f2)))
  expect_false(identical(identity_of(f1), identity_of(stats::median)))

  p <- new.env(parent = baseenv())
  p$v <- 1L
  f3 <- stats::median
  attr(f3, "payload") <- p
  cap <- bayesim:::.capture_function(f3, "f3")
  expect_false(identical(attr(cap$fn, "payload"), p))
  expect_identical(attr(cap$fn, "payload")$v, 1L)
  p$v <- 2L
  expect_identical(attr(cap$fn, "payload")$v, 1L)
  expect_false(identical(identity_of(f3), cap$id))

  f4 <- stats::median
  attr(f4, "ptr") <- new("externalptr")
  expect_error(bayesim:::.capture_function(f4, "f4"), "external pointer")
})

test_that("private environments named imports:* or package:* are not treated as shared", {
  e1 <- new.env(parent = baseenv())
  attr(e1, "name") <- "imports:xyz"
  e1$x <- 1L
  e2 <- new.env(parent = baseenv())
  attr(e2, "name") <- "imports:xyz"
  e2$x <- 2L
  expect_false(bayesim:::.is_shared_env(e1))
  expect_false(identical(
    identity_of(returning(e1)),
    identity_of(returning(e2))
  ))
  cap <- bayesim:::.capture(e1, "e1", "e1")
  expect_false(identical(cap$value, e1))
  expect_identical(cap$value$x, 1L)

  fake_pkg <- new.env(parent = baseenv())
  attr(fake_pkg, "name") <- "package:stats"
  fake_pkg$x <- 1L
  expect_false(bayesim:::.is_shared_env(fake_pkg))

  # Real namespaces and attached package environments are still shared.
  expect_true(bayesim:::.is_shared_env(asNamespace("stats")))
  expect_true(bayesim:::.is_shared_env(baseenv()))
  expect_true(bayesim:::.is_shared_env(emptyenv()))
  expect_false(bayesim:::.is_shared_env(parent.env(asNamespace("stats"))))
})

# S43 --------------------------------------------------------------------------------

test_that("capture preserves environment and binding locks and counts them in identity", {
  # Unlocked vs locked environment.
  e_open <- new.env(parent = baseenv())
  e_open$x <- 1L
  e_locked <- new.env(parent = baseenv())
  e_locked$x <- 1L
  lockEnvironment(e_locked, bindings = FALSE)

  cap_open <- bayesim:::.capture(e_open, "open", "e")
  cap_locked <- bayesim:::.capture(e_locked, "locked", "e")
  expect_false(environmentIsLocked(cap_open$value))
  expect_true(environmentIsLocked(cap_locked$value))
  expect_false(bindingIsLocked("x", cap_locked$value))
  expect_false(identical(cap_open$id, cap_locked$id))

  # Binding lock preserved and counted.
  e_bind <- new.env(parent = baseenv())
  e_bind$x <- 1L
  e_bind$y <- 2L
  lockBinding("x", e_bind)
  cap_bind <- bayesim:::.capture(e_bind, "bind", "e")
  expect_true(bindingIsLocked("x", cap_bind$value))
  expect_false(bindingIsLocked("y", cap_bind$value))
  expect_false(environmentIsLocked(cap_bind$value))
  expect_false(identical(cap_open$id, cap_bind$id))

  # R6 default instance preserves its environment lock and unlocked fields.
  skip_if_not_installed("R6")
  cls <- R6::R6Class(
    "BayesimLockTest",
    public = list(v = 1L, get = function() self$v),
    parent_env = globalenv()
  )
  obj <- cls$new()
  expect_true(environmentIsLocked(obj))
  cap_r6 <- bayesim:::.capture(obj, "r6", "obj")
  expect_true(environmentIsLocked(cap_r6$value))
  expect_identical(cap_r6$value$get(), 1L)
  cap_r6$value$v <- 2L
  expect_identical(cap_r6$value$get(), 2L)
  expect_identical(obj$get(), 1L)
})

test_that("capture handles cyclic environment attributes without stack overflow", {
  e <- new.env(parent = baseenv())
  e$v <- 1L
  attr(e, "self") <- e
  cap <- bayesim:::.capture(e, "cyc", "e")
  expect_false(identical(rlang::obj_address(cap$value), rlang::obj_address(e)))
  expect_identical(
    rlang::obj_address(attr(cap$value, "self")),
    rlang::obj_address(cap$value)
  )
  expect_identical(cap$value$v, 1L)
  expect_type(cap$id, "character")
})

# S44 --------------------------------------------------------------------------------

test_that("inspecting a quote() promise does not expand tidy-eval operators", {
  fired <- FALSE
  boom <- function() {
    fired <<- TRUE
    stop("boom")
  }
  make <- function(k) function(data, context) list(k = k)
  fit <- make(quote(!!boom()))
  cap <- bayesim:::.capture_function(fit, "fit")
  expect_false(fired)
  expected <- quote(!!boom())
  expect_identical(cap$fn(NULL, NULL)$k, expected)
})

test_that("active or lazy quote/:: bindings are never evaluated when checking quote() promises", {
  make <- function(k) function(data, context) list(k = k)
  calls <- 0L
  fit <- local({
    makeActiveBinding(
      "quote",
      function() {
        calls <<- calls + 1L
        if (calls == 1L) base::quote else function(x) 999L
      },
      environment()
    )
    make(quote(1L))
  })
  expect_error(plan_study(one_method(fit), 1), "not forced")
  expect_identical(calls, 0L)

  # Lazy promise binding for quote must not be forced either.
  forced <- FALSE
  fit_lazy <- local({
    delayedAssign("quote", {
      forced <<- TRUE
      base::quote
    })
    make(quote(1L))
  })
  expect_error(plan_study(one_method(fit_lazy), 1), "not forced")
  expect_false(forced)
})

# S45 --------------------------------------------------------------------------------

test_that("formula capture ignores field names after $/@, ::/:::, and quote()", {
  e <- new.env(parent = baseenv())
  e$x <- list(a = 2L)
  e$a <- new("externalptr")
  e$stats <- new("externalptr")
  e$median <- new("externalptr")
  e$q <- new("externalptr")

  f1 <- stats::as.formula("~ x$a", env = e)
  cap1 <- bayesim:::.capture(f1, "f1", "f1")
  expect_identical(eval(f1[[2L]], envir = environment(cap1$value)), 2L)

  f2 <- stats::as.formula("~ stats::median(x$a)", env = e)
  cap2 <- bayesim:::.capture(f2, "f2", "f2")
  expect_identical(eval(f2[[2L]], envir = environment(cap2$value)), 2L)

  f3 <- stats::as.formula("~ I(quote(q))", env = e)
  cap3 <- bayesim:::.capture(f3, "f3", "f3")
  expect_identical(environment(cap3$value)$q, NULL)
})

test_that("enclosing dots detection respects syntax exclusions and inspects closure defaults", {
  # Field name `...` after `$` is not a reference to enclosing dots.
  make_field <- function(...) function(data, context) list("..." = 1L)$`...`
  cap <- bayesim:::.capture_function(make_field(1L), "f")
  expect_identical(cap$fn(NULL, NULL), 1L)

  # Quoted `...` is not a reference to enclosing dots.
  make_quoted <- function(...) function(data, context) quote(...)
  cap_q <- bayesim:::.capture_function(make_quoted(1L), "f")
  expect_identical(cap_q$fn(NULL, NULL), quote(...))

  # Default argument referencing enclosing `..1` MUST be refused.
  make_default <- function(...) function(x = ..1) x
  expect_error(
    bayesim:::.capture_function(make_default(1L), "f"),
    "enclosing function"
  )

  # Nested function default referencing enclosing `..1` MUST be refused.
  make_nested <- function(...) {
    function() {
      g <- function(x = ..1) x
      g()
    }
  }
  expect_error(
    bayesim:::.capture_function(make_nested(1L), "f"),
    "enclosing function"
  )

  # Own `...` in formals shadows enclosing `...`, including in defaults.
  make_own <- function(...) function(x = ..1, ...) x
  expect_type(bayesim:::.capture_function(make_own(1L), "f")$id, "character")
})

# S51 --------------------------------------------------------------------------------

test_that("attached search-path active bindings are refused without evaluating them", {
  reads <- 0L
  env_name <- "bayesim-s51-review-env"
  attach(list(), name = env_name)
  withr::defer({
    if (env_name %in% search()) detach(env_name, character.only = TRUE)
  })
  attached <- as.environment(env_name)
  makeActiveBinding(
    "s51_secret",
    function() {
      reads <<- reads + 1L
      42L
    },
    attached
  )

  f <- eval(quote(function() s51_secret), envir = globalenv())
  expect_error(
    bayesim:::.capture_function(f, "f"),
    "active binding"
  )
  expect_identical(reads, 0L)
})

# S52 --------------------------------------------------------------------------------

test_that("formula capture preserves locally shadowed $ operator", {
  e <- new.env(parent = baseenv())
  e$x <- list(y = 1L)
  e$`$` <- function(a, b) 9L
  fml <- stats::as.formula("~ I(x$y)", env = e)
  expect_identical(unclass(stats::model.frame(fml)[[1L]]), 9L)

  cap <- bayesim:::.capture(fml, "fml", "fml")
  expect_identical(unclass(stats::model.frame(cap$value)[[1L]]), 9L)
})

test_that("qualified base::quote(..1) in a default argument is not treated as an enclosing dots read", {
  make_q <- function(...) function(x = base::quote(..1)) x
  cap <- bayesim:::.capture_function(make_q(1L), "f")
  expect_identical(cap$fn(), quote(..1))
})

# S53 --------------------------------------------------------------------------------

test_that("custom closure with shared namespace environment still captures literal defaults", {
  e <- new.env(parent = baseenv())
  e$v <- 1L
  f_env <- function(x = NULL) x
  formals(f_env)$x <- e
  environment(f_env) <- asNamespace("stats")

  cap <- bayesim:::.capture_function(f_env, "f_env")
  expect_identical(environment(cap$fn), asNamespace("stats"))
  expect_false(identical(formals(cap$fn)$x, e))
  expect_identical(cap$fn()$v, 1L)
  e$v <- 2L
  expect_identical(cap$fn()$v, 1L)
  expect_false(identical(identity_of(f_env), cap$id))

  f_ptr <- function(x = NULL) x
  formals(f_ptr)$x <- new("externalptr")
  environment(f_ptr) <- asNamespace("stats")
  expect_error(bayesim:::.capture_function(f_ptr, "f_ptr"), "external pointer")
})

# S54 --------------------------------------------------------------------------------

test_that("private environments with package:* name attribute or .__NAMESPACE__. are refused", {
  fake_pkg <- new.env(parent = baseenv())
  attr(fake_pkg, "name") <- "package:stats"
  fake_pkg$secret <- 42L
  expect_error(
    bayesim:::.capture(fake_pkg, "study", "fake_pkg"),
    "fake_pkg.*package:"
  )
  expect_error(
    bayesim:::.capture_function(returning(fake_pkg), "fit"),
    "x.*package:"
  )

  fake_ns <- new.env(parent = baseenv())
  fake_ns$.__NAMESPACE__. <- new.env(parent = emptyenv())
  fake_ns$.__NAMESPACE__.$spec <- c(name = "stats", version = "1.0")
  fake_ns$secret <- 42L
  expect_error(
    bayesim:::.capture(fake_ns, "study", "fake_ns"),
    "fake_ns.*\\.__NAMESPACE__\\."
  )
  expect_error(
    bayesim:::.capture_function(returning(fake_ns), "fit"),
    "x.*\\.__NAMESPACE__\\."
  )
})

# S55 --------------------------------------------------------------------------------

test_that("classed calls do not trigger S3 dispatch in quote() promise check or .qualified_packages()", {
  len_hits <- 0L
  as_list_hits <- 0L
  sub_hits <- 0L
  cls <- "bayesim_s55_review_call"
  registerS3method(
    "length",
    cls,
    function(x) {
      len_hits <<- len_hits + 1L
      0L
    },
    envir = globalenv()
  )
  registerS3method(
    "as.list",
    cls,
    function(x, ...) {
      as_list_hits <<- as_list_hits + 1L
      list()
    },
    envir = globalenv()
  )
  registerS3method(
    "[[",
    cls,
    function(x, i, ...) {
      sub_hits <<- sub_hits + 1L
      NULL
    },
    envir = globalenv()
  )
  withr::defer({
    tbl <- get(".__S3MethodsTable__.", envir = baseenv())
    for (m in c("length", "as.list", "[[")) {
      nm <- paste0(m, ".", cls)
      if (exists(nm, envir = globalenv(), inherits = FALSE)) {
        rm(list = nm, envir = globalenv())
      }
      if (exists(nm, envir = tbl, inherits = FALSE)) rm(list = nm, envir = tbl)
    }
  })

  # 1. Classed call as unforced quote() promise expression.
  e <- new.env(parent = baseenv())
  qcall <- structure(quote(quote(2L)), class = cls)
  eval(call("delayedAssign", "k", qcall, eval.env = baseenv(), assign.env = e))
  f_prom <- eval(quote(function() k), envir = e)
  cap_prom <- bayesim:::.capture_function(f_prom, "f_prom")
  expect_identical(cap_prom$fn(), 2L)
  expect_identical(len_hits, 0L)
  expect_identical(as_list_hits, 0L)
  expect_identical(sub_hits, 0L)

  # 2. Classed call inspected by .qualified_packages().
  pkg_call <- structure(quote(stats::median(1:3)), class = cls)
  expect_identical(bayesim:::.qualified_packages(pkg_call), "stats")
  expect_identical(len_hits, 0L)
  expect_identical(as_list_hits, 0L)
  expect_identical(sub_hits, 0L)
})

# S56 --------------------------------------------------------------------------------

test_that("closure recursion through enclosing environment attributes resolves to one finalized copy", {
  e <- new.env(parent = baseenv())
  tag <- new.env(parent = emptyenv())
  tag$v <- 1L
  f <- eval(quote(function() attr(environment(sys.function()), "f")), e)
  attr(f, "tag") <- tag
  attr(e, "f") <- f

  cap <- bayesim:::.capture_function(f, "f")
  back <- cap$fn()
  expect_identical(rlang::obj_address(back), rlang::obj_address(cap$fn))
  expect_false(identical(
    rlang::obj_address(attr(cap$fn, "tag")),
    rlang::obj_address(tag)
  ))
  attr(cap$fn, "tag")$v <- 2L
  expect_identical(attr(back, "tag")$v, 2L)
  expect_identical(tag$v, 1L)
})

test_that("capturing a package function strips source references from its body and formals", {
  cap <- bayesim:::.capture_function(measure_coverage(0.9), "coverage")
  dt <- get(".draws_truth", envir = environment(cap$fn), inherits = FALSE)
  expect_identical(environment(dt), asNamespace("bayesim"))
  expect_null(attr(dt, "srcref"))
  expect_null(attr(body(dt), "srcref"))
  expect_null(attr(body(dt), "srcfile"))
  expect_null(attr(body(dt), "wholeSrcref"))
  expect_lt(length(serialize(cap$fn, NULL)), 1e5)

  s4_cap <- bayesim:::.capture_function(methods::show, "show")
  expect_true(isS4(s4_cap$fn))
})

test_that(".capture_check_size reports the total serialised size when no single binding exceeds the limit", {
  withr::local_options(bayesim.capture_limit = 50000)

  # Two bindings each under 50 KB whose combined closure exceeds 50 KB.
  f <- local({
    a <- numeric(4500)
    b <- numeric(4000)
    function() length(a) + length(b)
  })
  err <- expect_error(
    bayesim:::.capture_function(f, "Method \"m\" (fit)"),
    "Method \"m\" \\(fit\\) is [0-9,]+ bytes when serialised"
  )
  msg <- conditionMessage(err)
  expect_match(msg, "largest captured binding: `a`")
  total_reported <- as.numeric(gsub(
    ",",
    "",
    sub(".*is ([0-9,]+) bytes when serialised.*", "\\1", msg)
  ))
  expect_gt(total_reported, 50000)

  # A single binding over the limit still names that binding and its size.
  g <- local({
    big <- numeric(10000)
    function() length(big)
  })
  expect_error(
    bayesim:::.capture_function(g, "Method \"m\" (fit)"),
    "Method \"m\" \\(fit\\) captures `big`, which is [0-9,]+ bytes when serialised"
  )

  # A named non-function value over the limit names the value.
  expect_error(
    bayesim:::.capture(numeric(10000), "Method \"m\"", "settings"),
    "Method \"m\" captures `settings`, which is [0-9,]+ bytes when serialised"
  )
})
