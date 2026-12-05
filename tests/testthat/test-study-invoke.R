# What a callback receives from .invoke(). Every input reaches the callback
# as a copy, so nothing a callback does to it, by R code or by compiled code
# such as data.table's, reaches the caller or another callback. An input
# without a reference object is duplicated in memory; the inputs that hold
# one are copied together, in one serialize() round trip, so that aliases
# among them stay aliases.

# The copy path that .invoke() takes for `x`: "graph" or "plain".
copy_path <- function(x) {
  seen <- character()
  graph <- bayesim:::.copy_graph
  plain <- bayesim:::.copy_plain
  local_mocked_bindings(
    .copy_graph = function(x) {
      seen <<- c(seen, "graph")
      graph(x)
    },
    .copy_plain = function(x) {
      seen <<- c(seen, "plain")
      plain(x)
    },
    .package = "bayesim"
  )
  out <- bayesim:::.invoke("test", function(v) rlang::obj_address(v), v = x)
  # A copy is a new object.
  expect_false(identical(out, rlang::obj_address(x)))
  seen
}

payload <- function() {
  e <- new.env(parent = emptyenv())
  e$x <- 1
  e
}

# Each value nested three levels deep in a list and in an attribute.
nested <- function(v) {
  list(
    list = list(a = list(b = list(c = v))),
    attribute = structure(1, a = list(list(v)))
  )
}

# The values that hold a reference object.
references <- function() {
  out <- list(
    environment = payload(),
    closure = local({
      n <- 0
      function() n
    }),
    formula = local(y ~ x),
    external_pointer = structure(1, ptr = new("externalptr"))
  )
  holder <- methods::setClass(
    "BayesimTestHolder",
    representation(e = "environment"),
    where = environment()
  )
  out$s4 <- holder(e = payload())
  if (requireNamespace("R6", quietly = TRUE)) {
    out$r6 <- R6::R6Class("Counter", public = list(n = 0))$new()
  }
  out
}

test_that("plain data is duplicated in memory", {
  draws <- array(rnorm(4000), c(1000, 4, 1))
  expect_identical(copy_path(draws), "plain")
  expect_identical(copy_path(list(draws, draws * 2)), "plain")
  expect_identical(copy_path(data.frame(a = 1:10, b = letters[1:10])), "plain")
  expect_identical(
    copy_path(structure(1:3, names = c("a", "b", "c"), unit = "s")),
    "plain"
  )
  expect_identical(copy_path(quote(f(x, y = 2))), "plain")
})

test_that("every value that holds a reference is copied as a graph", {
  refs <- references()
  for (name in names(refs)) {
    v <- refs[[name]]
    expect_identical(copy_path(v), "graph", label = name)
    n <- nested(v)
    for (where in names(n)) {
      expect_identical(
        copy_path(n[[where]]),
        "graph",
        label = paste(name, "in a", where)
      )
    }
  }
})

test_that("a data.table is copied as a graph, because its self-reference is an external pointer", {
  skip_if_not_installed("data.table")
  expect_identical(copy_path(data.table::data.table(x = 1:3)), "graph")
})

test_that("an environment that holds itself is copied, and the test ends", {
  e <- new.env(parent = emptyenv())
  e$self <- e
  expect_true(bayesim:::.holds_reference(e))
  expect_true(bayesim:::.holds_reference(list(structure(1, e = e))))
  seen <- bayesim:::.invoke("test", function(v) identical(v$self, v), v = e)
  expect_true(seen)
})

test_that("a callback cannot change a closure-backed artifact for the next callback", {
  s <- study(
    "closure",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  s <- with_methods(
    s,
    m = study_method(function(data, context) {
      n <- 0
      list(bump = function() {
        n <<- n + 1
        n
      })
    })
  )
  for (name in c("first", "second")) {
    s <- with_measure(
      s,
      name,
      function(artifacts, context) {
        data.frame(value = artifacts$fit$bump())
      },
      needs = "fit"
    )
  }
  m <- run_study(s, 1, backend = sequential_backend())$measurements
  expect_equal(m$value[m$measurement == "first"], 1)
  expect_equal(m$value[m$measurement == "second"], 1)
})

# S24, S27, S36 ----------------------------------------------------------------------

test_that("data.table writes in place do not reach the caller", {
  skip_if_not_installed("data.table")
  df <- data.frame(x = 1:3, y = c(1, 2, 3))
  before <- rlang::duplicate(df, shallow = FALSE)
  bayesim:::.invoke(
    "t",
    function(data) {
      data.table::set(data, 1L, "x", 99L)
      data.table::setattr(data, "tag", "changed")
      data.table::setnames(data, "y", "Y")
      data.table::setDT(data)
      NULL
    },
    data = df
  )
  expect_identical(df, before)
})

test_that("generate cannot change the prepared value that the fit sees", {
  skip_if_not_installed("data.table")
  s <- study(
    "prepared-set",
    data.frame(condition_id = "a"),
    function(condition, context) {
      data.table::set(context$prepared, 1L, "x", 99L)
      1
    },
    prepare = function(condition, context) data.frame(x = 1L)
  )
  s <- with_methods(
    s,
    m = study_method(function(data, context) {
      list(x = context$prepared$x[[1L]])
    })
  )
  s <- with_measure(
    s,
    "x",
    function(artifacts, context) {
      data.frame(value = artifacts$fit$x)
    },
    needs = "fit"
  )
  expect_equal(run_study(s, 1)$measurements$value, 1)
})

test_that("a measurement cannot change the fit that the next measurement sees", {
  skip_if_not_installed("data.table")
  s <- study(
    "fit-set",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  s <- with_methods(
    s,
    m = study_method(function(data, context) {
      list(draws = data.frame(x = 1L))
    })
  )
  s <- with_measure(
    s,
    "first",
    function(artifacts, context) {
      data.table::setDT(artifacts$fit$draws)
      data.table::set(artifacts$fit$draws, 1L, "x", 99L)
      data.frame(value = artifacts$fit$draws$x[[1L]])
    },
    needs = "fit"
  )
  s <- with_measure(
    s,
    "second",
    function(artifacts, context) {
      data.frame(
        value = artifacts$fit$draws$x[[1L]],
        table = inherits(artifacts$fit$draws, "data.table")
      )
    },
    needs = "fit"
  )
  for (kept in list(character(), "fit")) {
    m <- run_study(with_retention(s, kept), 1)$measurements
    expect_equal(m$value[m$measurement == "first"], 99)
    expect_equal(m$value[m$measurement == "second"], 1)
    expect_false(m$table[m$measurement == "second"])
  }
})

test_that("a comparison cannot change the fit that the next comparison sees", {
  skip_if_not_installed("data.table")
  s <- study(
    "cmp-set",
    data.frame(condition_id = "a"),
    function(condition, context) 1
  )
  s <- with_methods(
    s,
    m = study_method(function(data, context) {
      list(draws = data.frame(x = 1L))
    })
  )
  s <- with_comparison(
    s,
    "first",
    function(results, artifacts, context) {
      data.table::set(artifacts$m$fit$draws, 1L, "x", 99L)
      data.frame(value = artifacts$m$fit$draws$x[[1L]])
    },
    needs = "fit"
  )
  s <- with_comparison(
    s,
    "second",
    function(results, artifacts, context) {
      data.frame(value = artifacts$m$fit$draws$x[[1L]])
    },
    needs = "fit"
  )
  for (kept in list(character(), "fit")) {
    cmp <- run_study(with_retention(s, kept), 1)$comparisons
    expect_equal(cmp$value[cmp$comparison == "first"], 99)
    expect_equal(cmp$value[cmp$comparison == "second"], 1)
  }
})

test_that("an environment shared by two arguments is shared in the callback, and is a copy", {
  e <- payload()
  out <- bayesim:::.invoke(
    "t",
    function(condition, context) {
      context$condition$e$x <- 2
      list(
        same = identical(condition$e, context$condition$e),
        seen = condition$e$x
      )
    },
    condition = list(e = e),
    context = list(condition = list(e = e))
  )
  expect_true(out$same)
  expect_equal(out$seen, 2)
  expect_equal(e$x, 1)
})

# S39 --------------------------------------------------------------------------------

test_that("POSIXlt runtime inputs do not overflow .holds_reference() or .invoke()", {
  lt <- as.POSIXlt("2026-01-01 12:34:56", tz = "UTC")
  expect_false(bayesim:::.holds_reference(lt))
  out <- bayesim:::.invoke("t", function(v) v, v = lt)
  expect_identical(out, lt)
})

test_that(".holds_reference() ignores S3 [[, length, and as.list methods", {
  e <- payload()
  x <- structure(list(secret = e), class = "bayesim_hidden_invoke_s39")
  registerS3method(
    "as.list",
    "bayesim_hidden_invoke_s39",
    function(x, ...) list(),
    envir = globalenv()
  )
  registerS3method(
    "[[",
    "bayesim_hidden_invoke_s39",
    function(x, i, ...) NULL,
    envir = globalenv()
  )
  registerS3method(
    "length",
    "bayesim_hidden_invoke_s39",
    function(x) 0L,
    envir = globalenv()
  )
  withr::defer({
    tbl <- get(".__S3MethodsTable__.", envir = baseenv())
    for (m in c("as.list", "[[", "length")) {
      nm <- paste0(m, ".bayesim_hidden_invoke_s39")
      if (exists(nm, envir = globalenv(), inherits = FALSE)) {
        rm(list = nm, envir = globalenv())
      }
      if (exists(nm, envir = tbl, inherits = FALSE)) rm(list = nm, envir = tbl)
    }
  })
  expect_true(bayesim:::.holds_reference(x))
  expect_identical(copy_path(x), "graph")
  # Mutating the hidden environment inside .invoke() must not reach the caller.
  bayesim:::.invoke(
    "t",
    function(v) {
      env <- .subset2(v, 1L)
      env$x <- 99
      NULL
    },
    v = x
  )
  expect_equal(e$x, 1)
})

# S46 --------------------------------------------------------------------------------

test_that("data.table alias across arguments stays an alias in .invoke() while isolating caller", {
  skip_if_not_installed("data.table")
  x <- data.table::data.table(a = 1:3, b = c("x", "y", "z"))
  res <- bayesim:::.invoke(
    "t",
    function(a, b) {
      data.table::set(a, 1L, "a", 42L)
      list(
        same_addr = identical(
          rlang::obj_address(a),
          rlang::obj_address(b$inner)
        ),
        a_val = a$a[[1L]],
        b_val = b$inner$a[[1L]]
      )
    },
    a = x,
    b = list(inner = x)
  )
  expect_true(res$same_addr)
  expect_identical(res$a_val, 42L)
  expect_identical(res$b_val, 42L)
  expect_identical(x$a[[1L]], 1L)
})

test_that("data.frame alias across arguments stays an alias in .invoke() while isolating caller", {
  skip_if_not_installed("data.table")
  x <- data.frame(a = 1:3, b = c("x", "y", "z"))
  res <- bayesim:::.invoke(
    "t",
    function(a, b) {
      data.table::set(a, 1L, "a", 42L)
      list(
        same_addr = identical(
          rlang::obj_address(a),
          rlang::obj_address(b$inner)
        ),
        a_val = a$a[[1L]],
        b_val = b$inner$a[[1L]]
      )
    },
    a = x,
    b = list(inner = x)
  )
  expect_true(res$same_addr)
  expect_identical(res$a_val, 42L)
  expect_identical(res$b_val, 42L)
  expect_identical(x$a[[1L]], 1L)
})

test_that("data.frame shared between a plain arg and a reference-holding arg stays an alias", {
  skip_if_not_installed("data.table")
  x <- data.frame(a = 1:3)
  e <- payload()
  res <- bayesim:::.invoke(
    "t",
    function(a, b) {
      data.table::set(a, 1L, "a", 42L)
      list(
        same_addr = identical(
          rlang::obj_address(a),
          rlang::obj_address(b$inner)
        ),
        b_val = b$inner$a[[1L]]
      )
    },
    a = x,
    b = list(inner = x, env = e)
  )
  expect_true(res$same_addr)
  expect_identical(res$b_val, 42L)
  expect_identical(x$a[[1L]], 1L)
})

# S49 --------------------------------------------------------------------------------

test_that(".invoke() isolates environments inside unforced promise expressions", {
  e <- new.env(parent = emptyenv())
  e$n <- 1L
  f <- do.call(function(x) function() x, list(e))
  out <- bayesim:::.invoke(
    "t",
    function(cb) {
      env <- cb()
      env$n <- 2L
      env$n
    },
    cb = f
  )
  expect_identical(out, 2L)
  expect_identical(e$n, 1L)
  expect_identical(f()$n, 1L)
})

test_that("run_study() isolates unforced promise expressions across measurements", {
  s <- study(
    "s49",
    data.frame(condition_id = "c1"),
    function(condition, context) 1L
  )
  m <- study_method(function(data, context) {
    e <- new.env(parent = emptyenv())
    e$n <- 1L
    do.call(function(x) function() x, list(e))
  })
  s <- with_methods(s, m = m)
  s <- with_measure(
    s,
    "m1",
    function(artifacts, context) {
      env <- artifacts$fit()
      before <- env$n
      env$n <- 2L
      data.frame(before = before, after = env$n)
    },
    needs = "fit"
  )
  s <- with_measure(
    s,
    "m2",
    function(artifacts, context) {
      env <- artifacts$fit()
      before <- env$n
      env$n <- 3L
      data.frame(before = before, after = env$n)
    },
    needs = "fit"
  )
  res <- run_study(s, 1)
  expect_identical(res$measurements$before, c(1L, 1L))
  expect_identical(res$measurements$after, c(2L, 3L))
})

# S50 --------------------------------------------------------------------------------

test_that("cycles starting at a data.table preserve alias identity in .invoke() while isolating caller", {
  skip_if_not_installed("data.table")
  d <- data.table::data.table(a = 1:3)
  e <- new.env(parent = emptyenv())
  data.table::setattr(d, "env", e)
  e$d <- d

  res <- bayesim:::.invoke(
    "t",
    function(x) {
      data.table::set(x, j = "b", value = 10:12)
      env_d <- attr(x, "env")$d
      list(
        same_addr = identical(rlang::obj_address(x), rlang::obj_address(env_d)),
        has_b = "b" %in% names(env_d),
        b_val = env_d$b
      )
    },
    x = d
  )

  expect_true(res$same_addr)
  expect_true(res$has_b)
  expect_identical(res$b_val, 10:12)
  expect_false("b" %in% names(d))
  expect_false("b" %in% names(e$d))
})

# S57 --------------------------------------------------------------------------------

test_that(".invoke() preserves compact row.names attribute position on a data.frame", {
  df <- data.frame(a = 1:3)
  attr(df, "meta") <- "tag"
  res <- bayesim:::.invoke(
    "t",
    function(x) {
      list(
        attr_names = names(attributes(x)),
        rn_info = .row_names_info(x, 0L),
        identical_val = identical(x, df)
      )
    },
    x = df
  )
  expect_identical(res$attr_names, names(attributes(df)))
  expect_identical(res$rn_info, c(NA_integer_, -3L))
  expect_true(res$identical_val)
})
