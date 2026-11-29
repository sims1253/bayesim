# What a callback receives from .invoke(). An input that holds a reference
# object reaches the callback as a copy, so the callback cannot change what
# another callback sees. Any other input has value semantics and reaches the
# callback as it is, without the cost of a copy.

# Whether .invoke() gives the callback the very object that it was passed.
passed_as_is <- function(x) {
  seen <- bayesim:::.invoke("test", function(v) rlang::obj_address(v), v = x)
  identical(seen, rlang::obj_address(x))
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
  holder <- methods::setClass("BayesimTestHolder", representation(e = "environment"),
                              where = environment())
  out$s4 = holder(e = payload())
  if (requireNamespace("R6", quietly = TRUE)) {
    out$r6 <- R6::R6Class("Counter", public = list(n = 0))$new()
  }
  out
}

test_that("a callback gets plain data as it is", {
  draws <- array(rnorm(4000), c(1000, 4, 1))
  expect_true(passed_as_is(draws))
  expect_true(passed_as_is(list(draws, draws * 2)))
  expect_true(passed_as_is(data.frame(a = 1:10, b = letters[1:10])))
  expect_true(passed_as_is(structure(1:3, names = c("a", "b", "c"), unit = "s")))
  expect_true(passed_as_is(quote(f(x, y = 2))))
})

test_that("a callback gets a copy of every value that holds a reference", {
  for (name in names(refs <- references())) {
    v <- refs[[name]]
    expect_false(passed_as_is(v), label = name)
    for (where in names(n <- nested(v))) {
      expect_false(passed_as_is(n[[where]]), label = paste(name, "in a", where))
    }
  }
})

test_that("a data.table is copied, because its self-reference is an external pointer", {
  skip_if_not_installed("data.table")
  expect_false(passed_as_is(data.table::data.table(x = 1:3)))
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
  s <- study("closure", data.frame(condition_id = "a"), function(condition, context) 1)
  s <- with_methods(s, m = study_method(function(data, context) {
    n <- 0
    list(bump = function() {
      n <<- n + 1
      n
    })
  }))
  for (name in c("first", "second")) {
    s <- with_measure(s, name, function(artifacts, context) {
      data.frame(value = artifacts$fit$bump())
    }, needs = "fit")
  }
  m <- run_study(s, 1, backend = sequential_backend())$measurements
  expect_equal(m$value[m$measurement == "first"], 1)
  expect_equal(m$value[m$measurement == "second"], 1)
})
