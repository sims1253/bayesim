# Random R values and closures for the property tests in
# test-study-properties.R. This file is sourced, not a helper, so that a
# fresh R process can load the same generator: the test sources it into an
# environment whose parent is the global environment, in every process.
#
# Every draw goes through gen_seed(), so a case is fixed by its seed and a
# failure reproduces with gen_case(seed).

if (!methods::isClass("PropHolder")) {
  methods::setClass(
    "PropHolder",
    representation(a = "numeric", b = "list"),
    where = globalenv()
  )
}

# S3 dispatch trap: hides its elements from as.list(), [[, length() and names().
registerS3method(
  "as.list",
  "PropTrap",
  function(x, ...) list(),
  envir = globalenv()
)
registerS3method(
  "[[",
  "PropTrap",
  function(x, i, ...) NULL,
  envir = globalenv()
)
registerS3method("length", "PropTrap", function(x) 0L, envir = globalenv())
registerS3method(
  "names",
  "PropTrap",
  function(x) character(),
  envir = globalenv()
)

gen_pick <- function(x) x[[sample.int(length(x), 1L)]]

gen_atomic <- function() {
  n <- sample(0:3, 1L)
  type <- gen_pick(c(
    "logical",
    "integer",
    "double",
    "complex",
    "character",
    "raw"
  ))
  x <- switch(
    type,
    logical = sample(c(TRUE, FALSE, NA), n, replace = TRUE),
    integer = sample(c(-2L, 0L, 7L, NA), n, replace = TRUE),
    double = sample(c(-1.5, 0, 2.25, NA, Inf), n, replace = TRUE),
    complex = complex(real = seq_len(n), imaginary = -seq_len(n)),
    character = sample(c("a", "B", "_z", "é", NA), n, replace = TRUE),
    raw = as.raw(sample(0:255, n, replace = TRUE))
  )
  if (n && sample(c(TRUE, FALSE), 1L)) {
    names(x) <- sample(c("a", "B", "_z", "Z"), n, replace = TRUE)
  }
  if (sample(c(TRUE, FALSE, FALSE), 1L)) {
    attr(x, gen_pick(c("unit", "tag"))) <- gen_pick(list("s", 1L, list(1)))
  }
  x
}

# A value of up to `depth` levels of nesting. `state$refuse` is set to TRUE
# whenever a shape that capture must refuse is generated anywhere in the tree.
gen_value <- function(depth = 3L, state = NULL) {
  if (is.null(state)) {
    state <- new.env(parent = emptyenv())
    state$refuse <- FALSE
  }
  kinds <- c("atomic", "null", "factor", "frame", "call", "posixlt")
  if (depth > 0L) {
    kinds <- c(
      kinds,
      "list",
      "pairlist",
      "formula",
      "closure",
      "closure_in_list",
      "closure_in_attr",
      "env",
      "env_cycle",
      "env_attr",
      "locked_env",
      "s3_trap",
      "s4",
      "expression",
      "shared_closures",
      "active_env",
      "promise_closure",
      "extptr"
    )
    if (requireNamespace("R6", quietly = TRUE)) kinds <- c(kinds, "r6")
  }
  kind <- gen_pick(kinds)
  inner <- function() gen_value(depth - 1L, state)
  switch(
    kind,
    atomic = gen_atomic(),
    null = NULL,
    # Explicit levels: factor() would order them by the collation locale.
    factor = factor(
      sample(c("b", "a", "C"), sample(0:3, 1L), replace = TRUE),
      levels = c("b", "a", "C")
    ),
    frame = data.frame(x = sample(1:9, 2L), y = c("p", "q")),
    call = gen_pick(list(
      quote(f(x, y = 2)),
      quote(a$b),
      quote(function(u = 1) u)
    )),
    posixlt = as.POSIXlt("2026-01-01 12:34:56", tz = "UTC"),
    expression = expression(a + 1, "s"),
    list = {
      out <- lapply(seq_len(sample(0:3, 1L)), function(i) inner())
      if (length(out) && sample(c(TRUE, FALSE), 1L)) {
        names(out) <- sample(c("a", "B", ""), length(out), replace = TRUE)
      }
      out
    },
    pairlist = {
      p <- as.pairlist(list(a = inner(), b = inner()))
      if (sample(c(TRUE, FALSE), 1L)) {
        p <- as.pairlist(c(as.list(p), list(gap = quote(expr = ))))
      }
      p
    },
    formula = {
      e <- new.env(parent = globalenv())
      e$w <- inner()
      stats::as.formula("y ~ w + x", env = e)
    },
    closure = gen_closure(inner()),
    closure_in_list = list(f = gen_closure(inner())),
    closure_in_attr = structure(1, f = gen_closure(inner())),
    env = {
      p <- new.env(parent = baseenv())
      p$a <- inner()
      e <- new.env(parent = p)
      e$b <- inner()
      e
    },
    env_cycle = {
      e <- new.env(parent = baseenv())
      e$self <- e
      e$v <- inner()
      e
    },
    env_attr = {
      e <- new.env(parent = baseenv())
      e$v <- inner()
      attr(e, "tag") <- inner()
      e
    },
    locked_env = {
      e <- new.env(parent = baseenv())
      e$locked <- inner()
      e$open <- 1L
      lockBinding("locked", e)
      if (sample(c(TRUE, FALSE), 1L)) {
        lockEnvironment(e, bindings = FALSE)
      }
      e
    },
    s3_trap = structure(list(inner = inner()), class = "PropTrap"),
    s4 = methods::new("PropHolder", a = c(1, 2), b = list(inner())),
    # Two closures over one environment.
    shared_closures = local({
      n <- inner()
      list(a = function() n, b = function() list(n))
    }),
    # Shapes that capture must refuse, by name.
    active_env = {
      state$refuse <- TRUE
      e <- new.env(parent = baseenv())
      makeActiveBinding("ab", function() 42, e)
      e
    },
    promise_closure = {
      state$refuse <- TRUE
      local({
        k <- 1
        (function(z) function() z)(k + 1)
      })
    },
    extptr = {
      state$refuse <- TRUE
      structure(1, p = new("externalptr"))
    },
    r6 = {
      cls <- R6::R6Class(
        "PropCounter",
        public = list(v = NULL, get = function() self$v)
      )
      obj <- cls$new()
      obj$v <- inner()
      obj
    }
  )
}

# A closure of no arguments that returns `v`.
gen_closure <- function(v) {
  force(v)
  function() v
}

# A fit callback over `v`: it returns the probe of `v`.
gen_callback <- function(v) {
  force(v)
  function(data, context) list(p = gen_probe(v))
}

# A text that tells values apart by everything a callback can observe of
# them, without serialize(). Environments count by their bindings and their
# private parents, closures of no arguments by what they return.
gen_probe <- function(x, seen = new.env(parent = emptyenv())) {
  if (is.null(x)) {
    return("NULL")
  }
  if (is.symbol(x)) {
    return(paste0("sym:", as.character(x)))
  }
  if (is.primitive(x)) {
    return(paste0("prim:", deparse(x)))
  }
  if (typeof(x) == "externalptr") {
    return("externalptr")
  }
  shared <- function(e) {
    isNamespace(e) ||
      identical(e, globalenv()) ||
      identical(e, baseenv()) ||
      identical(e, emptyenv()) ||
      startsWith(environmentName(e), "package:")
  }
  attrs <- function(x) {
    a <- attributes(x)
    a$.Environment <- NULL
    a$srcref <- NULL
    a$srcfile <- NULL
    a$wholeSrcref <- NULL
    if (!length(a)) {
      return("")
    }
    paste0(
      "@",
      paste(
        names(a),
        vapply(a, gen_probe, "", seen = seen),
        sep = ":",
        collapse = ","
      )
    )
  }
  if (is.environment(x)) {
    if (shared(x)) {
      return(paste0("env:", environmentName(x)))
    }
    for (s in seen$list) {
      if (identical(s, x)) return("cycle")
    }
    seen$list <- c(seen$list, list(x))
    names <- sort(ls(x, all.names = TRUE), method = "radix")
    names <- setdiff(names, c(".__enclos_env__"))
    parts <- vapply(
      names,
      function(n) {
        v <- get(n, envir = x)
        lk <- if (bindingIsLocked(n, x)) "[L]" else ""
        paste0(n, lk, "=", if (is.function(v)) "<fn>" else gen_probe(v, seen))
      },
      ""
    )
    elock <- if (environmentIsLocked(x)) "L" else "U"
    return(paste0(
      "env<",
      elock,
      ">{",
      paste(parts, collapse = ";"),
      "|",
      gen_probe(parent.env(x), seen),
      "}",
      attrs(x)
    ))
  }
  if (is.function(x)) {
    if (!length(formals(x))) {
      return(paste0("fn:", gen_probe(x(), seen), attrs(x)))
    }
    return(paste0("fn/", paste(names(formals(x)), collapse = ","), attrs(x)))
  }
  if (inherits(x, "formula")) {
    env <- environment(x)
    vals <- vapply(
      all.vars(x),
      function(n) {
        v <- get0(n, envir = env, inherits = TRUE)
        paste0(n, "=", gen_probe(v, seen))
      },
      ""
    )
    return(paste0(
      "formula:",
      deparse(x),
      "{",
      paste(vals, collapse = ";"),
      "}",
      attrs(x)
    ))
  }
  if (isS4(x) && typeof(x) == "S4") {
    slots <- methods::slotNames(x)
    return(paste0(
      "S4{",
      paste(
        slots,
        vapply(slots, function(s) gen_probe(methods::slot(x, s), seen), ""),
        sep = "=",
        collapse = ";"
      ),
      "}"
    ))
  }
  if (is.language(x)) {
    return(paste0("lang:", paste(deparse(x), collapse = " "), attrs(x)))
  }
  if (typeof(x) %in% c("list", "pairlist", "expression")) {
    raw <- if (is.object(x)) unclass(if (isS4(x)) asS4(x, FALSE) else x) else x
    items <- if (typeof(x) == "list") raw else as.list.default(raw)
    parts <- vapply(
      seq_along(items),
      function(i) {
        if (
          is.symbol(.subset2(items, i)) &&
            !nzchar(as.character(.subset2(items, i)))
        ) {
          "<missing>"
        } else {
          gen_probe(.subset2(items, i), seen)
        }
      },
      ""
    )
    return(paste0(typeof(x), "[", paste(parts, collapse = ","), "]", attrs(x)))
  }
  paste0(typeof(x), ":", paste(deparse(unclass(x)), collapse = " "), attrs(x))
}

# Change, in place, everything in `x` that can be changed in place: every
# binding of every private environment, by R code, data.frame/data.table
# columns by data.table::set(), and the attributes of vectors and lists, by
# data.table::setattr() where data.table is available. Environments that
# every process has are never touched.
gen_mutate <- function(x, seen = new.env(parent = emptyenv())) {
  shared <- function(e) {
    isNamespace(e) ||
      identical(e, globalenv()) ||
      identical(e, baseenv()) ||
      identical(e, emptyenv()) ||
      startsWith(environmentName(e), "package:")
  }
  if (is.null(x) || is.symbol(x) || is.primitive(x)) {
    return(invisible())
  }
  if (is.environment(x)) {
    if (shared(x)) {
      return(invisible())
    }
    for (s in seen$list) {
      if (identical(s, x)) return(invisible())
    }
    seen$list <- c(seen$list, list(x))
    for (n in ls(x, all.names = TRUE)) {
      # An assignment to an active binding calls its function.
      if (!bindingIsLocked(n, x) && !bindingIsActive(n, x)) {
        v <- get(n, envir = x)
        gen_mutate(v, seen)
        if (!is.function(v)) assign(n, list("mutated"), envir = x)
      }
    }
    for (a in attributes(x)) {
      gen_mutate(a, seen)
    }
    gen_mutate(parent.env(x), seen)
    return(invisible())
  }
  if (is.function(x)) {
    gen_mutate(environment(x), seen)
    return(invisible())
  }
  if (inherits(x, "formula")) {
    gen_mutate(environment(x), seen)
    return(invisible())
  }
  if (isS4(x) && typeof(x) == "S4") {
    for (s in methods::slotNames(x)) {
      gen_mutate(methods::slot(x, s), seen)
    }
  } else if (typeof(x) == "list") {
    raw <- if (is.object(x)) unclass(if (isS4(x)) asS4(x, FALSE) else x) else x
    for (i in seq_along(raw)) {
      gen_mutate(.subset2(raw, i), seen)
    }
    if (
      requireNamespace("data.table", quietly = TRUE) &&
        is.data.frame(x) &&
        nrow(x) > 0L &&
        ncol(x) > 0L &&
        is.integer(x[[1L]])
    ) {
      data.table::set(x, 1L, 1L, -999L)
    }
  } else if (typeof(x) == "pairlist") {
    raw <- if (is.object(x)) unclass(if (isS4(x)) asS4(x, FALSE) else x) else x
    items <- as.list.default(raw)
    for (i in seq_along(items)) {
      if (!is.symbol(.subset2(items, i))) gen_mutate(.subset2(items, i), seen)
    }
  }
  for (a in attributes(x)) {
    gen_mutate(a, seen)
  }
  if (
    requireNamespace("data.table", quietly = TRUE) &&
      (is.atomic(x) && length(x) || typeof(x) == "list") &&
      !is.language(x)
  ) {
    data.table::setattr(x, "zz_mutated", TRUE)
  }
  invisible()
}

# Case `seed`: a value, the callback over it, and whether capture must
# refuse it. The kinds are explicit: with_seed() otherwise keeps the
# session's kind, and another test can leave the session on L'Ecuyer-CMRG.
gen_case <- function(seed) {
  withr::with_seed(
    seed,
    .rng_kind = "Mersenne-Twister",
    .rng_normal_kind = "Inversion",
    .rng_sample_kind = "Rejection",
    {
      state <- new.env(parent = emptyenv())
      state$refuse <- FALSE
      v <- gen_value(state = state)
      list(
        seed = seed,
        value = v,
        callback = gen_callback(v),
        expect_refuse = isTRUE(state$refuse)
      )
    }
  )
}
