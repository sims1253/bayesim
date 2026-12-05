# Derived seeds and keys -----------------------------------------------------
#
# Nothing here draws from a random stream in sequence. Each seed and key is a
# digest of the values that define it. A result therefore does not depend on
# job order, the number of workers, the backend, or which other jobs exist.

.digest <- function(x) digest::digest(x, algo = "sha1")

# Vectorised digests, made once per process.
.digesters <- new.env(parent = emptyenv())
.vdigest <- function(algo) {
  fn <- .digesters[[algo]]
  if (is.null(fn)) {
    vd <- digest::getVDigest(algo)
    fn <- function(x) vd(x, serialize = FALSE)
    .digesters[[algo]] <- fn
  }
  fn
}

# Names and keys in an order that does not depend on the locale. Every
# ordering that feeds a key or a column order uses it. NULL sorts as an
# empty vector.
.radix_sort <- function(x, decreasing = FALSE) {
  sort(as.character(x), decreasing = decreasing, method = "radix")
}

# One sha1 per element. The arguments are recycled and joined with a
# separator that cannot occur in a hexadecimal key or a decimal number.
.hash_text <- function(...) {
  .vdigest("sha1")(paste(..., sep = "\r"))
}

# The L'Ecuyer-CMRG state for a stream name. Each of the six seed words takes
# 28 bits of a SHA-256 digest, so both halves stay below their moduli and are
# never all zero.
.stream_seed <- function(stream) {
  h <- .vdigest("sha256")(paste(stream, collapse = "\r"))
  starts <- (0:5) * 7L + 1L
  as.integer(strtoi(substring(h, starts, starts + 6L), 16L) + 1L)
}

# Evaluate `expr` on the stream `seed`, then restore the caller's generator
# and state, also when `expr` fails. The first word of `.Random.seed` names
# the generator, so assigning the state also sets the kind. Only a caller
# without a state needs RNGkind() to restore its kind. Under
# `normal.kind = "Box-Muller"` the generator caches a second normal draw
# outside `.Random.seed`, so a restored caller loses that one draw.
.with_stream <- function(seed, expr) {
  env <- globalenv()
  old_seed <- env[[".Random.seed"]]
  old_kind <- if (is.null(old_seed)) RNGkind()
  on.exit({
    if (!is.null(old_seed)) {
      assign(".Random.seed", old_seed, envir = env)
    } else {
      RNGkind(old_kind[1], old_kind[2], old_kind[3])
      if (exists(".Random.seed", envir = env, inherits = FALSE)) {
        rm(".Random.seed", envir = env)
      }
    }
  })
  assign(".Random.seed", c(10407L, seed), envir = env)
  expr
}

# Call a user function on its own stream. `context$seed` receives the first
# word of the stream, for functions that pass a seed to other software.
# Every input reaches the callback as a copy, so nothing the callback does
# to it, by R code or by compiled code that writes in place (data.table's
# set(), setDT() and setattr(), for example), reaches the caller or another
# callback (invariant 5). The callback's return value becomes the input of
# later callbacks only through another call of .invoke().
#
# Known limit (sequential backend): runtime arguments are not refused when
# they reference `.GlobalEnv` (for example top-level formulas such as
# `y ~ x` in `fit_grid()`). On the sequential in-process backend, callbacks
# therefore share the session's `.GlobalEnv` (just as `assign(..., envir =
# .GlobalEnv)` does); full `.GlobalEnv` isolation is provided by worker
# backends.
.invoke <- function(stream, fn, ...) {
  seed <- .stream_seed(stream)
  args <- .isolate(list(...))
  if ("context" %in% names(args)) {
    args$context$seed <- seed[[1L]]
  }
  .with_stream(seed, do.call(fn, args, quote = TRUE))
}

# Copies of the arguments of one call, memoized by object identity
# (`rlang::obj_address()`) so shared mutable objects (`data.table`,
# environments, lists, data frames) map to the same fresh copy across
# arguments while remaining isolated from the caller.
.isolate <- function(args) {
  refs <- vapply(args, .holds_reference, logical(1))
  if (any(refs)) {
    .copy_graph(args)
  } else {
    .copy_plain(args)
  }
}

.copy_isolated <- function(x) {
  memo <- new.env(parent = emptyenv())
  roots <- new.env(parent = emptyenv())
  pending <- new.env(parent = emptyenv())
  pending$envs <- list()
  out <- .copy_memo(x, memo, roots, pending)
  i <- 1L
  while (i <= length(pending$envs)) {
    item <- pending$envs[[i]]
    i <- i + 1L
    .copy_env_into(item$src, item$dst, memo, roots, pending)
  }
  out
}

.copy_graph <- function(x) {
  .copy_isolated(x)
}

.copy_plain <- function(x) {
  .copy_isolated(x)
}

.is_package_imports_env <- function(env) {
  nm <- environmentName(env)
  if (!startsWith(nm, "imports:")) {
    return(FALSE)
  }
  pkg <- sub("^imports:", "", nm)
  pkg %in% loadedNamespaces() && identical(env, parent.env(asNamespace(pkg)))
}

.is_invoke_shared_env <- function(env) {
  .is_shared_env(env) ||
    identical(env, globalenv()) ||
    .is_package_imports_env(env)
}

.copy_memo <- function(x, memo, roots, pending) {
  if (is.null(x)) {
    return(NULL)
  }
  type <- typeof(x)
  if (type %in% c("symbol", "builtin", "special")) {
    return(x)
  }
  if (type == "environment") {
    if (.is_invoke_shared_env(x)) {
      return(x)
    }
    addr <- rlang::obj_address(x)
    hit <- get0(addr, envir = memo, inherits = FALSE)
    if (!is.null(hit)) {
      return(hit)
    }
    cp <- new.env(parent = emptyenv())
    if (isS4(x)) {
      cp <- asS4(cp)
    }
    assign(addr, x, envir = roots)
    assign(addr, cp, envir = memo)
    pending$envs[[length(pending$envs) + 1L]] <- list(src = x, dst = cp)
    return(cp)
  }
  addr <- rlang::obj_address(x)
  hit <- get0(addr, envir = memo, inherits = FALSE)
  if (!is.null(hit)) {
    return(hit)
  }
  if (
    type %in% c("logical", "integer", "double", "complex", "character", "raw")
  ) {
    attrs <- attributes(x)
    if (is.null(attrs)) {
      cp <- rlang::duplicate(x, shallow = FALSE)
    } else {
      cp <- rlang::duplicate(x, shallow = TRUE)
      new_attrs <- lapply(
        attrs,
        .copy_memo,
        memo = memo,
        roots = roots,
        pending = pending
      )
      attributes(cp) <- new_attrs
      if (isS4(x)) {
        cp <- asS4(cp)
      }
    }
    assign(addr, x, envir = roots)
    assign(addr, cp, envir = memo)
    return(cp)
  }
  if (type %in% c("list", "expression", "language", "pairlist")) {
    raw <- .raw_container(x)
    parts <- if (type == "list") {
      rlang::duplicate(raw, shallow = TRUE)
    } else {
      as.list.default(raw)
    }
    for (i in seq_along(parts)) {
      if (!is.symbol(.subset2(parts, i))) {
        parts[i] <- list(.copy_memo(.subset2(parts, i), memo, roots, pending))
      }
    }
    cp <- switch(
      type,
      language = as.call(parts),
      pairlist = as.pairlist(parts),
      expression = as.expression(parts),
      parts
    )
    is_dt <- type == "list" && inherits(x, "data.table")
    rn <- if (type == "list") .row_names_info(x, 0L)
    x_attr_src <- x
    if (!is.null(rn)) {
      # Replace compact row.names with a cheap placeholder so attributes()
      # preserves its original position without expanding it.
      attr(x_attr_src, "row.names") <- 0L
    }
    attrs <- attributes(x_attr_src)
    if (type %in% c("language", "pairlist") && !is.null(attrs)) {
      # Tags were already preserved via names(parts) in as.call()/as.pairlist().
      attrs$names <- NULL
    }
    if (length(attrs)) {
      if (is_dt && ".internal.selfref" %in% names(attrs)) {
        attrs[[".internal.selfref"]] <- NULL
      }
      if (!is.null(rn)) {
        attrs["row.names"] <- list(NULL)
      }
      new_attrs <- lapply(
        attrs,
        .copy_memo,
        memo = memo,
        roots = roots,
        pending = pending
      )
      if (!is.null(rn)) {
        new_attrs[["row.names"]] <- .copy_memo(rn, memo, roots, pending)
      }
      if (type %in% c("language", "pairlist")) {
        for (nm in names(new_attrs)) {
          attr(cp, nm) <- new_attrs[[nm]]
        }
      } else {
        attributes(cp) <- new_attrs
      }
    } else if (!is.null(rn)) {
      attr(cp, "row.names") <- .copy_memo(rn, memo, roots, pending)
    }
    if (isS4(x)) {
      cp <- asS4(cp)
    }
    if (is_dt && requireNamespace("data.table", quietly = TRUE)) {
      cp <- data.table::setalloccol(cp)
    }
    assign(addr, x, envir = roots)
    assign(addr, cp, envir = memo)
    return(cp)
  }
  if (type == "S4") {
    cp <- rlang::duplicate(x, shallow = TRUE)
    attrs <- attributes(x)
    if (!is.null(attrs)) {
      attributes(cp) <- lapply(
        attrs,
        .copy_memo,
        memo = memo,
        roots = roots,
        pending = pending
      )
    }
    cp <- asS4(cp)
    assign(addr, x, envir = roots)
    assign(addr, cp, envir = memo)
    return(cp)
  }
  if (type == "closure") {
    env <- environment(x)
    env_cp <- .copy_memo(env, memo, roots, pending)
    fl <- formals(x)
    bd <- body(x)
    fl_cp <- .copy_memo(fl, memo, roots, pending)
    bd_cp <- .copy_memo(bd, memo, roots, pending)
    cp <- rlang::duplicate(x, shallow = TRUE)
    environment(cp) <- env_cp
    if (!identical(rlang::obj_address(fl_cp), rlang::obj_address(fl))) {
      formals(cp, envir = env_cp) <- fl_cp
    }
    if (!identical(rlang::obj_address(bd_cp), rlang::obj_address(bd))) {
      body(cp, envir = env_cp) <- bd_cp
    }
    attrs <- attributes(x)
    if (!is.null(attrs)) {
      attributes(cp) <- lapply(
        attrs,
        .copy_memo,
        memo = memo,
        roots = roots,
        pending = pending
      )
    }
    if (isS4(x)) {
      cp <- asS4(cp)
    }
    assign(addr, x, envir = roots)
    assign(addr, cp, envir = memo)
    return(cp)
  }
  cp <- unserialize(serialize(x, NULL))
  assign(addr, x, envir = roots)
  assign(addr, cp, envir = memo)
  cp
}

.copy_env_into <- function(src, dst, memo, roots, pending) {
  done_key <- paste0("done:", rlang::obj_address(src))
  if (isTRUE(get0(done_key, envir = memo, inherits = FALSE))) {
    return(invisible())
  }
  assign(done_key, TRUE, envir = memo)
  parent.env(dst) <- .copy_memo(parent.env(src), memo, roots, pending)
  locked_names <- character()
  for (nm in ls(src, all.names = TRUE, sorted = FALSE)) {
    if (bindingIsActive(nm, src)) {
      fn <- activeBindingFunction(nm, src)
      makeActiveBinding(nm, .copy_memo(fn, memo, roots, pending), dst)
    } else if (rlang::env_binding_are_lazy(src, nm)) {
      code <- .copy_memo(
        do.call(substitute, list(as.name(nm), src)),
        memo,
        roots,
        pending
      )
      quo <- rlang::eval_bare(as.call(list(rlang::enquo0, as.name(nm))), src)
      penv <- .copy_memo(rlang::quo_get_env(quo), memo, roots, pending)
      eval(call("delayedAssign", nm, code, eval.env = penv, assign.env = dst))
    } else {
      missing_sentinel <- new.env(parent = emptyenv())
      val <- tryCatch(
        get(nm, envir = src, inherits = FALSE),
        error = function(e) missing_sentinel
      )
      if (identical(val, missing_sentinel)) {
        assign(nm, quote(expr = ), envir = dst)
      } else {
        assign(nm, .copy_memo(val, memo, roots, pending), envir = dst)
      }
    }
    if (bindingIsLocked(nm, src)) {
      locked_names <- c(locked_names, nm)
    }
  }
  attrs <- attributes(src)
  for (nm in names(attrs)) {
    attr(dst, nm) <- .copy_memo(attrs[[nm]], memo, roots, pending)
  }
  if (isS4(src)) {
    dst <- asS4(dst)
    assign(rlang::obj_address(src), dst, envir = memo)
  }
  for (nm in locked_names) {
    lockBinding(nm, dst)
  }
  if (environmentIsLocked(src)) {
    lockEnvironment(dst, bindings = FALSE)
  }
  invisible()
}

# Types whose values hold no reference object in themselves. Their
# attributes are checked separately.
.plain_types <- c(
  "NULL",
  "logical",
  "integer",
  "double",
  "complex",
  "character",
  "raw",
  "symbol",
  "builtin",
  "special"
)

# Whether `x` holds a reference object anywhere: an environment (also inside
# a closure, a formula, a quosure or an R6 object), an external pointer (a
# data.table holds one), a weak reference, or any type that is not known to
# be plain. The walk visits lists, expressions, calls, pairlists, attributes
# and S4 slots. It stops at the first reference object and never enters one,
# so it ends on cycles, which only reference objects can make. An atomic
# vector without attributes takes constant time, and nothing proportional to
# the size of the data is allocated. When in doubt the answer is TRUE: a
# needless copy costs time, a missed reference costs correctness.
.holds_reference <- function(x) {
  type <- typeof(x)
  if (type %in% c("list", "expression", "language", "pairlist")) {
    raw <- if (is.object(x)) .raw_container(x) else x
    parts <- if (type %in% c("list", "expression")) {
      raw
    } else {
      as.list.default(raw)
    }
    for (i in seq_along(parts)) {
      # A missing argument is a symbol, and symbols are plain.
      if (
        !is.symbol(.subset2(parts, i)) && .holds_reference(.subset2(parts, i))
      ) {
        return(TRUE)
      }
    }
  } else if (!type %in% c(.plain_types, "S4")) {
    return(TRUE)
  }
  .attributes_hold_reference(x)
}

.attributes_hold_reference <- function(x) {
  if (typeof(x) == "list") {
    # attributes() would expand compact row names to a vector of all rows.
    # Row names are integer or character; drop them from a shallow copy.
    rn <- .row_names_info(x, 0L)
    if (!is.null(rn)) {
      if (!typeof(rn) %in% c("integer", "character")) {
        return(TRUE)
      }
      attr(x, "row.names") <- NULL
    }
  }
  attrs <- attributes(x)
  for (i in seq_along(attrs)) {
    if (.holds_reference(attrs[[i]])) {
      return(TRUE)
    }
  }
  FALSE
}
