# Capture and identity --------------------------------------------------------
#
# A study's callbacks run on worker processes that do not share the
# controller's global environment. At planning, .capture() turns each
# callback, each method's settings and each condition row into a transport
# form. One walk builds the transport form and, from the same visits, the
# stable form that the identity digests, so what is hashed is what
# travels: a binding counts in the identity exactly when a worker receives
# it. Every backend, the sequential one included, runs the transport form.
#
# The transport form of a value:
#
# * A closure whose environment is not a package's gets a copy of its
#   environment chain. Each copy holds only the bindings that the captured
#   code reads there, and its parent is the copy of the original parent.
#   Closures that share an environment share its copy. The copy of the
#   global environment has the base environment as its parent.
# * A name that the code reads from a package (a namespace, its imports or
#   an attached package) is bound by reference in the last copy of the
#   chain. It travels as a namespace reference and counts by package,
#   version and name. A name that base defines is not copied.
# * An environment reached as a value is copied with all its bindings, and
#   so are its parents up to an environment that every R process has or
#   the global environment.
# * A formula's environment is copied with the bindings that the names in
#   the formula read there.
# * Lists, expressions, calls, pairlists and attributes are rewritten part
#   by part. Missing entries stay, and attributes keep their order. Source
#   references are dropped.
#
# .capture() refuses, and names the callback and the binding, anything that
# it cannot carry exactly: an active binding, a promise of a name or a call
# that is not forced,
# a missing argument, the `...` of an enclosing function, the global
# environment as a value, an external pointer, a weak reference, a
# connection, and a form larger than `getOption("bayesim.capture_limit")`.
#
# Known limit: capture copies the global environment only as far as the
# captured code names it. A lookup by a name built at run time (get(),
# exists(), mget() or eval() with a string) that reaches the global
# environment, directly or through the parent of a captured environment,
# finds only those names on a worker. A top-level new.env() and an R6
# object whose class was defined at top level have the global environment
# as an ancestor; they are captured, not refused, and this limit applies to
# them. On the sequential in-process backend, runtime arguments that
# reference `.GlobalEnv` (such as top-level formulas) share the session's
# `.GlobalEnv`; full `.GlobalEnv` isolation is provided by worker backends.
#
# The names that a closure reads are its free variables, as codetools finds
# them, and every name that its code can read before it assigns it. A
# replacement such as `x$a <- 1` reads `x` from the enclosing environment
# before it makes a local copy, and `x <- x + 1` reads `x` before it
# assigns it. Copying a binding that the code never reads is safe; missing
# one is not. These are not variables: the name after `$` or `@`, both
# sides of `::` and `:::`, the body of quote(), argument names in a call,
# and the names of a function's formals (their defaults are code). The
# names in a formula are variables, because model code looks up the ones
# that the data lack in the formula's environment.

.capture_limit <- function() {
  getOption("bayesim.capture_limit", 10 * 1024^2)
}

# The transport form of a callback and its identity.
.capture_function <- function(f, label) {
  if (!is.function(f)) {
    cli::cli_abort("{label} must be a function.", call = NULL)
  }
  out <- .capture(f, label)
  list(fn = out$value, id = out$id)
}

# The transport form of any value and its identity. `name` names the value
# in messages when the value is not a function.
.capture <- function(x, label, name = "") {
  state <- new.env(parent = emptyenv())
  state$label <- label
  state$n_envs <- 0L
  state$env_slots <- new.env(parent = emptyenv())
  state$env_copies <- new.env(parent = emptyenv())
  state$env_originals <- new.env(parent = emptyenv())
  state$env_whole <- new.env(parent = emptyenv())
  state$locked_envs <- new.env(parent = emptyenv())
  state$locked_bindings <- new.env(parent = emptyenv())
  state$meta <- list()
  state$bound <- list()
  state$closures <- list()
  state$has_placeholders <- FALSE
  state$filled <- new.env(parent = emptyenv())
  state$bindings <- new.env(parent = emptyenv())
  out <- .capture_value(x, state, name)
  if (isTRUE(state$has_placeholders)) {
    out$value <- .finalize_closures(out$value, state)
  }
  .apply_env_locks(state)
  .capture_check_size(out$value, state, name)
  list(value = out$value, id = .capture_id(out$stable, state))
}

.same_object <- function(a, b) {
  identical(rlang::obj_address(a), rlang::obj_address(b))
}

# One visit returns both forms of a value: `value`, what a worker receives,
# and `stable`, what its identity digests. Both come from the same branch
# of the same walk, so no place is in one and not in the other.
.cap <- function(value, stable) list(value = value, stable = stable)

# The identity: the stable form of the value, and for each copied
# environment, by its place in the walk, the stable forms of the bindings
# that the copy holds, their lock states, its parent, lock state and attributes.
.capture_id <- function(stable, state) {
  envs <- lapply(seq_len(state$n_envs), function(slot) {
    bound <- state$bound[[slot]]
    names <- .radix_sort(ls(bound, all.names = TRUE, sorted = FALSE))
    locked <- get0(
      as.character(slot),
      envir = state$locked_bindings,
      inherits = FALSE
    ) %||%
      character()
    list(
      names,
      lapply(names, function(n) bound[[n]]),
      names %in% locked,
      state$meta[[slot]]
    )
  })
  .digest(list("value", stable, envs))
}

# `problem` and `hint` are cli templates; `{name}` in them is the binding.
.capture_refuse <- function(state, path, problem, hint, name = "", code = "") {
  label <- state$label
  what <- if (nzchar(path)) path else "a value"
  cli::cli_abort(
    c(
      "{label} captures {.var {what}}, which cannot be sent to a worker.",
      i = problem,
      i = hint
    ),
    call = NULL
  )
}

.capture_path <- function(path, name) {
  if (nzchar(path)) paste0(path, "$", name) else name
}

.capture_value <- function(x, state, path) {
  if (is.null(x)) {
    return(.cap(NULL, NULL))
  }
  type <- typeof(x)
  if (type == "externalptr") {
    .capture_refuse(
      state,
      path,
      "It holds an external pointer, which does not survive serialisation.",
      "Create it inside the function instead of capturing it."
    )
  }
  if (type == "weakref") {
    .capture_refuse(
      state,
      path,
      "It holds a weak reference, which does not survive serialisation.",
      "Create it inside the function instead of capturing it."
    )
  }
  if (inherits(x, "connection")) {
    .capture_refuse(
      state,
      path,
      "It is a connection, which does not survive serialisation.",
      "Open the connection inside the function instead of capturing it."
    )
  }
  if (type == "symbol") {
    return(.cap(x, list("symbol", as.character(x))))
  }
  if (type %in% c("builtin", "special")) {
    return(.cap(x, list("primitive", .primitive_name(x))))
  }
  if (type == "closure") {
    return(.capture_closure(x, state, path))
  }
  if (type == "environment") {
    return(.capture_env_value(x, state, path))
  }
  if (type %in% c("list", "expression", "language", "pairlist")) {
    parts <- .capture_parts(x, state, path)
    x <- parts$value
    data <- list(parts$keys, parts$stable)
  } else {
    data <- x
    if (type == "S4") {
      data <- NULL
    } else {
      attributes(data) <- NULL
    }
  }
  attrs <- .capture_attributes(x, state, path)
  .cap(attrs$value, list("data", type, isS4(x), data, attrs$stable))
}

# Strip S4 bit and S3 class on a shallow copy so structural access cannot
# dispatch S3/S4 methods. Pairlist and call tags stay intact.
.raw_container <- function(x) {
  if (isS4(x)) {
    x <- asS4(x, FALSE)
  }
  if (is.object(x)) {
    x <- unclass(x)
  }
  x
}

# The parts of a list, expression, call or pairlist. Missing entries (the
# empty symbol) and symbols stay as they are. The value is rebuilt only when
# a part changed, with the type, the names and the attributes of `x`.
.capture_parts <- function(x, state, path) {
  type <- typeof(x)
  raw <- .raw_container(x)
  parts <- if (type == "list") raw else as.list.default(raw)
  keys <- if (type %in% c("language", "pairlist")) {
    names(parts)
  } else {
    attr(x, "names", exact = TRUE)
  }
  stable <- vector("list", length(parts))
  changed <- FALSE
  for (i in seq_along(parts)) {
    if (is.symbol(.subset2(parts, i))) {
      stable[i] <- list(list("symbol", as.character(.subset2(parts, i))))
      next
    }
    key <- if (!is.null(keys) && nzchar(keys[[i]])) {
      keys[[i]]
    } else {
      paste0("[[", i, "]]")
    }
    old <- .subset2(parts, i)
    new <- .capture_value(old, state, .capture_path(path, key))
    stable[i] <- list(new$stable)
    if (!.same_object(new$value, old)) {
      parts[i] <- list(new$value)
      changed <- TRUE
    }
  }
  if (!changed) {
    return(list(value = x, keys = keys, stable = stable))
  }
  out <- switch(
    type,
    language = as.call(parts),
    pairlist = as.pairlist(parts),
    expression = as.expression(parts),
    parts
  )
  attributes(out) <- attributes(x)
  if (isS4(x)) {
    out <- asS4(out)
  }
  list(value = out, keys = keys, stable = stable)
}

# The attributes of `x`, in place and in their order. Source references are
# dropped: a worker does not need them, and they hold the source file.
.capture_attributes <- function(x, state, path) {
  attrs <- attributes(x)
  stable <- list()
  for (nm in names(attrs)) {
    if (nm %in% c("srcref", "srcfile", "wholeSrcref")) {
      attr(x, nm) <- NULL
      next
    }
    old <- attrs[[nm]]
    where <- paste0(
      "attr(",
      if (nzchar(path)) path else "value",
      ", \"",
      nm,
      "\")"
    )
    new <- if (nm == ".Environment" && is.environment(old) && is.language(x)) {
      .capture_formula_env(x, old, state, where)
    } else {
      .capture_value(old, state, where)
    }
    stable[[length(stable) + 1L]] <- list(nm, new$stable)
    if (!.same_object(new$value, old)) {
      attr(x, nm) <- new$value
    }
  }
  list(value = x, stable = if (length(stable)) stable)
}

.strip_source <- function(f) {
  orig_s4 <- isS4(f)
  out <- utils::removeSource(f)
  if (orig_s4) {
    out <- asS4(out)
  }
  out
}

.capture_closure <- function(f, state, path) {
  env <- environment(f)
  shared_env <- .is_shared_env(env)
  if (shared_env) {
    pkg_name <- .namespace_name(f, env)
    if (!is.null(pkg_name)) {
      # A genuine package/namespace function travels as a namespace reference;
      # strip source references from its body/formals too so lazy-loaded
      # srcfile environments are never serialised.
      f <- .strip_source(f)
      attrs <- .capture_attributes(f, state, path)
      pkg <- .env_package(env)
      return(.cap(
        attrs$value,
        list(
          list("package", pkg, .package_version(pkg), pkg_name),
          attrs$stable
        )
      ))
    }
  }
  for (i in seq_along(state$closures)) {
    if (identical(state$closures[[i]]$original, f)) {
      entry <- state$closures[[i]]
      if (isTRUE(entry$done)) {
        return(.cap(entry$copy, list("closure", "seen", i)))
      }
      state$has_placeholders <- TRUE
      return(.cap(entry$placeholder, list("closure", "seen", i)))
    }
  }
  copy <- .strip_source(f)
  slot <- length(state$closures) + 1L
  state$closures[[slot]] <- list(
    original = f,
    copy = copy,
    placeholder = new.env(parent = emptyenv()),
    done = FALSE
  )
  if (shared_env) {
    target_env <- env
    env_stable <- .stable_shared_env(env)
  } else {
    crate <- .capture_crate(env, state, path)
    target_env <- crate$copy
    env_stable <- list("env", crate$slot)
    environment(copy) <- target_env
  }
  if (!shared_env) {
    if (.uses_free_dots(f) && !is.null(.find_binding("...", env))) {
      .capture_refuse(
        state,
        .capture_path(path, "..."),
        "It is the `...` of an enclosing function, whose parts are promises.",
        "Collect them with {.code list(...)} in the enclosing function and capture the list."
      )
    }
    for (name in .closure_names(f)) {
      .capture_name(name, env, state, path)
    }
  }
  orig_attrs <- attributes(copy)
  orig_s4 <- isS4(copy)
  fl <- formals(copy)
  fl_cap <- .capture_value(
    fl,
    state,
    paste0("formals(", if (nzchar(path)) path else "value", ")")
  )
  bd <- body(copy)
  bd_cap <- .capture_value(
    bd,
    state,
    paste0("body(", if (nzchar(path)) path else "value", ")")
  )
  rebuilt <- FALSE
  if (!.same_object(fl_cap$value, fl)) {
    formals(copy, envir = target_env) <- fl_cap$value
    rebuilt <- TRUE
  }
  if (!.same_object(bd_cap$value, bd)) {
    body(copy, envir = target_env) <- bd_cap$value
    rebuilt <- TRUE
  }
  if (rebuilt) {
    attributes(copy) <- orig_attrs
    if (orig_s4) {
      copy <- asS4(copy)
    }
  }
  attrs <- .capture_attributes(copy, state, path)
  copy <- attrs$value
  state$closures[[slot]]$copy <- copy
  state$closures[[slot]]$done <- TRUE
  pkgs <- .radix_sort(unique(c(
    .qualified_packages(fl),
    .qualified_packages(bd)
  )))
  .cap(
    copy,
    list(
      "closure",
      list(formals = fl_cap$stable, body = bd_cap$stable),
      env_stable,
      lapply(stats::setNames(nm = pkgs), .package_version),
      attrs$stable
    )
  )
}

# Replace temporary closure placeholders with their finalized copies across
# the captured root value and every copied environment's bindings and
# attributes.
.finalize_closures <- function(root, state) {
  map <- new.env(parent = emptyenv())
  for (entry in state$closures) {
    assign(rlang::obj_address(entry$placeholder), entry$copy, envir = map)
  }
  root <- .replace_placeholders(root, map)
  for (slot in seq_len(state$n_envs)) {
    e <- get(as.character(slot), envir = state$env_copies, inherits = FALSE)
    for (nm in ls(e, all.names = TRUE, sorted = FALSE)) {
      old <- get(nm, envir = e, inherits = FALSE)
      new <- .replace_placeholders(old, map)
      if (!.same_object(new, old)) {
        assign(nm, new, envir = e)
      }
    }
    attrs <- attributes(e)
    for (nm in names(attrs)) {
      old <- attrs[[nm]]
      new <- .replace_placeholders(old, map)
      if (!.same_object(new, old)) {
        attr(e, nm) <- new
      }
    }
  }
  for (nm in ls(state$bindings, all.names = TRUE, sorted = FALSE)) {
    old <- get(nm, envir = state$bindings, inherits = FALSE)
    new <- .replace_placeholders(old, map)
    if (!.same_object(new, old)) {
      assign(nm, new, envir = state$bindings)
    }
  }
  root
}

.apply_env_locks <- function(state) {
  for (slot in seq_len(state$n_envs)) {
    key <- as.character(slot)
    copy <- get(key, envir = state$env_copies, inherits = FALSE)
    locked <- get0(key, envir = state$locked_bindings, inherits = FALSE)
    for (nm in locked) {
      lockBinding(nm, copy)
    }
    if (isTRUE(get0(key, envir = state$locked_envs, inherits = FALSE))) {
      lockEnvironment(copy, bindings = FALSE)
    }
  }
  invisible()
}

.replace_placeholders <- function(x, map) {
  if (is.null(x)) {
    return(x)
  }
  type <- typeof(x)
  if (type == "environment") {
    hit <- get0(rlang::obj_address(x), envir = map, inherits = FALSE)
    return(if (is.null(hit)) x else hit)
  }
  if (type == "closure") {
    orig_attrs <- attributes(x)
    orig_s4 <- isS4(x)
    env <- environment(x)
    fl <- formals(x)
    fl_new <- .replace_placeholders(fl, map)
    bd <- body(x)
    bd_new <- .replace_placeholders(bd, map)
    rebuilt <- FALSE
    if (!.same_object(fl_new, fl)) {
      formals(x, envir = env) <- fl_new
      rebuilt <- TRUE
    }
    if (!.same_object(bd_new, bd)) {
      body(x, envir = env) <- bd_new
      rebuilt <- TRUE
    }
    if (rebuilt) {
      attributes(x) <- orig_attrs
      if (orig_s4) {
        x <- asS4(x)
      }
    }
  } else if (type %in% c("list", "expression", "language", "pairlist")) {
    raw <- .raw_container(x)
    parts <- if (type == "list") raw else as.list.default(raw)
    changed <- FALSE
    for (i in seq_along(parts)) {
      if (is.symbol(.subset2(parts, i))) {
        next
      }
      old <- .subset2(parts, i)
      new <- .replace_placeholders(old, map)
      if (!.same_object(new, old)) {
        parts[i] <- list(new)
        changed <- TRUE
      }
    }
    if (changed) {
      out <- switch(
        type,
        language = as.call(parts),
        pairlist = as.pairlist(parts),
        expression = as.expression(parts),
        parts
      )
      attributes(out) <- attributes(x)
      if (isS4(x)) {
        out <- asS4(out)
      }
      x <- out
    }
  }
  attrs <- attributes(x)
  for (nm in names(attrs)) {
    old <- attrs[[nm]]
    new <- .replace_placeholders(old, map)
    if (!.same_object(new, old)) {
      attr(x, nm) <- new
    }
  }
  x
}

# The copy of `env`. Copies are made once per environment, and registered
# before they are filled, so that cycles end. The parent of a copy is the
# copy of the parent, up to an environment that every R process has.
.capture_crate <- function(env, state, path = "") {
  addr <- rlang::obj_address(env)
  slot <- get0(addr, envir = state$env_slots, inherits = FALSE)
  if (!is.null(slot)) {
    key <- as.character(slot)
    return(list(
      copy = get(key, envir = state$env_copies, inherits = FALSE),
      slot = slot
    ))
  }
  if (!identical(env, globalenv()) && !.is_shared_env(env)) {
    env_name <- attr(env, "name", exact = TRUE)
    if (
      is.character(env_name) &&
        length(env_name) == 1L &&
        startsWith(env_name, "package:")
    ) {
      .capture_refuse(
        state,
        path,
        "It is a private environment with a {.code \"package:*\"} {.code name} attribute, which R's serialiser substitutes with the attached package on a worker.",
        "Remove the {.code name} attribute or capture its values in an ordinary environment or list."
      )
    }
    if (exists(".__NAMESPACE__.", envir = env, inherits = FALSE)) {
      .capture_refuse(
        state,
        path,
        "It is a private environment carrying {.code .__NAMESPACE__.}, which R's serialiser substitutes with a namespace on a worker.",
        "Capture its values in an ordinary environment or list without {.code .__NAMESPACE__.}"
      )
    }
  }
  copy <- new.env(parent = emptyenv())
  slot <- state$n_envs + 1L
  state$n_envs <- slot
  key <- as.character(slot)
  assign(addr, slot, envir = state$env_slots)
  assign(key, copy, envir = state$env_copies)
  assign(key, env, envir = state$env_originals)
  state$bound[[slot]] <- new.env(parent = emptyenv())
  if (identical(env, globalenv())) {
    parent.env(copy) <- baseenv()
    state$meta[slot] <- list(list("global"))
    return(list(copy = copy, slot = slot))
  }
  parent <- parent.env(env)
  if (.is_shared_env(parent)) {
    parent.env(copy) <- parent
    parent_stable <- .stable_shared_env(parent)
  } else {
    parent_path <- paste0(
      "parent.env(",
      if (nzchar(path)) path else "value",
      ")"
    )
    p <- .capture_crate(parent, state, parent_path)
    parent.env(copy) <- p$copy
    parent_stable <- list("env", p$slot)
  }
  attrs <- attributes(env)
  attr_stable <- list()
  for (nm in names(attrs)) {
    a <- .capture_value(
      attrs[[nm]],
      state,
      paste0("attr(environment, \"", nm, "\")")
    )
    attr(copy, nm) <- a$value
    attr_stable[[length(attr_stable) + 1L]] <- list(nm, a$stable)
  }
  if (isS4(env)) {
    copy <- asS4(copy)
    assign(key, copy, envir = state$env_copies)
  }
  env_locked <- environmentIsLocked(env)
  if (env_locked) {
    assign(key, TRUE, envir = state$locked_envs)
  }
  state$meta[slot] <- list(list(
    "copy",
    parent_stable,
    isS4(env),
    env_locked,
    attr_stable
  ))
  list(copy = copy, slot = slot)
}

# An environment reached as a value travels with all its bindings, and with
# all the bindings of its parents up to an environment that every R process
# has (a namespace, a package, base or the empty environment) or the global
# environment. An R6 object and the objects of most packages that hold state
# are environments with private parents.
.capture_env_value <- function(e, state, path) {
  if (.is_shared_env(e)) {
    return(.cap(e, .stable_shared_env(e)))
  }
  if (identical(e, globalenv())) {
    .capture_refuse(
      state,
      path,
      "It is the global environment, which a worker does not share.",
      "Capture the values that the function needs instead."
    )
  }
  entry <- .capture_crate(e, state, path)
  home <- e
  where <- path
  while (!.is_shared_env(home) && !identical(home, globalenv())) {
    crate <- .capture_crate(home, state, where)
    key <- as.character(crate$slot)
    if (!isTRUE(get0(key, envir = state$env_whole, inherits = FALSE))) {
      assign(key, TRUE, envir = state$env_whole)
      names <- .radix_sort(ls(home, all.names = TRUE, sorted = FALSE))
      for (name in names) {
        .capture_fill(crate, name, home, state, .capture_path(where, name))
      }
    }
    home <- parent.env(home)
    where <- paste0("parent.env(", if (nzchar(where)) where else "value", ")")
  }
  .cap(entry$copy, list("env", entry$slot))
}

# A formula's environment, with the bindings that the formula's names read.
.capture_formula_env <- function(x, env, state, path) {
  if (.is_shared_env(env)) {
    return(.cap(env, .stable_shared_env(env)))
  }
  for (name in .radix_sort(unique(.formula_names(x, env = env)))) {
    .capture_name(name, env, state, path)
  }
  crate <- .capture_crate(env, state, path)
  .cap(crate$copy, list("env", crate$slot))
}

# Copy the binding that `name` reads from `env`, as R looks it up, into
# the copy of the environment that holds it. A binding past the end of the
# copied chain (a package, or the search path above the global environment)
# goes to the last copy of the chain.
.capture_name <- function(name, env, state, path) {
  inside <- TRUE
  last <- NULL
  home <- env
  repeat {
    if (identical(home, emptyenv())) {
      # Not bound anywhere: a column name used through non-standard
      # evaluation, or an error that the function raises when it runs.
      return(invisible())
    }
    if (inside && .is_shared_env(home)) {
      inside <- FALSE
    }
    if (inside) {
      last <- home
    }
    if (exists(name, envir = home, inherits = FALSE)) {
      break
    }
    if (identical(home, globalenv())) {
      inside <- FALSE
    }
    home <- parent.env(home)
  }
  if (.is_base_env(home)) {
    return(invisible())
  }
  entry <- .capture_crate(if (inside) home else last, state, path)
  .capture_fill(entry, name, home, state, .capture_path(path, name))
}

.capture_fill <- function(entry, name, home, state, path) {
  key <- paste(entry$slot, name, sep = "\r")
  if (!is.null(state$filled[[key]])) {
    return(invisible())
  }
  state$filled[[key]] <- TRUE
  shared_home <- .is_shared_env(home) || .is_package_imports_env(home)
  value <- if (shared_home) {
    # Genuine namespaces, attached packages, and namespace imports bind lazily
    # loaded exports; reading forces them.
    get(name, envir = home, inherits = FALSE)
  } else {
    .capture_binding(name, home, state, path)
  }
  out <- .capture_value(value, state, path)
  assign(name, out$value, envir = entry$copy)
  assign(name, out$stable, envir = state$bound[[entry$slot]])
  if (!shared_home) {
    slot_key <- as.character(entry$slot)
    orig <- get(slot_key, envir = state$env_originals, inherits = FALSE)
    if (.same_object(home, orig) && bindingIsLocked(name, home)) {
      prev <- get0(slot_key, envir = state$locked_bindings, inherits = FALSE)
      assign(slot_key, c(prev, name), envir = state$locked_bindings)
    }
    assign(path, out$value, envir = state$bindings)
  }
  invisible()
}

# The value of a binding that capture copies, or a refusal.
.capture_binding <- function(name, env, state, path) {
  if (name == "..." || grepl("^[.][.][0-9]+$", name)) {
    .capture_refuse(
      state,
      path,
      "It is the `...` of a function, whose parts are promises.",
      "Collect them with {.code list(...)} and capture the list."
    )
  }
  if (bindingIsActive(name, env)) {
    .capture_refuse(
      state,
      path,
      "It is an active binding, which computes its value each time it is read.",
      "Assign its value to an ordinary variable and capture that."
    )
  }
  # A promise whose code is a value, as from `make(1)` or do.call(), gives
  # that value whatever happens before it is forced. A promise of a name or
  # a call can give another value later, or fail, so capture refuses it.
  code <- if (rlang::env_binding_are_lazy(env, name)) {
    do.call(substitute, list(as.name(name), env))
  }
  # do.call() and callr pass values as `quote(<value>)`, which reads nothing.
  quoted <- is.call(code) && .is_base_quote(code, name, env)
  if (is.language(code) && !quoted) {
    .capture_refuse(
      state,
      path,
      "It is a promise that is not forced yet, so it reads {.code {code}} when the callback first runs.",
      "Call {.code force({name})} in the function that makes the callback.",
      name = name,
      code = paste(deparse(code), collapse = " ")
    )
  }
  missing <- new.env(parent = emptyenv())
  value <- tryCatch(
    get(name, envir = env, inherits = FALSE),
    error = function(e) missing
  )
  if (identical(value, missing)) {
    .capture_refuse(
      state,
      path,
      "It is a missing argument.",
      "Give the argument a value in the function that makes the callback."
    )
  }
  value
}

# Whether the code of the unforced promise `name` in `env` is a call of
# base::quote(): `quote(<x>)` or `base::quote(<x>)`, with `quote` or `::`
# resolving statically to base's function in the promise's own environment.
# Active and lazy bindings are never evaluated.
.is_base_quote <- function(code, name, env) {
  raw <- as.list.default(.raw_container(code))
  if (length(raw) != 2L) {
    return(FALSE)
  }
  head <- .subset2(raw, 1L)
  qualified <- .is_qualified_base_quote(head)
  if (!identical(head, quote(quote)) && !qualified) {
    return(FALSE)
  }
  # enquo0() in the promise's frame returns the promise's environment
  # without forcing it and without tidy-eval injection (!! / !!!).
  quo <- rlang::eval_bare(as.call(list(rlang::enquo0, as.name(name))), env)
  penv <- rlang::quo_get_env(quo)
  fn <- if (qualified) "::" else "quote"
  .resolves_statically_to_base(fn, penv)
}

# Walk `env` to check whether function lookup for `fn` resolves to base's
# function without evaluating active bindings or forcing lazy promises.
.resolves_statically_to_base <- function(fn, env) {
  target <- get(fn, envir = baseenv(), inherits = FALSE)
  home <- env
  while (!identical(home, emptyenv())) {
    if (exists(fn, envir = home, inherits = FALSE)) {
      if (bindingIsActive(fn, home) || rlang::env_binding_are_lazy(home, fn)) {
        return(FALSE)
      }
      val <- get(fn, envir = home, inherits = FALSE)
      if (is.function(val)) {
        return(identical(val, target))
      }
    }
    home <- parent.env(home)
  }
  FALSE
}

.capture_check_size <- function(value, state, name) {
  total <- length(serialize(value, NULL))
  limit <- .capture_limit()
  if (total <= limit) {
    return(invisible())
  }
  bnames <- ls(state$bindings, all.names = TRUE, sorted = FALSE)
  biggest <- name
  max_size <- 0
  if (length(bnames)) {
    sizes <- vapply(
      bnames,
      function(k) {
        length(serialize(
          get(k, envir = state$bindings, inherits = FALSE),
          NULL
        ))
      },
      numeric(1)
    )
    i <- which.max(sizes)
    biggest <- bnames[[i]]
    max_size <- sizes[[i]]
  }
  label <- state$label
  headline <- if (length(bnames) && max_size > limit) {
    "{label} captures {.var {biggest}}, which is {prettyNum(max_size, big.mark = ',')} bytes when serialised."
  } else if (length(bnames)) {
    "{label} is {prettyNum(total, big.mark = ',')} bytes when serialised (largest captured binding: {.var {biggest}}, {prettyNum(max_size, big.mark = ',')} bytes)."
  } else if (nzchar(name)) {
    "{label} captures {.var {name}}, which is {prettyNum(total, big.mark = ',')} bytes when serialised."
  } else {
    "{label} is {prettyNum(total, big.mark = ',')} bytes when serialised."
  }
  cli::cli_abort(
    c(
      headline,
      i = "Each job sends captured values to its worker. The limit is {prettyNum(limit, big.mark = ',')} bytes.",
      i = "Read large inputs inside the function, or raise {.code options(bayesim.capture_limit = )}."
    ),
    call = NULL
  )
}

# The names that a closure reads from its environment, sorted.
.closure_names <- function(f) {
  globals <- suppressWarnings(codetools::findGlobals(f, merge = FALSE))
  names <- c(globals$functions, globals$variables, .free_reads(f))
  .radix_sort(unique(names))
}

.is_qualified_base_quote <- function(head) {
  if (!is.call(head)) {
    return(FALSE)
  }
  h <- as.list.default(.raw_container(head))
  length(h) == 3L &&
    identical(.subset2(h, 1L), quote(`::`)) &&
    identical(.subset2(h, 2L), quote(base)) &&
    identical(.subset2(h, 3L), quote(quote))
}

# Every name that an expression (a formula or a closure's formals/body) can
# read before it has surely assigned it. An assignment counts only where it
# surely runs before what follows: in a sequence, in both branches of an
# `if`, or as a loop variable.
.expr_reads <- function(expr, fl = NULL, env = NULL) {
  acc <- new.env(parent = emptyenv())
  acc$reads <- character()
  read <- function(name, assigned) {
    if (nzchar(name) && !(name %in% assigned)) {
      acc$reads <- c(acc$reads, name)
    }
  }
  is_base_op <- function(op, assigned) {
    !(op %in% assigned) &&
      (is.null(env) || .resolves_statically_to_base(op, env))
  }
  empty <- function(x) is.symbol(x) && !nzchar(as.character(x))
  each <- function(parts, assigned) {
    for (i in seq_along(parts)) {
      if (!empty(.subset2(parts, i))) walk(.subset2(parts, i), assigned)
    }
  }
  # The variable that a replacement such as `names(x$a) <- v` changes.
  target_var <- function(x) {
    while (is.call(x)) {
      x <- x[[2L]]
    }
    if (is.symbol(x) || is.character(x)) as.character(x)
  }
  formals_of <- function(fl, assigned) {
    if (is.null(fl)) {
      return(assigned)
    }
    raw_fl <- as.list.default(.raw_container(fl))
    inner <- union(assigned, names(raw_fl))
    for (i in seq_along(raw_fl)) {
      if (!empty(.subset2(raw_fl, i))) walk(.subset2(raw_fl, i), inner)
    }
    inner
  }
  walk <- function(x, assigned) {
    if (is.symbol(x)) {
      read(as.character(x), assigned)
      return(assigned)
    }
    if (!is.call(x)) {
      return(assigned)
    }
    raw <- as.list.default(.raw_container(x))
    head <- .subset2(raw, 1L)
    fn <- if (is.symbol(head)) as.character(head) else ""
    parts <- raw[-1L]
    if (fn %in% c("<-", "=") && length(parts) == 2L) {
      read(fn, assigned)
      assigned <- walk(.subset2(parts, 2L), assigned)
      target <- .subset2(parts, 1L)
      if (is.call(target)) {
        # A replacement reads the variable and the other arguments.
        walk(target, assigned)
      }
      var <- target_var(target)
      return(if (is.null(var)) assigned else union(assigned, var))
    }
    if (fn == "<<-" && length(parts) == 2L) {
      read(fn, assigned)
      walk(.subset2(parts, 2L), assigned)
      walk(.subset2(parts, 1L), character())
      return(assigned)
    }
    if (fn %in% c("{", "(")) {
      read(fn, assigned)
      for (i in seq_along(parts)) {
        if (!empty(.subset2(parts, i))) {
          assigned <- walk(.subset2(parts, i), assigned)
        }
      }
      return(assigned)
    }
    if (fn == "if") {
      read(fn, assigned)
      assigned <- walk(.subset2(parts, 1L), assigned)
      yes <- walk(.subset2(parts, 2L), assigned)
      no <- if (length(parts) > 2L) {
        walk(.subset2(parts, 3L), assigned)
      } else {
        assigned
      }
      return(intersect(yes, no))
    }
    if (fn == "for") {
      read(fn, assigned)
      var <- as.character(.subset2(parts, 1L))
      assigned <- walk(.subset2(parts, 2L), assigned)
      walk(.subset2(parts, 3L), union(assigned, var))
      return(union(assigned, var))
    }
    if (fn == "function") {
      read(fn, assigned)
      inner <- formals_of(.subset2(parts, 1L), assigned)
      walk(.subset2(parts, 2L), inner)
      return(assigned)
    }
    if (fn == "quote" && is_base_op("quote", assigned)) {
      read(fn, assigned)
      return(assigned)
    }
    if (.is_qualified_base_quote(head) && is_base_op("::", assigned)) {
      read("::", assigned)
      return(assigned)
    }
    # The name after `$` or `@` is a field, and both sides of `::` and
    # `:::` name a package and an export: none of them is a variable when
    # the operator resolves to base.
    if (
      fn %in% c("$", "@") && length(parts) == 2L && is_base_op(fn, assigned)
    ) {
      read(fn, assigned)
      walk(.subset2(parts, 1L), assigned)
      return(assigned)
    }
    if (fn %in% c("::", ":::") && is_base_op(fn, assigned)) {
      read(fn, assigned)
      return(assigned)
    }
    if (!is.symbol(head)) {
      walk(head, assigned)
    } else {
      read(fn, assigned)
    }
    # Arguments are promises: an assignment in one may never run.
    each(parts, assigned)
    assigned
  }
  assigned <- formals_of(fl, character())
  walk(expr, assigned)
  unique(acc$reads)
}

.free_reads <- function(f) {
  .expr_reads(body(f), fl = formals(f), env = environment(f))
}

.formula_names <- function(x, env = environment(x)) {
  .expr_reads(x, env = env)
}

# Whether the code of `f` (its defaults or its body) uses `...` or `..1`
# where no function of its own declares `...`. Uses the same syntax
# exclusions as .expr_reads() (`$`/`@`, `::`/`:::`, `quote()`, arg/formal names).
.uses_free_dots <- function(f) {
  env <- environment(f)
  is_base_op <- function(op) {
    !is.environment(env) || .resolves_statically_to_base(op, env)
  }
  dots <- function(x) {
    name <- as.character(x)
    name == "..." || grepl("^[.][.][0-9]+$", name)
  }
  empty <- function(x) is.symbol(x) && !nzchar(as.character(x))
  walk_formals <- function(fl, declared) {
    if (is.null(fl)) {
      return(FALSE)
    }
    raw_fl <- as.list.default(.raw_container(fl))
    for (i in seq_along(raw_fl)) {
      if (!empty(.subset2(raw_fl, i)) && walk(.subset2(raw_fl, i), declared)) {
        return(TRUE)
      }
    }
    FALSE
  }
  walk <- function(x, declared) {
    if (is.symbol(x)) {
      return(!declared && dots(x))
    }
    if (!is.call(x) && !is.pairlist(x)) {
      return(FALSE)
    }
    raw <- as.list.default(.raw_container(x))
    if (is.call(x)) {
      head <- .subset2(raw, 1L)
      fn <- if (is.symbol(head)) as.character(head) else ""
      parts <- raw[-1L]
      if (
        (fn == "quote" && is_base_op("quote")) ||
          (.is_qualified_base_quote(head) && is_base_op("::")) ||
          (fn %in% c("::", ":::") && is_base_op(fn))
      ) {
        return(FALSE)
      }
      if (fn %in% c("$", "@") && length(parts) == 2L && is_base_op(fn)) {
        return(
          !empty(.subset2(parts, 1L)) && walk(.subset2(parts, 1L), declared)
        )
      }
      if (fn == "function" && length(parts) >= 2L) {
        fl <- .subset2(parts, 1L)
        fl_names <- if (!is.null(fl)) names(as.list.default(.raw_container(fl)))
        inner_declared <- declared || ("..." %in% fl_names)
        return(
          walk_formals(fl, inner_declared) ||
            walk(.subset2(parts, 2L), inner_declared)
        )
      }
    }
    for (i in seq_along(raw)) {
      if (!empty(.subset2(raw, i)) && walk(.subset2(raw, i), declared)) {
        return(TRUE)
      }
    }
    FALSE
  }
  fl <- formals(f)
  fl_names <- if (!is.null(fl)) names(as.list.default(.raw_container(fl)))
  declared <- "..." %in% fl_names
  walk_formals(fl, declared) || walk(body(f), declared)
}

.find_binding <- function(name, env) {
  while (!identical(env, emptyenv())) {
    if (exists(name, envir = env, inherits = FALSE)) {
      return(env)
    }
    env <- parent.env(env)
  }
  NULL
}

.is_base_env <- function(env) {
  identical(env, baseenv()) || identical(env, .BaseNamespaceEnv)
}

# Loaded namespaces, attached package environments, base and the empty
# environment are available on workers by reference and are never copied.
.is_shared_env <- function(env) {
  if (.is_base_env(env) || identical(env, emptyenv())) {
    return(TRUE)
  }
  if (isNamespace(env)) {
    nm <- getNamespaceName(env)
    return(
      is.character(nm) &&
        length(nm) == 1L &&
        nm %in% loadedNamespaces() &&
        identical(
          get0(".__NAMESPACE__.", envir = env, inherits = FALSE),
          get0(".__NAMESPACE__.", envir = asNamespace(nm), inherits = FALSE)
        )
    )
  }
  nm <- environmentName(env)
  startsWith(nm, "package:") &&
    nm %in% search() &&
    identical(env, as.environment(nm)) &&
    sub("^package:", "", nm) %in% loadedNamespaces()
}

.env_label <- function(env) {
  if (isNamespace(env)) getNamespaceName(env) else environmentName(env)
}

# Identity ---------------------------------------------------------------------
#
# The identity of a captured value is a digest of the stable form that the
# capture walk builds next to the transport form (see .capture_value()). It
# digests the same in every session:
#
# * Atomic values, lists, expressions, calls and pairlists carry their
#   type, their S4 bit, their names, their parts in order (missing entries
#   included) and their attributes in order. A formula's environment counts
#   in its place among the attributes.
# * A closure counts by its formals and body, its environment, the packages
#   its body names with `::`, and its attributes.
# * A package function counts by package, version and name. Its body does
#   not count, because the version names it.
# * A primitive counts by name.
# * A copied environment counts by its place in the walk. The identity
#   holds, for each place, the bindings that the copy holds, in radix order
#   of their names, its parent and its attributes. Namespaces and package
#   environments count by name and version.
# * A closure that the walk has already entered counts by its place, so
#   cycles end.
#
# Every order that feeds a digest is a radix order, which does not depend on
# the locale.

# An environment that every R process has, by name and version.
.stable_shared_env <- function(e) {
  list("environment", .env_label(e), .package_version(.env_package(e)))
}

.primitive_name <- function(f) {
  sub('^\\.Primitive\\("(.*)"\\)$', "\\1", deparse(f)[[1L]])
}

.env_package <- function(env) {
  if (.is_base_env(env)) {
    return("base")
  }
  sub("^(package|imports):", "", .env_label(env))
}

# The name under which a namespace holds `f`, or NULL.
.namespace_name <- function(f, env) {
  if (!isNamespace(env)) {
    return(NULL)
  }
  for (name in .radix_sort(ls(env, all.names = TRUE, sorted = FALSE))) {
    if (
      !bindingIsActive(name, env) &&
        identical(get(name, envir = env, inherits = FALSE), f)
    ) {
      return(name)
    }
  }
  NULL
}

# Package names that an expression uses with `::` or `:::`.
.qualified_packages <- function(expr) {
  type <- typeof(expr)
  if (type != "language" && type != "pairlist") {
    return(character())
  }
  parts <- as.list.default(.raw_container(expr))
  out <- character()
  if (
    type == "language" &&
      length(parts) == 3L &&
      (identical(.subset2(parts, 1L), quote(`::`)) ||
        identical(.subset2(parts, 1L), quote(`:::`)))
  ) {
    pkg <- .subset2(parts, 2L)
    if (is.symbol(pkg) || is.character(pkg)) {
      out <- as.character(pkg)
    }
  }
  # Index the parts: a part can be the empty symbol of a missing argument,
  # which cannot be bound to a loop variable and used.
  for (i in seq_along(parts)) {
    if (typeof(.subset2(parts, i)) %in% c("language", "pairlist")) {
      out <- c(out, .qualified_packages(.subset2(parts, i)))
    }
  }
  out
}

# The installed version of a package, or "" when it is not installed. The
# result is kept for the life of the process.
.package_versions <- new.env(parent = emptyenv())
.package_version <- function(pkg) {
  if (is.null(.package_versions[[pkg]])) {
    .package_versions[[pkg]] <- tryCatch(
      as.character(utils::packageVersion(pkg)),
      error = function(e) ""
    )
  }
  .package_versions[[pkg]]
}

# Study capture ------------------------------------------------------------------

# Capture every callback, setting and condition of a study once, and compute
# the identities that keys are built from. The result is what workers
# receive.
.sg_capture <- function(study) {
  label <- function(...) paste0(...)
  gen <- .capture_function(study$generate, "The generator")
  prep <- if (!is.null(study$prepare)) {
    .capture_function(study$prepare, "The prepare function")
  }
  methods <- lapply(names(study$methods), function(id) {
    m <- study$methods[[id]]
    fit <- .capture_function(m$fit, label("Method \"", id, "\" (fit)"))
    extract <- lapply(names(m$extract), function(nm) {
      .capture_function(
        m$extract[[nm]],
        label("Method \"", id, "\" (extractor \"", nm, "\")")
      )
    })
    names(extract) <- names(m$extract)
    settings <- .capture(m$settings, label("Method \"", id, "\""), "settings")
    list(
      fit = fit$fn,
      extract = lapply(extract, `[[`, "fn"),
      settings = settings$value,
      fit_id = .digest(list(fit$id, settings$id, m$version)),
      extract_id = .digest(list(
        lapply(extract, `[[`, "id")[.radix_sort(names(extract))],
        m$version
      ))
    )
  })
  names(methods) <- names(study$methods)
  measures <- lapply(names(study$measures), function(nm) {
    x <- study$measures[[nm]]
    f <- .capture_function(x$compute, label("Measurement \"", nm, "\""))
    list(
      compute = f$fn,
      needs = x$needs,
      summary = x$summary %||% "mean",
      # A callback receives its artifacts in the order of `needs`, so the
      # order is part of the identity.
      id = .digest(list(f$id, x$needs, x$version))
    )
  })
  names(measures) <- names(study$measures)
  comparisons <- lapply(names(study$comparisons), function(nm) {
    x <- study$comparisons[[nm]]
    f <- .capture_function(x$compute, label("Comparison \"", nm, "\""))
    list(
      compute = f$fn,
      by = x$by,
      needs = x$needs,
      id = .digest(list(f$id, x$by, x$needs, x$version))
    )
  })
  names(comparisons) <- names(study$comparisons)
  conditions <- study$conditions
  rows <- lapply(seq_len(nrow(conditions)), function(i) {
    .capture(
      as.list(conditions[i, , drop = FALSE]),
      label("Condition \"", conditions$condition_id[[i]], "\"")
    )
  })
  list(
    name = study$name,
    generate = gen$fn,
    prepare = prep$fn,
    generate_id = .digest(list(gen$id, study$version)),
    prepare_id = .digest(list(prep$id, study$version)),
    methods = methods,
    measures = measures,
    comparisons = comparisons,
    conditions = lapply(rows, `[[`, "value"),
    condition_keys = vapply(rows, `[[`, "", "id"),
    retention = study$retention,
    compress = study$compress %||% "gzip",
    required = .sg_required(study)
  )
}
