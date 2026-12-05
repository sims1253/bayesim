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
.invoke <- function(stream, fn, ...) {
  seed <- .stream_seed(stream)
  args <- .isolate(list(...))
  if ("context" %in% names(args)) {
    args$context$seed <- seed[[1L]]
  }
  .with_stream(seed, do.call(fn, args, quote = TRUE))
}

# Copies of the arguments of one call. An argument without a reference
# object is duplicated in memory, which is fast and keeps compact row names.
# The arguments that hold a reference object are copied together, as one
# graph, so that an environment that two of them share is shared by their
# copies too.
.isolate <- function(args) {
  refs <- vapply(args, .holds_reference, logical(1))
  if (any(refs)) {
    args[refs] <- .copy_graph(args[refs])
  }
  for (i in which(!refs)) {
    if (!is.null(args[[i]])) {
      args[[i]] <- .copy_plain(args[[i]])
    }
  }
  args
}

.copy_graph <- function(x) unserialize(serialize(x, NULL))

.copy_plain <- function(x) rlang::duplicate(x, shallow = FALSE)

# Types whose values hold no reference object in themselves. Their
# attributes are checked separately.
.plain_types <- c(
  "NULL", "logical", "integer", "double", "complex", "character", "raw",
  "symbol", "builtin", "special"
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
    parts <- if (type %in% c("list", "expression")) raw else as.list.default(raw)
    for (i in seq_along(parts)) {
      # A missing argument is a symbol, and symbols are plain.
      if (!is.symbol(.subset2(parts, i)) && .holds_reference(.subset2(parts, i))) {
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
