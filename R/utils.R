# Small internal helpers: RNG scope, log-sum-exp, triangular packing and
# argument checks.

`%||%` <- function(a, b) if (is.null(a)) b else a

# Evaluate `expr` with a fixed seed without changing the caller's
# random-number stream (adapted from flexCountReg's .fcr_with_seed(), MIT).
.fsur_with_seed <- function(seed, expr) {
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv()))
  set.seed(seed)
  expr
}

# A master seed: the user's `seed`, or (when NULL) one drawn from the
# current stream, which is then restored so the caller's stream is left as
# it was (CLAUDE.md rule 7).
.fsur_master_seed <- function(seed) {
  if (!is.null(seed)) {
    if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) ||
        seed != round(seed)) {
      stop("`seed` must be NULL or a single whole number.", call. = FALSE)
    }
    return(as.integer(seed))
  }
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv()))
  sample.int(.Machine$integer.max, 1L)
}

# Seeds derived deterministically from a master seed (one per purpose).
.fsur_child_seeds <- function(seed, n) {
  .fsur_with_seed(seed, sample.int(.Machine$integer.max, n))
}

# Row-wise log-sum-exp of a matrix.
.fsur_lse_rows <- function(A) {
  if (ncol(A) == 1L) return(A[, 1L])
  m <- apply(A, 1L, max)
  m[!is.finite(m)] <- 0
  m + log(rowSums(exp(A - m)))
}

# Positions of the lower triangle (diagonal included) of an M x M matrix,
# packed by column: (1,1), (2,1), ..., (M,1), (2,2), ...
.fsur_vech_index <- function(M) {
  idx <- which(lower.tri(diag(M), diag = TRUE), arr.ind = TRUE)
  idx <- idx[order(idx[, "col"], idx[, "row"]), , drop = FALSE]
  colnames(idx) <- c("row", "col")
  idx
}

.fsur_whole <- function(v, nm, lo = 0) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < lo ||
      v != round(v)) {
    stop("`", nm, "` must be a single whole number of at least ", lo, ".",
         call. = FALSE)
  }
  as.integer(v)
}

.fsur_pos <- function(v, nm, hi = Inf) {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v <= 0 ||
      v >= hi) {
    stop("`", nm, "` must be a single positive number",
         if (is.finite(hi)) paste0(" below ", hi), ".", call. = FALSE)
  }
  as.numeric(v)
}

.fsur_flag <- function(v, nm) {
  if (!is.logical(v) || length(v) != 1L || is.na(v)) {
    stop("`", nm, "` must be TRUE or FALSE.", call. = FALSE)
  }
  v
}

# Symmetric part of a square matrix.
.fsur_sym <- function(A) (A + t(A)) / 2

# Use the R reference implementations of the compiled kernels
# (src/kernels.cpp)? Internal option flexSUR.reference_r, for tests that
# compare the two; FALSE by default.
.fsur_use_r <- function() isTRUE(getOption("flexSUR.reference_r"))
