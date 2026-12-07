# Parallel evaluation of independent tasks (the start search and the
# bootstrap replicates), controlled by lcsur_control(cores = ).
#
# Every random input of a task is drawn before the tasks are handed out
# (each start and each replicate has its own seed), and a task draws no
# random numbers of its own outside .fsur_with_seed(). So the results do
# not depend on the number of cores, and the caller's random number stream
# is left unchanged.
#
# Unix-alikes fork the R session (parallel::mclapply). Windows starts a
# socket (PSOCK) cluster once per call of the search or the bootstrap; its
# workers load flexSUR, the development version when the package was
# loaded by pkgload::load_all().

# Open a pool of at most `cores` workers for `n` tasks. Returns NULL when
# the tasks run sequentially (one core, or a single task).
.fsur_pool_open <- function(cores, n) {
  avail <- parallel::detectCores()
  if (is.na(avail)) avail <- 1L
  cores <- min(as.integer(cores), as.integer(n), avail)
  if (cores <= 1L) return(NULL)
  if (.Platform$OS.type == "unix") return(list(cores = cores, cl = NULL))
  cl <- parallel::makePSOCKcluster(cores)
  ok <- tryCatch({
    parallel::clusterCall(cl, .fsur_worker_init(), .fsur_dev_path())
    TRUE
  }, error = function(e) e)
  if (!isTRUE(ok)) {
    parallel::stopCluster(cl)
    stop("The parallel workers could not load flexSUR (",
         conditionMessage(ok), "). Use lcsur_control(cores = 1).",
         call. = FALSE)
  }
  list(cores = cores, cl = cl)
}

.fsur_pool_close <- function(pool) {
  if (!is.null(pool$cl)) parallel::stopCluster(pool$cl)
  invisible(NULL)
}

# The source directory of a development version loaded by
# pkgload::load_all(), or NULL for an installed package.
.fsur_dev_path <- function() {
  ns <- asNamespace("flexSUR")
  if (!exists(".__DEVTOOLS__", envir = ns, inherits = FALSE)) return(NULL)
  path <- getNamespaceInfo(ns, "path")
  if (file.exists(file.path(path, "DESCRIPTION"))) path
}

# The function that each socket worker runs first. Its environment is the
# global environment, so it is sent without the flexSUR namespace (which
# the worker has yet to load).
.fsur_worker_init <- function() {
  f <- function(path) {
    if (is.null(path)) {
      loadNamespace("flexSUR")
    } else {
      # Only reached when the parent loaded flexSUR with pkgload, so
      # pkgload is installed (it is not a dependency of flexSUR)
      load_all <- getExportedValue("pkgload", "load_all")
      load_all(path, export_all = FALSE, helpers = FALSE, quiet = TRUE)
    }
    NULL
  }
  environment(f) <- globalenv()
  f
}

# lapply(X, FUN, ...) on the pool's workers (sequentially without a pool).
# FUN must not draw random numbers except inside .fsur_with_seed(). An
# error in a task stops with that task's message.
.fsur_lapply <- function(X, FUN, ..., pool = NULL) {
  if (is.null(pool)) return(lapply(X, FUN, ...))
  old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (is.null(old)) {
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv())
  } else assign(".Random.seed", old, envir = globalenv()))
  if (is.null(pool$cl)) {
    out <- parallel::mclapply(X, FUN, ..., mc.cores = pool$cores,
                              mc.preschedule = FALSE)
    bad <- vapply(out, function(r) inherits(r, "try-error") || is.null(r),
                  logical(1))
    if (any(bad)) {
      r <- out[[which(bad)[1L]]]
      msg <- if (inherits(r, "try-error"))
        conditionMessage(attr(r, "condition")) else
          "a worker process ended without a result"
      stop("A parallel task failed: ", msg, call. = FALSE)
    }
    return(out)
  }
  parallel::parLapplyLB(pool$cl, X, FUN, ...)
}
