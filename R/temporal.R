# Time-varying effects (temporal instability): the tv() formula term, its
# bases, and the summaries temporal_effects() and temporal_tests().
#
# Adapted from flexCountReg's R/temporal.R (MIT license, by the same
# author): tv(), its bases, makepredictcall(), the column renaming, the
# rewrite of tv(basis = "smooth") to s(time, by = x) and the period
# effects and tests. Here the coefficients are those of each class and
# equation, and of the membership logit.
#
# tv(x, time) returns a matrix of basis columns, one per basis function, so
# it works in every formula that goes through model.frame() and
# model.matrix(). Its makepredictcall() method stores the periods of the
# estimation data in the terms' "predvars", so designs on new data use the
# same columns. .fsur_tv_finish() then makes the column names readable:
# "tv(x1, time = year)year2011" becomes "x1:year2011". The settings
# (.fsur_tv_settings()) rewrite tv(x, time, basis = "smooth") as the
# varying-coefficient smooth s(time, by = x) and give each formula with
# tv() terms an environment in which `tv` is this package's function (so
# the formulas work when flexSUR is not attached, or when another package's
# tv() masks it).

#' Time-varying effects in model formulas
#'
#' `tv()` lets the effect of a variable change over time (temporal
#' instability). Used in a formula of [lcsur()] or [mixsur()],
#' `tv(x, time = year)` replaces the single coefficient of `x` by one
#' effect for each value of `year`, parameterized by a basis chosen for the
#' question being asked. It can be used in the equation formulas, in
#' `class_formula` and in the membership formula, and `tv(1, time = year)`
#' gives a time-varying intercept.
#'
#' @param x the numeric variable whose effect varies, or `1` for the
#'   intercept.
#' @param time the time variable (numeric, such as a year, or a factor).
#'   Its distinct values in the estimation data define the periods, in
#'   increasing order (factor level order for a factor).
#' @param basis how the period effects \eqn{\beta_t} are parameterized:
#'   \describe{
#'   \item{`"step"` (default)}{the effect in the first period and the change
#'     at each later period: \eqn{\beta_t = \beta_1 + \sum_{k=2}^t
#'     \Delta_k}. A zero change \eqn{\Delta_k} means equal effects in
#'     periods \eqn{k-1} and \eqn{k}. Columns `x:time<first>` and
#'     `x:time_step<k>`.}
#'   \item{`"level"`}{a separate effect for each period (columns
#'     `x:time<t>`). A zero coefficient means no effect in that period.}
#'   \item{`"hinge"`}{the cumulative "spline indicators" of
#'     \insertCite{shabab2026;textual}{flexSUR}: \eqn{\beta_t = \sum_k
#'     \max(t - k + 1, 0)\,\delta_k}, with \eqn{t} the period's position (1,
#'     2, ...). A zero \eqn{\delta_k} means that the trend of the earlier
#'     periods continues at period \eqn{k}, not that the effect stays the
#'     same: dropping \eqn{\delta_2} imposes \eqn{\beta_2 = 2\beta_1}.
#'     Columns `x:time_hinge<k>`.}
#'   \item{`"smooth"`}{a penalized spline in time, \eqn{\beta(t)}, the
#'     varying-coefficient smooth `s(time, by = x)` of mgcv, so the data
#'     choose between a constant, a linear trend and a flexible path.
#'     `time` must be numeric. Arguments in `...` (such as `k` and `bs`)
#'     are passed to [mgcv::s()]; `k` defaults to the number of periods, at
#'     most 10. Available in the equation formulas and `class_formula`
#'     only (smooth terms are not available in the membership formula).}
#'   }
#'   The step, level and hinge bases give the same fit (the same
#'   log-likelihood) and the same period effects; they differ in what the
#'   individual coefficients and their tests mean.
#' @param levels the periods. Set from the estimation data; give it only to
#'   fix the periods in advance.
#' @param new_time what to do at prediction for a time value that was not in
#'   the estimation data: `"error"` (default), or `"nearest"` to use the
#'   effect of the nearest period (numeric time only), for example the last
#'   period's effect for a later year.
#' @param ... arguments passed to [mgcv::s()] with `basis = "smooth"`.
#'
#' @details
#' With an intercept in the formula, `tv(1, time = year)` leaves out its
#' first column: the intercept is the first period's level, and the
#' remaining columns are the changes (`"step"`), the differences from the
#' first period (`"level"`) or the hinge terms from the second period
#' (`"hinge"`). A variable should appear either alone or in `tv()`, not
#' both.
#'
#' In a panel (`group_var`), the whole unit belongs to one class, so a
#' `tv()` term in the membership formula needs a time variable that is
#' constant within each unit (such as the year a unit entered the sample).
#'
#' The coefficients are named like the other columns, as
#' `Component1:y1:x1:year2011` or `Membership:Component1:x1:year_step2012`.
#' Use [temporal_effects()] for the effect in each period with its standard
#' error, and [temporal_tests()] to test whether and when the effects
#' change.
#'
#' @returns A numeric matrix with one column per basis function (it is meant
#'   to be used inside a model formula).
#'
#' @references
#' \insertAllCited{}
#'
#' @seealso [temporal_effects()], [temporal_tests()], [lcsur()]
#' @examples
#' d <- data.frame(year = rep(2019:2021, each = 4), x = c(1:12) / 4)
#' tv(d$x, time = d$year)
#' tv(1, time = d$year, basis = "level")
#' \donttest{
#' set.seed(1)
#' n <- 300
#' d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
#'                 x2 = rnorm(n))
#' b <- c(`2019` = 0.5, `2020` = 1, `2021` = 1.5)[as.character(d$year)]
#' e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
#' d$y1 <- 1 + b * d$x1 + e[, 1]
#' d$y2 <- -1 + 0.5 * d$x2 + e[, 2]
#' fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
#' temporal_effects(fit)
#' temporal_tests(fit)
#' }
#' @export
tv <- function(x, time, basis = c("step", "level", "hinge", "smooth"),
               levels = NULL, new_time = c("error", "nearest"), ...) {
  basis <- match.arg(basis)
  new_time <- match.arg(new_time)
  if (basis == "smooth") {
    stop("tv(basis = \"smooth\") can only be used in a formula of lcsur() ",
         "or mixsur(), where it becomes s(time, by = x).", call. = FALSE)
  }
  tname <- paste(deparse(substitute(time)), collapse = "")
  if (!is.numeric(x) && !is.logical(x)) {
    stop("tv(): `x` must be numeric (make separate columns for the levels ",
         "of a factor).", call. = FALSE)
  }
  x <- as.numeric(x)
  if (length(x) == 1L) x <- rep(x, length(time))
  if (length(x) != length(time)) {
    stop("tv(): `x` and `time` have different lengths.", call. = FALSE)
  }
  if (is.null(levels)) {
    levels <- if (is.factor(time)) {
      base::levels(droplevels(time))
    } else {
      sort(unique(time[!is.na(time)]))
    }
  }
  if (length(levels) < 2L) {
    stop("tv(): `time` has fewer than two distinct values.", call. = FALSE)
  }
  pos <- .fsur_tv_position(time, levels, new_time)
  spec <- .fsur_tv_spec(levels, basis, tname)
  out <- spec$B[pos, , drop = FALSE] * x
  dimnames(out) <- list(NULL, spec$names)
  structure(out, class = c("fsur_tv", "matrix", "array"), levels = levels,
            basis = basis)
}

# Positions of time values among the periods; NA time gives NA.
.fsur_tv_position <- function(time, levels, new_time = "error") {
  num <- is.numeric(levels)
  pos <- if (num) {
    match(as.numeric(time), levels)
  } else {
    match(as.character(time), as.character(levels))
  }
  bad <- is.na(pos) & !is.na(time)
  if (any(bad)) {
    if (new_time == "nearest" && num) {
      tb <- as.numeric(time[bad])
      pos[bad] <- vapply(tb, function(t) which.min(abs(levels - t)),
                         integer(1))
    } else {
      stop("tv(): time value(s) not in the estimation data: ",
           toString(utils::head(unique(time[bad]), 5)),
           if (num) paste0(". Use tv(..., new_time = \"nearest\") to use ",
                           "the nearest period's effect"), ".",
           call. = FALSE)
    }
  }
  pos
}

# Basis matrix (periods x columns) and column names of a basis.
.fsur_tv_spec <- function(levels, basis, tname) {
  nt <- length(levels)
  lab <- as.character(levels)
  t <- seq_len(nt)
  switch(basis,
    step = list(B = outer(t, t, `>=`) * 1,
                names = c(paste0(tname, lab[1L]),
                          paste0(tname, "_step", lab[-1L]))),
    level = list(B = diag(nt), names = paste0(tname, lab)),
    hinge = list(B = pmax(outer(t, t, function(a, b) a - b + 1), 0),
                 names = paste0(tname, "_hinge", lab)))
}

#' @importFrom stats makepredictcall
#' @exportS3Method stats::makepredictcall
makepredictcall.fsur_tv <- function(var, call) {
  if (!.fsur_is_tv(call)) return(NextMethod())
  # The periods and the basis as values, so the designs on new data do not
  # depend on variables that may have changed since the fit
  call$levels <- attr(var, "levels")
  call$basis <- attr(var, "basis")
  call
}

# Is an expression a call to tv() (or pkg::tv())?
.fsur_is_tv <- function(e) {
  if (!is.call(e)) return(FALSE)
  fn <- e[[1L]]
  if (is.name(fn)) return(identical(as.character(fn), "tv"))
  is.call(fn) && length(fn) == 3L &&
    as.character(fn[[1L]]) %in% c("::", ":::") &&
    identical(as.character(fn[[3L]]), "tv")
}

# tv() call with its arguments matched by name.
.fsur_tv_match <- function(e) {
  e[[1L]] <- quote(tv)
  match.call(tv, e, expand.dots = TRUE)
}

# The basis of a matched tv() call, its argument evaluated in `env` (the
# formula's environment).
.fsur_tv_basis_of <- function(mc, env = globalenv()) {
  b <- mc$basis
  if (is.null(b)) return("step")
  b <- eval(b, env)
  if (!is.character(b) || length(b) < 1L ||
      !b[1L] %in% c("step", "level", "hinge", "smooth")) {
    stop("tv(): `basis` must be \"step\", \"level\", \"hinge\" or ",
         "\"smooth\".", call. = FALSE)
  }
  b[1L]
}

# Is `e` the literal constant 1 (the intercept)?
.fsur_tv_is_one <- function(e) is.numeric(e) && length(e) == 1L && e == 1

.fsur_deparse <- function(e) {
  paste(deparse(e, width.cutoff = 500L), collapse = " ")
}

# Does an expression (a formula) contain a tv() call? With `smooth = TRUE`,
# a tv(basis = "smooth") call.
.fsur_has_tv <- function(f, smooth = FALSE) {
  if (!inherits(f, "formula")) return(FALSE)
  env <- environment(f)
  walk <- function(e) {
    if (!is.call(e)) return(FALSE)
    if (.fsur_is_tv(e)) {
      return(!smooth ||
               identical(.fsur_tv_basis_of(.fsur_tv_match(e), env),
                         "smooth"))
    }
    any(vapply(as.list(e)[-1L], walk, logical(1)))
  }
  walk(f)
}

# Rename the columns of tv() terms in a model matrix and drop the first
# column of tv(1, ...) when the design has an intercept.
.fsur_tv_finish <- function(X, tt) {
  vars <- as.list(attr(tt, "variables"))[-1L]
  is_tv <- vapply(vars, .fsur_is_tv, logical(1))
  if (!any(is_tv) || !ncol(X)) return(X)
  asg <- attr(X, "assign")
  ctr <- attr(X, "contrasts")
  labs <- attr(tt, "term.labels")
  cn <- colnames(X)
  drop <- integer(0)
  for (v in vars[is_tv]) {
    lab <- .fsur_deparse(v)
    mc <- .fsur_tv_match(v)
    one <- .fsur_tv_is_one(mc$x)
    pre <- if (one) "(Intercept):" else paste0(.fsur_deparse(mc$x), ":")
    hit <- startsWith(cn, lab)
    cn[hit] <- paste0(pre, substring(cn[hit], nchar(lab) + 1L))
    if (one && "(Intercept)" %in% colnames(X)) {
      ti <- match(lab, labs)
      if (!is.na(ti)) drop <- c(drop, which(asg == ti)[1L])
    }
  }
  colnames(X) <- cn
  if (length(drop)) {
    X <- X[, -drop, drop = FALSE]
    attr(X, "assign") <- asg[-drop]
    attr(X, "contrasts") <- ctr
  }
  X
}

# Rewrite tv(x, time, basis = "smooth", ...) as s(time, by = x, ...)
# (s(time, ...) for x = 1). `k` defaults to the number of distinct time
# values in `data`, at most 10.
.fsur_tv_smooth_rewrite <- function(f, data) {
  walk <- function(e) {
    if (!is.call(e)) return(e)
    if (.fsur_is_tv(e)) {
      mc <- .fsur_tv_match(e)
      if (!identical(.fsur_tv_basis_of(mc, environment(f)), "smooth")) {
        return(e)
      }
      args <- as.list(mc)[-1L]
      extra <- args[setdiff(names(args),
                            c("x", "time", "basis", "levels", "new_time"))]
      if (is.null(extra$k)) {
        tvals <- eval(mc$time, data, environment(f))
        extra$k <- min(10L, length(unique(tvals[!is.na(tvals)])))
      }
      s_args <- c(list(mc$time),
                  if (!.fsur_tv_is_one(mc$x)) list(by = mc$x), extra)
      return(as.call(c(list(quote(s)), s_args)))
    }
    for (i in seq_along(e)[-1L]) {
      if (!is.null(e[[i]])) e[[i]] <- walk(e[[i]])
    }
    e
  }
  out <- walk(f)
  attributes(out) <- attributes(f)
  out
}

# Key of a smooth by its variable and `by` variable ("NA": none, as mgcv
# records it).
.fsur_tv_smooth_key <- function(term, by = NULL) {
  paste(term, if (is.null(by) || identical(by, "NA")) "" else by,
        sep = "|")
}

# Keys of the tv(basis = "smooth") terms of a formula (before the rewrite
# to s(time, by = x)). Checks that `time` is numeric and `x` numeric or
# logical in `data`.
.fsur_tv_smooth_keys <- function(f, data) {
  env <- environment(f)
  out <- character(0)
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (.fsur_is_tv(e)) {
      mc <- .fsur_tv_match(e)
      if (!identical(.fsur_tv_basis_of(mc, env), "smooth")) {
        return(invisible())
      }
      tl <- .fsur_deparse(mc$time)
      tvals <- eval(mc$time, data, env)
      if (!is.numeric(tvals)) {
        stop("tv(basis = \"smooth\"): `time` must be numeric (", tl,
             " is not).", call. = FALSE)
      }
      by <- NULL
      if (!.fsur_tv_is_one(mc$x)) {
        by <- .fsur_deparse(mc$x)
        xv <- eval(mc$x, data, env)
        if (!is.numeric(xv) && !is.logical(xv)) {
          stop("tv(): `x` must be numeric (make separate columns for the ",
               "levels of a factor).", call. = FALSE)
        }
      }
      out <<- c(out, .fsur_tv_smooth_key(tl, by))
      return(invisible())
    }
    for (a in as.list(e)[-1L]) walk(a)
  }
  walk(f)
  out
}

# A formula whose environment binds `tv` to this package's function (a
# child of the formula's own environment, so everything else is found as
# before).
.fsur_tv_env <- function(f) {
  env <- new.env(parent = environment(f) %||% globalenv())
  assign("tv", tv, envir = env)
  environment(f) <- env
  f
}

# tv() terms in the settings: where they may appear, the rewrite of
# tv(basis = "smooth") (equations and class_formula), and the environment
# of each formula with tv() terms. Records the keys of the smooths made
# from tv() in st$tv_smooth.
.fsur_tv_settings <- function(st, data) {
  # The formulas of nested lists (rpar_formula: by class and equation)
  flat <- function(x) {
    if (inherits(x, "formula")) return(list(x))
    if (is.list(x)) return(do.call(c, lapply(x, flat)))
    list()
  }
  others <- flat(list(st$cw_formula, st$rpar$het, st$rpar$forms))
  if (any(vapply(others, .fsur_has_tv, logical(1)))) {
    stop("tv() terms are available in the equation formulas, ",
         "`class_formula` and the ", st$mem_arg, " formula only, not in ",
         "cw_formula, rpar_formula or het_var_formula.", call. = FALSE)
  }
  mem <- c(if (inherits(st$membership, "formula")) list(st$membership) else
    st$membership, st$mem_forms)
  if (any(vapply(mem, .fsur_has_tv, logical(1), smooth = TRUE))) {
    stop("tv(basis = \"smooth\") is not available in the ", st$mem_arg,
         " formula (smooth terms are available in the equation formulas ",
         "only). Use basis = \"step\", \"level\" or \"hinge\".",
         call. = FALSE)
  }
  keys <- character(0)
  prep <- function(f) {
    if (!.fsur_has_tv(f)) return(f)
    if (.fsur_has_tv(f, smooth = TRUE)) {
      keys <<- c(keys, .fsur_tv_smooth_keys(f, data))
      f <- .fsur_tv_smooth_rewrite(f, data)
    }
    .fsur_tv_env(f)
  }
  prep_list <- function(x) {
    if (is.null(x)) return(NULL)
    if (inherits(x, "formula")) return(prep(x))
    x[] <- lapply(x, function(f) if (is.null(f)) NULL else prep(f))
    x
  }
  st$equations <- prep_list(st$equations)
  if (!is.null(st$class_forms)) {
    st$class_forms[] <- lapply(st$class_forms, prep_list)
  }
  st$membership <- prep_list(st$membership)
  if (!is.null(st$mem_forms)) st$mem_forms[] <- lapply(st$mem_forms,
                                                      prep_list)
  st$tv_smooth <- unique(keys)
  st
}

# The variables of the `time` arguments of the tv() terms of formulas
# (tv(basis = "smooth") terms are smooths by then, which have
# derivatives in time).
.fsur_tv_time_vars <- function(forms) {
  out <- character(0)
  walk <- function(e) {
    if (!is.call(e)) return(invisible())
    if (.fsur_is_tv(e)) {
      out <<- c(out, all.vars(.fsur_tv_match(e)$time))
      return(invisible())
    }
    for (a in as.list(e)[-1L]) walk(a)
  }
  for (f in forms) if (inherits(f, "formula")) walk(f)
  unique(out)
}

# The periods of the smooths made from tv(basis = "smooth") in an
# equation's smooth design `smd` (formula `f`, estimation rows `dk`): the
# sorted distinct values of the time variable, stored as `tv_times`.
.fsur_tv_smooth_times <- function(smd, keys, f, dk) {
  if (is.null(smd) || !length(keys)) return(smd)
  for (j in seq_along(smd$smooths)) {
    si <- smd$smooths[[j]]
    if (length(si$vars) != 1L) next
    if (!.fsur_tv_smooth_key(si$vars, si$by) %in% keys) next
    x <- .fsur_smooth_var(si$vars, dk, environment(f))
    smd$smooths[[j]]$tv_times <- sort(unique(x[is.finite(x)]))
  }
  smd
}

# ---- Period effects and tests ------------------------------------------------

# Labels of the terms of `tt` in which the tv() variable `v` is interacted
# with other variables.
.fsur_tv_interactions <- function(tt, v) {
  fac <- attr(tt, "factors")
  lab <- .fsur_deparse(v)
  if (!length(fac) || !lab %in% rownames(fac)) return(character(0))
  hit <- which(fac[lab, ] > 0)
  hit <- hit[colSums(fac[, hit, drop = FALSE] > 0) > 1L]
  colnames(fac)[hit]
}

# Coefficient names of the columns `cols` of a design: the first of the
# candidate prefixes `pre` under which each is in `cn` (NA if none).
.fsur_tv_coef <- function(cols, pre, cn) {
  vapply(cols, function(cl) {
    nm <- paste0(pre, cl)
    hit <- nm[nm %in% cn]
    if (length(hit)) hit[1L] else NA_character_
  }, character(1), USE.NAMES = FALSE)
}

# The tv() entries of one design: `tt` its terms, `smooths` its smooth
# information, `pre` the candidate coefficient-name prefixes, `cn` the
# coefficient names, and `where` the part, class and equation.
.fsur_tv_entries <- function(tt, smooths, pre, cn, where) {
  out <- list()
  inter <- character(0)
  vars <- as.list(attr(tt, "variables"))[-1L]
  pv <- as.list(attr(tt, "predvars") %||% attr(tt, "variables"))[-1L]
  for (i in which(vapply(pv, .fsur_is_tv, logical(1)))) {
    inter <- c(inter, .fsur_tv_interactions(tt, vars[[i]]))
    mc <- .fsur_tv_match(pv[[i]])
    lev <- eval(mc$levels)
    if (is.null(lev)) next
    basis <- .fsur_tv_basis_of(mc)
    tname <- .fsur_deparse(mc$time)
    one <- .fsur_tv_is_one(mc$x)
    xl <- if (one) "(Intercept)" else .fsur_deparse(mc$x)
    sp <- .fsur_tv_spec(lev, basis, tname)
    coef <- .fsur_tv_coef(paste0(xl, ":", sp$names), pre, cn)
    B <- sp$B
    if (one && is.na(coef[1L])) {
      # tv(1, ...) with an intercept: the intercept is the first column
      coef[1L] <- .fsur_tv_coef("(Intercept)", pre, cn)
      B[, 1L] <- 1
    }
    if (anyNA(coef)) next
    out[[length(out) + 1L]] <- c(where, list(
      term = xl, time = tname, basis = basis,
      periods = as.character(lev), A = B, coef = coef))
  }
  for (si in smooths) {
    if (is.null(si$tv_times)) next
    times <- si$tv_times
    nd <- stats::setNames(data.frame(times), si$vars)
    by <- if (identical(si$by, "NA")) NULL else si$by
    if (!is.null(by)) nd[[by]] <- 1
    A <- mgcv::PredictMat(si$smooth, nd)
    coef <- .fsur_tv_coef(si$columns, pre, cn)
    if (is.null(by)) {
      ic <- .fsur_tv_coef("(Intercept)", pre, cn)
      if (!is.na(ic)) {
        A <- cbind(1, A)
        coef <- c(ic, coef)
      }
    }
    if (anyNA(coef)) next
    out[[length(out) + 1L]] <- c(where, list(
      term = by %||% "(Intercept)", time = si$vars, basis = "smooth",
      periods = format(times), A = A, coef = coef))
  }
  structure(out, interactions = inter)
}

# The tv() terms of a fit: one entry per class (or shared set of
# coefficients), equation or membership logit, and term, with the period
# labels, the matrix A mapping the coefficients to the period effects and
# the coefficient names. tv() terms in interactions, which are not
# summarized, are listed in attribute "interactions".
.fsur_tv_terms <- function(object) {
  m <- object$model
  sp <- m$spec
  cn <- names(object$coefficients)
  labels <- sp$labels
  out <- list()
  inter <- character(0)
  seen <- character(0)
  keep <- function(es) {
    inter <<- c(inter, attr(es, "interactions"))
    for (e in es) {
      key <- paste(c(e$part, e$coef), collapse = "|")
      if (key %in% seen) next
      seen <<- c(seen, key)
      # Coefficients shared by the classes
      if (all(startsWith(e$coef, "Shared:"))) e$class <- "Shared"
      out[[length(out) + 1L]] <<- e
    }
  }
  for (k in seq_along(m$design_info)) {
    for (j in seq_along(m$design_info[[k]])) {
      inf <- m$design_info[[k]][[j]]
      eq <- sp$eq_names[j]
      pre <- paste0(c(paste0("Component", k), "Shared"), ":", eq, ":")
      keep(.fsur_tv_entries(inf$terms, inf$smooths, pre, cn,
                            list(part = "equation", class = labels[k],
                                 equation = eq)))
    }
  }
  for (k in seq_along(sp$mem_info)) {
    inf <- sp$mem_info[[k]]
    if (is.null(inf)) next
    pre <- paste0("Membership:Component", k, ":")
    keep(.fsur_tv_entries(inf$terms, NULL, pre, cn,
                          list(part = "membership", class = labels[k],
                               equation = NA_character_)))
  }
  structure(out, interactions = unique(inter))
}

.fsur_tv_select <- function(object, term) {
  tvs <- .fsur_tv_terms(object)
  inter <- attr(tvs, "interactions")
  if (length(inter)) {
    msg <- paste0(
      "tv() terms in interactions are not summarized: ", toString(inter),
      ". Write the product inside tv(), e.g. tv(x * z, time = t), for ",
      "its period effects.")
    if (!length(tvs)) {
      stop("The model has no time-varying effects (tv() terms) that can ",
           "be summarized. ", msg, call. = FALSE)
    }
    warning(msg, call. = FALSE)
  }
  if (!length(tvs)) {
    stop("The model has no time-varying effects (tv() terms).",
         call. = FALSE)
  }
  if (!is.null(term)) {
    tvs <- Filter(function(z) z$term %in% term, tvs)
    if (!length(tvs)) {
      stop("`term` matches no time-varying effect: ", toString(term),
           ". Use the variable inside tv(), or \"(Intercept)\" for ",
           "tv(1, ...).", call. = FALSE)
    }
  }
  tvs
}

.fsur_tv_vcov <- function(object, vcov) {
  V <- vcov %||% stats::vcov(object)
  cn <- names(object$coefficients)
  if (!is.matrix(V) || !all(cn %in% rownames(V)) ||
      !all(cn %in% colnames(V))) {
    stop("`vcov` must be a covariance matrix of the coefficients, with ",
         "the names of coef(object), such as vcov(object, type = ",
         "\"robust\").", call. = FALSE)
  }
  V
}

#' Period effects of time-varying terms
#'
#' Computes the effect of each [tv()] term in each period, for each class
#' and equation (and the membership logit), with its standard error from
#' the covariance of the coefficients (\eqn{\mathrm{Var}(\hat\beta_t) = A V
#' A^\top}, where \eqn{A} maps the basis coefficients to the period
#' effects) and pointwise confidence intervals. The effects are the same
#' for every basis; only the coefficients differ.
#'
#' @param object a model fitted by [lcsur()] or [mixsur()] with [tv()]
#'   terms.
#' @param term optional names of the varying variables (`"(Intercept)"` for
#'   `tv(1, ...)`); all by default.
#' @param level confidence level.
#' @param vcov optional covariance matrix of the coefficients, such as
#'   `vcov(object, type = "robust")`; `vcov(object)` by default.
#' @param ... not used.
#'
#' @returns A tibble with columns `part` (`"equation"` or `"membership"`),
#'   `class` (the class label, or `"Shared"` for coefficients shared by the
#'   classes), `equation` (`NA` for the membership logit), `term`, `time`,
#'   `basis`, `period`, `estimate`, `std.error`, `conf.low` and
#'   `conf.high`.
#'
#' @details
#' Periods are summarized for `tv()` terms on their own; a `tv()` term in an
#' interaction (such as `tv(x, time = t):z`) is not summarized (with a
#' warning): write the product inside `tv()`, as `tv(x * z, time = t)`.
#' For `tv(x, time, basis = "smooth")` the periods are the distinct time
#' values of the estimation data. Smooths written directly with `s()` are
#' not time-varying effects and are not reported. Membership effects are on
#' the logit scale, relative to the reference class.
#'
#' With smooth terms the covariance is the Bayesian one (see [lcsur()]),
#' and with `penalty = "lasso"` coefficients set to zero have no standard
#' error.
#'
#' @references
#' \insertRef{shabab2026}{flexSUR}
#' @seealso [tv()], [temporal_tests()]
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 300
#' d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
#'                 x2 = rnorm(n))
#' b <- c(`2019` = 0.5, `2020` = 1, `2021` = 1.5)[as.character(d$year)]
#' e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
#' d$y1 <- 1 + b * d$x1 + e[, 1]
#' d$y2 <- -1 + 0.5 * d$x2 + e[, 2]
#' fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
#' temporal_effects(fit)
#' }
#' @export
temporal_effects <- function(object, term = NULL, level = 0.95,
                             vcov = NULL, ...) {
  UseMethod("temporal_effects")
}

#' @rdname temporal_effects
#' @export
temporal_effects.default <- function(object, term = NULL, level = 0.95,
                                     vcov = NULL, ...) {
  stop("temporal_effects() needs a model fitted by lcsur() or mixsur(). ",
       "For a model of another package, call that package's function ",
       "(as flexCountReg::temporal_effects()).", call. = FALSE)
}

#' @rdname temporal_effects
#' @export
temporal_effects.fsur <- function(object, term = NULL, level = 0.95,
                                  vcov = NULL, ...) {
  level <- .fsur_pos(level, "level", 1)
  tvs <- .fsur_tv_select(object, term)
  cf <- object$coefficients
  V <- .fsur_tv_vcov(object, vcov)
  z <- stats::qnorm(1 - (1 - level) / 2)
  rows <- lapply(tvs, function(e) {
    b <- cf[e$coef]
    est <- drop(e$A %*% b)
    Vb <- V[e$coef, e$coef, drop = FALSE]
    se <- sqrt(pmax(rowSums((e$A %*% Vb) * e$A), 0))
    data.frame(part = e$part, class = e$class, equation = e$equation,
               term = e$term, time = e$time, basis = e$basis,
               period = e$periods, estimate = est, std.error = se,
               conf.low = est - z * se, conf.high = est + z * se,
               stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  tibble::as_tibble(out)
}

#' Tests of time-varying effects
#'
#' Wald tests of whether the effect of each [tv()] term changes over time,
#' for each class and equation (and the membership logit): a joint test
#' that the effects are equal in all periods, and a test of each change
#' between adjacent periods. The tests concern the period effects, so they
#' are the same for every basis.
#'
#' @inheritParams temporal_effects
#' @param adjust p-value adjustment for the adjacent-period tests (see
#'   [stats::p.adjust()]); none by default.
#'
#' @returns A tibble with columns `part`, `class`, `equation`, `term`,
#'   `test` (`"all equal"` or the pair of periods), `estimate` (the change,
#'   for adjacent periods), `std.error`, `statistic` (\eqn{\chi^2} for the
#'   joint test, \eqn{z} otherwise), `df` and `p.value`.
#'
#' @details
#' The joint test uses the generalized inverse of the covariance of the
#' changes, with the degrees of freedom its rank (for a smooth, the changes
#' between adjacent periods are linear in fewer coefficients than there are
#' periods).
#'
#' @references
#' \insertRef{shabab2026}{flexSUR}
#' @seealso [tv()], [temporal_effects()]
#' @examples
#' \donttest{
#' set.seed(1)
#' n <- 300
#' d <- data.frame(year = sample(2019:2021, n, TRUE), x1 = rnorm(n),
#'                 x2 = rnorm(n))
#' b <- c(`2019` = 0.5, `2020` = 1, `2021` = 1.5)[as.character(d$year)]
#' e <- matrix(rnorm(2 * n), n) %*% chol(matrix(c(1, 0.5, 0.5, 1), 2))
#' d$y1 <- 1 + b * d$x1 + e[, 1]
#' d$y2 <- -1 + 0.5 * d$x2 + e[, 2]
#' fit <- lcsur(list(y1 ~ tv(x1, time = year), y2 ~ x2), d, classes = 1)
#' temporal_tests(fit)
#' }
#' @export
temporal_tests <- function(object, term = NULL, vcov = NULL,
                           adjust = "none", ...) {
  UseMethod("temporal_tests")
}

#' @rdname temporal_tests
#' @export
temporal_tests.default <- function(object, term = NULL, vcov = NULL,
                                   adjust = "none", ...) {
  stop("temporal_tests() needs a model fitted by lcsur() or mixsur(). ",
       "For a model of another package, call that package's function ",
       "(as flexCountReg::temporal_tests()).", call. = FALSE)
}

#' @rdname temporal_tests
#' @export
temporal_tests.fsur <- function(object, term = NULL, vcov = NULL,
                                adjust = "none", ...) {
  adjust <- match.arg(adjust, stats::p.adjust.methods)
  tvs <- .fsur_tv_select(object, term)
  cf <- object$coefficients
  V <- .fsur_tv_vcov(object, vcov)
  rows <- lapply(tvs, function(e) {
    np <- nrow(e$A)
    D <- cbind(-diag(np - 1L), 0) + cbind(0, diag(np - 1L))
    C <- D %*% e$A
    b <- cf[e$coef]
    Vb <- V[e$coef, e$coef, drop = FALSE]
    d <- drop(C %*% b)
    Vd <- C %*% Vb %*% t(C)
    w <- dfw <- NA_real_
    if (all(is.finite(Vd))) {
      ev <- eigen((Vd + t(Vd)) / 2, symmetric = TRUE)
      keep <- ev$values > max(ev$values) * 1e-10
      w <- sum(crossprod(ev$vectors[, keep, drop = FALSE], d)^2 /
                 ev$values[keep])
      dfw <- sum(keep)
    }
    se <- sqrt(pmax(diag(Vd), 0))
    zs <- d / se
    p <- stats::p.adjust(2 * stats::pnorm(-abs(zs)), method = adjust)
    where <- data.frame(part = e$part, class = e$class,
                        equation = e$equation, term = e$term,
                        stringsAsFactors = FALSE)
    rbind(
      cbind(where, data.frame(
        test = "all equal", estimate = NA_real_, std.error = NA_real_,
        statistic = w, df = dfw,
        p.value = stats::pchisq(w, dfw, lower.tail = FALSE),
        stringsAsFactors = FALSE)),
      cbind(where[rep(1L, np - 1L), ], data.frame(
        test = paste(e$periods[-1L], "vs", e$periods[-np]),
        estimate = d, std.error = se, statistic = zs, df = 1,
        p.value = p, stringsAsFactors = FALSE)))
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  tibble::as_tibble(out)
}
