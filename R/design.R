# Designs of each (component, equation): model matrices, responses and
# offsets, with the terms, factor levels and contrasts needed to rebuild
# them on new data (the pattern of flexCountReg's model_data.R).
#
# Per-unit block-diagonal designs are never formed (SPEC 5.3): each
# equation keeps its own n x p_km matrix.

# Expand `.` in an equation formula against the data without the other
# equations' responses (they must never become regressors of each other).
.fsur_expand_dot <- function(f, data, other_resp) {
  if (!"." %in% all.vars(f[[3L]])) return(f)
  d <- data[, setdiff(names(data), other_resp), drop = FALSE]
  tt <- stats::terms(f, data = d)
  g <- stats::formula(tt)
  environment(g) <- environment(f)
  g
}

# Rows of `data` with complete values of every variable a formula uses
# (evaluated, so transformations that give NA count as missing).
.fsur_complete_rows <- function(f, data) {
  mf <- tryCatch(
    stats::model.frame(f, data, na.action = stats::na.pass),
    error = function(e) {
      stop("Could not evaluate the formula ", deparse1(f), " in `data`: ",
           conditionMessage(e), call. = FALSE)
    })
  stats::complete.cases(mf)
}

# Training designs. `st` holds the normalized settings; returns the designs,
# the responses, the rows kept and the information to rebuild the designs.
.fsur_design <- function(st, data) {
  K <- st$K
  M <- st$M
  eqs <- st$equations
  resp <- lapply(eqs, function(f) all.vars(f[[2L]]))
  eqs <- lapply(seq_len(M), function(m) {
    .fsur_expand_dot(eqs[[m]], data, setdiff(unlist(resp[-m]), resp[[m]]))
  })
  names(eqs) <- st$eq_names
  # Equation formulas by component: class_formula replaces the right-hand
  # side of an equation in a component (the response is kept).
  forms <- lapply(seq_len(K), function(k) {
    fk <- eqs
    ov <- st$class_forms[[k]]
    for (m in seq_len(M)) {
      rhs <- ov[[st$eq_names[m]]]
      if (is.null(rhs)) next
      g <- st$equations[[m]]
      g[[3L]] <- rhs[[2L]]
      environment(g) <- environment(rhs)
      fk[[m]] <- .fsur_expand_dot(g, data,
                                  setdiff(unlist(resp[-m]), resp[[m]]))
    }
    fk
  })

  # Listwise deletion over every variable used anywhere; with
  # missing = "mar" a row needs its regressors and at least one response
  keep <- rep(TRUE, nrow(data))
  mar <- identical(st$missing, "mar")
  for (f in unique(unlist(forms, recursive = FALSE))) {
    f <- .fsur_plain_formula(f)
    keep <- keep & .fsur_complete_rows(if (mar) f[-2L] else f, data)
  }
  if (mar) {
    resp_ok <- vapply(seq_len(M), function(m)
      .fsur_complete_rows(eqs[[m]][-3L], data), logical(nrow(data)))
    dim(resp_ok) <- c(nrow(data), M)
    keep <- keep & rowSums(resp_ok) > 0
  }
  mem_all <- c(if (inherits(st$membership, "formula")) list(st$membership),
               Filter(Negate(is.null), st$mem_forms))
  for (f in mem_all) keep <- keep & .fsur_complete_rows(f, data)
  if (!is.null(st$rpar$het)) {
    keep <- keep & .fsur_complete_rows(st$rpar$het, data)
  }
  if (!is.null(st$cw_formula)) {
    keep <- keep & .fsur_complete_rows(st$cw_formula, data)
  }
  # Rows with a missing weight or panel identifier are dropped as well
  if (!is.null(st$weights)) {
    wv <- if (is.character(st$weights)) data[[st$weights]] else st$weights
    keep <- keep & !is.na(wv)
  }
  for (g in st$group_var) keep <- keep & !is.na(data[[g]])
  n <- sum(keep)
  if (n == 0L) {
    stop("No row of `data` has complete values of the variables used in ",
         "the model.", call. = FALSE)
  }
  dk <- data[keep, , drop = FALSE]
  omitted <- which(!keep)
  na_action <- if (length(omitted)) {
    structure(stats::setNames(omitted, rownames(data)[omitted]),
              class = "omit")
  }

  X <- vector("list", K)
  offset <- vector("list", K)
  info <- vector("list", K)
  Y <- matrix(NA_real_, n, M, dimnames = list(NULL, st$eq_names))
  for (k in seq_len(K)) {
    X[[k]] <- offset[[k]] <- info[[k]] <- vector("list", M)
    for (m in seq_len(M)) {
      f <- forms[[k]][[m]]
      # Smooth terms: the parametric columns and the smooths' bases
      smd <- if (.fsur_has_smooth(f)) .fsur_smooth_design(f, dk)
      smd <- .fsur_tv_smooth_times(smd, st$tv_smooth, f, dk)
      mf <- if (is.null(smd)) {
        stats::model.frame(f, dk, drop.unused.levels = TRUE,
                           na.action = stats::na.pass)
      } else smd$mf
      tt <- attr(mf, "terms")
      y <- stats::model.response(mf)
      if (!is.numeric(y) || !is.null(dim(y)) && NCOL(y) != 1L) {
        stop("The response of equation `", st$eq_names[m], "` must be a ",
             "numeric vector.", call. = FALSE)
      }
      if (k == 1L) Y[, m] <- as.numeric(y)
      Xm <- if (is.null(smd)) {
        .fsur_tv_finish(stats::model.matrix(tt, mf), tt)
      } else smd$X
      if (!ncol(Xm)) {
        stop("Equation `", st$eq_names[m], "` has no regressors. Give it at ",
             "least an intercept.", call. = FALSE)
      }
      off <- stats::model.offset(mf)
      X[[k]][[m]] <- Xm
      offset[[k]][[m]] <- if (is.null(off)) numeric(n) else as.numeric(off)
      info[[k]][[m]] <- list(
        terms = tt, xlevels = stats::.getXlevels(tt, mf),
        contrasts = attr(Xm, "contrasts"), columns = colnames(Xm),
        # The term of each column (factors are shared as whole terms)
        column_terms = if (is.null(smd)) c("(Intercept)",
          attr(tt, "term.labels"))[attr(Xm, "assign") + 1L] else
            smd$column_terms,
        smooths = smd$smooths, formula = f)
    }
  }
  if (any(!is.finite(Y) & !is.na(Y))) {
    stop("The responses must be finite.", call. = FALSE)
  }
  miss <- .fsur_miss_info(Y)
  if (!is.null(miss)) {
    none <- colSums(!is.na(Y)) == 0
    if (any(none)) {
      stop("The response of equation(s) ",
           toString(paste0("`", st$eq_names[none], "`")), " is missing in ",
           "every row.", call. = FALSE)
    }
  }
  units <- .fsur_units(st, dk, data, keep)
  mem <- .fsur_membership_design(st, dk)
  # Membership covariates belong to the unit (one class per unit)
  if (!is.null(mem$W) && units$panel) {
    mem$W <- lapply(seq_along(mem$W), function(k)
      .fsur_unit_matrix(mem$W[[k]], units$unit, units$G,
                        paste0("the ", st$mem_arg, " variables")))
  }
  out <- c(list(X = X, offset = offset, Y = Y, miss = miss, n = n,
                rows = which(keep),
                na.action = na_action, info = info, formulas = forms,
                W = mem$W, mem_cols = mem$cols, mem_info = mem$info), units)
  # Cluster-weighted covariates (one row per row)
  if (!is.null(st$cw_formula)) {
    out$cw <- .fsur_cw_matrix(st$cw_formula, dk)
    if (any(!is.finite(out$cw$X))) {
      stop("The `cw_formula` covariates must be finite.", call. = FALSE)
    }
    q <- qr(cbind(1, out$cw$X))
    if (q$rank < ncol(out$cw$X) + 1L) {
      stop("The `cw_formula` covariates are collinear or constant: drop ",
           "the aliased or constant ones.", call. = FALSE)
    }
  }
  out$rp <- .fsur_rpar_design(st, out)
  if (!is.null(st$rpar$het)) {
    hd <- .fsur_het_matrix(st$rpar$het, dk)
    out$rp$het_info <- hd$info
    out$rp$Sh <- .fsur_het_units(hd$S, units)
  }
  out
}

# Units and their weights. Without `group_var` every row is a unit. With
# it, the rows of a unit share its class (SPEC 3.2); units are numbered in
# the order of their (sorted) identifiers. Weights must be finite,
# non-negative with a positive total and, in panels, constant within a unit
# (a weight stands for that many copies of the whole unit).
.fsur_units <- function(st, dk, data, keep) {
  n <- nrow(dk)
  w <- if (is.null(st$weights)) rep(1, n) else if (is.character(st$weights))
    as.numeric(dk[[st$weights]]) else st$weights[keep]
  if (any(!is.finite(w))) stop("`weights` must be finite.", call. = FALSE)
  if (any(w < 0)) stop("`weights` must be non-negative.", call. = FALSE)
  if (sum(w) <= 0) {
    stop("`weights` must have a positive total.", call. = FALSE)
  }
  if (is.null(st$group_var)) {
    return(list(panel = FALSE, G = n, unit = seq_len(n),
                unit_ids = as.character(seq_len(n)), w_unit = w,
                weighted = !is.null(st$weights)))
  }
  g <- interaction(dk[, st$group_var, drop = FALSE], drop = TRUE,
                   lex.order = TRUE, sep = ":")
  g <- droplevels(g)
  unit <- as.integer(g)
  G <- nlevels(g)
  first <- match(seq_len(G), unit)
  wu <- w[first]
  if (any(abs(w - wu[unit]) > 1e-10 * pmax(1, abs(w)))) {
    stop("With `group_var`, `weights` must be constant within each unit ",
         "(a weight is the number of copies of the whole unit).",
         call. = FALSE)
  }
  list(panel = TRUE, G = G, unit = unit, unit_ids = levels(g), w_unit = wu,
       weighted = !is.null(st$weights))
}

# One row per unit of a row-level matrix whose values must be constant
# within units (adapted from flexCountReg's .fcr_fm_panel_design(), MIT).
.fsur_unit_matrix <- function(A, unit, G, what) {
  first <- match(seq_len(G), unit)
  Au <- A[first, , drop = FALSE]
  if (ncol(A)) {
    dif <- abs(A - Au[unit, , drop = FALSE])
    bad <- colnames(A)[colSums(dif > 1e-10 * pmax(1, abs(A))) > 0]
    if (length(bad)) {
      stop("With `group_var`, ", what, " must be constant within each ",
           "unit, because the whole unit belongs to one class. Not ",
           "constant: ", toString(bad), ". Use a unit-level summary (such ",
           "as the unit mean) as a new column if that is what you intend.",
           call. = FALSE)
    }
  }
  rownames(Au) <- NULL
  Au
}

# Membership designs: one model matrix per component (none for one
# component). With a symmetric specification every component, the
# reference included, has the same design; otherwise the reference has
# none (its logit is zero).
.fsur_membership_design <- function(st, dk) {
  K <- st$K
  n <- nrow(dk)
  if (K == 1L) return(list(W = NULL, cols = list(character(0)), info = NULL))
  W <- cols <- info <- vector("list", K)
  ref <- st$reference
  for (k in seq_len(K)) {
    f <- st$mem_forms[[k]]
    if (is.null(f) && isTRUE(st$symmetric)) f <- st$membership
    if (is.null(f)) {
      W[[k]] <- matrix(0, n, 0L)
      cols[[k]] <- character(0)
      next
    }
    mf <- stats::model.frame(f, dk, drop.unused.levels = TRUE)
    tt <- attr(mf, "terms")
    Wk <- .fsur_tv_finish(stats::model.matrix(tt, mf), tt)
    lab <- paste0("the ", st$mem_arg, " formula",
                  if (!isTRUE(st$symmetric)) paste0(" of ", st$labels[k]))
    if (!ncol(Wk)) {
      stop("The design of ", lab, " has no columns. Use ~ 1 for a constant.",
           call. = FALSE)
    }
    q <- qr(Wk)
    if (q$rank < ncol(Wk)) {
      al <- colnames(Wk)[q$pivot[(q$rank + 1L):ncol(Wk)]]
      stop("The design of ", lab, " is rank deficient: ", toString(al),
           " ", if (length(al) == 1L) "is a linear combination" else
             "are linear combinations", " of the other columns. Drop the ",
           "aliased term(s).", call. = FALSE)
    }
    W[[k]] <- Wk
    cols[[k]] <- colnames(Wk)
    info[[k]] <- list(terms = tt, xlevels = stats::.getXlevels(tt, mf),
                      contrasts = attr(Wk, "contrasts"),
                      columns = colnames(Wk), formula = f)
  }
  list(W = W, cols = cols, info = info)
}

# Check that each equation's design has full column rank (one component,
# unit weights). Rank deficiency means aliased coefficients that the data
# cannot separate.
.fsur_check_rank <- function(design, eq_names, labels) {
  for (k in seq_along(design$X)) {
    for (m in seq_along(design$X[[k]])) {
      Xm <- design$X[[k]][[m]]
      if (nrow(Xm) <= ncol(Xm)) {
        stop("Equation `", eq_names[m], "` has ", ncol(Xm), " coefficients ",
             "but only ", nrow(Xm), " complete rows.", call. = FALSE)
      }
      q <- qr(Xm)
      if (q$rank < ncol(Xm)) {
        al <- colnames(Xm)[q$pivot[(q$rank + 1L):ncol(Xm)]]
        stop("The design of equation `", eq_names[m], "`",
             if (length(design$X) > 1L) paste0(" in ", labels[k]),
             " is rank deficient: ", toString(al), " ",
             if (length(al) == 1L) "is a linear combination" else
               "are linear combinations",
             " of the other columns. Drop the aliased term(s).",
             call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

# Designs of new data from the stored design information: model matrices
# and offsets by component and equation, and (when `responses = TRUE`) the
# response matrix.
.fsur_design_newdata <- function(info, newdata, eq_names,
                                 responses = FALSE) {
  if (!is.data.frame(newdata)) {
    stop("`newdata` must be a data frame.", call. = FALSE)
  }
  K <- length(info)
  M <- length(eq_names)
  n <- nrow(newdata)
  X <- offset <- vector("list", K)
  Y <- if (responses) matrix(NA_real_, n, M,
                             dimnames = list(NULL, eq_names))
  for (k in seq_len(K)) {
    X[[k]] <- offset[[k]] <- vector("list", M)
    for (m in seq_len(M)) {
      inf <- info[[k]][[m]]
      tt <- if (responses) inf$terms else stats::delete.response(inf$terms)
      mf <- tryCatch(
        stats::model.frame(tt, newdata, xlev = inf$xlevels,
                           na.action = stats::na.pass),
        error = function(e) {
          stop("Could not build the design of equation `", eq_names[m],
               "` from `newdata`: ", conditionMessage(e),
               if (grepl("new level", conditionMessage(e)))
                 " Factor levels must be among those seen in the fit.",
               call. = FALSE)
        })
      Xm <- .fsur_tv_finish(
        stats::model.matrix(tt, mf, contrasts.arg = inf$contrasts), tt)
      for (si in inf$smooths) {
        Xm <- cbind(Xm, .fsur_smooth_basis(si, newdata,
                                           environment(inf$terms)))
      }
      if (!identical(colnames(Xm), inf$columns)) {
        stop("The design of equation `", eq_names[m], "` from `newdata` ",
             "does not have the columns of the fit.", call. = FALSE)
      }
      off <- stats::model.offset(mf)
      X[[k]][[m]] <- Xm
      offset[[k]][[m]] <- if (is.null(off)) numeric(n) else as.numeric(off)
      if (responses && k == 1L) {
        Y[, m] <- as.numeric(stats::model.response(mf))
      }
    }
  }
  list(X = X, offset = offset, Y = Y, n = n)
}
