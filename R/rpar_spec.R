# Random parameters within classes (SPEC 3.6): the arguments, the random
# terms of each class and equation, the identification checks, the
# per-unit data of the analytic engine, and the sign normalization.
#
# For unit u in class k, y_ut = X_utk beta_k + Z_utk b_u + e_ut with
# b_u ~ N(0, Omega_k), Omega_k = L_k L_k'. The coefficient of a random term
# in beta_k is the mean of its random parameter (flexCountReg convention).
# The scales are unconstrained in theta: SDs (the diagonal of L_k) without
# correlation, otherwise the free elements of the lower-triangular L_k
# (diagonal, block-diagonal by equation, or full). Only |SD| and the signs
# of the columns of L_k relative to its diagonal are identified, so they
# are normalized after estimation (.fsur_rpar_normalize()).

# Does the right side of a one-sided formula contain the term 1 itself
# (~ 1, ~ 1 + x)? An implicit intercept (~ x) does not count, so that a
# random intercept is never made by accident (adapted from flexCountReg's
# .fcr_explicit_intercept(), MIT).
.fsur_explicit_intercept <- function(f) {
  has_one <- function(e) {
    if (is.numeric(e)) return(identical(as.numeric(e), 1))
    if (is.call(e) && identical(e[[1L]], as.name("+"))) {
      return(any(vapply(as.list(e)[-1L], has_one, logical(1))))
    }
    if (is.call(e) && identical(e[[1L]], as.name("("))) {
      return(has_one(e[[2L]]))
    }
    FALSE
  }
  has_one(f[[length(f)]])
}

# Validate the random-parameter arguments of a fit. Returns NULL without
# random parameters, or the formulas of the random terms by class and
# equation (`forms[[k]][[m]]`, NULL for none), the correlation structure
# ("none", "within" or "full"), `shared`, the distributions as given and
# the engine.
.fsur_rpar_spec <- function(a, K, eq_names, vocab) {
  f <- a[["rpar_formula"]]
  cr <- a[["class_rpar"]]
  dists <- a[["rpardists"]]
  correlated <- a[["correlated"]] %||% FALSE
  shared <- a[["shared_rpar"]] %||% FALSE
  engine <- match.arg(a[["rpar_engine"]] %||% "auto",
                      c("auto", "analytic", "simulation"))
  het <- a[["het_var_formula"]]
  if (is.null(f)) {
    if (!is.null(cr) || !is.null(dists) || !isFALSE(correlated) ||
        !isFALSE(shared) || !is.null(het)) {
      stop("`class_rpar`, `rpardists`, `correlated`, `shared_rpar` and ",
           "`het_var_formula` need `rpar_formula`.", call. = FALSE)
    }
    return(NULL)
  }
  if (!is.null(het)) {
    het <- tryCatch(stats::as.formula(het), error = function(e) NULL)
    if (is.null(het) || length(het) != 2L) {
      stop("`het_var_formula` must be a one-sided formula of unit-level ",
           "variables, such as ~ w1 + w2.", call. = FALSE)
    }
    if (!is.null(attr(stats::terms(het), "offset"))) {
      stop("`het_var_formula` cannot contain offset() terms.",
           call. = FALSE)
    }
  }
  M <- length(eq_names)
  one_sided <- function(g, what) {
    if (is.null(g)) return(NULL)
    g <- tryCatch(stats::as.formula(g), error = function(e) NULL)
    if (is.null(g) || length(g) != 2L) {
      stop(what, " must be a one-sided formula such as ~ x1 (~ 1 for a ",
           "random intercept) or NULL.", call. = FALSE)
    }
    if (!is.null(attr(stats::terms(g), "offset"))) {
      stop(what, " cannot contain offset() terms.", call. = FALSE)
    }
    g
  }
  by_eq <- function(x, what) {
    out <- stats::setNames(vector("list", M), eq_names)
    if (inherits(x, "formula")) {
      if (M > 1L) {
        stop(what, " must be a list of one-sided formulas named by ",
             "equation (", toString(eq_names), "), as list(", eq_names[1L],
             " = ~ x1).", call. = FALSE)
      }
      out[1L] <- list(one_sided(x, what))
      return(out)
    }
    if (!is.list(x) || (length(x) && (is.null(names(x)) ||
                                      !all(names(x) %in% eq_names) ||
                                      anyDuplicated(names(x))))) {
      stop(what, " must be a list of one-sided formulas named by equation ",
           "(", toString(eq_names), ").", call. = FALSE)
    }
    for (e in names(x)) {
      out[e] <- list(one_sided(x[[e]], paste0(what, "$", e)))
    }
    out
  }
  base <- by_eq(f, "`rpar_formula`")
  forms <- rep(list(base), K)
  if (!is.null(cr)) {
    num <- if (is.list(cr)) .fsur_class_numbers(names(cr), K)
    if (is.null(num)) {
      stop("`class_rpar` must be a list named Class<k> (or Component<k>) ",
           "with distinct k in 1..", K, ", each NULL (no random terms in ",
           "that class) or a list of one-sided formulas (or NULL) named ",
           "by equation.", call. = FALSE)
    }
    if (K == 1L) {
      stop("`class_rpar` needs more than one ", vocab, ".", call. = FALSE)
    }
    for (j in seq_along(cr)) {
      k <- num[j]
      if (is.null(cr[[j]])) {
        forms[[k]] <- stats::setNames(vector("list", M), eq_names)
        next
      }
      ov <- by_eq(cr[[j]], paste0("`class_rpar$", names(cr)[j], "`"))
      given <- if (inherits(cr[[j]], "formula")) eq_names else names(cr[[j]])
      for (e in given) forms[[k]][e] <- list(ov[[e]])
    }
  }
  if (isFALSE(correlated)) {
    corr <- "none"
  } else if (isTRUE(correlated)) {
    corr <- "full"
  } else if (identical(correlated, "within_equation")) {
    corr <- "within"
  } else {
    stop("`correlated` must be FALSE, \"within_equation\" or TRUE.",
         call. = FALSE)
  }
  if (!is.logical(shared) || length(shared) != 1L || is.na(shared)) {
    stop("`shared_rpar` must be TRUE or FALSE.", call. = FALSE)
  }
  if (shared && K == 1L) {
    stop("`shared_rpar` needs more than one ", vocab, ".", call. = FALSE)
  }
  list(forms = forms, correlated = corr, shared = shared, dists = dists,
       engine = engine, het = het)
}

# Distribution of each random term (labels "<eq>:<column>"): NULL gives
# normal; a single unnamed code applies to all; otherwise names are
# labels "<eq>:<column>" or "<eq>:<term>" (a factor's term covers its
# columns). Codes as in flexCountReg. Correlated non-normal terms use the
# Gaussian copula of the simulation engine.
.fsur_rpar_dists <- function(dists, tab, correlated, engine) {
  valid <- c("n", "ln", "t", "u", "g")
  labels <- unique(tab$label)
  out <- stats::setNames(rep("n", length(labels)), labels)
  if (!is.null(dists)) {
    dists <- unlist(dists)
    if (!is.character(dists) || !length(dists) || anyNA(dists)) {
      stop("`rpardists` must be a character vector of distribution codes (",
           toString(valid), ").", call. = FALSE)
    }
    bad <- setdiff(unique(dists), valid)
    if (length(bad)) {
      stop("Unknown random-parameter distribution(s): ", toString(bad),
           ". Use one of ", toString(valid), ".", call. = FALSE)
    }
    nm <- names(dists)
    if (is.null(nm)) {
      if (length(dists) != 1L) {
        stop("`rpardists` must be a single code or a vector named by ",
             "random term (\"<equation>:<term>\"): ", toString(labels), ".",
             call. = FALSE)
      }
      out[] <- dists
    } else {
      tlab <- paste0(tab$equation, ":", tab$term)
      for (i in seq_along(dists)) {
        hit <- unique(tab$label[tab$label == nm[i] | tlab == nm[i]])
        if (!length(hit)) {
          stop("`rpardists` names a term that is not random: `", nm[i],
               "`. Random terms: ", toString(labels), ".", call. = FALSE)
        }
        out[hit] <- dists[[i]]
      }
    }
  }
  non_normal <- out != "n"
  if (any(non_normal)) {
    if (engine == "analytic") {
      stop("rpar_engine = \"analytic\" needs normal random parameters; ",
           "non-normal: ", toString(names(out)[non_normal]), ". Use ",
           "rpar_engine = \"auto\" or \"simulation\".", call. = FALSE)
    }
  }
  out
}

# The random terms of each class, their per-unit data and the checks of
# SPEC 3.6. `design` is the training design (X, info, units).
.fsur_rpar_design <- function(st, design) {
  rs <- st$rpar
  if (is.null(rs)) return(NULL)
  K <- st$K
  M <- st$M
  eq <- st$eq_names
  terms <- lapply(seq_len(K), function(k) {
    out <- NULL
    for (m in seq_len(M)) {
      f <- rs$forms[[k]][[m]]
      if (is.null(f)) next
      inf <- design$info[[k]][[m]]
      labs <- attr(stats::terms(f), "term.labels")
      if (.fsur_explicit_intercept(f)) labs <- c("(Intercept)", labs)
      if (!length(labs)) {
        stop("The random-parameter formula of equation `", eq[m], "` ",
             "has no terms. For a random intercept write ~ 1 (or ~ 1 + x).",
             call. = FALSE)
      }
      miss <- setdiff(labs, inf$column_terms)
      if (length(miss)) {
        stop("Random parameters must also be in the equation's formula ",
             "(their coefficient there is the mean of the random ",
             "parameter). Not in equation `", eq[m], "`",
             if (K > 1L) paste0(" of ", st$labels[k]), ": ",
             toString(miss), ".", call. = FALSE)
      }
      j <- which(inf$column_terms %in% labs)
      out <- rbind(out, data.frame(
        component = k, m = m, equation = eq[m], column = inf$columns[j],
        term = inf$column_terms[j], j = j,
        label = paste0(eq[m], ":", inf$columns[j]),
        stringsAsFactors = FALSE))
    }
    if (is.null(out)) {
      out <- data.frame(component = integer(0), m = integer(0),
                        equation = character(0), column = character(0),
                        term = character(0), j = integer(0),
                        label = character(0), stringsAsFactors = FALSE)
    }
    out
  })
  all_tab <- do.call(rbind, terms)
  if (!nrow(all_tab)) {
    stop("`rpar_formula` (with `class_rpar`) gives no random terms in any ",
         "class.", call. = FALSE)
  }
  dists <- .fsur_rpar_dists(rs$dists, all_tab, rs$correlated, rs$engine)
  for (k in seq_len(K)) terms[[k]]$dist <- unname(dists[terms[[k]]$label])
  if (rs$shared) {
    l1 <- terms[[1L]]$label
    if (!all(vapply(terms, function(t) identical(t$label, l1), logical(1)))) {
      stop("`shared_rpar = TRUE` needs the same random terms in every ",
           "class (the scales are common); check `class_rpar`.",
           call. = FALSE)
    }
  }

  # Identification (SPEC 3.6)
  if (!isTRUE(design$panel)) {
    if (any(all_tab$term == "(Intercept)")) {
      stop("A random intercept needs panels (`group_var`): with one row ",
           "per unit it is not identified separately from the error ",
           "variance.", call. = FALSE)
    }
    eqs_rand <- unique(all_tab$m)
    if (rs$correlated == "full" && length(eqs_rand) > 1L) {
      warning("Random slopes correlated across equations in ",
              "cross-sectional data (no `group_var`) are identified only ",
              "through the heteroskedasticity of their regressors, and ",
              "their correlations very weakly; consider panels or ",
              "correlated = FALSE.", call. = FALSE)
    } else {
      warning("Random slopes in cross-sectional data (no `group_var`) are ",
              "identified only through the heteroskedasticity of their ",
              "regressors: identification is weak.", call. = FALSE)
    }
  } else {
    single <- mean(tabulate(design$unit, design$G) == 1L)
    if (single > 0.5) {
      warning(round(100 * single), "% of the units have a single row, so ",
              "the random parameters are weakly identified.",
              call. = FALSE)
    }
  }

  # Engine (SPEC 3.6): analytic when every random term is normal, unless
  # the simulation engine is requested
  engine <- if (rs$engine == "simulation" || any(dists != "n"))
    "simulation" else "analytic"
  # Correlated non-normal terms: Gaussian copula (simulation engine)
  rp <- list(terms = terms, Q = vapply(terms, nrow, integer(1)),
             correlated = rs$correlated, shared = rs$shared,
             engine = engine, dists = dists,
             copula = rs$correlated != "none" && any(dists != "n"))
  .fsur_rpar_data(rp, design, M)
}

# The per-unit data of the random terms `rp$terms` in a design (training
# or new data): the regressor of each random term (n x Q), its equation,
# the unit sums of the products x_q x_r (G x Q^2, column-major), the
# equation indicator (Q x M) and the free elements of L_k (lower
# triangle: diagonal, block-diagonal by equation, or full).
.fsur_rpar_data <- function(rp, design, M) {
  unit_sum <- function(A) {
    if (!isTRUE(design$panel)) return(A)
    out <- rowsum(A, design$unit, reorder = TRUE)
    rownames(out) <- NULL
    out
  }
  K <- length(rp$terms)
  Q <- rp$Q
  Xr <- mq <- Gu <- Eq <- mask <- vector("list", K)
  for (k in seq_len(K)) {
    if (!Q[k]) next
    tk <- rp$terms[[k]]
    Xr[[k]] <- vapply(seq_len(Q[k]), function(q)
      design$X[[k]][[tk$m[q]]][, tk$j[q]], numeric(design$n))
    dim(Xr[[k]]) <- c(design$n, Q[k])
    colnames(Xr[[k]]) <- tk$label
    mq[[k]] <- tk$m
    a <- rep(seq_len(Q[k]), Q[k])
    b <- rep(seq_len(Q[k]), each = Q[k])
    Gu[[k]] <- unit_sum(Xr[[k]][, a, drop = FALSE] *
                          Xr[[k]][, b, drop = FALSE])
    Eq[[k]] <- outer(tk$m, seq_len(M), `==`) * 1
    lo <- lower.tri(diag(Q[k]), diag = TRUE)
    mask[[k]] <- switch(rp$correlated,
                        none = diag(Q[k]) == 1,
                        within = lo & outer(tk$m, tk$m, `==`),
                        full = lo)
  }
  rp[c("Xr", "mq", "Gu", "Eq", "mask")] <- list(Xr, mq, Gu, Eq, mask)
  # Missing responses: the same sums over the rows of each pattern
  rp["Gup"] <- list(if (!is.null(design$miss))
    .fsur_rpar_gup(Xr, design$miss, unit_sum))
  rp
}

# Does the EM of a simulation-engine problem use generalized steps
# (.fsur_sim_gem())? Yes with lognormal or gamma terms, and with the
# Gaussian copula (correlated non-normal terms), whose deviations are not
# linear in L.
.fsur_sim_needs_gem <- function(rp) {
  isTRUE(rp$copula) || any(rp$dists %in% c("ln", "g"))
}

# The draws of a simulation-engine problem (.fsur_sim_draws()), from the
# number of draws, draw type and draw seed of the settings (seed 1 when
# the settings have none, as in internal tests), and whether the EM uses
# generalized steps (lognormal or gamma terms). Analytic problems are
# returned unchanged.
.fsur_sim_setup <- function(rp, G, st) {
  if (is.null(rp) || !identical(rp$engine, "simulation")) return(rp)
  rp <- .fsur_sim_draws(rp, G, st$rpar_draws, st$control$draw_type,
                        st$draw_seed %||% 1L)
  rp$gem <- .fsur_sim_needs_gem(rp)
  rp
}

# The design of `het_var_formula` (heterogeneity in the scales of the
# random parameters) in the rows of `data`: the model matrix without its
# intercept. Without `info` (training) the formula is checked (columns,
# full rank with an intercept added) and the information to rebuild it
# from new data is returned; with `info` the columns are rebuilt with the
# training levels and contrasts (missing values are kept, as NA).
.fsur_het_matrix <- function(f, data, info = NULL) {
  if (is.null(info)) {
    mf <- stats::model.frame(f, data, drop.unused.levels = TRUE)
    tt <- attr(mf, "terms")
    S <- stats::model.matrix(tt, mf)
    info <- list(terms = tt, xlevels = stats::.getXlevels(tt, mf),
                 contrasts = attr(S, "contrasts"), formula = f)
    S <- S[, colnames(S) != "(Intercept)", drop = FALSE]
    if (!ncol(S)) {
      stop("`het_var_formula` has no variables (its intercept is dropped: ",
           "it is the scale itself).", call. = FALSE)
    }
    q <- qr(cbind(1, S))
    if (q$rank < ncol(S) + 1L) {
      stop("The design of `het_var_formula` is rank deficient or has a ",
           "constant column: drop the aliased or constant variables.",
           call. = FALSE)
    }
    info$columns <- colnames(S)
    return(list(S = S, info = info))
  }
  tt <- stats::delete.response(info$terms)
  mf <- tryCatch(
    stats::model.frame(tt, data, xlev = info$xlevels,
                       na.action = stats::na.pass),
    error = function(e) {
      stop("Could not build the `het_var_formula` design from the data: ",
           conditionMessage(e), call. = FALSE)
    })
  S <- stats::model.matrix(tt, mf, contrasts.arg = info$contrasts)
  S <- S[, colnames(S) != "(Intercept)", drop = FALSE]
  if (!identical(colnames(S), info$columns)) {
    stop("The `het_var_formula` design from the data does not have the ",
         "columns of the fit.", call. = FALSE)
  }
  list(S = S, info = info)
}

# The het_var design by unit (constant within each unit with panels).
.fsur_het_units <- function(S, units) {
  if (!isTRUE(units$panel)) {
    rownames(S) <- NULL
    return(S)
  }
  .fsur_unit_matrix(S, units$unit, units$G,
                    "the `het_var_formula` variables")
}

# Rows of the parameter map for the random-parameter scales: SDs without
# correlation (Component<k>:SD:<eq>:<term>), otherwise the free elements of
# the Cholesky factor, packed by column
# (Component<k>:Chol:<eq_a>:<term_a>|<eq_b>:<term_b>); "Shared" with
# shared scales.
.fsur_rpar_map_rows <- function(rp, add) {
  if (is.null(rp)) return(invisible(NULL))
  for (k in if (rp$shared) 1L else seq_along(rp$terms)) {
    if (!rp$Q[k]) next
    tk <- rp$terms[[k]]
    pre <- if (rp$shared) "Shared" else paste0("Component", k)
    comp <- if (rp$shared) NA_integer_ else k
    idx <- which(rp$mask[[k]], arr.ind = TRUE)
    idx <- idx[order(idx[, 2L], idx[, 1L]), , drop = FALSE]
    for (i in seq_len(nrow(idx))) {
      r <- idx[i, 1L]
      cc <- idx[i, 2L]
      nm <- if (rp$correlated == "none") {
        paste0(pre, ":SD:", tk$label[r])
      } else {
        paste0(pre, ":Chol:", tk$label[r], "|", tk$label[cc])
      }
      add(nm, "rpar", comp, tk$equation[r],
          if (r == cc) tk$label[r] else paste0(tk$label[r], "|",
                                               tk$label[cc]),
          nm, r, cc)
    }
    # Heterogeneity in the scales: one coefficient per variable
    for (cn in colnames(rp$Sh)) {
      nm <- paste0(pre, ":HetVar:", cn)
      add(nm, "hetvar", comp, NA_character_, cn, nm)
    }
  }
  invisible(NULL)
}

# Sign normalization (SPEC 3.6, item 3; flexCountReg's .fcr_chol_signs()
# logic): positive SDs, and the columns of each Cholesky factor re-signed
# so that its diagonal is positive. Omega_k = L_k L_k' and the likelihood
# are unchanged.
.fsur_rpar_normalize <- function(theta, map) {
  if (!length(map$rp_all)) return(theta)
  tab <- map$table
  if (identical(map$rp_correlated, "none")) {
    theta[map$rp_all] <- abs(theta[map$rp_all])
    return(theta)
  }
  # Shared scales have the same positions in every class: flip them once
  for (i in unique(map$rp_idx)) {
    if (!length(i)) next
    dg <- i[tab$row[i] == tab$col[i]]
    for (j in dg) {
      if (theta[j] < 0) {
        flip <- i[tab$col[i] == tab$col[j]]
        theta[flip] <- -theta[flip]
      }
    }
  }
  theta
}

# The random-parameter part of a fitted model (model$rpar): the random
# terms of each class, the engine, the correlation structure (and whether
# correlated non-normal terms use the Gaussian copula), Omega_k
# (L_k L_k'; for non-normal terms its diagonal holds the squared scale
# parameters, and with the copula it is the covariance of the latent
# normals), the SDs of the random coefficients and the boundary flags,
# and with the simulation engine the number of draws, the draw type and
# seed and the draw signs of the sign normalization. A term is at the
# boundary when its SD times the SD of its regressor (1 for a constant) is
# below control$rpar_sd_tol times the error SD of its equation.
.fsur_rpar_info <- function(prob, pars, control) {
  rp <- prob$rp
  K <- prob$K
  Omega <- lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    O <- tcrossprod(pars$Lr[[k]])
    dimnames(O) <- list(rp$terms[[k]]$label, rp$terms[[k]]$label)
    O
  })
  names(Omega) <- paste0("Component", seq_len(K))
  bnd <- do.call(rbind, lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    tk <- rp$terms[[k]]
    sx <- apply(rp$Xr[[k]], 2L, stats::sd)
    sx[!is.finite(sx) | sx <= 1e-12] <- 1
    # The SD of each random coefficient (of its distribution)
    dist <- tk$dist
    sd <- vapply(seq_len(nrow(tk)), function(q)
      .fsur_rpar_dist_stats(dist[q],
                            unname(pars$beta[[k]][[tk$m[q]]][tk$j[q]]),
                            sqrt(Omega[[k]][q, q]))[2L], numeric(1))
    rel <- sd * sx / sqrt(diag(pars$Sigma[[k]])[tk$m])
    data.frame(component = k, equation = tk$equation, term = tk$column,
               label = tk$label, distribution = tk$dist, sd = unname(sd),
               relative_sd = unname(rel),
               at_boundary = unname(rel < control$rpar_sd_tol),
               stringsAsFactors = FALSE)
  }))
  rownames(bnd) <- NULL
  out <- list(engine = rp$engine, correlated = rp$correlated,
              copula = isTRUE(rp$copula),
              shared = rp$shared, terms = rp$terms, dists = rp$dists,
              Omega = Omega, boundary = bnd, sd_tol = control$rpar_sd_tol,
              normalized = TRUE)
  if (identical(rp$engine, "simulation")) {
    out$R <- rp$R
    out$draw_type <- rp$draw_type
    out$draw_seed <- rp$draw_seed
    out$signs <- stats::setNames(lapply(seq_len(K), function(k)
      stats::setNames(rp$signs[[k]], rp$terms[[k]]$label)),
      paste0("Component", seq_len(K)))
  }
  out
}
