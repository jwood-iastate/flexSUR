# Observed information, covariance matrices of the estimates (normal,
# robust, cluster-robust, bootstrap) and the delta method to the natural
# scale.

# Hessian of the log-likelihood: the numerical Jacobian of the analytic
# gradient, by maxLik::numericHessian() or numDeriv::jacobian().
.fsur_hessian <- function(theta, prob, method = c("maxLik", "numDeriv")) {
  method <- match.arg(method)
  gr <- function(t) .fsur_gradient(t, prob)
  H <- if (method == "maxLik") {
    maxLik::numericHessian(f = function(t) .fsur_loglik(t, prob),
                           grad = gr, t0 = theta)
  } else {
    if (!requireNamespace("numDeriv", quietly = TRUE)) {
      stop("`hessian_method = \"numDeriv\"` needs the numDeriv package.",
           call. = FALSE)
    }
    numDeriv::jacobian(gr, theta)
  }
  H <- .fsur_sym(H)
  dimnames(H) <- list(prob$map$names, prob$map$names)
  H
}

# Inverse of the observed information -H. When -H is not positive
# definite, the covariance is NA and a warning names the parameters that
# load most on the offending directions.
.fsur_info_inverse <- function(H, warn = TRUE) {
  nm <- colnames(H)
  R <- tryCatch(chol(-H), error = function(e) NULL)
  ev <- eigen(-H, symmetric = TRUE)
  cond <- if (min(ev$values) > 0) max(ev$values) / min(ev$values) else Inf
  if (!is.null(R) && is.finite(cond)) {
    V <- chol2inv(R)
    dimnames(V) <- list(nm, nm)
    return(list(V = V, pd = TRUE, condition = cond, offending = character(0)))
  }
  tol <- max(abs(ev$values)) * 1e-10
  bad <- which(ev$values <= tol)
  load <- abs(ev$vectors[, bad, drop = FALSE])
  offending <- unique(nm[apply(load, 2L, which.max)])
  if (warn) {
    warning("The observed information matrix is not positive definite, so ",
            "the standard errors are NA. The likelihood is flat or not at a ",
            "maximum in a direction involving: ", toString(offending), ".",
            call. = FALSE)
  }
  V <- matrix(NA_real_, length(nm), length(nm), dimnames = list(nm, nm))
  list(V = V, pd = FALSE, condition = cond, offending = offending)
}

# Cluster ids of the analysis rows: a data frame with one column per
# clustering dimension (adapted from flexCountReg's .fcr_cluster_frame(),
# MIT). `cluster` is a one-sided formula, column names, or a vector (or data
# frame of vectors) with one value per row of `data` or per analysis row.
.fsur_cluster_frame <- function(cluster, data, rows_used) {
  n <- length(rows_used)
  if (inherits(cluster, "formula")) {
    labs <- attr(stats::terms(cluster), "term.labels")
    if (!length(labs)) {
      stop("`cluster` must name at least one variable, as in ~ site.",
           call. = FALSE)
    }
    if (is.null(data)) {
      stop("A `cluster` formula needs the data; give `cluster` as a vector ",
           "with one value per row used in estimation.", call. = FALSE)
    }
    miss <- setdiff(all.vars(cluster), names(data))
    if (length(miss)) {
      stop("Cluster variable(s) not found in the data: ", toString(miss),
           ".", call. = FALSE)
    }
    cf <- lapply(labs, function(l)
      eval(str2lang(l), data, environment(cluster))[rows_used])
    names(cf) <- labs
  } else if (is.character(cluster) && !is.null(data) &&
             all(cluster %in% names(data)) && length(cluster) < n) {
    cf <- lapply(cluster, function(v) data[[v]][rows_used])
    names(cf) <- cluster
  } else {
    cl <- if (is.data.frame(cluster)) as.list(cluster) else list(cluster)
    n_data <- if (!is.null(data)) nrow(data) else NA
    cf <- lapply(cl, function(v) {
      if (!is.null(dim(v))) v <- NULL
      if (length(v) == n_data && !is.na(n_data)) return(v[rows_used])
      if (length(v) == n) return(v)
      stop("`cluster` must be a one-sided formula, column name(s) of ",
           "`data`, or a vector with one value per row of `data` (or per ",
           "row used in estimation, ", n, ").", call. = FALSE)
    })
    names(cf) <- if (is.data.frame(cluster)) names(cluster) else "cluster"
  }
  bad <- vapply(cf, anyNA, logical(1))
  if (any(bad)) {
    stop("Cluster variable(s) ", toString(names(cf)[bad]), " have missing ",
         "values in rows used in estimation.", call. = FALSE)
  }
  as.data.frame(cf, stringsAsFactors = FALSE, optional = TRUE)
}

# Cluster-robust covariance from weighted unit scores U, the bread B (the
# inverse of the negative Hessian) and the cluster ids of each unit
# (adapted from flexCountReg's .fcr_cluster_vcov(), MIT). One-way:
#   V = B M B,  M = G / (G - 1) sum_g S_g S_g',  S_g = sum_{i in g} U_i.
# Multiway (Cameron, Gelbach and Miller 2011): the sum over non-empty sets S
# of clustering dimensions of (-1)^(|S| + 1) V_S, with V_S clustered on the
# intersection of the dimensions in S.
.fsur_cluster_vcov <- function(U, B, cf) {
  ids <- lapply(cf, as.character)
  D <- length(ids)
  V <- matrix(0, ncol(U), ncol(U))
  n_cl <- integer(0)
  for (s in seq_len(D)) {
    for (S in utils::combn(D, s, simplify = FALSE)) {
      g <- do.call(paste, c(ids[S], sep = "\r"))
      Sg <- rowsum(U, g, reorder = FALSE)
      G <- nrow(Sg)
      adj <- if (G > 1) G / (G - 1) else 1
      V <- V + (-1)^(s + 1) * adj * (B %*% crossprod(Sg) %*% B)
      if (s == 1L) n_cl <- c(n_cl, G)
    }
  }
  names(n_cl) <- names(cf)
  V <- .fsur_sym(V)
  dimnames(V) <- list(colnames(U), colnames(U))
  attr(V, "n_clusters") <- n_cl
  V
}

# Cluster ids of the units: the clusters of the rows, which must be
# constant within each unit (units are nested in clusters).
.fsur_unit_clusters <- function(cf, prob) {
  if (!isTRUE(prob$panel)) return(cf)
  first <- match(seq_len(prob$G), prob$unit)
  out <- cf[first, , drop = FALSE]
  for (j in seq_along(cf)) {
    if (any(as.character(cf[[j]]) != as.character(out[[j]])[prob$unit])) {
      stop("With `group_var`, the clusters must contain whole units: ",
           "cluster variable `", names(cf)[j], "` varies within a unit. ",
           "Units are already the independent observations of ",
           "stderr = \"robust\".", call. = FALSE)
    }
  }
  rownames(out) <- NULL
  out
}

# The meat of the robust sandwich from the weighted unit scores U = w s
# (as in flexCountReg): frequency weights (each unit stands for w copies)
# give sum_g w_g s_g s_g'; sampling weights give sum_g (w_g s_g)(w_g s_g)'
# times G / (G - 1) for the G units with a positive weight.
.fsur_meat <- function(U, wu = NULL, weight_type = "frequency") {
  if (is.null(wu)) return(crossprod(U))
  keep <- wu > 0
  if (identical(weight_type, "sampling")) {
    g <- sum(keep)
    return(crossprod(U[keep, , drop = FALSE]) * (if (g > 1) g / (g - 1) else
      1))
  }
  if (all(wu == 1)) return(crossprod(U))
  crossprod(U[keep, , drop = FALSE] / sqrt(wu[keep]))
}

# Covariance of theta of a given type from the stored pieces.
.fsur_vcov_theta <- function(type, B, U, cf = NULL, wu = NULL,
                             weight_type = "frequency") {
  switch(type,
    normal = B,
    robust = {
      V <- .fsur_sym(B %*% .fsur_meat(U, wu, weight_type) %*% B)
      dimnames(V) <- dimnames(B)
      V
    },
    cluster = .fsur_cluster_vcov(U, B, cf),
    none = B * NA_real_
  )
}

# Natural-scale covariance by the delta method.
.fsur_delta <- function(V, J) {
  out <- J %*% V %*% t(J)
  out <- .fsur_sym(out)
  dimnames(out) <- list(rownames(J), rownames(J))
  out
}

# Nonparametric bootstrap of units. Each replicate refits the model to a
# resample of the units by ECM: with one component from the estimates;
# with several, from the estimates and control$boot_starts - 1 perturbed
# starts (the posteriors of the estimates on the resample, mixed with
# Dirichlet noise), keeping the best. Replicate labels are aligned with the
# original posteriors (.fsur_align). With frequency weights, the sum(w)
# units the weights stand for are resampled: each unit's new frequency is
# drawn from Multinomial(sum(w), w / sum(w)) (as in flexCountReg), and the
# units drawn at least once are refitted with those frequencies. Returns
# the replicate matrices of theta and of the natural-scale parameters (NA
# rows for failed replicates).
.fsur_bootstrap <- function(theta, prob, control, B, seed) {
  p <- length(theta)
  K <- prob$K
  G <- prob$G %||% prob$n
  th <- matrix(NA_real_, B, p, dimnames = list(NULL, prob$map$names))
  nat <- matrix(NA_real_, B, length(prob$map$natural),
                dimnames = list(NULL, prob$map$natural))
  freq <- isTRUE(prob$weighted)
  rng <- .fsur_with_seed(seed, list(
    idx = lapply(seq_len(B), function(b) {
      if (!freq) return(sample.int(G, G, replace = TRUE))
      f <- round(prob$wu)
      as.vector(stats::rmultinom(1L, sum(f), f / sum(f)))
    }),
    seeds = sample.int(.Machine$integer.max, B)))
  tau0 <- .fsur_eval(theta, prob)$tau
  # Every replicate's resample and seed are drawn above, so the replicates
  # may run on parallel workers (lcsur_control(cores = )) without changing
  # results
  one <- function(b) {
    if (freq) {
      cnt <- rng$idx[[b]]
      i <- which(cnt > 0)
      pb <- .fsur_subset_problem(prob, i, cnt[i])
    } else {
      i <- rng$idx[[b]]
      pb <- .fsur_subset_problem(prob, i)
    }
    res <- tryCatch({
      if (K == 1L) {
        cache <- if (is.null(pb$rp)) .fsur_gls_cache(pb, 1L, pb$w)
        .fsur_ecm(theta, pb, control, control$em_maxit, cache)
      } else {
        starts <- c(list(theta), .fsur_with_seed(rng$seeds[b], lapply(
          seq_len(control$boot_starts - 1L), function(s) {
            Gm <- matrix(stats::rgamma(pb$G * K, shape = 1), pb$G, K)
            tau <- 0.5 * tau0[i, , drop = FALSE] + 0.5 * Gm / rowSums(Gm)
            V <- pb$w * .fsur_row_tau(tau, pb)
            beta <- .fsur_cm_beta(pb, lapply(seq_len(K), function(k)
              .fsur_gls_cache(pb, k, V[, k])),
              .fsur_unpack(theta, prob$map)$Sigma)
            Sigma <- .fsur_sigma_update(pb, beta, V, pb$structure,
                                        pb$eig_lo, pb$eig_hi)$Sigma
            p0 <- .fsur_unpack(theta, prob$map)
            .fsur_pack(beta, Sigma, pb$map,
                       .fsur_gamma_update(pb, pb$wu * tau), p0$Lr, p0$phi,
                       p0$tail,
                       if (!is.null(pb$cw)) .fsur_cw_update(pb, V))
          })))
        runs <- lapply(starts, function(s)
          .fsur_ecm(s, pb, control, control$em_maxit))
        ll <- vapply(runs, function(r)
          if (r$status %in% c("degenerate", "error")) -Inf else r$loglik,
          numeric(1))
        if (!any(is.finite(ll))) NULL else runs[[which.max(ll)]]
      }
    }, error = function(e) NULL)
    out <- list(theta = NULL, ambiguous = FALSE)
    if (!is.null(res) && is.finite(res$loglik) &&
        !res$status %in% c("degenerate", "error")) {
      tb <- res$theta
      # Exchangeable components only: with an asymmetric specification the
      # labels are fixed by the specification itself
      if (K > 1L && isTRUE(prob$symmetric)) {
        al <- .fsur_align(tau0, .fsur_eval(tb, prob)$tau)
        tb <- .fsur_permute(tb, prob$map, al$perm)
        out$ambiguous <- isTRUE(al$ambiguous)
      }
      out$theta <- .fsur_rpar_normalize(tb, prob$map)
    }
    out
  }
  pool <- .fsur_pool_open(control$cores, B)
  on.exit(.fsur_pool_close(pool), add = TRUE)
  reps <- .fsur_lapply(seq_len(B), one, pool = pool)
  ambiguous <- vapply(reps, `[[`, logical(1), "ambiguous")
  for (b in seq_len(B)) {
    if (is.null(reps[[b]]$theta)) next
    th[b, ] <- reps[[b]]$theta
    nat[b, ] <- .fsur_natural(reps[[b]]$theta, prob$map)
  }
  list(theta = th, natural = nat, failures = sum(!stats::complete.cases(th)),
       n_ambiguous = sum(ambiguous), seed = seed, B = B)
}

# The training problem restricted to (resampled) units `i`: the rows of
# those units (a unit drawn twice becomes two units), with the units'
# weights, or the frequencies `wu` when given (frequency-weight bootstrap).
.fsur_subset_problem <- function(prob, i, wu = NULL) {
  pb <- prob
  rows <- if (isTRUE(prob$panel)) unlist(prob$unit_rows[i], use.names = FALSE)
    else i
  pb$X <- lapply(prob$X, function(Xk) lapply(Xk, function(Xm)
    Xm[rows, , drop = FALSE]))
  pb$offset <- lapply(prob$offset, function(ok) lapply(ok, function(o)
    o[rows]))
  pb$Y <- prob$Y[rows, , drop = FALSE]
  if (!is.null(prob$miss)) pb$miss <- .fsur_miss_rows(prob$miss, rows)
  if (!is.null(prob$cw)) pb$cw$X <- prob$cw$X[rows, , drop = FALSE]
  if (!is.null(prob$ar)) pb$ar <- .fsur_ar_rows(prob$ar, rows)
  if (!is.null(prob$W)) {
    pb$W <- lapply(prob$W, function(Wk) Wk[i, , drop = FALSE])
  }
  pb$wu <- if (is.null(wu)) (prob$wu %||% prob$w)[i] else as.numeric(wu)
  pb$n <- length(rows)
  pb$G <- length(i)
  pb$unit <- if (isTRUE(prob$panel))
    rep(seq_along(i), lengths(prob$unit_rows[i])) else seq_along(i)
  pb$w <- pb$wu[pb$unit]
  if (isTRUE(prob$panel)) pb$unit_rows <- split(seq_len(pb$n), pb$unit)
  if (!is.null(prob$rp)) {
    pb$rp$Xr <- lapply(prob$rp$Xr, function(x)
      if (!is.null(x)) x[rows, , drop = FALSE])
    pb$rp$Gu <- lapply(prob$rp$Gu, function(x)
      if (!is.null(x)) x[i, , drop = FALSE])
    pb$rp$Gup <- if (!is.null(pb$miss)) {
      .fsur_rpar_gup(pb$rp$Xr, pb$miss, function(A) .fsur_unit_sum(A, pb))
    }
    # Simulation engine: each resampled unit keeps its draws
    if (!is.null(prob$rp$Zs)) {
      pb$rp$Zs <- lapply(prob$rp$Zs, function(z) z[i, , drop = FALSE])
    }
  }
  pb
}
