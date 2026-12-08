# Closed-form conditional maximization steps (SPEC 5.3-5.4).
#
# CM-step 1, regression coefficients of component k given Sigma_k, with unit
# weights v_i = w_i tau_ik and S = Sigma_k^{-1} = (s^{ml}): the GLS normal
# equations, in blocks by equation,
#   A[m, l] = s^{ml} X_m' V X_l,   b[m] = sum_l s^{ml} X_m' V (y_l - o_l).
# The cross-products do not depend on Sigma, so they are computed once per
# set of weights (.fsur_gls_cache) and reused by every Sigma
# (.fsur_gls_solve). No per-unit block-diagonal design is ever formed.

# Weighted cross-products of component k. `adj` (n x M) is subtracted
# from the responses: Z b_hat with random parameters (SPEC 5.9). `Y`
# replaces the responses (missing responses imputed by the E-step).
.fsur_gls_cache <- function(prob, k, v, adj = NULL, Y = NULL) {
  M <- prob$M
  sv <- sqrt(v)
  Xs <- lapply(prob$X[[k]], function(Xm) Xm * sv)
  Ys <- (Y %||% prob$Y) - vapply(prob$offset[[k]], identity,
                                 numeric(prob$n))
  if (!is.null(adj)) Ys <- Ys - adj
  Ys <- Ys * sv
  dim(Ys) <- c(prob$n, M)
  XX <- vector("list", M * M)
  dim(XX) <- c(M, M)
  XY <- XX
  for (m in seq_len(M)) {
    for (l in seq_len(M)) {
      if (l >= m) XX[[m, l]] <- crossprod(Xs[[m]], Xs[[l]]) else
        XX[[m, l]] <- t(XX[[l, m]])
      XY[[m, l]] <- crossprod(Xs[[m]], Ys[, l])
    }
  }
  p <- vapply(Xs, ncol, integer(1))
  list(XX = XX, XY = XY, p = p, M = M,
       start = cumsum(c(0L, p))[seq_len(M)])
}

# The GLS normal equations A beta = b of one component for a given Sigma
# (beta stacked by equation). With serial correlation (`cache$types`, one
# cache per gap type with its c(h)), the sum of the types' systems with
# covariance Sigma * c(h).
.fsur_gls_system <- function(cache, Sigma) {
  if (!is.null(cache$types)) {
    sys <- lapply(cache$types, function(ct)
      .fsur_gls_system(ct, Sigma * ct$cmat))
    return(list(A = Reduce(`+`, lapply(sys, `[[`, "A")),
                b = Reduce(`+`, lapply(sys, `[[`, "b"))))
  }
  M <- cache$M
  P <- sum(cache$p)
  Sinv <- chol2inv(chol(Sigma))
  A <- matrix(0, P, P)
  b <- numeric(P)
  for (m in seq_len(M)) {
    im <- cache$start[m] + seq_len(cache$p[m])
    for (l in seq_len(M)) {
      il <- cache$start[l] + seq_len(cache$p[l])
      if (Sinv[m, l] != 0) {
        A[im, il] <- Sinv[m, l] * cache$XX[[m, l]]
        b[im] <- b[im] + Sinv[m, l] * cache$XY[[m, l]]
      }
    }
  }
  list(A = A, b = b)
}

# Solve a symmetric positive (semi)definite system by its Cholesky factor,
# with a QR solution when it is not numerically positive definite.
.fsur_spd_solve <- function(A, b) {
  R <- tryCatch(chol(A), error = function(e) NULL)
  if (!is.null(R)) return(backsolve(R, forwardsolve(t(R), b)))
  qr.solve(A, b)
}

# Solve the GLS normal equations for a given Sigma (returns beta by
# equation).
.fsur_gls_solve <- function(cache, Sigma, eq_names = NULL) {
  sys <- .fsur_gls_system(cache, Sigma)
  coefs <- .fsur_spd_solve(sys$A, sys$b)
  .fsur_split_beta(coefs, cache)
}

.fsur_split_beta <- function(coefs, cache) {
  lapply(seq_len(cache$M), function(m) {
    out <- coefs[cache$start[m] + seq_len(cache$p[m])]
    names(out) <- rownames(cache$XX[[m, m]])
    out
  })
}

# CM-step 1 for all components: the regression coefficients given the
# covariance matrices, by component when nothing links the components;
# otherwise (shared coefficients, restrictions) as one stacked system in
# the free coefficients theta_reg, with beta_full = B theta_reg + c:
#   (B' A B) theta_reg = B' (b - A c),  A = blockdiag(A_k),  b = (b_k).
# `caches` holds the weighted cross-products of each component.
.fsur_cm_beta <- function(prob, caches, Sigma) {
  K <- prob$K
  map <- prob$map
  # Smooth terms: the penalty is added to the normal equations, which
  # then maximize the expected complete-data log-likelihood minus the
  # penalty (penalized conditional maximization)
  Sp <- prob$pen$Sfull
  lasso <- !is.null(prob$lasso) && prob$lasso$lambda > 0
  if (map$simple && is.null(Sp) && !lasso) {
    return(lapply(seq_len(K), function(k)
      .fsur_gls_solve(caches[[k]], Sigma[[k]])))
  }
  sys <- lapply(seq_len(K), function(k)
    .fsur_gls_system(caches[[k]], Sigma[[k]]))
  # The full coefficients are ordered by component, then equation, as the
  # stacked systems
  P <- vapply(sys, function(s) length(s$b), integer(1))
  start <- cumsum(c(0L, P))
  # The L1 penalty (`penalty`): coordinate descent on the stacked system
  if (lasso) return(.fsur_cm_beta_lasso(prob, sys, P, start, caches, Sp))
  if (map$simple) {
    return(lapply(seq_len(K), function(k) {
      i <- start[k] + seq_len(P[k])
      .fsur_split_beta(.fsur_spd_solve(sys[[k]]$A + Sp[i, i, drop = FALSE],
                                       sys[[k]]$b), caches[[k]])
    }))
  }
  BAB <- 0
  rhs <- 0
  for (k in seq_len(K)) {
    i <- start[k] + seq_len(P[k])
    Bk <- map$B[i, , drop = FALSE]
    AB <- sys[[k]]$A %*% Bk
    BAB <- BAB + crossprod(Bk, AB)
    rhs <- rhs + crossprod(Bk, sys[[k]]$b - sys[[k]]$A %*% map$c_full[i])
  }
  if (!is.null(Sp)) {
    BAB <- BAB + crossprod(map$B, Sp %*% map$B)
    rhs <- rhs - crossprod(map$B, Sp %*% map$c_full)
  }
  th <- .fsur_spd_solve(BAB, drop(rhs))
  bf <- drop(map$B %*% th) + map$c_full
  lapply(seq_len(K), function(k)
    .fsur_split_beta(bf[start[k] + seq_len(P[k])], caches[[k]]))
}

# Clip the eigenvalues of a covariance matrix to [lo, hi] (Ingrassia 2004).
# The clipped matrix is the constrained maximizer of the Gaussian
# likelihood, so ECM remains monotone. Returns the matrix and whether the
# bound was active.
.fsur_eigen_bound <- function(S, lo, hi) {
  ev <- eigen(.fsur_sym(S), symmetric = TRUE)
  val <- ev$values
  active <- any(val < lo) || any(val > hi)
  if (active) {
    val <- pmin(pmax(val, lo), hi)
    S2 <- ev$vectors %*% (val * t(ev$vectors))
    dimnames(S2) <- dimnames(S)
    S <- .fsur_sym(S2)
  }
  list(Sigma = S, active = active)
}

# CM-step 2: covariance matrices given the regression coefficients.
# `V` is the n x K matrix of row weights w_i tau_ik. Applies the covariance
# structure and the eigenvalue bound [lo, hi]. With random parameters
# (`rpm`, the moments of the E-step, and `Vu`, the G x K unit weights) the
# residuals are adjusted for b_hat and the expected cross-products of the
# random part, sum_u w_u tau_uk P_u, are added (SPEC 5.9). With missing
# responses, `imp` (.fsur_impute()) gives each class's imputed responses
# and the extra expected cross-products of the missing ones. With
# heavy-tailed classes, `rw` (n x K) multiplies the weights of the
# residuals' cross-products (the latent precisions of the E-step), not
# those of the denominators or of the extra cross-products. `Sigma0`, the
# current covariances, warm-starts the iterative steps of EVE and VVE.
.fsur_sigma_update <- function(prob, beta, V, structure, lo, hi,
                               rpm = NULL, Vu = NULL, imp = NULL,
                               rw = NULL, Sigma0 = NULL, sk = NULL) {
  K <- prob$K
  M <- prob$M
  # Skewed classes (`sk`, their E-step components): the skewness first,
  # then the expected cross-products given it (.fsur_skew_scatter())
  skew <- if (!is.null(sk)) vector("list", K)
  cp <- lapply(seq_len(K), function(k) {
    Yk <- if (is.null(imp)) prob$Y else imp[[k]]$Y
    E <- Yk - .fsur_means(beta[[k]], prob$X[[k]], prob$offset[[k]], prob$n)
    if (!is.null(sk)) {
      sc <- .fsur_skew_scatter(E, V[, k], sk[[k]])
      skew[[k]] <<- sc$delta
      return(sc$cp)
    }
    ex <- if (is.null(imp)) 0 else imp[[k]]$extra
    if (is.null(rpm) || is.null(rpm[[k]])) {
      vk <- if (is.null(rw)) V[, k] else V[, k] * rw[, k]
      return(crossprod(E * sqrt(vk)) + ex)
    }
    E <- E - rpm[[k]]$ZB
    crossprod(E * sqrt(V[, k])) +
      matrix(colSums(Vu[, k] * .fsur_rpar_P(prob, k, rpm[[k]])), M, M) + ex
  })
  wk <- colSums(V)
  # Eigen-decomposition families: their closed-form or alternating step;
  # a covariance with an eigenvalue below the bound ends the run as
  # degenerate (clipping would leave the family)
  if (.fsur_is_eig(structure)) {
    S <- .fsur_eig_cm(cp, wk, structure, Sigma0 = Sigma0)
    bad <- vapply(S, function(s) {
      ev <- eigen(s, symmetric = TRUE, only.values = TRUE)$values
      !all(is.finite(ev)) || min(ev) < lo
    }, logical(1))
    for (k in seq_len(K)) {
      dimnames(S[[k]]) <- list(prob$map$eq_names, prob$map$eq_names)
    }
    return(list(Sigma = S, active = bad, degenerate = any(bad),
                skew = skew))
  }
  S <- if (structure %in% c("equal", "diagonal_equal")) {
    pooled <- Reduce(`+`, cp) / sum(wk)
    rep(list(pooled), K)
  } else {
    lapply(seq_len(K), function(k) cp[[k]] / wk[k])
  }
  if (structure %in% c("diagonal", "diagonal_equal")) {
    S <- lapply(S, function(s) diag(diag(s), M))
  }
  active <- logical(K)
  for (k in seq_len(K)) {
    b <- .fsur_eigen_bound(S[[k]], lo, hi)
    S[[k]] <- b$Sigma
    dimnames(S[[k]]) <- list(prob$map$eq_names, prob$map$eq_names)
    active[k] <- b$active
  }
  list(Sigma = S, active = active, skew = skew)
}

# Posteriors of the rows from those of the units (G x K -> n x K).
.fsur_row_tau <- function(tau, prob) {
  if (isTRUE(prob$panel)) tau[prob$unit, , drop = FALSE] else tau
}

# CM-step 3, membership. `V` is the G x K matrix of w_g tau_gk (units). With
# constant proportions (a symmetric `~ 1` specification),
# pi_k = sum_i w_i tau_ik / sum_i w_i in closed form, returned as log
# proportions (.fsur_pack() takes them relative to the reference).
# Otherwise the multinomial logit with soft targets is maximized by Newton
# steps from `gamma0` (.fsur_membership_newton()). The result has an
# attribute "ridge": whether a ridge was added to a Hessian that was not
# positive definite.
.fsur_gamma_update <- function(prob, V, gamma0 = NULL) {
  if (!isFALSE(prob$constant_mix)) {
    pk <- colSums(V) / sum(prob$wu %||% prob$w)
    lp <- log(pmax(pk, .Machine$double.xmin))
    out <- lapply(seq_len(prob$K), function(k)
      stats::setNames(lp[k], prob$map$mem_cols[[k]]))
    attr(out, "ridge") <- FALSE
    return(out)
  }
  .fsur_membership_newton(prob, V, gamma0)
}

# Newton-Raphson for the membership logit with soft targets (SPEC 5.5):
# maximize Q(gamma) = sum_i sum_k V_ik log pi_ik over the coefficients of
# the non-reference logits. With s_i = sum_k V_ik, the gradient of logit k
# is W_k' (V_k - s pi_k) and the negative Hessian has blocks
# W_k' diag(s pi_k (delta_kl - pi_l)) W_l, built from the per-logit
# designs. Each step is halved until Q does not decrease; a tiny ridge is
# added only when the negative Hessian is not positive definite.
.fsur_membership_newton <- function(prob, V, gamma0 = NULL, tol = 1e-12) {
  K <- prob$K
  map <- prob$map
  ref <- map$ref
  ks <- setdiff(seq_len(K), ref)
  cols <- map$mem_cols
  q <- vapply(ks, function(k) length(cols[[k]]), integer(1))
  pos <- split(seq_len(sum(q)), rep(seq_along(ks), q))
  s <- rowSums(V)
  to_list <- function(g) {
    out <- lapply(seq_len(K), function(k)
      stats::setNames(numeric(length(cols[[k]])), cols[[k]]))
    for (j in seq_along(ks)) out[[ks[j]]][] <- g[pos[[j]]]
    out
  }
  log_pi <- function(g) .fsur_log_prior(NULL, prob, to_list(g))
  g <- if (is.null(gamma0)) numeric(sum(q)) else
    unlist(lapply(ks, function(k) gamma0[[k]]), use.names = FALSE)
  lp <- log_pi(g)
  Q <- sum(V * lp)
  ridge <- FALSE
  for (it in seq_len(prob$mem_maxit %||% 50L)) {
    P <- exp(lp)
    grad <- unlist(lapply(seq_along(ks), function(j) {
      k <- ks[j]
      drop(crossprod(prob$W[[k]], V[, k] - s * P[, k]))
    }))
    H <- matrix(0, sum(q), sum(q))
    for (j in seq_along(ks)) {
      for (l in seq_len(j)) {
        kj <- ks[j]
        kl <- ks[l]
        d <- s * P[, kj] * ((kj == kl) - P[, kl])
        B <- crossprod(prob$W[[kj]] * d, prob$W[[kl]])
        H[pos[[j]], pos[[l]]] <- B
        if (l != j) H[pos[[l]], pos[[j]]] <- t(B)
      }
    }
    R <- tryCatch(chol(H), error = function(e) NULL)
    if (is.null(R)) {
      ridge <- TRUE
      H <- H + diag(1e-8 * max(1, mean(abs(diag(H)))), nrow(H))
      R <- tryCatch(chol(H), error = function(e) NULL)
      if (is.null(R)) break
    }
    step <- backsolve(R, forwardsolve(t(R), grad))
    t_step <- 1
    improved <- FALSE
    for (h in 1:30) {
      g_new <- g + t_step * step
      lp_new <- log_pi(g_new)
      Q_new <- sum(V * lp_new)
      if (is.finite(Q_new) && Q_new >= Q) {
        improved <- TRUE
        break
      }
      t_step <- t_step / 2
    }
    if (!improved) break
    gain <- Q_new - Q
    g <- g_new
    lp <- lp_new
    Q <- Q_new
    if (gain <= tol * (abs(Q) + 1)) break
  }
  out <- to_list(g)
  attr(out, "ridge") <- ridge
  out
}
