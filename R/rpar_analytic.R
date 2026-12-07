# Random parameters, analytic engine (normal terms; SPEC 5.9).
#
# For unit u with rows t and class k, write b_u = L v_u with
# v_u ~ N(0, I_Q) (L = L_k, Omega_k = L L', possibly singular), the
# residuals of the rows r_t = y_t - X_tk beta_k, A = I_T (x) Sigma_k and
# Z the stacked random-term design of the unit. With
#   C = I_Q + L' Z' A^{-1} Z L,   s = L' Z' A^{-1} r,
# Woodbury and the matrix determinant lemma give, without forming the
# T M x T M covariance V = A + Z Omega Z',
#   log|V| = T log|Sigma| + log|C|,   r' V^{-1} r = r' A^{-1} r - s' C^{-1} s,
# so the unit's log-density is the sum of its rows' log-densities without
# random parameters plus -log|C| / 2 + s' C^{-1} s / 2. Z' A^{-1} Z and
# Z' A^{-1} r are built from per-unit sums: with x_tq the regressor of
# random term q (in equation m_q), Z' A^{-1} Z = G_u o S_Q, where
# G_u = sum_t x_t x_t' and S_Q = Sigma^{-1}[m, m], and
# (Z' A^{-1} r)_q = sum_t x_tq (Sigma^{-1} r_t)_{m_q}.
#
# The conditional moments are E[v | y, k] = C^{-1} s, Var(v | y, k) =
# C^{-1}, so b_hat = L C^{-1} s and V_hat = L C^{-1} L'. The gradient
# follows from the Fisher identity, E[d log p(y, v, k) / d theta | y, k],
# and the CM-steps are those of the EM for mixtures of linear mixed models
# (Laird and Ware 1982; Celeux, Martin and Lavergne 2005) with the SUR
# blocks of SPEC 5.3.

# Per-unit moments of class k: the log-density correction (G), v_hat and
# b_hat (G x Q), Var(v | y) = C^{-1} and V_hat (G x Q^2, column-major),
# h_u = Z' A^{-1} r (G x Q) and G_u o S_Q (G x Q^2). `comp` holds the
# residual quantities of the rows (.fsur_component()), `LS` the Cholesky
# factor of Sigma_k and `Lr` that of Omega_k.
.fsur_rpar_moments <- function(prob, k, comp, LS, Lr, cu = NULL) {
  rp <- prob$rp
  Q <- rp$Q[k]
  G <- prob$G %||% prob$n
  Sinv <- chol2inv(t(LS))
  mq <- rp$mq[[k]]
  H <- .fsur_unit_sum(rp$Xr[[k]] * comp$U[, mq, drop = FALSE], prob)
  M1 <- .fsur_rpar_M1(prob, k, Sinv, comp$pt)
  # Heterogeneous scales, b_u = c_u L v_u: the unit's Z' A^{-1} r and
  # Z' A^{-1} Z enter as c_u h_u and c_u^2 (G_u o S_Q), so everything in
  # terms of v (and the scores of L) is unchanged; b_hat and V_hat are
  # scaled back below
  if (!is.null(cu)) {
    H <- H * cu
    M1 <- M1 * cu^2
  }
  # vec(L' M L) = (L' (x) L') vec(M); s' = h' L
  A <- M1 %*% t(kronecker(t(Lr), t(Lr)))
  S <- H %*% Lr
  if (Q == 1L) {
    C <- 1 + A[, 1L]
    vhat <- S / C
    Cinv <- matrix(1 / C, ncol = 1L)
    logdet <- log(C)
    quad <- S[, 1L] * vhat[, 1L]
  } else {
    ker <- if (.fsur_use_r()) .fsur_rpar_kernel_r(A, S) else
      .fsur_rpar_kernel_c(A, S)
    vhat <- ker$vhat
    Cinv <- ker$Cinv
    logdet <- ker$logdet
    quad <- ker$quad
  }
  bhat <- vhat %*% t(Lr)
  Vhat <- Cinv %*% t(kronecker(Lr, Lr))
  if (!is.null(cu)) {
    bhat <- bhat * cu
    Vhat <- Vhat * cu^2
  }
  list(corr = -0.5 * logdet + 0.5 * quad, vhat = vhat, Cinv = Cinv,
       bhat = bhat, Vhat = Vhat, H = H, M1 = M1, Sinv = Sinv, Q = Q)
}

# The loop of .fsur_rpar_moments() over units (two or more random terms),
# in R: per unit, C = I + A_u, its Cholesky factor, v_hat = C^{-1} s_u,
# C^{-1}, log|C| and s_u' v_hat. The reference implementation of the
# compiled kernel .fsur_rpar_kernel_c() (src/kernels.cpp), which the tests
# compare with it (and which the option flexSUR.reference_r = TRUE
# selects).
.fsur_rpar_kernel_r <- function(A, S) {
  G <- nrow(S)
  Q <- ncol(S)
  vhat <- matrix(0, G, Q)
  Cinv <- matrix(0, G, Q * Q)
  logdet <- quad <- numeric(G)
  I <- diag(Q)
  for (u in seq_len(G)) {
    R <- chol(I + matrix(A[u, ], Q, Q))
    v <- backsolve(R, forwardsolve(t(R), S[u, ]))
    vhat[u, ] <- v
    Cinv[u, ] <- chol2inv(R)
    logdet[u] <- 2 * sum(log(diag(R)))
    quad[u] <- sum(S[u, ] * v)
  }
  list(vhat = vhat, Cinv = Cinv, logdet = logdet, quad = quad)
}

# Z b_hat of the rows of class k (n x M): the random deviations of each
# row's unit times the row's regressors, by equation.
.fsur_rpar_zb <- function(prob, k, bhat) {
  rp <- prob$rp
  B <- if (isTRUE(prob$panel)) bhat[prob$unit, , drop = FALSE] else bhat
  (rp$Xr[[k]] * B) %*% rp$Eq[[k]]
}

# Unit sums P_u = sum_t Z_t V_hat_u Z_t' (G x M^2): the expected
# cross-products of the random part of the errors, by equation; with
# pattern `p` (missing responses) the sums over the unit's rows of that
# pattern.
.fsur_rpar_P <- function(prob, k, mom, p = NULL) {
  Eq <- prob$rp$Eq[[k]]
  Gk <- if (is.null(p)) prob$rp$Gu[[k]] else prob$rp$Gup[[k]][[p]]
  (Gk * mom$Vhat) %*% t(kronecker(t(Eq), t(Eq)))
}

# Z' A^{-1} Z of each unit (G x Q^2, column-major): G_u o S_Q with
# S_Q = Sigma^{-1}[m, m]; with missing responses (`pt`, the per-pattern
# terms of .fsur_pattern_terms()) the sum over patterns of the pattern's
# regressor sums times its embedded precision.
.fsur_rpar_M1 <- function(prob, k, Sinv, pt = NULL) {
  rp <- prob$rp
  mq <- rp$mq[[k]]
  G <- prob$G %||% prob$n
  if (is.null(pt)) {
    return(rp$Gu[[k]] * rep(as.vector(Sinv[mq, mq, drop = FALSE]),
                            each = G))
  }
  M1 <- 0
  for (p in seq_along(pt)) {
    M1 <- M1 + rp$Gup[[k]][[p]] *
      rep(as.vector(pt[[p]]$P[mq, mq, drop = FALSE]), each = G)
  }
  M1
}

# Scores of the elements of L_k (G x Q^2, column-major), from the Fisher
# identity with b = L v:
#   d/dL = h v_hat' - (G_u o S_Q) L (v_hat v_hat' + C^{-1}).
.fsur_rpar_L_score <- function(mom, Lr) {
  Q <- mom$Q
  G <- nrow(mom$H)
  W <- mom$Cinv + mom$vhat[, rep(seq_len(Q), Q), drop = FALSE] *
    mom$vhat[, rep(seq_len(Q), each = Q), drop = FALSE]
  ML <- mom$M1 %*% t(kronecker(t(Lr), diag(Q)))
  out <- matrix(0, G, Q * Q)
  for (a in seq_len(Q)) {
    for (b in seq_len(Q)) {
      s <- mom$H[, a] * mom$vhat[, b]
      for (cc in seq_len(Q)) {
        s <- s - ML[, (cc - 1L) * Q + a] * W[, (b - 1L) * Q + cc]
      }
      out[, (b - 1L) * Q + a] <- s
    }
  }
  out
}

# CM-step for the random-parameter covariances: Omega_k =
# sum_u w_u tau_uk (b_hat b_hat' + V_hat) / sum_u w_u tau_uk (pooled over
# the classes with shared scales), with the elements excluded by
# `correlated` set to zero, returned as Cholesky factors. `Vu` holds the
# unit weights w_u tau_uk (G x K).
.fsur_rpar_omega_update <- function(prob, rpm, Vu) {
  rp <- prob$rp
  K <- prob$K
  num <- lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    Q <- rp$Q[k]
    b <- rpm[[k]]$bhat
    BB <- b[, rep(seq_len(Q), Q), drop = FALSE] *
      b[, rep(seq_len(Q), each = Q), drop = FALSE]
    # With heterogeneous scales E[b b'] = c_u^2 Omega_k
    cu2 <- if (is.null(rpm[[k]]$cu)) 1 else rpm[[k]]$cu^2
    matrix(colSums(Vu[, k] * (BB + rpm[[k]]$Vhat) / cu2), Q, Q)
  })
  den <- colSums(Vu)
  if (rp$shared) {
    pooled <- Reduce(`+`, num) / sum(den)
    Om <- rep(list(pooled), K)
  } else {
    Om <- lapply(seq_len(K), function(k)
      if (rp$Q[k]) num[[k]] / den[k])
  }
  lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    .fsur_rpar_chol(Om[[k]], rp$mask[[k]])
  })
}

# Lower-triangular factor of a random-parameter covariance with the
# structure of `mask` (diagonal: the SDs; otherwise the Cholesky factor,
# with a tiny ridge when the matrix is singular).
.fsur_rpar_chol <- function(Om, mask) {
  Q <- nrow(Om)
  Om <- .fsur_sym(Om)
  Om[!(mask | t(mask))] <- 0
  if (all(mask[lower.tri(mask)] == FALSE)) {
    return(diag(sqrt(pmax(diag(Om), 0)), Q))
  }
  R <- tryCatch(chol(Om), error = function(e) NULL)
  if (is.null(R)) {
    R <- chol(Om + diag(1e-10 * max(diag(Om), 1e-300), Q))
  }
  L <- t(R)
  L[!mask] <- 0
  L
}

# Starting scales: each random term's SD set so that its part of the
# error variance of its equation is a quarter of that variance
# (SD = sqrt(Sigma_mm) / (2 sd(x)), with sd(x) = 1 for a constant
# regressor), without correlation.
.fsur_rpar_default <- function(prob, Sigma) {
  rp <- prob$rp
  if (is.null(rp)) return(NULL)
  lapply(seq_len(prob$K), function(k) {
    if (!rp$Q[k]) return(NULL)
    k0 <- if (rp$shared) 1L else k
    sx <- apply(rp$Xr[[k0]], 2L, stats::sd)
    sx[!is.finite(sx) | sx <= 1e-12] <- 1
    sd <- sqrt(diag(Sigma[[k0]])[rp$mq[[k0]]]) / (2 * sx)
    diag(sd, length(sd))
  })
}
