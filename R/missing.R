# Responses missing at random within a row (missing = "mar"; Phase 10,
# P5).
#
# A row keeps its observed responses o: its density in class k is the
# marginal density of the observed sub-vector, N(y_o; mu_o, Sigma_k[o, o]).
# Rows are grouped by their pattern of observed responses (at most
# 2^M - 1 patterns), so each pattern needs one Cholesky factor per class
# and evaluation. With the embedded precision P_p (Sigma[o, o]^{-1} in the
# observed rows and columns, zero elsewhere), every quantity of the
# complete-data code generalizes:
#   u = P_p e,   log phi = -|o|/2 log(2 pi) - log|Sigma_oo| / 2 - e' u / 2,
#   d log phi / d beta_km = u_m x_im,
#   d log phi / d L = u (L' u)' - P_p L          (Sigma = L L'),
# which for a complete row is u z' - L^{-T} with z = L^{-1} e. The random
# parameters use per-pattern sums of the regressors (Z' A^{-1} Z of a
# unit sums x_a x_b P_p[m_a, m_b] over its rows).
#
# The EM treats the missing responses as missing data: with the
# regression T_p of the full residual on the observed one (identity in
# the observed rows, Sigma_mo Sigma_oo^{-1} in the missing ones, zero
# columns for the missing responses) and the conditional covariance C_p
# (Sigma_mm - Sigma_mo Sigma_oo^{-1} Sigma_om in the missing block), the
# E-step imputes E[e | y_o] = T_p e and adds C_p (and, with random
# parameters, T_p Z V_hat Z' T_p') to the expected cross-products of the
# covariance step; the coefficient step is GLS on the imputed responses.

# Patterns of observed responses (NULL when every response is observed):
# `obs` (one row per pattern, TRUE where observed), the pattern of each row
# (`pat`), the rows of each pattern (`rows`) and the number of missing
# responses (`n_missing`).
.fsur_miss_info <- function(Y) {
  O <- !is.na(Y)
  if (all(O)) return(NULL)
  key <- apply(O, 1L, function(r) paste(as.integer(r), collapse = ""))
  uk <- unique(key)
  pat <- match(key, uk)
  obs <- O[match(uk, key), , drop = FALSE]
  rownames(obs) <- NULL
  list(obs = obs, pat = pat, rows = split(seq_along(pat), pat),
       n_missing = sum(!O))
}

# Per-pattern unit sums of the products of the random-term regressors
# (for each class with random terms, a list by pattern of G x Q^2
# matrices): the counterpart of G_u with missing responses.
.fsur_rpar_gup <- function(Xr, miss, unit_sum) {
  lapply(Xr, function(X) {
    if (is.null(X)) return(NULL)
    Q <- ncol(X)
    XX <- X[, rep(seq_len(Q), Q), drop = FALSE] *
      X[, rep(seq_len(Q), each = Q), drop = FALSE]
    lapply(miss$rows, function(r) {
      XX[-r, ] <- 0
      unit_sum(XX)
    })
  })
}

# The responses of a problem with NA at the missing ones.
.fsur_observed_Y <- function(prob) {
  Y <- prob$Y
  if (!is.null(prob$miss)) {
    Y[!prob$miss$obs[prob$miss$pat, , drop = FALSE]] <- NA
  }
  Y
}

# The patterns of rows `rows` of a problem with missing responses (NULL
# when they are all complete).
.fsur_miss_rows <- function(miss, rows) {
  O <- miss$obs[miss$pat[rows], , drop = FALSE]
  .fsur_miss_info(ifelse(O, 0, NA_real_))
}

# The responses with missing values filled in for the starting values (the
# likelihood ignores them): the weighted least-squares fit of each
# equation on its observed rows (the first class's design).
.fsur_fill_responses <- function(design, w) {
  Y <- design$Y
  if (is.null(design$miss)) return(Y)
  for (m in seq_len(ncol(Y))) {
    mis <- is.na(Y[, m])
    if (!any(mis)) next
    X <- design$X[[1L]][[m]]
    off <- design$offset[[1L]][[m]]
    o <- !mis
    sw <- sqrt(w[o])
    fit <- qr.coef(qr(X[o, , drop = FALSE] * sw), (Y[o, m] - off[o]) * sw)
    fit[is.na(fit)] <- 0
    Y[mis, m] <- drop(X[mis, , drop = FALSE] %*% fit) + off[mis]
  }
  Y
}

# Per-pattern quantities of a covariance matrix Sigma (with lower Cholesky
# factor L): the embedded precision `P`, log|Sigma_oo|, the number of
# observed responses, `PL` = P L (the correction of the scores of L), the
# imputation regression `T` and the conditional covariance `C` of the
# missing responses.
.fsur_pattern_terms <- function(Sigma, L, miss) {
  M <- ncol(Sigma)
  lapply(seq_len(nrow(miss$obs)), function(p) {
    o <- which(miss$obs[p, ])
    mi <- which(!miss$obs[p, ])
    R <- chol(Sigma[o, o, drop = FALSE])
    Pi <- chol2inv(R)
    P <- matrix(0, M, M)
    P[o, o] <- Pi
    Tm <- matrix(0, M, M)
    Tm[cbind(o, o)] <- 1
    C <- matrix(0, M, M)
    if (length(mi)) {
      B <- Sigma[mi, o, drop = FALSE] %*% Pi
      Tm[mi, o] <- B
      C[mi, mi] <- Sigma[mi, mi, drop = FALSE] -
        B %*% Sigma[o, mi, drop = FALSE]
    }
    list(P = P, logdet = 2 * sum(log(diag(R))), n_obs = length(o),
         PL = P %*% L, T = Tm, C = C)
  })
}

# Residual quantities and the log-density of component k with missing
# responses (the counterpart of .fsur_component()): E (residuals, with
# arbitrary values at the missing responses), U = P_p e, Z = U L (L^{-1} e
# for complete rows), the row log-densities, and the per-pattern terms
# (`pt`) for the scores and the E-step.
.fsur_component_miss <- function(pars, prob, k) {
  miss <- prob$miss
  Lk <- pars$L[[k]]
  Sigma <- tcrossprod(Lk)
  E <- prob$Y - .fsur_means(pars$beta[[k]], prob$X[[k]], prob$offset[[k]],
                            prob$n)
  pt <- .fsur_pattern_terms(Sigma, Lk, miss)
  U <- matrix(0, prob$n, prob$M)
  logdens <- numeric(prob$n)
  for (p in seq_along(pt)) {
    r <- miss$rows[[p]]
    Up <- E[r, , drop = FALSE] %*% pt[[p]]$P
    U[r, ] <- Up
    logdens[r] <- -0.5 * pt[[p]]$n_obs * log(2 * pi) - 0.5 * pt[[p]]$logdet -
      0.5 * rowSums(E[r, , drop = FALSE] * Up)
  }
  list(E = E, Z = U %*% Lk, U = U, logdens = logdens, pt = pt)
}

# U = P_p r for the rows of residuals R (by pattern).
.fsur_miss_U <- function(R, prob, pt) {
  U <- matrix(0, nrow(R), ncol(R))
  for (p in seq_along(pt)) {
    r <- prob$miss$rows[[p]]
    U[r, ] <- R[r, , drop = FALSE] %*% pt[[p]]$P
  }
  U
}

# E-step quantities of the missing responses for the covariance and
# coefficient steps (`e` an evaluation, V the row weights w tau_k, Vu the
# unit weights): for each class the responses with the missing ones
# imputed, E[y | y_o, k] = mu + Z b_hat + T_p (y - mu - Z b_hat) (`Y`),
# and the extra expected cross-products sum_i v_i C_p, plus with random
# parameters sum_p T_p (sum_u v_u P_up) T_p' - sum_u v_u P_u (the
# covariance step adds sum_u v_u P_u itself), where P_up sums Z V_hat Z'
# over the rows of unit u with pattern p (`extra`).
.fsur_impute <- function(prob, e, V, Vu) {
  miss <- prob$miss
  lapply(seq_len(prob$K), function(k) {
    ck <- e$comps[[k]]
    pt <- ck$pt
    mom <- if (!is.null(e$rp)) e$rp[[k]]
    R <- ck$E
    if (!is.null(mom)) R <- R - mom$ZB
    Yk <- prob$Y
    extra <- matrix(0, prob$M, prob$M)
    for (p in seq_along(pt)) {
      r <- miss$rows[[p]]
      Rt <- R[r, , drop = FALSE] %*% t(pt[[p]]$T)
      Yk[r, ] <- prob$Y[r, , drop = FALSE] - R[r, , drop = FALSE] + Rt
      extra <- extra + sum(V[r, k]) * pt[[p]]$C
      if (!is.null(mom)) {
        Pp <- matrix(colSums(Vu[, k] * .fsur_rpar_P(prob, k, mom, p)),
                     prob$M, prob$M)
        extra <- extra + pt[[p]]$T %*% Pp %*% t(pt[[p]]$T) - Pp
      }
    }
    list(Y = Yk, extra = extra)
  })
}
