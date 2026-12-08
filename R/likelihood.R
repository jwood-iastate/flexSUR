# Log-likelihood and analytic scores.
#
#   l(theta) = sum_i w_i log sum_k pi_ik phi_M(y_i; mu_ik, Sigma_k),
#   mu_ik[m] = x_im^(k,m)' beta_km + offset_im^(k,m).
#
# With Sigma_k = L L' (L lower triangular), e = y - mu, z = L^{-1} e and
# u = Sigma^{-1} e = L^{-T} z:
#   log phi = -M/2 log(2 pi) - sum_j log L_jj - |z|^2 / 2,
#   d log phi / d beta_km = u_m x_im,
#   d log phi / d L_ab    = u_a z_b              (a > b),
#   d log phi / d log L_aa = u_a z_a L_aa - 1.
# The unit score is s_i = sum_k tau_ik d log(pi_ik phi_ik) / d theta. For
# the membership logit, pi_ik = exp(eta_ik) / sum_l exp(eta_il) with
# eta_ik = w_i' gamma_k (gamma_ref = 0), so the score of gamma_j is
# (tau_ij - pi_ij) w_i.
#
# Panels (SPEC 3.2): unit g has rows t; the whole unit belongs to one
# class, so phi_gk = prod_t phi(y_gt; mu_gtk, Sigma_k) (row log-densities
# are summed within the unit before the log-sum-exp), the posteriors tau_gk
# are per unit and the score of a unit is the sum of its rows' scores
# (weighted by the unit's posteriors) plus its membership score.
#
#   l(theta) = sum_g w_g log sum_k pi_gk prod_t phi(y_gt; mu_gtk, Sigma_k).
#
# `prob` is the training problem: the parameter map (`map`), the design
# (`X`, `offset`, `Y`, `n` rows), the units (`G`, `unit`: the unit of each
# row), the unit weights `wu` (and `w`, the weight of each row's unit),
# the membership designs `W` (one row per unit) and `K`, `M`.

# Conditional means of component k (n x M).
.fsur_means <- function(beta_k, X_k, off_k, n) {
  mu <- matrix(0, n, length(X_k))
  for (m in seq_along(X_k)) {
    mu[, m] <- drop(X_k[[m]] %*% beta_k[[m]]) + off_k[[m]]
  }
  mu
}

# Residual quantities and the log-density of component k (with missing
# responses, .fsur_component_miss()).
.fsur_component <- function(pars, prob, k) {
  if (!is.null(prob$miss)) return(.fsur_component_miss(pars, prob, k))
  if (!is.null(prob$ar)) return(.fsur_component_ar(pars, prob, k))
  M <- prob$M
  Lk <- pars$L[[k]]
  E <- prob$Y - .fsur_means(pars$beta[[k]], prob$X[[k]], prob$offset[[k]],
                            prob$n)
  Z <- t(forwardsolve(Lk, t(E)))
  U <- t(backsolve(t(Lk), t(Z)))
  logdens <- -0.5 * M * log(2 * pi) - sum(log(diag(Lk))) -
    0.5 * rowSums(Z^2)
  list(E = E, Z = Z, U = U, logdens = logdens)
}

# Log prior class probabilities (G x K, one row per unit) from the
# membership logit (one component: log 1 = 0). `prob$W[[k]]` is the
# membership design of component k (no columns for the reference of an
# asymmetric specification, whose linear predictor is zero).
.fsur_log_prior <- function(theta, prob, gamma = NULL) {
  G <- prob$G %||% prob$n
  if (prob$K == 1L) return(matrix(0, G, 1L))
  if (is.null(gamma)) gamma <- .fsur_unpack(theta, prob$map)$gamma
  eta <- vapply(seq_len(prob$K), function(k) {
    if (!length(gamma[[k]])) return(numeric(G))
    drop(prob$W[[k]] %*% gamma[[k]])
  }, numeric(G))
  dim(eta) <- c(G, prob$K)
  eta - .fsur_lse_rows(eta)
}

# Sum the rows of a matrix within units (panels only; one row per unit,
# in unit order).
.fsur_unit_sum <- function(A, prob) {
  if (!isTRUE(prob$panel)) return(A)
  out <- rowsum(A, prob$unit, reorder = TRUE)
  rownames(out) <- NULL
  out
}

# Everything the likelihood, the posteriors and the scores need. With
# random parameters (SPEC 5.9), `rp[[k]]` holds the per-unit moments of
# class k (.fsur_rpar_moments()), the corrections of the units'
# log-densities and Z b_hat of the rows (`ZB`); `comps[[k]]` then also
# holds the residual quantities adjusted for b_hat (`Et`, `Zt`, `Ut`).
# With the simulation engine (SPEC 5.10) the moments come from
# .fsur_sim_moments(): `deriv` adds what the scores need, and `wfix`
# (list(w = draw weights by class, tau = posteriors)) evaluates the
# expected complete-data log-likelihood of a generalized EM step (`Q`) with
# those weights and posteriors fixed. `keep_w` keeps the draw weights.
.fsur_eval <- function(theta, prob, deriv = FALSE, wfix = NULL,
                       keep_w = FALSE) {
  pars <- .fsur_unpack(theta, prob$map)
  if (any(!is.finite(unlist(pars$L))) ||
      any(vapply(pars$L, function(Lk) any(diag(Lk) <= 0), logical(1))) ||
      any(!is.finite(unlist(pars$Lr)))) {
    return(NULL)
  }
  fam <- prob$map$family %||% "normal"
  if (fam != "normal" && any(!is.finite(unlist(pars$tail)))) return(NULL)
  skew <- .fsur_is_skew(fam)
  if (skew && any(!is.finite(unlist(pars$skew)))) return(NULL)
  if (length(prob$map$ar_all) && any(abs(unlist(pars$rho)) >= 1)) {
    return(NULL)
  }
  comps <- lapply(seq_len(prob$K), function(k) {
    ck <- .fsur_component(pars, prob, k)
    # Heavy-tailed classes: their row log-densities and weights
    if (fam %in% c("cn", "t")) {
      ck <- .fsur_tail_apply(ck, pars$tail[[k]], fam, prob)
    }
    # Skewed classes: their row log-densities and E-step quantities
    if (skew && !is.null(ck)) {
      ck <- .fsur_skew_apply(ck, pars$skew[[k]], fam, pars$tail[[k]],
                             pars$L[[k]])
    }
    ck
  })
  if (any(vapply(comps, is.null, logical(1)))) return(NULL)
  lp <- .fsur_log_prior(theta, prob, pars$gamma)
  D <- vapply(comps, `[[`, numeric(prob$n), "logdens")
  dim(D) <- c(prob$n, prob$K)
  # Cluster-weighted covariates: their log-densities join the rows'
  cwc <- NULL
  cw_ld <- NULL
  if (!is.null(prob$cw)) {
    if (any(!is.finite(unlist(lapply(pars$cw, `[[`, "L")))) ||
        any(vapply(pars$cw, function(x) any(diag(x$L) <= 0), logical(1)))) {
      return(NULL)
    }
    cwc <- lapply(pars$cw, function(x) .fsur_cw_logdens(x, prob$cw$X))
    Dc <- vapply(cwc, `[[`, numeric(prob$n), "ld")
    dim(Dc) <- c(prob$n, prob$K)
    D <- D + Dc
    cw_ld <- .fsur_unit_sum(Dc, prob)
  }
  A <- lp + .fsur_unit_sum(D, prob)
  rpm <- NULL
  if (!is.null(prob$rp)) {
    rpm <- vector("list", prob$K)
    sim <- identical(prob$rp$engine, "simulation")
    for (k in seq_len(prob$K)) {
      if (!prob$rp$Q[k]) next
      cu <- .fsur_het_scale(prob, pars, k)
      if (!is.null(cu) && any(!is.finite(cu))) return(NULL)
      mom <- if (sim) {
        .fsur_sim_moments(prob, k, comps[[k]], pars$L[[k]], pars$Lr[[k]],
                          pars$beta[[k]], deriv = deriv,
                          wfix = wfix$w[[k]], keep_w = keep_w, cu = cu)
      } else {
        .fsur_rpar_moments(prob, k, comps[[k]], pars$L[[k]], pars$Lr[[k]],
                           cu = cu)
      }
      if (is.null(mom)) return(NULL)
      mom$cu <- cu
      A[, k] <- A[, k] + mom$corr
      mom$ZB <- .fsur_rpar_zb(prob, k, mom$bhat)
      Lk <- pars$L[[k]]
      Et <- comps[[k]]$E - mom$ZB
      if (is.null(prob$miss)) {
        Zt <- t(forwardsolve(Lk, t(Et)))
        comps[[k]]$Zt <- Zt
        comps[[k]]$Ut <- t(backsolve(t(Lk), t(Zt)))
      } else {
        Ut <- .fsur_miss_U(Et, prob, comps[[k]]$pt)
        comps[[k]]$Ut <- Ut
        comps[[k]]$Zt <- Ut %*% Lk
      }
      rpm[[k]] <- mom
    }
  }
  ll_i <- .fsur_lse_rows(A)
  if (is.null(wfix)) {
    tau <- exp(A - ll_i)
    dimnames(tau) <- NULL
  } else {
    tau <- wfix$tau
  }
  # tau: posteriors of the units; tau_r: of each row (its unit's)
  # A: log prior plus class log-density of each unit (G x K)
  list(pars = pars, comps = comps, log_prior = lp, ll_i = ll_i,
       tau = tau, A = A,
       tau_r = if (isTRUE(prob$panel)) tau[prob$unit, , drop = FALSE] else
         tau,
       rp = rpm, deriv = deriv, cw = cwc, cw_ld = cw_ld,
       loglik = sum((prob$wu %||% prob$w) * ll_i),
       Q = if (!is.null(wfix)) sum((prob$wu %||% prob$w) * rowSums(tau * A)))
}

# Per-unit factors exp(s_u' phi_k) of the random-parameter scales of class
# k (heterogeneity in the variances, `het_var_formula`); NULL without.
.fsur_het_scale <- function(prob, pars, k) {
  phi <- pars$phi[[k]]
  if (is.null(phi) || is.null(prob$rp$Sh)) return(NULL)
  exp(drop(prob$rp$Sh %*% phi))
}

# Observed-data log-likelihood (-Inf when theta is not valid).
.fsur_loglik <- function(theta, prob) {
  e <- .fsur_eval(theta, prob)
  if (is.null(e) || !is.finite(e$loglik)) return(-Inf)
  e$loglik
}

# Unweighted unit scores (G x length(theta), one row per unit), from an
# evaluation `e`. With random parameters the scores follow from the Fisher
# identity: the regression and covariance scores of the rows use the
# residuals adjusted for b_hat, the covariance scores add the expected
# cross-products of the random part (Sigma^{-1} P_u Sigma^{-1} L per unit),
# and the scales of L_k have their own unit scores
# (.fsur_rpar_L_score()).
.fsur_scores <- function(theta, prob,
                         e = .fsur_eval(theta, prob, deriv = TRUE)) {
  map <- prob$map
  tab <- map$table
  K <- prob$K
  # The simulation engine computes the scores of the scales with the
  # moments: re-evaluate when `e` was computed without them
  if (identical(prob$rp$engine, "simulation") && !isTRUE(e$deriv)) {
    e <- .fsur_eval(theta, prob, deriv = TRUE)
  }
  has_rp <- function(k) !is.null(e$rp) && !is.null(e$rp[[k]])
  # Row scores of the regression and covariance parameters, weighted by the
  # posteriors of the row's unit
  S <- matrix(0, prob$n, length(theta), dimnames = list(NULL, map$names))
  # Scores of the full regression coefficients, then of the free ones
  # (d beta_full / d theta_reg = B)
  Sf <- matrix(0, prob$n, nrow(map$full))
  for (k in seq_len(K)) {
    ck <- e$comps[[k]]
    # (skewed classes: the residuals less delta E[w tau] / E[w])
    Uk <- if (has_rp(k)) ck$Ut else ck$Us %||% ck$U
    # Heavy-tailed classes: the quadratic parts carry the row weights
    tk <- e$tau_r[, k] * (ck$w %||% 1)
    # (serial correlation: the quasi-differenced regressors)
    for (m in seq_len(prob$M)) {
      Sf[, map$full_idx[[k]][[m]]] <- (tk * Uk[, m]) *
        (ck$Xt[[m]] %||% prob$X[[k]][[m]])
    }
  }
  S[, map$reg_theta] <- if (map$simple) Sf else Sf %*% map$B
  for (k in seq_len(K)) {
    ck <- e$comps[[k]]
    Uk <- if (has_rp(k)) ck$Ut else ck$Us %||% ck$U
    Zk <- if (has_rp(k)) ck$Zt else ck$Zs %||% ck$Z
    tk <- e$tau_r[, k]
    wk <- ck$w %||% 1
    Lk <- e$pars$L[[k]]
    # Serial correlation: the covariance and autocorrelation scores
    if (!is.null(prob$ar)) {
      S <- .fsur_ar_scores(S, prob, k, ck, tk, e$pars)
      next
    }
    # Missing responses: the correction P_p L of each row's pattern in
    # place of L^{-T} (whose lower triangle is diag(1 / L_aa))
    # Eigen families: row scores tr(G d Sigma / d theta)
    if (!is.null(map$eig)) {
      S <- .fsur_eig_row_scores(S, prob, k, ck, Uk, wk, tk, e$pars)
    }
    PL <- if (!is.null(prob$miss) && is.null(map$eig)) {
      t(vapply(ck$pt, function(x) as.vector(x$PL),
               numeric(prob$M^2)))[prob$miss$pat, , drop = FALSE]
    }
    for (j in if (is.null(map$eig)) map$cov_idx[[k]]) {
      a <- tab$row[j]
      b <- tab$col[j]
      s <- if (is.null(PL)) {
        # (skewed classes: plus v (Sigma^{-1} delta)_a (L^{-1} delta)_b)
        sd <- if (is.null(ck$vd)) 0 else ck$vd * ck$ud[a] * ck$zd[b]
        if (a == b) (wk * Uk[, a] * Zk[, a] + sd) * Lk[a, a] - 1 else
          wk * Uk[, a] * Zk[, b] + sd
      } else {
        s0 <- wk * Uk[, a] * Zk[, b] - PL[, (b - 1L) * prob$M + a]
        if (a == b) s0 * Lk[a, a] else s0
      }
      S[, j] <- S[, j] + tk * s
    }
    # Tail parameters of heavy-tailed classes
    ti <- map$tail_idx[[k]]
    if (length(ti)) {
      S[, ti] <- S[, ti] + tk * (ck$dnu %||%
        .fsur_tail_scores(ck, e$pars$tail[[k]], map$family))
    }
    # Skewness: E[w tau] Sigma^{-1} e - E[w tau^2] Sigma^{-1} delta
    si <- map$skew_idx[[k]]
    if (length(si)) {
      S[, si] <- S[, si] + tk * (ck$ewt * ck$U - outer(ck$ewt2, ck$ud))
    }
  }
  # Cluster-weighted covariates
  if (!is.null(e$cw)) {
    for (k in seq_len(K)) {
      S <- .fsur_cw_scores(S, e$cw[[k]], e$pars$cw[[k]]$L, e$tau_r[, k],
                           map, k)
    }
  }
  S <- .fsur_unit_sum(S, prob)
  # Random parameters: unit-level parts of the covariance scores and the
  # scores of the scales
  for (k in seq_len(K)) {
    if (!has_rp(k)) next
    mom <- e$rp[[k]]
    tk <- e$tau[, k]
    Lk <- e$pars$L[[k]]
    M <- prob$M
    if (!is.null(map$eig)) {
      S <- .fsur_eig_rpar_scores(S, prob, k, mom, e, tk)
    }
    Rr <- if (!is.null(map$eig)) {
      NULL
    } else if (is.null(prob$miss)) {
      P <- .fsur_rpar_P(prob, k, mom)
      P %*% t(kronecker(t(mom$Sinv %*% Lk), mom$Sinv))
    } else {
      # Sum over patterns of P_p P_up P_p L (P_p the embedded precision)
      Reduce(`+`, lapply(seq_along(e$comps[[k]]$pt), function(p) {
        Pp <- e$comps[[k]]$pt[[p]]$P
        .fsur_rpar_P(prob, k, mom, p) %*% t(kronecker(t(Pp %*% Lk), Pp))
      }))
    }
    for (j in if (is.null(map$eig)) map$cov_idx[[k]]) {
      a <- tab$row[j]
      b <- tab$col[j]
      s <- Rr[, (b - 1L) * M + a]
      if (a == b) s <- s * Lk[a, a]
      S[, j] <- S[, j] + tk * s
    }
    LS <- if (isTRUE(mom$sim)) mom$Lsc else
      .fsur_rpar_L_score(mom, e$pars$Lr[[k]])
    Q <- mom$Q
    for (j in map$rp_idx[[k]]) {
      S[, j] <- S[, j] + tk * LS[, (tab$col[j] - 1L) * Q + tab$row[j]]
    }
    # Heterogeneity in the scales: the scales enter only through
    # exp(s_u' phi) L, so d/d phi = s_u sum_ql L_ql d/dL_ql
    hi <- map$het_idx[[k]]
    if (length(hi)) {
      dl <- drop(LS %*% as.vector(e$pars$Lr[[k]]))
      S[, hi] <- S[, hi] + (tk * dl) * prob$rp$Sh
    }
    # Simulation engine: the locations of lognormal and gamma terms also
    # enter their draws
    if (isTRUE(mom$sim) && any(mom$bext != 0)) {
      tkk <- prob$rp$terms[[k]]
      Sfu <- matrix(0, nrow(S), nrow(map$full))
      for (q in seq_len(Q)) {
        col <- map$full_idx[[k]][[tkk$m[q]]][tkk$j[q]]
        Sfu[, col] <- Sfu[, col] + tk * mom$bext[, q]
      }
      S[, map$reg_theta] <- S[, map$reg_theta] +
        (if (map$simple) Sfu else Sfu %*% map$B)
    }
  }
  # Membership scores, per unit
  if (K > 1L) {
    pri <- exp(e$log_prior)
    for (k in seq_len(K)) {
      i <- map$mem_idx[[k]]
      if (length(i)) S[, i] <- (e$tau[, k] - pri[, k]) * prob$W[[k]]
    }
  }
  dimnames(S) <- list(NULL, map$names)
  S
}

# Gradient of the log-likelihood.
.fsur_gradient <- function(theta, prob) {
  e <- .fsur_eval(theta, prob, deriv = TRUE)
  if (is.null(e)) return(rep(NA_real_, length(theta)))
  colSums((prob$wu %||% prob$w) * .fsur_scores(theta, prob, e))
}
