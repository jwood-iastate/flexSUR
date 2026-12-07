# Random parameters, simulation engine (any distribution; SPEC 5.10).
#
# For unit u, class k and draw r, the coefficient of random term q is
#   c_qr = beta_q + (L z_r)_q        (normal, triangular, uniform: additive)
#   c_qr = exp(beta_q + s_q z_qr)    (lognormal; beta_q is the location)
#   c_qr = G^{-1}(u_qr; beta_q^2 / s_q^2, beta_q / s_q^2)
#                                    (gamma with mean beta_q and SD s_q)
# with the unit's standardized draws z_r (or uniforms u_r), shared by the
# classes (common random numbers). The parametrizations are those of
# flexCountReg's halton_dists(). Correlated non-normal terms use a
# Gaussian copula (Phase 10, P6(b)): with standard normal draws z_r, the
# latent normals e_r = L z_r have scales s_q = ||L[q, ]|| (so Omega = L L'
# is their covariance), the lognormal coefficient is exp(beta_q + e_qr),
# and the triangular, uniform and gamma coefficients are their quantile
# functions at Phi(e_qr / s_q) with scale s_q (.fsur_term_delta()). With
# a diagonal L these are the uncorrelated draws. With delta_qr = c_qr - beta_q, the rows
# of the unit have mean X beta + Z delta_r, and the unit's log-density at
# draw r is its log-density without random parameters plus
#   l_ur = h_u' delta_r - delta_r' (G_u o S_Q) delta_r / 2,
# with the per-unit sums h_u and G_u o S_Q of the analytic engine
# (.fsur_rpar_moments()), so no row-by-draw matrix is formed. The
# simulated log-likelihood of the unit in class k adds
#   log mean_r exp(l_ur),
# and the draw weights w_ur = exp(l_ur) / sum_r exp(l_ur) give the
# posterior mean and covariance of delta (in place of b_hat and V_hat),
# the gradient (Fisher identity over the draws:
# d log L_uk = sum_r w_ur d l_ur) and the EM steps.

# The coefficient draws of a gamma term (mean mu > 0, SD |s|) from
# uniforms u, and with `deriv` their derivatives in mu and s. With
# g(a) = qgamma(u, a) and a = mu^2 / s^2, lambda = mu / s^2:
#   c = g(a) / lambda,
#   dc/dmu = 2 g'(a) - g(a) s^2 / mu^2,
#   dc/d|s| = -2 mu g'(a) / |s| + 2 g(a) |s| / mu,
# where g'(a) is a central difference (qgamma has no closed-form
# derivative in its shape). A shape above 1e6 uses the normal limit
# c = mu + |s| qnorm(u).
.fsur_gamma_draws <- function(u, mu, s, deriv = FALSE) {
  sg <- if (s < 0) -1 else 1
  s <- abs(s)
  a <- mu^2 / s^2
  if (!is.finite(a) || a > 1e6) {
    z <- stats::qnorm(u)
    return(list(c = mu + s * z, dmu = 1, ds = sg * z))
  }
  lam <- mu / s^2
  g <- stats::qgamma(u, shape = a)
  out <- list(c = g / lam)
  if (deriv) {
    h <- 1e-5 * a
    gp <- (stats::qgamma(u, shape = a + h) - stats::qgamma(u, shape = a - h)) /
      (2 * h)
    out$dmu <- 2 * gp - g * s^2 / mu^2
    out$ds <- sg * (-2 * mu * gp / s + 2 * g * s / mu)
  }
  out
}

# Distributions of the random terms of class k.
.fsur_sim_dists <- function(rp, k) {
  unname(rp$dists[rp$terms[[k]]$label])
}

# How the kernels compute the deviation of each random term of class k:
#   0  linear in L: (L z)_q (normal; triangular and uniform without
#      correlation, whose standardized draws are scaled)
#   1  lognormal: exp(mu_q + (L z)_q) - mu_q
#   2  gamma from uniforms (without correlation)
#   3, 4, 5  triangular, uniform and gamma through the Gaussian copula
#      (correlated non-normal terms, `rp$copula`): the quantile function
#      of Phi(w_q), w_q = (L z)_q / s_q, with scale s_q = ||L[q, ]||.
.fsur_sim_codes <- function(rp, k) {
  d <- .fsur_sim_dists(rp, k)
  if (isTRUE(rp$copula)) {
    return(unname(c(n = 0L, ln = 1L, t = 3L, u = 4L, g = 5L)[d]))
  }
  unname(c(n = 0L, t = 0L, u = 0L, ln = 1L, g = 2L)[d])
}

# Coefficient draws of a gamma term through the Gaussian copula: the
# quantile G^{-1}(Phi(w); mu^2 / sig^2, mu / sig^2) of standard normal
# draws w (mean mu > 0, SD sig > 0; sig is a scalar or one value per row
# of w), with, for `deriv`, the derivatives dc/dmu, dc/dsig (as
# .fsur_gamma_draws()) and dc/dw = phi(w) / (lambda g(c)) on the log
# scale. The upper tail of Phi uses qgamma(lower.tail = FALSE), so that
# draws far in the right tail keep their accuracy. A shape above 1e6
# uses the normal limit c = mu + sig w.
.fsur_gamma_copula <- function(w, mu, sig, deriv = FALSE) {
  # Full-size arrays (a vector sig recycles down the rows of w)
  sig <- sig + 0 * w
  a <- mu^2 / sig^2
  lam <- mu / sig^2
  nrm <- !is.finite(a) | a > 1e6
  p <- stats::pnorm(-abs(w))
  lo <- w <= 0
  qg <- function(sh) {
    out <- w
    out[] <- NA_real_
    i <- !nrm & lo
    out[i] <- stats::qgamma(p[i], shape = sh[i])
    i <- !nrm & !lo
    out[i] <- stats::qgamma(p[i], shape = sh[i], lower.tail = FALSE)
    out
  }
  g <- qg(a)
  cc <- g / lam
  cc[nrm] <- mu + (sig * w)[nrm]
  out <- list(c = cc)
  if (deriv) {
    h <- 1e-5 * a
    gp <- (qg(a + h) - qg(a - h)) / (2 * h)
    out$dmu <- 2 * gp - g * sig^2 / mu^2
    out$ds <- -2 * mu * gp / sig + 2 * g * sig / mu
    out$dw <- exp(stats::dnorm(w, log = TRUE) -
                    stats::dgamma(g, shape = a, log = TRUE)) / lam
    out$dmu[nrm] <- 1
    out$ds[nrm] <- w[nrm]
    out$dw[nrm] <- sig[nrm]
  }
  out
}

# The deviation c - mu of a random coefficient with distribution `dist`,
# location or mean mu and scale s (a scalar, or one per element of x)
# through the Gaussian copula, at standardized latent normals x: the
# coefficient is the quantile of its distribution at Phi(x) (for normal
# and lognormal terms, mu + s x and exp(mu + s x)).
.fsur_copula_dev <- function(dist, mu, s, x) {
  switch(dist,
         n = s * x,
         ln = exp(mu + s * x) - mu,
         t = {
           U <- stats::pnorm(x)
           Uc <- stats::pnorm(-x)
           s * ifelse(x < 0, sqrt(2 * U) - 1, 1 - sqrt(2 * Uc))
         },
         u = s * (stats::pnorm(x) - stats::pnorm(-x)),
         g = .fsur_gamma_copula(x, mu, s)$c - mu)
}

# Nodes and weights of n-point Gauss-Hermite quadrature for the standard
# normal density (Golub-Welsch: the eigenvalues of the Jacobi matrix of
# the probabilists' Hermite polynomials, with the squared first
# components of the eigenvectors as weights).
.fsur_gh_normal <- function(n) {
  J <- matrix(0, n, n)
  off <- sqrt(seq_len(n - 1L))
  J[cbind(seq_len(n - 1L), seq_len(n - 1L) + 1L)] <- off
  J[cbind(seq_len(n - 1L) + 1L, seq_len(n - 1L))] <- off
  e <- eigen(J, symmetric = TRUE)
  w <- e$vectors[1L, ]^2
  list(x = e$values, w = w / sum(w))
}

# Mean and covariance of the deviations c - mu of random terms through the
# Gaussian copula: distributions `dist`, locations mu, scales s and the
# correlation matrix Rho of the latent normals. Means and variances are
# those of the distributions (.fsur_rpar_dist_stats()); each covariance is
# a two-dimensional Gauss-Hermite integral over the latent pair,
#   E[d_q(x1) d_l(rho x1 + sqrt(1 - rho^2) x2)] - E[d_q] E[d_l].
.fsur_copula_moments <- function(dist, mu, s, Rho, n = 48L) {
  Q <- length(dist)
  st <- vapply(seq_len(Q), function(q)
    .fsur_rpar_dist_stats(dist[q], mu[q], s[q])[1:2], numeric(2))
  mn <- st[1L, ] - mu
  C <- diag(st[2L, ]^2, Q)
  if (Q > 1L) {
    gh <- .fsur_gh_normal(n)
    x1 <- rep(gh$x, n)
    x2 <- rep(gh$x, each = n)
    ww <- rep(gh$w, n) * rep(gh$w, each = n)
    d1 <- lapply(seq_len(Q), function(q)
      .fsur_copula_dev(dist[q], mu[q], s[q], x1))
    for (q in 2:Q) {
      for (l in seq_len(q - 1L)) {
        r <- Rho[q, l]
        if (r == 0 || s[q] == 0 || s[l] == 0) next
        x <- r * x1 + sqrt(max(1 - r^2, 0)) * x2
        dl <- .fsur_copula_dev(dist[l], mu[l], s[l], x)
        C[q, l] <- C[l, q] <- sum(ww * d1[[q]] * dl) - mn[q] * mn[l]
      }
    }
  }
  list(mean = mn, cov = C)
}

# The deviations delta_q = c_q - mu_q of random term q of a class at the
# draws Z (a list of the class's signed draw matrices, units x draws;
# standard normal, or uniform for code 2) with code `code`
# (.fsur_sim_codes()), the scale factor Lr (free elements `mask`), the
# locations mu and the units' scale factors cb (1, or one per row). With
# `deriv` also dmu = d c_q / d mu_q and the derivatives in the free
# elements of row q of L: d delta_q / d L_ql = a L_ql + b z_l (codes other
# than 2), or for code 2 `ds`, the derivative in L_qq. With the copula
# (w = e / s, e = (L z)_q, s = ||L[q, ]||, u = Phi(w)) and a deviation
# cb s f(u) (triangular, uniform; f the standardized quantile function):
#   a = cb (f - f'(u) phi(w) w) / s,  b = cb f'(u) phi(w);
# and for gamma terms (SD sig = cb s):
#   a = c_sig cb / s - c_w w / s^2,  b = c_w / s.
.fsur_term_delta <- function(code, q, Z, Lr, mask, mu, cb = 1,
                             deriv = FALSE) {
  if (code == 2L) {
    if (length(cb) == 1L) {
      gd <- .fsur_gamma_draws(Z[[q]], mu[q], cb * Lr[q, q], deriv)
      return(list(d = gd$c - mu[q], dmu = gd$dmu, ds = cb * gd$ds))
    }
    # Unit-specific scales: one unit (row) at a time
    z <- Z[[q]]
    cm <- dm <- dsm <- matrix(0, nrow(z), ncol(z))
    for (i in seq_len(nrow(z))) {
      gd <- .fsur_gamma_draws(z[i, ], mu[q], cb[i] * Lr[q, q], deriv)
      cm[i, ] <- gd$c
      if (deriv) {
        dm[i, ] <- gd$dmu
        dsm[i, ] <- cb[i] * gd$ds
      }
    }
    return(list(d = cm - mu[q], dmu = dm, ds = dsm))
  }
  fl <- which(mask[q, ])
  e <- 0
  for (l in fl) e <- e + Lr[q, l] * Z[[l]]
  if (code == 0L) return(list(d = cb * e, dmu = 1, a = 0, b = cb))
  if (code == 1L) {
    cc <- exp(mu[q] + cb * e)
    return(list(d = cc - mu[q], dmu = cc, a = 0, b = cc * cb))
  }
  # (s is kept away from 0, where the deviation is 0)
  s <- max(sqrt(sum(Lr[q, fl]^2)), 1e-300)
  w <- e / s
  if (code == 5L) {
    gd <- .fsur_gamma_copula(w, mu[q], cb * s, deriv)
    out <- list(d = gd$c - mu[q])
    if (deriv) {
      out$dmu <- gd$dmu
      out$a <- gd$ds * cb / s - gd$dw * w / s^2
      out$b <- gd$dw / s
    }
    return(out)
  }
  U <- stats::pnorm(w)
  Uc <- stats::pnorm(-w)
  if (code == 3L) {
    f <- ifelse(w < 0, sqrt(2 * U) - 1, 1 - sqrt(2 * Uc))
    fw <- stats::dnorm(w) / sqrt(2 * pmin(U, Uc))
  } else {
    f <- U - Uc
    fw <- 2 * stats::dnorm(w)
  }
  list(d = cb * s * f, dmu = 1, a = cb * (f - fw * w) / s, b = cb * fw)
}

# Per-unit simulation moments of class k (the counterpart of
# .fsur_rpar_moments()): the correction of the units' log-densities
# (`corr`), the posterior mean and covariance of delta (`bhat`, G x Q, and
# `Vhat`, G x Q^2), h_u (`H`) and G_u o S_Q (`M1`), and for the EM steps
# the posterior moments of the standardized draws (`m1`, `m2`; additive
# terms only). With `deriv`, the unit scores of the scales (`Lsc`, G x Q^2,
# column-major positions of L) and the extra scores of the locations of
# lognormal and gamma terms (`bext`, G x Q), whose delta depends on them.
# With fixed draw weights `wfix` (G x R; generalized EM), `corr` is the
# expected value sum_r w_ur l_ur and everything uses those weights.
# `keep_w` returns the draw weights. NULL when the parameters are invalid
# (a gamma term with a mean <= 0). Units are processed in blocks of at most
# prob$rpar_chunk / (R K) units.
.fsur_sim_moments <- function(prob, k, comp, LS, Lr, beta_k, deriv = FALSE,
                              wfix = NULL, keep_w = FALSE, cu = NULL) {
  rp <- prob$rp
  Q <- rp$Q[k]
  G <- prob$G %||% prob$n
  R <- rp$R
  tk <- rp$terms[[k]]
  dist <- .fsur_sim_dists(rp, k)
  code <- .fsur_sim_codes(rp, k)
  mu <- vapply(seq_len(Q), function(q)
    unname(beta_k[[tk$m[q]]][tk$j[q]]), numeric(1))
  if (any(dist == "g" & !(mu > 0))) return(NULL)
  Sinv <- chol2inv(t(LS))
  mq <- rp$mq[[k]]
  H <- .fsur_unit_sum(rp$Xr[[k]] * comp$U[, mq, drop = FALSE], prob)
  M1 <- .fsur_rpar_M1(prob, k, Sinv, comp$pt)
  mask <- rp$mask[[k]]
  sg <- rp$signs[[k]]
  out <- if (.fsur_use_r()) {
    nb <- max(1L, floor((prob$rpar_chunk %||% 1e7) / (R * prob$K)))
    .fsur_sim_kernel_r(rp$Zs, rp$jk[[k]], sg, code, Lr, mask, mu, H, M1,
                       wfix, deriv, keep_w, nb, cu)
  } else {
    .fsur_sim_kernel_c(rp$Zs, as.integer(rp$jk[[k]]), as.numeric(sg),
                       as.integer(code), Lr, mask, as.numeric(mu), H, M1,
                       wfix, deriv, keep_w, cu)
  }
  c(out, list(H = H, M1 = M1, Sinv = Sinv, Q = Q, sim = TRUE))
}

# The loops of .fsur_sim_moments() over units and draws, in R: the
# reference implementation of the compiled kernel .fsur_sim_kernel_c()
# (src/kernels.cpp), which the tests compare with it (and which the option
# flexSUR.reference_r = TRUE selects). `Zs` holds the standardized draws
# (uniforms for gamma terms without correlation) of all terms, `jk` the
# positions of the class's terms, `sg` their draw signs and `code` how
# their deviations are computed (.fsur_sim_codes(), .fsur_term_delta());
# units are processed in blocks of `nb`. `cu` (NULL or one factor per
# unit) multiplies the scales of the unit's terms (heterogeneity in the
# variances).
.fsur_sim_kernel_r <- function(Zs, jk, sg, code, Lr, mask, mu, H, M1, wfix,
                               deriv, keep_w, nb, cu = NULL) {
  Q <- length(jk)
  G <- nrow(H)
  R <- ncol(Zs[[jk[1L]]])
  corr <- numeric(G)
  dbar <- matrix(0, G, Q)
  Vd <- matrix(0, G, Q * Q)
  all_add <- all(code == 0L)
  m1 <- if (all_add) matrix(0, G, Q)
  m2 <- if (all_add) matrix(0, G, Q * Q)
  Lsc <- if (deriv) matrix(0, G, Q * Q)
  bext <- if (deriv) matrix(0, G, Q)
  Wall <- if (keep_w) matrix(0, G, R)
  blocks <- split(seq_len(G), ceiling(seq_len(G) / nb))
  for (blk in blocks) {
    Z <- lapply(seq_len(Q), function(l) {
      z <- Zs[[jk[l]]][blk, , drop = FALSE]
      if (code[l] == 2L) z else sg[l] * z
    })
    cb <- if (is.null(cu)) 1 else cu[blk]
    td <- lapply(seq_len(Q), function(q)
      .fsur_term_delta(code[q], q, Z, Lr, mask, mu, cb, deriv))
    D <- lapply(td, `[[`, "d")
    Hb <- H[blk, , drop = FALSE]
    Mb <- M1[blk, , drop = FALSE]
    ell <- 0
    for (q in seq_len(Q)) {
      ell <- ell + Hb[, q] * D[[q]]
      for (qq in seq_len(Q)) {
        ell <- ell - 0.5 * Mb[, (qq - 1L) * Q + q] * D[[q]] * D[[qq]]
      }
    }
    ell <- matrix(ell, length(blk), R)
    if (is.null(wfix)) {
      lse <- .fsur_lse_rows(ell)
      corr[blk] <- lse - log(R)
      W <- exp(ell - lse)
    } else {
      W <- wfix[blk, , drop = FALSE]
      corr[blk] <- rowSums(W * ell)
    }
    if (keep_w) Wall[blk, ] <- W
    for (q in seq_len(Q)) dbar[blk, q] <- rowSums(W * D[[q]])
    for (q in seq_len(Q)) {
      for (qq in seq_len(q)) {
        v <- rowSums(W * D[[q]] * D[[qq]]) - dbar[blk, q] * dbar[blk, qq]
        Vd[blk, (qq - 1L) * Q + q] <- v
        Vd[blk, (q - 1L) * Q + qq] <- v
      }
    }
    if (all_add) {
      for (l in seq_len(Q)) {
        m1[blk, l] <- rowSums(W * Z[[l]])
        for (ll in seq_len(l)) {
          v <- rowSums(W * Z[[l]] * Z[[ll]])
          m2[blk, (ll - 1L) * Q + l] <- v
          m2[blk, (l - 1L) * Q + ll] <- v
        }
      }
    }
    if (deriv) {
      for (q in seq_len(Q)) {
        # d l_ur / d delta_qr
        gq <- Hb[, q]
        for (qq in seq_len(Q)) {
          gq <- gq - Mb[, (qq - 1L) * Q + q] * D[[qq]]
        }
        WG <- W * gq
        tq <- td[[q]]
        if (code[q] == 2L) {
          Lsc[blk, (q - 1L) * Q + q] <- rowSums(WG * tq$ds)
        } else {
          for (l in which(mask[q, ])) {
            Lsc[blk, (l - 1L) * Q + q] <-
              rowSums(WG * (tq$a * Lr[q, l] + tq$b * Z[[l]]))
          }
        }
        if (code[q] %in% c(1L, 2L, 5L)) {
          bext[blk, q] <- rowSums(WG * (tq$dmu - 1))
        }
      }
    }
  }
  list(corr = corr, bhat = dbar, Vhat = Vd, m1 = m1, m2 = m2, Lsc = Lsc,
       bext = bext, W = Wall)
}

# Starting values of the random parameters: the scales of
# .fsur_rpar_default() (Cholesky factors or SDs), with, for the simulation
# engine, triangular and uniform scales that give the same SD
# (sqrt(6) and sqrt(3) times larger), lognormal locations log(b) - 1/8
# with SD 0.5 (b the start's coefficient, at least 0.001), and gamma means
# max(b, 0.1) with SD half the mean. Returns the (possibly changed)
# coefficients and the scales.
.fsur_rpar_start <- function(prob, beta, Sigma) {
  Lr <- .fsur_rpar_default(prob, Sigma)
  rp <- prob$rp
  if (is.null(rp) || !identical(rp$engine, "simulation")) {
    return(list(beta = beta, Lr = Lr))
  }
  for (k in seq_len(prob$K)) {
    if (!rp$Q[k]) next
    tk <- rp$terms[[k]]
    dist <- .fsur_sim_dists(rp, k)
    for (q in seq_len(rp$Q[k])) {
      m <- tk$m[q]
      j <- tk$j[q]
      b <- beta[[k]][[m]][j]
      switch(dist[q],
             t = Lr[[k]][q, q] <- sqrt(6) * Lr[[k]][q, q],
             u = Lr[[k]][q, q] <- sqrt(3) * Lr[[k]][q, q],
             ln = {
               beta[[k]][[m]][j] <- log(max(b, 1e-3)) - 0.125
               Lr[[k]][q, q] <- 0.5
             },
             g = {
               beta[[k]][[m]][j] <- max(b, 0.1)
               Lr[[k]][q, q] <- 0.5 * max(b, 0.1)
             })
    }
  }
  if (rp$shared) Lr <- rep(Lr[1L], prob$K)
  list(beta = beta, Lr = Lr)
}

# CM-step for the scales of additive random terms (normal, triangular,
# uniform) with the simulation engine: with the draw weights fixed, the
# expected complete-data log-likelihood is quadratic in the free elements
# of L_k (delta_r = L z_r), so they solve
#   sum_u v_u (m2_u (x) M1_u) vec(L) = sum_u v_u vec(h_u m1_u'),
# restricted to the free elements, with v_u = w_u tau_uk, the posterior
# moments m1, m2 of the draws and h_u, M1_u at the updated beta and Sigma
# (pooled over the classes with shared scales). Returns the factors, or
# the current ones when the system is singular.
.fsur_sim_scale_update <- function(prob, beta, Sigma, rpm, Vu, Lr_old) {
  rp <- prob$rp
  K <- prob$K
  G <- prob$G %||% prob$n
  sys <- lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    Q <- rp$Q[k]
    LS <- t(chol(Sigma[[k]]))
    E <- prob$Y - .fsur_means(beta[[k]], prob$X[[k]], prob$offset[[k]],
                              prob$n)
    pt <- if (!is.null(prob$miss)) {
      .fsur_pattern_terms(Sigma[[k]], LS, prob$miss)
    }
    U <- if (is.null(pt)) t(backsolve(t(LS), forwardsolve(LS, t(E)))) else
      .fsur_miss_U(E, prob, pt)
    mq <- rp$mq[[k]]
    H <- .fsur_unit_sum(rp$Xr[[k]] * U[, mq, drop = FALSE], prob)
    M1 <- .fsur_rpar_M1(prob, k, chol2inv(t(LS)), pt)
    # Heterogeneous scales (delta = c_u L z): c_u h_u and c_u^2 M1_u
    cu <- rpm[[k]]$cu
    if (!is.null(cu)) {
      H <- H * cu
      M1 <- M1 * cu^2
    }
    free <- which(rp$mask[[k]], arr.ind = TRUE)
    nf <- nrow(free)
    A <- matrix(0, nf, nf)
    b <- numeric(nf)
    v <- Vu[, k]
    m1 <- rpm[[k]]$m1
    m2 <- rpm[[k]]$m2
    for (i in seq_len(nf)) {
      q <- free[i, 1L]
      l <- free[i, 2L]
      b[i] <- sum(v * H[, q] * m1[, l])
      for (i2 in seq_len(i)) {
        q2 <- free[i2, 1L]
        l2 <- free[i2, 2L]
        A[i, i2] <- A[i2, i] <- sum(v * M1[, (q2 - 1L) * Q + q] *
                                      m2[, (l2 - 1L) * Q + l])
      }
    }
    list(A = A, b = b, free = free, Q = Q)
  })
  solve_one <- function(A, b, free, Q, old) {
    x <- tryCatch(qr.solve(A, b, tol = 1e-12), error = function(e) NULL)
    if (is.null(x) || any(!is.finite(x))) return(old)
    L <- matrix(0, Q, Q)
    L[free] <- x
    L
  }
  if (rp$shared) {
    ks <- which(rp$Q > 0L)
    A <- Reduce(`+`, lapply(sys[ks], `[[`, "A"))
    b <- Reduce(`+`, lapply(sys[ks], `[[`, "b"))
    L <- solve_one(A, b, sys[[ks[1L]]]$free, sys[[ks[1L]]]$Q,
                   Lr_old[[ks[1L]]])
    return(lapply(seq_len(K), function(k) if (rp$Q[k]) L))
  }
  lapply(seq_len(K), function(k) {
    if (!rp$Q[k]) return(NULL)
    s <- sys[[k]]
    solve_one(s$A, s$b, s$free, s$Q, Lr_old[[k]])
  })
}

# Generalized EM step with lognormal or gamma terms: a few BFGS iterations
# on the expected complete-data log-likelihood with the posteriors and
# draw weights of `e` fixed, over all parameters but the membership logit,
# kept when it increases that objective and the covariance matrices stay
# within their eigenvalue bounds (so the simulated log-likelihood cannot
# decrease).
.fsur_sim_gem <- function(theta, prob, e, maxit = 10L) {
  wfix <- list(w = lapply(e$rp, function(m) m$W), tau = e$tau)
  idx <- which(prob$map$table$block != "membership")
  wu <- prob$wu %||% prob$w
  cache <- new.env(parent = emptyenv())
  qfun <- function(par) {
    th <- theta
    th[idx] <- par
    ee <- .fsur_eval(th, prob, deriv = TRUE, wfix = wfix)
    if (is.null(ee) || !is.finite(ee$Q)) {
      cache$g <- rep(NA_real_, length(idx))
      return(-1e300)
    }
    # Smooth terms: the penalized objective
    cache$g <- (colSums(wu * .fsur_scores(th, prob, ee)) -
                  .fsur_pen_grad(th, prob))[idx]
    cache$par <- par
    ee$Q - .fsur_pen_value(th, prob)
  }
  gfun <- function(par) {
    if (!identical(cache$par, par)) qfun(par)
    cache$g
  }
  q0 <- qfun(theta[idx])
  opt <- tryCatch(stats::optim(theta[idx], qfun, gfun, method = "BFGS",
                               control = list(fnscale = -1, maxit = maxit)),
                  error = function(err) NULL)
  if (is.null(opt) || !is.finite(opt$value) || opt$value <= q0) return(theta)
  th <- theta
  th[idx] <- opt$par
  if (!.fsur_within_bounds(th, prob)) return(theta)
  th
}

# Draw signs that go with the sign normalization of theta (simulation
# engine): per class, -1 for the terms whose SD is negative (uncorrelated)
# or for the columns of L_k with a negative diagonal (correlated), so that
# flipping those scales and the matching standardized draws leaves the
# simulated likelihood unchanged. Uncorrelated gamma terms keep sign 1
# (their SD enters squared and their uniforms are not standardized).
.fsur_sim_signs <- function(theta, prob) {
  rp <- prob$rp
  Lr <- .fsur_unpack(theta, prob$map)$Lr
  lapply(seq_len(prob$K), function(k) {
    if (!rp$Q[k]) return(numeric(0))
    s <- ifelse(diag(Lr[[k]]) < 0, -1, 1)
    s[.fsur_sim_codes(rp, k) == 2L] <- 1
    s * rp$signs[[k]]
  })
}

#' Check the simulation error of a random-parameter fit
#'
#' Refits a model estimated with the simulation engine from its solution,
#' with more draws and new random shifts (a new draw seed), and reports how
#' much the log-likelihood, the estimates and their standard errors
#' change. Large changes mean that the number of draws (`rpar_draws`) is
#' too small for the simulation error to be ignored.
#'
#' The simulated log-likelihood is biased downward for a finite number of
#' draws, and the bias and the simulation noise of the estimates fall as
#' the number of draws grows \insertCite{train2009}{flexSUR}. The refit
#' starts from the estimates (`start = coef(object)`), uses one start and
#' keeps the class labels (`order_by = "none"`).
#'
#' @param object a fitted model from [lcsur()] or [mixsur()] with random
#'   parameters estimated by the simulation engine and `keep_data = TRUE`.
#' @param multiplier factor by which the number of draws is multiplied.
#' @param seed seed of the refit (and so of its draws). `NULL` derives one
#'   from the seed of `object`, different from it.
#' @returns An object of class `fsur_check_draws`: a list with `draws` (the
#'   numbers of draws of the two fits), `loglik` (the two log-likelihoods
#'   and their difference), `table` (a data frame with one row per
#'   parameter: `term`, `estimate`, `estimate_new`, `rel_change`,
#'   `std.error`, `std.error_new`, `se_rel_change`; relative changes are
#'   relative to the absolute value of the original, or to 1 when it is
#'   smaller than 1), the largest relative changes `max_rel_coef` and
#'   `max_rel_se`, and the refitted model (`refit`).
#' @references
#' \insertAllCited{}
#' @seealso [lcsur()], [rpar_summary()]
#' @examples
#' \donttest{
#' # A triangular random slope needs simulated likelihood
#' fit <- lcsur(list(w_food ~ log_exp + log_size,
#'                   w_housing ~ log_exp + log_size),
#'              ce_budget, classes = 1, group_var = "cu",
#'              rpar_formula = list(w_food = ~ log_exp), rpardists = "t",
#'              rpar_draws = 50, seed = 1)
#' check_draws(fit)
#' }
#' @export
check_draws <- function(object, multiplier = 2, seed = NULL) {
  rp <- object$model$rpar
  if (is.null(rp) || !identical(rp$engine, "simulation")) {
    stop("check_draws() needs a model with random parameters estimated by ",
         "the simulation engine (rpar_engine = \"simulation\", or ",
         "non-normal `rpardists`).", call. = FALSE)
  }
  if (is.null(object$model$data)) {
    stop("check_draws() refits the model and needs its data: fit it with ",
         "keep_data = TRUE.", call. = FALSE)
  }
  if (!is.numeric(multiplier) || length(multiplier) != 1L ||
      !is.finite(multiplier) || multiplier <= 0) {
    stop("`multiplier` must be a single positive number.", call. = FALSE)
  }
  if (is.null(seed)) seed <- .fsur_child_seeds(object$model$seed, 1L)
  R_new <- max(1L, as.integer(ceiling(rp$R * multiplier)))
  ctl <- unclass(object$model$control)
  ctl$order_by <- "none"
  # The refit's call names its data, start and control, which live in an
  # environment whose parent is the caller's (for the formulas' objects)
  env <- new.env(parent = parent.frame())
  env$.check_data <- object$model$data
  env$.check_start <- stats::coef(object)
  env$.check_control <- do.call(lcsur_control, ctl)
  cl <- object$call
  cl$data <- quote(.check_data)
  cl$rpar_draws <- R_new
  cl$start <- quote(.check_start)
  cl$n_starts <- 1L
  cl$seed <- as.integer(seed)
  cl$control <- quote(.check_control)
  cl$verbose <- FALSE
  refit <- eval(cl, env)
  b0 <- stats::coef(object)
  b1 <- stats::coef(refit)[names(b0)]
  s0 <- sqrt(pmax(diag(object$vcov), 0))
  s1 <- sqrt(pmax(diag(refit$vcov), 0))[names(b0)]
  rel <- function(new, old) abs(new - old) / pmax(abs(old), 1)
  tab <- data.frame(term = names(b0), estimate = unname(b0),
                    estimate_new = unname(b1),
                    rel_change = unname(rel(b1, b0)),
                    std.error = unname(s0), std.error_new = unname(s1),
                    se_rel_change = unname(rel(s1, s0)),
                    stringsAsFactors = FALSE)
  structure(list(
    draws = c(original = rp$R, new = R_new),
    loglik = c(original = object$loglik, new = refit$loglik,
               change = refit$loglik - object$loglik),
    table = tab,
    max_rel_coef = max(tab$rel_change, na.rm = TRUE),
    max_rel_se = if (all(is.na(tab$se_rel_change))) NA_real_ else
      max(tab$se_rel_change, na.rm = TRUE),
    refit = refit), class = "fsur_check_draws")
}

#' @export
print.fsur_check_draws <- function(x, digits = 4L, ...) {
  cat("Simulation check: ", x$draws[["original"]], " -> ",
      x$draws[["new"]], " draws (new draw seed)\n", sep = "")
  cat("Log-likelihood: ", format(x$loglik[["original"]], digits = 10L),
      " -> ", format(x$loglik[["new"]], digits = 10L), " (change ",
      format(x$loglik[["change"]], digits = digits), ")\n", sep = "")
  cat("Largest relative change: estimates ",
      format(x$max_rel_coef, digits = digits), ", standard errors ",
      format(x$max_rel_se, digits = digits), "\n", sep = "")
  invisible(x)
}
