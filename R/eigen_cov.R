# Eigen-decomposition covariance families (Phase 10, P4).
#
# Celeux and Govaert (1995): Sigma_k = lambda_k D_k A_k D_k', with the
# volume lambda_k = |Sigma_k|^(1/M), the orientation D_k (orthogonal) and
# the shape A_k (diagonal, |A_k| = 1), each equal (E) or variable (V)
# across classes, or the identity (I). The three-letter code gives volume,
# shape and orientation. Four members are the long-standing structures,
# fitted with their log-Cholesky parametrization (so their results are
# unchanged): VVV = "unrestricted", EEE = "equal", VVI = "diagonal" and
# EEI = "diagonal_equal". This file adds the members whose covariance
# CM-step is closed form or a short alternating iteration:
#   EII, VII (spherical), VEI, EVI (diagonal), VEE, EEV, VEV, EVV,
# and EVE and VVE (common orientation, variable shape), whose orientation
# step is the majorization-minimization (MM) algorithm of Browne and
# McNicholas (2014).
#
# Unconstrained parameters (polishing and standard errors), with the
# prefix Common for an equal part and Component<k> for a variable one:
#   <pre>:logVolume                      log lambda;
#   <pre>:logShape:<eq_j>, j < M         log a_j (log a_M = -sum_j log a_j);
#   <pre>:Rot:<eq_i>:<eq_j>, i < j       the Cayley transform of D:
#     D = (I - S)(I + S)^{-1}, S skew-symmetric with S_ij = theta (D has
#     determinant 1; the column signs of an orthogonal matrix are free, so
#     every orientation has such a representation).
# coef() reports the implied variances and covariances under the usual
# Sigma names. The derivatives d Sigma / d theta are analytic:
#   d / d log lambda = Sigma,
#   d / d log a_j    = lambda D diag(a_j e_j - a_M e_M) D',
#   d / d S_ij       = lambda (dD A D' + D A dD'),
#     dD = -(I + D) (E_ij - E_ji) (I + S)^{-1},
# and the row scores are tr(G d Sigma / d theta) with G = d log f / d Sigma
# = (w u u' - P) / 2 (P the precision, or a missing-response pattern's
# embedded precision; w the heavy-tail weight), plus with random
# parameters Sigma^{-1} P_u Sigma^{-1} / 2 per unit.

.fsur_eig_codes <- c("EII", "VII", "VEI", "EVI", "VEE", "EVE", "VVE", "EEV",
                     "VEV", "EVV")
.fsur_cov_alias <- c(VVV = "unrestricted", EEE = "equal",
                     VVI = "diagonal", EEI = "diagonal_equal")

.fsur_is_eig <- function(structure) {
  length(structure) == 1L && structure %in% .fsur_eig_codes
}

# Families not invariant to the units of the responses (spherical, or a
# common shape with variable orientation).
.fsur_eig_scale_dependent <- c("EII", "VII", "EVE", "VVE", "EEV", "VEV")

# Volume, shape and orientation types of a code.
.fsur_eig_type <- function(code) {
  list(vol = substr(code, 1L, 1L), shape = substr(code, 2L, 2L),
       rot = substr(code, 3L, 3L))
}

# Normalized `covariance`: one of the four names or an eigen code.
.fsur_check_covariance <- function(cv) {
  nm <- c("unrestricted", "equal", "diagonal", "diagonal_equal")
  if (is.null(cv) || identical(cv, nm)) return("unrestricted")
  if (!is.character(cv) || length(cv) != 1L || is.na(cv)) {
    stop("`covariance` must be one of \"unrestricted\", \"equal\", ",
         "\"diagonal\", \"diagonal_equal\" or a three-letter code of the ",
         "eigen-decomposition families (as \"VEV\").", call. = FALSE)
  }
  up <- toupper(cv)
  if (up %in% names(.fsur_cov_alias)) return(.fsur_cov_alias[[up]])
  if (up %in% .fsur_eig_codes) return(up)
  tryCatch(match.arg(cv, nm), error = function(e) {
    stop("`covariance` must be one of \"unrestricted\", \"equal\", ",
         "\"diagonal\", \"diagonal_equal\" or one of the codes ",
         toString(c(names(.fsur_cov_alias), .fsur_eig_codes)), ".",
         call. = FALSE)
  })
}

# Map rows of an eigen family (`add` from .fsur_map()).
.fsur_eig_map_rows <- function(code, K, eq, add) {
  ty <- .fsur_eig_type(code)
  M <- length(eq)
  pre <- function(t, k) if (t == "E") "Common" else paste0("Component", k)
  comp <- function(t, k) if (t == "E") NA_integer_ else k
  for (k in seq_len(K)) {
    if (ty$vol == "V" || k == 1L) {
      add(paste0(pre(ty$vol, k), ":logVolume"), "covariance",
          comp(ty$vol, k), NA_character_, "volume", NA_character_,
          transform = "eig_vol")
    }
    if (ty$shape != "I" && (ty$shape == "V" || k == 1L) && M > 1L) {
      for (j in seq_len(M - 1L)) {
        add(paste0(pre(ty$shape, k), ":logShape:", eq[j]), "covariance",
            comp(ty$shape, k), eq[j], paste0("shape:", eq[j]),
            NA_character_, row = j, transform = "eig_shape")
      }
    }
    if (ty$rot != "I" && (ty$rot == "V" || k == 1L) && M > 1L) {
      for (i in seq_len(M - 1L)) {
        for (j in (i + 1L):M) {
          add(paste0(pre(ty$rot, k), ":Rot:", eq[i], ":", eq[j]),
              "covariance", comp(ty$rot, k), NA_character_,
              paste0("rot:", eq[i], ":", eq[j]), NA_character_, row = i,
              col = j, transform = "eig_rot")
        }
      }
    }
  }
}

# Indices of each class's eigen parameters (vol, shape, rot) in theta.
.fsur_eig_index <- function(code, K, eq, names) {
  ty <- .fsur_eig_type(code)
  M <- length(eq)
  pre <- function(t, k) if (t == "E") "Common" else paste0("Component", k)
  lapply(seq_len(K), function(k) {
    sh <- if (ty$shape != "I" && M > 1L) {
      match(paste0(pre(ty$shape, k), ":logShape:", eq[seq_len(M - 1L)]),
            names)
    } else integer(0)
    rt <- integer(0)
    if (ty$rot != "I" && M > 1L) {
      ij <- which(upper.tri(diag(M)), arr.ind = TRUE)
      ij <- ij[order(ij[, 1L], ij[, 2L]), , drop = FALSE]
      rt <- match(paste0(pre(ty$rot, k), ":Rot:", eq[ij[, 1L]], ":",
                         eq[ij[, 2L]]), names)
    }
    list(vol = match(paste0(pre(ty$vol, k), ":logVolume"), names),
         shape = sh, rot = rt)
  })
}

# Volume, shape, orientation and covariance of class k.
.fsur_eig_build <- function(theta, map, k) {
  ei <- map$eig_idx[[k]]
  M <- map$M
  tab <- map$table
  lam <- exp(theta[[ei$vol]])
  la <- if (length(ei$shape)) unname(theta[ei$shape]) else
    numeric(max(M - 1L, 0L))
  a <- if (M > 1L) exp(c(la, -sum(la))) else 1
  S <- matrix(0, M, M)
  if (length(ei$rot)) {
    S[cbind(tab$row[ei$rot], tab$col[ei$rot])] <- theta[ei$rot]
    S <- S - t(S)
  }
  Ip <- solve(diag(M) + S)
  D <- (diag(M) - S) %*% Ip
  Sigma <- lam * D %*% (a * t(D))
  Sigma <- (Sigma + t(Sigma)) / 2
  list(lam = lam, a = a, S = S, Ip = Ip, D = D, Sigma = Sigma)
}

# d Sigma_k / d theta for the parameters of class k, in the order
# c(vol, shape, rot) of map$eig_idx[[k]].
.fsur_eig_dsigma <- function(b, map, k) {
  ei <- map$eig_idx[[k]]
  M <- map$M
  tab <- map$table
  out <- list(b$Sigma)
  for (j in seq_along(ei$shape)) {
    da <- numeric(M)
    da[j] <- b$a[j]
    da[M] <- -b$a[M]
    out[[length(out) + 1L]] <- b$lam * b$D %*% (da * t(b$D))
  }
  for (r in ei$rot) {
    dS <- matrix(0, M, M)
    dS[tab$row[r], tab$col[r]] <- 1
    dS[tab$col[r], tab$row[r]] <- -1
    dD <- -(diag(M) + b$D) %*% dS %*% b$Ip
    X <- dD %*% (b$a * t(b$D))
    out[[length(out) + 1L]] <- b$lam * (X + t(X))
  }
  out
}

# An orientation with determinant 1 whose Cayley transform is well
# conditioned (column signs chosen; exhaustive for M <= 10).
.fsur_eig_orient <- function(D) {
  M <- ncol(D)
  cost <- function(s) {
    Ds <- sweep(D, 2L, s, "*")
    if (det(Ds) < 0) return(Inf)
    S <- tryCatch(solve(diag(M) + Ds, diag(M) - Ds), error = function(e)
      NULL)
    if (is.null(S)) Inf else sum(S^2)
  }
  if (M <= 10L) {
    sg <- as.matrix(expand.grid(rep(list(c(1, -1)), M)))
    cs <- apply(sg, 1L, cost)
    s <- sg[which.min(cs), ]
  } else {
    s <- ifelse(diag(D) < 0, -1, 1)
    if (det(sweep(D, 2L, s, "*")) < 0) {
      j <- which.min(abs(diag(D)))
      s[j] <- -s[j]
    }
  }
  sweep(D, 2L, s, "*")
}

# Cayley parameters (S_ij, i < j, in the order of the rows `rows`) of an
# orientation.
.fsur_eig_cayley <- function(D, rows) {
  M <- ncol(D)
  D <- .fsur_eig_orient(D)
  S <- solve(diag(M) + D, diag(M) - D)
  S[cbind(rows$row, rows$col)]
}

# theta with the eigen parameters of the covariance matrices `Sigma`
# (structured as the family requires; parts that should be equal are
# averaged, on the log scale for volumes and shapes).
.fsur_eig_pack <- function(theta, map, Sigma) {
  code <- map$eig
  ty <- .fsur_eig_type(code)
  M <- map$M
  K <- map$K
  tab <- map$table
  dec <- lapply(Sigma, function(S) {
    S <- (S + t(S)) / 2
    if (ty$rot == "I") {
      v <- diag(S)
      D <- diag(M)
    } else {
      ev <- eigen(S, symmetric = TRUE)
      v <- ev$values
      D <- ev$vectors
    }
    llam <- mean(log(v))
    list(llam = llam, la = log(v) - llam, D = D)
  })
  # A common orientation: the candidate axes that come closest to
  # diagonalizing every matrix (.fsur_eig_axes(); the eigenvectors of the
  # mean normalized matrix alone are arbitrary when it has a repeated
  # eigenvalue, as for [5, 4; 4, 5] and [5, -4; -4, 5], whose mean is 5 I)
  if (ty$rot == "E") {
    D <- .fsur_eig_axes(Sigma)
    C <- Reduce(`+`, lapply(seq_len(K), function(k)
      Sigma[[k]] / exp(dec[[k]]$llam))) / K
    lv <- log(diag(crossprod(D, C %*% D)))
    for (k in seq_len(K)) {
      dec[[k]]$D <- D
      if (ty$shape == "V") {
        # EVE, VVE: each class's shape on the common axes
        v <- log(diag(crossprod(D, Sigma[[k]] %*% D)))
        dec[[k]]$llam <- mean(v)
        dec[[k]]$la <- v - mean(v)
      } else {
        dec[[k]]$la <- lv - mean(lv)
      }
    }
  }
  for (k in seq_len(K)) {
    ei <- map$eig_idx[[k]]
    llam <- if (ty$vol == "E") mean(vapply(dec, `[[`, numeric(1), "llam"))
      else dec[[k]]$llam
    theta[ei$vol] <- llam
    if (length(ei$shape)) {
      la <- if (ty$shape == "E") {
        Reduce(`+`, lapply(dec, `[[`, "la")) / K
      } else dec[[k]]$la
      theta[ei$shape] <- la[seq_len(M - 1L)]
    }
    if (length(ei$rot)) {
      theta[ei$rot] <- .fsur_eig_cayley(dec[[k]]$D, tab[ei$rot, ])
    }
  }
  theta
}

# log |A| for a symmetric positive definite matrix.
.fsur_logdet <- function(A) {
  2 * sum(log(diag(chol(A))))
}

# Common axes of the symmetric positive definite matrices `S` (a list),
# with class weights `w`: among the eigenvectors of weighted sums of the
# matrices normalized to unit determinant (equal weights first, then two
# unequal sets) and of each matrix, the candidate D with the smallest
# sum_k w_k sum_j log (D' S_k D)_jj. By Hadamard's inequality that sum is
# at least sum_k w_k log |S_k|, with equality when D diagonalizes every
# S_k, so matrices with a common orientation get it back even when one
# weighted sum has a repeated eigenvalue. For VVE it is the objective
# profiled over the volumes and shapes (Flury's common principal
# components criterion). That criterion is second order in the
# off-diagonal entries (it changes by about 2e-10 for off-diagonal
# entries of 1e-5 in unit matrices), so the equal-weight candidate is
# kept on a near tie only if it also leaves no more off-diagonal mass,
# sum_k w_k |offdiag(D' S_k D)|^2 / |S_k|^2 (first order, beyond
# rounding), than the best candidate.
.fsur_eig_axes <- function(S, w = rep(1, length(S))) {
  K <- length(S)
  M <- nrow(S[[1L]])
  S <- lapply(S, function(x) (x + t(x)) / 2)
  Sn <- lapply(S, function(x) x / exp(.fsur_logdet(x) / M))
  wts <- list(rep(1, K), seq_len(K), exp(-0.7 * seq_len(K)))
  cand <- c(
    lapply(wts, function(a) {
      C <- Reduce(`+`, Map(`*`, Sn, a))
      eigen((C + t(C)) / 2, symmetric = TRUE)$vectors
    }),
    if (K > 1L) lapply(S, function(x) eigen(x, symmetric = TRUE)$vectors))
  crit <- vapply(cand, function(D) {
    sum(w * vapply(Sn, function(x) {
      v <- diag(crossprod(D, x %*% D))
      if (any(v <= 0)) Inf else sum(log(v))
    }, numeric(1)))
  }, numeric(1))
  j <- which.min(crit)
  off <- function(D) {
    sum(w * vapply(Sn, function(x) {
      B <- crossprod(D, x %*% D)
      sum((B - diag(diag(B), M))^2) / sum(x^2)
    }, numeric(1)))
  }
  if (j != 1L && crit[1L] - crit[j] <= 1e-10 * M * sum(w) &&
      off(cand[[1L]]) <= off(cand[[j]]) + 1e-20 * sum(w)) {
    j <- 1L
  }
  cand[[j]]
}

# Covariance CM-step of an eigen family from the weighted scatter matrices
# W_k (with weights summing to n_k): the closed forms of Celeux and
# Govaert (1995), with alternating iterations for VEI, VEE and VEV, and
# for EVE and VVE (.fsur_eig_cm_common(); `Sigma0`, the current
# covariances, gives a warm start that keeps ECM monotone).
.fsur_eig_cm <- function(W, nk, code, maxit = 500L, tol = 1e-10,
                         Sigma0 = NULL) {
  K <- length(W)
  M <- nrow(W[[1L]])
  n <- sum(nk)
  W <- lapply(W, function(x) (x + t(x)) / 2)
  out <- switch(code,
    EII = {
      lam <- sum(vapply(W, function(x) sum(diag(x)), numeric(1))) / (M * n)
      rep(list(lam * diag(M)), K)
    },
    VII = lapply(seq_len(K), function(k)
      sum(diag(W[[k]])) / (M * nk[k]) * diag(M)),
    EVI = {
      ld <- vapply(W, function(x) mean(log(diag(x))), numeric(1))
      lam <- sum(exp(ld)) / n
      lapply(seq_len(K), function(k)
        lam * diag(diag(W[[k]]) / exp(ld[k]), M))
    },
    EVV = {
      ld <- vapply(W, function(x) .fsur_logdet(x) / M, numeric(1))
      lam <- sum(exp(ld)) / n
      lapply(seq_len(K), function(k) lam * W[[k]] / exp(ld[k]))
    },
    EEV = {
      ev <- lapply(W, eigen, symmetric = TRUE)
      Om <- Reduce(`+`, lapply(ev, `[[`, "values"))
      lam <- exp(mean(log(Om))) / n
      a <- Om / exp(mean(log(Om)))
      lapply(ev, function(e) lam * e$vectors %*% (a * t(e$vectors)))
    },
    EVE = , VVE = .fsur_eig_cm_common(W, nk, code, Sigma0, maxit, tol),
    VEI = , VEE = , VEV = {
      # Alternate the volumes and the common (normalized) matrix
      rot_v <- code == "VEV"
      ev <- if (rot_v) lapply(W, eigen, symmetric = TRUE)
      C <- if (code == "VEE") diag(M) else rep(1, M)
      lam <- rep(1, K)
      for (it in seq_len(maxit)) {
        lam_old <- lam
        lam <- vapply(seq_len(K), function(k) {
          tr <- switch(code,
            VEI = sum(diag(W[[k]]) / C),
            VEE = sum(diag(solve(C, W[[k]]))),
            VEV = sum(ev[[k]]$values / C))
          tr / (M * nk[k])
        }, numeric(1))
        C <- switch(code,
          VEI = Reduce(`+`, lapply(seq_len(K), function(k)
            diag(W[[k]]) / lam[k])),
          VEE = Reduce(`+`, lapply(seq_len(K), function(k)
            W[[k]] / lam[k])),
          VEV = Reduce(`+`, lapply(seq_len(K), function(k)
            ev[[k]]$values / lam[k])))
        C <- if (code == "VEE") C / exp(.fsur_logdet(C) / M) else
          C / exp(mean(log(C)))
        if (max(abs(lam - lam_old) / lam) < tol) break
      }
      lapply(seq_len(K), function(k) {
        switch(code,
          VEI = lam[k] * diag(C, M),
          VEE = lam[k] * C,
          VEV = lam[k] * ev[[k]]$vectors %*% (C * t(ev[[k]]$vectors)))
      })
    })
  lapply(out, function(x) (x + t(x)) / 2)
}

# The EVE and VVE CM-step: Sigma_k = lambda_k D A_k D' with a common
# orientation D. Given D, the shapes and volumes are closed form: with
# b_k = diag(D' W_k D), A_k = b_k / g_k and lambda_k = g_k / n_k (VVE) or
# lambda = sum_k g_k / n (EVE), g_k the geometric mean of b_k. Given the
# volumes and shapes, D minimizes sum_k tr(W_k D Omega_k D'), Omega_k =
# (lambda_k A_k)^{-1}, over orthogonal matrices; the MM step of Browne and
# McNicholas (2014) majorizes it through the largest eigenvalue w_k of
# W_k: with F = sum_k (W_k - w_k I) D Omega_k = U S V' (singular value
# decomposition), the update is D = -U V'. Every step lowers the
# objective. The iteration starts from the common axes of the scatter
# matrices (.fsur_eig_axes()) and, when given, of the current covariances
# `Sigma0`; the solution with the smaller objective
# sum_k [n_k log |Sigma_k| + tr(Sigma_k^{-1} W_k)] is kept, and `Sigma0`
# itself (a member of the family) is returned if neither improves on it,
# so the step never lowers the ECM objective.
.fsur_eig_cm_common <- function(W, nk, code, Sigma0 = NULL, maxit = 500L,
                                tol = 1e-10) {
  K <- length(W)
  M <- nrow(W[[1L]])
  n <- sum(nk)
  wmax <- vapply(W, function(x)
    eigen(x, symmetric = TRUE, only.values = TRUE)$values[1L], numeric(1))
  # The closed-form volumes and shapes given D, and the objective there
  given <- function(D) {
    b <- lapply(W, function(x) diag(crossprod(D, x %*% D)))
    g <- vapply(b, function(v) exp(mean(log(v))), numeric(1))
    lam <- if (code == "VVE") g / nk else rep(sum(g) / n, K)
    om <- lapply(seq_len(K), function(k) g[k] / (lam[k] * b[[k]]))
    obj <- sum(M * nk * log(lam)) + sum(vapply(seq_len(K), function(k)
      sum(b[[k]] * om[[k]]), numeric(1)))
    list(D = D, om = om, obj = obj)
  }
  # The objective and orientation always refer to the same D (also when
  # the iteration limit is reached)
  fit_from <- function(D) {
    cur <- given(D)
    for (it in seq_len(maxit)) {
      Fm <- Reduce(`+`, lapply(seq_len(K), function(k)
        (W[[k]] - wmax[k] * diag(M)) %*%
          sweep(cur$D, 2L, cur$om[[k]], `*`)))
      sv <- svd(Fm)
      nxt <- given(-sv$u %*% t(sv$v))
      done <- cur$obj - nxt$obj <= tol * abs(nxt$obj)
      if (nxt$obj <= cur$obj) cur <- nxt
      if (done) break
    }
    list(obj = cur$obj, Sigma = lapply(seq_len(K), function(k)
      cur$D %*% ((1 / cur$om[[k]]) * t(cur$D))))
  }
  best <- fit_from(.fsur_eig_axes(lapply(seq_len(K), function(k)
    W[[k]] / nk[k]), nk))
  if (!is.null(Sigma0)) {
    warm <- fit_from(.fsur_eig_axes(Sigma0))
    if (warm$obj < best$obj) best <- warm
    obj0 <- tryCatch(sum(vapply(seq_len(K), function(k) {
      R <- chol((Sigma0[[k]] + t(Sigma0[[k]])) / 2)
      nk[k] * 2 * sum(log(diag(R))) + sum(diag(chol2inv(R) %*% W[[k]]))
    }, numeric(1))), error = function(e) Inf)
    if (is.finite(obj0) && obj0 < best$obj) {
      best <- list(obj = obj0, Sigma = Sigma0)
    }
  }
  best$Sigma
}

# Row scores of the eigen parameters of class k (added to S): with
# G_i = (w_i u_i u_i' - P_i) / 2, the score of theta_j is
# tau_ik vec(G_i)' vec(d Sigma_k / d theta_j).
.fsur_eig_row_scores <- function(S, prob, k, ck, Uk, wk, tk, pars) {
  map <- prob$map
  M <- prob$M
  a <- rep(seq_len(M), M)
  b <- rep(seq_len(M), each = M)
  G <- 0.5 * wk * Uk[, a, drop = FALSE] * Uk[, b, drop = FALSE]
  # Skewed classes: plus v (Sigma^{-1} delta)(Sigma^{-1} delta)' / 2
  if (!is.null(ck$vd)) G <- G + 0.5 * outer(ck$vd, ck$ud[a] * ck$ud[b])
  if (is.null(prob$miss)) {
    Pv <- as.vector(chol2inv(t(pars$L[[k]])))
    G <- sweep(G, 2L, 0.5 * Pv)
  } else {
    Pr <- t(vapply(ck$pt, function(x) as.vector(x$P), numeric(M^2)))
    G <- G - 0.5 * Pr[prob$miss$pat, , drop = FALSE]
  }
  ds <- .fsur_eig_dsigma(.fsur_eig_build_pars(pars, map, k), map, k)
  Dm <- vapply(ds, as.vector, numeric(M^2))
  dim(Dm) <- c(M^2, length(ds))
  idx <- unlist(map$eig_idx[[k]])
  S[, idx] <- S[, idx] + tk * (G %*% Dm)
  S
}

# Unit scores of the eigen parameters of class k from the random part
# (added to S, unit rows): Sigma^{-1} P_u Sigma^{-1} / 2 per unit (summed
# over the patterns' embedded precisions with missing responses).
.fsur_eig_rpar_scores <- function(S, prob, k, mom, e, tk) {
  map <- prob$map
  M <- prob$M
  G <- if (is.null(prob$miss)) {
    0.5 * .fsur_rpar_P(prob, k, mom) %*% kronecker(mom$Sinv, mom$Sinv)
  } else {
    Reduce(`+`, lapply(seq_along(e$comps[[k]]$pt), function(p) {
      Pp <- e$comps[[k]]$pt[[p]]$P
      0.5 * .fsur_rpar_P(prob, k, mom, p) %*% kronecker(Pp, Pp)
    }))
  }
  ds <- .fsur_eig_dsigma(.fsur_eig_build_pars(e$pars, map, k), map, k)
  Dm <- vapply(ds, as.vector, numeric(M^2))
  dim(Dm) <- c(M^2, length(ds))
  idx <- unlist(map$eig_idx[[k]])
  S[, idx] <- S[, idx] + tk * (G %*% Dm)
  S
}

# .fsur_eig_build() from unpacked parameters (which keep theta).
.fsur_eig_build_pars <- function(pars, map, k) {
  .fsur_eig_build(pars$theta, map, k)
}
