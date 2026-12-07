# Cluster-weighted SUR (cw_formula; Phase 10, P3).
#
# Continuous covariates x of each row (cw_formula) get a Gaussian
# distribution in each class, so the joint density of a unit is
#   sum_k pi_k(z) prod_t phi_P(x_t; mu_k, Psi_k) f_k(y_t | x_t)
# (Diani, Galimberti and Soffritti 2022; Perrone and Soffritti 2024): the
# covariates' own distribution informs class membership. The term is a
# per-row addition to each class's log-density, so panels, weights,
# missing responses, heavy tails and random parameters need nothing more.
# With Psi_k = L L' (log-Cholesky, or log SDs for the diagonal
# structures), xi = x - mu, z = L^{-1} xi and u = Psi^{-1} xi, the scores
# are u for mu and, for L, those of the error covariance (u_a z_b, and
# u_a z_a L_aa - 1 on the log diagonal). Given the posteriors the
# CM-steps are a weighted mean and a weighted scatter matrix (pooled for
# the equal structures), with the eigenvalue bounds of the error
# covariance relative to the covariates' own scale.
#
# The reported log-likelihood is that of (y, x) jointly. Predictions for
# rows without responses use the class probabilities given the
# membership covariates and x, pi_k(z) phi(x; mu_k, Psi_k) / sum_l (...).

# The design of cw_formula: numeric columns, no intercept. `info` (from
# the fit) rebuilds it on new data.
.fsur_cw_matrix <- function(f, data, info = NULL) {
  if (is.null(info)) {
    mf <- tryCatch(stats::model.frame(f, data, na.action = stats::na.pass),
                   error = function(e) {
      stop("Could not evaluate `cw_formula` in `data`: ",
           conditionMessage(e), call. = FALSE)
    })
    tt <- attr(mf, "terms")
    cls <- attr(tt, "dataClasses")
    bad <- names(cls)[!cls %in% c("numeric", "nmatrix.1")]
    if (length(bad)) {
      stop("`cw_formula` takes continuous (numeric) covariates, which get ",
           "a normal distribution in each class; not numeric: ",
           toString(bad), ".", call. = FALSE)
    }
    if (any(attr(tt, "order") > 1L)) {
      stop("`cw_formula` cannot contain interactions: give each covariate ",
           "(or a transformation of it) as its own term.", call. = FALSE)
    }
    X <- stats::model.matrix(tt, mf)
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    if (!ncol(X)) {
      stop("`cw_formula` has no covariates.", call. = FALSE)
    }
    info <- list(terms = tt, formula = f, columns = colnames(X))
    return(list(X = X, info = info))
  }
  tt <- stats::delete.response(info$terms)
  mf <- tryCatch(
    stats::model.frame(tt, data, na.action = stats::na.pass),
    error = function(e) {
      stop("Could not build the `cw_formula` covariates from the data: ",
           conditionMessage(e), call. = FALSE)
    })
  X <- stats::model.matrix(tt, mf)
  X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (!identical(colnames(X), info$columns)) {
    stop("The `cw_formula` covariates from the data do not have the ",
         "columns of the fit.", call. = FALSE)
  }
  list(X = X, info = info)
}

# Weighted mean and covariance of the covariates (the starting values and
# the default of .fsur_cw_pack()).
.fsur_cw_moments <- function(X, w, diag_only = FALSE) {
  mu <- colSums(w * X) / sum(w)
  Xc <- sweep(X, 2L, mu)
  Psi <- crossprod(Xc * sqrt(w)) / sum(w)
  if (diag_only) Psi <- diag(diag(Psi), ncol(X))
  dimnames(Psi) <- list(colnames(X), colnames(X))
  list(mu = mu, Psi = Psi)
}

# Map rows of the covariate parameters (`add` from .fsur_map()).
.fsur_cw_map_rows <- function(cols, K, structure, add) {
  equal <- structure %in% c("equal", "diagonal_equal")
  diag_only <- structure %in% c("diagonal", "diagonal_equal")
  P <- length(cols)
  for (k in seq_len(K)) {
    for (a in seq_len(P)) {
      nm <- paste0("Component", k, ":CW:mean:", cols[a])
      add(nm, "cw", k, NA_character_, cols[a], nm, row = a)
    }
  }
  for (k in if (equal) 1L else seq_len(K)) {
    pre <- if (equal) "Common" else paste0("Component", k)
    comp <- if (equal) NA_integer_ else k
    if (diag_only) {
      for (a in seq_len(P)) {
        add(paste0(pre, ":CW:logSD:", cols[a]), "cw", comp, NA_character_,
            paste0(cols[a], ":", cols[a]),
            paste0(pre, ":CW:Psi:", cols[a], ":", cols[a]), a, a, "log")
      }
    } else {
      vi <- .fsur_vech_index(P)
      for (j in seq_len(nrow(vi))) {
        r <- vi[j, "row"]
        cc <- vi[j, "col"]
        dg <- r == cc
        add(paste0(pre, if (dg) ":CW:logL:" else ":CW:L:", cols[r], ":",
                   cols[cc]), "cw", comp, NA_character_,
            paste0(cols[cc], ":", cols[r]),
            paste0(pre, ":CW:Psi:", cols[cc], ":", cols[r]), r, cc,
            if (dg) "log" else "identity")
      }
    }
  }
}

# Indices of the covariate parameters in the map (added to the map list).
.fsur_cw_index <- function(map_tab, K, structure, cols) {
  if (is.null(cols)) return(list(cw_cols = NULL))
  equal <- structure %in% c("equal", "diagonal_equal")
  cw <- map_tab$block == "cw"
  is_cov <- cw & !is.na(map_tab$col)
  list(
    cw_cols = cols, cw_equal = equal,
    cw_diag = structure %in% c("diagonal", "diagonal_equal"),
    cw_mean_idx = lapply(seq_len(K), function(k)
      which(cw & is.na(map_tab$col) & map_tab$component %in% k)),
    cw_cov_idx = lapply(seq_len(K), function(k) {
      if (equal) which(is_cov) else which(is_cov & map_tab$component %in% k)
    }),
    cw_all = which(cw))
}

# Covariate parameters of each class: list(mu, L, Psi) by class (NULL
# without cw_formula).
.fsur_cw_unpack <- function(theta, map) {
  if (is.null(map$cw_cols)) return(NULL)
  tab <- map$table
  P <- length(map$cw_cols)
  lapply(seq_len(map$K), function(k) {
    mu <- stats::setNames(unname(theta[map$cw_mean_idx[[k]]]), map$cw_cols)
    i <- map$cw_cov_idx[[k]]
    v <- theta[i]
    lg <- tab$transform[i] == "log"
    v[lg] <- exp(v[lg])
    L <- matrix(0, P, P)
    L[cbind(tab$row[i], tab$col[i])] <- v
    Psi <- tcrossprod(L)
    dimnames(Psi) <- list(map$cw_cols, map$cw_cols)
    list(mu = mu, L = L, Psi = Psi)
  })
}

# theta with the covariate parameters of `cw` (list(mu, Psi) by class;
# the defaults of the map when NULL).
.fsur_cw_pack <- function(theta, map, cw = NULL) {
  tab <- map$table
  if (is.null(cw)) cw <- rep(list(map$cw_default), map$K)
  for (k in seq_len(map$K)) {
    theta[map$cw_mean_idx[[k]]] <- cw[[k]]$mu
  }
  for (k in if (map$cw_equal) 1L else seq_len(map$K)) {
    i <- map$cw_cov_idx[[k]]
    S <- cw[[k]]$Psi
    L <- if (map$cw_diag) diag(sqrt(diag(S)), nrow(S)) else t(chol(S))
    v <- L[cbind(tab$row[i], tab$col[i])]
    lg <- tab$transform[i] == "log"
    v[lg] <- log(v[lg])
    theta[i] <- v
  }
  theta
}

# Row log-densities of the covariates in a class, with the quantities of
# its scores.
.fsur_cw_logdens <- function(cwk, X) {
  L <- cwk$L
  Xc <- sweep(X, 2L, cwk$mu)
  Z <- t(forwardsolve(L, t(Xc)))
  U <- t(backsolve(t(L), t(Z)))
  ld <- -0.5 * ncol(X) * log(2 * pi) - sum(log(diag(L))) -
    0.5 * rowSums(Z^2)
  list(ld = ld, Z = Z, U = U)
}

# Row scores of the covariate parameters of class k (added to S, n x
# length(theta), with posteriors tk of the rows).
.fsur_cw_scores <- function(S, cwc, L, tk, map, k) {
  tab <- map$table
  S[, map$cw_mean_idx[[k]]] <- S[, map$cw_mean_idx[[k]]] + tk * cwc$U
  for (j in map$cw_cov_idx[[k]]) {
    a <- tab$row[j]
    b <- tab$col[j]
    s <- if (a == b) cwc$U[, a] * cwc$Z[, a] * L[a, a] - 1 else
      cwc$U[, a] * cwc$Z[, b]
    S[, j] <- S[, j] + tk * s
  }
  S
}

# CM-step of the covariate parameters given the row weights V (w tau):
# weighted means and scatter matrices (pooled for the equal structures),
# within the eigenvalue bounds.
.fsur_cw_update <- function(prob, V) {
  X <- prob$cw$X
  map <- prob$map
  K <- prob$K
  mom <- lapply(seq_len(K), function(k) {
    mu <- colSums(V[, k] * X) / sum(V[, k])
    list(mu = mu, cp = crossprod(sweep(X, 2L, mu) * sqrt(V[, k])))
  })
  wk <- colSums(V)
  Psi <- if (map$cw_equal) {
    rep(list(Reduce(`+`, lapply(mom, `[[`, "cp")) / sum(wk)), K)
  } else {
    lapply(seq_len(K), function(k) mom[[k]]$cp / wk[k])
  }
  lapply(seq_len(K), function(k) {
    S <- Psi[[k]]
    if (map$cw_diag) S <- diag(diag(S), ncol(X))
    S <- .fsur_eigen_bound(S, prob$cw$lo, prob$cw$hi)$Sigma
    dimnames(S) <- list(map$cw_cols, map$cw_cols)
    list(mu = mom[[k]]$mu, Psi = S)
  })
}

# Covariate log-densities of the units (G x K), summed over their rows.
.fsur_cw_units <- function(prob, pars) {
  D <- vapply(seq_len(prob$K), function(k)
    .fsur_cw_logdens(pars$cw[[k]], prob$cw$X)$ld, numeric(prob$n))
  dim(D) <- c(prob$n, prob$K)
  .fsur_unit_sum(D, prob)
}

# Log class probabilities of the units before their responses are seen:
# the membership logit, and with cw_formula also the covariates' densities
# (normalized).
.fsur_x_prior <- function(theta, prob, pars = .fsur_unpack(theta,
                                                          prob$map)) {
  lp <- .fsur_log_prior(theta, prob, pars$gamma)
  if (is.null(prob$cw)) return(lp)
  a <- lp + .fsur_cw_units(prob, pars)
  a - .fsur_lse_rows(a)
}

# The covariates of the problem with their eigenvalue bounds (relative to
# the mean eigenvalue of their overall covariance, as for the errors).
.fsur_cw_setup <- function(cw, w, control) {
  if (is.null(cw)) return(NULL)
  S0 <- .fsur_cw_moments(cw$X, w)$Psi
  sc <- mean(eigen(S0, symmetric = TRUE, only.values = TRUE)$values)
  list(X = cw$X, lo = control$eig_min_rel * sc,
       hi = control$eig_max_rel * sc)
}

# Number of covariate parameters of a class (for the minimum class size).
.fsur_cw_npar <- function(cw) {
  if (is.null(cw)) return(0)
  P <- ncol(cw$X)
  P + P * (P + 1) / 2
}
