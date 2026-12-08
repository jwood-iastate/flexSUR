# Serial correlation within units (Phase 11): first-order autoregressive
# errors, one autocorrelation per equation and class (a diagonal VAR(1)),
#   e_t = Phi_k e_{t-1} + v_t,  v_t ~ N(0, Sigma_k),  Phi_k = diag(rho_k),
# stationary, with the exact likelihood of each unit's observed periods
# (Beach and MacKinnon 1978; Parks 1967 for SUR systems). With
# Gamma_k = Var(e_t), Gamma_k[i, j] = Sigma_k[i, j] / (1 - rho_i rho_j),
# the first observed period of a unit has e ~ N(0, Gamma_k) and a period
# h >= 1 periods after the previous observed one has
#   e_t | e_s ~ N(Phi^h e_s, Gamma - Phi^h Gamma Phi^h),
# whose covariance is Sigma_k * c(h) (elementwise) with
#   c_ij(h) = (1 - (rho_i rho_j)^h) / (1 - rho_i rho_j)
# (c_ij = 1 / (1 - rho_i rho_j) for a first period), so h = 1 gives
# Sigma_k. Each row then contributes log N(u; 0, Sigma_k * c(h)), with
# u = e_t - rho^h * e_s the quasi-differenced residual (u = e_t for a
# first period): its regression scores are those of the quasi-differenced
# regressors x_t - rho^h x_s, and the regression step of ECM is
# generalized least squares on them (one precision per gap). The
# covariances and autocorrelations have no closed-form step, so ECM
# increases the expected complete-data log-likelihood over them with a
# few BFGS iterations (a generalized EM step). Internally
# rho = tanh(Component<k>:atanhRho:<eq>); coef() reports
# Component<k>:rho:<eq>.

# Validate `time_var` (NULL: no serial correlation).
.fsur_ar_check_settings <- function(a, st) {
  tv <- a[["time_var"]]
  if (is.null(tv)) return(NULL)
  if (!is.character(tv) || length(tv) != 1L || is.na(tv)) {
    stop("`time_var` must be the name of one column of `data` (the ",
         "period of each row).", call. = FALSE)
  }
  if (is.null(st$group_var)) {
    stop("`time_var` needs `group_var`: serial correlation is between the ",
         "periods of a unit.", call. = FALSE)
  }
  bad <- c(
    if (!identical(st$family %||% "normal", "normal")) "`family`",
    if (!is.null(st$rpar)) "random parameters",
    if (identical(st$missing, "mar")) "missing = \"mar\"",
    if (.fsur_is_eig(st$covariance)) "eigen-decomposition covariances")
  if (length(bad)) {
    stop("Serial correlation (`time_var`) is not available with ",
         paste(bad, collapse = ", "), ". Use the normal family, ",
         "missing = \"drop\" and covariance \"unrestricted\", \"equal\", ",
         "\"diagonal\" or \"diagonal_equal\".", call. = FALSE)
  }
  if (st$stderr == "boot") {
    stop("Bootstrap standard errors are not available with `time_var`. ",
         "Use stderr = \"normal\", \"robust\" or \"cluster\".",
         call. = FALSE)
  }
  tv
}

# The serial structure of a problem's rows: for each row its previous
# observed row in the same unit (`prev`, NA for a unit's first), the gap
# `h` (0 for a first period), the gap type of each row (`type`, an index
# into the sorted distinct gaps `gaps`), the times `t`, and `back`, the
# position of the row minus that of its previous row in the unit's rows
# (to rebuild `prev` for resampled units). `times` are the time values of
# the rows; `first` makes every row a first period (rows as units).
.fsur_ar_setup <- function(prob, times, time_var, first = FALSE) {
  n <- prob$n
  if (inherits(times, "Date") || inherits(times, "POSIXt")) {
    times <- as.numeric(times)
  }
  if (!is.numeric(times) || anyNA(times) || any(!is.finite(times))) {
    stop("`time_var` (`", time_var, "`) must be numeric (or a Date) with ",
         "no missing values in the rows used.", call. = FALSE)
  }
  prev <- rep(NA_integer_, n)
  back <- rep(NA_integer_, n)
  h <- numeric(n)
  if (!first) {
    ur <- prob$unit_rows %||% as.list(seq_len(n))
    for (rows in ur) {
      if (length(rows) < 2L) next
      tt <- times[rows]
      o <- order(tt)
      if (anyDuplicated(tt)) {
        stop("A unit has two rows with the same `time_var` value. Each ",
             "unit needs at most one row per period.", call. = FALSE)
      }
      d <- diff(tt[o])
      if (any(abs(d - round(d)) > 1e-8)) {
        stop("The periods in `time_var` must be whole numbers (equally ",
             "spaced periods; a gap of h periods is h - 1 missing ",
             "periods).", call. = FALSE)
      }
      cur <- rows[o[-1L]]
      prev[cur] <- rows[o[-length(o)]]
      back[cur] <- o[-1L] - o[-length(o)]
      h[cur] <- round(d)
    }
  }
  gaps <- sort(unique(h))
  list(prev = prev, back = back, h = h, gaps = gaps,
       type = match(h, gaps), t = times, time_var = time_var)
}

# Rows of the serial structure of a resampled problem (.fsur_subset_problem
# with whole units, each unit's rows in their original order).
.fsur_ar_rows <- function(ar, rows) {
  back <- ar$back[rows]
  n <- length(rows)
  prev <- ifelse(is.na(back), NA_integer_, seq_len(n) - back)
  list(prev = as.integer(prev), back = back, h = ar$h[rows], gaps = ar$gaps,
       type = ar$type[rows], t = ar$t[rows], time_var = ar$time_var)
}

# c(h) of the covariance of a row with gap h (0: a first period), and its
# derivative in q = rho_i rho_j.
.fsur_ar_c <- function(rho, h) {
  q <- outer(rho, rho)
  if (h == 0) return(1 / (1 - q))
  (1 - q^h) / (1 - q)
}

.fsur_ar_dc <- function(rho, h) {
  q <- outer(rho, rho)
  if (h == 0) return(1 / (1 - q)^2)
  (1 - q^h - h * q^(h - 1) * (1 - q)) / (1 - q)^2
}

# rho^h of each row (n x M; zero for a first period).
.fsur_ar_rh <- function(rho, ar) {
  out <- outer(ar$h, rho, function(h, r) r^h)
  out[is.na(ar$prev), ] <- 0
  out
}

# Quasi-differenced values A_t - rho^h A_s of the columns of A for
# equation m (A_s = 0 for a first period).
.fsur_ar_qdiff <- function(A, rh_m, ar) {
  p <- ar$prev
  has <- !is.na(p)
  out <- A
  out[has, ] <- A[has, , drop = FALSE] - rh_m[has] * A[p[has], , drop = FALSE]
  out
}

# Residual quantities and the row log-densities of class k with serial
# correlation: E the residuals, Ud the quasi-differenced residuals, U their
# precision-weighted values (Sigma * c(h))^{-1} u, Xt the quasi-differenced
# regressors of each equation, rh = rho^h.
.fsur_component_ar <- function(pars, prob, k) {
  M <- prob$M
  ar <- prob$ar
  rho <- pars$rho[[k]]
  S <- pars$Sigma[[k]]
  E <- prob$Y - .fsur_means(pars$beta[[k]], prob$X[[k]], prob$offset[[k]],
                            prob$n)
  rh <- .fsur_ar_rh(rho, ar)
  has <- !is.na(ar$prev)
  Ud <- E
  Ud[has, ] <- E[has, , drop = FALSE] - rh[has, , drop = FALSE] *
    E[ar$prev[has], , drop = FALSE]
  U <- matrix(0, prob$n, M)
  logdens <- numeric(prob$n)
  Cinv <- vector("list", length(ar$gaps))
  for (j in seq_along(ar$gaps)) {
    r <- which(ar$type == j)
    if (!length(r)) next
    C <- S * .fsur_ar_c(rho, ar$gaps[j])
    L <- tryCatch(t(chol(C)), error = function(e) NULL)
    if (is.null(L)) return(NULL)
    Z <- forwardsolve(L, t(Ud[r, , drop = FALSE]))
    U[r, ] <- t(backsolve(t(L), Z))
    logdens[r] <- -0.5 * M * log(2 * pi) - sum(log(diag(L))) -
      0.5 * colSums(Z^2)
    Cinv[[j]] <- chol2inv(t(L))
  }
  Xt <- lapply(seq_len(M), function(m)
    .fsur_ar_qdiff(prob$X[[k]][[m]], rh[, m], ar))
  list(E = E, Ud = Ud, U = U, logdens = logdens, Xt = Xt, rh = rh,
       Cinv = Cinv, rho = rho)
}

# Row scores of the covariance parameters and autocorrelations of class k
# (weighted by the row posteriors tk), added to S. With
# G = (U U' - C^{-1}) for the row's covariance C = Sigma * c:
#   d log phi / d L_ab = ((G * c) L)_ab  (times L_aa on the log scale),
#   d log phi / d rho_m = U_m h rho_m^(h-1) e_s,m
#                         + sum_j G_mj Sigma_mj c'_mj rho_j,
# and d rho / d atanh(rho) = 1 - rho^2.
.fsur_ar_scores <- function(S, prob, k, ck, tk, pars) {
  map <- prob$map
  tab <- map$table
  ar <- prob$ar
  M <- prob$M
  Lk <- pars$L[[k]]
  Sg <- pars$Sigma[[k]]
  rho <- ck$rho
  U <- ck$U
  ci <- if (is.null(map$eig)) map$cov_idx[[k]] else integer(0)
  ri <- map$ar_idx[[k]]
  for (j in seq_along(ar$gaps)) {
    r <- which(ar$type == j)
    if (!length(r)) next
    h <- ar$gaps[j]
    cm <- .fsur_ar_c(rho, h)
    Ci <- ck$Cinv[[j]]
    Ur <- U[r, , drop = FALSE]
    CL <- (Ci * cm) %*% Lk
    for (jj in ci) {
      a <- tab$row[jj]
      b <- tab$col[jj]
      s <- Ur[, a] * drop(Ur %*% (cm[a, ] * Lk[, b])) - CL[a, b]
      if (tab$transform[jj] == "log") s <- s * Lk[a, a]
      S[r, jj] <- S[r, jj] + tk[r] * s
    }
    dc <- .fsur_ar_dc(rho, h)
    for (m in seq_len(M)) {
      v <- Sg[m, ] * dc[m, ] * rho
      s <- Ur[, m] * drop(Ur %*% v) - sum(Ci[m, ] * v)
      if (h > 0) {
        s <- s + Ur[, m] * h * rho[m]^(h - 1) * ck$E[ar$prev[r], m]
      }
      S[r, ri[m]] <- S[r, ri[m]] + tk[r] * s * (1 - rho[m]^2)
    }
  }
  S
}

# Weighted cross-products of class k for the regression step with serial
# correlation: those of the quasi-differenced regressors and responses
# (at the current autocorrelations, in `ck`), by gap type, each with its
# c(h) (.fsur_gls_system() sums the types).
.fsur_ar_gls_cache <- function(prob, k, v, ck) {
  ar <- prob$ar
  M <- prob$M
  Yt <- prob$Y - vapply(prob$offset[[k]], identity, numeric(prob$n))
  dim(Yt) <- c(prob$n, M)
  Yt <- vapply(seq_len(M), function(m)
    drop(.fsur_ar_qdiff(Yt[, m, drop = FALSE], ck$rh[, m], ar)),
    numeric(prob$n))
  dim(Yt) <- c(prob$n, M)
  types <- lapply(seq_along(ar$gaps), function(j) {
    r <- which(ar$type == j)
    if (!length(r)) return(NULL)
    pk <- list(X = list(lapply(ck$Xt, function(x) x[r, , drop = FALSE])),
               Y = Yt[r, , drop = FALSE], M = M, n = length(r),
               offset = list(rep(list(numeric(length(r))), M)))
    out <- .fsur_gls_cache(pk, 1L, v[r])
    out$cmat <- .fsur_ar_c(ck$rho, ar$gaps[j])
    out
  })
  types <- Filter(Negate(is.null), types)
  out <- types[[1L]]
  out$types <- types
  out
}

# Generalized EM step for the covariance parameters and autocorrelations:
# a few BFGS iterations on the expected complete-data log-likelihood with
# the posteriors `tau` fixed (and the analytic gradient), kept when it
# increases and the covariances stay within the eigenvalue bounds.
.fsur_ar_step <- function(theta, prob, tau, maxit = 20L) {
  map <- prob$map
  idx <- c(unique(unlist(map$cov_idx)), map$ar_all)
  wu <- prob$wu %||% prob$w
  wfix <- list(tau = tau)
  cache <- new.env(parent = emptyenv())
  fn <- function(par) {
    th <- theta
    th[idx] <- par
    e <- .fsur_eval(th, prob, deriv = TRUE, wfix = wfix)
    cache$par <- par
    if (is.null(e) || !is.finite(e$Q)) {
      cache$g <- rep(NA_real_, length(idx))
      return(-1e300)
    }
    cache$g <- colSums(wu * .fsur_scores(th, prob, e))[idx]
    e$Q
  }
  gr <- function(par) {
    if (!identical(cache$par, par)) fn(par)
    cache$g
  }
  f0 <- fn(theta[idx])
  opt <- tryCatch(stats::optim(theta[idx], fn, gr, method = "BFGS",
                               control = list(fnscale = -1, maxit = maxit)),
                  error = function(err) NULL)
  if (is.null(opt) || !is.finite(opt$value) || opt$value <= f0) {
    return(theta)
  }
  th <- theta
  th[idx] <- opt$par
  if (!.fsur_within_bounds(th, prob)) return(theta)
  th
}

# Errors of the rows `i` of class k drawn with serial correlation (in time
# order, each row from its previous one); `L` and `rho` of the class.
.fsur_ar_draw <- function(prob, i, Sigma, rho) {
  ar <- prob$ar
  M <- prob$M
  E <- matrix(0, prob$n, M)
  V <- matrix(0, prob$n, M)
  for (j in seq_along(ar$gaps)) {
    r <- intersect(i, which(ar$type == j))
    if (!length(r)) next
    C <- Sigma * .fsur_ar_c(rho, ar$gaps[j])
    V[r, ] <- matrix(stats::rnorm(length(r) * M), length(r), M) %*% chol(C)
  }
  rh <- .fsur_ar_rh(rho, ar)
  for (tt in sort(unique(ar$t[i]))) {
    r <- i[ar$t[i] == tt]
    p <- ar$prev[r]
    E[r, ] <- V[r, , drop = FALSE]
    has <- !is.na(p)
    if (any(has)) {
      E[r[has], ] <- E[r[has], , drop = FALSE] +
        rh[r[has], , drop = FALSE] * E[p[has], , drop = FALSE]
    }
  }
  E[i, , drop = FALSE]
}
