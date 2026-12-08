# Penalized (lasso) LC-SUR (Phase 11): L1 penalties on the regression
# coefficients of the classes, for variable selection within classes
# (Khalili and Chen 2007; Stadler, Buhlmann and van de Geer 2010).
#
# The objective is the log-likelihood (penalized by any smooth terms)
# minus lambda sum_j w_j |b_j| over the penalized coefficients: every
# regression coefficient but the intercepts and the columns of smooth
# terms. penalty = "lasso" (Tibshirani 1996) uses w_j = sd(x_j), the lasso
# on standardized regressors; penalty = "adaptive" (Zou 2006) uses
# w_j = 1 / |b_j^|, b^ the unpenalized estimates. The regression step of
# ECM maximizes the expected complete-data log-likelihood minus the
# penalty exactly, by coordinate descent with soft-thresholding (Friedman,
# Hastie and Tibshirani 2010), so ECM increases the penalized objective.
# Polishing maximizes it over the nonzero coefficients (where the penalty
# is differentiable). lambda = NULL fits a grid of lambda values (from the
# smallest that sets every penalized coefficient to zero down), each warm
# started, and keeps the lowest BIC with df = the parameters minus the
# coefficients set to zero.

# The lasso settings of a problem (NULL without a penalty): the theta
# indices of the penalized coefficients, their full-coefficient rows and
# their standardization (sd of the regressor).
.fsur_lasso_setup <- function(prob, penalty, design) {
  if (identical(penalty, "none")) return(NULL)
  map <- prob$map
  reg <- map$reg_theta
  # The full-coefficient row of each free coefficient
  fr <- vapply(map$free, function(g) which(map$g_index == g)[1L],
               integer(1))
  full <- map$full
  sm_cols <- unlist(lapply(design$info, function(ik) lapply(ik, function(i)
    unlist(lapply(i$smooths, `[[`, "columns")))))
  # Coefficients in `restrictions` are not penalized (a free coordinate
  # is then a coefficient itself)
  restricted <- map$natural_table$restricted[map$free]
  pen <- full$column[fr] != "(Intercept)" & !full$column[fr] %in% sm_cols &
    !restricted
  if (!any(pen)) {
    stop("`penalty` needs regression coefficients to penalize other than ",
         "the intercepts, smooth terms and coefficients in `restrictions`.",
         call. = FALSE)
  }
  sdx <- vapply(fr, function(r) {
    x <- prob$X[[full$component[r]]][[full$m[r]]][, full$column[r]]
    stats::sd(x)
  }, numeric(1))
  sdx[!is.finite(sdx) | sdx <= 0] <- 1
  list(type = penalty, idx = reg[pen], fr = fr[pen], sd = sdx[pen],
       w = sdx[pen], lambda = 0)
}

# Penalty weights of the lasso (sd of the regressor) or the adaptive lasso
# (1 / |unpenalized estimate|, capped at 1e8).
.fsur_lasso_weights <- function(las, theta) {
  if (las$type == "lasso") return(las$sd)
  pmin(1 / pmax(abs(unname(theta[las$idx])), 1e-8), 1e8)
}

# The L1 penalty and its gradient (the sign at nonzero coefficients).
.fsur_lasso_value <- function(theta, prob) {
  las <- prob$lasso
  if (is.null(las) || las$lambda == 0) return(0)
  las$lambda * sum(las$w * abs(theta[las$idx]))
}

.fsur_lasso_grad <- function(theta, prob) {
  g <- numeric(length(theta))
  las <- prob$lasso
  if (is.null(las) || las$lambda == 0) return(g)
  g[las$idx] <- las$lambda * las$w * sign(theta[las$idx])
  g
}

# The gradient of the objective with, at the penalized coefficients set to
# zero, the smallest element of the subdifferential,
# sign(g) max(|g| - lambda w, 0): zero at a maximum (the KKT conditions).
.fsur_lasso_kkt <- function(g, theta, prob) {
  las <- prob$lasso
  if (is.null(las) || las$lambda == 0) return(g)
  z <- las$idx[theta[las$idx] == 0]
  lw <- (las$lambda * las$w)[theta[las$idx] == 0]
  g[z] <- sign(g[z]) * pmax(abs(g[z]) - lw, 0)
  g
}

# Indices of theta that are free (not penalized coefficients at zero).
.fsur_lasso_free <- function(theta, prob) {
  las <- prob$lasso
  if (is.null(las) || las$lambda == 0) return(seq_along(theta))
  setdiff(seq_along(theta), las$idx[theta[las$idx] == 0])
}

# Maximize b'x - x'Ax/2 - sum_j pw_j |x_j| by coordinate descent (pw = 0
# for unpenalized coordinates), from x0.
.fsur_cd_solve <- function(A, b, pw, x0, maxit = 1000L, tol = 1e-12) {
  x <- x0
  d <- diag(A)
  for (it in seq_len(maxit)) {
    dmax <- 0
    for (j in seq_along(x)) {
      if (d[j] <= 0) next
      r <- b[j] - sum(A[j, -j] * x[-j])
      xj <- if (pw[j] > 0) sign(r) * max(abs(r) - pw[j], 0) / d[j] else
        r / d[j]
      dmax <- max(dmax, abs(xj - x[j]) * sqrt(d[j]))
      x[j] <- xj
    }
    if (dmax <= tol * (1 + sqrt(sum(d * x^2)))) break
  }
  x
}

# CM-step for the regression coefficients with the L1 penalty, in the
# free coefficients theta_reg (beta_full = B theta_reg + c): the
# penalized normal equations (A + S, b) of all components stacked, solved
# by coordinate descent started from the unpenalized solution.
.fsur_cm_beta_lasso <- function(prob, sys, P, start, caches, Sp) {
  map <- prob$map
  las <- prob$lasso
  K <- prob$K
  Pt <- start[K + 1L]
  A <- matrix(0, Pt, Pt)
  b <- numeric(Pt)
  for (k in seq_len(K)) {
    i <- start[k] + seq_len(P[k])
    A[i, i] <- sys[[k]]$A
    b[i] <- sys[[k]]$b
  }
  if (!is.null(Sp)) A <- A + Sp
  B <- if (map$simple) diag(Pt) else map$B
  cf <- if (map$simple) numeric(Pt) else map$c_full
  BAB <- crossprod(B, A %*% B)
  rhs <- drop(crossprod(B, b - A %*% cf))
  pw <- numeric(ncol(B))
  pw[match(las$idx, map$reg_theta)] <- las$lambda * las$w
  x0 <- .fsur_spd_solve(BAB, rhs)
  th <- .fsur_cd_solve(BAB, rhs, pw, x0)
  bf <- drop(B %*% th) + cf
  lapply(seq_len(K), function(k)
    .fsur_split_beta(bf[start[k] + seq_len(P[k])], caches[[k]]))
}

# Fit at one lambda from theta: ECM (penalized steps), then polishing over
# the nonzero coefficients.
.fsur_lasso_fit <- function(theta, prob, control) {
  run <- if (control$algorithm == "ecm") {
    .fsur_ecm(theta, prob, control, control$em_maxit)
  } else {
    list(theta = theta, loglik = .fsur_objective(theta, prob),
         iterations = 0L, status = "direct", trace = numeric(0))
  }
  if (run$status %in% c("degenerate", "error")) {
    return(list(run = run, pol = NULL, theta = theta))
  }
  pol <- .fsur_polish(run$theta, prob, control)
  list(run = run, pol = pol, theta = pol$theta)
}

# The lasso path (lambda = NULL) or the fits at the user's lambda values,
# from the unpenalized solution theta0. The penalized log-likelihood is
# not concave (the covariances are estimated with the coefficients, and
# the classes are latent), so a fit started from the unpenalized solution
# can stay at a local maximum with nonzero coefficients for large lambda,
# and one started from the zeros at a poor one for small lambda. The path
# is therefore fitted from both ends, each fit started from its neighbor
# (ascending from theta0, descending from the fit with every penalized
# coefficient at zero), and the better of the two (the higher penalized
# log-likelihood) is kept at each lambda. The grid runs up to lambda_max,
# the smallest lambda at which the zero fit is a maximum (its KKT
# conditions hold); when the lowest BIC is at lambda_max with nonzero
# coefficients, the grid is extended upward with the same spacing until
# the BIC increases or every penalized coefficient is zero (at most
# `n_lambda` more values). Returns the selected fit (lowest BIC), the
# problem with its lambda, and the path table.
.fsur_lasso_path <- function(theta0, prob, st) {
  control <- st$control
  las <- prob$lasso
  las$w <- .fsur_lasso_weights(las, theta0)
  at <- function(lambda) utils::modifyList(las, list(lambda = lambda))
  # The fit with every penalized coefficient at zero (a very large lambda)
  prob$lasso <- at(1e10)
  th_zero <- theta0
  th_zero[las$idx] <- 0
  zero <- .fsur_lasso_fit(th_zero, prob, control)
  if (is.null(zero$pol)) {
    stop("The fit with every penalized coefficient at zero failed (ECM ",
         "status \"", zero$run$status, "\"). Try fewer classes.",
         call. = FALSE)
  }
  zero$start <- "zero"
  # lambda_max: max |score| / w at the zero fit
  g <- .fsur_gradient(zero$theta, prob) - .fsur_pen_grad(zero$theta, prob)
  lmax <- max(abs(g[las$idx]) / las$w)
  if (!is.finite(lmax) || lmax <= 0) lmax <- 1
  lambdas <- if (!is.null(st$lambda)) sort(st$lambda) else
    exp(seq(log(lmax * control$lambda_min_ratio), log(lmax),
            length.out = control$n_lambda))
  # The fit at lambda from theta (NULL pol if ECM failed); its penalized
  # log-likelihood
  fit_at <- function(lambda, theta, start) {
    prob$lasso <- at(lambda)
    f <- .fsur_lasso_fit(theta, prob, control)
    f$start <- start
    f
  }
  obj <- function(f) if (is.null(f$pol)) -Inf else f$pol$loglik
  better <- function(a, b) if (obj(b) > obj(a)) b else a
  L <- length(lambdas)
  up <- down <- vector("list", L)
  theta <- theta0
  for (i in seq_len(L)) {
    up[[i]] <- fit_at(lambdas[i], theta, "unpenalized")
    if (!is.null(up[[i]]$pol)) theta <- up[[i]]$theta
  }
  theta <- zero$theta
  for (i in rev(seq_len(L))) {
    # The zero fit is a maximum for lambda >= lambda_max
    down[[i]] <- if (lambdas[i] >= lmax) zero else
      fit_at(lambdas[i], theta, "zero")
    if (!is.null(down[[i]]$pol)) theta <- down[[i]]$theta
  }
  fits <- lapply(seq_len(L), function(i) better(up[[i]], down[[i]]))
  n_bic <- .fsur_n_bic(prob)
  row <- function(lambda, f) {
    ok <- !is.null(f$pol)
    ll <- if (ok) .fsur_loglik(f$theta, prob) else NA_real_
    nz <- if (ok) sum(f$theta[las$idx] != 0) else NA_integer_
    df <- length(theta0) - length(las$idx) + nz
    r <- data.frame(lambda = lambda, loglik = ll, df = df, nonzero = nz,
                    BIC = -2 * ll + df * log(n_bic), start = f$start,
                    status = f$run$status, stringsAsFactors = FALSE)
    if (st$verbose) {
      message(sprintf(paste0("lambda %.4g: log-likelihood %.4f, %s nonzero, ",
                             "BIC %.3f"), lambda, ll, nz, r$BIC))
    }
    r
  }
  rows <- lapply(seq_len(L), function(i) row(lambdas[i], fits[[i]]))
  # Extend the grid while the lowest BIC is at its top
  if (is.null(st$lambda) && L > 1L) {
    step <- lambdas[2L] / lambdas[1L]
    for (j in seq_len(control$n_lambda)) {
      L <- length(lambdas)
      bic <- vapply(rows, `[[`, numeric(1), "BIC")
      if (anyNA(bic) || which.min(bic) != L || rows[[L]]$nonzero == 0L) {
        break
      }
      lam <- lambdas[L] * step
      f <- better(fit_at(lam, fits[[L]]$theta, fits[[L]]$start), zero)
      lambdas <- c(lambdas, lam)
      fits[[L + 1L]] <- f
      rows[[L + 1L]] <- row(lam, f)
    }
  }
  path <- do.call(rbind, rows)
  if (all(is.na(path$BIC))) {
    stop("Every fit of the lasso path failed. Try fewer classes or a ",
         "smaller `lambda`.", call. = FALSE)
  }
  best <- which.min(path$BIC)
  path$selected <- seq_len(nrow(path)) == best
  prob$lasso <- at(lambdas[best])
  list(theta = fits[[best]]$theta, prob = prob, pol = fits[[best]]$pol,
       run = fits[[best]]$run, path = path, lambda_max = lmax)
}

# Sample size of BIC (as in .fsur_finish()).
.fsur_n_bic <- function(prob) {
  wu <- prob$wu
  if (!isTRUE(prob$weighted)) return(prob$G %||% prob$n)
  if (identical(prob$weight_type, "sampling")) sum(wu > 0) else sum(wu)
}

# Validate `penalty` and `lambda`.
.fsur_lasso_check_settings <- function(a, st) {
  penalty <- a[["penalty"]] %||% "none"
  ok <- c("none", "lasso", "adaptive")
  if (!is.character(penalty) || length(penalty) < 1L || anyNA(penalty) ||
      !penalty[1L] %in% ok) {
    stop("`penalty` must be \"none\", \"lasso\" or \"adaptive\".",
         call. = FALSE)
  }
  penalty <- penalty[1L]
  lambda <- a[["lambda"]]
  if (!is.null(lambda)) {
    if (penalty == "none") {
      warning("`lambda` is used only with `penalty`; it was ignored.",
              call. = FALSE)
      lambda <- NULL
    } else if (!is.numeric(lambda) || !length(lambda) || anyNA(lambda) ||
               any(!is.finite(lambda)) || any(lambda < 0)) {
      stop("`lambda` must be NULL (chosen by BIC over a grid) or ",
           "non-negative numbers (one fixes it; several are a grid ",
           "searched by BIC).", call. = FALSE)
    }
  }
  if (penalty != "none" && st$control$algorithm != "ecm") {
    stop("`penalty` needs algorithm = \"ecm\" in lcsur_control() (the ",
         "zeros come from its coordinate-descent regression step).",
         call. = FALSE)
  }
  if (penalty != "none" && st$stderr == "boot") {
    stop("Bootstrap standard errors are not available with `penalty`. ",
         "Use stderr = \"normal\" or \"robust\" (standard errors of the ",
         "selected coefficients, conditional on the selection).",
         call. = FALSE)
  }
  list(penalty = penalty, lambda = lambda)
}

# What the fitted object keeps of the penalty (NULL without one).
.fsur_lasso_info <- function(theta, prob) {
  las <- prob$lasso
  if (is.null(las)) return(NULL)
  nat <- prob$map$table$natural[las$idx]
  list(penalty = las$type, lambda = las$lambda,
       chosen = if (is.null(las$path)) "fixed" else
         if (nrow(las$path) > 1L) "BIC" else "fixed",
       weights = stats::setNames(las$w, nat),
       penalized = nat, zero = nat[theta[las$idx] == 0],
       path = las$path)
}
