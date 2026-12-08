# Starting values, the multi-start search (screen, then run and polish the
# best distinct solutions; Biernacki, Celeux and Govaert 2003), the display
# order of components, and label alignment.

# Quantities shared by every start: OLS coefficients by equation (of the
# first component's design), their residuals and residual covariance, the
# eigenvalue bounds relative to the mean eigenvalue of that covariance and,
# for mixtures, the residuals of the one-class SUR fit.
.fsur_baseline <- function(prob, control) {
  w <- prob$w
  cache <- .fsur_gls_cache(prob, 1L, w)
  beta0 <- .fsur_gls_solve(cache, diag(prob$M))
  E0 <- prob$Y - .fsur_means(beta0, prob$X[[1L]], prob$offset[[1L]],
                             prob$n)
  # An equation fitted exactly makes Sigma singular (the likelihood is
  # unbounded): stop with the equations involved.
  rv <- colSums(w * E0^2) / sum(w)
  yv <- apply(prob$Y, 2L, stats::var)
  exact <- !(rv > 1e-12 * pmax(yv, 1e-300))
  if (any(exact)) {
    stop("The residuals of equation(s) ",
         toString(paste0("`", prob$map$eq_names[exact], "`")), " have zero ",
         "variance: the regressors fit the response exactly. Remove the ",
         "equation or the regressors that reproduce the response.",
         call. = FALSE)
  }
  S0 <- crossprod(E0 * sqrt(w)) / sum(w)
  s_scale <- mean(eigen(S0, symmetric = TRUE, only.values = TRUE)$values)
  lo <- control$eig_min_rel * s_scale
  hi <- control$eig_max_rel * s_scale
  S0 <- .fsur_eigen_bound(S0, lo, hi)$Sigma
  dimnames(S0) <- list(prob$map$eq_names, prob$map$eq_names)
  out <- list(beta0 = beta0, E0 = E0, Sigma0 = S0, cache = cache,
              eig_lo = lo, eig_hi = hi)
  # Mixtures: the residuals of the one-class SUR fit, used by the
  # residual_kmeans starts (SPEC 5.6)
  if (prob$K > 1L) {
    sur <- .fsur_sur1(cache, prob, S0, lo, hi)
    out$E_sur <- sur$E
    out$Sigma_sur <- sur$Sigma
  }
  out
}

# One-class SUR by iterated feasible GLS (the CM steps of ECM with one
# component, which converge to the maximum likelihood estimates), on the
# first component's design. Returns the residuals and the covariance.
.fsur_sur1 <- function(cache, prob, S, lo, hi, maxit = 500L, tol = 1e-10) {
  w <- prob$w
  for (it in seq_len(maxit)) {
    beta <- .fsur_gls_solve(cache, S)
    E <- prob$Y - .fsur_means(beta, prob$X[[1L]], prob$offset[[1L]], prob$n)
    S_new <- .fsur_eigen_bound(crossprod(E * sqrt(w)) / sum(w), lo,
                               hi)$Sigma
    done <- max(abs(S_new - S)) <= tol * max(abs(S))
    S <- S_new
    if (done) break
  }
  list(beta = beta, E = E, Sigma = S)
}

# Parameters from posterior probabilities of the units (or a hard
# partition as 0/1 columns) by one pass of the conditional maximization
# steps, starting the GLS step from the one-component residual covariance.
.fsur_theta_from_tau <- function(prob, tau, base) {
  K <- prob$K
  V <- prob$w * .fsur_row_tau(tau, prob)
  beta <- .fsur_cm_beta(prob, lapply(seq_len(K), function(k)
    .fsur_gls_cache(prob, k, V[, k])), rep(list(base$Sigma0), K))
  Sigma <- .fsur_sigma_update(prob, beta, V, prob$structure, prob$eig_lo,
                              prob$eig_hi)$Sigma
  gamma <- if (K > 1L) .fsur_gamma_update(prob, (prob$wu %||% prob$w) * tau)
  rs <- .fsur_rpar_start(prob, beta, Sigma)
  cw <- if (!is.null(prob$cw)) .fsur_cw_update(prob, V)
  # Skewed classes: moment starting values of the skewness (delta = 0 is a
  # stationary point of the ECM, so it must not start there)
  if (.fsur_is_skew(prob$map$family)) {
    sk <- .fsur_skew_start(prob, rs$beta, Sigma, V)
    return(.fsur_pack(sk$beta, sk$Sigma, prob$map, gamma, rs$Lr, cw = cw,
                      skew = sk$skew))
  }
  .fsur_pack(rs$beta, Sigma, prob$map, gamma, rs$Lr, cw = cw)
}

# 0/1 posterior matrix of a partition.
.fsur_onehot <- function(cl, K) {
  tau <- matrix(0, length(cl), K)
  tau[cbind(seq_along(cl), cl)] <- 1
  tau
}

# A user start for a mixture: a named parameter vector (names of coef()),
# a partition or a matrix of posterior probabilities. A partition (matrix)
# has one entry (row) per unit, per analysis row or per row of the data;
# with panels, row-level values must be constant within each unit. Returns
# list(theta = ) for a parameter vector and list(tau = ) (the unit
# posteriors) otherwise.
.fsur_user_start <- function(start, prob) {
  K <- prob$K
  n <- prob$n
  G <- prob$G %||% n
  units <- function(x, len) {
    mat <- is.matrix(x)
    pick <- function(i) if (mat) x[i, , drop = FALSE] else x[i]
    if (len == G) return(x)
    if (len == prob$n_data) {
      x <- pick(prob$rows)
    } else if (len != n) {
      stop("`start` must have one entry (row) per ",
           if (isTRUE(prob$panel)) paste0("unit (", G, "), "),
           "row of `data` (", prob$n_data, ") or row used in estimation (",
           n, ").", call. = FALSE)
    }
    if (!isTRUE(prob$panel)) return(x)
    xm <- if (mat) x else matrix(as.numeric(x), ncol = 1L)
    colnames(xm) <- paste0("V", seq_len(ncol(xm)))
    xu <- tryCatch(.fsur_unit_matrix(xm, prob$unit, G, "the start"),
                   error = function(e) {
                     stop("With `group_var`, a partition or posterior ",
                          "`start` must be constant within each unit.",
                          call. = FALSE)
                   })
    if (mat) xu else drop(xu)
  }
  if (is.matrix(start)) {
    tau <- units(start, nrow(start))
    if (ncol(tau) != K || anyNA(tau) || any(tau < 0) ||
        any(abs(rowSums(tau) - 1) > 1e-6)) {
      stop("A matrix `start` must hold posterior probabilities: ", K,
           " non-negative columns whose rows sum to 1.", call. = FALSE)
    }
    return(list(tau = unname(tau)))
  }
  if (is.numeric(start) && !is.null(names(start))) {
    return(list(theta = NULL))
  }
  if (is.factor(start)) start <- as.integer(start)
  if (is.numeric(start) && is.null(names(start))) {
    cl <- units(start, length(start))
    if (anyNA(cl) || any(!cl %in% seq_len(K))) {
      stop("A partition `start` must hold component numbers 1..", K, ".",
           call. = FALSE)
    }
    return(list(tau = .fsur_onehot(cl, K)))
  }
  stop("`start` must be a named numeric vector with names as in coef(), a ",
       "partition (one component number per row) or a matrix of posterior ",
       "probabilities.", call. = FALSE)
}

# Starts of a mixture: the user's start (if any), then the strategies of
# control$start_strategies in turn, each with its own seed derived from the
# master seed. Each start is a parameter vector (NULL when it could not be
# built, with the reason in `message`). Partitions are drawn for the units
# (k-means on the units' mean residuals with panels).
.fsur_make_starts <- function(prob, st, base, seed) {
  control <- st$control
  K <- prob$K
  G <- prob$G %||% prob$n
  n_starts <- st$n_starts
  seeds <- .fsur_child_seeds(seed, n_starts)
  out <- vector("list", n_starts)
  first <- 1L
  # Class sizes of a unit partition, in rows
  sizes <- function(cl) tabulate(if (isTRUE(prob$panel)) cl[prob$unit] else
    cl, K)
  if (!is.null(st$start)) {
    us <- .fsur_user_start(st$start, prob)
    perm <- NA_character_
    theta <- if (is.null(us$tau)) {
      .fsur_start_theta(st$start, list(base$beta0), prob)
    } else if (!prob$symmetric && isTRUE(control$permute_start)) {
      # Optional (permute_start): the user's partition under label
      # permutations, as the generated partitions
      bp <- .fsur_best_permutation(prob, us$tau, base, seeds[1L])
      perm <- paste(bp$perm, collapse = ",")
      bp$theta
    } else {
      .fsur_theta_from_tau(prob, us$tau, base)
    }
    out[[1L]] <- list(strategy = "user", seed = NA_integer_,
                      permutation = perm, theta = theta, message = NULL)
    first <- 2L
  }
  idx <- seq.int(first, length.out = max(0L, n_starts - first + 1L))
  strat <- rep(control$start_strategies, length.out = length(idx))
  n_km <- 0L
  for (j in seq_along(idx)) {
    s <- idx[j]
    sg <- strat[j]
    if (sg == "residual_kmeans") n_km <- n_km + 1L
    tau <- tryCatch(.fsur_with_seed(seeds[s], switch(sg,
      residual_kmeans = {
        Z <- scale(base$E_sur)
        # Every second k-means start also uses the standardized responses
        if (n_km %% 2L == 0L) Z <- cbind(Z, scale(prob$Y))
        # Cluster-weighted covariates inform the classes too
        if (!is.null(prob$cw)) Z <- cbind(Z, scale(prob$cw$X))
        if (isTRUE(prob$panel)) {
          Z <- .fsur_unit_sum(Z, prob) / lengths(prob$unit_rows)
        }
        km <- stats::kmeans(Z, centers = K, nstart = 1L, iter.max = 100L)
        .fsur_onehot(km$cluster, K)
      },
      random_partition = {
        cl <- sample.int(K, G, replace = TRUE)
        tries <- 1L
        while (any(sizes(cl) < prob$min_n) && tries < 20L) {
          cl <- sample.int(K, G, replace = TRUE)
          tries <- tries + 1L
        }
        .fsur_onehot(cl, K)
      },
      random_soft = {
        Gm <- matrix(stats::rgamma(G * K, shape = 1), G, K)
        Gm / rowSums(Gm)
      })), error = function(e) e)
    perm <- NA_character_
    theta <- if (inherits(tau, "error")) tau else if (!prob$symmetric &&
                                                      sg != "random_soft") {
      # Classes that are not exchangeable: try the partition under label
      # permutations and keep the best (SPEC 5.6)
      tryCatch({
        bp <- .fsur_best_permutation(prob, tau, base, seeds[s])
        perm <- paste(bp$perm, collapse = ",")
        bp$theta
      }, error = function(e) e)
    } else {
      tryCatch(.fsur_theta_from_tau(prob, tau, base), error = function(e) e)
    }
    out[[s]] <- list(strategy = sg, seed = seeds[s], permutation = perm,
                     theta = if (!inherits(theta, "error")) theta,
                     message = if (inherits(theta, "error"))
                       conditionMessage(theta))
  }
  out
}

# A hard partition of non-exchangeable components under label
# permutations: all K! for K <= 4, otherwise min(24, K!) random ones (the
# identity included). Each is turned into parameters by one pass of the
# conditional maximization steps; the permutation with the highest
# log-likelihood is kept.
.fsur_best_permutation <- function(prob, tau, base, seed) {
  K <- prob$K
  P <- if (K <= 4L) .fsur_perms(K) else {
    .fsur_with_seed(seed, rbind(seq_len(K), t(replicate(
      min(24, factorial(K)) - 1L, sample.int(K)))))
  }
  best <- list(ll = -Inf)
  for (r in seq_len(nrow(P))) {
    th <- tryCatch(.fsur_theta_from_tau(prob, tau[, P[r, ], drop = FALSE],
                                        base), error = function(e) NULL)
    if (is.null(th)) next
    ll <- .fsur_objective(th, prob)
    if (ll > best$ll) best <- list(ll = ll, theta = th, perm = P[r, ])
  }
  if (is.null(best$theta)) {
    stop("No label permutation of the partition gave valid parameters.",
         call. = FALSE)
  }
  best
}

# The search for the maximum: one component, a single start (OLS or the
# user's); several components, the starts are screened by short ECM runs,
# the best n_polish distinct ones are run to convergence and polished, and
# the best polished solution is selected. Every start is recorded in the
# start table.
# The runs of the search: closures over the problem, the control and the
# starts only, so that tasks sent to parallel workers do not carry the
# settings (whose formulas hold the user's environments).
.fsur_search_tasks <- function(prob, control, starts = NULL) {
  # Forced here: an unforced argument is a promise that would carry the
  # caller's frame (and the settings) to the workers
  force(prob)
  force(starts)
  ecm <- control$algorithm == "ecm"
  run_full <- function(theta, maxit, cache = NULL) {
    if (ecm) return(.fsur_ecm(theta, prob, control, maxit, cache))
    list(theta = theta, loglik = .fsur_objective(theta, prob),
         iterations = 0L, status = "direct", trace = numeric(0),
         eig_active = FALSE)
  }
  list(
    run_full = run_full,
    # Screening run of start s
    screen = function(s) {
      th <- starts[[s]]$theta
      if (is.null(th)) {
        return(list(theta = NULL, loglik = -Inf, iterations = 0L,
                    status = "error"))
      }
      run_full(th, control$short_em_iter)
    },
    # Run to convergence and polish a screened solution r0
    finish = function(r0) {
      r <- if (ecm) run_full(r0$theta, control$em_maxit) else r0
      pol <- if (!r$status %in% c("degenerate", "error"))
        .fsur_polish(r$theta, prob, control)
      list(run = r, pol = pol)
    })
}

.fsur_search <- function(prob, st, base, seed) {
  control <- st$control
  ecm <- control$algorithm == "ecm"
  run_full <- .fsur_search_tasks(prob, control)$run_full
  if (prob$K == 1L) {
    theta0 <- .fsur_start_theta(st$start, list(base$beta0), prob)
    run <- run_full(theta0, control$em_maxit, base$cache)
    .fsur_progress(st, "ECM", run)
    pol <- .fsur_polish(run$theta, prob, control)
    .fsur_progress(st, "polish", pol)
    table <- data.frame(
      start = 1L, strategy = if (is.null(st$start)) "ols" else "user",
      seed = NA_integer_, permutation = NA_character_,
      loglik_screen = run$loglik,
      iterations = run$iterations, status = run$status, polished = TRUE,
      loglik = pol$loglik, reached_best = TRUE, selected = TRUE,
      stringsAsFactors = FALSE)
    return(list(theta = pol$theta, pol = pol, run = run, table = table))
  }

  starts <- .fsur_make_starts(prob, st, base, seed)
  n_s <- length(starts)
  # The starts and their seeds are fixed above, so the runs below may go to
  # parallel workers (lcsur_control(cores = )) without changing results
  pool <- .fsur_pool_open(control$cores, n_s)
  on.exit(.fsur_pool_close(pool), add = TRUE)
  tasks <- .fsur_search_tasks(prob, control, starts)
  screen <- .fsur_lapply(seq_len(n_s), tasks$screen, pool = pool)
  if (st$verbose) {
    for (s in seq_len(n_s)) {
      message(sprintf("Start %d/%d (%s): log-likelihood %.4f, %s", s, n_s,
                      starts[[s]]$strategy, screen[[s]]$loglik,
                      screen[[s]]$status))
    }
  }
  ll_s <- vapply(screen, `[[`, numeric(1), "loglik")
  status_s <- vapply(screen, `[[`, character(1), "status")
  usable <- is.finite(ll_s) & !status_s %in% c("degenerate", "error")
  if (!any(usable)) {
    stop("No start gave a usable solution: every start ended degenerate or ",
         "with an error. Try fewer ", if (st$vocab == "class") "classes" else
           "components", ", more starts (`n_starts`) or a smaller ",
         "`min_class_n` in lcsur_control().", call. = FALSE)
  }
  ord <- order(ll_s, decreasing = TRUE)
  ord <- ord[usable[ord]]
  chosen <- integer(0)
  for (s in ord) {
    if (length(chosen) >= control$n_polish) break
    if (any(abs(ll_s[chosen] - ll_s[s]) <= 1e-6 * (abs(ll_s[s]) + 1))) next
    chosen <- c(chosen, s)
  }
  full <- pols <- vector("list", n_s)
  final_ll <- rep(NA_real_, n_s)
  iters <- vapply(screen, function(r) as.integer(r$iterations), integer(1))
  status <- status_s
  done <- .fsur_lapply(screen[chosen], tasks$finish, pool = pool)
  for (j in seq_along(chosen)) {
    s <- chosen[j]
    r <- done[[j]]$run
    iters[s] <- iters[s] + if (ecm) r$iterations else 0L
    status[s] <- r$status
    full[[s]] <- r
    if (is.null(done[[j]]$pol)) next
    pols[[s]] <- done[[j]]$pol
    final_ll[s] <- pols[[s]]$loglik
    if (st$verbose) {
      message(sprintf("Start %d run and polished: log-likelihood %.6f", s,
                      final_ll[s]))
    }
  }
  ok <- which(is.finite(final_ll))
  if (!length(ok)) {
    stop("Every candidate solution became degenerate when run to ",
         "convergence. Try fewer ", if (st$vocab == "class") "classes" else
           "components", " or more starts (`n_starts`).", call. = FALSE)
  }
  good <- ok[vapply(ok, function(s)
    .fsur_solution_converged(status[s], pols[[s]]), logical(1))]
  pick <- if (length(good)) good else ok
  best <- pick[which.max(final_ll[pick])]
  best_ll <- final_ll[best]
  tol <- max(1e-6 * abs(best_ll), 1e-4)
  reached <- pmax(ll_s, final_ll, na.rm = TRUE)
  table <- data.frame(
    start = seq_len(n_s),
    strategy = vapply(starts, `[[`, character(1), "strategy"),
    seed = vapply(starts, function(x) as.integer(x$seed), integer(1)),
    permutation = vapply(starts, function(x)
      x$permutation %||% NA_character_, character(1)),
    loglik_screen = ll_s, iterations = iters, status = status,
    polished = seq_len(n_s) %in% chosen, loglik = final_ll,
    reached_best = is.finite(reached) & reached >= best_ll - tol,
    selected = seq_len(n_s) == best, stringsAsFactors = FALSE)
  list(theta = pols[[best]]$theta, pol = pols[[best]], run = full[[best]],
       table = table)
}

.fsur_progress <- function(st, what, r) {
  if (!st$verbose) return(invisible(NULL))
  if (what == "ECM") {
    message(sprintf("ECM: %d iterations, log-likelihood %.6f (%s)",
                    r$iterations, r$loglik, r$status))
  } else {
    message(sprintf("Polished log-likelihood %.6f, max |gradient| %.2e",
                    r$loglik, r$max_grad))
  }
}

# ---- Labels ------------------------------------------------------------------

# Display order of exchangeable components (symmetric specifications only;
# labels are never reordered otherwise): by decreasing size (posterior sum),
# by increasing mean of the first equation's component means, or unchanged.
.fsur_canonical_perm <- function(theta, prob, order_by, symmetric = TRUE) {
  K <- prob$K
  if (K == 1L || !symmetric || order_by == "none") return(seq_len(K))
  e <- .fsur_eval(theta, prob)
  if (order_by == "size") {
    return(order(-colSums((prob$wu %||% prob$w) * e$tau), seq_len(K)))
  }
  m1 <- vapply(seq_len(K), function(k) {
    mu <- .fsur_means(e$pars$beta[[k]], prob$X[[k]], prob$offset[[k]],
                      prob$n)[, 1L]
    sum(prob$w * mu) / sum(prob$w)
  }, numeric(1))
  order(m1, seq_len(K))
}

# Relabel components: new component k is old component perm[k]. The
# membership coefficients are re-expressed against the (fixed) reference
# position.
.fsur_permute <- function(theta, map, perm) {
  if (identical(as.integer(perm), seq_len(map$K))) return(theta)
  p <- .fsur_unpack(theta, map)
  .fsur_pack(p$beta[perm], p$Sigma[perm], map, p$gamma[perm], p$Lr[perm],
             p$phi[perm], p$tail[perm], p$cw[perm], p$rho[perm],
             p$skew[perm])
}

# All permutations of 1..K (one per row).
.fsur_perms <- function(K) {
  if (K == 1L) return(matrix(1L, 1L, 1L))
  P <- .fsur_perms(K - 1L)
  unname(do.call(rbind, lapply(seq_len(K), function(j)
    cbind(j, matrix(setdiff(seq_len(K), j)[P], nrow(P))))))
}

# Label alignment (Stephens 2000): the permutation of the replicate's
# components that best agrees with the original posteriors. `tau0` and
# `tau1` are posteriors of the same units under the original and the
# replicate parameters. Exhaustive for K <= 6, greedy otherwise. A
# replicate is ambiguous when the best and second-best permutations agree
# almost equally well (difference below 5% of the units).
.fsur_align <- function(tau0, tau1) {
  K <- ncol(tau0)
  A <- crossprod(tau0, tau1)
  if (K <= 6L) {
    P <- .fsur_perms(K)
    sc <- apply(P, 1L, function(p) sum(A[cbind(seq_len(K), p)]))
    o <- order(sc, decreasing = TRUE)
    gap <- if (length(o) > 1L) sc[o[1L]] - sc[o[2L]] else Inf
    return(list(perm = P[o[1L], ],
                ambiguous = gap < 0.05 * nrow(tau0)))
  }
  perm <- integer(K)
  B <- A
  for (r in seq_len(K)) {
    ij <- which(B == max(B), arr.ind = TRUE)[1L, ]
    perm[ij[1L]] <- ij[2L]
    B[ij[1L], ] <- -Inf
    B[, ij[2L]] <- -Inf
  }
  list(perm = perm, ambiguous = NA)
}
