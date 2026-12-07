# Simulation validation of flexSUR (SPEC 8.3): parameter recovery, Wald
# coverage, likelihood ratio size and class-number selection over ten
# scenarios. Follows the design of flexCountReg's finite-mixture recovery
# study (inst/validation/finite-mixtures; MIT).
#
# Scenarios (K classes, M equations; x1, x2 ~ N(0, 1), x3 ~ U(0, 1) at the
# row level, z1 ~ N(0, 1) at the unit level):
#   S1a/S1b  K = 2, M = 2, different regressors per equation, error
#            correlations 0.6 / -0.3, constant class probabilities;
#            n = 500 / 2000.
#   S2       K = 2, M = 3, membership logit on z1 (not in the equations);
#            n = 1000.
#   S3       K = 3, M = 2, class 3 drops x3 from equation 2, class-specific
#            membership formulas (z1 for class 1, z2 for class 2); n = 1500.
#   S4a/S4b  K = 2, M = 2, weakly separated classes; n = 500 / 2000.
#   S5       K = 2, M = 2, panel of 300 units x 4 rows, unit-level
#            membership covariate.
#   S6       K = 2, M = 2, data with diagonal error covariances, fitted with
#            unrestricted ones; size of the likelihood ratio test of
#            sur_test(); n = 1000.
#   S7       Panel 400 x 5, normal random slopes (x1 in y1, x2 in y2)
#            correlated across equations (0.5), class-specific scales;
#            analytic engine.
#   S8a/b/c  As S7 with independent terms, the slope of x2 in y2 lognormal;
#            simulation engine with R = 200 / 500 / 1000 draws (the same
#            data for the three).
#   S9a/b/c  Cross-sectional random slopes (identified only through
#            heteroskedasticity): K = 1 with n = 1000 / 5000, K = 2 with
#            n = 5000.
#   S10a     Panel 300 x 5 from K = 3 without random parameters, fitted as
#            K = 3 without and K = 2 with random slopes; selection by BIC
#            and ICL.
#   S10b     Panel 300 x 5 from K = 2 with random slopes, fitted as K = 2
#            with and K = 3 without; selection by BIC and ICL.
#
# The data are simulated here, independently of sim_lcsur(). The true value
# of each parameter is read from its name in coef(), so the comparison does
# not depend on the order of the parameters. Exchangeable classes are
# ordered by the mean of the first equation (lcsur_control(order_by =
# "first_equation_mean")), and the true classes have increasing intercepts
# in y1; S3 has non-exchangeable classes, labelled by its specification.
#
# Every data set has its own L'Ecuyer-CMRG stream: stream j of SEED for the
# scenario's data key, substream r for replicate r, so a scenario's results
# do not depend on REPS or on which other scenarios run. The seeds of the
# fits are drawn from that stream. Each fit gets a status: "ok", "not
# converged" or "error". Summaries use converged fits with finite standard
# errors and report bias, RMSE, Wald 95% coverage with the observed
# information ("normal") and the robust sandwich ("robust"), and their Monte
# Carlo standard errors (MCSE); per scenario, the convergence rate, the share
# of fits whose best log-likelihood was reached by more than one start (NA
# for one-class fits, which run a single deterministic start), the
# median time per fit, the rejection rates of the likelihood ratio test (S6)
# and the selection rates (S10).
#
# Run from the package root (development version) or anywhere with the
# package installed:
#   Rscript inst/validation/lcsur-recovery/lcsur-recovery-study.R
# Environment variables: REPS (replicates per scenario, default 200), SEED
# (default 2031), STARTS (starts per fit with two classes; doubled with
# three; default 5), STARTS_SIM (starts of the simulation-engine fits of S8,
# default 3), SCENARIOS (comma-separated ids, default all), CORES (parallel
# workers, default 1), OUT (results directory; default this script's
# directory in the package source). Outputs: summary.csv (parameters),
# scenarios.csv, info.txt, and the replicate files
# parameter-replicates.csv and fit-replicates.csv (not in the build).

root <- normalizePath(".")
dev <- requireNamespace("pkgload", quietly = TRUE) &&
  file.exists(file.path(root, "DESCRIPTION"))
if (dev) pkgload::load_all(root, quiet = TRUE) else library(flexSUR)

reps <- as.integer(Sys.getenv("REPS", "200"))
seed <- as.integer(Sys.getenv("SEED", "2031"))
starts <- as.integer(Sys.getenv("STARTS", "5"))
starts_sim <- as.integer(Sys.getenv("STARTS_SIM", "3"))
cores <- as.integer(Sys.getenv("CORES", "1"))
out_dir <- Sys.getenv("OUT", file.path(root, "inst", "validation",
                                       "lcsur-recovery"))

# ---- Scenario definitions ------------------------------------------------

cov2 <- function(v1, v2, rho) {
  matrix(c(v1, rho * sqrt(v1 * v2), rho * sqrt(v1 * v2), v2), 2, 2)
}
eq2 <- function(a1, b1, a2, b2, c2 = NULL) {
  list(y1 = c("(Intercept)" = a1, x1 = b1),
       y2 = c(c("(Intercept)" = a2, x2 = b2), if (!is.null(c2)) c(x3 = c2)))
}
f2 <- list(y1 = y1 ~ x1, y2 = y2 ~ x2)
f23 <- list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)
rp2 <- list(y1 = ~ x1, y2 = ~ x2)
# A random-term block: labels, distributions, scales, correlation matrix
rpk <- function(sd, dist = c("n", "n"), R = NULL) {
  list(terms = c("y1:x1", "y2:x2"), dist = dist, sd = sd, R = R)
}
R5 <- matrix(c(1, 0.5, 0.5, 1), 2)

s1 <- list(
  beta = list(eq2(-1, 0.5, 0, 1, -0.5), eq2(1, -1, 2, -0.5, 1)),
  Sigma = list(cov2(1, 1, 0.6), cov2(0.6, 0.8, -0.3)),
  gamma = list(c("(Intercept)" = log(0.6 / 0.4))))
s4 <- list(
  beta = list(eq2(-0.4, 0.6, 0.2, 0.6), eq2(0.4, 0.2, -0.2, 1)),
  Sigma = list(cov2(1, 1, 0.3), cov2(1, 1, 0)),
  gamma = list(c("(Intercept)" = 0)))
s5 <- list(
  beta = list(eq2(-1, -1, 2, -0.5, 1), eq2(1, 0.5, 0, 1, -0.5)),
  Sigma = list(cov2(0.6, 0.8, -0.3), cov2(1, 1, 0.5)),
  gamma = list(c("(Intercept)" = 0.3, z1 = 1)))
s7 <- c(s5[c("beta", "Sigma", "gamma")],
        list(rp = list(rpk(c(0.5, 0.4), R = R5), rpk(c(0.3, 0.6), R = R5))))
s8 <- list(
  beta = list(eq2(-1, -1, 2, 0.3, 1), eq2(1, 0.5, 0, -0.2, -0.5)),
  Sigma = list(cov2(0.6, 0.8, -0.3), cov2(1, 1, 0.5)),
  gamma = list(c("(Intercept)" = -0.3, z1 = -1)),
  rp = list(rpk(c(0.3, 0.3), c("n", "ln")), rpk(c(0.4, 0.4), c("n", "ln"))))
s9a <- list(beta = list(eq2(1, 0.5, -1, 1)), Sigma = list(cov2(1, 1, 0.3)),
            rp = list(rpk(c(0.5, 0.5))))
s9c <- list(beta = list(eq2(-1, 0.5, 0, 1), eq2(1.5, -0.5, 1, -0.5)),
            Sigma = list(cov2(1, 1, 0.3), cov2(0.8, 0.8, -0.3)),
            gamma = list(c("(Intercept)" = 0)),
            rp = list(rpk(c(0.5, 0.5)), rpk(c(0.3, 0.6))))
s10a <- list(beta = list(eq2(-2, 0.5, 0, 1), eq2(0, 1, 1, 0.5),
                         eq2(2, 1.5, 2, 0)),
             Sigma = rep(list(cov2(1, 1, 0.3)), 3),
             gamma = list(c("(Intercept)" = 0), c("(Intercept)" = 0)))
s10b <- list(beta = list(eq2(-1, 0.5, 0, 1), eq2(1, 1, 1, 0.5)),
             Sigma = rep(list(cov2(1, 1, 0.3)), 2),
             gamma = list(c("(Intercept)" = 0)),
             rp = list(rpk(c(0.5, 0.5)), rpk(c(0.4, 0.4))))
s2 <- list(
  beta = list(list(y1 = c("(Intercept)" = -1, x1 = 0.5),
                   y2 = c("(Intercept)" = 0, x2 = 1),
                   y3 = c("(Intercept)" = 1, x1 = 0.3, x3 = -1)),
              list(y1 = c("(Intercept)" = 1, x1 = -0.8),
                   y2 = c("(Intercept)" = 1.5, x2 = -0.5),
                   y3 = c("(Intercept)" = -1, x1 = -0.4, x3 = 1))),
  Sigma = list(0.5 * diag(3) + 0.5,
               diag(sqrt(c(0.7, 0.6, 0.9))) %*%
                 matrix(c(1, -0.3, 0, -0.3, 1, 0.2, 0, 0.2, 1), 3) %*%
                 diag(sqrt(c(0.7, 0.6, 0.9)))),
  gamma = list(c("(Intercept)" = 0.3, z1 = 1)))
s3 <- list(
  beta = list(eq2(1, 1, 0, 1, -1), eq2(-2, -1, 3, -0.5, 1),
              eq2(4, 0.5, -3, 0.5)),
  Sigma = list(cov2(1, 1, 0.5), cov2(0.5, 0.8, -0.2 / sqrt(0.4)),
               cov2(0.8, 0.6, 0)),
  gamma = list(c("(Intercept)" = 0.5, z1 = 1),
               c("(Intercept)" = 0, z2 = -1)))

# One model to fit: lcsur() arguments besides formula, data and seed
model <- function(name, classes, ..., truth = TRUE, multi = 1) {
  list(name = name, args = list(classes = classes, ...), truth = truth,
       multi = multi)
}
scn <- function(id, key, sp, G, T = 1L, models, cost = 1) {
  list(id = id, key = key, sp = sp, G = G, T = T, models = models,
       cost = cost)
}
scenarios <- list(
  scn("S1a", "S1a", s1, 500, models = list(model("K2", 2, formula = f23))),
  scn("S1b", "S1b", s1, 2000, models = list(model("K2", 2, formula = f23)),
      cost = 2),
  scn("S2", "S2", s2, 1000, models = list(model(
    "K2", 2, formula = list(y1 = y1 ~ x1, y2 = y2 ~ x2,
                            y3 = y3 ~ x1 + x3), membership = ~ z1))),
  scn("S3", "S3", s3, 1500, models = list(model(
    "K3", 3, formula = f23, membership = list(Class1 = ~ z1, Class2 = ~ z2),
    class_formula = list(Class3 = list(y2 = ~ x2)), multi = 2)), cost = 3),
  scn("S4a", "S4a", s4, 500, models = list(model("K2", 2, formula = f2))),
  scn("S4b", "S4b", s4, 2000, models = list(model("K2", 2, formula = f2)),
      cost = 2),
  scn("S5", "S5", s5, 300, 4, models = list(model(
    "K2", 2, formula = f23, membership = ~ z1, group_var = "id"))),
  scn("S6", "S6", c(s1[c("beta", "gamma")],
                    list(Sigma = list(diag(c(1, 0.8)), diag(c(0.6, 1))))),
      1000, models = list(model("K2", 2, formula = f23))),
  scn("S7", "S7", s7, 400, 5, models = list(model(
    "K2_rp", 2, formula = f23, membership = ~ z1, group_var = "id",
    rpar_formula = rp2, correlated = TRUE)), cost = 20),
  scn("S8a", "S8", s8, 400, 5, models = list(model(
    "K2_rp", 2, formula = f23, membership = ~ z1, group_var = "id",
    rpar_formula = rp2, rpardists = c("y1:x1" = "n", "y2:x2" = "ln"),
    rpar_draws = 200)), cost = 150),
  scn("S8b", "S8", s8, 400, 5, models = list(model(
    "K2_rp", 2, formula = f23, membership = ~ z1, group_var = "id",
    rpar_formula = rp2, rpardists = c("y1:x1" = "n", "y2:x2" = "ln"),
    rpar_draws = 500)), cost = 400),
  scn("S8c", "S8", s8, 400, 5, models = list(model(
    "K2_rp", 2, formula = f23, membership = ~ z1, group_var = "id",
    rpar_formula = rp2, rpardists = c("y1:x1" = "n", "y2:x2" = "ln"),
    rpar_draws = 1000)), cost = 800),
  scn("S9a", "S9a", s9a, 1000, models = list(model(
    "K1_rp", 1, formula = f2, rpar_formula = rp2))),
  scn("S9b", "S9b", s9a, 5000, models = list(model(
    "K1_rp", 1, formula = f2, rpar_formula = rp2)), cost = 3),
  scn("S9c", "S9c", s9c, 5000, models = list(model(
    "K2_rp", 2, formula = f2, rpar_formula = rp2)), cost = 15),
  scn("S10a", "S10a", s10a, 300, 5, models = list(
    model("K3", 3, formula = f2, group_var = "id", multi = 2),
    model("K2_rp", 2, formula = f2, group_var = "id", rpar_formula = rp2,
          truth = FALSE)), cost = 15),
  scn("S10b", "S10b", s10b, 300, 5, models = list(
    model("K2_rp", 2, formula = f2, group_var = "id", rpar_formula = rp2),
    model("K3", 3, formula = f2, group_var = "id", truth = FALSE,
          multi = 2)), cost = 15))
keys <- unique(vapply(scenarios, `[[`, character(1), "key"))

pick <- trimws(strsplit(Sys.getenv("SCENARIOS", ""), ",")[[1]])
if (length(pick)) {
  ids <- vapply(scenarios, `[[`, character(1), "id")
  bad <- setdiff(pick, ids)
  if (length(bad)) stop("Unknown scenario(s): ", toString(bad))
  scenarios <- scenarios[ids %in% pick]
}

# ---- Data and truth ------------------------------------------------------

simulate_data <- function(sp, G, T) {
  K <- length(sp$beta)
  eqs <- names(sp$beta[[1L]])
  M <- length(eqs)
  id <- rep(seq_len(G), each = T)
  n <- G * T
  zu <- matrix(stats::rnorm(2 * G), G, 2, dimnames = list(NULL,
                                                          c("z1", "z2")))
  d <- data.frame(id = id, z1 = zu[id, 1], z2 = zu[id, 2],
                  x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                  x3 = stats::runif(n))
  eta <- matrix(0, G, K)
  for (k in seq_along(sp$gamma)) {
    g <- sp$gamma[[k]]
    eta[, k] <- cbind("(Intercept)" = 1, zu)[, names(g), drop = FALSE] %*% g
  }
  p <- exp(eta - apply(eta, 1L, max))
  p <- p / rowSums(p)
  clu <- if (K == 1L) rep(1L, G) else
    apply(p, 1L, function(pr) sample.int(K, 1L, prob = pr))
  X <- cbind("(Intercept)" = 1, x1 = d$x1, x2 = d$x2, x3 = d$x3)
  Y <- matrix(0, n, M, dimnames = list(NULL, eqs))
  for (k in seq_len(K)) {
    i <- which(clu[id] == k)
    for (m in seq_len(M)) {
      b <- sp$beta[[k]][[m]]
      Y[i, m] <- X[i, names(b), drop = FALSE] %*% b
    }
    rk <- sp$rp[[k]]
    if (!is.null(rk)) {
      Z <- matrix(stats::rnorm(G * length(rk$terms)), G)
      if (!is.null(rk$R)) Z <- Z %*% chol(rk$R)
      for (q in seq_along(rk$terms)) {
        lab <- strsplit(rk$terms[q], ":", fixed = TRUE)[[1L]]
        loc <- sp$beta[[k]][[lab[1L]]][[lab[2L]]]
        cu <- if (rk$dist[q] == "ln") exp(loc + rk$sd[q] * Z[, q]) else
          loc + rk$sd[q] * Z[, q]
        # The fixed part used the location; add the unit's deviation
        Y[i, lab[1L]] <- Y[i, lab[1L]] + (cu[id[i]] - loc) * X[i, lab[2L]]
      }
    }
    Y[i, ] <- Y[i, ] + matrix(stats::rnorm(length(i) * M), ncol = M) %*%
      chol(sp$Sigma[[k]])
  }
  d[eqs] <- as.data.frame(Y)
  d
}

# The true value of each parameter, from its name in coef().
truth_of <- function(nm, sp) {
  eqs <- names(sp$beta[[1L]])
  vapply(nm, function(s) {
    p <- strsplit(s, ":", fixed = TRUE)[[1L]]
    if (p[1L] == "Membership") {
      g <- sp$gamma[[as.integer(sub("Component", "", p[2L]))]]
      return(unname(g[p[3L]]))
    }
    k <- as.integer(sub("Component", "", p[1L]))
    switch(p[2L],
      Sigma = {
        S <- sp$Sigma[[k]]
        dimnames(S) <- list(eqs, eqs)
        S[p[3L], p[4L]]
      },
      SD = {
        rk <- sp$rp[[k]]
        rk$sd[match(paste(p[3L], p[4L], sep = ":"), rk$terms)]
      },
      Chol = {
        rk <- sp$rp[[k]]
        rc <- strsplit(sub("^Component[0-9]+:Chol:", "", s), "|",
                       fixed = TRUE)[[1L]]
        L <- t(chol(diag(rk$sd) %*% rk$R %*% diag(rk$sd)))
        L[match(rc[1L], rk$terms), match(rc[2L], rk$terms)]
      },
      unname(sp$beta[[k]][[p[2L]]][p[3L]]))
  }, numeric(1))
}

# ---- Streams -------------------------------------------------------------

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
base_stream <- .Random.seed
key_stream <- function(key) {
  s <- base_stream
  for (i in seq_len(match(key, keys))) s <- parallel::nextRNGStream(s)
  s
}
rep_stream <- function(key, r) {
  s <- key_stream(key)
  for (i in seq_len(r)) s <- parallel::nextRNGSubStream(s)
  s
}

# ---- One task: a scenario and a replicate --------------------------------

one_task <- function(task) {
  sc <- scenarios[[task$s]]
  r <- task$r
  assign(".Random.seed", rep_stream(sc$key, r), envir = globalenv())
  d <- simulate_data(sc$sp, sc$G, sc$T)
  fit_seeds <- sample.int(.Machine$integer.max, length(sc$models))
  pars <- list()
  fits <- list()
  for (j in seq_along(sc$models)) {
    mo <- sc$models[[j]]
    sim <- !is.null(mo$args$rpardists)
    ns <- if (sim) starts_sim else starts * mo$multi
    args <- c(list(data = d, n_starts = ns, seed = fit_seeds[j],
                   keep_data = sc$id == "S6",
                   control = lcsur_control(order_by = "first_equation_mean")),
              mo$args)
    t0 <- proc.time()[["elapsed"]]
    m <- tryCatch(suppressWarnings(do.call(lcsur, args)),
                  error = function(e) e)
    secs <- proc.time()[["elapsed"]] - t0
    fr <- data.frame(scenario = sc$id, replicate = r, model = mo$name,
                     truth_model = mo$truth, status = "error",
                     loglik = NA_real_, df = NA_real_, BIC = NA_real_,
                     ICL = NA_real_, reached_best = NA_integer_,
                     n_starts = ns, seconds = secs, p_sur = NA_real_,
                     message = NA_character_, stringsAsFactors = FALSE)
    if (inherits(m, "error")) {
      fr$message <- conditionMessage(m)
      fits[[j]] <- fr
      next
    }
    fr$status <- if (isTRUE(m$converged)) "ok" else "not converged"
    fr$loglik <- m$loglik
    fr$df <- m$df
    fr$BIC <- m$BIC
    fr$ICL <- m$ICL
    # One-class fits run a single deterministic start: no multi-start share
    fr$reached_best <- if (nrow(m$model$starts) > 1L)
      sum(m$model$starts$reached_best, na.rm = TRUE) else NA_integer_
    if (sc$id == "S6") {
      st <- tryCatch(sur_test(m), error = function(e) NULL)
      if (!is.null(st)) fr$p_sur <- st$p.value
    }
    fits[[j]] <- fr
    if (!mo$truth) next
    est <- stats::coef(m)
    se_n <- sqrt(diag(stats::vcov(m)))
    se_r <- tryCatch(sqrt(diag(stats::vcov(m, type = "robust"))),
                     error = function(e) rep(NA_real_, length(est)))
    pars[[j]] <- data.frame(
      scenario = sc$id, replicate = r, model = mo$name, term = names(est),
      truth = truth_of(names(est), sc$sp), estimate = unname(est),
      se_normal = unname(se_n), se_robust = unname(se_r),
      status = fr$status, stringsAsFactors = FALSE)
  }
  list(pars = do.call(rbind, pars), fits = do.call(rbind, fits))
}

tasks <- do.call(rbind, lapply(seq_along(scenarios), function(s)
  data.frame(s = s, r = seq_len(reps), cost = scenarios[[s]]$cost)))
tasks <- tasks[order(-tasks$cost, tasks$s, tasks$r), ]
task_list <- split(tasks, seq_len(nrow(tasks)))

t_start <- proc.time()[["elapsed"]]
if (cores > 1L) {
  cl <- parallel::makeCluster(cores)
  parallel::clusterExport(cl, c(
    "root", "dev", "scenarios", "keys", "base_stream", "starts",
    "starts_sim", "simulate_data", "truth_of", "key_stream", "rep_stream"))
  parallel::clusterEvalQ(cl, {
    RNGkind("L'Ecuyer-CMRG")
    if (dev) pkgload::load_all(root, quiet = TRUE) else library(flexSUR)
  })
  res <- parallel::parLapplyLB(cl, task_list, one_task)
  parallel::stopCluster(cl)
} else {
  res <- lapply(task_list, one_task)
}
wall <- proc.time()[["elapsed"]] - t_start
params <- do.call(rbind, lapply(res, `[[`, "pars"))
fits <- do.call(rbind, lapply(res, `[[`, "fits"))
params <- params[order(match(params$scenario, vapply(scenarios, `[[`,
                                                       character(1), "id")),
                       params$replicate), ]
fits <- fits[order(match(fits$scenario, vapply(scenarios, `[[`,
                                                 character(1), "id")),
                   fits$replicate, fits$model), ]
rownames(params) <- rownames(fits) <- NULL

# ---- Summaries -----------------------------------------------------------

z <- stats::qnorm(0.975)
prop <- function(x) c(mean(x), sqrt(mean(x) * (1 - mean(x)) / length(x)))
summary_table <- do.call(rbind, lapply(
  split(params, list(params$scenario, params$term), drop = TRUE),
  function(d) {
    ok <- d$status == "ok" & is.finite(d$se_normal)
    k <- sum(ok)
    if (!k) return(NULL)
    e <- d$estimate[ok] - d$truth[ok]
    cn <- abs(e) <= z * d$se_normal[ok]
    okr <- is.finite(d$se_robust[ok])
    cr <- abs(e[okr]) <= z * d$se_robust[ok][okr]
    data.frame(scenario = d$scenario[1], term = d$term[1],
               truth = d$truth[1], used = k,
               mean_estimate = mean(d$estimate[ok]), bias = mean(e),
               mcse_bias = stats::sd(e) / sqrt(k), rmse = sqrt(mean(e^2)),
               sd_estimate = stats::sd(d$estimate[ok]),
               mean_se_normal = mean(d$se_normal[ok]),
               mean_se_robust = mean(d$se_robust[ok][okr]),
               coverage_normal = mean(cn),
               mcse_coverage_normal = prop(cn)[2],
               coverage_robust = if (length(cr)) mean(cr) else NA_real_,
               mcse_coverage_robust = if (length(cr)) prop(cr)[2] else
                 NA_real_,
               stringsAsFactors = FALSE)
  }))
ord <- order(match(summary_table$scenario, vapply(scenarios, `[[`,
                                                  character(1), "id")),
             match(summary_table$term, unique(params$term)))
summary_table <- summary_table[ord, ]
rownames(summary_table) <- NULL

scen_table <- do.call(rbind, lapply(scenarios, function(sc) {
  f <- fits[fits$scenario == sc$id, ]
  ft <- f[f$truth_model, ]
  s <- summary_table[summary_table$scenario == sc$id, ]
  out <- data.frame(
    scenario = sc$id, units = sc$G, rows_per_unit = sc$T,
    fits = nrow(ft), converged = mean(ft$status == "ok"),
    errors = sum(ft$status == "error"),
    multi_start_best = if (any(!is.na(ft$reached_best)))
      mean(ft$reached_best > 1, na.rm = TRUE) else NA_real_,
    median_seconds = stats::median(ft$seconds),
    max_abs_bias_over_mcse = if (nrow(s))
      max(abs(s$bias / s$mcse_bias), na.rm = TRUE) else NA_real_,
    min_coverage_normal = if (nrow(s)) min(s$coverage_normal) else NA_real_,
    max_coverage_normal = if (nrow(s)) max(s$coverage_normal) else NA_real_,
    min_coverage_robust = if (nrow(s))
      min(s$coverage_robust, na.rm = TRUE) else NA_real_,
    reject_05 = NA_real_, mcse_reject_05 = NA_real_, reject_10 = NA_real_,
    select_true_bic = NA_real_, select_true_icl = NA_real_,
    stringsAsFactors = FALSE)
  if (sc$id == "S6") {
    p <- ft$p_sur[is.finite(ft$p_sur)]
    out$reject_05 <- prop(p < 0.05)[1]
    out$mcse_reject_05 <- prop(p < 0.05)[2]
    out$reject_10 <- mean(p < 0.10)
  }
  if (length(sc$models) > 1L) {
    both <- split(f, f$replicate)
    sel <- vapply(both, function(b) {
      if (any(b$status == "error")) return(c(NA, NA))
      c(b$truth_model[which.min(b$BIC)], b$truth_model[which.min(b$ICL)])
    }, logical(2))
    out$select_true_bic <- mean(sel[1, ], na.rm = TRUE)
    out$select_true_icl <- mean(sel[2, ], na.rm = TRUE)
  }
  out
}))

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(params, file.path(out_dir, "parameter-replicates.csv"),
                 row.names = FALSE)
utils::write.csv(fits, file.path(out_dir, "fit-replicates.csv"),
                 row.names = FALSE)
utils::write.csv(summary_table, file.path(out_dir, "summary.csv"),
                 row.names = FALSE)
utils::write.csv(scen_table, file.path(out_dir, "scenarios.csv"),
                 row.names = FALSE)
fmt <- function(x) formatC(x, digits = 3, format = "g")
info <- c(
  "flexSUR simulation validation (inst/validation/lcsur-recovery)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("R:", R.version.string),
  paste("flexSUR:", as.character(utils::packageVersion("flexSUR"))),
  paste("RNG:", paste(RNGkind(), collapse = ", ")),
  paste("REPS =", reps, " SEED =", seed, " STARTS =", starts,
        " STARTS_SIM =", starts_sim, " CORES =", cores),
  paste("Scenarios:", toString(vapply(scenarios, `[[`, character(1),
                                      "id"))),
  paste("Wall time (minutes):", round(wall / 60, 1)),
  "",
  "Fit statuses (all models):",
  utils::capture.output(print(table(fits$scenario, fits$status))),
  "",
  "Per scenario (fits of the true model):",
  utils::capture.output(print(data.frame(
    scenario = scen_table$scenario, conv = fmt(scen_table$converged),
    multi = fmt(scen_table$multi_start_best),
    sec = fmt(scen_table$median_seconds),
    bias_mcse = fmt(scen_table$max_abs_bias_over_mcse),
    cov_n = paste(fmt(scen_table$min_coverage_normal),
                  fmt(scen_table$max_coverage_normal), sep = "-"),
    cov_r_min = fmt(scen_table$min_coverage_robust)), row.names = FALSE)),
  "",
  if (any(scen_table$scenario == "S6"))
    with(scen_table[scen_table$scenario == "S6", ],
         paste0("S6 sur_test() rejection rate at 5%: ", fmt(reject_05),
                " (MCSE ", fmt(mcse_reject_05), "); at 10%: ",
                fmt(reject_10))),
  vapply(which(!is.na(scen_table$select_true_bic)), function(i)
    paste0(scen_table$scenario[i], " true model selected: BIC ",
           fmt(scen_table$select_true_bic[i]), ", ICL ",
           fmt(scen_table$select_true_icl[i])), character(1)))
writeLines(info, file.path(out_dir, "info.txt"))
