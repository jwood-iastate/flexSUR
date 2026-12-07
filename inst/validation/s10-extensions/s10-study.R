# Quick recovery checks of the Phase 10 extensions: three scenarios with
# two classes and two equations (y1 ~ x1, y2 ~ x2 + x3), constant class
# proportions (0.6, 0.4) and 500 rows.
#
#   cn   contaminated-normal errors: in each class 8% of the rows have
#        their error covariance inflated 10 times. Fitted with
#        family = "cn" and with normal errors. Reports bias, RMSE and Wald
#        95% coverage of the regression coefficients and of alpha and eta,
#        and the rates at which contaminated and clean rows get an outlier
#        probability above 0.5.
#   cw   classes that differ mainly in their covariate profiles (x1, x2):
#        fitted with cw_formula = ~ x1 + x2 and without. Reports the
#        regression coefficients and the share of rows whose modal class
#        is their true class.
#   mar  normal errors; y2 missing with probability plogis(-1.5 + 1.2 y1),
#        so missingness depends on the observed y1 (missing at random,
#        not completely at random). Fitted with missing = "mar" and with
#        complete cases (missing = "drop"). Reports the regression
#        coefficients.
#
# The classes are put in the order of the truth by matching the y1
# intercepts (cn, mar) or the class means of x1 (cw). Each replicate has
# its own L'Ecuyer-CMRG stream derived from SEED; the starts of each fit
# use a seed drawn from that stream. Every fit gets a status: "ok", "not
# converged" or "error"; summaries use converged fits with finite
# standard errors, with Monte Carlo standard errors (MCSE).
#
# Run from the package root (development version) or anywhere with the
# package installed:
#   Rscript inst/validation/s10-extensions/s10-study.R
# Environment variables: REPS (default 20), SEED (default 2031), STARTS
# (starts per fit, default 6), OUT (results directory; default this
# script's directory in the package source).

root <- normalizePath(".")
if (requireNamespace("pkgload", quietly = TRUE) &&
    file.exists(file.path(root, "DESCRIPTION"))) {
  pkgload::load_all(root, quiet = TRUE)
} else {
  library(flexSUR)
}

reps <- as.integer(Sys.getenv("REPS", "20"))
seed <- as.integer(Sys.getenv("SEED", "2031"))
starts <- as.integer(Sys.getenv("STARTS", "6"))
out_dir <- Sys.getenv("OUT", file.path(root, "inst", "validation",
                                       "s10-extensions"))
n <- 500L
forms <- list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3)

beta <- list(
  c(y1_0 = 1, y1_x1 = 0.5, y2_0 = 0, y2_x2 = 1, y2_x3 = -0.5),
  c(y1_0 = -1, y1_x1 = -1, y2_0 = 2, y2_x2 = -0.5, y2_x3 = 1))
beta_cw <- list(
  c(y1_0 = 1, y1_x1 = 0.5, y2_0 = 0, y2_x2 = 1, y2_x3 = 0),
  c(y1_0 = 1.5, y1_x1 = -0.2, y2_0 = 0.5, y2_x2 = 1, y2_x3 = 0))
Sig <- list(matrix(c(1, 0.5, 0.5, 1), 2), matrix(c(0.6, -0.2, -0.2, 0.8), 2))
alpha <- 0.08
eta <- 10

reg_names <- function(k) {
  paste0("Component", k, c(":y1:(Intercept)", ":y1:x1", ":y2:(Intercept)",
                           ":y2:x2", ":y2:x3"))
}
truth_reg <- function(b) {
  stats::setNames(c(b[[1]], b[[2]]), c(reg_names(1), reg_names(2)))
}

simulate_rows <- function(scenario) {
  cl <- ifelse(stats::runif(n) < 0.6, 1L, 2L)
  d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                  x3 = stats::runif(n))
  b <- beta
  if (scenario == "cw") {
    d$x1 <- stats::rnorm(n, ifelse(cl == 1, -1, 1.5))
    d$x2 <- stats::rnorm(n, ifelse(cl == 1, 0, 1),
                         ifelse(cl == 1, 1, 0.5))
    b <- beta_cw
  }
  E <- matrix(0, n, 2)
  bad <- logical(n)
  for (k in 1:2) {
    i <- which(cl == k)
    E[i, ] <- matrix(stats::rnorm(2 * length(i)), ncol = 2) %*% chol(Sig[[k]])
    if (scenario == "cn") {
      bk <- stats::runif(length(i)) < alpha
      E[i[bk], ] <- E[i[bk], ] * sqrt(eta)
      bad[i[bk]] <- TRUE
    }
  }
  bk <- b[cl]
  d$y1 <- vapply(bk, `[[`, 1, "y1_0") + vapply(bk, `[[`, 1, "y1_x1") * d$x1 +
    E[, 1]
  d$y2 <- vapply(bk, `[[`, 1, "y2_0") + vapply(bk, `[[`, 1, "y2_x2") * d$x2 +
    vapply(bk, `[[`, 1, "y2_x3") * d$x3 + E[, 2]
  if (scenario == "mar") {
    d$y2[stats::runif(n) < stats::plogis(-1.5 + 1.2 * d$y1)] <- NA
  }
  list(data = d, class = cl, bad = bad)
}

swap_names <- function(nm) {
  out <- sub("^Component1:", "@", nm)
  out <- sub("^Component2:", "Component1:", out)
  sub("^@", "Component2:", out)
}

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
streams <- local({
  s <- .Random.seed
  lapply(seq_len(3L * reps), function(i) s <<- parallel::nextRNGStream(s))
})

methods <- list(
  cn = list(cn = list(family = "cn"), normal = list()),
  cw = list(cw = list(cw_formula = ~ x1 + x2), plain = list()),
  mar = list(mar = list(missing = "mar"), drop = list(missing = "drop")))

one_rep <- function(scenario, r, stream) {
  assign(".Random.seed", stream, envir = globalenv())
  sim <- simulate_rows(scenario)
  fit_seed <- sample.int(.Machine$integer.max, 1L)
  truth <- truth_reg(if (scenario == "cw") beta_cw else beta)
  if (scenario == "cn") {
    truth <- c(truth, "Component1:alpha" = alpha, "Component1:eta" = eta,
               "Component2:alpha" = alpha, "Component2:eta" = eta)
  }
  out <- list()
  for (mt in names(methods[[scenario]])) {
    args <- c(list(formula = forms, data = sim$data, classes = 2,
                   n_starts = starts, seed = fit_seed, keep_data = TRUE),
              methods[[scenario]][[mt]])
    t0 <- proc.time()[["elapsed"]]
    m <- tryCatch(suppressWarnings(do.call(lcsur, args)),
                  error = function(e) e)
    secs <- proc.time()[["elapsed"]] - t0
    tr <- truth
    if (scenario == "cn" && mt == "normal") {
      tr <- truth[!grepl("alpha|eta", names(truth))]
    }
    base <- data.frame(scenario = scenario, method = mt, replicate = r,
                       term = names(tr), truth = unname(tr),
                       stringsAsFactors = FALSE)
    if (inherits(m, "error")) {
      out[[mt]] <- cbind(base, estimate = NA_real_, se = NA_real_,
                         status = "error", class_agree = NA_real_,
                         outlier_tpr = NA_real_, outlier_fpr = NA_real_,
                         seconds = secs)
      next
    }
    est <- stats::coef(m)
    se <- sqrt(pmax(diag(stats::vcov(m)), 0))
    # Class order of the truth
    swap <- if (scenario == "cw") {
      m$model$cw[[1]]$mu[["x1"]] > m$model$cw[[2]]$mu[["x1"]]
    } else {
      est[["Component1:y1:(Intercept)"]] < est[["Component2:y1:(Intercept)"]]
    }
    if (scenario == "cw" && mt == "plain") {
      post <- m$model$posterior
      mx <- colSums(post * sim$data$x1) / colSums(post)
      swap <- mx[1] > mx[2]
    }
    nm <- if (swap) swap_names(names(est)) else names(est)
    names(est) <- names(se) <- nm
    modal <- max.col(m$model$posterior)
    if (swap) modal <- 3L - modal
    rows <- m$model$rows
    agree <- mean(modal == sim$class[rows])
    tpr <- fpr <- NA_real_
    if (scenario == "cn" && mt == "cn") {
      po <- stats::predict(m, type = "outlier")
      tpr <- mean(po[sim$bad] > 0.5)
      fpr <- mean(po[!sim$bad] > 0.5)
    }
    out[[mt]] <- cbind(base, estimate = unname(est[base$term]),
                       se = unname(se[base$term]),
                       status = if (isTRUE(m$converged)) "ok" else
                         "not converged",
                       class_agree = agree, outlier_tpr = tpr,
                       outlier_fpr = fpr, seconds = secs)
  }
  do.call(rbind, out)
}

res <- list()
j <- 0L
for (sc in c("cn", "cw", "mar")) {
  for (r in seq_len(reps)) {
    j <- j + 1L
    res[[j]] <- one_rep(sc, r, streams[[j]])
  }
}
rep_tab <- do.call(rbind, res)
rownames(rep_tab) <- NULL

ok <- rep_tab$status == "ok" & is.finite(rep_tab$se)
summ <- do.call(rbind, lapply(split(rep_tab[ok, ], with(rep_tab[ok, ],
  interaction(scenario, method, term, drop = TRUE, lex.order = TRUE))),
  function(x) {
    err <- x$estimate - x$truth
    cov <- abs(err) <= stats::qnorm(0.975) * x$se
    nr <- nrow(x)
    data.frame(scenario = x$scenario[1], method = x$method[1],
               term = x$term[1], truth = x$truth[1], n_ok = nr,
               bias = mean(err), bias_mcse = stats::sd(err) / sqrt(nr),
               rmse = sqrt(mean(err^2)), coverage = mean(cov),
               coverage_mcse = sqrt(mean(cov) * (1 - mean(cov)) / nr),
               stringsAsFactors = FALSE)
  }))
rownames(summ) <- NULL
summ <- summ[order(summ$scenario, summ$method, match(summ$term,
                                                    unique(rep_tab$term))), ]

fit_level <- unique(rep_tab[, c("scenario", "method", "replicate", "status",
                                "class_agree", "outlier_tpr",
                                "outlier_fpr", "seconds")])
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(rep_tab, file.path(out_dir, "s10-replicates.csv"),
                 row.names = FALSE)
utils::write.csv(summ, file.path(out_dir, "s10-summary.csv"),
                 row.names = FALSE)

agg <- function(f, v) {
  a <- stats::aggregate(fit_level[[v]] ~ scenario + method, fit_level,
                        f, na.action = stats::na.omit)
  names(a)[3] <- v
  a
}
info <- c(
  "Scenario S10 quick recovery checks (inst/validation/s10-extensions)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("R:", R.version.string),
  paste("flexSUR:", as.character(utils::packageVersion("flexSUR"))),
  paste("RNG:", paste(RNGkind(), collapse = ", ")),
  sprintf("REPS = %d  SEED = %d  STARTS = %d  rows = %d", reps, seed,
          starts, n),
  "statuses (one per fit):",
  utils::capture.output(print(table(fit_level$scenario, fit_level$method,
                                    fit_level$status))),
  "mean share of rows in their true modal class:",
  utils::capture.output(print(agg(mean, "class_agree"), row.names = FALSE)),
  "outlier probability > 0.5 (cn fits): contaminated rows / clean rows:",
  sprintf("  %.3f / %.3f",
          mean(fit_level$outlier_tpr, na.rm = TRUE),
          mean(fit_level$outlier_fpr, na.rm = TRUE)),
  "median seconds per fit:",
  utils::capture.output(print(agg(stats::median, "seconds"),
                              row.names = FALSE)),
  "largest |bias| / MCSE by scenario and method:",
  utils::capture.output(print(stats::aggregate(
    abs(bias) / bias_mcse ~ scenario + method, summ, max),
    row.names = FALSE)),
  "coverage range by scenario and method:",
  utils::capture.output(print(stats::aggregate(
    coverage ~ scenario + method, summ, range), row.names = FALSE)))
writeLines(info, file.path(out_dir, "s10-info.txt"))
