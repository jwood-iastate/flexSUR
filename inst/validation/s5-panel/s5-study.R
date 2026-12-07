# Quick recovery check of scenario S5 (SPEC 8.3): two classes, two
# equations, a panel of 300 units with 4 rows each and a unit-level
# membership covariate.
#
#   y1 ~ x1, y2 ~ x2 + x3 in both classes (row-level regressors); class
#   membership of a unit: logit of class 1 against class 2 on the unit-level
#   covariate z. All rows of a unit share its class; rows are independent
#   given the class. True values in `truth` below.
#
# The specification is symmetric, so the fitted classes are put in the
# order of the truth by matching the y1 slopes (class 1 has the positive
# slope). Each replicate has its own L'Ecuyer-CMRG stream derived from SEED,
# and the starts of each fit use a seed drawn from that stream. Every fit
# gets a status: "ok", "not converged" or "error". Summaries use converged
# fits with finite standard errors and report bias, RMSE and Wald 95%
# coverage with the observed information ("normal") and with the robust
# sandwich of unit scores ("robust"), with their Monte Carlo standard
# errors (MCSE).
#
# Run from the package root (development version) or anywhere with the
# package installed:
#   Rscript inst/validation/s5-panel/s5-study.R
# Environment variables: REPS (default 20), SEED (default 2028), STARTS
# (starts per fit, default 8), OUT (results directory; default this
# script's directory in the package source).

root <- normalizePath(".")
if (requireNamespace("pkgload", quietly = TRUE) &&
    file.exists(file.path(root, "DESCRIPTION"))) {
  pkgload::load_all(root, quiet = TRUE)
} else {
  library(flexSUR)
}

reps <- as.integer(Sys.getenv("REPS", "20"))
seed <- as.integer(Sys.getenv("SEED", "2028"))
starts <- as.integer(Sys.getenv("STARTS", "8"))
out_dir <- Sys.getenv("OUT", file.path(root, "inst", "validation",
                                       "s5-panel"))
G <- 300L
T <- 4L

truth <- c(
  "Component1:y1:(Intercept)" = 1, "Component1:y1:x1" = 0.5,
  "Component1:y2:(Intercept)" = 0, "Component1:y2:x2" = 1,
  "Component1:y2:x3" = -0.5,
  "Component2:y1:(Intercept)" = -1, "Component2:y1:x1" = -1,
  "Component2:y2:(Intercept)" = 2, "Component2:y2:x2" = -0.5,
  "Component2:y2:x3" = 1,
  "Membership:Component1:(Intercept)" = 0.3,
  "Membership:Component1:z" = 1,
  "Component1:Sigma:y1:y1" = 1, "Component1:Sigma:y1:y2" = 0.5,
  "Component1:Sigma:y2:y2" = 1,
  "Component2:Sigma:y1:y1" = 0.6, "Component2:Sigma:y1:y2" = -0.2,
  "Component2:Sigma:y2:y2" = 0.8)

simulate_s5 <- function() {
  zu <- stats::rnorm(G)
  p1 <- stats::plogis(truth[["Membership:Component1:(Intercept)"]] +
                        truth[["Membership:Component1:z"]] * zu)
  clu <- ifelse(stats::runif(G) < p1, 1L, 2L)
  id <- rep(seq_len(G), each = T)
  n <- G * T
  d <- data.frame(id = id, z = zu[id], x1 = stats::rnorm(n),
                  x2 = stats::rnorm(n), x3 = stats::runif(n))
  cl <- clu[id]
  y <- matrix(0, n, 2)
  for (k in 1:2) {
    pre <- paste0("Component", k, ":")
    S <- matrix(truth[paste0(pre, "Sigma:y", c(1, 1, 1, 2), ":y",
                             c(1, 2, 2, 2))][c(1, 2, 2, 4)], 2)
    i <- which(cl == k)
    E <- matrix(stats::rnorm(2 * length(i)), ncol = 2) %*% chol(S)
    y[i, 1] <- truth[[paste0(pre, "y1:(Intercept)")]] +
      truth[[paste0(pre, "y1:x1")]] * d$x1[i] + E[, 1]
    y[i, 2] <- truth[[paste0(pre, "y2:(Intercept)")]] +
      truth[[paste0(pre, "y2:x2")]] * d$x2[i] +
      truth[[paste0(pre, "y2:x3")]] * d$x3[i] + E[, 2]
  }
  d$y1 <- y[, 1]
  d$y2 <- y[, 2]
  d
}

# Names of the parameters with the class labels swapped, and the
# membership coefficients of the swapped logit (sign change).
swap_names <- function(nm) {
  out <- sub("^Component1:", "@", nm)
  out <- sub("^Component2:", "Component1:", out)
  sub("^@", "Component2:", out)
}

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
streams <- local({
  s <- .Random.seed
  lapply(seq_len(reps), function(i) s <<- parallel::nextRNGStream(s))
})

one_rep <- function(r) {
  assign(".Random.seed", streams[[r]], envir = globalenv())
  d <- simulate_s5()
  fit_seed <- sample.int(.Machine$integer.max, 1L)
  t0 <- proc.time()[["elapsed"]]
  m <- tryCatch(suppressWarnings(lcsur(
    list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d, classes = 2,
    membership = ~ z, group_var = "id", n_starts = starts, seed = fit_seed,
    keep_data = FALSE)), error = function(e) e)
  secs <- proc.time()[["elapsed"]] - t0
  base <- data.frame(replicate = r, term = names(truth),
                     truth = unname(truth), stringsAsFactors = FALSE)
  if (inherits(m, "error")) {
    return(cbind(base, estimate = NA_real_, se_normal = NA_real_,
                 se_robust = NA_real_, status = "error",
                 reached_best = NA_integer_, seconds = secs))
  }
  est <- stats::coef(m)
  se_n <- sqrt(diag(stats::vcov(m)))
  se_r <- sqrt(diag(stats::vcov(m, type = "robust")))
  # Put the classes in the order of the truth: class 1 has the positive
  # y1 slope. Swapping the labels changes the sign of the membership logit.
  if (est[["Component1:y1:x1"]] < est[["Component2:y1:x1"]]) {
    mem <- grepl("^Membership:", names(est))
    names(est)[!mem] <- swap_names(names(est)[!mem])
    names(se_n)[!mem] <- swap_names(names(se_n)[!mem])
    names(se_r)[!mem] <- swap_names(names(se_r)[!mem])
    est[mem] <- -est[mem]
  }
  status <- if (isTRUE(m$converged)) "ok" else "not converged"
  cbind(base, estimate = unname(est[names(truth)]),
        se_normal = unname(se_n[names(truth)]),
        se_robust = unname(se_r[names(truth)]), status = status,
        reached_best = sum(m$model$starts$reached_best), seconds = secs)
}

results <- do.call(rbind, lapply(seq_len(reps), one_rep))

summary_table <- do.call(rbind, lapply(split(results, results$term),
                                       function(d) {
  ok <- is.finite(d$se_normal) & is.finite(d$se_robust) & d$status == "ok"
  k <- sum(ok)
  e <- d$estimate[ok] - d$truth[ok]
  z <- stats::qnorm(0.975)
  cn <- abs(e) <= z * d$se_normal[ok]
  cr <- abs(e) <= z * d$se_robust[ok]
  data.frame(term = d$term[1], truth = d$truth[1], attempted = nrow(d),
             used = k, mean_estimate = mean(d$estimate[ok]),
             bias = mean(e), mcse_bias = stats::sd(e) / sqrt(k),
             rmse = sqrt(mean(e^2)), sd_estimate = stats::sd(d$estimate[ok]),
             mean_se_normal = mean(d$se_normal[ok]),
             mean_se_robust = mean(d$se_robust[ok]),
             coverage_normal = mean(cn),
             mcse_coverage_normal = sqrt(mean(cn) * (1 - mean(cn)) / k),
             coverage_robust = mean(cr),
             mcse_coverage_robust = sqrt(mean(cr) * (1 - mean(cr)) / k),
             stringsAsFactors = FALSE)
}))
summary_table <- summary_table[match(names(truth), summary_table$term), ]
rownames(summary_table) <- NULL

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(results, file.path(out_dir, "s5-replicates.csv"),
                 row.names = FALSE)
utils::write.csv(summary_table, file.path(out_dir, "s5-summary.csv"),
                 row.names = FALSE)
fits <- results[!duplicated(results$replicate), ]
info <- c(
  "Scenario S5 quick recovery check (inst/validation/s5-panel)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("R:", R.version.string),
  paste("flexSUR:", as.character(utils::packageVersion("flexSUR"))),
  paste("RNG:", paste(RNGkind(), collapse = ", ")),
  paste("REPS =", reps, " SEED =", seed, " STARTS =", starts, " units =",
        G, " rows per unit =", T),
  "statuses (one per fit):",
  utils::capture.output(print(table(fits$status))),
  paste("fits whose best log-likelihood was reached by more than one",
        "start:", sum(fits$reached_best > 1, na.rm = TRUE), "of",
        nrow(fits)),
  paste("median seconds per fit:", round(stats::median(fits$seconds), 2)),
  paste("largest |bias| / MCSE:",
        round(max(abs(summary_table$bias / summary_table$mcse_bias)), 2)),
  paste("coverage range (normal):",
        paste(range(summary_table$coverage_normal), collapse = " to ")),
  paste("coverage range (robust):",
        paste(range(summary_table$coverage_robust), collapse = " to ")))
writeLines(info, file.path(out_dir, "s5-info.txt"))
