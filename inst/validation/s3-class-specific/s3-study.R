# Quick recovery check of scenario S3 (SPEC 8.3): three classes, two
# equations, a class-specific specification and class-specific membership
# formulas.
#
#   y1 ~ x1 in every class; y2 ~ x2 + x3 in classes 1 and 2, y2 ~ x2 in
#   class 3 (class_formula). Class membership: multinomial logit with class
#   3 as the reference; logit 1 on z1, logit 2 on z2 (class-specific
#   membership formulas). True values in `truth` below. n = 1500.
#
# The specification is not symmetric, so the classes are labelled by the
# specification itself: no relabelling is needed to compare estimates with
# the truth. Each replicate has its own L'Ecuyer-CMRG stream derived from
# SEED, and the starts of each fit use a seed drawn from that stream. Every
# fit gets a status: "ok", "not converged" or "error". Summaries use
# converged fits with finite standard errors and report bias, RMSE, Wald
# 95% coverage (observed information) and their Monte Carlo standard errors
# (MCSE).
#
# Run from the package root (development version) or anywhere with the
# package installed:
#   Rscript inst/validation/s3-class-specific/s3-study.R
# Environment variables: REPS (default 20), SEED (default 2027), STARTS
# (starts per fit, default 10), OUT (results directory; default this
# script's directory in the package source).

root <- normalizePath(".")
if (requireNamespace("pkgload", quietly = TRUE) &&
    file.exists(file.path(root, "DESCRIPTION"))) {
  pkgload::load_all(root, quiet = TRUE)
} else {
  library(flexSUR)
}

reps <- as.integer(Sys.getenv("REPS", "20"))
seed <- as.integer(Sys.getenv("SEED", "2027"))
starts <- as.integer(Sys.getenv("STARTS", "10"))
out_dir <- Sys.getenv("OUT", file.path(root, "inst", "validation",
                                       "s3-class-specific"))
n <- 1500L

truth <- c(
  "Component1:y1:(Intercept)" = 1, "Component1:y1:x1" = 1,
  "Component1:y2:(Intercept)" = 0, "Component1:y2:x2" = 1,
  "Component1:y2:x3" = -1,
  "Component2:y1:(Intercept)" = -2, "Component2:y1:x1" = -1,
  "Component2:y2:(Intercept)" = 3, "Component2:y2:x2" = -0.5,
  "Component2:y2:x3" = 1,
  "Component3:y1:(Intercept)" = 4, "Component3:y1:x1" = 0.5,
  "Component3:y2:(Intercept)" = -3, "Component3:y2:x2" = 0.5,
  "Membership:Component1:(Intercept)" = 0.5,
  "Membership:Component1:z1" = 1,
  "Membership:Component2:(Intercept)" = 0,
  "Membership:Component2:z2" = -1,
  "Component1:Sigma:y1:y1" = 1, "Component1:Sigma:y1:y2" = 0.5,
  "Component1:Sigma:y2:y2" = 1,
  "Component2:Sigma:y1:y1" = 0.5, "Component2:Sigma:y1:y2" = -0.2,
  "Component2:Sigma:y2:y2" = 0.8,
  "Component3:Sigma:y1:y1" = 0.8, "Component3:Sigma:y1:y2" = 0,
  "Component3:Sigma:y2:y2" = 0.6)

simulate_s3 <- function(n) {
  d <- data.frame(x1 = stats::rnorm(n), x2 = stats::rnorm(n),
                  x3 = stats::runif(n), z1 = stats::rnorm(n),
                  z2 = stats::rnorm(n))
  eta <- cbind(truth[["Membership:Component1:(Intercept)"]] +
                 truth[["Membership:Component1:z1"]] * d$z1,
               truth[["Membership:Component2:(Intercept)"]] +
                 truth[["Membership:Component2:z2"]] * d$z2, 0)
  pr <- exp(eta) / rowSums(exp(eta))
  cl <- apply(pr, 1L, function(p) sample.int(3L, 1L, prob = p))
  y <- matrix(0, n, 2)
  for (k in 1:3) {
    pre <- paste0("Component", k, ":")
    S <- matrix(truth[paste0(pre, "Sigma:y", c(1, 1, 1, 2), ":y",
                             c(1, 2, 2, 2))][c(1, 2, 2, 4)], 2)
    i <- which(cl == k)
    E <- matrix(stats::rnorm(2 * length(i)), ncol = 2) %*% chol(S)
    b3 <- if (k < 3) truth[[paste0(pre, "y2:x3")]] else 0
    y[i, 1] <- truth[[paste0(pre, "y1:(Intercept)")]] +
      truth[[paste0(pre, "y1:x1")]] * d$x1[i] + E[, 1]
    y[i, 2] <- truth[[paste0(pre, "y2:(Intercept)")]] +
      truth[[paste0(pre, "y2:x2")]] * d$x2[i] + b3 * d$x3[i] + E[, 2]
  }
  d$y1 <- y[, 1]
  d$y2 <- y[, 2]
  d
}

RNGkind("L'Ecuyer-CMRG")
set.seed(seed)
streams <- local({
  s <- .Random.seed
  lapply(seq_len(reps), function(i) s <<- parallel::nextRNGStream(s))
})

one_rep <- function(r) {
  assign(".Random.seed", streams[[r]], envir = globalenv())
  d <- simulate_s3(n)
  fit_seed <- sample.int(.Machine$integer.max, 1L)
  t0 <- proc.time()[["elapsed"]]
  m <- tryCatch(suppressWarnings(lcsur(
    list(y1 = y1 ~ x1, y2 = y2 ~ x2 + x3), d, classes = 3,
    membership = list(Class1 = ~ z1, Class2 = ~ z2),
    class_formula = list(Class3 = list(y2 = ~ x2)),
    n_starts = starts, seed = fit_seed, keep_data = FALSE)),
    error = function(e) e)
  secs <- proc.time()[["elapsed"]] - t0
  base <- data.frame(replicate = r, term = names(truth),
                     truth = unname(truth), stringsAsFactors = FALSE)
  if (inherits(m, "error")) {
    return(cbind(base, estimate = NA_real_, se = NA_real_,
                 status = "error", reached_best = NA_integer_,
                 seconds = secs))
  }
  est <- stats::coef(m)[names(truth)]
  se <- sqrt(diag(stats::vcov(m)))[names(truth)]
  status <- if (isTRUE(m$converged)) "ok" else "not converged"
  cbind(base, estimate = unname(est), se = unname(se), status = status,
        reached_best = sum(m$model$starts$reached_best), seconds = secs)
}

results <- do.call(rbind, lapply(seq_len(reps), one_rep))

summary_table <- do.call(rbind, lapply(split(results, results$term),
                                       function(d) {
  ok <- is.finite(d$se) & d$status == "ok"
  k <- sum(ok)
  e <- d$estimate[ok] - d$truth[ok]
  cover <- abs(e) <= stats::qnorm(0.975) * d$se[ok]
  data.frame(term = d$term[1], truth = d$truth[1], attempted = nrow(d),
             used = k, mean_estimate = mean(d$estimate[ok]),
             bias = mean(e), mcse_bias = stats::sd(e) / sqrt(k),
             rmse = sqrt(mean(e^2)), mean_se = mean(d$se[ok]),
             sd_estimate = stats::sd(d$estimate[ok]),
             coverage = mean(cover),
             mcse_coverage = sqrt(mean(cover) * (1 - mean(cover)) / k),
             stringsAsFactors = FALSE)
}))
summary_table <- summary_table[match(names(truth), summary_table$term), ]
rownames(summary_table) <- NULL

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
utils::write.csv(results, file.path(out_dir, "s3-replicates.csv"),
                 row.names = FALSE)
utils::write.csv(summary_table, file.path(out_dir, "s3-summary.csv"),
                 row.names = FALSE)
fits <- results[!duplicated(results$replicate), ]
info <- c(
  "Scenario S3 quick recovery check (inst/validation/s3-class-specific)",
  paste("Date:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  paste("R:", R.version.string),
  paste("flexSUR:", as.character(utils::packageVersion("flexSUR"))),
  paste("RNG:", paste(RNGkind(), collapse = ", ")),
  paste("REPS =", reps, " SEED =", seed, " STARTS =", starts, " n =", n),
  "statuses (one per fit):",
  utils::capture.output(print(table(fits$status))),
  paste("fits whose best log-likelihood was reached by more than one",
        "start:", sum(fits$reached_best > 1, na.rm = TRUE), "of",
        nrow(fits)),
  paste("median seconds per fit:", round(stats::median(fits$seconds), 2)),
  paste("largest |bias| / MCSE:",
        round(max(abs(summary_table$bias / summary_table$mcse_bias)), 2)),
  paste("coverage range:", paste(range(summary_table$coverage),
                                 collapse = " to ")))
writeLines(info, file.path(out_dir, "s3-info.txt"))
