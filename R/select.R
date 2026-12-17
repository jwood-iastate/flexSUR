# Model comparison: likelihood ratio tests (anova(), sur_test()), the
# parametric bootstrap LRT (bootstrap_lrtest()) and the choice of the number of
# classes (select_classes()) (SPEC 4.5, 6.1, 6.3).

# Refit a model with other arguments and/or data. The call names the data
# and the changed arguments, which live in an environment whose parent is
# `env` (for the formulas' objects), so the refit's call stays small.
.fsur_refit <- function(object, args = list(), data = NULL,
                        env = parent.frame()) {
  if (is.null(data)) {
    data <- object$model$data
    if (is.null(data)) {
      stop("This refits the model and needs its data: fit it with ",
           "keep_data = TRUE.", call. = FALSE)
    }
  }
  e <- new.env(parent = env)
  e$.fsur_refit_data <- data
  cl <- object$call
  cl$data <- quote(.fsur_refit_data)
  # The equations as the fit used them, so the refit does not depend on
  # the object named in the original call
  if (!"formula" %in% names(args) && !is.null(object$formula)) {
    e$.fsur_refit_formula <- object$formula
    cl$formula <- quote(.fsur_refit_formula)
  }
  for (nm in names(args)) {
    if (is.null(args[[nm]])) {
      cl[nm] <- list(NULL)
      next
    }
    sym <- paste0(".fsur_refit_", nm)
    assign(sym, args[[nm]], envir = e)
    cl[[nm]] <- as.name(sym)
  }
  cl$verbose <- FALSE
  eval(cl, e)
}

# Are two fits to the same data (rows, units and responses)?
.fsur_same_data <- function(a, b) {
  isTRUE(a$nobs == b$nobs) && isTRUE(a$model$n == b$model$n) &&
    identical(a$model$spec$eq_names, b$model$spec$eq_names) &&
    identical(a$model$rows, b$model$rows)
}

#' Likelihood ratio tests of nested LC-SUR models
#'
#' Compares nested models with the same number of classes fitted to the
#' same data by likelihood ratio tests, in order of their degrees of
#' freedom.
#'
#' The models must be nested (the smaller one a restriction of the larger
#' one); this is not checked beyond the number of classes, the data and
#' the degrees of freedom. Models with different numbers of classes are
#' refused, because the regularity conditions of the test fail; use
#' [bootstrap_lrtest()].
#'
#' Tests of random against fixed parameters put variances on the boundary
#' of the parameter space. When the larger model adds one uncorrelated
#' random-parameter SD, the p-value uses the 50:50 mixture of chi-squared
#' distributions with 0 and 1 degrees of freedom (Self and Liang 1987;
#' Stram and Lee 1994). With several variances, or correlated terms, the
#' naive chi-squared p-value is given and marked conservative; [bootstrap_lrtest()]
#' gives a p-value without these approximations.
#'
#' @param object,... fitted models from [lcsur()] or [mixsur()].
#' @returns A data frame of class `"anova"`: one row per model with its
#'   degrees of freedom, log-likelihood, AIC and BIC, and for each model but
#'   the first the likelihood ratio statistic against the previous one, the
#'   difference in degrees of freedom, the p-value and the reference
#'   distribution.
#' @references
#' \insertRef{self1987}{flexSUR}
#'
#' \insertRef{stram1994}{flexSUR}
#' @seealso [bootstrap_lrtest()], [sur_test()]
#' @examples
#' # Does driver status add to the distance equation?
#' m1 <- lcsur(list(log_miles ~ worker, log_minutes ~ worker),
#'             nhts_travel, classes = 1)
#' m2 <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
#'             nhts_travel, classes = 1)
#' anova(m1, m2)
#' @export
anova.fsur <- function(object, ...) {
  mods <- c(list(object), list(...))
  if (!all(vapply(mods, inherits, logical(1), "fsur"))) {
    stop("anova() compares models fitted by lcsur() or mixsur().",
         call. = FALSE)
  }
  if (length(mods) < 2L) {
    stop("anova() compares nested models: give two or more fitted models.",
         call. = FALSE)
  }
  Ks <- vapply(mods, function(x) x$model$spec$K, integer(1))
  if (length(unique(Ks)) > 1L) {
    stop("The models have different numbers of classes (", toString(Ks),
         "); the likelihood ratio test does not apply. Use bootstrap_lrtest() ",
         "(parametric bootstrap).", call. = FALSE)
  }
  for (x in mods[-1L]) {
    if (!.fsur_same_data(object, x)) {
      stop("The models must be fitted to the same data (rows, units and ",
           "equations).", call. = FALSE)
    }
  }
  df <- vapply(mods, `[[`, numeric(1), "df")
  o <- order(df)
  mods <- mods[o]
  df <- df[o]
  ll <- vapply(mods, `[[`, numeric(1), "loglik")
  args <- as.list(match.call())[-1L]
  labs <- vapply(args[o], function(a) paste(deparse(a), collapse = " "),
                 character(1))
  n <- length(mods)
  lr <- ddf <- p <- rep(NA_real_, n)
  ref <- rep("", n)
  rp_names <- function(x) names(stats::coef(x, "rpar"))
  for (i in seq_len(n)[-1L]) {
    lr[i] <- 2 * (ll[i] - ll[i - 1L])
    ddf[i] <- df[i] - df[i - 1L]
    if (ddf[i] <= 0) {
      ref[i] <- "not nested (same df)"
      next
    }
    if (lr[i] < -1e-6) {
      warning("Model ", i, " has a lower log-likelihood than model ", i - 1L,
              " although it has more parameters: the models are not nested ",
              "or a maximization failed.", call. = FALSE)
    }
    extra_rp <- setdiff(rp_names(mods[[i]]), rp_names(mods[[i - 1L]]))
    stat <- max(lr[i], 0)
    if (ddf[i] == 1 && length(extra_rp) == 1L && grepl(":SD:", extra_rp)) {
      p[i] <- 0.5 * stats::pchisq(stat, 1, lower.tail = FALSE)
      ref[i] <- "50:50 chi2(0):chi2(1)"
    } else {
      p[i] <- stats::pchisq(stat, ddf[i], lower.tail = FALSE)
      ref[i] <- if (length(extra_rp)) "chi2, conservative" else "chi2"
    }
  }
  tab <- data.frame(df = df, logLik = ll,
                    AIC = -2 * ll + 2 * df,
                    BIC = vapply(mods, `[[`, numeric(1), "BIC"),
                    LR = lr, Df = ddf, p.value = p, reference = ref,
                    row.names = labs, check.names = FALSE)
  structure(tab, heading = c(
    "Likelihood ratio tests of nested LC-SUR models\n",
    if (any(grepl("conservative", ref)))
      paste0("A conservative p-value: random-parameter variances on the ",
             "boundary; see bootstrap_lrtest().\n")),
    class = c("anova", "data.frame"))
}

#' Test of correlation between the equations
#'
#' The likelihood ratio test of diagonal against unrestricted error
#' covariance matrices: whether the equations are seemingly unrelated (the
#' errors correlated within classes) or separate regressions.
#'
#' The model is refitted with `covariance = "diagonal"` (or
#' `"diagonal_equal"` for a model with `covariance = "equal"`), starting
#' from its estimates without the covariances and with the starts of the
#' original fit. With one class it tests a SUR system (Zellner 1962)
#' against separate regressions of the equations.
#'
#' @param object a fitted model from [lcsur()] or [mixsur()] with
#'   unrestricted or equal covariance matrices, fitted with
#'   `keep_data = TRUE`.
#' @returns An object of class `"htest"`, with the restricted fit as
#'   element `fit0`.
#' @references
#' \insertRef{zellner1962}{flexSUR}
#' @seealso [anova.fsur()]
#' @examples
#' fit <- lcsur(list(log_miles ~ worker + driver, log_minutes ~ worker),
#'              nhts_travel, classes = 1, group_var = "household")
#' sur_test(fit)
#' @export
sur_test <- function(object) {
  sp <- object$model$spec
  if (sp$M < 2L) {
    stop("sur_test() needs a model with at least two equations.",
         call. = FALSE)
  }
  if (sp$covariance %in% c("diagonal", "diagonal_equal", "EII", "VII",
                           "VEI", "EVI")) {
    stop("The covariance matrices of this model are already diagonal.",
         call. = FALSE)
  }
  if (!sp$covariance %in% c("unrestricted", "equal")) {
    stop("sur_test() needs covariance = \"unrestricted\" or \"equal\".",
         call. = FALSE)
  }
  new_cov <- if (sp$covariance == "equal") "diagonal_equal" else "diagonal"
  b <- stats::coef(object)
  cv <- names(stats::coef(object, "covariance"))
  parts <- strsplit(sub("^.*:Sigma:", "", cv), ":", fixed = TRUE)
  off <- cv[vapply(parts, function(p) p[1L] != p[2L], logical(1))]
  start <- b[setdiff(names(b), c(off, names(stats::coef(object, "rpar"))))]
  fit0 <- suppressWarnings(.fsur_refit(
    object, list(covariance = new_cov, start = start, stderr = "none"),
    env = parent.frame()))
  lr <- 2 * (object$loglik - fit0$loglik)
  ddf <- object$df - fit0$df
  structure(list(
    statistic = c(LR = max(lr, 0)), parameter = c(df = ddf),
    p.value = stats::pchisq(max(lr, 0), ddf, lower.tail = FALSE),
    method = paste0("Likelihood ratio test of diagonal error covariance ",
                    "matrices (", new_cov, " vs ", sp$covariance, ")"),
    data.name = deparse1(substitute(object)),
    estimate = c(logLik_unrestricted = object$loglik,
                 logLik_diagonal = fit0$loglik),
    fit0 = fit0), class = "htest")
}

#' Parametric bootstrap likelihood ratio test
#'
#' Tests a model against a larger one in which it is nested (K against
#' K + 1 classes, or any other nested pair) by the parametric bootstrap of
#' the likelihood ratio statistic (McLachlan 1987).
#'
#' `B` data sets are simulated from the smaller model at its estimates
#' ([simulate.fsur()]); both models are refitted to each (starting from
#' their estimates, with the starts of their original calls unless
#' `n_starts` is given), and the p-value is
#' (1 + #\{LR_b >= LR\}) / (B + 1) over the successful replicates. This is
#' the test to use for the number of classes, and for random-parameter
#' variances where [anova.fsur()] is conservative. It refits the models
#' 2B times, so it is slow.
#'
#' @param restricted the smaller (null) model.
#' @param full the larger model, fitted to the same data.
#' @param B the number of bootstrap replicates.
#' @param n_starts starts of each refit (`NULL`: those of the original
#'   fits).
#' @param seed the seed (`NULL`: one drawn from the current stream, which
#'   is left unchanged); recorded in the result.
#' @param ... not used.
#' @returns An object of class `"htest"`, also holding the bootstrap
#'   statistics (`boot`), the number of failed replicates (`failures`) and
#'   the seed.
#' @references
#' \insertRef{mclachlan1987}{flexSUR}
#' @seealso [anova.fsur()], [select_classes()]
#' @examples
#' \donttest{
#' # One versus two classes on the first 200 households; B is far too
#' # small for practice (use 99 or more)
#' d <- nhts_travel[nhts_travel$household <= 200, ]
#' f <- list(log_miles ~ worker + driver, log_minutes ~ worker)
#' m1 <- lcsur(f, d, classes = 1, group_var = "household")
#' m2 <- lcsur(f, d, classes = 2, group_var = "household", n_starts = 1,
#'             seed = 1)
#' bootstrap_lrtest(m1, m2, B = 3, n_starts = 1, seed = 1)
#' }
#' @export
bootstrap_lrtest.fsur <- function(restricted, full, B = 99L, seed = NULL,
                                  n_starts = NULL, ...) {
  fit0 <- restricted
  fit1 <- full
  if (!inherits(fit0, "fsur") || !inherits(fit1, "fsur")) {
    stop("`restricted` and `full` must be models fitted by lcsur() or mixsur().",
         call. = FALSE)
  }
  if (!.fsur_same_data(fit0, fit1)) {
    stop("The models must be fitted to the same data (rows, units and ",
         "equations).", call. = FALSE)
  }
  if (!(fit1$df > fit0$df)) {
    stop("`full` must have more parameters than `restricted` (the models must be ",
         "nested, `restricted` the smaller one).", call. = FALSE)
  }
  B <- .fsur_whole(B, "B", 1)
  if (!is.null(n_starts)) n_starts <- .fsur_whole(n_starts, "n_starts", 1)
  data <- fit0$model$data
  if (is.null(data) || is.null(fit1$model$data)) {
    stop("bootstrap_lrtest() refits the models and needs their data: fit them with ",
         "keep_data = TRUE.", call. = FALSE)
  }
  eqs <- fit0$model$settings$equations
  simple <- vapply(eqs, function(f) is.name(f[[2L]]), logical(1))
  if (!all(simple)) {
    stop("bootstrap_lrtest() replaces the responses by simulated ones, so each ",
         "equation's response must be a variable of the data (not a ",
         "transformation such as log(y)).", call. = FALSE)
  }
  resp <- vapply(eqs, function(f) as.character(f[[2L]]), character(1))
  seed <- .fsur_master_seed(seed)
  child <- .fsur_child_seeds(seed, 2L)
  sims <- simulate(fit0, nsim = B, seed = child[1L])
  fit_seeds <- .fsur_child_seeds(child[2L], 2L * B)
  lr0 <- 2 * (fit1$loglik - fit0$loglik)
  rows <- fit0$model$rows
  env <- parent.frame()
  stat <- rep(NA_real_, B)
  for (b in seq_len(B)) {
    db <- data
    for (j in seq_along(resp)) db[[resp[j]]][rows] <- sims[[b]][[j]]
    refit <- function(fit, s) {
      args <- list(start = stats::coef(fit), seed = s, stderr = "none")
      if (!is.null(n_starts)) args$n_starts <- n_starts
      suppressWarnings(.fsur_refit(fit, args, db, env))
    }
    stat[b] <- tryCatch({
      f0 <- refit(fit0, fit_seeds[2L * b - 1L])
      f1 <- refit(fit1, fit_seeds[2L * b])
      2 * (f1$loglik - f0$loglik)
    }, error = function(e) NA_real_)
  }
  ok <- is.finite(stat)
  structure(list(
    statistic = c(LR = lr0), parameter = c(B = sum(ok)),
    p.value = (1 + sum(stat[ok] >= lr0 - 1e-8)) / (sum(ok) + 1),
    method = "Parametric bootstrap likelihood ratio test",
    data.name = paste(deparse1(substitute(restricted)), "vs",
                      deparse1(substitute(full))),
    boot = stat, failures = sum(!ok), seed = seed), class = "htest")
}

#' Choose the number of classes
#'
#' Fits a model for each number of classes and tabulates the fit criteria.
#'
#' Each fit is [lcsur()] with the same arguments and the same seed (so the
#' same seed policy for every K). Smaller BIC (and ICL, which also
#' penalizes overlapping classes) is better; small classes and starts
#' that rarely reach the best log-likelihood are warning signs.
#' [bootstrap_lrtest()] tests K against K + 1 classes.
#'
#' @param formula,data as in [lcsur()].
#' @param classes the numbers of classes to fit.
#' @param seed the seed of every fit (`NULL`: one drawn from the current
#'   stream, which is left unchanged).
#' @param ... further arguments of [lcsur()] (not `classes` or `seed`).
#' @returns An object of class `"fsur_select"`: `table` (one row per
#'   number of classes: log-likelihood, df, AIC, BIC, ICL, entropy,
#'   relative entropy, the smallest posterior class share, the number of
#'   starts that reached the best log-likelihood, convergence and any
#'   error), `fits` (the fitted models; an error object for a fit that
#'   failed), `best` (the number of classes with the smallest BIC) and
#'   `seed`.
#' @references
#' \insertRef{biernacki2000}{flexSUR}
#'
#' \insertRef{mclachlan2000}{flexSUR}
#' @seealso [bootstrap_lrtest()], [lcsur()]
#' @examples
#' \donttest{
#' sel <- select_classes(list(log_miles ~ worker + driver + rural,
#'                            log_minutes ~ worker + rail),
#'                       nhts_travel, classes = 1:2,
#'                       group_var = "household", n_starts = 2, seed = 1)
#' sel
#' }
#' @export
select_classes <- function(formula, data, classes = 1:5, seed = NULL,
                           ...) {
  if (!is.numeric(classes) || !length(classes) || anyNA(classes) ||
      any(classes < 1) || any(classes != round(classes))) {
    stop("`classes` must be positive whole numbers.", call. = FALSE)
  }
  if (any(c("classes", "seed") %in% names(list(...)))) {
    stop("Give `classes` and `seed` as arguments of select_classes().",
         call. = FALSE)
  }
  classes <- sort(unique(as.integer(classes)))
  seed <- .fsur_master_seed(seed)
  # Each fit's call refers to the caller's objects, so the fits can be
  # updated and refitted
  mc <- match.call(expand.dots = TRUE)
  mc[[1L]] <- quote(flexSUR::lcsur)
  env <- parent.frame()
  fits <- lapply(classes, function(K) {
    cl <- mc
    cl$classes <- K
    cl$seed <- seed
    tryCatch(eval(cl, env), error = function(e) e)
  })
  names(fits) <- paste0("K", classes)
  row <- function(K, f) {
    if (inherits(f, "error")) {
      return(data.frame(classes = K, logLik = NA_real_, df = NA_real_,
                        AIC = NA_real_, BIC = NA_real_, ICL = NA_real_,
                        entropy = NA_real_, relative_entropy = NA_real_,
                        smallest_share = NA_real_, reached_best = NA_integer_,
                        n_starts = NA_integer_, converged = NA,
                        error = conditionMessage(f),
                        stringsAsFactors = FALSE))
    }
    data.frame(classes = K, logLik = f$loglik, df = f$df, AIC = f$AIC,
               BIC = f$BIC, ICL = f$ICL, entropy = f$entropy,
               relative_entropy = f$relative_entropy,
               smallest_share = min(f$class_sizes$posterior_share),
               reached_best = sum(f$model$starts$reached_best, na.rm = TRUE),
               n_starts = nrow(f$model$starts), converged = f$converged,
               error = NA_character_, stringsAsFactors = FALSE)
  }
  tab <- do.call(rbind, Map(row, classes, fits))
  rownames(tab) <- NULL
  best <- if (all(is.na(tab$BIC))) NA_integer_ else
    tab$classes[which.min(tab$BIC)]
  structure(list(table = tab, fits = fits, best = best, seed = seed),
            class = "fsur_select")
}

#' @export
print.fsur_select <- function(x, digits = max(3L, getOption("digits") - 3L),
                              ...) {
  cat("Number of classes: fit criteria\n\n")
  tab <- x$table
  if (all(is.na(tab$error))) tab$error <- NULL
  print(tab, digits = digits, row.names = FALSE)
  if (!is.na(x$best)) cat("\nSmallest BIC:", x$best, "classes\n")
  invisible(x)
}
