#' Control settings for latent class SUR models
#'
#' Settings of the estimation algorithm used by [lcsur()] and [mixsur()].
#' Every argument is validated, and the result has a print method. The
#' design mirrors `mixture_control()` in flexCountReg
#' \insertCite{wood2026flexcountreg}{flexSUR}.
#'
#' @param algorithm `"ecm"` (default): each start is improved by the
#'   expectation conditional maximization (ECM) algorithm
#'   \insertCite{meng1993}{flexSUR}, and the best solutions are then
#'   polished by maximizing the log-likelihood directly. `"direct"`: the
#'   starts are maximized directly, without ECM iterations.
#' @param em_maxit maximum number of ECM iterations per start.
#' @param em_tol relative convergence tolerance of the ECM iterations. ECM
#'   stops when the relative change in the log-likelihood is below `em_tol`
#'   *and* the Aitken-accelerated estimate of its limit is within
#'   `em_tol * |loglik|` of the current value.
#' @param cm_inner number of cycles of the regression and covariance
#'   conditional maximization steps per ECM iteration.
#' @param short_em_iter number of ECM iterations of the start-screening
#'   phase (mixtures with more than one class).
#' @param n_polish number of the best distinct ECM solutions that are
#'   polished by direct maximization.
#' @param polish_method optimizer of the polishing step, a method of
#'   [maxLik::maxLik()]: `"BFGS"` (default), `"BFGSR"`, `"NR"`, `"BHHH"`,
#'   `"CG"` or `"NM"`.
#' @param polish_maxit maximum number of iterations of the polishing
#'   optimizer.
#' @param hessian_method how the observed information is computed: as the
#'   numerical Jacobian of the analytic gradient with
#'   [maxLik::numericHessian()] (`"maxLik"`, default) or with
#'   `numDeriv::jacobian()` (`"numDeriv"`, Richardson extrapolation; needs the
#'   numDeriv package).
#' @param start_strategies start strategies for mixtures with more than one
#'   class: any of `"residual_kmeans"`, `"random_partition"` and
#'   `"random_soft"`.
#' @param permute_start when the classes are not exchangeable
#'   (class-specific equations or membership formulas, or restrictions that
#'   name classes): also try a partition or posterior-matrix `start` given
#'   by the user under label permutations, as the generated partitions are,
#'   and keep the best (`TRUE`); or use it with the labels as given
#'   (`FALSE`, the default). The permutation chosen is recorded in the start
#'   table.
#' @param eig_min_rel,eig_max_rel bounds of the eigenvalues of each error
#'   covariance matrix, relative to the mean eigenvalue of the covariance
#'   matrix of the least-squares residuals of the equations
#'   \insertCite{ingrassia2004}{flexSUR}. They
#'   keep the likelihood bounded \insertCite{hathaway1985}{flexSUR}.
#' @param min_class_n smallest effective class size allowed before a start
#'   is declared degenerate (the floor of the rule in the details).
#' @param small_class class share below which a class is flagged as small
#'   in the output. This is a reporting threshold only.
#' @param order_by display order of exchangeable classes after
#'   estimation: `"size"` (decreasing posterior class size),
#'   `"first_equation_mean"` (increasing mean of the fitted values of the
#'   first equation) or `"none"` (the order in which the search found
#'   them). The order is a display convention; the likelihood does not
#'   depend on it.
#' @param boot_starts number of starts used in each bootstrap refit of a
#'   mixture.
#' @param membership_maxit maximum number of Newton iterations of the
#'   membership logit step.
#' @param draw_type random-parameter draws of the simulation engine, one
#'   block of `rpar_draws` points per unit: `"halton_shifted"` (default;
#'   Halton points shifted by a random amount per unit and dimension,
#'   modulo 1, as in flexCountReg), `"halton_scrambled"` (Halton points with
#'   random digit permutations) or `"pseudo"` (pseudo-random uniforms).
#' @param rpar_em_maxit EM iterations per start with the simulation engine
#'   before direct maximization.
#' @param rpar_sd_tol relative standard deviation below which a random
#'   parameter is flagged as being at the boundary.
#' @param rpar_chunk largest number of (unit x draw x class) cells held in
#'   memory at once by the simulation engine.
#' @param cores number of processes used for the start search (the
#'   screening runs and the runs to convergence and polishing) and for the
#'   bootstrap replicates of `stderr = "boot"`. `1` (default) runs them in
#'   the current R session. With more, Unix-alikes fork the session
#'   ([parallel::mclapply()]) and Windows starts a socket cluster
#'   ([parallel::makePSOCKcluster()]), which takes a few seconds and pays
#'   off only for slow fits. The number is capped at the number of tasks
#'   and of cores ([parallel::detectCores()]). Every start and replicate
#'   has its own seed, so the estimates do not depend on `cores`.
#' @param n_lambda number of penalty levels of the path fitted with
#'   `penalty` and `lambda = NULL` in [lcsur()].
#' @param lambda_min_ratio the smallest penalty level of that path, as a
#'   fraction of the smallest level that sets every penalized coefficient
#'   to zero.
#'
#' @details A class whose effective size falls below
#'   `max(P_k + M(M + 1) / 2, min_class_n)` ends that start with status
#'   `"degenerate"`, where `P_k` is the number of regression coefficients of
#'   the class and `M` the number of equations.
#'
#'   With more than one class, `n_starts` starts (see [lcsur()]) cycle
#'   through `start_strategies`, each with its own seed derived from the
#'   fit's seed. `"residual_kmeans"` runs k-means on the standardized
#'   residuals of the one-class SUR fit (every second such start
#'   also uses the standardized responses); `"random_partition"` draws a
#'   random partition; `"random_soft"` draws posterior probabilities from a
#'   flat Dirichlet distribution. Each start becomes parameters by one pass
#'   of the conditional maximization steps, runs `short_em_iter` ECM
#'   iterations, and the `n_polish` best distinct ones are run to
#'   convergence and polished.
#'
#'   With panels (`group_var` in [lcsur()]) the partitions are drawn for
#'   the units: k-means runs on the units' mean residuals, and the effective
#'   class sizes count rows.
#'
#'   Settings for random parameters are validated now and used when that
#'   feature becomes available.
#'
#' @returns An object of class `fsur_control`: a named list of the settings.
#' @references
#' \insertAllCited{}
#' @seealso [lcsur()], [mixsur()]
#' @examples
#' lcsur_control(em_maxit = 1000)
#' lcsur_control(hessian_method = "maxLik", polish_method = "NR")
#' @export
lcsur_control <- function(algorithm = c("ecm", "direct"), em_maxit = 500L,
                          em_tol = 1e-8, cm_inner = 1L, short_em_iter = 25L,
                          n_polish = 3L, polish_method = "BFGS",
                          polish_maxit = 1000L,
                          hessian_method = c("maxLik", "numDeriv"),
                          start_strategies = c("residual_kmeans",
                                               "random_partition",
                                               "random_soft"),
                          permute_start = FALSE,
                          eig_min_rel = 1e-6, eig_max_rel = 1e6,
                          min_class_n = 5L, small_class = 0.05,
                          order_by = c("size", "first_equation_mean", "none"),
                          boot_starts = 5L, membership_maxit = 50L,
                          draw_type = c("halton_shifted", "halton_scrambled",
                                        "pseudo"),
                          rpar_em_maxit = 25L, rpar_sd_tol = 1e-6,
                          rpar_chunk = 1e7, cores = 1L, n_lambda = 20L,
                          lambda_min_ratio = 1e-3) {
  algorithm <- match.arg(algorithm)
  hessian_method <- match.arg(hessian_method)
  order_by <- match.arg(order_by)
  draw_type <- match.arg(draw_type)
  methods <- c("BFGS", "BFGSR", "NR", "BHHH", "CG", "NM")
  if (!is.character(polish_method) || length(polish_method) != 1L ||
      !polish_method %in% methods) {
    stop("`polish_method` must be one of ",
         paste0("\"", methods, "\"", collapse = ", "), ".", call. = FALSE)
  }
  ok_start <- c("residual_kmeans", "random_partition", "random_soft")
  if (!is.character(start_strategies) || !length(start_strategies) ||
      anyNA(start_strategies) || !all(start_strategies %in% ok_start)) {
    stop("`start_strategies` must be one or more of ",
         paste0("\"", ok_start, "\"", collapse = ", "), ".", call. = FALSE)
  }
  eig_min_rel <- .fsur_pos(eig_min_rel, "eig_min_rel")
  eig_max_rel <- .fsur_pos(eig_max_rel, "eig_max_rel")
  if (eig_min_rel >= eig_max_rel) {
    stop("`eig_min_rel` must be smaller than `eig_max_rel`.", call. = FALSE)
  }
  structure(list(
    algorithm = algorithm,
    em_maxit = .fsur_whole(em_maxit, "em_maxit", 0),
    em_tol = .fsur_pos(em_tol, "em_tol", 1),
    cm_inner = .fsur_whole(cm_inner, "cm_inner", 1),
    short_em_iter = .fsur_whole(short_em_iter, "short_em_iter", 0),
    n_polish = .fsur_whole(n_polish, "n_polish", 1),
    polish_method = polish_method,
    polish_maxit = .fsur_whole(polish_maxit, "polish_maxit", 0),
    hessian_method = hessian_method,
    start_strategies = unique(start_strategies),
    permute_start = .fsur_flag(permute_start, "permute_start"),
    eig_min_rel = eig_min_rel,
    eig_max_rel = eig_max_rel,
    min_class_n = .fsur_whole(min_class_n, "min_class_n", 1),
    small_class = .fsur_pos(small_class, "small_class", 1),
    order_by = order_by,
    boot_starts = .fsur_whole(boot_starts, "boot_starts", 1),
    membership_maxit = .fsur_whole(membership_maxit, "membership_maxit", 1),
    draw_type = draw_type,
    rpar_em_maxit = .fsur_whole(rpar_em_maxit, "rpar_em_maxit", 0),
    rpar_sd_tol = .fsur_pos(rpar_sd_tol, "rpar_sd_tol", 1),
    rpar_chunk = .fsur_whole(rpar_chunk, "rpar_chunk", 1),
    cores = .fsur_whole(cores, "cores", 1),
    n_lambda = .fsur_whole(n_lambda, "n_lambda", 2),
    lambda_min_ratio = .fsur_pos(lambda_min_ratio, "lambda_min_ratio", 1)
  ), class = "fsur_control")
}

#' @export
print.fsur_control <- function(x, ...) {
  cat("flexSUR control settings\n")
  for (nm in names(x)) {
    cat(" ", format(nm, width = 17), ":",
        paste(format(x[[nm]]), collapse = ", "), "\n")
  }
  invisible(x)
}

# Validate a `control` argument.
.fsur_check_control <- function(control) {
  if (!inherits(control, "fsur_control")) {
    stop("`control` must be made by lcsur_control().", call. = FALSE)
  }
  if (control$hessian_method == "numDeriv" &&
      !requireNamespace("numDeriv", quietly = TRUE)) {
    stop("`hessian_method = \"numDeriv\"` needs the numDeriv package. ",
         "Install it, or use hessian_method = \"maxLik\".", call. = FALSE)
  }
  control
}
