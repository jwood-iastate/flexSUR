# Draws of the simulation engine (SPEC 5.10): Halton points computed
# internally (radical inverse over the first primes), per-unit blocks of
# uniform draws (randomly shifted or scrambled Halton, or pseudo-random),
# and the standardized draws of each distribution.

# The first n primes.
.fsur_primes <- function(n) {
  p <- integer(0)
  k <- 2L
  while (length(p) < n) {
    if (!length(p) || all(k %% p[p * p <= k] != 0L)) p <- c(p, k)
    k <- k + 1L
  }
  p
}

# Radical inverse in base b of the non-negative integers i (as doubles):
# the digits of i in base b mirrored about the radix point. `perms`
# optionally permutes the digit at position j by perms[[j]] (a permutation
# of 0..b-1 that keeps 0, so the expansion stays finite).
.fsur_radical_inverse <- function(i, b, perms = NULL) {
  i <- as.numeric(i)
  out <- numeric(length(i))
  f <- 1 / b
  j <- 1L
  while (any(i > 0)) {
    d <- i %% b
    out <- out + (if (is.null(perms)) d else perms[[j]][d + 1]) * f
    i <- (i - d) / b
    f <- f / b
    j <- j + 1L
  }
  out
}

# Points start, ..., start + n - 1 of the Halton sequence in `dim`
# dimensions (n x dim; the bases are the first `dim` primes). Point 1 is
# (1/2, 1/3, 1/5, ...), as in randtoolbox::halton(). `perms` (one list of
# digit permutations per dimension) scrambles the digits.
.fsur_halton <- function(n, dim, start = 1, perms = NULL) {
  p <- .fsur_primes(dim)
  i <- start + seq_len(n) - 1
  out <- vapply(seq_len(dim), function(j)
    .fsur_radical_inverse(i, p[j], perms[[j]]), numeric(n))
  matrix(out, n, dim)
}

# Uniform draws of the units: a list of J matrices (G x R), one per random
# term. Unit u gets the Halton points burn + (u - 1) R + 1, ..., burn + u R
# (Train 2009, sec. 9.3.3), so the simulation errors of different units are
# not correlated. "halton_shifted" shifts each unit's points by its own
# uniform amount per dimension, modulo 1 (a Cranley-Patterson rotation, as
# flexCountReg's per-unit shifted draws); "halton_scrambled" applies random
# digit permutations (one per base and digit position); "pseudo" uses
# runif(). The random numbers come from `seed`, without changing the
# caller's stream. Draws are kept away from 0 and 1 so that quantile
# functions stay finite.
.fsur_unit_uniforms <- function(G, R, J, type, seed, burn = 10L) {
  eps <- 2^-40
  clamp <- function(m) pmin(pmax(m, eps), 1 - eps)
  if (type == "pseudo") {
    u <- .fsur_with_seed(seed, stats::runif(G * R * J))
    return(lapply(seq_len(J), function(j)
      clamp(matrix(u[(j - 1) * G * R + seq_len(G * R)], G, R))))
  }
  p <- .fsur_primes(J)
  rnd <- .fsur_with_seed(seed, {
    if (type == "halton_scrambled") {
      top <- burn + G * R
      list(perms = lapply(p, function(b) {
        nd <- ceiling(log(top + 1) / log(b)) + 1L
        lapply(seq_len(nd), function(j) c(0L, sample.int(b - 1L)))
      }))
    } else {
      list(shift = matrix(stats::runif(G * J), G, J))
    }
  })
  h <- .fsur_halton(G * R, J, start = burn + 1, perms = rnd$perms)
  lapply(seq_len(J), function(j) {
    m <- matrix(h[, j], G, R, byrow = TRUE)
    if (!is.null(rnd$shift)) m <- (m + rnd$shift[, j]) %% 1
    clamp(m)
  })
}

# Standardized draws of a distribution from uniforms: N(0, 1) for normal
# and lognormal terms, the symmetric triangular distribution on [-1, 1],
# the uniform distribution on [-1, 1], and the uniforms themselves for
# gamma terms (which use their quantile function directly). As in
# flexCountReg's .fcr_prepare_draws().
.fsur_std_draws <- function(U, dist) {
  switch(dist,
         n = , ln = stats::qnorm(U),
         t = ifelse(U < 0.5, sqrt(2 * U) - 1, 1 - sqrt(2 * (1 - U))),
         u = 2 * U - 1,
         g = U,
         stop("Unknown random-parameter distribution: ", dist, ".",
              call. = FALSE))
}

# Draws of a simulation-engine problem: the standardized draws of each
# random term (`Zs`, named by term label; terms with the same label in
# different classes share their draws: common random numbers), the
# positions of each class's terms among them (`jk`) and the draw signs of
# each class (all 1 until the sign normalization of a fit).
.fsur_sim_draws <- function(rp, G, R, type, seed) {
  labs <- unique(unlist(lapply(rp$terms, `[[`, "label")))
  U <- .fsur_unit_uniforms(G, R, length(labs), type, seed)
  dist <- if (rp$correlated != "none") rep("n", length(labs)) else
    unname(rp$dists[labs])
  rp$Zs <- stats::setNames(Map(.fsur_std_draws, U, dist), labs)
  rp$jk <- lapply(rp$terms, function(t) match(t$label, labs))
  rp$signs <- lapply(rp$Q, function(q) rep(1, q))
  rp$R <- as.integer(R)
  rp$draw_type <- type
  rp$draw_seed <- as.integer(seed)
  rp
}
