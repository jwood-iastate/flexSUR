// Compiled per-unit kernels of the random-parameter engines (Phase 10, P1).
//
// Each kernel computes exactly what an R reference function computes
// (.fsur_sim_kernel_r() in R/rpar_sim.R and .fsur_rpar_kernel_r() in
// R/rpar_analytic.R), which the tests compare it with. The R functions do
// the set-up (per-unit sums, Sigma^{-1}) and the C++ code only the loops
// over units and draws, so that no unit-by-draw temporaries are formed.

#include <Rcpp.h>
#include <Rmath.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

using namespace Rcpp;

// ---- Simulation engine ----------------------------------------------------
//
// For each unit u and draw r: the deviations delta_qr of the random terms
// (see .fsur_sim_codes() and .fsur_term_delta(): with e_qr = sum_l L[q, l]
// z_lr over the free l, linear: e_qr; lognormal: exp(mu_q + e_qr) - mu_q;
// gamma from uniforms, see .fsur_gamma_draws(); and through the Gaussian
// copula the triangular, uniform and gamma quantiles at Phi(e_qr / s_q),
// s_q = ||L[q, ]||), the log-density correction
//   l_ur = sum_q H[u, q] delta_qr
//          - 1/2 sum_{q, q'} M1[u, (q' - 1) Q + q] delta_qr delta_q'r,
// the draw weights w_ur (from a log-sum-exp over r, or `wfix`), and the
// weighted sums of .fsur_sim_moments(). Units are processed in blocks so
// that the draws of a block are read contiguously (column-major G x R).

namespace {

const int B_UNITS = 128;  // units per block of the simulation kernel

// exp(x) to within a few units in the last place, several times faster
// than the C library's exp() on some platforms (MinGW-w64, used by R on
// Windows, takes about 55 ns per call). Cody-Waite range reduction
// x = k log(2) + r, |r| <= log(2) / 2, with log(2) split as in fdlibm
// (the high part has trailing zero bits, so k * ln2_hi is exact), then a
// degree-13 Taylor polynomial in r (truncation error below 1e-17 relative)
// and the scaling by 2^k, built from its bits (nearbyint() and ldexp() are
// slow library calls on MinGW). Checked against exp() in tests
// (.fsur_exp_c()).
inline double pow2i(int k) {  // 2^k for -1022 <= k <= 1023
  const std::uint64_t bits = static_cast<std::uint64_t>(k + 1023) << 52;
  double out;
  std::memcpy(&out, &bits, sizeof out);
  return out;
}

inline double fast_exp(double x) {
  if (ISNAN(x)) return x;
  if (x > 709.782712893383973096) return R_PosInf;
  if (x < -745.133219101941108420) return 0.0;
  const double ln2_hi = 6.93147180369123816490e-01;
  const double ln2_lo = 1.90821492927058770002e-10;
  const double inv_ln2 = 1.44269504088896338700e+00;
  const double k = std::floor(x * inv_ln2 + 0.5);
  const double r = (x - k * ln2_hi) - k * ln2_lo;
  double p = 1.0 / 6227020800.0;            // 1 / 13!
  p = p * r + 1.0 / 479001600.0;            // 1 / 12!
  p = p * r + 1.0 / 39916800.0;
  p = p * r + 1.0 / 3628800.0;
  p = p * r + 1.0 / 362880.0;
  p = p * r + 1.0 / 40320.0;
  p = p * r + 1.0 / 5040.0;
  p = p * r + 1.0 / 720.0;
  p = p * r + 1.0 / 120.0;
  p = p * r + 1.0 / 24.0;
  p = p * r + 1.0 / 6.0;
  p = p * r + 0.5;
  p = p * r + 1.0;
  p = p * r + 1.0;
  const int ki = static_cast<int>(k);
  if (ki >= -1022 && ki <= 1023) return p * pow2i(ki);
  // Results near overflow or subnormal: scale in two steps
  const int k1 = ki / 2;
  return p * pow2i(k1) * pow2i(ki - k1);
}

// Gamma coefficient draws for one uniform (see .fsur_gamma_draws()).
struct GammaPar {
  bool normal;  // normal limit (shape above 1e6 or not finite)
  double mu, s, sg, a, lam, h;
};

GammaPar gamma_par(double mu, double s_signed) {
  GammaPar p;
  p.sg = s_signed < 0 ? -1.0 : 1.0;
  p.s = std::fabs(s_signed);
  p.mu = mu;
  p.a = mu * mu / (p.s * p.s);
  p.normal = !R_FINITE(p.a) || p.a > 1e6;
  p.lam = mu / (p.s * p.s);
  p.h = 1e-5 * p.a;
  return p;
}

inline void gamma_draw(const GammaPar& p, double u, bool deriv, double* c,
                       double* dmu, double* ds) {
  if (p.normal) {
    double z = R::qnorm(u, 0.0, 1.0, 1, 0);
    *c = p.mu + p.s * z;
    *dmu = 1.0;
    *ds = p.sg * z;
    return;
  }
  double g = R::qgamma(u, p.a, 1.0, 1, 0);
  *c = g / p.lam;
  if (deriv) {
    double gp = (R::qgamma(u, p.a + p.h, 1.0, 1, 0) -
                 R::qgamma(u, p.a - p.h, 1.0, 1, 0)) / (2.0 * p.h);
    *dmu = 2.0 * gp - g * p.s * p.s / (p.mu * p.mu);
    *ds = p.sg * (-2.0 * p.mu * gp / p.s + 2.0 * g * p.s / p.mu);
  }
}

// Gamma coefficient draw through the Gaussian copula at a standard normal
// w (see .fsur_gamma_copula(); `p` built with a positive SD): the quantile
// at Phi(w), from the upper tail when w > 0, and its derivatives in the
// mean, the SD and w.
inline void gamma_copula(const GammaPar& p, double w, bool deriv, double* c,
                         double* dmu, double* ds, double* dw) {
  if (p.normal) {
    *c = p.mu + p.s * w;
    *dmu = 1.0;
    *ds = w;
    *dw = p.s;
    return;
  }
  const int lower = w <= 0.0 ? 1 : 0;
  const double pr = R::pnorm(-std::fabs(w), 0.0, 1.0, 1, 0);
  const double g = R::qgamma(pr, p.a, 1.0, lower, 0);
  *c = g / p.lam;
  if (deriv) {
    const double gp = (R::qgamma(pr, p.a + p.h, 1.0, lower, 0) -
                       R::qgamma(pr, p.a - p.h, 1.0, lower, 0)) /
      (2.0 * p.h);
    *dmu = 2.0 * gp - g * p.s * p.s / (p.mu * p.mu);
    *ds = -2.0 * p.mu * gp / p.s + 2.0 * g * p.s / p.mu;
    *dw = std::exp(R::dnorm(w, 0.0, 1.0, 1) - R::dgamma(g, p.a, 1.0, 1)) /
      p.lam;
  }
}

}  // namespace

// Arguments:
//   Zs     list of the standardized draws (or uniforms), each G x R
//   jk     1-based positions in Zs of the class's terms (length Q)
//   sg     draw signs of the terms (ignored for code 2)
//   dist   codes of .fsur_sim_codes(): 0 linear, 1 lognormal, 2 gamma
//          from uniforms, 3 triangular, 4 uniform, 5 gamma (copula)
//   Lr     Q x Q scale factor; mask: its free elements
//   mu     locations (means) of the terms
//   H      G x Q; M1: G x Q^2 (column-major Q x Q per unit)
//   wfix   G x R fixed draw weights, or NULL
//   cu     NULL, or one factor per unit multiplying the scales of its terms
//          (heterogeneity in the variances)
// Returns corr, bhat, Vhat, and as requested m1, m2 (all terms additive),
// Lsc, bext (deriv) and W (keep_w).
// [[Rcpp::export(name = ".fsur_sim_kernel_c")]]
List fsur_sim_kernel_c(List Zs, IntegerVector jk, NumericVector sg,
                       IntegerVector dist, NumericMatrix Lr,
                       LogicalMatrix mask, NumericVector mu,
                       NumericMatrix H, NumericMatrix M1,
                       Nullable<NumericMatrix> wfix, bool deriv,
                       bool keep_w, Nullable<NumericVector> cu) {
  const int Q = jk.size();
  const int G = H.nrow();
  std::vector<const double*> Z(Q);
  int R = -1;
  for (int q = 0; q < Q; ++q) {
    NumericMatrix zq = Zs[jk[q] - 1];
    if (zq.nrow() != G) stop("draws and units do not match");
    if (R < 0) R = zq.ncol();
    if (zq.ncol() != R) stop("draw matrices differ in their columns");
    Z[q] = zq.begin();
  }
  bool all_add = true;
  for (int q = 0; q < Q; ++q) if (dist[q] != 0) all_add = false;
  const bool fixed = wfix.isNotNull();
  NumericMatrix Wf;
  if (fixed) {
    Wf = as<NumericMatrix>(wfix.get());
    if (Wf.nrow() != G || Wf.ncol() != R) stop("`wfix` has the wrong size");
  }
  const int B = B_UNITS;
  const bool het = cu.isNotNull();
  NumericVector cuv;
  if (het) {
    cuv = as<NumericVector>(cu.get());
    if (cuv.size() != G) stop("`cu` has the wrong length");
  }
  std::vector<double> cub(B, 1.0);
  std::vector<GammaPar> gpu(het ? static_cast<size_t>(Q) * B : 0);
  // Copula scales s_q = ||L[q, ]|| over the free elements (kept away
  // from 0, where the deviation is 0)
  std::vector<double> srow(Q, 1.0);
  for (int q = 0; q < Q; ++q) {
    if (dist[q] < 3) continue;
    double ss = 0.0;
    for (int l = 0; l < Q; ++l) if (mask(q, l)) ss += Lr(q, l) * Lr(q, l);
    srow[q] = std::max(std::sqrt(ss), 1e-300);
  }
  std::vector<GammaPar> gp(Q);
  for (int q = 0; q < Q; ++q) {
    if (dist[q] == 2) gp[q] = gamma_par(mu[q], Lr(q, q));
    if (dist[q] == 5) gp[q] = gamma_par(mu[q], srow[q]);
  }

  NumericVector corr(G);
  NumericMatrix dbar(G, Q), Vd(G, Q * Q);
  NumericMatrix m1, m2, Lsc, bext, Wall;
  if (all_add) {
    m1 = NumericMatrix(G, Q);
    m2 = NumericMatrix(G, Q * Q);
  }
  if (deriv) {
    Lsc = NumericMatrix(G, Q * Q);
    bext = NumericMatrix(G, Q);
  }
  if (keep_w) Wall = NumericMatrix(G, R);

  const double logR = std::log(static_cast<double>(R));
  // Block buffers, indexed [(q * R + r) * B + i] for unit i of the block
  std::vector<double> D(static_cast<size_t>(Q) * R * B);
  std::vector<double> ZZ(static_cast<size_t>(Q) * R * B);
  // Derivative buffers: dcb = d c / d mu; for code 2 dcs = d delta / d
  // L_qq, otherwise d delta / d L_ql = dca L_ql + dcs z_l
  std::vector<double> dcb, dcs, dca;
  if (deriv) {
    dcb.assign(static_cast<size_t>(Q) * R * B, 0.0);
    dcs.assign(static_cast<size_t>(Q) * R * B, 0.0);
    dca.assign(static_cast<size_t>(Q) * R * B, 0.0);
  }
  std::vector<double> ebuf(B);
  std::vector<double> ell(static_cast<size_t>(R) * B);
  std::vector<double> mx(B), lse(B);
  std::vector<char> nan_row(B);
  std::vector<double> gbuf(static_cast<size_t>(Q) * B);

  for (int u0 = 0; u0 < G; u0 += B) {
    const int nb = std::min(B, G - u0);
    if (het) {
      for (int i = 0; i < nb; ++i) cub[i] = cuv[u0 + i];
      for (int q = 0; q < Q; ++q) {
        if (dist[q] != 2 && dist[q] != 5) continue;
        const double sq = dist[q] == 2 ? Lr(q, q) : srow[q];
        for (int i = 0; i < nb; ++i) {
          gpu[static_cast<size_t>(q) * B + i] = gamma_par(mu[q], cub[i] * sq);
        }
      }
    }
    // Signed draws of the block
    for (int q = 0; q < Q; ++q) {
      const double s = dist[q] == 2 ? 1.0 : sg[q];
      for (int r = 0; r < R; ++r) {
        const double* zc = Z[q] + static_cast<size_t>(r) * G + u0;
        double* out = &ZZ[(static_cast<size_t>(q) * R + r) * B];
        for (int i = 0; i < nb; ++i) out[i] = s * zc[i];
      }
    }
    // Deviations
    for (int q = 0; q < Q; ++q) {
      const int cd = dist[q];
      for (int r = 0; r < R; ++r) {
        const size_t at = (static_cast<size_t>(q) * R + r) * B;
        double* d = &D[at];
        if (cd == 2) {
          const double* z = &ZZ[at];
          for (int i = 0; i < nb; ++i) {
            double c, dm = 0.0, ds = 0.0;
            const GammaPar& p =
              het ? gpu[static_cast<size_t>(q) * B + i] : gp[q];
            gamma_draw(p, z[i], deriv, &c, &dm, &ds);
            d[i] = c - mu[q];
            if (deriv) {
              dcb[at + i] = dm;
              dcs[at + i] = cub[i] * ds;
            }
          }
          continue;
        }
        // e = (L z)_q over the free elements of row q
        double* e = &ebuf[0];
        for (int i = 0; i < nb; ++i) e[i] = 0.0;
        for (int l = 0; l < Q; ++l) {
          if (!mask(q, l)) continue;
          const double L = Lr(q, l);
          const double* z = &ZZ[(static_cast<size_t>(l) * R + r) * B];
          for (int i = 0; i < nb; ++i) e[i] += L * z[i];
        }
        if (cd == 0) {
          for (int i = 0; i < nb; ++i) d[i] = cub[i] * e[i];
        } else if (cd == 1) {
          for (int i = 0; i < nb; ++i) {
            const double cc = fast_exp(mu[q] + cub[i] * e[i]);
            d[i] = cc - mu[q];
            if (deriv) {
              dcb[at + i] = cc;
              dcs[at + i] = cc * cub[i];
            }
          }
        } else if (cd == 5) {
          const double sq = srow[q];
          for (int i = 0; i < nb; ++i) {
            const double w = e[i] / sq;
            double c, dm = 0.0, ds = 0.0, dw = 0.0;
            const GammaPar& p =
              het ? gpu[static_cast<size_t>(q) * B + i] : gp[q];
            gamma_copula(p, w, deriv, &c, &dm, &ds, &dw);
            d[i] = c - mu[q];
            if (deriv) {
              dcb[at + i] = dm;
              dca[at + i] = ds * cub[i] / sq - dw * w / (sq * sq);
              dcs[at + i] = dw / sq;
            }
          }
        } else {
          // Triangular (3) or uniform (4) through the copula
          const double sq = srow[q];
          for (int i = 0; i < nb; ++i) {
            const double w = e[i] / sq;
            const double U = R::pnorm(w, 0.0, 1.0, 1, 0);
            const double Uc = R::pnorm(w, 0.0, 1.0, 0, 0);
            double f, fw;
            if (cd == 3) {
              f = w < 0.0 ? std::sqrt(2.0 * U) - 1.0 :
                1.0 - std::sqrt(2.0 * Uc);
              fw = R::dnorm(w, 0.0, 1.0, 0) /
                std::sqrt(2.0 * std::min(U, Uc));
            } else {
              f = U - Uc;
              fw = 2.0 * R::dnorm(w, 0.0, 1.0, 0);
            }
            d[i] = cub[i] * sq * f;
            if (deriv) {
              dcb[at + i] = 1.0;
              dca[at + i] = cub[i] * (f - fw * w) / sq;
              dcs[at + i] = cub[i] * fw;
            }
          }
        }
      }
    }
    // Log-density corrections l_ur
    for (int r = 0; r < R; ++r) {
      double* e = &ell[static_cast<size_t>(r) * B];
      for (int i = 0; i < nb; ++i) e[i] = 0.0;
      for (int q = 0; q < Q; ++q) {
        const double* dq = &D[(static_cast<size_t>(q) * R + r) * B];
        const double* Hq = &H(u0, q);
        for (int i = 0; i < nb; ++i) e[i] += Hq[i] * dq[i];
        for (int qq = 0; qq < Q; ++qq) {
          const double* dqq = &D[(static_cast<size_t>(qq) * R + r) * B];
          const double* Mc = &M1(u0, qq * Q + q);
          for (int i = 0; i < nb; ++i) e[i] -= 0.5 * Mc[i] * dq[i] * dqq[i];
        }
      }
    }
    // Draw weights (stored in place of ell) and the correction
    if (!fixed) {
      for (int i = 0; i < nb; ++i) {
        mx[i] = R_NegInf;
        nan_row[i] = 0;
      }
      for (int r = 0; r < R; ++r) {
        const double* e = &ell[static_cast<size_t>(r) * B];
        for (int i = 0; i < nb; ++i) {
          if (ISNAN(e[i])) nan_row[i] = 1;
          else if (e[i] > mx[i]) mx[i] = e[i];
        }
      }
      for (int i = 0; i < nb; ++i) {
        if (!R_FINITE(mx[i])) mx[i] = 0.0;
        lse[i] = 0.0;
      }
      // One exp() per unit and draw: exp(l - max), then divided by the sum
      for (int r = 0; r < R; ++r) {
        double* e = &ell[static_cast<size_t>(r) * B];
        for (int i = 0; i < nb; ++i) {
          e[i] = fast_exp(e[i] - mx[i]);
          lse[i] += e[i];
        }
      }
      for (int i = 0; i < nb; ++i) {
        const double sum = lse[i];
        lse[i] = nan_row[i] ? R_NaN : mx[i] + std::log(sum);
        corr[u0 + i] = lse[i] - logR;
        mx[i] = nan_row[i] ? R_NaN : 1.0 / sum;  // reused: 1 / sum
      }
      for (int r = 0; r < R; ++r) {
        double* e = &ell[static_cast<size_t>(r) * B];
        for (int i = 0; i < nb; ++i) e[i] *= mx[i];
      }
    } else {
      for (int i = 0; i < nb; ++i) corr[u0 + i] = 0.0;
      for (int r = 0; r < R; ++r) {
        double* e = &ell[static_cast<size_t>(r) * B];
        const double* w = &Wf(u0, r);
        for (int i = 0; i < nb; ++i) {
          corr[u0 + i] += w[i] * e[i];
          e[i] = w[i];
        }
      }
    }
    // ell now holds the weights W
    if (keep_w) {
      for (int r = 0; r < R; ++r) {
        const double* w = &ell[static_cast<size_t>(r) * B];
        double* out = &Wall(u0, r);
        for (int i = 0; i < nb; ++i) out[i] = w[i];
      }
    }
    // Posterior means and covariances of delta, moments of the draws
    for (int r = 0; r < R; ++r) {
      const double* w = &ell[static_cast<size_t>(r) * B];
      for (int q = 0; q < Q; ++q) {
        const double* dq = &D[(static_cast<size_t>(q) * R + r) * B];
        double* db = &dbar(u0, q);
        for (int i = 0; i < nb; ++i) db[i] += w[i] * dq[i];
        for (int qq = 0; qq <= q; ++qq) {
          const double* dqq = &D[(static_cast<size_t>(qq) * R + r) * B];
          double* v = &Vd(u0, qq * Q + q);
          for (int i = 0; i < nb; ++i) v[i] += w[i] * dq[i] * dqq[i];
        }
        if (all_add) {
          const double* zq = &ZZ[(static_cast<size_t>(q) * R + r) * B];
          double* a1 = &m1(u0, q);
          for (int i = 0; i < nb; ++i) a1[i] += w[i] * zq[i];
          for (int qq = 0; qq <= q; ++qq) {
            const double* zqq = &ZZ[(static_cast<size_t>(qq) * R + r) * B];
            double* a2 = &m2(u0, qq * Q + q);
            for (int i = 0; i < nb; ++i) a2[i] += w[i] * zq[i] * zqq[i];
          }
        }
      }
    }
    for (int q = 0; q < Q; ++q) {
      for (int qq = 0; qq <= q; ++qq) {
        double* v = &Vd(u0, qq * Q + q);
        const double* a = &dbar(u0, q);
        const double* b = &dbar(u0, qq);
        for (int i = 0; i < nb; ++i) {
          v[i] -= a[i] * b[i];
          if (qq != q) Vd(u0 + i, q * Q + qq) = v[i];
        }
        if (all_add && qq != q) {
          for (int i = 0; i < nb; ++i) {
            m2(u0 + i, q * Q + qq) = m2(u0 + i, qq * Q + q);
          }
        }
      }
    }
    // Scores of the scales and the extra location scores
    if (deriv) {
      for (int r = 0; r < R; ++r) {
        const double* w = &ell[static_cast<size_t>(r) * B];
        for (int q = 0; q < Q; ++q) {
          // w_ur times d l_ur / d delta_qr, for the units of the block
          double* g = &gbuf[static_cast<size_t>(q) * B];
          const double* Hq = &H(u0, q);
          for (int i = 0; i < nb; ++i) g[i] = Hq[i];
          for (int qq = 0; qq < Q; ++qq) {
            const double* Mc = &M1(u0, qq * Q + q);
            const double* dqq = &D[(static_cast<size_t>(qq) * R + r) * B];
            for (int i = 0; i < nb; ++i) g[i] -= Mc[i] * dqq[i];
          }
          for (int i = 0; i < nb; ++i) g[i] *= w[i];
        }
        for (int q = 0; q < Q; ++q) {
          const double* g = &gbuf[static_cast<size_t>(q) * B];
          if (dist[q] == 0) {
            for (int l = 0; l < Q; ++l) {
              if (!mask(q, l)) continue;
              const double* z = &ZZ[(static_cast<size_t>(l) * R + r) * B];
              double* out = &Lsc(u0, l * Q + q);
              for (int i = 0; i < nb; ++i) out[i] += g[i] * cub[i] * z[i];
            }
          } else {
            const size_t at = (static_cast<size_t>(q) * R + r) * B;
            if (dist[q] == 2) {
              double* o1 = &Lsc(u0, q * Q + q);
              for (int i = 0; i < nb; ++i) o1[i] += g[i] * dcs[at + i];
            } else {
              for (int l = 0; l < Q; ++l) {
                if (!mask(q, l)) continue;
                const double L = Lr(q, l);
                const double* z = &ZZ[(static_cast<size_t>(l) * R + r) * B];
                double* out = &Lsc(u0, l * Q + q);
                for (int i = 0; i < nb; ++i) {
                  out[i] += g[i] * (dca[at + i] * L + dcs[at + i] * z[i]);
                }
              }
            }
            if (dist[q] == 1 || dist[q] == 2 || dist[q] == 5) {
              double* o2 = &bext(u0, q);
              for (int i = 0; i < nb; ++i) {
                o2[i] += g[i] * (dcb[at + i] - 1.0);
              }
            }
          }
        }
      }
    }
  }

  // Branches are plain SEXPs: RObject(NumericMatrix) is ambiguous under
  // C++14 (R 4.1's default standard), between RObject(SEXP) and the copy
  // constructor.
  return List::create(
    _["corr"] = corr, _["bhat"] = dbar, _["Vhat"] = Vd,
    _["m1"] = all_add ? static_cast<SEXP>(m1) : R_NilValue,
    _["m2"] = all_add ? static_cast<SEXP>(m2) : R_NilValue,
    _["Lsc"] = deriv ? static_cast<SEXP>(Lsc) : R_NilValue,
    _["bext"] = deriv ? static_cast<SEXP>(bext) : R_NilValue,
    _["W"] = keep_w ? static_cast<SEXP>(Wall) : R_NilValue);
}

// ---- Analytic engine ------------------------------------------------------
//
// For each unit, C = I_Q + A_u (A_u the unit's row of A as a column-major
// Q x Q matrix; only its upper triangle is used, as chol() does), its
// Cholesky factor R (R'R = C), v = C^{-1} s_u, C^{-1}, log|C| and s_u' v.
// [[Rcpp::export(name = ".fsur_rpar_kernel_c")]]
List fsur_rpar_kernel_c(NumericMatrix A, NumericMatrix S) {
  const int G = S.nrow();
  const int Q = S.ncol();
  if (A.nrow() != G || A.ncol() != Q * Q) stop("`A` has the wrong size");
  NumericMatrix vhat(G, Q), Cinv(G, Q * Q);
  NumericVector logdet(G), quad(G);
  std::vector<double> Rm(Q * Q), y(Q), Ri(Q * Q);
  for (int u = 0; u < G; ++u) {
    // Upper Cholesky factor, column-major Rm[i + j Q] for i <= j
    for (int j = 0; j < Q; ++j) {
      for (int i = 0; i <= j; ++i) {
        double s = A(u, j * Q + i) + (i == j ? 1.0 : 0.0);
        for (int k = 0; k < i; ++k) s -= Rm[k + i * Q] * Rm[k + j * Q];
        if (i == j) {
          if (!(s > 0.0)) {
            stop("the leading minor of order %d is not positive", j + 1);
          }
          Rm[j + j * Q] = std::sqrt(s);
        } else {
          Rm[i + j * Q] = s / Rm[i + i * Q];
        }
      }
    }
    // y = R'^{-1} s, v = R^{-1} y
    for (int i = 0; i < Q; ++i) {
      double s = S(u, i);
      for (int k = 0; k < i; ++k) s -= Rm[k + i * Q] * y[k];
      y[i] = s / Rm[i + i * Q];
    }
    double ld = 0.0, qd = 0.0;
    for (int i = Q - 1; i >= 0; --i) {
      double s = y[i];
      for (int k = i + 1; k < Q; ++k) s -= Rm[i + k * Q] * vhat(u, k);
      vhat(u, i) = s / Rm[i + i * Q];
    }
    for (int i = 0; i < Q; ++i) {
      ld += std::log(Rm[i + i * Q]);
      qd += S(u, i) * vhat(u, i);
    }
    logdet[u] = 2.0 * ld;
    quad[u] = qd;
    // C^{-1} = R^{-1} R^{-T}: invert the upper triangle, then multiply
    for (int j = 0; j < Q; ++j) {
      for (int i = Q - 1; i >= 0; --i) {
        double s = (i == j) ? 1.0 : 0.0;
        for (int k = i + 1; k <= j; ++k) s -= Rm[i + k * Q] * Ri[k + j * Q];
        Ri[i + j * Q] = (i <= j) ? s / Rm[i + i * Q] : 0.0;
      }
    }
    for (int j = 0; j < Q; ++j) {
      for (int i = 0; i <= j; ++i) {
        double s = 0.0;
        for (int k = j; k < Q; ++k) s += Ri[i + k * Q] * Ri[j + k * Q];
        Cinv(u, j * Q + i) = s;
        Cinv(u, i * Q + j) = s;
      }
    }
  }
  return List::create(_["vhat"] = vhat, _["Cinv"] = Cinv,
                      _["logdet"] = logdet, _["quad"] = quad);
}

// fast_exp() of a vector, for the tests.
// [[Rcpp::export(name = ".fsur_exp_c")]]
NumericVector fsur_exp_c(NumericVector x) {
  NumericVector out(x.size());
  for (R_xlen_t i = 0; i < x.size(); ++i) out[i] = fast_exp(x[i]);
  return out;
}
