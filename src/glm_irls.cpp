#include "dbreg_internal.h"

namespace dbreg {
namespace {

static void cascade_1d_separation(
    size_t n, size_t K, bool is_binomial,
    const double* y_in,
    const double* w_prior,
    const std::vector<std::vector<int32_t>>& raw_codes,
    const std::vector<int32_t>& raw_sizes,
    std::vector<uint8_t>& keep_row) {
  bool changed = true;
  while (changed) {
    changed = false;
    for (size_t k = 0; k < K; ++k) {
      int32_t G = raw_sizes[k];
      std::vector<double> g_wy(static_cast<size_t>(G), 0.0);
      std::vector<double> g_w(static_cast<size_t>(G), 0.0);
      const int32_t* ck = raw_codes[k].data();
      for (size_t i = 0; i < n; ++i) {
        if (!keep_row[i]) continue;
        double wi = w_prior ? w_prior[i] : 1.0;
        g_wy[ck[i]] += wi * y_in[i];
        g_w[ck[i]] += wi;
      }
      for (size_t i = 0; i < n; ++i) {
        if (!keep_row[i]) continue;
        int32_t g = ck[i];
        bool drop = (g_w[g] <= 0.0) || (g_wy[g] <= 0.0) ||
                    (is_binomial && g_wy[g] >= g_w[g]);
        if (drop) {
          keep_row[i] = 0;
          changed = true;
        }
      }
    }
  }
}

static void compact_active_data(
    size_t n, size_t P, size_t K,
    const std::vector<size_t>& active_idx,
    const double* y_in,
    const double* w_prior,
    const double* off_in,
    const std::vector<const double*>& X_in_ptrs,
    const std::vector<std::vector<int32_t>>& raw_codes,
    const std::vector<int32_t>& raw_sizes,
    const std::vector<int32_t>& raw_cl,
    std::vector<double>& y,
    std::vector<double>& w,
    std::vector<double>& offset,
    std::vector<double>& X,
    std::vector<std::vector<int32_t>>& codes,
    std::vector<int32_t>& sizes,
    std::vector<int32_t>& cl_codes,
    int32_t& n_cl,
    int32_t& nested_df) {
  size_t na = active_idx.size();
  y.resize(na);
  if (w_prior) w.resize(na); else w.clear();
  if (off_in) offset.resize(na); else offset.clear();
  X.resize(na * P);
  for (size_t i = 0; i < na; ++i) {
    size_t src = active_idx[i];
    y[i] = y_in[src];
    if (w_prior) w[i] = w_prior[src];
    if (off_in) offset[i] = off_in[src];
  }
  for (size_t j = 0; j < P; ++j) {
    const double* src_col = X_in_ptrs[j];
    double* dst_col = X.data() + j * na;
    for (size_t i = 0; i < na; ++i) dst_col[i] = src_col[active_idx[i]];
  }
  codes.resize(K);
  sizes.assign(K, 0);
  for (size_t k = 0; k < K; ++k) {
    codes[k].resize(na);
    std::vector<int32_t> remap(static_cast<size_t>(raw_sizes[k]), -1);
    int32_t next_id = 0;
    const int32_t* ck = raw_codes[k].data();
    for (size_t i = 0; i < na; ++i) {
      int32_t old_g = ck[active_idx[i]];
      int32_t id = remap[old_g];
      if (id < 0) {
        id = next_id++;
        remap[old_g] = id;
      }
      codes[k][i] = id;
    }
    sizes[k] = next_id;
  }
  n_cl = 0;
  nested_df = 0;
  if (!raw_cl.empty()) {
    cl_codes.resize(na);
    int32_t max_raw_cl = 0;
    for (size_t i = 0; i < n; ++i) {
      if (raw_cl[i] + 1 > max_raw_cl) max_raw_cl = raw_cl[i] + 1;
    }
    std::vector<int32_t> remap(static_cast<size_t>(max_raw_cl), -1);
    for (size_t i = 0; i < na; ++i) {
      int32_t old_c = raw_cl[active_idx[i]];
      int32_t id = remap[old_c];
      if (id < 0) {
        id = n_cl++;
        remap[old_c] = id;
      }
      cl_codes[i] = id;
    }
    nested_df = compute_nested_df(na, codes, sizes, cl_codes);
  }
}

static inline double binom_link_init(GlmFamily fam, double p) {
  p = std::min(std::max(p, 1e-4), 1.0 - 1e-4);
  if (fam == GlmFamily::Logit) return std::log(p / (1.0 - p));
  if (fam == GlmFamily::Probit) return 0.62665706865775 * std::log(p / (1.0 - p));
  return std::log(-std::log(1.0 - p));
}

static void init_eta_warm_start(
    size_t na, size_t K, GlmFamily fam,
    const double* y,
    const double* w,
    const double* offset,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    double y_mean,
    double sum_w,
    const std::vector<const double*>& X_ptrs,
    bool has_intercept_or_fe,
    std::vector<double>& beta,
    std::vector<double>& eta) {
  eta.assign(na, 0.0);
  const bool is_binomial = (fam == GlmFamily::Logit || fam == GlmFamily::Probit || fam == GlmFamily::Cloglog);
  if (K > 0 && (fam == GlmFamily::Poisson || is_binomial)) {
    int32_t G0 = sizes[0];
    std::vector<double> g_wy(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w_off(static_cast<size_t>(G0), 0.0);
    const int32_t* c0 = codes[0].data();
    for (size_t i = 0; i < na; ++i) {
      double wi = w ? w[i] : 1.0;
      double oi = offset ? offset[i] : 0.0;
      g_wy[c0[i]] += wi * y[i];
      g_w[c0[i]] += wi;
      if (fam == GlmFamily::Poisson) {
        g_w_off[c0[i]] += wi * std::exp(std::min(std::max(oi, -35.0), 35.0));
      } else if (offset) {
        g_w_off[c0[i]] += wi * oi;
      }
    }
    std::vector<double> g_alpha(static_cast<size_t>(G0), 0.0);
    for (int32_t g = 0; g < G0; ++g) {
      if (fam == GlmFamily::Poisson) {
        double m_g = (g_wy[g] > 0.0 && g_w_off[g] > 0.0) ? (g_wy[g] / g_w_off[g]) : std::max(y_mean, 1e-3);
        g_alpha[g] = std::log(std::max(m_g, 1e-10));
      } else {
        double p_g = (g_w[g] > 0.0) ? (g_wy[g] / g_w[g]) : y_mean;
        double off_g = (offset && g_w[g] > 0.0) ? (g_w_off[g] / g_w[g]) : 0.0;
        g_alpha[g] = binom_link_init(fam, p_g) - off_g;
      }
    }
    for (size_t i = 0; i < na; ++i) eta[i] = (offset ? offset[i] : 0.0) + g_alpha[c0[i]];
  } else if (K == 0 && is_binomial && has_intercept_or_fe && !X_ptrs.empty() && !beta.empty()) {
    bool col0_is_int = true;
    const double* x0 = X_ptrs[0];
    for (size_t i = 0; i < na; ++i) {
      if (x0[i] != 1.0) { col0_is_int = false; break; }
    }
    if (col0_is_int) {
      double off_mean = 0.0;
      if (offset && sum_w > 0.0) {
        for (size_t i = 0; i < na; ++i) off_mean += (w ? w[i] : 1.0) * offset[i];
        off_mean /= sum_w;
      }
      double a0 = binom_link_init(fam, y_mean) - off_mean;
      beta[0] = a0;
      for (size_t i = 0; i < na; ++i) eta[i] = (offset ? offset[i] : 0.0) + a0;
    } else {
      for (size_t i = 0; i < na; ++i) eta[i] = offset ? offset[i] : 0.0;
    }
  } else {
    for (size_t i = 0; i < na; ++i) eta[i] = offset ? offset[i] : 0.0;
  }
}

static void compute_x_unw_means(
    size_t na, size_t P,
    const std::vector<const double*>& X_ptrs,
    int threads,
    std::vector<double>& x_mean_unw) {
  x_mean_unw.assign(P, 0.0);
  if (na == 0 || P == 0) return;
  double inv_na = 1.0 / static_cast<double>(na);
  for (size_t a = 0; a < P; ++a) {
    const double* xa = X_ptrs[a];
    double s = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : s) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) s += xa[i];
    x_mean_unw[a] = s * inv_na;
  }
}

static void solve_wls_step(
    size_t na, size_t P, size_t K,
    const std::vector<const double*>& X_ptrs,
    const std::vector<double>& x_mean_unw,
    const std::vector<double>& W_irls,
    const std::vector<double>& z_resid,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    std::vector<std::vector<double>>& h,
    std::vector<std::vector<double>>& inv_h,
    std::vector<double>& Y_work,
    bool warm_x_tilde,
    double inner_tol, int fe_max_iter, double collin_tol, int threads,
    std::vector<double>& A,
    std::vector<double>& b_rhs,
    std::vector<double>& delta_beta,
    std::vector<double>& XtWX_inv,
    std::vector<int>& kept_idx) {
  std::memcpy(Y_work.data(), z_resid.data(), na * sizeof(double));
  std::vector<const double*> X_eff_ptrs(P);
  if (K > 0) {
    // When warm_x_tilde is true, Y_work + na already holds X - F * gamma_{t-1},
    // which projects to the exact same (I - P_{W_t}) X in 1-2 sweeps!
    if (P > 0 && !warm_x_tilde) {
      for (size_t j = 0; j < P; ++j) {
        std::memcpy(Y_work.data() + (j + 1) * na, X_ptrs[j], na * sizeof(double));
      }
    }
    build_inv_weights(na, codes, sizes, W_irls.data(), h, inv_h);
    int inner_it = 0;
    demean_matrix_inplace(na, P + 1, K, Y_work.data(), W_irls.data(), codes, sizes, h, inv_h,
                          inner_tol, fe_max_iter, threads, inner_it);
    for (size_t j = 0; j < P; ++j) X_eff_ptrs[j] = Y_work.data() + (j + 1) * na;
  } else {
    X_eff_ptrs = X_ptrs;
  }

  A.assign(P * P, 0.0);
  b_rhs.assign(P, 0.0);
  const double* z_tilde = Y_work.data();
  if (P > 0 && na > 0) {
    constexpr size_t BLK = 1024;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (na > 32768)
#endif
    {
      std::vector<double> A_loc(P * P, 0.0);
      std::vector<double> b_loc(P, 0.0);
      std::vector<double> wz_buf(BLK);
      std::vector<double> wx_buf(BLK);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t i0 = 0; i0 < na; i0 += BLK) {
        size_t len = std::min(BLK, na - i0);
        for (size_t k = 0; k < len; ++k) wz_buf[k] = W_irls[i0 + k] * z_tilde[i0 + k];
        for (size_t a = 0; a < P; ++a) {
          const double* xa = X_eff_ptrs[a] + i0;
          double sb = 0.0;
          for (size_t k = 0; k < len; ++k) {
            sb += xa[k] * wz_buf[k];
            wx_buf[k] = W_irls[i0 + k] * xa[k];
          }
          b_loc[a] += sb;
          for (size_t b = 0; b <= a; ++b) {
            const double* xb = X_eff_ptrs[b] + i0;
            double sa = 0.0;
            for (size_t k = 0; k < len; ++k) sa += wx_buf[k] * xb[k];
            A_loc[a + b * P] += sa;
          }
        }
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      {
        for (size_t a = 0; a < P; ++a) {
          b_rhs[a] += b_loc[a];
          for (size_t b = 0; b <= a; ++b) A[a + b * P] += A_loc[a + b * P];
        }
      }
    }
    for (size_t a = 0; a < P; ++a) {
      for (size_t b = 0; b < a; ++b) A[b + a * P] = A[a + b * P];
    }
  }

  if (K > 0 && P > 0) {
    double sum_wi = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sum_wi) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) sum_wi += W_irls[i];
    double inv_sw = (sum_wi > 0.0) ? (1.0 / sum_wi) : 0.0;
    for (size_t a = 0; a < P; ++a) {
      const double* xraw = X_ptrs[a];
      double m0 = x_mean_unw[a];
      double s1 = 0.0, s2 = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : s1, s2) num_threads(threads) if (na > 32768)
#endif
      for (size_t i = 0; i < na; ++i) {
        double d = xraw[i] - m0;
        double wd = W_irls[i] * d;
        s1 += wd;
        s2 += wd * d;
      }
      double orig_var = std::max(0.0, s2 - (s1 * s1) * inv_sw);
      double mx = m0 + s1 * inv_sw;
      double orig_ss = orig_var + sum_wi * mx * mx;
      if (orig_var <= 1e-24 * std::max(orig_ss, 1e-30) || A[a + a * P] <= collin_tol * std::max(orig_var, 1e-30)) {
        for (size_t b = 0; b < P; ++b) {
          A[a + b * P] = 0.0;
          A[b + a * P] = 0.0;
        }
        b_rhs[a] = 0.0;
      }
    }
  }

  solve_small_sym(static_cast<int>(P), A, b_rhs, delta_beta, XtWX_inv, kept_idx, collin_tol);
}

// Compute intercept-only null model intercept alpha0 when offset is non-zero
static double fit_null_intercept_with_offset(
    size_t na, GlmFamily fam,
    const double* y,
    const double* w,
    const double* offset,
    double sum_w, double sum_wy) {
  if (fam == GlmFamily::Gaussian) {
    double num = 0.0;
    for (size_t i = 0; i < na; ++i) num += (w ? w[i] : 1.0) * (y[i] - (offset ? offset[i] : 0.0));
    return (sum_w > 0.0) ? (num / sum_w) : 0.0;
  }
  if (fam == GlmFamily::Poisson) {
    double denom = 0.0;
    for (size_t i = 0; i < na; ++i) {
      double oi = offset ? offset[i] : 0.0;
      denom += (w ? w[i] : 1.0) * std::exp(std::min(std::max(oi, -35.0), 35.0));
    }
    return std::log(std::max(sum_wy, 1e-30) / std::max(denom, 1e-30));
  }
  // 1D damped Newton-Raphson for Binomial (logit / probit / cloglog) with offset
  double off_mean = 0.0;
  if (offset && sum_w > 0.0) {
    for (size_t i = 0; i < na; ++i) off_mean += (w ? w[i] : 1.0) * offset[i];
    off_mean /= sum_w;
  }
  double p0 = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;
  double alpha = binom_link_init(fam, p0) - off_mean;
  for (int it = 0; it < 40; ++it) {
    double grad = 0.0, hess = 0.0;
    for (size_t i = 0; i < na; ++i) {
      double wi = w ? w[i] : 1.0;
      double ei = alpha + (offset ? offset[i] : 0.0);
      double pi = 0.5, dmu = 0.25;
      if (fam == GlmFamily::Logit) {
        ei = std::min(std::max(ei, -30.0), 30.0);
        pi = 1.0 / (1.0 + std::exp(-ei));
        dmu = std::max(pi * (1.0 - pi), 1e-12);
      } else if (fam == GlmFamily::Probit) {
        ei = std::min(std::max(ei, -8.2), 8.2);
        pi = std::min(std::max(0.5 * std::erfc(-ei * 0.70710678118654752440), 1e-15), 1.0 - 1e-15);
        dmu = std::max(0.39894228040143267794 * std::exp(-0.5 * ei * ei), 1e-15);
      } else {
        ei = std::min(std::max(ei, -30.0), 3.6);
        double ex = std::exp(ei);
        double omp = std::exp(-ex);
        pi = std::min(std::max(1.0 - omp, 1e-15), 1.0 - 1e-15);
        dmu = std::max(omp * ex, 1e-15);
      }
      double v = std::max(pi * (1.0 - pi), 1e-15);
      grad += wi * dmu * (y[i] - pi) / v;
      hess += wi * (dmu * dmu) / v;
    }
    if (hess <= 1e-30) break;
    double step = std::min(std::max(grad / hess, -5.0), 5.0);
    alpha += step;
    if (std::abs(step) < 1e-12) break;
  }
  return alpha;
}

static SEXP dbreg_glm_hdfe_irls_impl(
    SEXP y_sexp, SEXP x_list, SEXP fe_list, SEXP w_sexp,
    SEXP offset_sexp, SEXP cl_sexp, SEXP family_sexp,
    SEXP vcov_sexp, SEXP tol_sexp, SEXP max_iter_sexp,
    SEXP threads_sexp, SEXP fixef_rm_sexp, SEXP control_sexp) {
  size_t n = static_cast<size_t>(Rf_xlength(y_sexp));
  size_t P = static_cast<size_t>(Rf_length(x_list));
  size_t K = static_cast<size_t>(Rf_length(fe_list));
  GlmFamily fam = static_cast<GlmFamily>(Rf_asInteger(family_sexp));
  VcovType vcov = static_cast<VcovType>(Rf_asInteger(vcov_sexp));
  double tol = Rf_asReal(tol_sexp);
  int max_iter = Rf_asInteger(max_iter_sexp);
  int threads = std::max(1, Rf_asInteger(threads_sexp));
  bool fixef_rm_perfect = Rf_asLogical(fixef_rm_sexp);
  bool has_offset = !Rf_isNull(offset_sexp);

  double score_tol = 1e-8;
  int step_max_halvings = 25;
  double collin_tol = 1e-10;
  double fe_tol = 1e-10;
  int fe_max_iter = 1000;
  bool has_intercept_or_fe = (K > 0);
  if (!Rf_isNull(control_sexp) && TYPEOF(control_sexp) == REALSXP && Rf_length(control_sexp) >= 5) {
    const double* cp = REAL(control_sexp);
    if (std::isfinite(cp[0]) && cp[0] > 0.0) score_tol = cp[0];
    if (std::isfinite(cp[1]) && cp[1] >= 0.0) step_max_halvings = static_cast<int>(cp[1]);
    if (std::isfinite(cp[2]) && cp[2] > 0.0) collin_tol = cp[2];
    if (std::isfinite(cp[3]) && cp[3] > 0.0) fe_tol = cp[3];
    if (std::isfinite(cp[4]) && cp[4] >= 1.0) fe_max_iter = static_cast<int>(cp[4]);
    if (Rf_length(control_sexp) >= 6 && std::isfinite(cp[5])) has_intercept_or_fe = (cp[5] != 0.0);
  }

  std::vector<double> y_fb, w_fb, off_fb;
  const double* y_in_ptr = sexp_double_ptr(y_sexp, n, y_fb, "Outcome column");

  // Response-domain validation
  const bool is_binomial = (fam == GlmFamily::Logit || fam == GlmFamily::Probit || fam == GlmFamily::Cloglog);
  if (fam == GlmFamily::Poisson) {
    for (size_t i = 0; i < n; ++i) {
      if (!std::isfinite(y_in_ptr[i]) || y_in_ptr[i] < 0.0) {
        throw std::runtime_error("[dbglm] Poisson outcome must be finite and non-negative (y >= 0).");
      }
    }
  } else if (is_binomial) {
    for (size_t i = 0; i < n; ++i) {
      if (!std::isfinite(y_in_ptr[i]) || y_in_ptr[i] < 0.0 || y_in_ptr[i] > 1.0) {
        throw std::runtime_error("[dbglm] Binomial outcome must be finite and lie in [0, 1].");
      }
    }
  }

  const double* w_in_ptr = Rf_isNull(w_sexp) ? nullptr : sexp_double_ptr(w_sexp, n, w_fb, "Weights column");
  const double* off_in_ptr = has_offset ? sexp_double_ptr(offset_sexp, n, off_fb, "Offset column") : nullptr;

  std::vector<std::vector<double>> X_fb(P);
  std::vector<const double*> X_in_ptrs(P);
  for (size_t j = 0; j < P; ++j) {
    X_in_ptrs[j] = sexp_double_ptr(VECTOR_ELT(x_list, static_cast<R_xlen_t>(j)), n, X_fb[j], "Regressor column");
  }

  std::vector<std::vector<int32_t>> raw_codes(K);
  std::vector<int32_t> raw_sizes(K);
  for (size_t k = 0; k < K; ++k) {
    raw_sizes[k] = encode_vector(VECTOR_ELT(fe_list, static_cast<R_xlen_t>(k)), raw_codes[k]);
  }

  std::vector<int32_t> raw_cl;
  if (!Rf_isNull(cl_sexp)) encode_vector(cl_sexp, raw_cl);

  std::vector<uint8_t> keep_row(n, 1);
  if (fixef_rm_perfect && K > 0 && (fam == GlmFamily::Poisson || is_binomial)) {
    cascade_1d_separation(n, K, is_binomial, y_in_ptr, w_in_ptr, raw_codes, raw_sizes, keep_row);
  }

  std::vector<size_t> active_idx;
  active_idx.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (keep_row[i] && (!w_in_ptr || w_in_ptr[i] > 0.0)) active_idx.push_back(i);
  }
  size_t na = active_idx.size();
  if (na == 0) throw std::runtime_error("No active observations remaining after filtering.");

  std::vector<double> y_buf, w_buf, off_buf, X_buf;
  std::vector<std::vector<int32_t>> codes_buf;
  std::vector<int32_t> sizes_buf, cl_buf;
  int32_t n_cl = 0;
  int32_t nested_df = 0;

  const double* y_ptr = y_in_ptr;
  const double* w_ptr = w_in_ptr;
  const double* off_ptr = off_in_ptr;
  std::vector<const double*> X_ptrs = X_in_ptrs;
  const std::vector<std::vector<int32_t>>* codes_ptr = &raw_codes;
  const std::vector<int32_t>* sizes_ptr = &raw_sizes;
  const int32_t* cl_ptr = raw_cl.empty() ? nullptr : raw_cl.data();

  if (na == n) {
    if (!raw_cl.empty()) {
      for (size_t i = 0; i < na; ++i) if (raw_cl[i] + 1 > n_cl) n_cl = raw_cl[i] + 1;
      nested_df = compute_nested_df(na, *codes_ptr, *sizes_ptr, raw_cl);
    }
  } else {
    compact_active_data(n, P, K, active_idx, y_in_ptr, w_in_ptr, off_in_ptr, X_in_ptrs,
                        raw_codes, raw_sizes, raw_cl,
                        y_buf, w_buf, off_buf, X_buf, codes_buf, sizes_buf, cl_buf, n_cl, nested_df);
    y_ptr = y_buf.data();
    w_ptr = w_buf.empty() ? nullptr : w_buf.data();
    off_ptr = off_buf.empty() ? nullptr : off_buf.data();
    for (size_t j = 0; j < P; ++j) X_ptrs[j] = X_buf.data() + j * na;
    codes_ptr = &codes_buf;
    sizes_ptr = &sizes_buf;
    cl_ptr = cl_buf.empty() ? nullptr : cl_buf.data();
  }

  double sum_w = 0.0, sum_wy = 0.0;
  for (size_t i = 0; i < na; ++i) {
    double wi = w_ptr ? w_ptr[i] : 1.0;
    sum_w += wi;
    sum_wy += wi * y_ptr[i];
  }
  double y_mean = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;

  std::vector<double> x_mean_unw;
  if (K > 0) compute_x_unw_means(na, P, X_ptrs, threads, x_mean_unw);

  std::vector<double> beta(P, 0.0);
  std::vector<double> eta, mu(na, 0.0);
  init_eta_warm_start(na, K, fam, y_ptr, w_ptr, off_ptr, *codes_ptr, *sizes_ptr, y_mean, sum_w,
                      X_ptrs, has_intercept_or_fe, beta, eta);

  auto eval_deviance_and_weights = [&](std::vector<double>& W_irls, std::vector<double>& z_resid) -> double {
    double dev = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : dev) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) {
      double ei = eta[i];
      double wi = w_ptr ? w_ptr[i] : 1.0;
      double yi = y_ptr[i];
      if (fam == GlmFamily::Poisson) {
        ei = std::min(std::max(ei, -35.0), 35.0);
        double mui = std::exp(ei);
        mu[i] = mui;
        W_irls[i] = std::max(wi * mui, 1e-30);
        z_resid[i] = (yi - mui) / std::max(mui, 1e-30);
        double term = (yi > 0.0) ? (yi * (std::log(yi) - ei)) : 0.0;
        dev += 2.0 * wi * (term - (yi - mui));
      } else if (fam == GlmFamily::Logit) {
        ei = std::min(std::max(ei, -30.0), 30.0);
        double pi = 1.0 / (1.0 + std::exp(-ei));
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-12);
        W_irls[i] = wi * v;
        z_resid[i] = (yi - pi) / v;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / std::max(pi, 1e-15))) : 0.0;
        double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / std::max(1.0 - pi, 1e-15))) : 0.0;
        dev += 2.0 * wi * (d1 + d2);
      } else if (fam == GlmFamily::Probit) {
        ei = std::min(std::max(ei, -8.2), 8.2);
        double pi = std::min(std::max(0.5 * std::erfc(-ei * 0.70710678118654752440), 1e-15), 1.0 - 1e-15);
        double phi = std::max(0.39894228040143267794 * std::exp(-0.5 * ei * ei), 1e-15);
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-15);
        W_irls[i] = std::max(wi * (phi * phi) / v, 1e-30);
        z_resid[i] = (yi - pi) / phi;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / pi)) : 0.0;
        double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / (1.0 - pi))) : 0.0;
        dev += 2.0 * wi * (d1 + d2);
      } else if (fam == GlmFamily::Cloglog) {
        ei = std::min(std::max(ei, -30.0), 3.6);
        double exp_e = std::exp(ei);
        double one_minus_p = std::exp(-exp_e);
        double pi = std::min(std::max(1.0 - one_minus_p, 1e-15), 1.0 - 1e-15);
        double dmu = std::max(one_minus_p * exp_e, 1e-15);
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-15);
        W_irls[i] = std::max(wi * (dmu * dmu) / v, 1e-30);
        z_resid[i] = (yi - pi) / dmu;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / pi)) : 0.0;
        double d2 = (yi == 0.0) ? exp_e : ((yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / (1.0 - pi))) : 0.0);
        dev += 2.0 * wi * (d1 + d2);
      } else {
        mu[i] = ei;
        W_irls[i] = wi;
        z_resid[i] = yi - ei;
        double r = yi - ei;
        dev += wi * r * r;
      }
    }
    return dev;
  };

  std::vector<double> W_irls(na, 1.0);
  std::vector<double> z_resid(na, 0.0);
  // When K == 0, Y_work only holds z_tilde (size na); X is read directly without memcpy
  std::vector<double> Y_work(na * (K > 0 ? (P + 1) : 1), 0.0);
  std::vector<double> eta_prev(na, 0.0);
  std::vector<double> delta_eta(na, 0.0);

  std::vector<double> A, b_rhs, delta_beta, XtWX_inv;
  std::vector<int> kept_idx;
  std::vector<std::vector<double>> h, inv_h;

  double dev_old = eval_deviance_and_weights(W_irls, z_resid);
  double rel_change = 1.0;
  bool converged = false;
  int outer_iters = 0;
  int sep_rounds = 0;

  bool x_tilde_ready = false;

  for (int it = 1; it <= max_iter; ++it) {
    outer_iters = it;
    double inner_tol = (K > 0) ? std::max(std::min(fe_tol, tol * 1e-3), std::min(1e-5, rel_change * rel_change)) : fe_tol;

    solve_wls_step(na, P, K, X_ptrs, x_mean_unw, W_irls, z_resid, *codes_ptr, *sizes_ptr, h, inv_h, Y_work,
                   x_tilde_ready, inner_tol, fe_max_iter, collin_tol, threads,
                   A, b_rhs, delta_beta, XtWX_inv, kept_idx);
    x_tilde_ready = (K > 0);

    double max_score = 0.0;
    for (int idx : kept_idx) {
      double sc = std::abs(b_rhs[static_cast<size_t>(idx)]);
      if (sc > max_score) max_score = sc;
    }

    std::copy(eta.begin(), eta.end(), eta_prev.begin());
    const double* z_tilde = Y_work.data();
    const double* X_eff_base = (K > 0) ? (Y_work.data() + na) : nullptr;
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) {
      double x_db = 0.0;
      if (X_eff_base) {
        for (size_t j = 0; j < P; ++j) x_db += X_eff_base[j * na + i] * delta_beta[j];
      } else {
        for (size_t j = 0; j < P; ++j) x_db += X_ptrs[j][i] * delta_beta[j];
      }
      delta_eta[i] = (z_resid[i] - z_tilde[i]) + x_db;
      eta[i] = eta_prev[i] + delta_eta[i];
    }

    double dev_new = eval_deviance_and_weights(W_irls, z_resid);
    int halvings = 0;
    while ((!std::isfinite(dev_new) || dev_new > dev_old + 1e-6 * (1.0 + std::abs(dev_old))) && halvings < step_max_halvings) {
      halvings++;
      double step = std::pow(0.5, halvings);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
      for (size_t i = 0; i < na; ++i) eta[i] = eta_prev[i] + step * delta_eta[i];
      for (size_t j = 0; j < P; ++j) delta_beta[j] *= 0.5;
      dev_new = eval_deviance_and_weights(W_irls, z_resid);
    }

    for (size_t j = 0; j < P; ++j) beta[j] += delta_beta[j];

    rel_change = std::abs(dev_new - dev_old) / (0.1 + std::abs(dev_new));
    double max_db = 0.0;
    for (size_t j = 0; j < P; ++j) {
      double rdb = std::abs(delta_beta[j]) / (1.0 + std::abs(beta[j]));
      if (rdb > max_db) max_db = rdb;
    }
    dev_old = dev_new;

    // Conservative divergence-based separation detection for high-order/joint separation
    if (fixef_rm_perfect && K > 0 && (fam == GlmFamily::Poisson || is_binomial) &&
        it >= 8 && sep_rounds < 15 && !(rel_change < tol && max_db < tol * 10.0)) {
      const double eta_lo = (fam == GlmFamily::Probit) ? -7.5 : -18.0;
      const double eta_hi = (fam == GlmFamily::Probit) ? 7.5 : ((fam == GlmFamily::Cloglog) ? 3.2 : 18.0);
      size_t n_sep_now = 0;
      for (size_t i = 0; i < na; ++i) {
        double de = eta[i] - eta_prev[i];
        bool sep = (y_ptr[i] <= 0.0 && eta[i] < eta_lo && de < -0.25) ||
                   (is_binomial && y_ptr[i] >= 1.0 && eta[i] > eta_hi && de > 0.25);
        if (sep) {
          keep_row[active_idx[i]] = 0;
          n_sep_now++;
        }
      }
      if (n_sep_now > 0) {
        cascade_1d_separation(n, K, is_binomial, y_in_ptr, w_in_ptr, raw_codes, raw_sizes, keep_row);
        std::vector<size_t> new_active_idx;
        new_active_idx.reserve(na);
        for (size_t i = 0; i < na; ++i) {
          size_t orig = active_idx[i];
          if (keep_row[orig] && (!w_in_ptr || w_in_ptr[orig] > 0.0)) new_active_idx.push_back(orig);
        }
        if (new_active_idx.empty()) {
          throw std::runtime_error("No active observations remaining after separation trimming.");
        }
        active_idx.swap(new_active_idx);
        na = active_idx.size();
        compact_active_data(n, P, K, active_idx, y_in_ptr, w_in_ptr, off_in_ptr, X_in_ptrs,
                            raw_codes, raw_sizes, raw_cl,
                            y_buf, w_buf, off_buf, X_buf, codes_buf, sizes_buf, cl_buf, n_cl, nested_df);
        y_ptr = y_buf.data();
        w_ptr = w_buf.empty() ? nullptr : w_buf.data();
        off_ptr = off_buf.empty() ? nullptr : off_buf.data();
        for (size_t j = 0; j < P; ++j) X_ptrs[j] = X_buf.data() + j * na;
        codes_ptr = &codes_buf;
        sizes_ptr = &sizes_buf;
        cl_ptr = cl_buf.empty() ? nullptr : cl_buf.data();
        mu.resize(na);
        W_irls.resize(na);
        z_resid.resize(na);
        Y_work.resize(na * (P + 1));
        eta_prev.resize(na);
        delta_eta.resize(na);

        sum_w = 0.0;
        sum_wy = 0.0;
        for (size_t i = 0; i < na; ++i) {
          double wi = w_ptr ? w_ptr[i] : 1.0;
          sum_w += wi;
          sum_wy += wi * y_ptr[i];
        }
        y_mean = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;
        compute_x_unw_means(na, P, X_ptrs, threads, x_mean_unw);
        // Reset beta and re-warm-start eta on the compacted sample so any
        // regressor that became collinear after trimming leaves zero stale bias.
        std::fill(beta.begin(), beta.end(), 0.0);
        init_eta_warm_start(na, K, fam, y_ptr, w_ptr, off_ptr, *codes_ptr, *sizes_ptr, y_mean, sum_w,
                            X_ptrs, has_intercept_or_fe, beta, eta);
        dev_old = eval_deviance_and_weights(W_irls, z_resid);
        rel_change = 1.0;
        x_tilde_ready = false;
        sep_rounds++;
        continue;
      }
    }

    bool conv_now = (rel_change < tol && max_db < tol * 10.0) ||
                    (K == 0 && !kept_idx.empty() && max_score <= score_tol && max_db < tol * 10.0);
    if (conv_now && (step_max_halvings == 0 || halvings < step_max_halvings)) {
      std::vector<double> db_final;
      solve_wls_step(na, P, K, X_ptrs, x_mean_unw, W_irls, z_resid, *codes_ptr, *sizes_ptr, h, inv_h, Y_work,
                     x_tilde_ready, std::min(fe_tol, tol * 1e-3), fe_max_iter, collin_tol, threads,
                     A, b_rhs, db_final, XtWX_inv, kept_idx);
      for (size_t j = 0; j < P; ++j) beta[j] += db_final[j];
      converged = true;
      break;
    }
  }

  size_t rank = kept_idx.size();
  SEXP beta_sexp = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(rank)));
  for (size_t j = 0; j < rank; ++j) REAL(beta_sexp)[j] = beta[kept_idx[j]];

  SEXP kept_sexp = PROTECT(Rf_allocVector(INTSXP, static_cast<R_xlen_t>(rank)));
  for (size_t j = 0; j < rank; ++j) INTEGER(kept_sexp)[j] = kept_idx[j] + 1;

  SEXP bread_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(rank), static_cast<int>(rank)));
  if (rank > 0) std::memcpy(REAL(bread_sexp), XtWX_inv.data(), rank * rank * sizeof(double));

  SEXP meat_sexp = R_NilValue;
  if (vcov == VcovType::HC1 || vcov == VcovType::Cluster) {
    meat_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(rank), static_cast<int>(rank)));
    std::vector<double> s_res(na);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) s_res[i] = W_irls[i] * z_resid[i];

    std::vector<const double*> meat_cols(rank);
    for (size_t j = 0; j < rank; ++j) {
      size_t col = static_cast<size_t>(kept_idx[j]);
      meat_cols[j] = (K > 0) ? (Y_work.data() + (col + 1) * na) : X_ptrs[col];
    }
    compute_sandwich_meat(
        na, rank, meat_cols.data(), s_res.data(),
        vcov == VcovType::Cluster, cl_ptr,
        static_cast<size_t>(n_cl), threads, REAL(meat_sexp));
  }

  SEXP levels_sexp = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K)));
  for (size_t k = 0; k < K; ++k) REAL(levels_sexp)[k] = static_cast<double>((*sizes_ptr)[k]);

  // Exact null deviance (including intercept + offset when has_offset && has_intercept_or_fe)
  double alpha0 = 0.0;
  if (has_intercept_or_fe && has_offset) {
    alpha0 = fit_null_intercept_with_offset(na, fam, y_ptr, w_ptr, off_ptr, sum_w, sum_wy);
  }
  double null_dev = 0.0;
  double loglik = 0.0;
  double sum_log_w = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : null_dev, loglik, sum_log_w) num_threads(threads) if (na > 32768)
#endif
  for (size_t i = 0; i < na; ++i) {
    double wi = w_ptr ? w_ptr[i] : 1.0;
    double yi = y_ptr[i];
    double oi = off_ptr ? off_ptr[i] : 0.0;
    if (fam == GlmFamily::Gaussian && wi > 0.0) sum_log_w += std::log(wi);
    if (fam == GlmFamily::Poisson) {
      double mui0 = has_intercept_or_fe
          ? (has_offset ? std::exp(std::min(std::max(alpha0 + oi, -35.0), 35.0)) : std::max(y_mean, 1e-30))
          : std::exp(std::min(std::max(oi, -35.0), 35.0));
      double term = (yi > 0.0) ? (yi * std::log(yi / mui0)) : 0.0;
      null_dev += 2.0 * wi * (term - (yi - mui0));
      double eta_i = std::min(std::max(eta[i], -35.0), 35.0);
      double mu_i = std::exp(eta_i);
      loglik += wi * (yi * eta_i - mu_i - std::lgamma(yi + 1.0));
    } else if (is_binomial) {
      double pi0;
      if (has_intercept_or_fe && !has_offset) {
        pi0 = std::min(std::max(y_mean, 1e-15), 1.0 - 1e-15);
      } else {
        double e0 = (has_intercept_or_fe ? alpha0 : 0.0) + oi;
        if (fam == GlmFamily::Logit) {
          e0 = std::min(std::max(e0, -30.0), 30.0);
          pi0 = 1.0 / (1.0 + std::exp(-e0));
        } else if (fam == GlmFamily::Probit) {
          e0 = std::min(std::max(e0, -8.2), 8.2);
          pi0 = 0.5 * std::erfc(-e0 * 0.70710678118654752440);
        } else {
          e0 = std::min(std::max(e0, -30.0), 3.6);
          pi0 = 1.0 - std::exp(-std::exp(e0));
        }
        pi0 = std::min(std::max(pi0, 1e-15), 1.0 - 1e-15);
      }
      double d1 = (yi > 0.0) ? (yi * std::log(yi / pi0)) : 0.0;
      double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / (1.0 - pi0))) : 0.0;
      null_dev += 2.0 * wi * (d1 + d2);
      double pi = std::min(std::max(mu[i], 1e-15), 1.0 - 1e-15);
      loglik += wi * (yi * std::log(pi) + (1.0 - yi) * std::log(1.0 - pi));
    } else {
      double mu0 = has_intercept_or_fe ? (has_offset ? (alpha0 + oi) : y_mean) : oi;
      double r = yi - mu0;
      null_dev += wi * r * r;
    }
  }
  if (fam == GlmFamily::Gaussian) {
    double n_eff = std::max(static_cast<double>(na), 1.0);
    double sigma2 = std::max(dev_old / n_eff, 1e-300);
    loglik = 0.5 * (sum_log_w - n_eff * (std::log(2.0 * 3.14159265358979323846) + 1.0 + std::log(sigma2)));
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 13));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 13));
  SET_STRING_ELT(names, 0, Rf_mkChar("coef"));
  SET_STRING_ELT(names, 1, Rf_mkChar("kept_idx"));
  SET_STRING_ELT(names, 2, Rf_mkChar("bread"));
  SET_STRING_ELT(names, 3, Rf_mkChar("meat"));
  SET_STRING_ELT(names, 4, Rf_mkChar("deviance"));
  SET_STRING_ELT(names, 5, Rf_mkChar("null_deviance"));
  SET_STRING_ELT(names, 6, Rf_mkChar("iterations"));
  SET_STRING_ELT(names, 7, Rf_mkChar("converged"));
  SET_STRING_ELT(names, 8, Rf_mkChar("n_fe_levels"));
  SET_STRING_ELT(names, 9, Rf_mkChar("n_clusters"));
  SET_STRING_ELT(names, 10, Rf_mkChar("nested_df"));
  SET_STRING_ELT(names, 11, Rf_mkChar("keep_row"));
  SET_STRING_ELT(names, 12, Rf_mkChar("loglik"));
  Rf_setAttrib(out, R_NamesSymbol, names);
  SET_VECTOR_ELT(out, 0, beta_sexp);
  SET_VECTOR_ELT(out, 1, kept_sexp);
  SET_VECTOR_ELT(out, 2, bread_sexp);
  SET_VECTOR_ELT(out, 3, meat_sexp);
  SET_VECTOR_ELT(out, 4, Rf_ScalarReal(dev_old));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(null_dev));
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(outer_iters));
  SET_VECTOR_ELT(out, 7, Rf_ScalarLogical(converged));
  SET_VECTOR_ELT(out, 8, levels_sexp);
  SET_VECTOR_ELT(out, 9, Rf_ScalarInteger(n_cl));
  SET_VECTOR_ELT(out, 10, Rf_ScalarInteger(nested_df));
  SEXP keep_sexp = PROTECT(Rf_allocVector(LGLSXP, static_cast<R_xlen_t>(n)));
  if (na == n && !fixef_rm_perfect) {
    for (size_t i = 0; i < n; ++i) LOGICAL(keep_sexp)[i] = TRUE;
  } else {
    for (size_t i = 0; i < n; ++i) LOGICAL(keep_sexp)[i] = (keep_row[i] && (!w_in_ptr || w_in_ptr[i] > 0.0)) ? TRUE : FALSE;
  }
  SET_VECTOR_ELT(out, 11, keep_sexp);
  SET_VECTOR_ELT(out, 12, Rf_ScalarReal(loglik));

  UNPROTECT((vcov == VcovType::HC1 || vcov == VcovType::Cluster) ? 8 : 7);
  return out;
}

}  // namespace
}  // namespace dbreg

extern "C" {

SEXP dbreg_glm_hdfe_irls_cpp(SEXP y_sexp, SEXP x_list, SEXP fe_list, SEXP w_sexp,
                             SEXP offset_sexp, SEXP cl_sexp, SEXP family_sexp,
                             SEXP vcov_sexp, SEXP tol_sexp, SEXP max_iter_sexp,
                             SEXP threads_sexp, SEXP fixef_rm_sexp, SEXP control_sexp) {
  char err_buf[512];
  err_buf[0] = '\0';
  try {
    return dbreg::dbreg_glm_hdfe_irls_impl(
        y_sexp, x_list, fe_list, w_sexp, offset_sexp, cl_sexp,
        family_sexp, vcov_sexp, tol_sexp, max_iter_sexp,
        threads_sexp, fixef_rm_sexp, control_sexp);
  } catch (const std::exception& e) {
    std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
  }
  Rf_error("%s", err_buf);
  return R_NilValue;
}

}  // extern "C"
