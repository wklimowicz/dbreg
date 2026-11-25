#include "dbreg_internal.h"
#include <unordered_map>

namespace dbreg {
namespace {

struct DenseCol {
  size_t col_idx = 0;
  const double* ptr = nullptr;
};

struct SparseFactorGroup {
  const double* val_ptr = nullptr;   // nullptr => indicator 1.0
  const int32_t* row_col = nullptr;  // length na, value in {-1} U [0, P-1]
};

struct DesignMatrix {
  size_t P = 0;
  std::vector<DenseCol> dense;
  std::vector<SparseFactorGroup> sparse;

  // Backing storage for non-REALSXP R columns and encoded row_col arrays
  std::vector<std::vector<double>> fb_vals;
  std::vector<std::vector<int32_t>> raw_row_cols;
  // Compacted storage when na < n
  std::vector<double> comp_dense_buf;
  std::vector<std::vector<double>> comp_sparse_vals;
  std::vector<std::vector<int32_t>> comp_sparse_cols;
  // Original raw pointers (preserved across multiple separation rounds)
  std::vector<DenseCol> raw_dense;
  std::vector<SparseFactorGroup> raw_sparse;

  static void encode_sparse_cat(SEXP cat_sexp, SEXP levels_sexp, size_t n,
                                int32_t col_offset, std::vector<int32_t>& out_col) {
    out_col.assign(n, -1);
    int32_t L = static_cast<int32_t>(Rf_length(levels_sexp));
    if (L == 0 || n == 0) return;

    if (Rf_isFactor(cat_sexp)) {
      SEXP fac_lvls = Rf_getAttrib(cat_sexp, R_LevelsSymbol);
      int32_t nf = static_cast<int32_t>(Rf_length(fac_lvls));
      std::unordered_map<SEXP, int32_t> lvl_map;
      lvl_map.reserve(static_cast<size_t>(L) * 2 + 1);
      for (int32_t l = 0; l < L; ++l) {
        lvl_map[STRING_ELT(levels_sexp, l)] = col_offset + l;
      }
      std::vector<int32_t> fac_to_col(static_cast<size_t>(nf), -1);
      for (int32_t f = 0; f < nf; ++f) {
        auto it = lvl_map.find(STRING_ELT(fac_lvls, f));
        if (it != lvl_map.end()) fac_to_col[static_cast<size_t>(f)] = it->second;
      }
      const int* p = INTEGER(cat_sexp);
      for (size_t i = 0; i < n; ++i) {
        int v = p[i];
        if (v != NA_INTEGER && v >= 1 && v <= nf) out_col[i] = fac_to_col[static_cast<size_t>(v - 1)];
      }
    } else if (TYPEOF(cat_sexp) == STRSXP) {
      std::unordered_map<SEXP, int32_t> lvl_map;
      lvl_map.reserve(static_cast<size_t>(L) * 2 + 1);
      for (int32_t l = 0; l < L; ++l) {
        lvl_map[STRING_ELT(levels_sexp, l)] = col_offset + l;
      }
      for (size_t i = 0; i < n; ++i) {
        SEXP s = STRING_ELT(cat_sexp, static_cast<R_xlen_t>(i));
        if (s != NA_STRING) {
          auto it = lvl_map.find(s);
          if (it != lvl_map.end()) out_col[i] = it->second;
        }
      }
    } else if (TYPEOF(cat_sexp) == INTSXP) {
      std::unordered_map<int, int32_t> lvl_map;
      lvl_map.reserve(static_cast<size_t>(L) * 2 + 1);
      for (int32_t l = 0; l < L; ++l) {
        const char* s = CHAR(STRING_ELT(levels_sexp, l));
        lvl_map[std::atoi(s)] = col_offset + l;
      }
      const int* p = INTEGER(cat_sexp);
      for (size_t i = 0; i < n; ++i) {
        if (p[i] != NA_INTEGER) {
          auto it = lvl_map.find(p[i]);
          if (it != lvl_map.end()) out_col[i] = it->second;
        }
      }
    } else if (TYPEOF(cat_sexp) == LGLSXP) {
      int32_t col_false = -1, col_true = -1;
      for (int32_t l = 0; l < L; ++l) {
        const char* s = CHAR(STRING_ELT(levels_sexp, l));
        if (std::strcmp(s, "TRUE") == 0) col_true = col_offset + l;
        else if (std::strcmp(s, "FALSE") == 0) col_false = col_offset + l;
      }
      const int* p = LOGICAL(cat_sexp);
      for (size_t i = 0; i < n; ++i) {
        if (p[i] == 1) out_col[i] = col_true;
        else if (p[i] == 0) out_col[i] = col_false;
      }
    } else {
      throw std::runtime_error("Unsupported categorical column type in sparse factor term.");
    }
  }

  void init_from_r(SEXP x_list, size_t n) {
    size_t n_elem = static_cast<size_t>(Rf_length(x_list));
    P = 0;
    fb_vals.reserve(n_elem);
    raw_row_cols.reserve(n_elem);
    for (size_t e = 0; e < n_elem; ++e) {
      SEXP el = VECTOR_ELT(x_list, static_cast<R_xlen_t>(e));
      if (TYPEOF(el) == VECSXP) {
        // Structured sparse factor term: list(val = ..., cat = ..., levels = ...)
        SEXP val_s = VECTOR_ELT(el, 0);
        SEXP cat_s = VECTOR_ELT(el, 1);
        SEXP lvl_s = VECTOR_ELT(el, 2);
        int32_t L = static_cast<int32_t>(Rf_length(lvl_s));
        const double* vp = nullptr;
        if (!Rf_isNull(val_s)) {
          fb_vals.emplace_back();
          vp = sexp_double_ptr(val_s, n, fb_vals.back(), "Interaction regressor column");
        }
        raw_row_cols.emplace_back();
        encode_sparse_cat(cat_s, lvl_s, n, static_cast<int32_t>(P), raw_row_cols.back());
        raw_sparse.push_back(SparseFactorGroup{vp, raw_row_cols.back().data()});
        P += static_cast<size_t>(L);
      } else {
        fb_vals.emplace_back();
        const double* xp = sexp_double_ptr(el, n, fb_vals.back(), "Regressor column");
        raw_dense.push_back(DenseCol{P, xp});
        P += 1;
      }
    }
    dense = raw_dense;
    sparse = raw_sparse;
  }

  void compact(const std::vector<size_t>& active_idx) {
    size_t na = active_idx.size();
    size_t nd = raw_dense.size();
    comp_dense_buf.resize(na * nd);
    dense.resize(nd);
    for (size_t d = 0; d < nd; ++d) {
      const double* src = raw_dense[d].ptr;
      double* dst = comp_dense_buf.data() + d * na;
      for (size_t i = 0; i < na; ++i) dst[i] = src[active_idx[i]];
      dense[d] = DenseCol{raw_dense[d].col_idx, dst};
    }
    size_t ns = raw_sparse.size();
    comp_sparse_vals.resize(ns);
    comp_sparse_cols.resize(ns);
    sparse.resize(ns);
    for (size_t s = 0; s < ns; ++s) {
      const double* vp = raw_sparse[s].val_ptr;
      const int32_t* cp = raw_sparse[s].row_col;
      comp_sparse_cols[s].resize(na);
      for (size_t i = 0; i < na; ++i) comp_sparse_cols[s][i] = cp[active_idx[i]];
      const double* new_vp = nullptr;
      if (vp) {
        comp_sparse_vals[s].resize(na);
        for (size_t i = 0; i < na; ++i) comp_sparse_vals[s][i] = vp[active_idx[i]];
        new_vp = comp_sparse_vals[s].data();
      }
      sparse[s] = SparseFactorGroup{new_vp, comp_sparse_cols[s].data()};
    }
  }

  size_t max_row_nnz() const { return dense.size() + sparse.size(); }

  void materialize_into(size_t na, double* dst_col_major) const {
    std::fill_n(dst_col_major, na * P, 0.0);
    for (const auto& dc : dense) {
      std::memcpy(dst_col_major + dc.col_idx * na, dc.ptr, na * sizeof(double));
    }
    for (const auto& sg : sparse) {
      if (sg.val_ptr) {
        for (size_t i = 0; i < na; ++i) {
          int32_t j = sg.row_col[i];
          if (j >= 0) dst_col_major[static_cast<size_t>(j) * na + i] = sg.val_ptr[i];
        }
      } else {
        for (size_t i = 0; i < na; ++i) {
          int32_t j = sg.row_col[i];
          if (j >= 0) dst_col_major[static_cast<size_t>(j) * na + i] = 1.0;
        }
      }
    }
  }
};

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
    size_t n, size_t K,
    const std::vector<size_t>& active_idx,
    const double* y_in,
    const double* w_prior,
    const double* off_in,
    DesignMatrix& dm,
    const std::vector<std::vector<int32_t>>& raw_codes,
    const std::vector<int32_t>& raw_sizes,
    const std::vector<int32_t>& raw_cl,
    std::vector<double>& y,
    std::vector<double>& w,
    std::vector<double>& offset,
    std::vector<std::vector<int32_t>>& codes,
    std::vector<int32_t>& sizes,
    std::vector<int32_t>& cl_codes,
    int32_t& n_cl,
    int32_t& nested_df) {
  size_t na = active_idx.size();
  y.resize(na);
  if (w_prior) w.resize(na); else w.clear();
  if (off_in) offset.resize(na); else offset.clear();
  for (size_t i = 0; i < na; ++i) {
    size_t src = active_idx[i];
    y[i] = y_in[src];
    if (w_prior) w[i] = w_prior[src];
    if (off_in) offset[i] = off_in[src];
  }
  dm.compact(active_idx);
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
    const DesignMatrix& dm,
    bool has_intercept_or_fe,
    std::vector<double>& beta,
    std::vector<double>& eta) {
  eta.assign(na, 0.0);
  const bool is_binomial = (fam == GlmFamily::Logit || fam == GlmFamily::Probit || fam == GlmFamily::Cloglog);
  if (K > 0 && (fam == GlmFamily::Poisson || is_binomial)) {
    // Warm-start on the largest-cardinality FE so group event rates start close to truth
    size_t init_k = 0;
    for (size_t k = 1; k < K; ++k) {
      if (sizes[k] > sizes[init_k]) init_k = k;
    }
    int32_t G0 = sizes[init_k];
    std::vector<double> g_wy(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w_off(static_cast<size_t>(G0), 0.0);
    const int32_t* c0 = codes[init_k].data();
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
  } else if (K == 0 && is_binomial && has_intercept_or_fe && !dm.dense.empty() && dm.dense[0].col_idx == 0 && !beta.empty()) {
    bool col0_is_int = true;
    const double* x0 = dm.dense[0].ptr;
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

// Precomputed FE partition for fast zero-Y_work Schur-identity IRLS when G_rest <= 512
struct SchurFeIndex {
  size_t big_k = 0;
  size_t G_big = 0;
  size_t G_rest = 0;
  size_t R = 0;
  std::vector<size_t> rest_k;
  std::vector<size_t> rest_off;
  std::vector<int32_t> head;
  std::vector<int32_t> obs_by_big;

  void build(size_t na, size_t K,
             const std::vector<std::vector<int32_t>>& codes,
             const std::vector<int32_t>& sizes) {
    big_k = 0;
    for (size_t k = 1; k < K; ++k) {
      if (sizes[k] > sizes[big_k]) big_k = k;
    }
    rest_k.clear();
    rest_off.clear();
    G_rest = 0;
    for (size_t k = 0; k < K; ++k) {
      if (k != big_k) {
        rest_k.push_back(k);
        rest_off.push_back(G_rest);
        G_rest += static_cast<size_t>(sizes[k]);
      }
    }
    G_big = static_cast<size_t>(sizes[big_k]);
    R = rest_k.size();
    head.assign(G_big + 1, 0);
    const int32_t* c_big = codes[big_k].data();
    for (size_t i = 0; i < na; ++i) head[c_big[i] + 1]++;
    for (size_t g = 0; g < G_big; ++g) head[g + 1] += head[g];
    std::vector<int32_t> cursor = head;
    obs_by_big.resize(na);
    for (size_t i = 0; i < na; ++i) obs_by_big[cursor[c_big[i]]++] = static_cast<int32_t>(i);
  }
};

// Exact zero-Y_work Schur-identity WLS step:
// Forms A = X'W(I - P_W)X, b = X'W(I - P_W)z in 1 parallel pass over G_big groups,
// solves the G_rest x G_rest Schur system via 1 Cholesky, and computes delta_eta in 1 pass.
static void solve_schur_wls_step(
    size_t na, const DesignMatrix& dm,
    const SchurFeIndex& sfe,
    const std::vector<double>& W_irls,
    const std::vector<double>& z_resid,
    const std::vector<std::vector<int32_t>>& codes,
    double collin_tol, int threads,
    std::vector<double>& A,
    std::vector<double>& b_rhs,
    std::vector<double>& delta_beta,
    std::vector<double>& XtWX_inv,
    std::vector<int>& kept_idx,
    std::vector<double>& U_rest_out,      // G_rest x P (column-major)
    std::vector<double>& delta_alpha_rest) {
  const size_t P = dm.P;
  const size_t G_big = sfe.G_big;
  const size_t G_rest = sfe.G_rest;
  const size_t R = sfe.R;
  const size_t max_q = dm.max_row_nnz();

  A.assign(P * P, 0.0);
  b_rhs.assign(P, 0.0);
  std::vector<double> S_mat(G_rest * G_rest, 0.0);
  std::vector<double> B_tilde(G_rest * P, 0.0);
  std::vector<double> r_z(G_rest, 0.0);
  std::vector<double> x_sum_w(P, 0.0);
  std::vector<double> x_sum_w2(P, 0.0);
  double sum_wi_tot = 0.0;

  std::vector<const int32_t*> rest_codes(R);
  for (size_t r = 0; r < R; ++r) rest_codes[r] = codes[sfe.rest_k[r]].data();

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (na > 16384)
#endif
  {
    std::vector<double> A_loc(P * P, 0.0);
    std::vector<double> b_loc(P, 0.0);
    std::vector<double> S_loc(G_rest * G_rest, 0.0);
    std::vector<double> B_loc(G_rest * P, 0.0);
    std::vector<double> rz_loc(G_rest, 0.0);
    std::vector<double> xsw_loc(P, 0.0);
    std::vector<double> xsw2_loc(P, 0.0);
    double sw_loc = 0.0;

    std::vector<double> bg_x(P, 0.0);
    std::vector<uint8_t> in_tx(P, 0);
    std::vector<size_t> touched_x;
    touched_x.reserve(P);

    std::vector<double> bg_r(G_rest, 0.0);
    std::vector<uint8_t> in_tr(G_rest, 0);
    std::vector<size_t> touched_r;
    touched_r.reserve(G_rest);

    std::vector<size_t> row_j(max_q);
    std::vector<double> row_v(max_q);
    std::vector<size_t> row_u(R);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
    for (size_t g = 0; g < G_big; ++g) {
      int32_t start = sfe.head[g];
      int32_t end = sfe.head[g + 1];
      if (end <= start) continue;

      double h_g = 0.0;
      double bg_z = 0.0;
      touched_x.clear();
      touched_r.clear();

      for (int32_t pos = start; pos < end; ++pos) {
        size_t i = static_cast<size_t>(sfe.obs_by_big[pos]);
        double wi = W_irls[i];
        double wz = wi * z_resid[i];
        h_g += wi;
        bg_z += wz;
        sw_loc += wi;

        size_t q = 0;
        for (const auto& dc : dm.dense) {
          row_j[q] = dc.col_idx;
          row_v[q] = dc.ptr[i];
          q++;
        }
        for (const auto& sg : dm.sparse) {
          int32_t j = sg.row_col[i];
          if (j >= 0) {
            row_j[q] = static_cast<size_t>(j);
            row_v[q] = sg.val_ptr ? sg.val_ptr[i] : 1.0;
            q++;
          }
        }

        for (size_t r = 0; r < R; ++r) {
          size_t u = sfe.rest_off[r] + static_cast<size_t>(rest_codes[r][i]);
          row_u[r] = u;
          if (!in_tr[u]) { in_tr[u] = 1; touched_r.push_back(u); }
          bg_r[u] += wi;
          rz_loc[u] += wz;
          S_loc[u + u * G_rest] += wi;
        }
        for (size_t r1 = 0; r1 < R; ++r1) {
          size_t u1 = row_u[r1];
          for (size_t r2 = r1 + 1; r2 < R; ++r2) {
            size_t u2 = row_u[r2];
            S_loc[u1 + u2 * G_rest] += wi;
            S_loc[u2 + u1 * G_rest] += wi;
          }
        }

        for (size_t a = 0; a < q; ++a) {
          size_t ja = row_j[a];
          double va = row_v[a];
          double wva = wi * va;
          b_loc[ja] += wz * va;
          xsw_loc[ja] += wva;
          xsw2_loc[ja] += wva * va;
          if (!in_tx[ja]) { in_tx[ja] = 1; touched_x.push_back(ja); }
          bg_x[ja] += wva;
          for (size_t b = 0; b <= a; ++b) {
            size_t jb = row_j[b];
            double prod = wva * row_v[b];
            if (ja >= jb) A_loc[ja + jb * P] += prod;
            else A_loc[jb + ja * P] += prod;
          }
          for (size_t r = 0; r < R; ++r) {
            B_loc[row_u[r] + ja * G_rest] += wva;
          }
        }
      }

      if (h_g > 0.0) {
        double ih = 1.0 / h_g;
        double ih_z = ih * bg_z;
        size_t ntx = touched_x.size();
        size_t ntr = touched_r.size();

        for (size_t a = 0; a < ntx; ++a) {
          size_t ja = touched_x[a];
          double bja = bg_x[ja];
          double ih_bja = ih * bja;
          b_loc[ja] -= ih_z * bja;
          for (size_t b = 0; b <= a; ++b) {
            size_t jb = touched_x[b];
            double prod = ih_bja * bg_x[jb];
            if (ja >= jb) A_loc[ja + jb * P] -= prod;
            else A_loc[jb + ja * P] -= prod;
          }
        }
        for (size_t a = 0; a < ntr; ++a) {
          size_t ua = touched_r[a];
          double bua = bg_r[ua];
          double ih_bua = ih * bua;
          rz_loc[ua] -= ih_z * bua;
          for (size_t b = 0; b < ntr; ++b) {
            size_t ub = touched_r[b];
            S_loc[ua + ub * G_rest] -= ih_bua * bg_r[ub];
          }
          for (size_t b = 0; b < ntx; ++b) {
            size_t jb = touched_x[b];
            B_loc[ua + jb * G_rest] -= ih_bua * bg_x[jb];
          }
        }
      }

      for (size_t ja : touched_x) { bg_x[ja] = 0.0; in_tx[ja] = 0; }
      for (size_t ua : touched_r) { bg_r[ua] = 0.0; in_tr[ua] = 0; }
    }

#ifdef _OPENMP
#pragma omp critical
#endif
    {
      sum_wi_tot += sw_loc;
      for (size_t a = 0; a < P; ++a) {
        b_rhs[a] += b_loc[a];
        x_sum_w[a] += xsw_loc[a];
        x_sum_w2[a] += xsw2_loc[a];
        for (size_t b = 0; b <= a; ++b) A[a + b * P] += A_loc[a + b * P];
      }
      for (size_t k = 0; k < G_rest * G_rest; ++k) S_mat[k] += S_loc[k];
      for (size_t k = 0; k < G_rest * P; ++k) B_tilde[k] += B_loc[k];
      for (size_t u = 0; u < G_rest; ++u) r_z[u] += rz_loc[u];
    }
  }

  for (size_t a = 0; a < P; ++a) {
    for (size_t b = 0; b < a; ++b) A[b + a * P] = A[a + b * P];
  }

  U_rest_out.assign(G_rest * P, 0.0);
  std::vector<double> u_z(G_rest, 0.0);
  if (G_rest > 0) {
    PsdChol schur_chol;
    schur_chol.factor(static_cast<int>(G_rest), S_mat.data(), 1e-12);
    schur_chol.solve(r_z.data(), u_z.data());
    for (size_t j = 0; j < P; ++j) {
      schur_chol.solve(B_tilde.data() + j * G_rest, U_rest_out.data() + j * G_rest);
    }
    for (size_t a = 0; a < P; ++a) {
      const double* ba = B_tilde.data() + a * G_rest;
      double sb = 0.0;
      for (size_t u = 0; u < G_rest; ++u) sb += ba[u] * u_z[u];
      b_rhs[a] -= sb;
      for (size_t b = 0; b <= a; ++b) {
        const double* ub = U_rest_out.data() + b * G_rest;
        double sa = 0.0;
        for (size_t u = 0; u < G_rest; ++u) sa += ba[u] * ub[u];
        A[a + b * P] -= sa;
        A[b + a * P] = A[a + b * P];
      }
    }
  }

  // Collinearity guard using weighted variance of each X column
  double inv_sw = (sum_wi_tot > 0.0) ? (1.0 / sum_wi_tot) : 0.0;
  for (size_t a = 0; a < P; ++a) {
    double mx = x_sum_w[a] * inv_sw;
    double orig_var = std::max(0.0, x_sum_w2[a] - sum_wi_tot * mx * mx);
    double orig_ss = x_sum_w2[a];
    if (orig_var <= 1e-24 * std::max(orig_ss, 1e-30) || A[a + a * P] <= collin_tol * std::max(orig_var, 1e-30)) {
      for (size_t b = 0; b < P; ++b) {
        A[a + b * P] = 0.0;
        A[b + a * P] = 0.0;
      }
      b_rhs[a] = 0.0;
    }
  }

  solve_small_sym(static_cast<int>(P), A, b_rhs, delta_beta, XtWX_inv, kept_idx, collin_tol);

  delta_alpha_rest.assign(G_rest, 0.0);
  if (G_rest > 0) {
    for (size_t u = 0; u < G_rest; ++u) {
      double s = u_z[u];
      for (size_t j = 0; j < P; ++j) s -= U_rest_out[u + j * G_rest] * delta_beta[j];
      delta_alpha_rest[u] = s;
    }
  }
}

static void compute_schur_delta_eta(
    size_t na, const DesignMatrix& dm,
    const SchurFeIndex& sfe,
    const std::vector<double>& W_irls,
    const std::vector<double>& z_resid,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<double>& delta_beta,
    const std::vector<double>& delta_alpha_rest,
    int threads,
    std::vector<double>& delta_eta) {
  const size_t G_big = sfe.G_big;
  const size_t R = sfe.R;
  std::vector<const int32_t*> rest_codes(R);
  for (size_t r = 0; r < R; ++r) rest_codes[r] = codes[sfe.rest_k[r]].data();

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 64) num_threads(threads) if (na > 16384)
#endif
  for (size_t g = 0; g < G_big; ++g) {
    int32_t start = sfe.head[g];
    int32_t end = sfe.head[g + 1];
    if (end <= start) continue;
    double h_g = 0.0, num_g = 0.0;
    for (int32_t pos = start; pos < end; ++pos) {
      size_t i = static_cast<size_t>(sfe.obs_by_big[pos]);
      double x_db = 0.0;
      for (const auto& dc : dm.dense) x_db += dc.ptr[i] * delta_beta[dc.col_idx];
      for (const auto& sg : dm.sparse) {
        int32_t j = sg.row_col[i];
        if (j >= 0) x_db += (sg.val_ptr ? sg.val_ptr[i] : 1.0) * delta_beta[static_cast<size_t>(j)];
      }
      double ar = 0.0;
      for (size_t r = 0; r < R; ++r) ar += delta_alpha_rest[sfe.rest_off[r] + static_cast<size_t>(rest_codes[r][i])];
      double wi = W_irls[i];
      h_g += wi;
      num_g += wi * (z_resid[i] - x_db - ar);
      delta_eta[i] = x_db + ar;
    }
    double da_big = (h_g > 0.0) ? (num_g / h_g) : 0.0;
    for (int32_t pos = start; pos < end; ++pos) {
      delta_eta[static_cast<size_t>(sfe.obs_by_big[pos])] += da_big;
    }
  }
}

// Zero-Y_work sandwich meat for Schur-identity path (both HC1 and Cluster)
static void compute_schur_sandwich_meat(
    size_t na, const DesignMatrix& dm,
    const SchurFeIndex& sfe,
    const std::vector<double>& W_irls,
    const std::vector<double>& s_res,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int>& kept_idx,
    const std::vector<double>& U_rest,  // G_rest x P
    bool is_cluster,
    const int32_t* cl_ptr,
    size_t n_cl,
    int threads,
    double* meat_out) {
  const size_t rank = kept_idx.size();
  std::fill_n(meat_out, rank * rank, 0.0);
  if (rank == 0 || na == 0) return;

  const size_t G_big = sfe.G_big;
  const size_t G_rest = sfe.G_rest;
  const size_t R = sfe.R;
  std::vector<const int32_t*> rest_codes(R);
  for (size_t r = 0; r < R; ++r) rest_codes[r] = codes[sfe.rest_k[r]].data();

  // Map original col_idx -> kept position [0..rank-1], or -1 if dropped
  std::vector<int> col_to_kept(dm.P, -1);
  for (size_t a = 0; a < rank; ++a) col_to_kept[static_cast<size_t>(kept_idx[a])] = static_cast<int>(a);

  // Compact U_rest to row-major U_kept[u * rank + a] for L1-friendly inner loops
  std::vector<double> U_kept(G_rest * rank, 0.0);
  for (size_t u = 0; u < G_rest; ++u) {
    for (size_t a = 0; a < rank; ++a) {
      U_kept[u * rank + a] = U_rest[u + static_cast<size_t>(kept_idx[a]) * G_rest];
    }
  }

  std::vector<double> cl_scores(is_cluster ? (n_cl * rank) : 0, 0.0);

#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (na > 16384)
#endif
  {
    std::vector<double> m_loc(is_cluster ? 0 : (rank * rank), 0.0);
    std::vector<double> sc_loc(is_cluster ? (n_cl * rank) : 0, 0.0);
    std::vector<double> gamma_big(rank, 0.0);
    std::vector<double> x_til(rank, 0.0);
    std::vector<double> bg_r(G_rest, 0.0);
    std::vector<uint8_t> in_tr(G_rest, 0);
    std::vector<size_t> touched_r;
    touched_r.reserve(G_rest);

#ifdef _OPENMP
#pragma omp for schedule(dynamic, 64)
#endif
    for (size_t g = 0; g < G_big; ++g) {
      int32_t start = sfe.head[g];
      int32_t end = sfe.head[g + 1];
      if (end <= start) continue;

      double h_g = 0.0;
      std::fill(gamma_big.begin(), gamma_big.end(), 0.0);
      touched_r.clear();

      for (int32_t pos = start; pos < end; ++pos) {
        size_t i = static_cast<size_t>(sfe.obs_by_big[pos]);
        double wi = W_irls[i];
        h_g += wi;
        for (const auto& dc : dm.dense) {
          int a = col_to_kept[dc.col_idx];
          if (a >= 0) gamma_big[static_cast<size_t>(a)] += wi * dc.ptr[i];
        }
        for (const auto& sg : dm.sparse) {
          int32_t j = sg.row_col[i];
          if (j >= 0) {
            int a = col_to_kept[static_cast<size_t>(j)];
            if (a >= 0) gamma_big[static_cast<size_t>(a)] += wi * (sg.val_ptr ? sg.val_ptr[i] : 1.0);
          }
        }
        for (size_t r = 0; r < R; ++r) {
          size_t u = sfe.rest_off[r] + static_cast<size_t>(rest_codes[r][i]);
          if (!in_tr[u]) { in_tr[u] = 1; touched_r.push_back(u); }
          bg_r[u] += wi;
        }
      }
      if (h_g > 0.0) {
        for (size_t u : touched_r) {
          double bu = bg_r[u];
          const double* uu = U_kept.data() + u * rank;
          for (size_t a = 0; a < rank; ++a) gamma_big[a] -= bu * uu[a];
          bg_r[u] = 0.0;
          in_tr[u] = 0;
        }
        double ih = 1.0 / h_g;
        for (size_t a = 0; a < rank; ++a) gamma_big[a] *= ih;
      } else {
        for (size_t u : touched_r) { bg_r[u] = 0.0; in_tr[u] = 0; }
      }

      for (int32_t pos = start; pos < end; ++pos) {
        size_t i = static_cast<size_t>(sfe.obs_by_big[pos]);
        double sr = s_res[i];
        for (size_t a = 0; a < rank; ++a) x_til[a] = -gamma_big[a];
        for (size_t r = 0; r < R; ++r) {
          size_t u = sfe.rest_off[r] + static_cast<size_t>(rest_codes[r][i]);
          const double* uu = U_kept.data() + u * rank;
          for (size_t a = 0; a < rank; ++a) x_til[a] -= uu[a];
        }
        for (const auto& dc : dm.dense) {
          int a = col_to_kept[dc.col_idx];
          if (a >= 0) x_til[static_cast<size_t>(a)] += dc.ptr[i];
        }
        for (const auto& sg : dm.sparse) {
          int32_t j = sg.row_col[i];
          if (j >= 0) {
            int a = col_to_kept[static_cast<size_t>(j)];
            if (a >= 0) x_til[static_cast<size_t>(a)] += (sg.val_ptr ? sg.val_ptr[i] : 1.0);
          }
        }
        if (is_cluster) {
          double* sc_row = sc_loc.data() + static_cast<size_t>(cl_ptr[i]) * rank;
          for (size_t a = 0; a < rank; ++a) sc_row[a] += sr * x_til[a];
        } else {
          double sr2 = sr * sr;
          for (size_t a = 0; a < rank; ++a) {
            double s2a = sr2 * x_til[a];
            for (size_t b = 0; b <= a; ++b) m_loc[a + b * rank] += s2a * x_til[b];
          }
        }
      }
    }

#ifdef _OPENMP
#pragma omp critical
#endif
    {
      if (is_cluster) {
        for (size_t k = 0; k < n_cl * rank; ++k) cl_scores[k] += sc_loc[k];
      } else {
        for (size_t a = 0; a < rank; ++a) {
          for (size_t b = 0; b <= a; ++b) meat_out[a + b * rank] += m_loc[a + b * rank];
        }
      }
    }
  }

  if (is_cluster) {
    for (size_t c = 0; c < n_cl; ++c) {
      const double* sc = cl_scores.data() + c * rank;
      for (size_t a = 0; a < rank; ++a) {
        double sa = sc[a];
        for (size_t b = 0; b <= a; ++b) meat_out[a + b * rank] += sa * sc[b];
      }
    }
  }
  for (size_t a = 0; a < rank; ++a) {
    for (size_t b = 0; b < a; ++b) meat_out[b + a * rank] = meat_out[a + b * rank];
  }
}

static void compute_x_unw_means(
    size_t na, const DesignMatrix& dm, int threads,
    std::vector<double>& x_mean_unw) {
  x_mean_unw.assign(dm.P, 0.0);
  if (na == 0 || dm.P == 0) return;
  double inv_na = 1.0 / static_cast<double>(na);
  for (const auto& dc : dm.dense) {
    const double* xa = dc.ptr;
    double s = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : s) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) s += xa[i];
    x_mean_unw[dc.col_idx] = s * inv_na;
  }
  for (const auto& sg : dm.sparse) {
    for (size_t i = 0; i < na; ++i) {
      int32_t j = sg.row_col[i];
      if (j >= 0) x_mean_unw[static_cast<size_t>(j)] += sg.val_ptr ? sg.val_ptr[i] : 1.0;
    }
  }
  for (const auto& sg : dm.sparse) {
    (void)sg;
  }
  if (!dm.sparse.empty()) {
    std::vector<uint8_t> is_dense(dm.P, 0);
    for (const auto& dc : dm.dense) is_dense[dc.col_idx] = 1;
    for (size_t j = 0; j < dm.P; ++j) if (!is_dense[j]) x_mean_unw[j] *= inv_na;
  }
}

static void solve_wls_step(
    size_t na, size_t K,
    const DesignMatrix& dm,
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
  const size_t P = dm.P;
  std::memcpy(Y_work.data(), z_resid.data(), na * sizeof(double));
  const double* z_tilde = Y_work.data();
  A.assign(P * P, 0.0);
  b_rhs.assign(P, 0.0);

  if (K > 0) {
    if (P > 0 && !warm_x_tilde) {
      dm.materialize_into(na, Y_work.data() + na);
    }
    build_inv_weights(na, codes, sizes, W_irls.data(), h, inv_h);
    int inner_it = 0;
    demean_matrix_inplace(na, P + 1, K, Y_work.data(), W_irls.data(), codes, sizes, h, inv_h,
                          inner_tol, fe_max_iter, threads, inner_it);

    if (P > 0 && na > 0) {
      constexpr size_t BLK = 1024;
      const double* X_eff = Y_work.data() + na;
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
            const double* xa = X_eff + a * na + i0;
            double sb = 0.0;
            for (size_t k = 0; k < len; ++k) {
              sb += xa[k] * wz_buf[k];
              wx_buf[k] = W_irls[i0 + k] * xa[k];
            }
            b_loc[a] += sb;
            for (size_t b = 0; b <= a; ++b) {
              const double* xb = X_eff + b * na + i0;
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

    if (P > 0) {
      double sum_wi = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sum_wi) num_threads(threads) if (na > 32768)
#endif
      for (size_t i = 0; i < na; ++i) sum_wi += W_irls[i];
      double inv_sw = (sum_wi > 0.0) ? (1.0 / sum_wi) : 0.0;

      std::vector<double> s1_all(P, 0.0), s2_all(P, 0.0);
      for (const auto& dc : dm.dense) {
        const double* xraw = dc.ptr;
        double m0 = x_mean_unw[dc.col_idx];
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
        s1_all[dc.col_idx] = s1;
        s2_all[dc.col_idx] = s2;
      }
      if (!dm.sparse.empty()) {
        for (const auto& sg : dm.sparse) {
          for (size_t i = 0; i < na; ++i) {
            int32_t j = sg.row_col[i];
            if (j >= 0) {
              double xv = sg.val_ptr ? sg.val_ptr[i] : 1.0;
              double wv = W_irls[i] * xv;
              s1_all[static_cast<size_t>(j)] += wv;
              s2_all[static_cast<size_t>(j)] += wv * xv;
            }
          }
        }
      }
      std::vector<uint8_t> is_dense(P, 0);
      for (const auto& dc : dm.dense) is_dense[dc.col_idx] = 1;
      for (size_t a = 0; a < P; ++a) {
        double orig_var, orig_ss;
        if (is_dense[a]) {
          orig_var = std::max(0.0, s2_all[a] - (s1_all[a] * s1_all[a]) * inv_sw);
          double mx = x_mean_unw[a] + s1_all[a] * inv_sw;
          orig_ss = orig_var + sum_wi * mx * mx;
        } else {
          double mx = s1_all[a] * inv_sw;
          orig_var = std::max(0.0, s2_all[a] - sum_wi * mx * mx);
          orig_ss = s2_all[a];
        }
        if (orig_var <= 1e-24 * std::max(orig_ss, 1e-30) || A[a + a * P] <= collin_tol * std::max(orig_var, 1e-30)) {
          for (size_t b = 0; b < P; ++b) {
            A[a + b * P] = 0.0;
            A[b + a * P] = 0.0;
          }
          b_rhs[a] = 0.0;
        }
      }
    }
  } else if (P > 0 && na > 0) {
    // K == 0: accumulate directly from DesignMatrix (supports sparse + dense with 0 copies!)
    size_t max_q = dm.max_row_nnz();
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (na > 32768)
#endif
    {
      std::vector<double> A_loc(P * P, 0.0);
      std::vector<double> b_loc(P, 0.0);
      std::vector<size_t> row_j(max_q);
      std::vector<double> row_v(max_q);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t i = 0; i < na; ++i) {
        double wi = W_irls[i];
        double wz = wi * z_tilde[i];
        size_t q = 0;
        for (const auto& dc : dm.dense) {
          row_j[q] = dc.col_idx;
          row_v[q] = dc.ptr[i];
          q++;
        }
        for (const auto& sg : dm.sparse) {
          int32_t j = sg.row_col[i];
          if (j >= 0) {
            row_j[q] = static_cast<size_t>(j);
            row_v[q] = sg.val_ptr ? sg.val_ptr[i] : 1.0;
            q++;
          }
        }
        for (size_t a = 0; a < q; ++a) {
          size_t ja = row_j[a];
          double va = row_v[a];
          double wva = wi * va;
          b_loc[ja] += wz * va;
          for (size_t b = 0; b <= a; ++b) {
            size_t jb = row_j[b];
            double prod = wva * row_v[b];
            if (ja >= jb) A_loc[ja + jb * P] += prod;
            else A_loc[jb + ja * P] += prod;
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

  DesignMatrix dm;
  dm.init_from_r(x_list, n);
  const size_t P = dm.P;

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

  std::vector<double> y_buf, w_buf, off_buf;
  std::vector<std::vector<int32_t>> codes_buf;
  std::vector<int32_t> sizes_buf, cl_buf;
  int32_t n_cl = 0;
  int32_t nested_df = 0;

  const double* y_ptr = y_in_ptr;
  const double* w_ptr = w_in_ptr;
  const double* off_ptr = off_in_ptr;
  const std::vector<std::vector<int32_t>>* codes_ptr = &raw_codes;
  const std::vector<int32_t>* sizes_ptr = &raw_sizes;
  const int32_t* cl_ptr = raw_cl.empty() ? nullptr : raw_cl.data();

  if (na == n) {
    if (!raw_cl.empty()) {
      for (size_t i = 0; i < na; ++i) if (raw_cl[i] + 1 > n_cl) n_cl = raw_cl[i] + 1;
      nested_df = compute_nested_df(na, *codes_ptr, *sizes_ptr, raw_cl);
    }
  } else {
    compact_active_data(n, K, active_idx, y_in_ptr, w_in_ptr, off_in_ptr, dm,
                        raw_codes, raw_sizes, raw_cl,
                        y_buf, w_buf, off_buf, codes_buf, sizes_buf, cl_buf, n_cl, nested_df);
    y_ptr = y_buf.data();
    w_ptr = w_buf.empty() ? nullptr : w_buf.data();
    off_ptr = off_buf.empty() ? nullptr : off_buf.data();
    codes_ptr = &codes_buf;
    sizes_ptr = &sizes_buf;
    cl_ptr = cl_buf.empty() ? nullptr : cl_buf.data();
  }

  auto check_use_schur_fast = [&](const std::vector<int32_t>& sz) -> bool {
    if (K == 0 || P > 512) return false;
    size_t bk = 0;
    for (size_t k = 1; k < K; ++k) if (sz[k] > sz[bk]) bk = k;
    size_t gr = 0;
    for (size_t k = 0; k < K; ++k) if (k != bk) gr += static_cast<size_t>(sz[k]);
    return gr <= 512;
  };

  bool use_schur_fast = check_use_schur_fast(*sizes_ptr);
  SchurFeIndex sfe;
  if (use_schur_fast) sfe.build(na, K, *codes_ptr, *sizes_ptr);

  double sum_w = 0.0, sum_wy = 0.0;
  for (size_t i = 0; i < na; ++i) {
    double wi = w_ptr ? w_ptr[i] : 1.0;
    sum_w += wi;
    sum_wy += wi * y_ptr[i];
  }
  double y_mean = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;

  std::vector<double> x_mean_unw;
  if (K > 0 && !use_schur_fast) compute_x_unw_means(na, dm, threads, x_mean_unw);

  std::vector<double> beta(P, 0.0);
  std::vector<double> eta, mu(na, 0.0);
  init_eta_warm_start(na, K, fam, y_ptr, w_ptr, off_ptr, *codes_ptr, *sizes_ptr, y_mean, sum_w,
                      dm, has_intercept_or_fe, beta, eta);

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
  // Zero Y_work when use_schur_fast! Only allocate Y_work for K==0 (size na) or large G_rest (na*(P+1)).
  std::vector<double> Y_work(use_schur_fast ? 0 : (na * (K > 0 ? (P + 1) : 1)), 0.0);
  std::vector<double> eta_prev(na, 0.0);
  std::vector<double> delta_eta(na, 0.0);

  std::vector<double> A, b_rhs, delta_beta, XtWX_inv, U_rest, delta_alpha_rest;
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
    if (use_schur_fast) {
      solve_schur_wls_step(na, dm, sfe, W_irls, z_resid, *codes_ptr, collin_tol, threads,
                           A, b_rhs, delta_beta, XtWX_inv, kept_idx, U_rest, delta_alpha_rest);
    } else {
      double inner_tol = (K > 0) ? std::max(std::min(fe_tol, tol * 1e-3), std::min(1e-5, rel_change * rel_change)) : fe_tol;
      solve_wls_step(na, K, dm, x_mean_unw, W_irls, z_resid, *codes_ptr, *sizes_ptr, h, inv_h, Y_work,
                     x_tilde_ready, inner_tol, fe_max_iter, collin_tol, threads,
                     A, b_rhs, delta_beta, XtWX_inv, kept_idx);
      x_tilde_ready = (K > 0);
    }

    double max_score = 0.0;
    for (int idx : kept_idx) {
      double sc = std::abs(b_rhs[static_cast<size_t>(idx)]);
      if (sc > max_score) max_score = sc;
    }

    std::copy(eta.begin(), eta.end(), eta_prev.begin());
    if (use_schur_fast) {
      compute_schur_delta_eta(na, dm, sfe, W_irls, z_resid, *codes_ptr, delta_beta, delta_alpha_rest, threads, delta_eta);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
      for (size_t i = 0; i < na; ++i) eta[i] = eta_prev[i] + delta_eta[i];
    } else {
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
          for (const auto& dc : dm.dense) x_db += dc.ptr[i] * delta_beta[dc.col_idx];
          for (const auto& sg : dm.sparse) {
            int32_t j = sg.row_col[i];
            if (j >= 0) x_db += (sg.val_ptr ? sg.val_ptr[i] : 1.0) * delta_beta[static_cast<size_t>(j)];
          }
        }
        delta_eta[i] = (z_resid[i] - z_tilde[i]) + x_db;
        eta[i] = eta_prev[i] + delta_eta[i];
      }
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
        it >= 8 && sep_rounds < 15 && !(rel_change < tol && max_db < tol * 10.0 && halvings == 0)) {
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
        compact_active_data(n, K, active_idx, y_in_ptr, w_in_ptr, off_in_ptr, dm,
                            raw_codes, raw_sizes, raw_cl,
                            y_buf, w_buf, off_buf, codes_buf, sizes_buf, cl_buf, n_cl, nested_df);
        y_ptr = y_buf.data();
        w_ptr = w_buf.empty() ? nullptr : w_buf.data();
        off_ptr = off_buf.empty() ? nullptr : off_buf.data();
        codes_ptr = &codes_buf;
        sizes_ptr = &sizes_buf;
        cl_ptr = cl_buf.empty() ? nullptr : cl_buf.data();
        use_schur_fast = check_use_schur_fast(*sizes_ptr);
        if (use_schur_fast) {
          sfe.build(na, K, *codes_ptr, *sizes_ptr);
          Y_work.clear();
        } else {
          Y_work.resize(na * (P + 1));
          compute_x_unw_means(na, dm, threads, x_mean_unw);
        }
        mu.resize(na);
        W_irls.resize(na);
        z_resid.resize(na);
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
        std::fill(beta.begin(), beta.end(), 0.0);
        init_eta_warm_start(na, K, fam, y_ptr, w_ptr, off_ptr, *codes_ptr, *sizes_ptr, y_mean, sum_w,
                            dm, has_intercept_or_fe, beta, eta);
        dev_old = eval_deviance_and_weights(W_irls, z_resid);
        rel_change = 1.0;
        x_tilde_ready = false;
        sep_rounds++;
        continue;
      }
    }

    bool conv_now = (halvings == 0 && rel_change < tol && max_db < tol * 10.0) ||
                    (K == 0 && !kept_idx.empty() && max_score <= score_tol && max_db < tol * 10.0);
    if (conv_now && (step_max_halvings == 0 || halvings < step_max_halvings)) {
      std::vector<double> db_final;
      if (use_schur_fast) {
        solve_schur_wls_step(na, dm, sfe, W_irls, z_resid, *codes_ptr, collin_tol, threads,
                             A, b_rhs, db_final, XtWX_inv, kept_idx, U_rest, delta_alpha_rest);
      } else {
        solve_wls_step(na, K, dm, x_mean_unw, W_irls, z_resid, *codes_ptr, *sizes_ptr, h, inv_h, Y_work,
                       x_tilde_ready, std::min(fe_tol, tol * 1e-3), fe_max_iter, collin_tol, threads,
                       A, b_rhs, db_final, XtWX_inv, kept_idx);
      }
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

    if (use_schur_fast) {
      compute_schur_sandwich_meat(
          na, dm, sfe, W_irls, s_res, *codes_ptr, kept_idx, U_rest,
          vcov == VcovType::Cluster, cl_ptr, static_cast<size_t>(n_cl), threads, REAL(meat_sexp));
    } else {
      std::vector<double> x_mat_k0;
      std::vector<const double*> meat_cols(rank);
      if (K > 0) {
        for (size_t j = 0; j < rank; ++j) {
          meat_cols[j] = Y_work.data() + (static_cast<size_t>(kept_idx[j]) + 1) * na;
        }
      } else if (dm.sparse.empty()) {
        for (size_t j = 0; j < rank; ++j) {
          meat_cols[j] = dm.dense[static_cast<size_t>(kept_idx[j])].ptr;
        }
      } else {
        x_mat_k0.resize(na * P);
        dm.materialize_into(na, x_mat_k0.data());
        for (size_t j = 0; j < rank; ++j) {
          meat_cols[j] = x_mat_k0.data() + static_cast<size_t>(kept_idx[j]) * na;
        }
      }
      compute_sandwich_meat(
          na, rank, meat_cols.data(), s_res.data(),
          vcov == VcovType::Cluster, cl_ptr,
          static_cast<size_t>(n_cl), threads, REAL(meat_sexp));
    }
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

SEXP dbreg_glm_hdfe_irls_cpp(
    SEXP y_sexp, SEXP x_list, SEXP fe_list, SEXP w_sexp,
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
