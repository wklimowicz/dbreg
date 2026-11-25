#include "dbreg_internal.h"

namespace dbreg {

int32_t encode_vector(SEXP vec, std::vector<int32_t>& out) {
  size_t n = static_cast<size_t>(Rf_xlength(vec));
  out.resize(n);
  if (n == 0) return 0;

  if (Rf_isFactor(vec)) {
    const int* p = INTEGER(vec);
    int32_t next_id = 0;
    int32_t nlevels = Rf_length(Rf_getAttrib(vec, R_LevelsSymbol));
    if (nlevels > 0 && static_cast<size_t>(nlevels) <= std::max<size_t>(n * 4, 65536)) {
      std::vector<int32_t> remap(static_cast<size_t>(nlevels) + 1, -1);
      for (size_t i = 0; i < n; ++i) {
        int v = p[i];
        int slot = (v == NA_INTEGER || v < 1 || v > nlevels) ? 0 : v;
        int32_t id = remap[static_cast<size_t>(slot)];
        if (id < 0) {
          id = next_id++;
          remap[static_cast<size_t>(slot)] = id;
        }
        out[i] = id;
      }
      return next_id;
    }
  }

  size_t max_span = std::max<size_t>(n * 4, 65536);

  if (TYPEOF(vec) == LGLSXP) {
    const int* p = LOGICAL(vec);
    int32_t remap[3] = {-1, -1, -1};
    int32_t next_id = 0;
    for (size_t i = 0; i < n; ++i) {
      int slot = (p[i] == NA_LOGICAL) ? 2 : (p[i] ? 1 : 0);
      int32_t id = remap[slot];
      if (id < 0) {
        id = next_id++;
        remap[slot] = id;
      }
      out[i] = id;
    }
    return next_id;
  }

  if (TYPEOF(vec) == INTSXP) {
    const int* p = INTEGER(vec);
    int min_v = p[0], max_v = p[0];
    for (size_t i = 1; i < n; ++i) {
      if (p[i] < min_v) min_v = p[i];
      if (p[i] > max_v) max_v = p[i];
    }
    int64_t span = static_cast<int64_t>(max_v) - static_cast<int64_t>(min_v) + 1;
    if (span > 0 && static_cast<uint64_t>(span) <= max_span) {
      std::vector<int32_t> remap(static_cast<size_t>(span), -1);
      int32_t next_id = 0;
      for (size_t i = 0; i < n; ++i) {
        size_t idx = static_cast<size_t>(static_cast<int64_t>(p[i]) - static_cast<int64_t>(min_v));
        int32_t id = remap[idx];
        if (id < 0) {
          id = next_id++;
          remap[idx] = id;
        }
        out[i] = id;
      }
      return next_id;
    }
    int32_t next_id = 0;
    FastIdMap map(std::min<size_t>(n, 65536));
    for (size_t i = 0; i < n; ++i) {
      uint64_t k = static_cast<uint32_t>(p[i]);
      out[i] = map.get_or_insert(k, next_id);
    }
    return next_id;
  }

  if (TYPEOF(vec) == REALSXP) {
    const double* p = REAL(vec);
    if (Rf_inherits(vec, "integer64")) {
      const char* raw_bytes = reinterpret_cast<const char*>(p);
      auto load_i64 = [&](size_t idx) -> int64_t {
        int64_t v = 0;
        std::memcpy(&v, raw_bytes + idx * sizeof(int64_t), sizeof(int64_t));
        return v;
      };
      int64_t min_v = load_i64(0), max_v = min_v;
      for (size_t i = 1; i < n; ++i) {
        int64_t vi = load_i64(i);
        if (vi < min_v) min_v = vi;
        if (vi > max_v) max_v = vi;
      }
      uint64_t diff = static_cast<uint64_t>(max_v) - static_cast<uint64_t>(min_v);
      if (max_v >= min_v && diff < static_cast<uint64_t>(max_span)) {
        size_t span = static_cast<size_t>(diff) + 1;
        std::vector<int32_t> remap(span, -1);
        int32_t next_id = 0;
        uint64_t umin = static_cast<uint64_t>(min_v);
        for (size_t i = 0; i < n; ++i) {
          size_t idx = static_cast<size_t>(static_cast<uint64_t>(load_i64(i)) - umin);
          int32_t id = remap[idx];
          if (id < 0) {
            id = next_id++;
            remap[idx] = id;
          }
          out[i] = id;
        }
        return next_id;
      }
      int32_t next_id = 0;
      FastIdMap map(std::min<size_t>(n, 65536));
      for (size_t i = 0; i < n; ++i) {
        uint64_t k = static_cast<uint64_t>(load_i64(i));
        out[i] = map.get_or_insert(k, next_id);
      }
      return next_id;
    }

    double min_d = p[0], max_d = p[0];
    bool all_int = std::isfinite(min_d) && std::abs(min_d) < 4.5e15 && (min_d == std::floor(min_d));
    for (size_t i = 1; all_int && i < n; ++i) {
      double v = p[i];
      if (!std::isfinite(v) || std::abs(v) >= 4.5e15 || v != std::floor(v)) {
        all_int = false;
        break;
      }
      if (v < min_d) min_d = v;
      if (v > max_d) max_d = v;
    }
    if (all_int && max_d >= min_d && (max_d - min_d) < static_cast<double>(max_span)) {
      int64_t min_v = static_cast<int64_t>(min_d);
      size_t span = static_cast<size_t>(static_cast<int64_t>(max_d) - min_v + 1);
      std::vector<int32_t> remap(span, -1);
      int32_t next_id = 0;
      for (size_t i = 0; i < n; ++i) {
        size_t idx = static_cast<size_t>(static_cast<int64_t>(p[i]) - min_v);
        int32_t id = remap[idx];
        if (id < 0) {
          id = next_id++;
          remap[idx] = id;
        }
        out[i] = id;
      }
      return next_id;
    }

    int32_t next_id = 0;
    FastIdMap map(std::min<size_t>(n, 65536));
    for (size_t i = 0; i < n; ++i) {
      uint64_t k = 0;
      double v = (p[i] == 0.0) ? 0.0 : p[i];
      std::memcpy(&k, &v, sizeof(uint64_t));
      out[i] = map.get_or_insert(k, next_id);
    }
    return next_id;
  }

  if (TYPEOF(vec) == STRSXP) {
    int32_t next_id = 0;
    FastIdMap map(std::min<size_t>(n, 65536));
    for (size_t i = 0; i < n; ++i) {
      uint64_t k = reinterpret_cast<uintptr_t>(STRING_ELT(vec, static_cast<R_xlen_t>(i)));
      out[i] = map.get_or_insert(k, next_id);
    }
    return next_id;
  }

  throw std::runtime_error("Unsupported fixed-effect column type in C++ solver.");
}

int32_t compute_nested_df(
    size_t n,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<int32_t>& cl_codes) {
  if (cl_codes.empty()) return 0;
  int32_t nested_df = 0;
  const int32_t* cl = cl_codes.data();
  for (size_t k = 0; k < codes.size(); ++k) {
    int32_t G = sizes[k];
    if (G <= 1) continue;
    std::vector<int32_t> fe_cl(static_cast<size_t>(G), -1);
    const int32_t* ck = codes[k].data();
    bool is_nested = true;
    for (size_t i = 0; i < n; ++i) {
      int32_t g = ck[i];
      int32_t c = cl[i];
      int32_t prev = fe_cl[g];
      if (prev < 0) {
        fe_cl[g] = c;
      } else if (prev != c) {
        is_nested = false;
        break;
      }
    }
    if (is_nested) nested_df += (G - 1);
  }
  return nested_df;
}

void build_inv_weights(
    size_t n,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const double* w,
    std::vector<std::vector<double>>& h,
    std::vector<std::vector<double>>& inv_h) {
  size_t K = codes.size();
  h.resize(K);
  inv_h.resize(K);
  for (size_t k = 0; k < K; ++k) {
    h[k].assign(sizes[k], 0.0);
    inv_h[k].assign(sizes[k], 0.0);
    const int32_t* ck = codes[k].data();
    double* hk = h[k].data();
    if (w) {
      for (size_t i = 0; i < n; ++i) hk[ck[i]] += w[i];
    } else {
      for (size_t i = 0; i < n; ++i) hk[ck[i]] += 1.0;
    }
    for (int32_t g = 0; g < sizes[k]; ++g) {
      inv_h[k][g] = (hk[g] > 0.0) ? (1.0 / hk[g]) : 0.0;
    }
  }
}

static double map_sweep(
    size_t n, size_t M, size_t K,
    double* Y, const double* w,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<std::vector<double>>& inv_h,
    std::vector<double>& gsum,
    int threads) {
  double max_update = 0.0;
  for (size_t k = 0; k < K; ++k) {
    int32_t G = sizes[k];
    const int32_t* ck = codes[k].data();
    const double* ih = inv_h[k].data();
    gsum.assign(static_cast<size_t>(G) * M, 0.0);

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max : max_update) num_threads(std::min<int>(threads, static_cast<int>(M))) if (M > 1 && n > 4096)
#endif
    for (size_t m = 0; m < M; ++m) {
      double* ym = Y + m * n;
      double* gm = gsum.data() + m * static_cast<size_t>(G);
      if (w) {
        for (size_t i = 0; i < n; ++i) gm[ck[i]] += w[i] * ym[i];
      } else {
        for (size_t i = 0; i < n; ++i) gm[ck[i]] += ym[i];
      }
      double local_max = 0.0;
      for (int32_t g = 0; g < G; ++g) {
        gm[g] *= ih[g];
        double a = std::abs(gm[g]);
        if (a > local_max) local_max = a;
      }
      if (local_max > max_update) max_update = local_max;
      for (size_t i = 0; i < n; ++i) ym[i] -= gm[ck[i]];
    }
  }
  return max_update;
}

static inline void accumulate_schur_group(
    int32_t start, int32_t end, double ih,
    size_t R, size_t G_rest,
    const std::vector<size_t>& rest_k,
    const std::vector<size_t>& rest_off,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& obs_by_big,
    const double* w,
    double* S_target,
    std::vector<double>& acc,
    std::vector<int32_t>& touched) {
  int32_t dg = end - start;
  if (dg <= 0 || ih <= 0.0) return;

  if (R == 1 && dg <= 16) {
    const int32_t* c0 = codes[rest_k[0]].data();
    for (int32_t a = start; a < end; ++a) {
      int32_t ia = obs_by_big[a];
      size_t ua = static_cast<size_t>(c0[ia]);
      double wa = (w ? w[ia] : 1.0) * ih;
      for (int32_t b = start; b <= a; ++b) {
        int32_t ib = obs_by_big[b];
        size_t ub = static_cast<size_t>(c0[ib]);
        double wb = w ? w[ib] : 1.0;
        double prod = wa * wb;
        S_target[ua * G_rest + ub] -= prod;
        if (a != b) S_target[ub * G_rest + ua] -= prod;
      }
    }
    return;
  }

  touched.clear();
  for (int32_t a = start; a < end; ++a) {
    int32_t ia = obs_by_big[a];
    double wa = w ? w[ia] : 1.0;
    for (size_t r = 0; r < R; ++r) {
      int32_t u = static_cast<int32_t>(rest_off[r]) + codes[rest_k[r]][ia];
      if (acc[u] == 0.0) touched.push_back(u);
      acc[u] += wa;
    }
  }
  size_t nt = touched.size();
  for (size_t a = 0; a < nt; ++a) {
    int32_t ua = touched[a];
    double va = acc[ua] * ih;
    double* row_ua = S_target + static_cast<size_t>(ua) * G_rest;
    for (size_t b = 0; b <= a; ++b) {
      int32_t ub = touched[b];
      double prod = va * acc[ub];
      row_ua[ub] -= prod;
      if (a != b) S_target[static_cast<size_t>(ub) * G_rest + static_cast<size_t>(ua)] -= prod;
    }
  }
  for (size_t a = 0; a < nt; ++a) acc[touched[a]] = 0.0;
}

static bool schur_pcg_demean(
    size_t n, size_t M, size_t K,
    double* Y, const double* w,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<std::vector<double>>& h,
    const std::vector<std::vector<double>>& inv_h,
    double tol, int max_iter, int threads, int& out_iters) {
  size_t big_k = 0;
  for (size_t k = 1; k < K; ++k) {
    if (sizes[k] > sizes[big_k]) big_k = k;
  }
  std::vector<size_t> rest_k;
  for (size_t k = 0; k < K; ++k) {
    if (k != big_k) rest_k.push_back(k);
  }
  std::sort(rest_k.begin(), rest_k.end(), [&](size_t a, size_t b) {
    return sizes[a] > sizes[b];
  });
  std::vector<size_t> rest_off;
  size_t G_rest = 0;
  for (size_t k : rest_k) {
    rest_off.push_back(G_rest);
    G_rest += static_cast<size_t>(sizes[k]);
  }
  size_t G_big = static_cast<size_t>(sizes[big_k]);
  size_t R = rest_k.size();
  const int32_t* c_big = codes[big_k].data();
  const double* ih_big = inv_h[big_k].data();

  bool use_dense_csr = (G_rest > 0 && ((R == 1 && G_rest <= 128) || (R >= 2 && G_rest <= 256)));
  bool use_sparse_upper_csr = false;
  std::vector<int32_t> head;
  if (!use_dense_csr && G_rest > 0 && ((R == 1 && G_rest <= 4096) || (R >= 2 && G_rest <= 6000))) {
    head.assign(G_big + 1, 0);
    for (size_t i = 0; i < n; ++i) head[c_big[i] + 1]++;
    int64_t est_pairs = 0;
    const int64_t flop_cap = static_cast<int64_t>(n) * 8LL;
    for (size_t g = 0; g < G_big; ++g) {
      int64_t dg = std::min<int64_t>(static_cast<int64_t>(head[g + 1]) * static_cast<int64_t>(R), static_cast<int64_t>(G_rest));
      est_pairs += dg * (dg + 1) / 2;
      if (est_pairs > flop_cap) break;
    }
    if (est_pairs <= flop_cap) {
      use_dense_csr = true;
    } else {
      head.clear();
    }
  }
  // Covers all G_rest <= 250k not handled by dense CSR (including 256..4096 exceeding dense flop_cap)
  if (!use_dense_csr && G_rest > 0 && G_rest <= 250000) {
    head.assign(G_big + 1, 0);
    for (size_t i = 0; i < n; ++i) head[c_big[i] + 1]++;
    int64_t est_pairs = 0;
    const int64_t pair_cap = std::min<int64_t>(350000000LL, static_cast<int64_t>(n) * 35LL);
    for (size_t g = 0; g < G_big; ++g) {
      int64_t dg = head[g + 1];
      int64_t t = std::min<int64_t>(dg * static_cast<int64_t>(R), static_cast<int64_t>(G_rest));
      est_pairs += t * (t + 1) / 2;
      if (est_pairs > pair_cap) break;
    }
    if (est_pairs <= pair_cap) {
      use_sparse_upper_csr = true;
      for (size_t g = 0; g < G_big; ++g) head[g + 1] += head[g];
    } else {
      head.clear();
    }
  }

  std::vector<int32_t> S_p;
  std::vector<int32_t> S_j;
  std::vector<double> S_x;
  std::vector<double> inv_d_rest(G_rest, 0.0);
  std::vector<double> d_orig_rest(G_rest, 0.0);
  for (size_t r = 0; r < R; ++r) {
    std::copy(inv_h[rest_k[r]].begin(), inv_h[rest_k[r]].end(), inv_d_rest.begin() + rest_off[r]);
    std::copy(h[rest_k[r]].begin(), h[rest_k[r]].end(), d_orig_rest.begin() + rest_off[r]);
  }

  PsdChol schur_chol;
  if (use_dense_csr) {
    std::vector<double> S_dense(G_rest * G_rest, 0.0);
    for (size_t r = 0; r < R; ++r) {
      size_t off = rest_off[r];
      int32_t Gr = sizes[rest_k[r]];
      const double* hr = h[rest_k[r]].data();
      for (int32_t g = 0; g < Gr; ++g) {
        size_t u = off + static_cast<size_t>(g);
        S_dense[u * G_rest + u] = hr[g];
      }
    }
    if (R >= 2) {
      for (size_t i = 0; i < n; ++i) {
        double wi = w ? w[i] : 1.0;
        for (size_t r1 = 0; r1 < R; ++r1) {
          size_t u1 = rest_off[r1] + static_cast<size_t>(codes[rest_k[r1]][i]);
          for (size_t r2 = r1 + 1; r2 < R; ++r2) {
            size_t u2 = rest_off[r2] + static_cast<size_t>(codes[rest_k[r2]][i]);
            S_dense[u1 * G_rest + u2] += wi;
            S_dense[u2 * G_rest + u1] += wi;
          }
        }
      }
    }
    if (head.empty()) {
      head.assign(G_big + 1, 0);
      for (size_t i = 0; i < n; ++i) head[c_big[i] + 1]++;
    }
    for (size_t g = 0; g < G_big; ++g) head[g + 1] += head[g];
    std::vector<int32_t> cursor = head;
    std::vector<int32_t> obs_by_big(n);
    for (size_t i = 0; i < n; ++i) {
      obs_by_big[cursor[c_big[i]]++] = static_cast<int32_t>(i);
    }

    int n_thr = (threads > 1 && G_rest <= 2048 && G_big >= 16 && n >= 100000) ? std::min(threads, 4) : 1;
    if (n_thr > 1) {
      std::vector<std::vector<double>> S_local(static_cast<size_t>(n_thr), std::vector<double>(G_rest * G_rest, 0.0));
#ifdef _OPENMP
#pragma omp parallel num_threads(n_thr)
#endif
      {
        int tid = 0;
#ifdef _OPENMP
        tid = omp_get_thread_num();
#endif
        double* Sl = S_local[static_cast<size_t>(tid)].data();
        std::vector<double> acc(G_rest, 0.0);
        std::vector<int32_t> touched;
        touched.reserve(std::min<size_t>(G_rest, 256));
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 16)
#endif
        for (size_t g = 0; g < G_big; ++g) {
          accumulate_schur_group(head[g], head[g + 1], ih_big[g], R, G_rest,
                                 rest_k, rest_off, codes, obs_by_big, w, Sl, acc, touched);
        }
      }
      for (int t = 0; t < n_thr; ++t) {
        const double* Sl = S_local[static_cast<size_t>(t)].data();
        for (size_t k = 0; k < G_rest * G_rest; ++k) S_dense[k] += Sl[k];
      }
    } else {
      std::vector<double> acc(G_rest, 0.0);
      std::vector<int32_t> touched;
      touched.reserve(std::min<size_t>(G_rest, 256));
      for (size_t g = 0; g < G_big; ++g) {
        accumulate_schur_group(head[g], head[g + 1], ih_big[g], R, G_rest,
                               rest_k, rest_off, codes, obs_by_big, w, S_dense.data(), acc, touched);
      }
    }

    if (G_rest <= 512) {
      schur_chol.factor(static_cast<int>(G_rest), S_dense.data(), 1e-12);
    } else {
      std::vector<uint8_t> is_null(G_rest, 0);
      for (size_t u = 0; u < G_rest; ++u) {
        double d_uu = S_dense[u * G_rest + u];
        if (d_uu <= 1e-12 * std::max(d_orig_rest[u], 1e-300)) {
          is_null[u] = 1;
          inv_d_rest[u] = 0.0;
        } else {
          inv_d_rest[u] = 1.0 / d_uu;
        }
      }
      S_p.assign(G_rest + 1, 0);
      for (size_t u = 0; u < G_rest; ++u) {
        if (!is_null[u]) {
          const double* row_u = S_dense.data() + u * G_rest;
          double su = std::sqrt(std::max(d_orig_rest[u], 1e-300));
          for (size_t v = 0; v < G_rest; ++v) {
            if (is_null[v]) continue;
            double thresh = 1e-15 * su * std::sqrt(std::max(d_orig_rest[v], 1e-300));
            if (std::abs(row_u[v]) > thresh) {
              S_j.push_back(static_cast<int32_t>(v));
              S_x.push_back(row_u[v]);
            }
          }
        }
        S_p[u + 1] = static_cast<int32_t>(S_j.size());
      }
    }
  } else if (use_sparse_upper_csr) {
    auto compact_row = [](std::vector<std::pair<int32_t, double>>& row) {
      if (row.size() <= 1) return;
      std::sort(row.begin(), row.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
      size_t out = 0;
      for (size_t i = 0; i < row.size(); ++i) {
        if (out > 0 && row[out - 1].first == row[i].first) {
          row[out - 1].second += row[i].second;
        } else {
          row[out++] = row[i];
        }
      }
      row.resize(out);
    };

    std::vector<std::vector<std::pair<int32_t, double>>> rows(G_rest);
    std::vector<size_t> next_compact(G_rest, 128);
    for (size_t r = 0; r < R; ++r) {
      size_t off = rest_off[r];
      int32_t Gr = sizes[rest_k[r]];
      const double* hr = h[rest_k[r]].data();
      for (int32_t g = 0; g < Gr; ++g) {
        int32_t u = static_cast<int32_t>(off + static_cast<size_t>(g));
        rows[u].push_back({u, hr[g]});
      }
    }
    if (R >= 2) {
      for (size_t i = 0; i < n; ++i) {
        double wi = w ? w[i] : 1.0;
        for (size_t r1 = 0; r1 < R; ++r1) {
          int32_t u1 = static_cast<int32_t>(rest_off[r1]) + codes[rest_k[r1]][i];
          for (size_t r2 = r1 + 1; r2 < R; ++r2) {
            int32_t u2 = static_cast<int32_t>(rest_off[r2]) + codes[rest_k[r2]][i];
            int32_t lo = (u1 < u2) ? u1 : u2;
            int32_t hi = (u1 < u2) ? u2 : u1;
            auto& rl = rows[lo];
            rl.push_back({hi, wi});
            if (rl.size() >= next_compact[lo]) {
              compact_row(rl);
              next_compact[lo] = std::max<size_t>(128, rl.size() * 2);
            }
          }
        }
      }
    }
    std::vector<int32_t> cursor = head;
    std::vector<int32_t> obs_by_big(n);
    for (size_t i = 0; i < n; ++i) {
      obs_by_big[cursor[c_big[i]]++] = static_cast<int32_t>(i);
    }
    std::vector<double> acc(G_rest, 0.0);
    std::vector<int32_t> touched;
    touched.reserve(64);
    for (size_t g = 0; g < G_big; ++g) {
      int32_t start = head[g];
      int32_t end = head[g + 1];
      double ih = ih_big[g];
      if (end <= start || ih <= 0.0) continue;
      touched.clear();
      for (int32_t a = start; a < end; ++a) {
        int32_t ia = obs_by_big[a];
        double wa = w ? w[ia] : 1.0;
        for (size_t r = 0; r < R; ++r) {
          int32_t u = static_cast<int32_t>(rest_off[r]) + codes[rest_k[r]][ia];
          if (acc[u] == 0.0) touched.push_back(u);
          acc[u] += wa;
        }
      }
      std::sort(touched.begin(), touched.end());
      size_t nt = touched.size();
      for (size_t a = 0; a < nt; ++a) {
        int32_t ua = touched[a];
        double va = acc[ua] * ih;
        auto& ra = rows[ua];
        for (size_t b = a; b < nt; ++b) {
          int32_t ub = touched[b];
          ra.push_back({ub, -va * acc[ub]});
        }
        if (ra.size() >= next_compact[ua]) {
          compact_row(ra);
          next_compact[ua] = std::max<size_t>(128, ra.size() * 2);
        }
      }
      for (size_t a = 0; a < nt; ++a) acc[touched[a]] = 0.0;
    }
    std::vector<uint8_t> is_null(G_rest, 0);
    for (size_t u = 0; u < G_rest; ++u) {
      compact_row(rows[u]);
      double d_uu = 0.0;
      for (const auto& kv : rows[u]) {
        if (kv.first == static_cast<int32_t>(u)) {
          d_uu = kv.second;
          break;
        }
      }
      if (d_uu <= 1e-12 * std::max(d_orig_rest[u], 1e-300)) {
        is_null[u] = 1;
        inv_d_rest[u] = 0.0;
      } else {
        inv_d_rest[u] = 1.0 / d_uu;
      }
    }
    S_p.assign(G_rest + 1, 0);
    for (size_t u = 0; u < G_rest; ++u) {
      if (!is_null[u]) {
        double su = std::sqrt(std::max(d_orig_rest[u], 1e-300));
        for (const auto& kv : rows[u]) {
          size_t v = static_cast<size_t>(kv.first);
          if (is_null[v]) continue;
          double thresh = 1e-15 * su * std::sqrt(std::max(d_orig_rest[v], 1e-300));
          if (std::abs(kv.second) > thresh) {
            S_j.push_back(kv.first);
            S_x.push_back(kv.second);
          }
        }
      }
      S_p[u + 1] = static_cast<int32_t>(S_j.size());
      std::vector<std::pair<int32_t, double>>().swap(rows[u]);
    }
  }

  bool use_direct_chol = use_dense_csr && G_rest <= 512;

  double target_sq = tol * tol;
  int max_it_used = 0;
  int all_converged = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) reduction(max : max_it_used) reduction(&& : all_converged) num_threads(std::min<int>(threads, static_cast<int>(M))) if (M > 1 && n > 4096)
#endif
  for (size_t m = 0; m < M; ++m) {
    double* ym = Y + m * n;
    std::vector<double> b_big(G_big, 0.0);
    std::vector<double> b_rest(G_rest, 0.0);
    std::vector<double> v_big(G_big, 0.0);

    if (w) {
      for (size_t i = 0; i < n; ++i) b_big[c_big[i]] += w[i] * ym[i];
    } else {
      for (size_t i = 0; i < n; ++i) b_big[c_big[i]] += ym[i];
    }
    for (size_t r = 0; r < R; ++r) {
      const int32_t* cr = codes[rest_k[r]].data();
      double* brm = b_rest.data() + rest_off[r];
      if (w) {
        for (size_t i = 0; i < n; ++i) brm[cr[i]] += w[i] * ym[i];
      } else {
        for (size_t i = 0; i < n; ++i) brm[cr[i]] += ym[i];
      }
    }

    for (size_t g = 0; g < G_big; ++g) v_big[g] = b_big[g] * ih_big[g];

    std::vector<double> r_vec = b_rest;
    for (size_t r = 0; r < R; ++r) {
      const int32_t* cr = codes[rest_k[r]].data();
      double* rm = r_vec.data() + rest_off[r];
      if (w) {
        for (size_t i = 0; i < n; ++i) rm[cr[i]] -= w[i] * v_big[c_big[i]];
      } else {
        for (size_t i = 0; i < n; ++i) rm[cr[i]] -= v_big[c_big[i]];
      }
    }

    std::vector<double> u_rest(G_rest, 0.0);
    bool col_conv = false;
    if (use_direct_chol) {
      schur_chol.solve(r_vec.data(), u_rest.data());
      col_conv = true;
      if (1 > max_it_used) max_it_used = 1;
    } else {
      std::vector<double> z_vec(G_rest, 0.0);
      std::vector<double> p_vec(G_rest, 0.0);
      std::vector<double> Ap_vec(G_rest, 0.0);
      std::vector<double> row_sum((!use_dense_csr && !use_sparse_upper_csr && R > 1) ? n : 0, 0.0);

      double rz_old = 0.0, s_n = 0.0;
      for (size_t g = 0; g < G_rest; ++g) {
        double rv = (inv_d_rest[g] > 0.0) ? r_vec[g] : 0.0;
        r_vec[g] = rv;
        double zv = rv * inv_d_rest[g];
        z_vec[g] = zv;
        p_vec[g] = zv;
        rz_old += rv * zv;
        s_n += rv * zv;
      }
      double rhs_norm_sq = std::max(s_n, 1e-30);

      for (int it = 1; it <= max_iter; ++it) {
        if (rz_old <= target_sq * rhs_norm_sq) {
          col_conv = true;
          break;
        }
        if (it > max_it_used) max_it_used = it;

        std::fill(Ap_vec.begin(), Ap_vec.end(), 0.0);

        if (use_dense_csr) {
          for (size_t u = 0; u < G_rest; ++u) {
            double s = 0.0;
            for (int32_t idx = S_p[u]; idx < S_p[u + 1]; ++idx) {
              s += S_x[idx] * p_vec[S_j[idx]];
            }
            Ap_vec[u] = s;
          }
        } else if (use_sparse_upper_csr) {
          for (size_t u = 0; u < G_rest; ++u) {
            double pu = p_vec[u];
            double su = 0.0;
            for (int32_t idx = S_p[u]; idx < S_p[u + 1]; ++idx) {
              int32_t v = S_j[idx];
              double val = S_x[idx];
              su += val * p_vec[v];
              if (v != static_cast<int32_t>(u)) Ap_vec[v] += val * pu;
            }
            Ap_vec[u] += su;
          }
        } else if (R == 1) {
          std::fill(v_big.begin(), v_big.end(), 0.0);
          const int32_t* c0 = codes[rest_k[0]].data();
          if (w) {
            for (size_t i = 0; i < n; ++i) v_big[c_big[i]] += w[i] * p_vec[c0[i]];
          } else {
            for (size_t i = 0; i < n; ++i) v_big[c_big[i]] += p_vec[c0[i]];
          }
          for (size_t g = 0; g < G_big; ++g) v_big[g] *= ih_big[g];
          const double* hr = h[rest_k[0]].data();
          for (size_t g = 0; g < G_rest; ++g) Ap_vec[g] = hr[g] * p_vec[g];
          if (w) {
            for (size_t i = 0; i < n; ++i) Ap_vec[c0[i]] -= w[i] * v_big[c_big[i]];
          } else {
            for (size_t i = 0; i < n; ++i) Ap_vec[c0[i]] -= v_big[c_big[i]];
          }
        } else {
          std::fill(v_big.begin(), v_big.end(), 0.0);
          std::fill(row_sum.begin(), row_sum.end(), 0.0);
          for (size_t r = 0; r < R; ++r) {
            const int32_t* cr = codes[rest_k[r]].data();
            const double* pr = p_vec.data() + rest_off[r];
            for (size_t i = 0; i < n; ++i) row_sum[i] += pr[cr[i]];
          }
          if (w) {
            for (size_t i = 0; i < n; ++i) v_big[c_big[i]] += w[i] * row_sum[i];
          } else {
            for (size_t i = 0; i < n; ++i) v_big[c_big[i]] += row_sum[i];
          }
          for (size_t g = 0; g < G_big; ++g) v_big[g] *= ih_big[g];
          if (w) {
            for (size_t i = 0; i < n; ++i) row_sum[i] = w[i] * (row_sum[i] - v_big[c_big[i]]);
          } else {
            for (size_t i = 0; i < n; ++i) row_sum[i] -= v_big[c_big[i]];
          }
          for (size_t r = 0; r < R; ++r) {
            const int32_t* cr = codes[rest_k[r]].data();
            double* apr = Ap_vec.data() + rest_off[r];
            for (size_t i = 0; i < n; ++i) apr[cr[i]] += row_sum[i];
          }
        }

        double pAp = 0.0;
        for (size_t g = 0; g < G_rest; ++g) pAp += p_vec[g] * Ap_vec[g];
        if (pAp <= 0.0) {
          col_conv = true;
          break;
        }
        double alpha = rz_old / pAp;
        double rz_new = 0.0;
        for (size_t g = 0; g < G_rest; ++g) {
          u_rest[g] += alpha * p_vec[g];
          r_vec[g] -= alpha * Ap_vec[g];
          double zv = r_vec[g] * inv_d_rest[g];
          z_vec[g] = zv;
          rz_new += r_vec[g] * zv;
        }
        double beta_cg = rz_new / rz_old;
        for (size_t g = 0; g < G_rest; ++g) {
          p_vec[g] = z_vec[g] + beta_cg * p_vec[g];
        }
        rz_old = rz_new;
        if (rz_old <= target_sq * rhs_norm_sq) {
          col_conv = true;
          break;
        }
      }
    }

    if (!col_conv) all_converged = 0;

    std::copy(b_big.begin(), b_big.end(), v_big.begin());
    for (size_t r = 0; r < R; ++r) {
      const int32_t* cr = codes[rest_k[r]].data();
      const double* ur = u_rest.data() + rest_off[r];
      if (w) {
        for (size_t i = 0; i < n; ++i) v_big[c_big[i]] -= w[i] * ur[cr[i]];
      } else {
        for (size_t i = 0; i < n; ++i) v_big[c_big[i]] -= ur[cr[i]];
      }
    }
    for (size_t g = 0; g < G_big; ++g) v_big[g] *= ih_big[g];
    for (size_t i = 0; i < n; ++i) ym[i] -= v_big[c_big[i]];
    for (size_t r = 0; r < R; ++r) {
      const int32_t* cr = codes[rest_k[r]].data();
      const double* ur = u_rest.data() + rest_off[r];
      for (size_t i = 0; i < n; ++i) ym[i] -= ur[cr[i]];
    }
  }

  out_iters = max_it_used;
  return all_converged != 0;
}

// Matrix-free alpha-space Irons-Tuck accelerated MAP for K >= 2 FEs.
// Uses only O(G_big + G_rest) scratch per column (fits in L2/L3 cache) and
// avoids O(G_rest^2) Schur assembly on well-connected multi-way panels.
// Any column that stalls (e.g., cyclic graphs) writes its partial projection
// back to Y and falls through to schur_pcg_demean().
static bool irons_tuck_map_demean(
    size_t n, size_t M, size_t K,
    double* Y, const double* w,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<std::vector<double>>& inv_h,
    double tol, int max_cycles, int threads, int& out_iters) {
  size_t big_k = 0;
  for (size_t k = 1; k < K; ++k) {
    if (sizes[k] > sizes[big_k]) big_k = k;
  }
  std::vector<size_t> rest_k;
  for (size_t k = 0; k < K; ++k) {
    if (k != big_k) rest_k.push_back(k);
  }
  std::vector<size_t> rest_off;
  size_t G_rest = 0;
  size_t max_Gr = 0;
  for (size_t k : rest_k) {
    rest_off.push_back(G_rest);
    size_t gk = static_cast<size_t>(sizes[k]);
    if (gk > max_Gr) max_Gr = gk;
    G_rest += gk;
  }
  size_t G_big = static_cast<size_t>(sizes[big_k]);
  size_t R = rest_k.size();
  const int32_t* c_big = codes[big_k].data();
  const double* ih_big = inv_h[big_k].data();

  int all_conv = 1;
  int max_it_used = 0;

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic, 1) reduction(&& : all_conv) reduction(max : max_it_used) num_threads(std::min<int>(threads, static_cast<int>(M))) if (M > 1 && n > 4096)
#endif
  for (size_t m = 0; m < M; ++m) {
    double* ym = Y + m * n;

    std::vector<double> b_big(G_big, 0.0);
    std::vector<double> b_rest(G_rest, 0.0);
    if (w) {
      for (size_t i = 0; i < n; ++i) b_big[c_big[i]] += w[i] * ym[i];
    } else {
      for (size_t i = 0; i < n; ++i) b_big[c_big[i]] += ym[i];
    }
    for (size_t r = 0; r < R; ++r) {
      const int32_t* cr = codes[rest_k[r]].data();
      double* br = b_rest.data() + rest_off[r];
      if (w) {
        for (size_t i = 0; i < n; ++i) br[cr[i]] += w[i] * ym[i];
      } else {
        for (size_t i = 0; i < n; ++i) br[cr[i]] += ym[i];
      }
    }
    double alpha_scale = 0.0;
    for (size_t g = 0; g < G_big; ++g) {
      double v = std::abs(b_big[g] * ih_big[g]);
      if (v > alpha_scale) alpha_scale = v;
    }
    for (size_t r = 0; r < R; ++r) {
      size_t off = rest_off[r];
      size_t Gr = static_cast<size_t>(sizes[rest_k[r]]);
      const double* ihr = inv_h[rest_k[r]].data();
      for (size_t g = 0; g < Gr; ++g) {
        double v = std::abs(b_rest[off + g] * ihr[g]);
        if (v > alpha_scale) alpha_scale = v;
      }
    }
    if (alpha_scale == 0.0) continue;
    double col_tol = tol * std::max(alpha_scale, 1.0);

    std::vector<double> a_big(G_big, 0.0);
    std::vector<double> a0(G_rest, 0.0);
    std::vector<double> a1(G_rest, 0.0);
    std::vector<double> a2(G_rest, 0.0);
    std::vector<double> acc_big(G_big, 0.0);
    std::vector<double> acc_r(R > 1 ? max_Gr : 0, 0.0);

    // One Gauss-Seidel cycle: update a_big from a_in, then update each FE in rest sequentially
    auto gs_cycle = [&](const std::vector<double>& a_in, std::vector<double>& a_out) -> double {
      std::fill(acc_big.begin(), acc_big.end(), 0.0);
      if (R == 1) {
        const int32_t* c0 = codes[rest_k[0]].data();
        const double* ai = a_in.data();
        if (w) {
          for (size_t i = 0; i < n; ++i) acc_big[c_big[i]] += w[i] * ai[c0[i]];
        } else {
          for (size_t i = 0; i < n; ++i) acc_big[c_big[i]] += ai[c0[i]];
        }
        for (size_t g = 0; g < G_big; ++g) a_big[g] = (b_big[g] - acc_big[g]) * ih_big[g];

        std::fill(a_out.begin(), a_out.end(), 0.0);
        if (w) {
          for (size_t i = 0; i < n; ++i) a_out[c0[i]] += w[i] * a_big[c_big[i]];
        } else {
          for (size_t i = 0; i < n; ++i) a_out[c0[i]] += a_big[c_big[i]];
        }
        const double* ih0 = inv_h[rest_k[0]].data();
        double max_d = 0.0;
        for (size_t g = 0; g < G_rest; ++g) {
          double v = (b_rest[g] - a_out[g]) * ih0[g];
          double d = std::abs(v - a_in[g]);
          if (d > max_d) max_d = d;
          a_out[g] = v;
        }
        return max_d;
      }

      // General R >= 2
      if (w) {
        for (size_t i = 0; i < n; ++i) {
          double s = 0.0;
          for (size_t r = 0; r < R; ++r) s += a_in[rest_off[r] + static_cast<size_t>(codes[rest_k[r]][i])];
          acc_big[c_big[i]] += w[i] * s;
        }
      } else {
        for (size_t i = 0; i < n; ++i) {
          double s = 0.0;
          for (size_t r = 0; r < R; ++r) s += a_in[rest_off[r] + static_cast<size_t>(codes[rest_k[r]][i])];
          acc_big[c_big[i]] += s;
        }
      }
      for (size_t g = 0; g < G_big; ++g) a_big[g] = (b_big[g] - acc_big[g]) * ih_big[g];

      a_out = a_in;
      double max_d = 0.0;
      for (size_t r = 0; r < R; ++r) {
        size_t off = rest_off[r];
        size_t Gr = static_cast<size_t>(sizes[rest_k[r]]);
        const int32_t* cr = codes[rest_k[r]].data();
        const double* ihr = inv_h[rest_k[r]].data();
        std::fill_n(acc_r.data(), Gr, 0.0);
        if (w) {
          for (size_t i = 0; i < n; ++i) {
            double s = a_big[c_big[i]];
            for (size_t r2 = 0; r2 < R; ++r2) {
              if (r2 != r) s += a_out[rest_off[r2] + static_cast<size_t>(codes[rest_k[r2]][i])];
            }
            acc_r[cr[i]] += w[i] * s;
          }
        } else {
          for (size_t i = 0; i < n; ++i) {
            double s = a_big[c_big[i]];
            for (size_t r2 = 0; r2 < R; ++r2) {
              if (r2 != r) s += a_out[rest_off[r2] + static_cast<size_t>(codes[rest_k[r2]][i])];
            }
            acc_r[cr[i]] += s;
          }
        }
        for (size_t g = 0; g < Gr; ++g) {
          double v = (b_rest[off + g] - acc_r[g]) * ihr[g];
          double d = std::abs(v - a_out[off + g]);
          if (d > max_d) max_d = d;
          a_out[off + g] = v;
        }
      }
      return max_d;
    };

    bool col_conv = false;
    double prev_d = std::numeric_limits<double>::infinity();
    int slow_streak = 0;

    for (int cyc = 1; cyc <= max_cycles; ++cyc) {
      if (cyc * 2 > max_it_used) max_it_used = cyc * 2;
      double d1_max = gs_cycle(a0, a1);
      if (d1_max <= col_tol) {
        a0.swap(a1);
        col_conv = true;
        break;
      }
      double d2_max = gs_cycle(a1, a2);
      if (d2_max <= col_tol) {
        a0.swap(a2);
        col_conv = true;
        break;
      }
      if (cyc >= 3) {
        if (d2_max > 0.70 * prev_d) {
          slow_streak++;
          if (slow_streak >= 2) {
            a0.swap(a2);
            break;
          }
        } else {
          slow_streak = 0;
        }
      }
      prev_d = d2_max;
      if (cyc == max_cycles) {
        a0.swap(a2);
        break;
      }
      double numer = 0.0, denom = 0.0;
      for (size_t g = 0; g < G_rest; ++g) {
        double d1 = a1[g] - a0[g];
        double d2 = a2[g] - a1[g];
        double dd = d2 - d1;
        numer += d2 * dd;
        denom += dd * dd;
      }
      if (std::isfinite(denom) && denom > 0.0) {
        double step = numer / denom;
        if (std::isfinite(step) && step < 0.0 && step > -100.0) {
          for (size_t g = 0; g < G_rest; ++g) {
            a0[g] = a2[g] - step * (a2[g] - a1[g]);
          }
        } else {
          a0.swap(a2);
        }
      } else {
        a0.swap(a2);
      }
    }

    // Re-sync a_big to final a0 and subtract from ym in 1 pass
    std::fill(acc_big.begin(), acc_big.end(), 0.0);
    if (R == 1) {
      const int32_t* c0 = codes[rest_k[0]].data();
      if (w) {
        for (size_t i = 0; i < n; ++i) acc_big[c_big[i]] += w[i] * a0[c0[i]];
      } else {
        for (size_t i = 0; i < n; ++i) acc_big[c_big[i]] += a0[c0[i]];
      }
      for (size_t g = 0; g < G_big; ++g) a_big[g] = (b_big[g] - acc_big[g]) * ih_big[g];
      for (size_t i = 0; i < n; ++i) ym[i] -= (a_big[c_big[i]] + a0[c0[i]]);
    } else {
      if (w) {
        for (size_t i = 0; i < n; ++i) {
          double s = 0.0;
          for (size_t r = 0; r < R; ++r) s += a0[rest_off[r] + static_cast<size_t>(codes[rest_k[r]][i])];
          acc_big[c_big[i]] += w[i] * s;
        }
      } else {
        for (size_t i = 0; i < n; ++i) {
          double s = 0.0;
          for (size_t r = 0; r < R; ++r) s += a0[rest_off[r] + static_cast<size_t>(codes[rest_k[r]][i])];
          acc_big[c_big[i]] += s;
        }
      }
      for (size_t g = 0; g < G_big; ++g) a_big[g] = (b_big[g] - acc_big[g]) * ih_big[g];
      for (size_t i = 0; i < n; ++i) {
        double s = a_big[c_big[i]];
        for (size_t r = 0; r < R; ++r) s += a0[rest_off[r] + static_cast<size_t>(codes[rest_k[r]][i])];
        ym[i] -= s;
      }
    }

    if (!col_conv) all_conv = 0;
  }

  out_iters = max_it_used;
  return all_conv != 0;
}

bool demean_matrix_inplace(
    size_t n, size_t M, size_t K,
    double* Y, const double* w_ptr,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<std::vector<double>>& h,
    const std::vector<std::vector<double>>& inv_h,
    double tol, int max_iter, int threads, int& iters) {
  iters = 0;
  if (K == 0) return true;
  if (K == 1) {
    std::vector<double> gsum;
    map_sweep(n, M, K, Y, w_ptr, codes, sizes, inv_h, gsum, threads);
    iters = 1;
    return true;
  }
  size_t big_k = 0;
  for (size_t k = 1; k < K; ++k) {
    if (sizes[k] > sizes[big_k]) big_k = k;
  }
  size_t G_rest = 0;
  for (size_t k = 0; k < K; ++k) {
    if (k != big_k) G_rest += static_cast<size_t>(sizes[k]);
  }
  // When G_rest is small, direct Schur-Cholesky solves all M columns to machine
  // precision in 2 scans/col instead of 10-100+ MAP sweeps.
  if (G_rest <= 512) {
    return schur_pcg_demean(n, M, K, Y, w_ptr, codes, sizes, h, inv_h,
                            tol, max_iter, threads, iters);
  }
  int map_iters = 0;
  if (irons_tuck_map_demean(n, M, K, Y, w_ptr, codes, sizes, inv_h,
                            tol, std::min(25, std::max(1, max_iter / 2)), threads, map_iters)) {
    iters = map_iters;
    return true;
  }
  int pcg_iters = 0;
  bool conv = schur_pcg_demean(n, M, K, Y, w_ptr, codes, sizes, h, inv_h,
                               tol, max_iter, threads, pcg_iters);
  iters = map_iters + pcg_iters;
  return conv;
}

void PsdChol::factor(int n_dim, const double* A, double tol) {
  N = n_dim;
  kept.clear();
  std::vector<double> d_orig(static_cast<size_t>(N), 0.0);
  for (int i = 0; i < N; ++i) d_orig[i] = A[i + i * N];
  std::vector<double> L_full(static_cast<size_t>(N) * static_cast<size_t>(N), 0.0);
  int r = 0;
  for (int k = 0; k < N; ++k) {
    double diag_k = A[k + k * N];
    for (int j = 0; j < r; ++j) {
      double lkj = L_full[k + j * N];
      diag_k -= lkj * lkj;
    }
    double scale = (d_orig[k] > 0.0) ? (diag_k / d_orig[k]) : 0.0;
    if (!(scale > tol && diag_k > 0.0)) continue;
    double lkk = std::sqrt(diag_k);
    L_full[k + r * N] = lkk;
    for (int i = k + 1; i < N; ++i) {
      double s = A[i + k * N];
      for (int j = 0; j < r; ++j) s -= L_full[i + j * N] * L_full[k + j * N];
      L_full[i + r * N] = s / lkk;
    }
    kept.push_back(k);
    r++;
  }
  rank = r;
  L.assign(static_cast<size_t>(rank) * static_cast<size_t>(rank), 0.0);
  for (int j = 0; j < rank; ++j) {
    for (int i = j; i < rank; ++i) L[i + j * rank] = L_full[kept[i] + j * N];
  }
}

void PsdChol::solve(const double* rhs, double* x_out) const {
  std::fill_n(x_out, N, 0.0);
  if (rank == 0) return;
  std::vector<double> z(static_cast<size_t>(rank), 0.0);
  for (int i = 0; i < rank; ++i) {
    double s = rhs[kept[i]];
    for (int j = 0; j < i; ++j) s -= L[i + j * rank] * z[j];
    z[i] = s / L[i + i * rank];
  }
  for (int i = rank - 1; i >= 0; --i) {
    double s = z[i];
    for (int j = i + 1; j < rank; ++j) s -= L[j + i * rank] * z[j];
    z[i] = s / L[i + i * rank];
  }
  for (int i = 0; i < rank; ++i) x_out[kept[i]] = z[i];
}

bool solve_small_sym(
    int P,
    const std::vector<double>& A_in,
    const std::vector<double>& b_in,
    std::vector<double>& x_out,
    std::vector<double>& Ainv_out,
    std::vector<int>& kept_out,
    double tol) {
  kept_out.clear();
  std::vector<double> d_orig(static_cast<size_t>(P), 0.0);
  for (int i = 0; i < P; ++i) d_orig[i] = A_in[i + i * P];

  // Single-pass natural-order Cholesky that records L while skipping collinear pivots
  std::vector<double> L_full(static_cast<size_t>(P) * static_cast<size_t>(P), 0.0);
  std::vector<double> A = A_in;
  for (int k = 0; k < P; ++k) {
    double diag_k = A[k + k * P];
    double scale = (d_orig[k] > 0.0) ? (diag_k / d_orig[k]) : 0.0;
    if (!(scale > tol && diag_k > 0.0)) continue;
    int col_r = static_cast<int>(kept_out.size());
    kept_out.push_back(k);
    double lkk = std::sqrt(diag_k);
    L_full[k + col_r * P] = lkk;
    for (int i = k + 1; i < P; ++i) {
      double lik = A[i + k * P] / lkk;
      L_full[i + col_r * P] = lik;
      for (int j = k + 1; j <= i; ++j) {
        double ljk = A[j + k * P] / lkk;
        A[i + j * P] -= lik * ljk;
        A[j + i * P] = A[i + j * P];
      }
    }
  }

  int rank = static_cast<int>(kept_out.size());
  x_out.assign(static_cast<size_t>(P), 0.0);
  Ainv_out.assign(static_cast<size_t>(rank) * static_cast<size_t>(rank), 0.0);
  if (rank == 0) return false;

  // Extract compact lower-triangular rank x rank factor L from L_full
  std::vector<double> L(static_cast<size_t>(rank) * static_cast<size_t>(rank), 0.0);
  for (int j = 0; j < rank; ++j) {
    for (int i = j; i < rank; ++i) {
      L[i + j * rank] = L_full[kept_out[i] + j * P];
    }
  }

  std::vector<double> y(static_cast<size_t>(rank), 0.0);
  for (int i = 0; i < rank; ++i) {
    double s = b_in[kept_out[i]];
    for (int j = 0; j < i; ++j) s -= L[i + j * rank] * y[j];
    y[i] = s / L[i + i * rank];
  }
  std::vector<double> z(static_cast<size_t>(rank), 0.0);
  for (int i = rank - 1; i >= 0; --i) {
    double s = y[i];
    for (int j = i + 1; j < rank; ++j) s -= L[j + i * rank] * z[j];
    z[i] = s / L[i + i * rank];
    x_out[kept_out[i]] = z[i];
  }

  for (int col = 0; col < rank; ++col) {
    std::fill(y.begin(), y.end(), 0.0);
    for (int i = col; i < rank; ++i) {
      double s = (i == col) ? 1.0 : 0.0;
      for (int j = col; j < i; ++j) s -= L[i + j * rank] * y[j];
      y[i] = s / L[i + i * rank];
    }
    for (int i = rank - 1; i >= 0; --i) {
      double s = y[i];
      for (int j = i + 1; j < rank; ++j) s -= L[j + i * rank] * Ainv_out[j + col * rank];
      Ainv_out[i + col * rank] = s / L[i + i * rank];
    }
  }
  return true;
}

void compute_sandwich_meat(
    size_t n,
    size_t rank,
    const double* const* X_cols,
    const double* score_res,
    bool is_cluster,
    const int32_t* cl_codes,
    size_t n_cl,
    int threads,
    double* meat_out) {
  std::fill(meat_out, meat_out + rank * rank, 0.0);
  if (rank == 0 || n == 0) return;

  if (!is_cluster) {
    constexpr size_t BLK = 1024;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (n > 32768)
#endif
    {
      std::vector<double> m_loc(rank * rank, 0.0);
      std::vector<double> s2_buf(BLK);
      std::vector<double> s2x_buf(BLK);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t i0 = 0; i0 < n; i0 += BLK) {
        size_t len = std::min(BLK, n - i0);
        for (size_t k = 0; k < len; ++k) {
          double sr = score_res[i0 + k];
          s2_buf[k] = sr * sr;
        }
        for (size_t a = 0; a < rank; ++a) {
          const double* xa = X_cols[a] + i0;
          for (size_t k = 0; k < len; ++k) s2x_buf[k] = s2_buf[k] * xa[k];
          for (size_t b = 0; b <= a; ++b) {
            const double* xb = X_cols[b] + i0;
            double acc = 0.0;
            for (size_t k = 0; k < len; ++k) acc += s2x_buf[k] * xb[k];
            m_loc[a + b * rank] += acc;
          }
        }
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      {
        for (size_t a = 0; a < rank; ++a) {
          for (size_t b = 0; b <= a; ++b) meat_out[a + b * rank] += m_loc[a + b * rank];
        }
      }
    }
    for (size_t a = 0; a < rank; ++a) {
      for (size_t b = 0; b < a; ++b) meat_out[b + a * rank] = meat_out[a + b * rank];
    }
  } else if (n_cl > 0 && cl_codes != nullptr) {
    std::vector<double> scores(n_cl * rank, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (rank > 1 && n > 16384)
#endif
    for (size_t j = 0; j < rank; ++j) {
      const double* xj = X_cols[j];
      double* sj = scores.data() + j * n_cl;
      for (size_t i = 0; i < n; ++i) sj[cl_codes[i]] += score_res[i] * xj[i];
    }
    for (size_t a = 0; a < rank; ++a) {
      const double* sa = scores.data() + a * n_cl;
      for (size_t b = 0; b <= a; ++b) {
        const double* sb = scores.data() + b * n_cl;
        double acc = 0.0;
        for (size_t g = 0; g < n_cl; ++g) acc += sa[g] * sb[g];
        meat_out[a + b * rank] = acc;
        meat_out[b + a * rank] = acc;
      }
    }
  }
}

namespace {

struct DemeanState {
  size_t n = 0;
  size_t M = 0;
  int threads = 1;
  std::vector<double> Y;
  std::vector<double> w;
  bool has_w = false;
  std::vector<int32_t> cl_codes;
  int32_t n_cl = 0;
};

static void finalize_state(SEXP ptr) {
  auto* st = static_cast<DemeanState*>(R_ExternalPtrAddr(ptr));
  delete st;
  R_ClearExternalPtr(ptr);
}

static SEXP dbreg_fe_demean_impl(SEXP yx_list, SEXP fe_list, SEXP w_sexp, SEXP cl_sexp,
                                 SEXP tol_sexp, SEXP max_iter_sexp, SEXP threads_sexp) {
  size_t M = static_cast<size_t>(Rf_length(yx_list));
  size_t K = static_cast<size_t>(Rf_length(fe_list));
  size_t n = static_cast<size_t>(Rf_xlength(VECTOR_ELT(yx_list, 0)));
  double tol = Rf_asReal(tol_sexp);
  int max_iter = Rf_asInteger(max_iter_sexp);
  int threads = std::max(1, Rf_asInteger(threads_sexp));

  auto* st = new DemeanState();
  SEXP state_ptr = PROTECT(R_MakeExternalPtr(st, R_NilValue, R_NilValue));
  R_RegisterCFinalizerEx(state_ptr, finalize_state, TRUE);
  st->n = n;
  st->M = M;
  st->threads = threads;
  st->Y.resize(n * M);
  for (size_t m = 0; m < M; ++m) {
    SEXP col = VECTOR_ELT(yx_list, static_cast<R_xlen_t>(m));
    copy_numeric_sexp(col, st->Y.data() + m * n, n, "Outcome and regressor columns");
  }

  st->has_w = !Rf_isNull(w_sexp);
  const double* w_ptr = nullptr;
  if (st->has_w) {
    st->w.resize(n);
    copy_numeric_sexp(w_sexp, st->w.data(), n, "Weights column");
    w_ptr = st->w.data();
  }

  st->n_cl = 0;
  if (!Rf_isNull(cl_sexp)) {
    st->n_cl = encode_vector(cl_sexp, st->cl_codes);
  }

  std::vector<std::vector<int32_t>> codes(K);
  std::vector<int32_t> sizes(K);
  for (size_t k = 0; k < K; ++k) {
    sizes[k] = encode_vector(VECTOR_ELT(fe_list, static_cast<R_xlen_t>(k)), codes[k]);
  }

  int32_t nested_df = compute_nested_df(n, codes, sizes, st->cl_codes);

  std::vector<std::vector<double>> h, inv_h;
  build_inv_weights(n, codes, sizes, w_ptr, h, inv_h);

  double sum_w = static_cast<double>(n);
  if (w_ptr) {
    sum_w = 0.0;
    for (size_t i = 0; i < n; ++i) sum_w += w_ptr[i];
  }
  double tss = 0.0;
  std::vector<double> orig_ss(M, 0.0);
  std::vector<double> raw_ss(M, 0.0);
  if (sum_w > 0.0) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(std::min<int>(threads, static_cast<int>(M))) if (M > 1 && n > 8192)
#endif
    for (size_t m = 0; m < M; ++m) {
      double* ym = st->Y.data() + m * n;
      double s = 0.0;
      if (w_ptr) {
        for (size_t i = 0; i < n; ++i) s += w_ptr[i] * ym[i];
      } else {
        for (size_t i = 0; i < n; ++i) s += ym[i];
      }
      double mu = s / sum_w;
      double ss = 0.0;
      if (w_ptr) {
        for (size_t i = 0; i < n; ++i) {
          double d = ym[i] - mu;
          ss += w_ptr[i] * d * d;
        }
      } else {
        for (size_t i = 0; i < n; ++i) {
          double d = ym[i] - mu;
          ss += d * d;
        }
      }
      orig_ss[m] = ss;
      raw_ss[m] = ss + sum_w * mu * mu;
      if (m == 0) tss = ss;
      if (ss > 0.0 && std::abs(mu) > 1e3 * std::sqrt(ss / sum_w)) {
        for (size_t i = 0; i < n; ++i) ym[i] -= mu;
      }
    }
  }

  int iters = 0;
  bool converged = demean_matrix_inplace(n, M, K, st->Y.data(), w_ptr, codes, sizes, h, inv_h,
                                         tol, max_iter, threads, iters);

  SEXP cross_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(M), static_cast<int>(M)));
  double* cross = REAL(cross_sexp);
  std::fill(cross, cross + M * M, 0.0);
  if (M > 0 && n > 0) {
    constexpr size_t BLK = 1024;
#ifdef _OPENMP
#pragma omp parallel num_threads(threads) if (n > 50000)
#endif
    {
      std::vector<double> c_loc(M * M, 0.0);
      std::vector<double> wy_buf(w_ptr ? BLK : 0);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
      for (size_t i0 = 0; i0 < n; i0 += BLK) {
        size_t len = std::min(BLK, n - i0);
        for (size_t a = 0; a < M; ++a) {
          const double* ya = st->Y.data() + a * n + i0;
          if (w_ptr) {
            for (size_t k = 0; k < len; ++k) wy_buf[k] = w_ptr[i0 + k] * ya[k];
            for (size_t b = 0; b <= a; ++b) {
              const double* yb = st->Y.data() + b * n + i0;
              double acc = 0.0;
              for (size_t k = 0; k < len; ++k) acc += wy_buf[k] * yb[k];
              c_loc[a + b * M] += acc;
            }
          } else {
            for (size_t b = 0; b <= a; ++b) {
              const double* yb = st->Y.data() + b * n + i0;
              double acc = 0.0;
              for (size_t k = 0; k < len; ++k) acc += ya[k] * yb[k];
              c_loc[a + b * M] += acc;
            }
          }
        }
      }
#ifdef _OPENMP
#pragma omp critical
#endif
      {
        for (size_t a = 0; a < M; ++a) {
          for (size_t b = 0; b <= a; ++b) cross[a + b * M] += c_loc[a + b * M];
        }
      }
    }
    for (size_t a = 0; a < M; ++a) {
      for (size_t b = 0; b < a; ++b) cross[b + a * M] = cross[a + b * M];
    }
  }
  for (size_t m = 1; m < M; ++m) {
    if (orig_ss[m] <= 1e-24 * std::max(raw_ss[m], 1e-30) ||
        cross[m + m * M] <= 1e-12 * std::max(orig_ss[m], 1e-30)) {
      for (size_t k = 0; k < M; ++k) {
        cross[m + k * M] = 0.0;
        cross[k + m * M] = 0.0;
      }
    }
  }

  SEXP levels_sexp = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K)));
  for (size_t k = 0; k < K; ++k) REAL(levels_sexp)[k] = static_cast<double>(sizes[k]);

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 8));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 8));
  SET_STRING_ELT(names, 0, Rf_mkChar("cross"));
  SET_STRING_ELT(names, 1, Rf_mkChar("n_fe_levels"));
  SET_STRING_ELT(names, 2, Rf_mkChar("iterations"));
  SET_STRING_ELT(names, 3, Rf_mkChar("converged"));
  SET_STRING_ELT(names, 4, Rf_mkChar("n_clusters"));
  SET_STRING_ELT(names, 5, Rf_mkChar("tss"));
  SET_STRING_ELT(names, 6, Rf_mkChar("state"));
  SET_STRING_ELT(names, 7, Rf_mkChar("nested_df"));
  Rf_setAttrib(out, R_NamesSymbol, names);
  SET_VECTOR_ELT(out, 0, cross_sexp);
  SET_VECTOR_ELT(out, 1, levels_sexp);
  SET_VECTOR_ELT(out, 2, Rf_ScalarInteger(iters));
  SET_VECTOR_ELT(out, 3, Rf_ScalarLogical(converged));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(st->n_cl));
  SET_VECTOR_ELT(out, 5, Rf_ScalarReal(tss));
  SET_VECTOR_ELT(out, 6, state_ptr);
  SET_VECTOR_ELT(out, 7, Rf_ScalarInteger(nested_df));

  UNPROTECT(5);
  return out;
}

static SEXP dbreg_fe_meat_impl(SEXP state_ptr, SEXP kept_idx_sexp, SEXP beta_sexp, SEXP is_cluster_sexp) {
  auto* st = static_cast<DemeanState*>(R_ExternalPtrAddr(state_ptr));
  if (!st) throw std::runtime_error("DemeanState has already been released.");
  size_t n = st->n;
  size_t P = static_cast<size_t>(Rf_length(kept_idx_sexp));
  const int* kept = INTEGER(kept_idx_sexp);
  const double* beta = REAL(beta_sexp);
  bool is_cluster = Rf_asLogical(is_cluster_sexp);
  const double* w_ptr = st->has_w ? st->w.data() : nullptr;
  const double* y = st->Y.data();

  std::vector<const double*> x_cols(P);
  for (size_t j = 0; j < P; ++j) x_cols[j] = st->Y.data() + static_cast<size_t>(kept[j] - 1) * n;

  std::vector<double> score_res(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(st->threads) if (n > 32768)
#endif
  for (size_t i = 0; i < n; ++i) {
    double yhat = 0.0;
    for (size_t j = 0; j < P; ++j) {
      yhat += x_cols[j][i] * beta[j];
    }
    double r = y[i] - yhat;
    score_res[i] = w_ptr ? (w_ptr[i] * r) : r;
  }

  SEXP meat_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(P), static_cast<int>(P)));
  compute_sandwich_meat(
      n, P, x_cols.data(), score_res.data(),
      is_cluster, st->cl_codes.empty() ? nullptr : st->cl_codes.data(),
      static_cast<size_t>(st->n_cl), st->threads, REAL(meat_sexp));

  UNPROTECT(1);
  return meat_sexp;
}

}  // namespace

}  // namespace dbreg

extern "C" {

SEXP dbreg_fe_demean_cpp(SEXP yx_list, SEXP fe_list, SEXP w_sexp, SEXP cl_sexp,
                         SEXP tol_sexp, SEXP max_iter_sexp, SEXP threads_sexp) {
  char err_buf[512];
  err_buf[0] = '\0';
  try {
    return dbreg::dbreg_fe_demean_impl(yx_list, fe_list, w_sexp, cl_sexp,
                                       tol_sexp, max_iter_sexp, threads_sexp);
  } catch (const std::exception& e) {
    std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
  }
  Rf_error("%s", err_buf);
  return R_NilValue;
}

SEXP dbreg_fe_meat_cpp(SEXP state_ptr, SEXP kept_idx_sexp, SEXP beta_sexp, SEXP is_cluster_sexp) {
  char err_buf[512];
  err_buf[0] = '\0';
  try {
    return dbreg::dbreg_fe_meat_impl(state_ptr, kept_idx_sexp, beta_sexp, is_cluster_sexp);
  } catch (const std::exception& e) {
    std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
  }
  Rf_error("%s", err_buf);
  return R_NilValue;
}

SEXP dbreg_fe_demean_matrix_cpp(SEXP y_mat_sexp, SEXP fe_list, SEXP w_sexp,
                                SEXP tol_sexp, SEXP max_iter_sexp, SEXP threads_sexp) {
  char err_buf[512];
  err_buf[0] = '\0';
  try {
    size_t n = static_cast<size_t>(Rf_nrows(y_mat_sexp));
    size_t M = static_cast<size_t>(Rf_ncols(y_mat_sexp));
    size_t K = static_cast<size_t>(Rf_length(fe_list));
    double tol = Rf_asReal(tol_sexp);
    int max_iter = Rf_asInteger(max_iter_sexp);
    int threads = std::max(1, Rf_asInteger(threads_sexp));

    std::vector<double> w_vec;
    const double* w_ptr = nullptr;
    if (!Rf_isNull(w_sexp)) {
      w_vec.resize(n);
      dbreg::copy_numeric_sexp(w_sexp, w_vec.data(), n, "Weights column");
      w_ptr = w_vec.data();
    }

    std::vector<std::vector<int32_t>> codes(K);
    std::vector<int32_t> sizes(K);
    for (size_t k = 0; k < K; ++k) {
      sizes[k] = dbreg::encode_vector(VECTOR_ELT(fe_list, static_cast<R_xlen_t>(k)), codes[k]);
    }
    std::vector<std::vector<double>> h, inv_h;
    dbreg::build_inv_weights(n, codes, sizes, w_ptr, h, inv_h);

    if (TYPEOF(y_mat_sexp) != REALSXP) throw std::runtime_error("Y matrix must be double.");
    SEXP out_mat = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n), static_cast<int>(M)));
    if (n * M > 0) std::memcpy(REAL(out_mat), REAL(y_mat_sexp), n * M * sizeof(double));

    int iters = 0;
    bool converged = dbreg::demean_matrix_inplace(n, M, K, REAL(out_mat), w_ptr, codes, sizes, h, inv_h,
                                                  tol, max_iter, threads, iters);

    SEXP res = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP nms = PROTECT(Rf_allocVector(STRSXP, 2));
    SET_STRING_ELT(nms, 0, Rf_mkChar("Y"));
    SET_STRING_ELT(nms, 1, Rf_mkChar("converged"));
    Rf_setAttrib(res, R_NamesSymbol, nms);
    SET_VECTOR_ELT(res, 0, out_mat);
    SET_VECTOR_ELT(res, 1, Rf_ScalarLogical(converged));
    UNPROTECT(3);
    return res;
  } catch (const std::exception& e) {
    std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
  }
  Rf_error("%s", err_buf);
  return R_NilValue;
}

}  // extern "C"
