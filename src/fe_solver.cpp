#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

// Fast open-addressing hash map from uint64_t key -> int32_t dense id [0..G-1].
struct FastIdMap {
  std::vector<uint64_t> keys;
  std::vector<int32_t> vals;
  uint64_t mask = 0;
  bool has_zero = false;
  int32_t zero_val = -1;

  explicit FastIdMap(size_t expected) {
    size_t cap = 64;
    while (cap < expected * 2) cap <<= 1;
    keys.assign(cap, 0ULL);
    vals.assign(cap, -1);
    mask = cap - 1;
  }

  static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdULL;
    x ^= x >> 33;
    x *= 0xc4ceb9fe1a85ec53ULL;
    x ^= x >> 33;
    return x ? x : 1ULL;
  }

  void grow() {
    size_t old_cap = keys.size();
    std::vector<uint64_t> old_keys = std::move(keys);
    std::vector<int32_t> old_vals = std::move(vals);
    size_t new_cap = old_cap * 2;
    keys.assign(new_cap, 0ULL);
    vals.assign(new_cap, -1);
    mask = new_cap - 1;
    for (size_t i = 0; i < old_cap; ++i) {
      if (old_vals[i] >= 0) {
        size_t pos = static_cast<size_t>(mix64(old_keys[i])) & mask;
        while (vals[pos] >= 0) pos = (pos + 1) & mask;
        keys[pos] = old_keys[i];
        vals[pos] = old_vals[i];
      }
    }
  }

  inline int32_t get_or_insert(uint64_t k, int32_t& next_id) {
    if (k == 0ULL) {
      if (!has_zero) {
        has_zero = true;
        zero_val = next_id++;
      }
      return zero_val;
    }
    if (static_cast<size_t>(next_id) * 2 >= keys.size()) grow();
    size_t pos = static_cast<size_t>(mix64(k)) & mask;
    while (vals[pos] >= 0) {
      if (keys[pos] == k) return vals[pos];
      pos = (pos + 1) & mask;
    }
    keys[pos] = k;
    vals[pos] = next_id;
    return next_id++;
  }
};

static int32_t encode_vector(SEXP vec, std::vector<int32_t>& out) {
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

    // Check if double column contains contiguous finite integer IDs (within safe 52-bit range)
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

  Rf_error("Unsupported fixed-effect column type in C++ solver.");
  return 0;
}

static void build_inv_weights(
    size_t n, const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes, const double* w,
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

// One Gauss-Seidel MAP sweep over all K FEs for M columns simultaneously,
// parallelized across the M columns with OpenMP.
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

// Matrix-free Schur-complement PCG on the FE normal equations for K >= 2.
// Eliminates the largest FE family `big_k` exactly and solves S * u_rest = b_rest
// in parallel across the M columns using Block-Jacobi preconditioning.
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
  // Sort remaining FEs by descending cardinality so upper-triangular CSR rows stay sparse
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

  // Fast Path 1 (dense-to-CSR): R == 1 with G_rest <= 128, OR R >= 2 with G_rest <= 256,
  // OR (R == 1 && G_rest <= 4096) / (R >= 2 && G_rest <= 6000) ONLY when Schur assembly
  // work sum_g min(dg * R, G_rest)^2 / 2 <= 8 * n (prevents O(G_big * G_rest^2) blowup).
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
  if (!use_dense_csr && G_rest > 4096 && G_rest <= 250000) {
    head.assign(G_big + 1, 0);
    for (size_t i = 0; i < n; ++i) head[c_big[i] + 1]++;
    int64_t est_pairs = 0;
    const int64_t pair_cap = std::min<int64_t>(250000000LL, static_cast<int64_t>(n) * 20LL);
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

  if (use_dense_csr) {
    std::vector<double> S_dense(G_rest * G_rest, 0.0);
    // 1. Diagonal block D_rest
    for (size_t r = 0; r < R; ++r) {
      size_t off = rest_off[r];
      int32_t Gr = sizes[rest_k[r]];
      const double* hr = h[rest_k[r]].data();
      for (int32_t g = 0; g < Gr; ++g) {
        size_t u = off + static_cast<size_t>(g);
        S_dense[u * G_rest + u] = hr[g];
      }
    }
    // 2. Off-diagonal block E_rest (when R >= 2)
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
    // 3. Group observations by c_big[i] in 1 counting-sort pass to accumulate -C^T D_big^{-1} C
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
          int32_t start = head[g];
          int32_t end = head[g + 1];
          int32_t dg = end - start;
          double ih = ih_big[g];
          if (dg <= 0 || ih <= 0.0) continue;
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
                Sl[ua * G_rest + ub] -= prod;
                if (a != b) Sl[ub * G_rest + ua] -= prod;
              }
            }
          } else {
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
              double* row_ua = Sl + static_cast<size_t>(ua) * G_rest;
              for (size_t b = 0; b <= a; ++b) {
                int32_t ub = touched[b];
                double prod = va * acc[ub];
                row_ua[ub] -= prod;
                if (a != b) Sl[static_cast<size_t>(ub) * G_rest + static_cast<size_t>(ua)] -= prod;
              }
            }
            for (size_t a = 0; a < nt; ++a) acc[touched[a]] = 0.0;
          }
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
        int32_t start = head[g];
        int32_t end = head[g + 1];
        int32_t dg = end - start;
        double ih = ih_big[g];
        if (dg <= 0 || ih <= 0.0) continue;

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
              S_dense[ua * G_rest + ub] -= prod;
              if (a != b) S_dense[ub * G_rest + ua] -= prod;
            }
          }
        } else {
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
            double* row_ua = S_dense.data() + static_cast<size_t>(ua) * G_rest;
            for (size_t b = 0; b <= a; ++b) {
              int32_t ub = touched[b];
              double prod = va * acc[ub];
              row_ua[ub] -= prod;
              if (a != b) S_dense[static_cast<size_t>(ub) * G_rest + static_cast<size_t>(ua)] -= prod;
            }
          }
          for (size_t a = 0; a < nt; ++a) acc[touched[a]] = 0.0;
        }
      }
    }

    // 4. Compress S_dense into CSR (S_p, S_j, S_x), zeroing nested/redundant nullspace rows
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
  } else if (use_sparse_upper_csr) {
    // Sparse upper-triangular assembly of S = (D_rest + E_rest) - C^T D_big^{-1} C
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
    // 1. Diagonal block D_rest
    for (size_t r = 0; r < R; ++r) {
      size_t off = rest_off[r];
      int32_t Gr = sizes[rest_k[r]];
      const double* hr = h[rest_k[r]].data();
      for (int32_t g = 0; g < Gr; ++g) {
        int32_t u = static_cast<int32_t>(off + static_cast<size_t>(g));
        rows[u].push_back({u, hr[g]});
      }
    }
    // 2. Off-diagonal block E_rest (upper triangle u < v)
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
    // 3. Counting-sort observations by c_big[i] and accumulate -C^T D_big^{-1} C (upper triangle)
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
    // 4. Final compact into upper-triangular CSR, zeroing nested/redundant nullspace rows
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

  double target_sq = tol * tol;
  int max_it_used = 0;
  int all_converged = 1;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max : max_it_used) reduction(&& : all_converged) num_threads(std::min<int>(threads, static_cast<int>(M))) if (M > 1 && n > 4096)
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
    bool col_conv = false;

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
            if (v != static_cast<int32_t>(u)) {
              Ap_vec[v] += val * pu;
            }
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

    if (!col_conv) all_converged = 0;

    // Recover u_big = D_big^{-1} (b_big - C u_rest) and subtract from ym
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

static bool demean_matrix_inplace(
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
  std::vector<double> gsum;
  double prev_upd = 0.0;
  for (int it = 1; it <= std::min(3, max_iter); ++it) {
    iters = it;
    double upd = map_sweep(n, M, K, Y, w_ptr, codes, sizes, inv_h, gsum, threads);
    if (upd <= tol) {
      return true;
    }
    if (it >= 2 && prev_upd > 0.0 && upd > 0.20 * prev_upd) {
      break;
    }
    prev_upd = upd;
  }
  int pcg_iters = 0;
  bool conv = schur_pcg_demean(n, M, K, Y, w_ptr, codes, sizes, h, inv_h,
                               tol, max_iter, threads, pcg_iters);
  iters += pcg_iters;
  return conv;
}

// Solve dense symmetric positive-definite / semi-definite P x P system via pivoted Cholesky
static bool solve_small_sym(int P, const std::vector<double>& A_in, const std::vector<double>& b_in,
                            std::vector<double>& x_out, std::vector<double>& Ainv_out,
                            std::vector<int>& kept_out, double tol = 1e-10) {
  kept_out.clear();
  std::vector<double> d_orig(static_cast<size_t>(P), 0.0);
  for (int i = 0; i < P; ++i) d_orig[i] = A_in[i + i * P];

  // First pass: identify linearly independent columns in natural formula order (greedy Cholesky)
  std::vector<double> A = A_in;
  for (int k = 0; k < P; ++k) {
    double diag_k = A[k + k * P];
    double scale = (d_orig[k] > 0.0) ? (diag_k / d_orig[k]) : 0.0;
    if (scale <= tol || diag_k <= 0.0) {
      continue;
    }
    kept_out.push_back(k);
    double lkk = std::sqrt(diag_k);
    for (int i = k + 1; i < P; ++i) {
      double lik = A[i + k * P] / lkk;
      for (int j = k + 1; j <= i; ++j) {
        double ljk = A[j + k * P] / lkk;
        A[i + j * P] -= lik * ljk;
        A[j + i * P] = A[i + j * P];
      }
    }
  }

  int rank = static_cast<int>(kept_out.size());
  x_out.assign(static_cast<size_t>(P), 0.0);
  Ainv_out.assign(static_cast<size_t>(rank * rank), 0.0);
  if (rank == 0) return false;

  // Factor the kept rank x rank submatrix in natural order: L * L^T = A_kept
  std::vector<double> L(static_cast<size_t>(rank * rank), 0.0);
  for (int i = 0; i < rank; ++i) {
    int oi = kept_out[i];
    for (int j = 0; j <= i; ++j) {
      int oj = kept_out[j];
      double s = A_in[oi + oj * P];
      for (int p = 0; p < j; ++p) s -= L[i + p * rank] * L[j + p * rank];
      if (i == j) {
        L[i + i * rank] = std::sqrt(std::max(s, 1e-30));
      } else {
        L[i + j * rank] = s / L[j + j * rank];
      }
    }
  }

  // Solve L * y = b_kept, then L^T * z = y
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

  // Compute Ainv_out = (L L^T)^{-1} on the kept block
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

struct DemeanState {
  size_t n;
  size_t M;
  int threads;
  std::vector<double> Y;
  std::vector<double> w;
  bool has_w;
  std::vector<int32_t> cl_codes;
  int32_t n_cl;
};

static void finalize_state(SEXP ptr) {
  auto* st = static_cast<DemeanState*>(R_ExternalPtrAddr(ptr));
  delete st;
  R_ClearExternalPtr(ptr);
}

}  // namespace

extern "C" {

SEXP dbreg_fe_demean_cpp(SEXP yx_list, SEXP fe_list, SEXP w_sexp, SEXP cl_sexp,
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
    if (TYPEOF(col) == REALSXP) {
      std::memcpy(st->Y.data() + m * n, REAL(col), n * sizeof(double));
    } else if (TYPEOF(col) == INTSXP) {
      const int* p = INTEGER(col);
      double* dst = st->Y.data() + m * n;
      for (size_t i = 0; i < n; ++i) dst[i] = static_cast<double>(p[i]);
    } else {
      Rf_error("Outcome and regressor columns must be numeric.");
    }
  }

  st->has_w = !Rf_isNull(w_sexp);
  const double* w_ptr = nullptr;
  if (st->has_w) {
    st->w.resize(n);
    if (TYPEOF(w_sexp) == REALSXP) {
      std::memcpy(st->w.data(), REAL(w_sexp), n * sizeof(double));
    } else if (TYPEOF(w_sexp) == INTSXP) {
      const int* p = INTEGER(w_sexp);
      for (size_t i = 0; i < n; ++i) st->w[i] = static_cast<double>(p[i]);
    } else {
      Rf_error("Weights column must be numeric.");
    }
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

  // Exact O(n) nested FE degree-of-freedom calculation when clustered
  int32_t nested_df = 0;
  if (st->n_cl > 0) {
    const int32_t* cl = st->cl_codes.data();
    for (size_t k = 0; k < K; ++k) {
      int32_t G = sizes[k];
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
      if (is_nested && G > 1) {
        nested_df += (G - 1);
      }
    }
  }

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
      // Only pre-center by global mean when column has a large offset relative to its SD
      if (ss > 0.0 && std::abs(mu) > 1e3 * std::sqrt(ss / sum_w)) {
        for (size_t i = 0; i < n; ++i) ym[i] -= mu;
      }
    }
  }

  int iters = 0;
  bool converged = demean_matrix_inplace(n, M, K, st->Y.data(), w_ptr, codes, sizes, h, inv_h,
                                         tol, max_iter, threads, iters);

  // Compute cross = Y^T W Y
  SEXP cross_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(M), static_cast<int>(M)));
  double* cross = REAL(cross_sexp);
  std::fill(cross, cross + M * M, 0.0);
  for (size_t a = 0; a < M; ++a) {
    const double* ya = st->Y.data() + a * n;
    for (size_t b = 0; b <= a; ++b) {
      const double* yb = st->Y.data() + b * n;
      double acc = 0.0;
      if (w_ptr) {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : acc) num_threads(threads) if (n > 50000)
#endif
        for (size_t i = 0; i < n; ++i) acc += w_ptr[i] * ya[i] * yb[i];
      } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : acc) num_threads(threads) if (n > 50000)
#endif
        for (size_t i = 0; i < n; ++i) acc += ya[i] * yb[i];
      }
      cross[a + b * M] = acc;
      cross[b + a * M] = acc;
    }
  }
  // Zero out constant or FE-absorbed regressor columns so scale-relative QR drops them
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

SEXP dbreg_fe_meat_cpp(SEXP state_ptr, SEXP kept_idx_sexp, SEXP beta_sexp, SEXP is_cluster_sexp) {
  auto* st = static_cast<DemeanState*>(R_ExternalPtrAddr(state_ptr));
  if (!st) Rf_error("DemeanState has already been released.");
  size_t n = st->n;
  size_t P = static_cast<size_t>(Rf_length(kept_idx_sexp));
  const int* kept = INTEGER(kept_idx_sexp);
  const double* beta = REAL(beta_sexp);
  bool is_cluster = Rf_asLogical(is_cluster_sexp);
  const double* w_ptr = st->has_w ? st->w.data() : nullptr;
  const double* y = st->Y.data();

  std::vector<double> resid(n);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(st->threads) if (n > 32768)
#endif
  for (size_t i = 0; i < n; ++i) {
    double yhat = 0.0;
    for (size_t j = 0; j < P; ++j) {
      yhat += st->Y[static_cast<size_t>(kept[j] - 1) * n + i] * beta[j];
    }
    resid[i] = y[i] - yhat;
  }

  SEXP meat_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(P), static_cast<int>(P)));
  double* meat = REAL(meat_sexp);
  std::fill(meat, meat + P * P, 0.0);

  if (!is_cluster) {
    for (size_t a = 0; a < P; ++a) {
      const double* xa = st->Y.data() + static_cast<size_t>(kept[a] - 1) * n;
      for (size_t b = 0; b <= a; ++b) {
        const double* xb = st->Y.data() + static_cast<size_t>(kept[b] - 1) * n;
        double acc = 0.0;
        if (w_ptr) {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : acc) num_threads(st->threads) if (n > 32768)
#endif
          for (size_t i = 0; i < n; ++i) {
            double we = w_ptr[i] * resid[i];
            acc += we * we * xa[i] * xb[i];
          }
        } else {
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : acc) num_threads(st->threads) if (n > 32768)
#endif
          for (size_t i = 0; i < n; ++i) {
            double e = resid[i];
            acc += e * e * xa[i] * xb[i];
          }
        }
        meat[a + b * P] = acc;
        meat[b + a * P] = acc;
      }
    }
  } else {
    size_t G = static_cast<size_t>(st->n_cl);
    std::vector<double> scores(G * P, 0.0);
    const int32_t* cl = st->cl_codes.data();
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(st->threads) if (P > 1 && n > 16384)
#endif
    for (size_t j = 0; j < P; ++j) {
      const double* xj = st->Y.data() + static_cast<size_t>(kept[j] - 1) * n;
      double* sj = scores.data() + j * G;
      if (w_ptr) {
        for (size_t i = 0; i < n; ++i) sj[cl[i]] += w_ptr[i] * resid[i] * xj[i];
      } else {
        for (size_t i = 0; i < n; ++i) sj[cl[i]] += resid[i] * xj[i];
      }
    }
    for (size_t a = 0; a < P; ++a) {
      const double* sa = scores.data() + a * G;
      for (size_t b = 0; b <= a; ++b) {
        const double* sb = scores.data() + b * G;
        double acc = 0.0;
        for (size_t g = 0; g < G; ++g) acc += sa[g] * sb[g];
        meat[a + b * P] = acc;
        meat[b + a * P] = acc;
      }
    }
  }

  UNPROTECT(1);
  return meat_sexp;
}

// Fast C++17 / OpenMP HDFE-IRLS solver for dbglm() (Poisson, Binomial, Gaussian)
// Supports both row-level data and pre-compressed cell sufficient statistics (w = cell weight, y = cell mean response).
SEXP dbreg_glm_hdfe_irls_cpp(SEXP y_sexp, SEXP x_list, SEXP fe_list, SEXP w_sexp,
                             SEXP offset_sexp, SEXP cl_sexp, SEXP family_sexp,
                             SEXP vcov_sexp, SEXP tol_sexp, SEXP max_iter_sexp,
                             SEXP threads_sexp, SEXP fixef_rm_sexp, SEXP control_sexp) {
  size_t n = static_cast<size_t>(Rf_xlength(y_sexp));
  size_t P = static_cast<size_t>(Rf_length(x_list));
  size_t K = static_cast<size_t>(Rf_length(fe_list));
  int family_code = Rf_asInteger(family_sexp); // 1 = poisson(log), 2 = logit, 3 = gaussian, 4 = probit, 5 = cloglog
  int vcov_code = Rf_asInteger(vcov_sexp);     // 0 = iid, 1 = hc1, 2 = cluster
  double tol = Rf_asReal(tol_sexp);
  int max_iter = Rf_asInteger(max_iter_sexp);
  int threads = std::max(1, Rf_asInteger(threads_sexp));
  bool fixef_rm_perfect = Rf_asLogical(fixef_rm_sexp);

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

  auto copy_numeric_vec = [](SEXP s, double* dst, size_t len, const char* label) {
    if (TYPEOF(s) == REALSXP) {
      if (len > 0) std::memcpy(dst, REAL(s), len * sizeof(double));
    } else if (TYPEOF(s) == INTSXP) {
      const int* p = INTEGER(s);
      for (size_t i = 0; i < len; ++i) dst[i] = static_cast<double>(p[i]);
    } else if (TYPEOF(s) == LGLSXP) {
      const int* p = LOGICAL(s);
      for (size_t i = 0; i < len; ++i) dst[i] = static_cast<double>(p[i]);
    } else {
      Rf_error("%s must be numeric.", label);
    }
  };

  std::vector<double> y_in(n);
  copy_numeric_vec(y_sexp, y_in.data(), n, "Outcome column");

  std::vector<double> w_prior(n, 1.0);
  if (!Rf_isNull(w_sexp)) {
    copy_numeric_vec(w_sexp, w_prior.data(), n, "Weights column");
  }

  std::vector<double> off_in(n, 0.0);
  if (!Rf_isNull(offset_sexp)) {
    copy_numeric_vec(offset_sexp, off_in.data(), n, "Offset column");
  }

  std::vector<double> X_in(n * P);
  for (size_t j = 0; j < P; ++j) {
    SEXP col = VECTOR_ELT(x_list, static_cast<R_xlen_t>(j));
    copy_numeric_vec(col, X_in.data() + j * n, n, "Regressor column");
  }

  std::vector<std::vector<int32_t>> raw_codes(K);
  std::vector<int32_t> raw_sizes(K);
  for (size_t k = 0; k < K; ++k) {
    raw_sizes[k] = encode_vector(VECTOR_ELT(fe_list, static_cast<R_xlen_t>(k)), raw_codes[k]);
  }

  std::vector<int32_t> raw_cl;
  if (!Rf_isNull(cl_sexp)) {
    encode_vector(cl_sexp, raw_cl);
  }

  // Optional separation / perfect-fit trimming for Poisson/Binomial with FEs
  const bool is_binomial = (family_code == 2 || family_code == 4 || family_code == 5);
  std::vector<uint8_t> keep_row(n, 1);
  if (fixef_rm_perfect && K > 0 && (family_code == 1 || is_binomial)) {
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
          g_wy[ck[i]] += w_prior[i] * y_in[i];
          g_w[ck[i]] += w_prior[i];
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

  // Compact active observations if any were dropped
  std::vector<size_t> active_idx;
  active_idx.reserve(n);
  for (size_t i = 0; i < n; ++i) {
    if (keep_row[i] && w_prior[i] > 0.0) active_idx.push_back(i);
  }
  size_t na = active_idx.size();
  if (na == 0) Rf_error("No active observations remaining after filtering.");

  std::vector<double> y, w, offset, X;
  std::vector<std::vector<int32_t>> codes(K);
  std::vector<int32_t> sizes(K, 0);
  if (na == n && !fixef_rm_perfect) {
    y = std::move(y_in);
    w = std::move(w_prior);
    offset = std::move(off_in);
    X = std::move(X_in);
    codes = std::move(raw_codes);
    sizes = std::move(raw_sizes);
  } else {
    y.resize(na);
    w.resize(na);
    offset.resize(na);
    X.resize(na * P);
    for (size_t i = 0; i < na; ++i) {
      size_t src = active_idx[i];
      y[i] = y_in[src];
      w[i] = w_prior[src];
      offset[i] = off_in[src];
    }
    for (size_t j = 0; j < P; ++j) {
      const double* src_col = X_in.data() + j * n;
      double* dst_col = X.data() + j * na;
      for (size_t i = 0; i < na; ++i) dst_col[i] = src_col[active_idx[i]];
    }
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
  }

  std::vector<int32_t> cl_codes;
  int32_t n_cl = 0;
  int32_t nested_df = 0;
  if (!raw_cl.empty()) {
    cl_codes.resize(na);
    int32_t max_raw_cl = 0;
    for (size_t i = 0; i < n; ++i) if (raw_cl[i] + 1 > max_raw_cl) max_raw_cl = raw_cl[i] + 1;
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
    for (size_t k = 0; k < K; ++k) {
      int32_t G = sizes[k];
      std::vector<int32_t> fe_cl(static_cast<size_t>(G), -1);
      bool is_nested = true;
      for (size_t i = 0; i < na; ++i) {
        int32_t g = codes[k][i];
        int32_t c = cl_codes[i];
        if (fe_cl[g] < 0) fe_cl[g] = c;
        else if (fe_cl[g] != c) { is_nested = false; break; }
      }
      if (is_nested && G > 1) nested_df += (G - 1);
    }
  }

  // Initialize mu and eta (using FE group mean for k=0 when K > 0 for fast warm start!)
  double sum_w = 0.0, sum_wy = 0.0;
  for (size_t i = 0; i < na; ++i) {
    sum_w += w[i];
    sum_wy += w[i] * y[i];
  }
  double y_mean = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;

  std::vector<double> eta(na, 0.0);
  std::vector<double> mu(na, 0.0);

  if (K > 0 && (family_code == 1 || is_binomial)) {
    // Warm-start eta from the first fixed effect's conditional mean (strictly in span(F_1))
    int32_t G0 = sizes[0];
    std::vector<double> g_wy(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w(static_cast<size_t>(G0), 0.0);
    std::vector<double> g_w_off(static_cast<size_t>(G0), 0.0);
    const int32_t* c0 = codes[0].data();
    for (size_t i = 0; i < na; ++i) {
      g_wy[c0[i]] += w[i] * y[i];
      g_w[c0[i]] += w[i];
      if (family_code == 1) g_w_off[c0[i]] += w[i] * std::exp(offset[i]);
    }
    std::vector<double> g_alpha(static_cast<size_t>(G0), 0.0);
    for (int32_t g = 0; g < G0; ++g) {
      if (family_code == 1) {
        double m_g = (g_wy[g] > 0.0 && g_w_off[g] > 0.0) ? (g_wy[g] / g_w_off[g]) : std::max(y_mean, 1e-3);
        g_alpha[g] = std::log(std::max(m_g, 1e-10));
      } else {
        double p_g = (g_w[g] > 0.0) ? (g_wy[g] / g_w[g]) : y_mean;
        p_g = std::min(std::max(p_g, 1e-4), 1.0 - 1e-4);
        if (family_code == 2) {
          g_alpha[g] = std::log(p_g / (1.0 - p_g));
        } else if (family_code == 4) {
          g_alpha[g] = 0.62665706865775 * std::log(p_g / (1.0 - p_g));
        } else {
          g_alpha[g] = std::log(-std::log(1.0 - p_g));
        }
      }
    }
    for (size_t i = 0; i < na; ++i) {
      eta[i] = offset[i] + g_alpha[c0[i]];
    }
  } else {
    for (size_t i = 0; i < na; ++i) {
      eta[i] = offset[i];
    }
  }

  auto eval_deviance_and_weights = [&](std::vector<double>& W_irls, std::vector<double>& z_resid) -> double {
    double dev = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : dev) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) {
      double ei = eta[i];
      double wi = w[i];
      double yi = y[i];
      if (family_code == 1) {
        ei = std::min(std::max(ei, -35.0), 35.0);
        double mui = std::exp(ei);
        mu[i] = mui;
        W_irls[i] = std::max(wi * mui, 1e-30);
        z_resid[i] = (yi - mui) / std::max(mui, 1e-30);
        double term = (yi > 0.0) ? (yi * (std::log(yi) - ei)) : 0.0;
        dev += 2.0 * wi * (term - (yi - mui));
      } else if (family_code == 2) {
        ei = std::min(std::max(ei, -30.0), 30.0);
        double pi = 1.0 / (1.0 + std::exp(-ei));
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-12);
        W_irls[i] = wi * v;
        z_resid[i] = (yi - pi) / v;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / std::max(pi, 1e-15))) : 0.0;
        double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / std::max(1.0 - pi, 1e-15))) : 0.0;
        dev += 2.0 * wi * (d1 + d2);
      } else if (family_code == 4) {
        ei = std::min(std::max(ei, -8.0), 8.0);
        double pi = 0.5 * std::erfc(-ei * 0.70710678118654752440);
        pi = std::min(std::max(pi, 1e-15), 1.0 - 1e-15);
        double phi = 0.39894228040143267794 * std::exp(-0.5 * ei * ei);
        phi = std::max(phi, 1e-15);
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-15);
        W_irls[i] = std::max(wi * (phi * phi) / v, 1e-30);
        z_resid[i] = (yi - pi) / phi;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / pi)) : 0.0;
        double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / (1.0 - pi))) : 0.0;
        dev += 2.0 * wi * (d1 + d2);
      } else if (family_code == 5) {
        ei = std::min(std::max(ei, -30.0), 3.5);
        double exp_e = std::exp(ei);
        double one_minus_p = std::exp(-exp_e);
        double pi = 1.0 - one_minus_p;
        pi = std::min(std::max(pi, 1e-15), 1.0 - 1e-15);
        double dmu = std::max(one_minus_p * exp_e, 1e-15);
        mu[i] = pi;
        double v = std::max(pi * (1.0 - pi), 1e-15);
        W_irls[i] = std::max(wi * (dmu * dmu) / v, 1e-30);
        z_resid[i] = (yi - pi) / dmu;
        double d1 = (yi > 0.0) ? (yi * std::log(yi / pi)) : 0.0;
        double d2 = (yi < 1.0) ? ((1.0 - yi) * std::log((1.0 - yi) / (1.0 - pi))) : 0.0;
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
  size_t M_work = P + 1;
  std::vector<double> Y_work(na * M_work, 0.0);

  std::vector<double> beta(P, 0.0);
  std::vector<double> XtWX_inv;
  std::vector<int> kept_idx;

  double dev_old = eval_deviance_and_weights(W_irls, z_resid);
  double rel_change = 1.0;
  bool converged = false;
  int outer_iters = 0;
  int sep_rounds = 0;

  std::vector<std::vector<double>> h, inv_h;

  for (int it = 1; it <= max_iter; ++it) {
    outer_iters = it;
    double inner_tol = (K > 0) ? std::max(std::min(fe_tol, tol * 1e-3), std::min(1e-5, rel_change * rel_change)) : fe_tol;

    std::memcpy(Y_work.data(), z_resid.data(), na * sizeof(double));
    if (P > 0) std::memcpy(Y_work.data() + na, X.data(), na * P * sizeof(double));
    if (K > 0) {
      build_inv_weights(na, codes, sizes, W_irls.data(), h, inv_h);
      int inner_it = 0;
      demean_matrix_inplace(na, M_work, K, Y_work.data(), W_irls.data(), codes, sizes, h, inv_h,
                            inner_tol, fe_max_iter, threads, inner_it);
    }

    // Assemble P x P weighted normal equations: A = X_tilde^T W_irls X_tilde, b = X_tilde^T W_irls z_tilde
    std::vector<double> A(P * P, 0.0);
    std::vector<double> b_rhs(P, 0.0);
    const double* z_tilde = Y_work.data();
    for (size_t a = 0; a < P; ++a) {
      const double* xa = Y_work.data() + (a + 1) * na;
      double sb = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sb) num_threads(threads) if (na > 32768)
#endif
      for (size_t i = 0; i < na; ++i) sb += W_irls[i] * xa[i] * z_tilde[i];
      b_rhs[a] = sb;
      for (size_t b = 0; b <= a; ++b) {
        const double* xb = Y_work.data() + (b + 1) * na;
        double sa = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sa) num_threads(threads) if (na > 32768)
#endif
        for (size_t i = 0; i < na; ++i) sa += W_irls[i] * xa[i] * xb[i];
        A[a + b * P] = sa;
        A[b + a * P] = sa;
      }
    }
    // Zero out regressors absorbed by fixed effects (relative to pre-demeaned weighted variance)
    if (K > 0) {
      double sum_wi = 0.0;
      for (size_t i = 0; i < na; ++i) sum_wi += W_irls[i];
      double inv_sw = (sum_wi > 0.0) ? (1.0 / sum_wi) : 0.0;
      for (size_t a = 0; a < P; ++a) {
        const double* xraw = X.data() + a * na;
        double sx = 0.0;
        for (size_t i = 0; i < na; ++i) sx += W_irls[i] * xraw[i];
        double mx = sx * inv_sw;
        double orig_var = 0.0;
        for (size_t i = 0; i < na; ++i) {
          double d = xraw[i] - mx;
          orig_var += W_irls[i] * d * d;
        }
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

    std::vector<double> delta_beta;
    solve_small_sym(static_cast<int>(P), A, b_rhs, delta_beta, XtWX_inv, kept_idx, collin_tol);

    double max_score = 0.0;
    for (int idx : kept_idx) {
      double sc = std::abs(b_rhs[static_cast<size_t>(idx)]);
      if (sc > max_score) max_score = sc;
    }

    std::vector<double> eta_prev = eta;
    std::vector<double> delta_eta(na);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) {
      double x_db = 0.0;
      for (size_t j = 0; j < P; ++j) {
        x_db += Y_work[(j + 1) * na + i] * delta_beta[j];
      }
      delta_eta[i] = (z_resid[i] - z_tilde[i]) + x_db;
      eta[i] = eta_prev[i] + delta_eta[i];
    }

    double dev_new = eval_deviance_and_weights(W_irls, z_resid);
    int halvings = 0;
    while ((!std::isfinite(dev_new) || dev_new > dev_old + 1e-6 * (1.0 + std::abs(dev_old))) && halvings < step_max_halvings) {
      halvings++;
      double step = std::pow(0.5, halvings);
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
    // Only prunes observations whose eta has monotonically diverged past extreme bounds
    // (mu < 1.5e-8 or 1 - mu < 3.7e-11) with active outward movement (|delta_eta| > 0.25).
    if (fixef_rm_perfect && K > 0 && (family_code == 1 || is_binomial) &&
        it >= 8 && sep_rounds < 15 && !(rel_change < tol && max_db < tol * 10.0)) {
      const double eta_lo = (family_code == 4) ? -7.5 : -18.0;
      const double eta_hi = (family_code == 4) ? 7.5 : ((family_code == 5) ? 3.2 : 18.0);
      size_t n_sep_now = 0;
      for (size_t i = 0; i < na; ++i) {
        double de = eta[i] - eta_prev[i];
        bool sep = (y[i] <= 0.0 && eta[i] < eta_lo && de < -0.25) ||
                   (is_binomial && y[i] >= 1.0 && eta[i] > eta_hi && de > 0.25);
        if (sep) {
          keep_row[active_idx[i]] = 0;
          n_sep_now++;
        }
      }
      if (n_sep_now > 0) {
        // Cascade 1D group-sum pruning after removing jointly-separated rows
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
              g_wy[ck[i]] += w_prior[i] * y_in[i];
              g_w[ck[i]] += w_prior[i];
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
        // Compact surviving active rows while preserving their warm-started eta
        std::vector<size_t> new_active_idx;
        std::vector<double> new_eta;
        new_active_idx.reserve(na);
        new_eta.reserve(na);
        for (size_t i = 0; i < na; ++i) {
          size_t orig = active_idx[i];
          if (keep_row[orig] && w_prior[orig] > 0.0) {
            new_active_idx.push_back(orig);
            new_eta.push_back(eta[i]);
          }
        }
        if (new_active_idx.empty()) Rf_error("No active observations remaining after separation trimming.");
        active_idx.swap(new_active_idx);
        eta.swap(new_eta);
        na = active_idx.size();
        y.resize(na);
        w.resize(na);
        offset.resize(na);
        mu.resize(na);
        W_irls.resize(na);
        z_resid.resize(na);
        Y_work.resize(na * M_work);
        X.resize(na * P);
        sum_w = 0.0;
        sum_wy = 0.0;
        for (size_t i = 0; i < na; ++i) {
          size_t src = active_idx[i];
          y[i] = y_in[src];
          w[i] = w_prior[src];
          offset[i] = off_in[src];
          sum_w += w[i];
          sum_wy += w[i] * y[i];
        }
        y_mean = (sum_w > 0.0) ? (sum_wy / sum_w) : 0.5;
        for (size_t j = 0; j < P; ++j) {
          const double* src_col = X_in.data() + j * n;
          double* dst_col = X.data() + j * na;
          for (size_t i = 0; i < na; ++i) dst_col[i] = src_col[active_idx[i]];
        }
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
        if (!raw_cl.empty()) {
          cl_codes.resize(na);
          int32_t max_raw_cl = 0;
          for (size_t i = 0; i < n; ++i) if (raw_cl[i] + 1 > max_raw_cl) max_raw_cl = raw_cl[i] + 1;
          std::vector<int32_t> remap(static_cast<size_t>(max_raw_cl), -1);
          n_cl = 0;
          for (size_t i = 0; i < na; ++i) {
            int32_t old_c = raw_cl[active_idx[i]];
            int32_t id = remap[old_c];
            if (id < 0) {
              id = n_cl++;
              remap[old_c] = id;
            }
            cl_codes[i] = id;
          }
          nested_df = 0;
          for (size_t k = 0; k < K; ++k) {
            int32_t G = sizes[k];
            std::vector<int32_t> fe_cl(static_cast<size_t>(G), -1);
            bool is_nested = true;
            for (size_t i = 0; i < na; ++i) {
              int32_t g = codes[k][i];
              int32_t c = cl_codes[i];
              if (fe_cl[g] < 0) fe_cl[g] = c;
              else if (fe_cl[g] != c) { is_nested = false; break; }
            }
            if (is_nested && G > 1) nested_df += (G - 1);
          }
        }
        dev_old = eval_deviance_and_weights(W_irls, z_resid);
        rel_change = 1.0;
        sep_rounds++;
        continue;
      }
    }

    bool conv_now = (rel_change < tol && max_db < tol * 10.0) ||
                    (K == 0 && !kept_idx.empty() && max_score <= score_tol && max_db < tol * 10.0);
    if (conv_now && (step_max_halvings == 0 || halvings < step_max_halvings)) {
      // Re-evaluate X_tilde and Fisher information A = X_tilde^T W_irls X_tilde at the final converged W_irls
      std::memcpy(Y_work.data(), z_resid.data(), na * sizeof(double));
      if (P > 0) std::memcpy(Y_work.data() + na, X.data(), na * P * sizeof(double));
      if (K > 0) {
        build_inv_weights(na, codes, sizes, W_irls.data(), h, inv_h);
        int inner_it = 0;
        demean_matrix_inplace(na, M_work, K, Y_work.data(), W_irls.data(), codes, sizes, h, inv_h,
                              std::min(fe_tol, tol * 1e-3), fe_max_iter, threads, inner_it);
      }
      std::fill(A.begin(), A.end(), 0.0);
      std::fill(b_rhs.begin(), b_rhs.end(), 0.0);
      for (size_t a = 0; a < P; ++a) {
        const double* xa = Y_work.data() + (a + 1) * na;
        double sb = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sb) num_threads(threads) if (na > 32768)
#endif
        for (size_t i = 0; i < na; ++i) sb += W_irls[i] * xa[i] * Y_work[i];
        b_rhs[a] = sb;
        for (size_t b = 0; b <= a; ++b) {
          const double* xb = Y_work.data() + (b + 1) * na;
          double sa = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : sa) num_threads(threads) if (na > 32768)
#endif
          for (size_t i = 0; i < na; ++i) sa += W_irls[i] * xa[i] * xb[i];
          A[a + b * P] = sa;
          A[b + a * P] = sa;
        }
      }
      if (K > 0) {
        double sum_wi = 0.0;
        for (size_t i = 0; i < na; ++i) sum_wi += W_irls[i];
        double inv_sw = (sum_wi > 0.0) ? (1.0 / sum_wi) : 0.0;
        for (size_t a = 0; a < P; ++a) {
          const double* xraw = X.data() + a * na;
          double sx = 0.0;
          for (size_t i = 0; i < na; ++i) sx += W_irls[i] * xraw[i];
          double mx = sx * inv_sw;
          double orig_var = 0.0;
          for (size_t i = 0; i < na; ++i) {
            double d = xraw[i] - mx;
            orig_var += W_irls[i] * d * d;
          }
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
      std::vector<double> db_final;
      solve_small_sym(static_cast<int>(P), A, b_rhs, db_final, XtWX_inv, kept_idx, collin_tol);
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
  if (rank > 0) {
    std::memcpy(REAL(bread_sexp), XtWX_inv.data(), rank * rank * sizeof(double));
  }

  SEXP meat_sexp = R_NilValue;
  if (vcov_code == 1 || vcov_code == 2) {
    meat_sexp = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(rank), static_cast<int>(rank)));
    double* meat = REAL(meat_sexp);
    std::fill(meat, meat + rank * rank, 0.0);
    // Score residual for canonical links: w_i * (y_i - mu_i) = W_irls[i] * z_resid[i]
    std::vector<double> s_res(na);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (na > 32768)
#endif
    for (size_t i = 0; i < na; ++i) s_res[i] = W_irls[i] * z_resid[i];

    if (vcov_code == 1) {
      for (size_t a = 0; a < rank; ++a) {
        const double* xa = Y_work.data() + (static_cast<size_t>(kept_idx[a]) + 1) * na;
        for (size_t b = 0; b <= a; ++b) {
          const double* xb = Y_work.data() + (static_cast<size_t>(kept_idx[b]) + 1) * na;
          double acc = 0.0;
#ifdef _OPENMP
#pragma omp parallel for reduction(+ : acc) num_threads(threads) if (na > 32768)
#endif
          for (size_t i = 0; i < na; ++i) {
            double sr = s_res[i];
            acc += sr * sr * xa[i] * xb[i];
          }
          meat[a + b * rank] = acc;
          meat[b + a * rank] = acc;
        }
      }
    } else if (vcov_code == 2 && n_cl > 0) {
      size_t G = static_cast<size_t>(n_cl);
      std::vector<double> scores(G * rank, 0.0);
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(threads) if (rank > 1 && na > 16384)
#endif
      for (size_t j = 0; j < rank; ++j) {
        const double* xj = Y_work.data() + (static_cast<size_t>(kept_idx[j]) + 1) * na;
        double* sj = scores.data() + j * G;
        for (size_t i = 0; i < na; ++i) sj[cl_codes[i]] += s_res[i] * xj[i];
      }
      for (size_t a = 0; a < rank; ++a) {
        const double* sa = scores.data() + a * G;
        for (size_t b = 0; b <= a; ++b) {
          const double* sb = scores.data() + b * G;
          double acc = 0.0;
          for (size_t g = 0; g < G; ++g) acc += sa[g] * sb[g];
          meat[a + b * rank] = acc;
          meat[b + a * rank] = acc;
        }
      }
    }
  }

  SEXP levels_sexp = PROTECT(Rf_allocVector(REALSXP, static_cast<R_xlen_t>(K)));
  for (size_t k = 0; k < K; ++k) REAL(levels_sexp)[k] = static_cast<double>(sizes[k]);

  // Compute null deviance and log-likelihood
  double null_dev = 0.0;
  double loglik = 0.0;
  double sum_log_w = 0.0;
  for (size_t i = 0; i < na; ++i) {
    double wi = w[i];
    double yi = y[i];
    if (wi > 0.0) sum_log_w += std::log(wi);
    if (family_code == 1) {
      double mui0 = has_intercept_or_fe ? std::max(y_mean, 1e-30) : std::exp(std::min(std::max(offset[i], -35.0), 35.0));
      double term = (yi > 0.0) ? (yi * std::log(yi / mui0)) : 0.0;
      null_dev += 2.0 * wi * (term - (yi - mui0));
      double eta_i = std::min(std::max(eta[i], -35.0), 35.0);
      double mu_i = std::exp(eta_i);
      loglik += wi * (yi * eta_i - mu_i - std::lgamma(yi + 1.0));
    } else if (is_binomial) {
      double pi0;
      if (has_intercept_or_fe) {
        pi0 = std::min(std::max(y_mean, 1e-15), 1.0 - 1e-15);
      } else {
        double e0 = offset[i];
        if (family_code == 2) {
          e0 = std::min(std::max(e0, -30.0), 30.0);
          pi0 = 1.0 / (1.0 + std::exp(-e0));
        } else if (family_code == 4) {
          e0 = std::min(std::max(e0, -8.0), 8.0);
          pi0 = 0.5 * std::erfc(-e0 * 0.70710678118654752440);
        } else {
          e0 = std::min(std::max(e0, -30.0), 3.5);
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
      double r = yi - (has_intercept_or_fe ? y_mean : offset[i]);
      null_dev += wi * r * r;
    }
  }
  if (family_code == 3) {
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
    for (size_t i = 0; i < n; ++i) LOGICAL(keep_sexp)[i] = (keep_row[i] && w_prior[i] > 0.0) ? TRUE : FALSE;
  }
  SET_VECTOR_ELT(out, 11, keep_sexp);
  SET_VECTOR_ELT(out, 12, Rf_ScalarReal(loglik));

  UNPROTECT((vcov_code == 1 || vcov_code == 2) ? 8 : 7);
  return out;
}

static const R_CallMethodDef CallEntries[] = {
  {"dbreg_fe_demean_cpp",     (DL_FUNC) &dbreg_fe_demean_cpp,     7},
  {"dbreg_fe_meat_cpp",       (DL_FUNC) &dbreg_fe_meat_cpp,       4},
  {"dbreg_glm_hdfe_irls_cpp", (DL_FUNC) &dbreg_glm_hdfe_irls_cpp, 13},
  {NULL, NULL, 0}
};

void R_init_dbreg(DllInfo* dll) {
  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
}

}  // extern "C"
