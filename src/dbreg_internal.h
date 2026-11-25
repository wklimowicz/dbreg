#ifndef DBREG_INTERNAL_H
#define DBREG_INTERNAL_H

#ifndef R_NO_REMAP
#define R_NO_REMAP
#endif

#include <R.h>
#include <Rinternals.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace dbreg {

enum class GlmFamily : int {
  Poisson = 1,
  Logit = 2,
  Gaussian = 3,
  Probit = 4,
  Cloglog = 5
};

enum class VcovType : int {
  IID = 0,
  HC1 = 1,
  Cluster = 2
};

// Open-addressing hash map from uint64_t key -> int32_t dense id [0..G-1].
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

// Shared helpers implemented in hdfe_demean.cpp
int32_t encode_vector(SEXP vec, std::vector<int32_t>& out);

int32_t compute_nested_df(
    size_t n,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<int32_t>& cl_codes);

void build_inv_weights(
    size_t n,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const double* w,
    std::vector<std::vector<double>>& h,
    std::vector<std::vector<double>>& inv_h);

bool demean_matrix_inplace(
    size_t n, size_t M, size_t K,
    double* Y, const double* w_ptr,
    const std::vector<std::vector<int32_t>>& codes,
    const std::vector<int32_t>& sizes,
    const std::vector<std::vector<double>>& h,
    const std::vector<std::vector<double>>& inv_h,
    double tol, int max_iter, int threads, int& iters);

bool solve_small_sym(
    int P,
    const std::vector<double>& A_in,
    const std::vector<double>& b_in,
    std::vector<double>& x_out,
    std::vector<double>& Ainv_out,
    std::vector<int>& kept_out,
    double tol = 1e-10);

struct PsdChol {
  int N = 0;
  int rank = 0;
  std::vector<int> kept;
  std::vector<double> L;  // rank x rank lower-triangular, column-major

  void factor(int n_dim, const double* A_col_or_row_sym, double tol = 1e-12);
  void solve(const double* rhs, double* x_out) const;
};

void compute_sandwich_meat(
    size_t n,
    size_t rank,
    const double* const* X_cols,
    const double* score_res,
    bool is_cluster,
    const int32_t* cl_codes,
    size_t n_cl,
    int threads,
    double* meat_out);

inline const double* sexp_double_ptr(SEXP s, size_t len, std::vector<double>& fallback, const char* label) {
  if (TYPEOF(s) == REALSXP) return REAL(s);
  fallback.resize(len);
  if (TYPEOF(s) == INTSXP) {
    const int* p = INTEGER(s);
    for (size_t i = 0; i < len; ++i) fallback[i] = static_cast<double>(p[i]);
  } else if (TYPEOF(s) == LGLSXP) {
    const int* p = LOGICAL(s);
    for (size_t i = 0; i < len; ++i) fallback[i] = static_cast<double>(p[i]);
  } else {
    throw std::runtime_error(std::string(label) + " must be numeric.");
  }
  return fallback.data();
}

inline void copy_numeric_sexp(SEXP s, double* dst, size_t len, const char* label) {
  if (TYPEOF(s) == REALSXP) {
    if (len > 0) std::memcpy(dst, REAL(s), len * sizeof(double));
  } else if (TYPEOF(s) == INTSXP) {
    const int* p = INTEGER(s);
    for (size_t i = 0; i < len; ++i) dst[i] = static_cast<double>(p[i]);
  } else if (TYPEOF(s) == LGLSXP) {
    const int* p = LOGICAL(s);
    for (size_t i = 0; i < len; ++i) dst[i] = static_cast<double>(p[i]);
  } else {
    throw std::runtime_error(std::string(label) + " must be numeric.");
  }
}

}  // namespace dbreg

#endif  // DBREG_INTERNAL_H
