// Guarded whole-cohort pair scoring; unverified builds return NULL and public auto/cpp entries stop with guidance.
#include <algorithm>
#include <cmath>
#include <cfloat>
#include <climits>
#include <cstdint>
#include <cstring>
#ifdef _OPENMP
#include <omp.h>
#endif
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <Rversion.h>
#include <R_ext/BLAS.h>
#include "native_boundary.h"
#include "fs_native_platform.h"

#if defined(FS_FUSED_STRICT_BUILD) && !defined(__FAST_MATH__) && \
    (!defined(__FINITE_MATH_ONLY__) || __FINITE_MATH_ONLY__ == 0) && \
    !defined(__ASSOCIATIVE_MATH__) && !defined(__NO_SIGNED_ZEROS__) && FLT_EVAL_METHOD == 0
#define FS_FUSED_SAFE 1
#else
#define FS_FUSED_SAFE 0
#endif

static bool fs_pair_fp_ok() {
  return FS_FUSED_SAFE;
}

static bool fs_pair_matrix(SEXP x, SEXPTYPE type, int nr, int nc) {
  SEXP d = Rf_getAttrib(x, R_DimSymbol);
  return TYPEOF(x) == type && !Rf_isObject(x) && TYPEOF(d) == INTSXP && Rf_length(d) == 2 &&
    INTEGER(d)[0] == nr && INTEGER(d)[1] == nc;
}

extern "C" SEXP fs_pairs_cpp(SEXP codes, SEXP fs_table, SEXP hs_table,
    SEXP fs_flags, SEXP hs_flags, SEXP lp, SEXP symmetry, SEXP max_individuals, SEXP threads) {
  return sibswift_native_boundary([&]() -> SEXP {
  if (!fs_pair_fp_ok()) return R_NilValue;
  SEXP d = Rf_getAttrib(codes, R_DimSymbol);
  if (TYPEOF(d) != INTSXP || Rf_length(d) != 2) return R_NilValue;
  const int n = INTEGER(d)[0], m = INTEGER(d)[1];
  if (TYPEOF(max_individuals) != INTSXP || XLENGTH(max_individuals) != 1 ||
      TYPEOF(threads) != INTSXP || XLENGTH(threads) != 1) return R_NilValue;
  const int max_n = INTEGER(max_individuals)[0];
  const int requested_threads = INTEGER(threads)[0];
  const int width = 16;
  if (max_n < 1 || n < 1 || n > max_n || m < 1 || m > 100000 ||
      requested_threads == NA_INTEGER || requested_threads < 1 ||
      !fs_pair_matrix(codes, INTSXP, n, m) ||
      !fs_pair_matrix(fs_table, REALSXP, width, m) || !fs_pair_matrix(hs_table, REALSXP, width, m) ||
      !fs_pair_matrix(fs_flags, LGLSXP, width, m) || !fs_pair_matrix(hs_flags, LGLSXP, width, m) ||
      !fs_pair_matrix(lp, REALSXP, 4, m) || TYPEOF(symmetry) != LGLSXP || XLENGTH(symmetry) != 1 ||
      LOGICAL(symmetry)[0] == NA_LOGICAL) return R_NilValue;
  const bool sym = LOGICAL(symmetry)[0];
  const double *ft = REAL(fs_table), *ht = REAL(hs_table), *up = REAL(lp);
  const int *ff = LOGICAL(fs_flags), *hf = LOGICAL(hs_flags);
  for (R_xlen_t i = 0; i < width * static_cast<R_xlen_t>(m); ++i) {
    if (!R_FINITE(ft[i]) || !R_FINITE(ht[i]) || ff[i] == NA_LOGICAL || hf[i] == NA_LOGICAL) return R_NilValue;
  }
  for (R_xlen_t i = 0; i < 4 * static_cast<R_xlen_t>(m); ++i) if (!R_FINITE(up[i])) return R_NilValue;
  if (sym) for (int k = 0; k < m; ++k) for (int a = 0; a < 4; ++a) for (int b = 0; b < a; ++b) {
    const R_xlen_t i = width * static_cast<R_xlen_t>(k) + a + 4 * b;
    const R_xlen_t j = width * static_cast<R_xlen_t>(k) + b + 4 * a;
    if (std::memcmp(ft + i, ft + j, sizeof(double)) || std::memcmp(ht + i, ht + j, sizeof(double)) ||
        ff[i] != ff[j] || hf[i] != hf[j]) return R_NilValue;
  }
  unsigned char* rows = reinterpret_cast<unsigned char*>(R_alloc(static_cast<size_t>(n) * m, 1));
  for (int i = 0; i < n; ++i) for (int k = 0; k < m; ++k) {
    const int code = INTEGER(codes)[i + static_cast<R_xlen_t>(n) * k];
    if (code < 1 || code > 4) return R_NilValue;
    rows[static_cast<size_t>(i) * m + k] = static_cast<unsigned char>(code - 1);
  }
  SEXP fs = PROTECT(Rf_allocMatrix(REALSXP, n, n));
  SEXP hs = PROTECT(Rf_allocMatrix(REALSXP, n, n));
  SEXP u = PROTECT(Rf_allocVector(REALSXP, n));
  double *FS = REAL(fs), *HS = REAL(hs), *U = REAL(u);
#ifdef _OPENMP
  const bool nested = omp_in_parallel();
  const int n_threads = nested
    ? 1
    : std::max(1, std::min(requested_threads, omp_get_num_procs()));
  const int scratch_threads = nested ? omp_get_num_threads() : n_threads;
#else
  const int n_threads = 1;
  const int scratch_threads = 1;
#endif
  const R_xlen_t wm = width * static_cast<R_xlen_t>(m);
  double *tab = reinterpret_cast<double*>(R_alloc(2 * wm, sizeof(double)));
  int32_t *hit_tab = reinterpret_cast<int32_t*>(R_alloc(2 * wm, sizeof(int32_t)));
  for (R_xlen_t c = 0; c < wm; ++c) {
    tab[2 * c] = ft[c];
    tab[2 * c + 1] = ht[c];
    hit_tab[2 * c] = ff[c];
    hit_tab[2 * c + 1] = hf[c];
  }
  int *base_all = reinterpret_cast<int*>(
    R_alloc(static_cast<size_t>(scratch_threads) * m, sizeof(int))
  );
  int64_t fs_hits = 0, hs_hits = 0;
  const int row_block = 16;
  for (int i0 = 0; i0 < n; i0 += row_block) {
    R_CheckUserInterrupt();
    const int i1 = i0 + std::min(row_block, n - i0);
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(n_threads) if(n_threads > 1) \
    reduction(+: fs_hits, hs_hits)
#endif
    for (int i = i0; i < i1; ++i) {
#ifdef _OPENMP
      int *base = base_all + static_cast<size_t>(omp_get_thread_num()) * m;
#else
      int *base = base_all;
#endif
      const unsigned char *a = rows + static_cast<size_t>(i) * m;
      double usum = 0.0;
      for (int k = 0; k < m; ++k) {
        usum += up[4 * static_cast<R_xlen_t>(k) + a[k]];
        base[k] = width * k + a[k];
      }
      U[i] = usum;
      int64_t row_fs = 0, row_hs = 0;
      auto store = [&](int j, double f, double h, int32_t fc, int32_t hc) {
        const int64_t weight = sym && i != j ? 2 : 1;
        FS[i + static_cast<R_xlen_t>(n) * j] = f;
        HS[i + static_cast<R_xlen_t>(n) * j] = h;
        if (sym) {
          FS[j + static_cast<R_xlen_t>(n) * i] = f;
          HS[j + static_cast<R_xlen_t>(n) * i] = h;
        }
        row_fs += weight * fc;
        row_hs += weight * hc;
      };
      int j = sym ? i : 0;
      for (; j <= n - 4; j += 4) {
        const unsigned char *b0 = rows + static_cast<size_t>(j) * m;
        const unsigned char *b1 = b0 + m, *b2 = b1 + m, *b3 = b2 + m;
        double f0 = 0.0, f1 = 0.0, f2 = 0.0, f3 = 0.0;
        double h0 = 0.0, h1 = 0.0, h2 = 0.0, h3 = 0.0;
        int32_t fc0 = 0, fc1 = 0, fc2 = 0, fc3 = 0;
        int32_t hc0 = 0, hc1 = 0, hc2 = 0, hc3 = 0;
        for (int k = 0; k < m; ++k) {
          const int bk = base[k];
          const int x0 = bk + 4 * b0[k], x1 = bk + 4 * b1[k];
          const int x2 = bk + 4 * b2[k], x3 = bk + 4 * b3[k];
          f0 += tab[2 * x0]; h0 += tab[2 * x0 + 1];
          fc0 += hit_tab[2 * x0]; hc0 += hit_tab[2 * x0 + 1];
          f1 += tab[2 * x1]; h1 += tab[2 * x1 + 1];
          fc1 += hit_tab[2 * x1]; hc1 += hit_tab[2 * x1 + 1];
          f2 += tab[2 * x2]; h2 += tab[2 * x2 + 1];
          fc2 += hit_tab[2 * x2]; hc2 += hit_tab[2 * x2 + 1];
          f3 += tab[2 * x3]; h3 += tab[2 * x3 + 1];
          fc3 += hit_tab[2 * x3]; hc3 += hit_tab[2 * x3 + 1];
        }
        store(j, f0, h0, fc0, hc0);
        store(j + 1, f1, h1, fc1, hc1);
        store(j + 2, f2, h2, fc2, hc2);
        store(j + 3, f3, h3, fc3, hc3);
      }
      for (; j < n; ++j) {
        const unsigned char *b = rows + static_cast<size_t>(j) * m;
        double f = 0.0, h = 0.0;
        int32_t fc = 0, hc = 0;
        for (int k = 0; k < m; ++k) {
          const int x = base[k] + 4 * b[k];
          f += tab[2 * x];
          h += tab[2 * x + 1];
          fc += hit_tab[2 * x];
          hc += hit_tab[2 * x + 1];
        }
        store(j, f, h, fc, hc);
      }
      fs_hits += row_fs;
      hs_hits += row_hs;
    }
  }
  if (fs_hits > INT_MAX || hs_hits > INT_MAX) {
    UNPROTECT(3);
    return R_NilValue;
  }
  SEXP hits = PROTECT(Rf_allocVector(INTSXP, 2));
  INTEGER(hits)[0] = fs_hits;
  INTEGER(hits)[1] = hs_hits;
  SEXP hit_names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(hit_names, 0, Rf_mkChar("FS"));
  SET_STRING_ELT(hit_names, 1, Rf_mkChar("HS"));
  Rf_setAttrib(hits, R_NamesSymbol, hit_names);
  const char* names[] = {"llU", "llFS", "llHS", "floor_hits", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, u);
  SET_VECTOR_ELT(out, 1, fs);
  SET_VECTOR_ELT(out, 2, hs);
  SET_VECTOR_ELT(out, 3, hits);
  UNPROTECT(6);
  return out;
  });
}

extern "C" SEXP fs_pair_info_cpp() {
  const char* names[] = {"safe_build", "compile_r", "compiler", "gcc_major", "gcc_minor",
    "clang", "double_size", "double_digits", "long_size", "long_digits", "eval_method", "libc_version",
    "openmp", "num_procs", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, Rf_ScalarLogical(FS_FUSED_SAFE));
  SET_VECTOR_ELT(out, 1, Rf_mkString(R_MAJOR "." R_MINOR));
#ifdef __VERSION__
  SET_VECTOR_ELT(out, 2, Rf_mkString(__VERSION__));
#else
  SET_VECTOR_ELT(out, 2, Rf_mkString("unknown"));
#endif
#ifdef __GNUC__
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(__GNUC__));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(__GNUC_MINOR__));
#else
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(0));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(0));
#endif
#ifdef __clang__
  SET_VECTOR_ELT(out, 5, Rf_ScalarLogical(1));
#else
  SET_VECTOR_ELT(out, 5, Rf_ScalarLogical(0));
#endif
  SET_VECTOR_ELT(out, 6, Rf_ScalarInteger(sizeof(double)));
  SET_VECTOR_ELT(out, 7, Rf_ScalarInteger(DBL_MANT_DIG));
  SET_VECTOR_ELT(out, 8, Rf_ScalarInteger(sizeof(long double)));
  SET_VECTOR_ELT(out, 9, Rf_ScalarInteger(LDBL_MANT_DIG));
  SET_VECTOR_ELT(out, 10, Rf_ScalarInteger(FLT_EVAL_METHOD));
  SET_VECTOR_ELT(out, 11, Rf_mkString(sib_fs_libc_version()));
#ifdef _OPENMP
  SET_VECTOR_ELT(out, 12, Rf_ScalarLogical(1));
  SET_VECTOR_ELT(out, 13, Rf_ScalarInteger(omp_get_num_procs()));
#else
  SET_VECTOR_ELT(out, 12, Rf_ScalarLogical(0));
  SET_VECTOR_ELT(out, 13, Rf_ScalarInteger(1));
#endif
  UNPROTECT(1);
  return out;
}

// Test-only linked-BLAS comparison. It is retained because src/init.c is
// organizer-owned; no R admission path calls this entry after the classic
// R+C++ switch.
extern "C" SEXP fs_pair_blas_probe_cpp(SEXP a, SEXP b) {
  return sibswift_native_boundary([&]() -> SEXP {
    if (!fs_pair_fp_ok()) return R_NilValue;
    SEXP da = Rf_getAttrib(a, R_DimSymbol);
    SEXP db = Rf_getAttrib(b, R_DimSymbol);
    if (TYPEOF(a) != REALSXP || TYPEOF(b) != REALSXP ||
        Rf_isObject(a) || Rf_isObject(b) ||
        TYPEOF(da) != INTSXP || TYPEOF(db) != INTSXP ||
        Rf_length(da) != 2 || Rf_length(db) != 2) {
      return R_NilValue;
    }
    const int m = INTEGER(da)[0];
    const int k = INTEGER(da)[1];
    const int kb = INTEGER(db)[0];
    const int n = INTEGER(db)[1];
    if (m < 1 || n < 1 || k < 1 || k != kb) return R_NilValue;
    SEXP out = PROTECT(Rf_allocMatrix(REALSXP, m, n));
    const double alpha = 1.0;
    const double beta = 0.0;
    F77_CALL(dgemm)("N", "N", &m, &n, &k, &alpha, REAL(a), &m,
                    REAL(b), &k, &beta, REAL(out), &m FCONE FCONE);
    UNPROTECT(1);
    return out;
  });
}
