// Guarded whole-cohort pair scoring; unverified builds return NULL for the R fallback.
#include <cmath>
#include <cfloat>
#include <cfenv>
#include <climits>
#include <cstdint>
#include <cstring>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <Rversion.h>
#include "native_boundary.h"

// dlsym() and dladdr() are resolved from libc only on glibc >= 2.34.
// Makevars no longer links -ldl, so older glibc builds compile the pair
// kernel out and report platform_supported = FALSE, which routes the public
// call to the pure-R pair path. Other platform, FP, provider and runtime
// guards below are unchanged.
#if defined(__linux__) && defined(__x86_64__) && defined(__GLIBC__) && \
    (__GLIBC__ > 2 || (__GLIBC__ == 2 && __GLIBC_MINOR__ >= 34))
#include <xmmintrin.h>
#include <gnu/libc-version.h>
#include <dlfcn.h>
#define FS_FUSED_PLATFORM 1
#else
#define FS_FUSED_PLATFORM 0
#endif

#if defined(FS_FUSED_STRICT_BUILD) && !defined(__FAST_MATH__) && \
    (!defined(__FINITE_MATH_ONLY__) || __FINITE_MATH_ONLY__ == 0) && \
    !defined(__ASSOCIATIVE_MATH__) && !defined(__NO_SIGNED_ZEROS__) && FLT_EVAL_METHOD == 0
#define FS_FUSED_SAFE 1
#else
#define FS_FUSED_SAFE 0
#endif

static unsigned int fs_pair_mxcsr() {
#if FS_FUSED_PLATFORM
  return _mm_getcsr();
#else
  return 0;
#endif
}

static unsigned short fs_pair_x87_control() {
#if FS_FUSED_PLATFORM
  unsigned short word;
  __asm__ volatile ("fnstcw %0" : "=m" (word));
  return word;
#else
  return 0;
#endif
}

static bool fs_pair_fp_ok() {
  return FS_FUSED_SAFE && FS_FUSED_PLATFORM && std::fegetround() == FE_TONEAREST &&
    (fs_pair_mxcsr() & 0xE040u) == 0 && (fs_pair_x87_control() & 0x0300u) == 0x0300u;
}

static bool fs_pair_matrix(SEXP x, SEXPTYPE type, int nr, int nc) {
  SEXP d = Rf_getAttrib(x, R_DimSymbol);
  return TYPEOF(x) == type && !Rf_isObject(x) && TYPEOF(d) == INTSXP && Rf_length(d) == 2 &&
    INTEGER(d)[0] == nr && INTEGER(d)[1] == nc;
}

extern "C" SEXP fs_pairs_cpp(SEXP codes, SEXP fs_table, SEXP hs_table,
    SEXP fs_flags, SEXP hs_flags, SEXP lp, SEXP symmetry, SEXP max_individuals) {
  return sibswift_native_boundary([&]() -> SEXP {
  if (!fs_pair_fp_ok() || sizeof(long double) != 16 || LDBL_MANT_DIG != 64) return R_NilValue;
  SEXP d = Rf_getAttrib(codes, R_DimSymbol);
  if (TYPEOF(d) != INTSXP || Rf_length(d) != 2) return R_NilValue;
  const int n = INTEGER(d)[0], m = INTEGER(d)[1];
  if (TYPEOF(max_individuals) != INTSXP || XLENGTH(max_individuals) != 1) return R_NilValue;
  const int max_n = INTEGER(max_individuals)[0];
  const int width = 16;
  if (max_n < 1 || max_n > 9999 || n < 1 || n > max_n || m < 1 || m > 100000 ||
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
  int64_t fs_hits = 0, hs_hits = 0;
  for (int i = 0; i < n; ++i) {
    R_CheckUserInterrupt();
    const unsigned char* a = rows + static_cast<size_t>(i) * m;
    double usum = 0.0;
    for (int k = 0; k < m; ++k) {
      volatile double next = usum + up[4 * static_cast<R_xlen_t>(k) + a[k]];
      usum = next;
    }
    REAL(u)[i] = usum;
    for (int j = sym ? i : 0; j < n; ++j) {
      if (j % 32 == 0) R_CheckUserInterrupt();
      const unsigned char* b = rows + static_cast<size_t>(j) * m;
      double fsum = 0.0, hsum = 0.0;
      const int weight = sym && i != j ? 2 : 1;
      for (int k = 0; k < m; ++k) {
        const R_xlen_t cell = width * static_cast<R_xlen_t>(k) + a[k] + 4 * b[k];
        volatile double next_f = fsum + ft[cell];
        volatile double next_h = hsum + ht[cell];
        fsum = next_f;
        hsum = next_h;
        fs_hits += weight * ff[cell];
        hs_hits += weight * hf[cell];
      }
      REAL(fs)[i + static_cast<R_xlen_t>(n) * j] = fsum;
      REAL(hs)[i + static_cast<R_xlen_t>(n) * j] = hsum;
      if (sym) {
        REAL(fs)[j + static_cast<R_xlen_t>(n) * i] = fsum;
        REAL(hs)[j + static_cast<R_xlen_t>(n) * i] = hsum;
      }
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
  const char* names[] = {"safe_build", "platform_supported", "compile_r", "compiler", "gcc_major", "gcc_minor",
    "clang", "double_size", "double_digits", "long_size", "long_digits", "eval_method", "rounding_ok",
    "mxcsr", "x87_control", "libc_version", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, Rf_ScalarLogical(FS_FUSED_SAFE));
  SET_VECTOR_ELT(out, 1, Rf_ScalarLogical(FS_FUSED_PLATFORM));
  SET_VECTOR_ELT(out, 2, Rf_mkString(R_MAJOR "." R_MINOR));
#ifdef __VERSION__
  SET_VECTOR_ELT(out, 3, Rf_mkString(__VERSION__));
#else
  SET_VECTOR_ELT(out, 3, Rf_mkString("unknown"));
#endif
#ifdef __GNUC__
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(__GNUC__));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(__GNUC_MINOR__));
#else
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(0));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(0));
#endif
#ifdef __clang__
  SET_VECTOR_ELT(out, 6, Rf_ScalarLogical(1));
#else
  SET_VECTOR_ELT(out, 6, Rf_ScalarLogical(0));
#endif
  SET_VECTOR_ELT(out, 7, Rf_ScalarInteger(sizeof(double)));
  SET_VECTOR_ELT(out, 8, Rf_ScalarInteger(DBL_MANT_DIG));
  SET_VECTOR_ELT(out, 9, Rf_ScalarInteger(sizeof(long double)));
  SET_VECTOR_ELT(out, 10, Rf_ScalarInteger(LDBL_MANT_DIG));
  SET_VECTOR_ELT(out, 11, Rf_ScalarInteger(FLT_EVAL_METHOD));
  SET_VECTOR_ELT(out, 12, Rf_ScalarLogical(fs_pair_fp_ok()));
  SET_VECTOR_ELT(out, 13, Rf_ScalarInteger(fs_pair_mxcsr()));
  SET_VECTOR_ELT(out, 14, Rf_ScalarInteger(fs_pair_x87_control()));
#if FS_FUSED_PLATFORM
  SET_VECTOR_ELT(out, 15, Rf_mkString(gnu_get_libc_version()));
#else
  SET_VECTOR_ELT(out, 15, Rf_mkString("unverified"));
#endif
  UNPROTECT(1);
  return out;
}

extern "C" SEXP fs_pair_backend_cpp() {
#if FS_FUSED_PLATFORM
  void* gemm = dlsym(RTLD_DEFAULT, "dgemm_");
  void* kernel = dlsym(RTLD_DEFAULT, "dgemm_nt");
  void* config = dlsym(RTLD_DEFAULT, "openblas_get_config");
  void* core = dlsym(RTLD_DEFAULT, "openblas_get_corename");
  void* threads = dlsym(RTLD_DEFAULT, "openblas_get_num_threads");
  void* parallel = dlsym(RTLD_DEFAULT, "openblas_get_parallel");
  Dl_info gd = {}, kd = {}, cd = {}, td = {}, od = {}, pd = {};
  if (!gemm || !kernel || !config || !core || !threads || !parallel ||
      !dladdr(gemm, &gd) || !dladdr(kernel, &kd) || !dladdr(config, &cd) ||
      !dladdr(core, &od) || !dladdr(threads, &td) || !dladdr(parallel, &pd)) {
    return R_NilValue;
  }
  // Report the comparison instead of collapsing a mixed BLAS to NULL: the R
  // layer records a distinct `dgemm_library_mismatch` admission reason.
  const bool same_library = gd.dli_fbase == kd.dli_fbase &&
    kd.dli_fbase == cd.dli_fbase && kd.dli_fbase == od.dli_fbase &&
    kd.dli_fbase == td.dli_fbase && kd.dli_fbase == pd.dli_fbase;
  // Ubuntu's libopenblas0-pthread package places dgemm_ in a small
  // `libblas.so.3` ABI wrapper whose dependency is the OpenBLAS backend that
  // provides dgemm_nt and the identity symbols.  Accept that arrangement only
  // when the wrapper's own dependency scope resolves openblas_get_config to
  // the exact loaded backend; a mixed BLAS or unrelated wrapper still fails.
  bool wrapper_library = false;
  if (!same_library && gd.dli_fname && kd.dli_fname) {
    const char* base = std::strrchr(gd.dli_fname, '/');
    base = base ? base + 1 : gd.dli_fname;
    if (std::strcmp(base, "libblas.so.3") == 0 || std::strcmp(base, "libblas.so") == 0) {
      void* handle = dlopen(gd.dli_fname, RTLD_LAZY);
      if (handle) {
        void* scoped_config = dlsym(handle, "openblas_get_config");
        Dl_info sd = {};
        wrapper_library = scoped_config && dladdr(scoped_config, &sd) &&
          sd.dli_fbase == kd.dli_fbase;
        dlclose(handle);
      }
    }
  }
  const char* names[] = {"gemm_library", "backend_library", "config", "core", "threads", "parallel", "same_library", "wrapper_library", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, Rf_mkString(gd.dli_fname));
  SET_VECTOR_ELT(out, 1, Rf_mkString(kd.dli_fname));
  SET_VECTOR_ELT(out, 2, Rf_mkString(reinterpret_cast<const char*(*)()>(config)()));
  SET_VECTOR_ELT(out, 3, Rf_mkString(reinterpret_cast<const char*(*)()>(core)()));
  SET_VECTOR_ELT(out, 4, Rf_ScalarInteger(reinterpret_cast<int(*)()>(threads)()));
  SET_VECTOR_ELT(out, 5, Rf_ScalarInteger(reinterpret_cast<int(*)()>(parallel)()));
  SET_VECTOR_ELT(out, 6, Rf_ScalarLogical(same_library ? TRUE : FALSE));
  SET_VECTOR_ELT(out, 7, Rf_ScalarLogical(wrapper_library ? TRUE : FALSE));
  UNPROTECT(1);
  return out;
#else
  return R_NilValue;
#endif
}
