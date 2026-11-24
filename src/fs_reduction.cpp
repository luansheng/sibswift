// Fused matrix reduction candidate; unverified builds return NULL for R fallback.
// Arithmetic correspondence: R 4.5.3 arithmetic.c/.h, array.c and summary.c.
#include <cmath>
#include <cfloat>
#include <cfenv>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <Rversion.h>
#include "native_boundary.h"

#if defined(__linux__) && defined(__x86_64__) && defined(__GLIBC__)
#include <xmmintrin.h>
#include <gnu/libc-version.h>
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

static unsigned int fs_mxcsr() {
#if FS_FUSED_PLATFORM
  return _mm_getcsr();
#else
  return 0;
#endif
}

static unsigned short fs_x87_control() {
#if FS_FUSED_PLATFORM
  unsigned short word;
  __asm__ volatile ("fnstcw %0" : "=m" (word));
  return word;
#else
  return 0;
#endif
}

static bool fs_fp_ok() {
  return FS_FUSED_SAFE && FS_FUSED_PLATFORM && std::fegetround() == FE_TONEAREST &&
    (fs_mxcsr() & 0xE040u) == 0 && (fs_x87_control() & 0x0300u) == 0x0300u;
}

extern "C" SEXP fs_reduction_cpp(SEXP x) {
  return sibswift_native_boundary([&]() -> SEXP {
  if (!fs_fp_ok()) return R_NilValue;
  SEXP dim = Rf_getAttrib(x, R_DimSymbol);
  if (TYPEOF(x) != REALSXP || TYPEOF(dim) != INTSXP || Rf_length(dim) != 2 || Rf_isObject(x)) {
    return R_NilValue;
  }
  const int m = INTEGER(dim)[0];
  const int q = INTEGER(dim)[1];
  if (q != 3 && q != 9) return R_NilValue;
  SEXP ans = PROTECT(Rf_allocVector(REALSXP, m));
  const double* input = REAL(x);
  double* output = REAL(ans);
  for (int i = 0; i < m; ++i) {
    if (i % 1024 == 0) R_CheckUserInterrupt();
    double maximum = input[i];
    for (int j = 1; j < q; ++j) {
      const double value = input[i + static_cast<R_xlen_t>(m) * j];
      // pmax(na.rm=FALSE) keeps equal finite values and the last encountered NaN.
      if ((!ISNAN(maximum) && !ISNAN(value) && value > maximum) || ISNAN(value)) maximum = value;
    }
    if (!R_FINITE(maximum)) {
      output[i] = maximum;
      continue;
    }
    long double total = 0.0L;
    for (int j = 0; j < q; ++j) {
      // Materialize the same double rounding boundaries as R's temporary matrices.
      volatile double shifted = input[i + static_cast<R_xlen_t>(m) * j] - maximum;
      volatile double weight = R_pow(2.0, shifted);
      total += static_cast<long double>(weight);
    }
    volatile double rounded_total = static_cast<double>(total);
    volatile double logarithm = std::log2(rounded_total);
    volatile double result = maximum + logarithm;
    output[i] = result;
  }
  UNPROTECT(1);
  return ans;
  });
}

extern "C" SEXP fs_reduction_info_cpp() {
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
  SET_VECTOR_ELT(out, 12, Rf_ScalarLogical(fs_fp_ok()));
  SET_VECTOR_ELT(out, 13, Rf_ScalarInteger(fs_mxcsr()));
  SET_VECTOR_ELT(out, 14, Rf_ScalarInteger(fs_x87_control()));
#if FS_FUSED_PLATFORM
  SET_VECTOR_ELT(out, 15, Rf_mkString(gnu_get_libc_version()));
#else
  SET_VECTOR_ELT(out, 15, Rf_mkString("unverified"));
#endif
  UNPROTECT(1);
  return out;
}

