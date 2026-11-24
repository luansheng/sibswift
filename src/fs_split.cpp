// Guarded binary-split scoring; unverified builds return NULL for R fallback.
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

#include <climits>
#include <cstdint>

static int fs_split_popcount(unsigned int value) {
#if defined(__GNUC__) || defined(__clang__)
  return __builtin_popcount(value);
#else
  int count = 0;
  while (value) { count += value & 1u; value >>= 1u; }
  return count;
#endif
}

// Same double boundaries and long-double row sum as the admitted reduction.
static double fs_split_reduce(double x, double y, double z) {
  double maximum = x;
  if (y > maximum) maximum = y;
  if (z > maximum) maximum = z;
  if (!R_FINITE(maximum)) return maximum;
  long double total = 0.0L;
  const double values[3] = {x, y, z};
  for (int j = 0; j < 3; ++j) {
    volatile double shifted = values[j] - maximum;
    volatile double weight = R_pow(2.0, shifted);
    total += static_cast<long double>(weight);
  }
  volatile double rounded = static_cast<double>(total);
  volatile double logarithm = std::log2(rounded);
  volatile double answer = maximum + logarithm;
  return answer;
}

static bool fs_split_matrix(SEXP x, SEXPTYPE type, int rows, int columns) {
  SEXP d = Rf_getAttrib(x, R_DimSymbol);
  return TYPEOF(x) == type && !Rf_isObject(x) && TYPEOF(d) == INTSXP && Rf_length(d) == 2 &&
    INTEGER(d)[0] == rows && INTEGER(d)[1] == columns;
}

extern "C" SEXP fs_split_cpp(SEXP codes, SEXP lh, SEXP other, SEXP dots, SEXP price, SEXP audit) {
  return sibswift_native_boundary([&]() -> SEXP {
  if (!fs_fp_ok() || sizeof(long double) != 16 || LDBL_MANT_DIG != 64) return R_NilValue;
  SEXP dim = Rf_getAttrib(codes, R_DimSymbol);
  if (TYPEOF(dim) != INTSXP || Rf_length(dim) != 2) return R_NilValue;
  const int size = INTEGER(dim)[0], markers = INTEGER(dim)[1];
  const int base = 17, entries = base * base * base * base;
  if (size < 4 || size > 16 || markers < 1 || markers > 100000 ||
      !fs_split_matrix(codes, INTSXP, size, markers) || !fs_split_matrix(lh, REALSXP, markers, 3) ||
      !fs_split_matrix(other, REALSXP, markers, 3) || !fs_split_matrix(dots, REALSXP, entries, 9) ||
      TYPEOF(price) != REALSXP || XLENGTH(price) != 1 || !R_FINITE(REAL(price)[0]) ||
      TYPEOF(audit) != LGLSXP || XLENGTH(audit) != 1 || LOGICAL(audit)[0] == NA_LOGICAL) return R_NilValue;
  for (R_xlen_t i = 0; i < XLENGTH(lh); ++i) if (!R_FINITE(REAL(lh)[i])) return R_NilValue;
  for (R_xlen_t i = 0; i < XLENGTH(other); ++i) if (!R_FINITE(REAL(other)[i])) return R_NilValue;
  for (R_xlen_t i = 0; i < XLENGTH(dots); ++i) if (!R_FINITE(REAL(dots)[i])) return R_NilValue;
  for (R_xlen_t i = 0; i < XLENGTH(codes); ++i) {
    if (INTEGER(codes)[i] < 1 || INTEGER(codes)[i] > 4) return R_NilValue;
  }
  const int limit = (1 << (size - 1)) - 2;
  int count = 0;
  for (int mask = 1; mask <= limit; ++mask) {
    const int n1 = 1 + fs_split_popcount(static_cast<unsigned int>(mask));
    if (n1 >= 2 && size - n1 >= 2) ++count;
  }
  int* masks = reinterpret_cast<int*>(R_alloc(count, sizeof(int)));
  char* sum_storage = R_alloc(count * sizeof(long double) + 15, 1);
  const uintptr_t aligned = (reinterpret_cast<uintptr_t>(sum_storage) + 15u) & ~uintptr_t(15u);
  long double* sums = reinterpret_cast<long double*>(aligned);
  int pos = 0;
  for (int mask = 1; mask <= limit; ++mask) {
    const int n1 = 1 + fs_split_popcount(static_cast<unsigned int>(mask));
    if (n1 >= 2 && size - n1 >= 2) { masks[pos] = mask; sums[pos++] = 0.0L; }
  }
  // Bounded count-pattern memo: one marker only, reused scratch, never a subset cache.
  int* stamp = reinterpret_cast<int*>(R_alloc(entries, sizeof(int)));
  double* loga = reinterpret_cast<double*>(R_alloc(3 * entries, sizeof(double)));
  for (int i = 0; i < entries; ++i) stamp[i] = 0;
  // Final terms are keyed directionally; all context except key1 is fixed per marker.
  int* final_stamp = reinterpret_cast<int*>(R_alloc(entries, sizeof(int)));
  double* final_value = reinterpret_cast<double*>(R_alloc(entries, sizeof(double)));
  for (int i = 0; i < entries; ++i) final_stamp[i] = 0;
  const double* lhp = REAL(lh);
  const double* op = REAL(other);
  const double* dp = REAL(dots);
  for (int marker = 0; marker < markers; ++marker) {
    if (marker % 8 == 0) R_CheckUserInterrupt();
    unsigned int by_code[4] = {0, 0, 0, 0};
    int total[4] = {0, 0, 0, 0};
    const int first = INTEGER(codes)[size * marker] - 1;
    for (int j = 0; j < size; ++j) {
      const int code = INTEGER(codes)[j + size * marker] - 1;
      ++total[code];
      if (j) by_code[code] |= 1u << (j - 1);
    }
    double h[3], fixed[3];
    for (int a = 0; a < 3; ++a) { h[a] = lhp[marker + markers * a]; fixed[a] = op[marker + markers * a]; }
    for (int candidate = 0; candidate < count; ++candidate) {
      if (candidate % 2048 == 0) R_CheckUserInterrupt();
      int key1 = 0, key2 = 0, place = 1;
      for (int g = 0; g < 4; ++g) {
        const int n1 = fs_split_popcount(static_cast<unsigned int>(masks[candidate]) & by_code[g]) + (first == g);
        key1 += place * n1;
        key2 += place * (total[g] - n1);
        place *= base;
      }
      double value;
      if (final_stamp[key1] == marker + 1) {
        value = final_value[key1];
      } else {
        const int keys[2] = {key1, key2};
        for (int group = 0; group < 2; ++group) {
          const int key = keys[group];
          if (stamp[key] == marker + 1) continue;
          for (int a = 0; a < 3; ++a) {
            double v[3];
            for (int b = 0; b < 3; ++b) {
              volatile double value = h[b] + dp[key + entries * (3 * a + b)];
              v[b] = value;
            }
            loga[3 * key + a] = fs_split_reduce(v[0], v[1], v[2]);
          }
          stamp[key] = marker + 1;
        }
        double final[3];
        for (int a = 0; a < 3; ++a) {
          volatile double add1 = fixed[a] + loga[3 * key1 + a];
          volatile double add2 = add1 + loga[3 * key2 + a];
          volatile double value = h[a] + add2;
          final[a] = value;
        }
        value = fs_split_reduce(final[0], final[1], final[2]);
        final_value[key1] = value;
        final_stamp[key1] = marker + 1;
      }
      // Each candidate's marker terms enter R's extended-precision sum in marker order.
      sums[candidate] += static_cast<long double>(value);
    }
  }
  int winning = -1;
  double best = R_PosInf, best_ll = NA_REAL;
  SEXP all_ll = PROTECT(Rf_allocVector(REALSXP, LOGICAL(audit)[0] ? count : 0));
  for (int candidate = 0; candidate < count; ++candidate) {
    volatile double ll = static_cast<double>(sums[candidate]);
    volatile double bits = -ll + REAL(price)[0];
    if (LOGICAL(audit)[0]) REAL(all_ll)[candidate] = ll;
    if (R_FINITE(bits) && bits < best) { best = bits; best_ll = ll; winning = candidate; }
  }
  const char* names[] = {"mask", "ll", "bits", "evaluated", "all_ll", ""};
  SEXP out = PROTECT(Rf_mkNamed(VECSXP, names));
  SET_VECTOR_ELT(out, 0, Rf_ScalarInteger(winning < 0 ? NA_INTEGER : masks[winning]));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(best_ll));
  SET_VECTOR_ELT(out, 2, Rf_ScalarReal(best));
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(count));
  SET_VECTOR_ELT(out, 4, all_ll);
  UNPROTECT(2);
  return out;
  });
}



extern "C" SEXP fs_split_info_cpp() {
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
