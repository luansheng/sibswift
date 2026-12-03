// Strict floating-point build gate, kept before every include in this file.
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) || \
    defined(__UNSAFE_MATH_OPTIMIZATIONS__) || defined(__ASSOCIATIVE_MATH__) || \
    defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__) || \
    defined(__NO_TRAPPING_MATH__) || \
    (defined(__FLT_EVAL_METHOD__) && __FLT_EVAL_METHOD__ != 0)
#define SIB_CANDIDATE_FP_SAFE 0
#else
#define SIB_CANDIDATE_FP_SAFE 1
#endif

#include <cmath>

#include <R.h>
#include <Rinternals.h>

#include "native_fp_safe.h"

int sibswift_fp_safe_relative_likelihood() {
  return SIB_CANDIDATE_FP_SAFE;
}

extern "C" SEXP relative_pair_loglik_cpp(
    SEXP sire_sexp, SEXP dam_sexp, SEXP test_sexp, SEXP gamete_sexp,
    SEXP relative_sexp, SEXP af_sexp, SEXP error_sexp) {
  SEXP test_dim = Rf_getAttrib(test_sexp, R_DimSymbol);
  SEXP gamete_dim = Rf_getAttrib(gamete_sexp, R_DimSymbol);
  SEXP relative_dim = Rf_getAttrib(relative_sexp, R_DimSymbol);
  if (TYPEOF(sire_sexp) != REALSXP || TYPEOF(dam_sexp) != REALSXP ||
      TYPEOF(test_sexp) != REALSXP || TYPEOF(gamete_sexp) != REALSXP ||
      TYPEOF(relative_sexp) != REALSXP || TYPEOF(af_sexp) != REALSXP ||
      TYPEOF(error_sexp) != REALSXP || TYPEOF(test_dim) != INTSXP ||
      TYPEOF(gamete_dim) != INTSXP || TYPEOF(relative_dim) != INTSXP ||
      Rf_length(test_dim) != 2 || Rf_length(gamete_dim) != 2 ||
      Rf_length(relative_dim) != 3) {
    error("Invalid aligned inputs for relative_pair_loglik_cpp.");
  }
  const int n_test = INTEGER(test_dim)[0];
  const int n_marker = INTEGER(test_dim)[1];
  if (XLENGTH(sire_sexp) != n_marker || XLENGTH(dam_sexp) != n_marker ||
      XLENGTH(af_sexp) != n_marker || XLENGTH(error_sexp) != n_marker ||
      INTEGER(gamete_dim)[0] != 4 || INTEGER(gamete_dim)[1] != n_marker ||
      INTEGER(relative_dim)[0] != 4 || INTEGER(relative_dim)[1] != n_marker ||
      INTEGER(relative_dim)[2] != 2) {
    error("Inconsistent marker axes for relative_pair_loglik_cpp.");
  }

  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n_test, 6));
  const double* sire = REAL(sire_sexp);
  const double* dam = REAL(dam_sexp);
  const double* test = REAL(test_sexp);
  const double* gamete = REAL(gamete_sexp);
  const double* relative = REAL(relative_sexp);
  const double* af = REAL(af_sexp);
  const double* error_rate = REAL(error_sexp);
  for (int marker = 0; marker < n_marker; ++marker) {
    if (!ISNAN(sire[marker]) &&
        (sire[marker] < 0 || sire[marker] > 2 || sire[marker] != static_cast<int>(sire[marker]))) {
      Rf_error("relative_pair_loglik_cpp sire genotypes must use dosage encoding 0/1/2/NA.");
    }
    if (!ISNAN(dam[marker]) &&
        (dam[marker] < 0 || dam[marker] > 2 || dam[marker] != static_cast<int>(dam[marker]))) {
      Rf_error("relative_pair_loglik_cpp dam genotypes must use dosage encoding 0/1/2/NA.");
    }
    if (!R_FINITE(af[marker]) || af[marker] < 0 || af[marker] > 1 ||
        !R_FINITE(error_rate[marker]) || error_rate[marker] < 0 || error_rate[marker] > 1) {
      Rf_error("relative_pair_loglik_cpp allele frequencies and error rates must be finite values in [0,1].");
    }
  }
  for (R_xlen_t i = 0; i < XLENGTH(test_sexp); ++i) {
    if (!ISNAN(test[i]) &&
        (test[i] < 0 || test[i] > 2 || test[i] != static_cast<int>(test[i]))) {
      Rf_error("relative_pair_loglik_cpp test genotypes must use dosage encoding 0/1/2/NA.");
    }
  }
  const R_xlen_t size = static_cast<R_xlen_t>(n_test) * 6;
  long double* sums = reinterpret_cast<long double*>(R_alloc(size, sizeof(long double)));
  int* observed = reinterpret_cast<int*>(R_alloc(n_test, sizeof(int)));
  for (R_xlen_t i = 0; i < size; ++i) {
    sums[i] = 0;
  }
  for (int row = 0; row < n_test; ++row) {
    observed[row] = 0;
  }

  const R_xlen_t relative_stride = static_cast<R_xlen_t>(4) * n_marker;
  for (int marker = 0; marker < n_marker; ++marker) {
    if (marker % 1024 == 0) {
      R_CheckUserInterrupt();
    }
    const int sire_index = ISNAN(sire[marker]) ? 3 : static_cast<int>(sire[marker]);
    const int dam_index = ISNAN(dam[marker]) ? 3 : static_cast<int>(dam[marker]);
    const R_xlen_t sire_at = sire_index + static_cast<R_xlen_t>(4) * marker;
    const R_xlen_t dam_at = dam_index + static_cast<R_xlen_t>(4) * marker;
    const double sire_probability[6] = {
      af[marker], relative[sire_at], relative[sire_at + relative_stride],
      gamete[sire_at], gamete[sire_at], gamete[sire_at]
    };
    const double dam_probability[6] = {
      gamete[dam_at], gamete[dam_at], gamete[dam_at],
      af[marker], relative[dam_at], relative[dam_at + relative_stride]
    };
    double log_probability[6][3];
    for (int alternative = 0; alternative < 6; ++alternative) {
      const double s = sire_probability[alternative];
      const double d = dam_probability[alternative];
      volatile double first = s * (1 - d);
      volatile double second = (1 - s) * d;
      const double probability[3] = {(1 - s) * (1 - d), first + second, s * d};
      volatile double scaled_error = 1.5 * error_rate[marker];
      const double scale = 1 - scaled_error;
      for (int dosage = 0; dosage < 3; ++dosage) {
        // R materializes the product before addition; do not contract an FMA.
        volatile double scaled = scale * probability[dosage];
        log_probability[alternative][dosage] = std::log(error_rate[marker] / 2 + scaled);
      }
    }
    const R_xlen_t offset = static_cast<R_xlen_t>(n_test) * marker;
    for (int row = 0; row < n_test; ++row) {
      const double dosage = test[offset + row];
      if (ISNAN(dosage)) {
        continue;
      }
      ++observed[row];
      const int genotype = static_cast<int>(dosage);
      for (int alternative = 0; alternative < 6; ++alternative) {
        // Match rowSums(): double log terms, accumulated in marker order.
        sums[row + static_cast<R_xlen_t>(n_test) * alternative] +=
          static_cast<long double>(log_probability[alternative][genotype]);
      }
    }
  }
  for (int alternative = 0; alternative < 6; ++alternative) {
    for (int row = 0; row < n_test; ++row) {
      const R_xlen_t at = row + static_cast<R_xlen_t>(n_test) * alternative;
      REAL(out)[at] = observed[row] == 0 ? NA_REAL : static_cast<double>(sums[at]);
    }
  }
  UNPROTECT(1);
  return out;
}
