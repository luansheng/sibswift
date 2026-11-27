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

#include "native_boundary.h"
#include "native_dosage.h"
#include "native_matrix.h"
#include "native_fp_safe.h"

int sibswift_fp_safe_parent_likelihood() {
  return SIB_CANDIDATE_FP_SAFE;
}

extern "C" SEXP parent_likelihood_cpp(SEXP genotype_sexp,
                                           SEXP sire_sexp,
                                           SEXP dam_sexp,
                                           SEXP error_rate_sexp,
                                           SEXP population_af_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!isReal(genotype_sexp) || !isReal(sire_sexp) || !isReal(dam_sexp) ||
      !isReal(error_rate_sexp) || !isReal(population_af_sexp)) {
    error("All inputs to parent_likelihood_cpp must be numeric.");
  }

  SEXP geno_dim = getAttrib(genotype_sexp, R_DimSymbol);
  SEXP parent_dim = getAttrib(sire_sexp, R_DimSymbol);
  if (TYPEOF(geno_dim) != INTSXP || TYPEOF(parent_dim) != INTSXP ||
      LENGTH(geno_dim) != 2 || LENGTH(parent_dim) != 2) {
    error("Genotype and parent inputs must be matrices.");
  }

  const int n_test = INTEGER(geno_dim)[0];
  const int n_markers = INTEGER(geno_dim)[1];
  const int n_family = INTEGER(parent_dim)[0];
  const int parent_markers = INTEGER(parent_dim)[1];

  SEXP dam_dim = getAttrib(dam_sexp, R_DimSymbol);
  if (TYPEOF(dam_dim) != INTSXP || LENGTH(dam_dim) != 2 ||
      INTEGER(dam_dim)[0] != n_family || INTEGER(dam_dim)[1] != n_markers ||
      parent_markers != n_markers) {
    error("Parent matrices must have dimensions n_family x n_markers.");
  }

  if (LENGTH(error_rate_sexp) != n_markers || LENGTH(population_af_sexp) != n_markers) {
    error("error_rate and population_af must have one value per marker.");
  }

  const double *geno = REAL(genotype_sexp);
  const double *sire = REAL(sire_sexp);
  const double *dam = REAL(dam_sexp);
  const double *error_rate = REAL(error_rate_sexp);
  const double *population_af = REAL(population_af_sexp);

  // Direct `.Call` callers do not pass through `.validate_genotype_matrix()`.
  // Validate all three dosage matrices before scoring so every invalid value
  // gets the same explicit error, including values in a cell that the scoring
  // loop would otherwise skip.
  validate_dosage_matrix(geno, n_test, n_markers, "Test");
  validate_dosage_matrix(sire, n_family, n_markers, "Sire");
  validate_dosage_matrix(dam, n_family, n_markers, "Dam");

  SEXP out = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP effective = PROTECT(allocMatrix(INTSXP, n_test, n_family));
  double *out_ptr = REAL(out);
  int *eff_ptr = INTEGER(effective);

  for (int fi = 0; fi < n_family; ++fi) {
    for (int ii = 0; ii < n_test; ++ii) {
      double loglik = 0.0;
      int n_effective = 0;

      for (int jj = 0; jj < n_markers; ++jj) {
        const double obs = matrix_value(geno, n_test, ii, jj);
        if (is_missing(obs)) {
          continue;
        }

        const double sire_g = matrix_value(sire, n_family, fi, jj);
        const double dam_g = matrix_value(dam, n_family, fi, jj);
        const bool sire_known = !is_missing(sire_g);
        const bool dam_known = !is_missing(dam_g);

        if (!sire_known && !dam_known) {
          continue;
        }

        const double p_sire = sire_known ? sire_g / 2.0 : population_af[jj];
        const double p_dam = dam_known ? dam_g / 2.0 : population_af[jj];
        const double true_prob[3] = {
            (1.0 - p_sire) * (1.0 - p_dam),
            p_sire * (1.0 - p_dam) + (1.0 - p_sire) * p_dam,
            p_sire * p_dam};

        const int obs_idx = static_cast<int>(obs);
        if (obs_idx < 0 || obs_idx > 2) {
          continue;
        }

        double emission[3] = {
            error_rate[jj] / 2.0,
            error_rate[jj] / 2.0,
            error_rate[jj] / 2.0};
        emission[obs_idx] = 1.0 - error_rate[jj];

        double p_obs = 0.0;
        for (int gg = 0; gg < 3; ++gg) {
          p_obs += true_prob[gg] * emission[gg];
        }

        loglik += p_obs > 0.0 ? std::log(p_obs) : R_NegInf;
        ++n_effective;
      }

      out_ptr[matrix_offset(n_test, ii, fi)] = loglik;
      eff_ptr[matrix_offset(n_test, ii, fi)] = n_effective;
    }
  }

  setAttrib(out, install("effective_marker_count"), effective);
  UNPROTECT(2);
  return out;
  });
}
