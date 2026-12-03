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

#include <algorithm>
#include <cstdint>
#include <numeric>
#include <vector>

#include "native_boundary.h"
#include "native_dosage.h"
#include "native_matrix.h"
#include "native_fp_safe.h"

int sibswift_fp_safe_ref_sib_ibs() {
  return SIB_CANDIDATE_FP_SAFE;
}

extern "C" SEXP ref_sib_ibs_cpp(SEXP test_geno_sexp,
                                        SEXP ref_sib_geno_sexp,
                                        SEXP ref_sib_family_sexp,
                                        SEXP ref_sib_weight_sexp,
                                        SEXP n_family_sexp,
                                        SEXP top_r_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!isReal(test_geno_sexp) || !isReal(ref_sib_geno_sexp) ||
      !isInteger(ref_sib_family_sexp) || !isReal(ref_sib_weight_sexp)) {
    raise_internal_error("Invalid input types for ref_sib_ibs_cpp.");
  }

  SEXP test_dim = getAttrib(test_geno_sexp, R_DimSymbol);
  SEXP ref_sib_dim = getAttrib(ref_sib_geno_sexp, R_DimSymbol);
  if (TYPEOF(test_dim) != INTSXP || TYPEOF(ref_sib_dim) != INTSXP ||
      LENGTH(test_dim) != 2 || LENGTH(ref_sib_dim) != 2) {
    raise_internal_error("Genotype inputs must be matrices.");
  }

  const int n_test = INTEGER(test_dim)[0];
  const int n_markers = INTEGER(test_dim)[1];
  const int n_ref_sib = INTEGER(ref_sib_dim)[0];
  const int ref_sib_markers = INTEGER(ref_sib_dim)[1];
  const int n_family = asInteger(n_family_sexp);
  const int top_r = asInteger(top_r_sexp);

  if (ref_sib_markers != n_markers || LENGTH(ref_sib_family_sexp) != n_ref_sib ||
      LENGTH(ref_sib_weight_sexp) != n_ref_sib) {
    raise_internal_error("Reference-sibling inputs have incompatible dimensions.");
  }

  const double *test_geno = REAL(test_geno_sexp);
  const double *ref_sib_geno = REAL(ref_sib_geno_sexp);
  const int *ref_sib_family = INTEGER(ref_sib_family_sexp);
  const double *ref_sib_weight = REAL(ref_sib_weight_sexp);

  SEXP out = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  double *out_ptr = REAL(out);
  std::fill(out_ptr, out_ptr + static_cast<size_t>(n_test) * n_family, NA_REAL);

  const PackedDosage packed_test = pack_dosage_matrix(
    test_geno, n_test, n_markers, "Test"
  );
  const PackedDosage packed_ref_sib = pack_dosage_matrix(
    ref_sib_geno, n_ref_sib, n_markers, "Reference-sibling"
  );
  std::vector<std::vector<int> > family_ref_sibs(n_family);
  for (int ref_sib = 0; ref_sib < n_ref_sib; ++ref_sib) {
    const int family = ref_sib_family[ref_sib] - 1;
    if (family < 0 || family >= n_family) {
      raise_internal_error("Reference sibling family indices must refer to candidate families.");
    }
    family_ref_sibs[family].push_back(ref_sib);
  }

  for (int fi = 0; fi < n_family; ++fi) {
    for (int ii = 0; ii < n_test; ++ii) {
      std::vector<double> scores;
      std::vector<double> weights;
      const std::vector<int> &ref_sibs = family_ref_sibs[fi];
      scores.reserve(ref_sibs.size());
      weights.reserve(ref_sibs.size());

      for (size_t index = 0; index < ref_sibs.size(); ++index) {
        const int ai = ref_sibs[index];
        if (is_missing(ref_sib_weight[ai])) {
          continue;
        }
        int diff_sum = 0;
        int n_valid = 0;
        for (int word = 0; word < packed_test.n_word; ++word) {
          const size_t test_offset = static_cast<size_t>(ii) *
            packed_test.n_word + word;
          const size_t ref_sib_offset = static_cast<size_t>(ai) *
            packed_ref_sib.n_word + word;
          const std::uint64_t valid = packed_test.valid[test_offset] &
            packed_ref_sib.valid[ref_sib_offset];
          n_valid += popcount64(valid);
          diff_sum += popcount64(
            (packed_test.ge_one[test_offset] ^
              packed_ref_sib.ge_one[ref_sib_offset]) & valid
          );
          diff_sum += popcount64(
            (packed_test.eq_two[test_offset] ^
              packed_ref_sib.eq_two[ref_sib_offset]) & valid
          );
        }
        if (n_valid == 0) {
          continue;
        }
        const double ibs = 1.0 -
          (static_cast<double>(diff_sum) / n_valid) / 2.0;
        scores.push_back(ibs);
        weights.push_back(ref_sib_weight[ai]);
      }

      if (!scores.empty()) {
        std::vector<int> ord(scores.size());
        std::iota(ord.begin(), ord.end(), 0);
        std::stable_sort(ord.begin(), ord.end(), [&](int left, int right) {
          if (scores[left] == scores[right]) {
            return left < right;
          }
          return scores[left] > scores[right];
        });

        const int keep = std::min(top_r, static_cast<int>(ord.size()));
        double weighted_sum = 0.0;
        double weight_sum = 0.0;
        for (int kk = 0; kk < keep; ++kk) {
          const int idx = ord[kk];
          weighted_sum += scores[idx] * weights[idx];
          weight_sum += weights[idx];
        }
        if (weight_sum > 0.0) {
          out_ptr[matrix_offset(n_test, ii, fi)] = weighted_sum / weight_sum;
        }
      }
    }
  }

  UNPROTECT(1);
  return out;
  });
}
