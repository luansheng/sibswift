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
#include <cstring>
#include <numeric>
#include <vector>

#include "native_boundary.h"
#include "native_dosage.h"
#include "native_matrix.h"
#include "native_fp_safe.h"

int sibswift_fp_safe_topk() {
  return SIB_CANDIDATE_FP_SAFE;
}

extern "C" SEXP topk_cpp(SEXP score_sexp, SEXP family_id_sexp, SEXP k_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!isReal(score_sexp)) {
    error("score must be a numeric matrix.");
  }

  SEXP score_dim = getAttrib(score_sexp, R_DimSymbol);
  if (TYPEOF(score_dim) != INTSXP || LENGTH(score_dim) != 2) {
    error("score must be a matrix.");
  }

  const int n_test = INTEGER(score_dim)[0];
  const int n_family = INTEGER(score_dim)[1];
  if (TYPEOF(k_sexp) != INTSXP || LENGTH(k_sexp) != 1 ||
      INTEGER(k_sexp)[0] == NA_INTEGER) {
    error("k must be a non-missing integer.");
  }
  const int k = std::min(INTEGER(k_sexp)[0], n_family);
  if (!isString(family_id_sexp) || LENGTH(family_id_sexp) != n_family) {
    error("family_id must be a character vector of length ncol(score).");
  }
  if (k < 1) {
    error("k must be positive.");
  }

  const double *score = REAL(score_sexp);
  SEXP family_index = PROTECT(allocMatrix(INTSXP, n_test, k));
  SEXP top_score = PROTECT(allocMatrix(REALSXP, n_test, k));
  int *idx_ptr = INTEGER(family_index);
  double *score_ptr = REAL(top_score);
  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, family_index);
  SET_VECTOR_ELT(out, 1, top_score);
  SEXP names = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, mkChar("family_index"));
  SET_STRING_ELT(names, 1, mkChar("score"));
  setAttrib(out, R_NamesSymbol, names);

  // Resolve the CHARSXP pointers once, before the per-row C++ buffer is
  // constructed. The sort loop then performs no R API call while `ord` is
  // alive, so an R longjmp cannot skip its destructor.
  const char **family_names = reinterpret_cast<const char**>(
    R_alloc(static_cast<size_t>(n_family > 0 ? n_family : 1),
            sizeof(const char*))
  );
  for (int family = 0; family < n_family; ++family) {
    family_names[family] = CHAR(STRING_ELT(family_id_sexp, family));
  }

  for (int ii = 0; ii < n_test; ++ii) {
    std::vector<int> ord(n_family);
    std::iota(ord.begin(), ord.end(), 0);
    const auto compare_family = [&](int left, int right) {
      const double lhs = matrix_value(score, n_test, ii, left);
      const double rhs = matrix_value(score, n_test, ii, right);
      const bool lhs_na = ISNAN(lhs);
      const bool rhs_na = ISNAN(rhs);
      if (lhs_na && rhs_na) {
        return left < right;
      }
      if (lhs_na) {
        return false;
      }
      if (rhs_na) {
        return true;
      }
      if (lhs == rhs) {
        return std::strcmp(family_names[left], family_names[right]) < 0;
      }
      return lhs > rhs;
    };
    std::partial_sort(ord.begin(), ord.begin() + k, ord.end(), compare_family);

    for (int kk = 0; kk < k; ++kk) {
      const int family = ord[kk];
      idx_ptr[matrix_offset(n_test, ii, kk)] = family + 1;
      score_ptr[matrix_offset(n_test, ii, kk)] =
        matrix_value(score, n_test, ii, family);
    }
  }

  UNPROTECT(4);
  return out;
  });
}
