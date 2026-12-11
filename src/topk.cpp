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
  const bool integer_family = TYPEOF(family_id_sexp) == INTSXP;
  const bool string_family = isString(family_id_sexp);
  if (!integer_family && !string_family) {
    error("family_id must contain character IDs or integer ranks.");
  }
  // A matrix supplies one family-ID row per test individual; a vector keeps
  // the original shared-ID behavior.
  bool per_test_family = false;
  bool family_matrix = false;
  SEXP family_dim = getAttrib(family_id_sexp, R_DimSymbol);
  family_matrix = TYPEOF(family_dim) == INTSXP && LENGTH(family_dim) == 2;
  if (family_matrix) {
    per_test_family = INTEGER(family_dim)[0] == n_test &&
      INTEGER(family_dim)[1] == n_family;
  }
  if ((family_matrix && !per_test_family) ||
      (!family_matrix && XLENGTH(family_id_sexp) != n_family)) {
    error("family_id must be a vector of length ncol(score) "
          "or a matrix with the same dimensions as score.");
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

  const int *family_ranks = integer_family ? INTEGER(family_id_sexp) : NULL;
  const char **family_names = NULL;
  if (string_family) {
    // Resolve CHARSXP pointers once, before the per-row C++ buffer is
    // constructed. The sort loop then performs no R API call while `ord` is
    // alive, so an R longjmp cannot skip its destructor.
    const R_xlen_t family_name_count = per_test_family ?
      static_cast<R_xlen_t>(n_test) * n_family : n_family;
    family_names = reinterpret_cast<const char**>(
      R_alloc(static_cast<size_t>(family_name_count > 0 ? family_name_count : 1),
              sizeof(const char*))
    );
    for (R_xlen_t family = 0; family < family_name_count; ++family) {
      family_names[family] = CHAR(STRING_ELT(family_id_sexp, family));
    }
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
        if (integer_family) {
          const int left_rank = per_test_family ?
            family_ranks[matrix_offset(n_test, ii, left)] : family_ranks[left];
          const int right_rank = per_test_family ?
            family_ranks[matrix_offset(n_test, ii, right)] : family_ranks[right];
          if (left_rank != right_rank) {
            return left_rank < right_rank;
          }
        } else {
          const char *left_name = per_test_family ?
            family_names[matrix_offset(n_test, ii, left)] : family_names[left];
          const char *right_name = per_test_family ?
            family_names[matrix_offset(n_test, ii, right)] : family_names[right];
          const int name_order = std::strcmp(left_name, right_name);
          if (name_order != 0) {
            return name_order < 0;
          }
        }
        return left < right;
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

extern "C" SEXP finite_row_max_cpp(SEXP score_sexp) {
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
    const double *score = REAL(score_sexp);
    SEXP out = PROTECT(allocVector(REALSXP, n_test));
    double *maximum = REAL(out);
    for (int ii = 0; ii < n_test; ++ii) {
      maximum[ii] = -R_PosInf;
    }
    for (int family = 0; family < n_family; ++family) {
      if (family % 1024 == 0) R_CheckUserInterrupt();
      for (int ii = 0; ii < n_test; ++ii) {
        const double value = matrix_value(score, n_test, ii, family);
        if (R_finite(value) && value > maximum[ii]) {
          maximum[ii] = value;
        }
      }
    }
    UNPROTECT(1);
    return out;
  });
}
