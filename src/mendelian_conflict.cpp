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

#include <cstdint>
#include <vector>

#include "native_boundary.h"
#include "native_dosage.h"
#include "native_matrix.h"
#include "native_fp_safe.h"

int sibswift_fp_safe_mendelian_conflict() {
  return SIB_CANDIDATE_FP_SAFE;
}

extern "C" SEXP mendelian_conflict_cpp(SEXP test_geno_sexp,
                                              SEXP sire_sexp,
                                              SEXP dam_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!isReal(test_geno_sexp) || !isReal(sire_sexp) || !isReal(dam_sexp)) {
    raise_internal_error("Mendelian conflict inputs must be numeric matrices.");
  }
  SEXP test_dim = getAttrib(test_geno_sexp, R_DimSymbol);
  SEXP sire_dim = getAttrib(sire_sexp, R_DimSymbol);
  SEXP dam_dim = getAttrib(dam_sexp, R_DimSymbol);
  if (TYPEOF(test_dim) != INTSXP || TYPEOF(sire_dim) != INTSXP ||
      TYPEOF(dam_dim) != INTSXP || LENGTH(test_dim) != 2 ||
      LENGTH(sire_dim) != 2 || LENGTH(dam_dim) != 2) {
    raise_internal_error("Mendelian conflict inputs must retain matrix dimensions.");
  }

  const int n_test = INTEGER(test_dim)[0];
  const int n_marker = INTEGER(test_dim)[1];
  const int n_family = INTEGER(sire_dim)[0];
  if (INTEGER(sire_dim)[1] != n_marker || INTEGER(dam_dim)[0] != n_family ||
      INTEGER(dam_dim)[1] != n_marker) {
    raise_internal_error("Mendelian conflict matrices have incompatible dimensions.");
  }

  SEXP rate = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP effective = PROTECT(allocMatrix(INTSXP, n_test, n_family));
  SEXP out = PROTECT(allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, rate);
  SET_VECTOR_ELT(out, 1, effective);
  SEXP names = PROTECT(allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, mkChar("rate"));
  SET_STRING_ELT(names, 1, mkChar("effective"));
  setAttrib(out, R_NamesSymbol, names);

  const PackedDosage test = pack_dosage_matrix(
    REAL(test_geno_sexp), n_test, n_marker, "Test"
  );
  const PackedDosage sire = pack_dosage_matrix(
    REAL(sire_sexp), n_family, n_marker, "Sire"
  );
  const PackedDosage dam = pack_dosage_matrix(
    REAL(dam_sexp), n_family, n_marker, "Dam"
  );
  const int n_word = test.n_word;
  const size_t family_word_count = static_cast<size_t>(n_family) * n_word;
  std::vector<std::uint64_t> parent_valid(family_word_count, 0U);
  std::vector<std::uint64_t> disallowed_zero(family_word_count, 0U);
  std::vector<std::uint64_t> disallowed_one(family_word_count, 0U);
  std::vector<std::uint64_t> disallowed_two(family_word_count, 0U);

  for (int family = 0; family < n_family; ++family) {
    for (int word = 0; word < n_word; ++word) {
      const size_t offset = static_cast<size_t>(family) * n_word + word;
      const std::uint64_t valid = sire.valid[offset] & dam.valid[offset];
      const std::uint64_t sire_zero = valid & ~sire.ge_one[offset];
      const std::uint64_t sire_one = valid & sire.ge_one[offset] & ~sire.eq_two[offset];
      const std::uint64_t sire_two = valid & sire.eq_two[offset];
      const std::uint64_t dam_zero = valid & ~dam.ge_one[offset];
      const std::uint64_t dam_one = valid & dam.ge_one[offset] & ~dam.eq_two[offset];
      const std::uint64_t dam_two = valid & dam.eq_two[offset];
      parent_valid[offset] = valid;
      disallowed_zero[offset] = valid & ~(
        (sire_zero | sire_one) & (dam_zero | dam_one)
      );
      disallowed_one[offset] = valid & ~(
        (sire_zero & dam_one) |
        (sire_one & (dam_zero | dam_one | dam_two)) |
        (sire_two & dam_one) |
        (sire_zero & dam_two) |
        (sire_two & dam_zero)
      );
      disallowed_two[offset] = valid & ~(
        (sire_one | sire_two) & (dam_one | dam_two)
      );
    }
  }

  double *rate_ptr = REAL(rate);
  int *effective_ptr = INTEGER(effective);
  for (int family = 0; family < n_family; ++family) {
    for (int individual = 0; individual < n_test; ++individual) {
      int n_effective = 0;
      int n_conflict = 0;
      for (int word = 0; word < n_word; ++word) {
        const size_t family_offset = static_cast<size_t>(family) * n_word + word;
        const size_t test_offset = static_cast<size_t>(individual) * n_word + word;
        const std::uint64_t valid = parent_valid[family_offset] &
          test.valid[test_offset];
        const std::uint64_t genotype_zero = valid & ~test.ge_one[test_offset];
        const std::uint64_t genotype_one = valid & test.ge_one[test_offset] &
          ~test.eq_two[test_offset];
        const std::uint64_t genotype_two = valid & test.eq_two[test_offset];
        n_effective += popcount64(valid);
        n_conflict += popcount64(genotype_zero & disallowed_zero[family_offset]);
        n_conflict += popcount64(genotype_one & disallowed_one[family_offset]);
        n_conflict += popcount64(genotype_two & disallowed_two[family_offset]);
      }
      const size_t output = individual + static_cast<size_t>(n_test) * family;
      effective_ptr[output] = n_effective;
      rate_ptr[output] = n_effective == 0 ? NA_REAL :
        static_cast<double>(n_conflict) / n_effective;
    }
  }

  UNPROTECT(4);
  return out;
  });
}
