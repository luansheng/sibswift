// Admission is based on artifact behaviour alone, in two layers: this one at
// compile time and a runtime probe battery. The compiler reports switches that
// relax IEEE floating-point semantics as predefined macros, so no matter how a
// switch arrives (command line, included makefile, response file, environment
// variable, compiler spec file), the checks below catch it once it is actually
// in effect and reported as a macro. A kernel built that way is no longer
// numerically usable: the build stops here instead of installing an
// untrustworthy kernel.
//
// These lines must stay before every `#include`: a forced-include header
// (`-include`) inserts its content before this file and can define these macros
// as well.
//
// Devices outside macros (for example `#pragma GCC optimize` in a header) are
// invisible here; that part is covered by the runtime probe battery: if the
// arithmetic changes because of them, the byte-for-byte comparison with
// `colSums` will differ and the kernel will not be enabled. A finite probe
// battery cannot prove equivalence everywhere; `R/candidate_kernel.R` states
// this in its file header.
// A build that relaxes IEEE arithmetic must still install: the R
// implementation is the correctness path.  The flag below turns the native
// candidate entry points into no-ops, and the R admission layer reports the
// reason.  Never use this macro to admit a kernel; it only decides whether the
// already-proven entry points may execute.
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
#include <cfloat>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <new>
#include <numeric>
#include <vector>

#if defined(__x86_64__) || defined(__i386__)
#include <xmmintrin.h>
#endif

#ifdef _OPENMP
#include <omp.h>
#endif

#include <R.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>

namespace {

inline bool is_missing(double x) {
  return ISNAN(x);
}

inline R_xlen_t matrix_offset(int nrow, int row, int col) {
  return static_cast<R_xlen_t>(row) + static_cast<R_xlen_t>(nrow) * col;
}

inline double matrix_value(const double *x, int nrow, int row, int col) {
  return x[matrix_offset(nrow, row, col)];
}

class internal_error {
 public:
  explicit internal_error(const char *message, const char *label = NULL) :
    message(message), label(label) {}

  const char *message;
  const char *label;
};

[[noreturn]] inline void raise_internal_error(const char *message) {
  throw internal_error(message);
}

[[noreturn]] inline void raise_dosage_error(const char *label) {
  throw internal_error("%s genotypes must use dosage encoding 0/1/2/NA.", label);
}

template <typename Function>
SEXP call_boundary(Function body) {
  const char *message = NULL;
  const char *label = NULL;
  char generic[512] = {0};
  try {
    return body();
  } catch (const internal_error &error) {
    message = error.message;
    label = error.label;
  } catch (const std::bad_alloc &) {
    std::snprintf(generic, sizeof(generic),
                  "Native computation could not allocate working memory.");
  } catch (const std::exception &error) {
    std::snprintf(generic, sizeof(generic), "%s", error.what());
  } catch (...) {
    std::snprintf(generic, sizeof(generic),
                  "Native computation failed with an unknown C++ exception.");
  }
  if (message != NULL) {
    if (label != NULL) {
      Rf_error(message, label);
    }
    Rf_error("%s", message);
  }
  Rf_error("%s", generic[0] != '\0' ? generic : "Native computation failed.");
  return R_NilValue;
}

const unsigned char missing_dosage = 3U;

std::vector<unsigned char> encode_dosage_matrix(const double *genotype,
                                                int n_sample, int n_marker,
                                                const char *label) {
  const size_t size = static_cast<size_t>(n_sample) * n_marker;
  std::vector<unsigned char> encoded(size, missing_dosage);
  for (int marker = 0; marker < n_marker; ++marker) {
    for (int sample = 0; sample < n_sample; ++sample) {
      const double value = matrix_value(genotype, n_sample, sample, marker);
      if (is_missing(value)) {
        continue;
      }
      const int dosage = static_cast<int>(value);
      if (dosage < 0 || dosage > 2 || value != dosage) {
        raise_dosage_error(label);
      }
      encoded[sample + static_cast<size_t>(n_sample) * marker] =
        static_cast<unsigned char>(dosage);
    }
  }
  return encoded;
}

struct PackedDosage {
  int n_sample;
  int n_word;
  std::vector<std::uint64_t> valid;
  std::vector<std::uint64_t> ge_one;
  std::vector<std::uint64_t> eq_two;
};

PackedDosage pack_dosage_matrix(const double *genotype, int n_sample,
                                int n_marker, const char *label) {
  PackedDosage packed;
  packed.n_sample = n_sample;
  packed.n_word = (n_marker + 63) / 64;
  const size_t size = static_cast<size_t>(n_sample) * packed.n_word;
  packed.valid.assign(size, 0U);
  packed.ge_one.assign(size, 0U);
  packed.eq_two.assign(size, 0U);

  for (int marker = 0; marker < n_marker; ++marker) {
    const int word = marker / 64;
    const std::uint64_t bit = std::uint64_t(1) << (marker % 64);
    for (int sample = 0; sample < n_sample; ++sample) {
      const double value = matrix_value(genotype, n_sample, sample, marker);
      if (is_missing(value)) {
        continue;
      }
      const int dosage = static_cast<int>(value);
      if (dosage < 0 || dosage > 2 || value != dosage) {
        raise_dosage_error(label);
      }
      const size_t offset = static_cast<size_t>(sample) * packed.n_word + word;
      packed.valid[offset] |= bit;
      if (dosage >= 1) {
        packed.ge_one[offset] |= bit;
      }
      if (dosage == 2) {
        packed.eq_two[offset] |= bit;
      }
    }
  }
  return packed;
}

inline int popcount64(std::uint64_t value) {
  return __builtin_popcountll(value);
}

inline size_t joint_state_index(int family, int marker, int sire, int dam,
                                int n_family, int n_markers) {
  return family + static_cast<size_t>(n_family) *
    (marker + static_cast<size_t>(n_markers) * (sire + 3 * dam));
}

inline size_t joint_kernel_index(int marker, int observed, int sire, int dam,
                                 int n_markers) {
  return marker + static_cast<size_t>(n_markers) *
    (observed + 3 * (sire + 3 * dam));
}

// H13b: with no ref_sib rows the per-marker family model depends only on the
// two parental observations (0/1/2 or missing), so at most 16 distinct cells
// exist per marker. A cell stores exactly the values the per-family loop used
// to recompute; the per-family path copies them and keeps its own marker
// accumulation order. Cells are built lazily, so a dosage combination no
// family reaches is never evaluated and cannot raise an error the old call
// did not raise. The arithmetic inside a cell is the original expression
// sequence, not a rewrite.
struct ZeroRefSibCell {
  bool built;
  int informative;
  int relationship_informative;
  double record_increment;
  double conflict_mass;
  double predictive[3];
  double paternal[3];
  double maternal[3];
  double log_state[3][3];
};

void build_zero_ref_sib_cell(ZeroRefSibCell *cell,
                            const double prior[3],
                            const double log_prior[3],
                            double emission_match,
                            double emission_mismatch,
                            double log_emission_match,
                            double log_emission_mismatch,
                            const double *background_obs,
                            const double *background_log_obs,
                            int n_markers,
                            int marker,
                            bool sire_missing,
                            int sire_dosage,
                            bool dam_missing,
                            int dam_dosage,
                            bool return_model,
                            bool request_conflict_probability,
                            const double transmission[3][3][3]) {
  double log_state[3][3];
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      log_state[sire][dam] = log_prior[sire] + log_prior[dam];
    }
  }
  bool has_evidence = false;
  double log_background = 0.0;

  if (!sire_missing) {
    for (int dam = 0; dam < 3; ++dam) {
      for (int sire = 0; sire < 3; ++sire) {
        log_state[sire][dam] +=
          sire == sire_dosage ? log_emission_match : log_emission_mismatch;
      }
    }
    log_background += background_log_obs[
      marker + static_cast<size_t>(n_markers) * sire_dosage
    ];
    has_evidence = true;
  }

  if (!dam_missing) {
    for (int dam = 0; dam < 3; ++dam) {
      const double log_emission =
        dam == dam_dosage ? log_emission_match : log_emission_mismatch;
      for (int sire = 0; sire < 3; ++sire) {
        log_state[sire][dam] += log_emission;
      }
    }
    log_background += background_log_obs[
      marker + static_cast<size_t>(n_markers) * dam_dosage
    ];
    has_evidence = true;
  }

  if (return_model) {
    for (int dam = 0; dam < 3; ++dam) {
      for (int sire = 0; sire < 3; ++sire) {
        cell->log_state[sire][dam] = log_state[sire][dam];
      }
    }
  }

  double maximum = R_NegInf;
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      if (ISNAN(log_state[sire][dam])) {
        raise_internal_error("Family evidence has zero probability under the requested error model.");
      }
      maximum = std::max(maximum, log_state[sire][dam]);
    }
  }
  if (!R_FINITE(maximum)) {
    raise_internal_error("Family evidence has zero probability under the requested error model.");
  }

  double state_probability[3][3];
  double state_sum = 0.0;
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      state_probability[sire][dam] = std::exp(log_state[sire][dam] - maximum);
      state_sum += state_probability[sire][dam];
    }
  }
  cell->record_increment = maximum + std::log(state_sum) - log_background;
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      state_probability[sire][dam] /= state_sum;
    }
  }

  double child_probability[3] = {0.0, 0.0, 0.0};
  double sire_margin[3] = {0.0, 0.0, 0.0};
  double dam_margin[3] = {0.0, 0.0, 0.0};
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      sire_margin[sire] += state_probability[sire][dam];
      dam_margin[dam] += state_probability[sire][dam];
    }
  }
  double paternal_child_probability[3] = {0.0, 0.0, 0.0};
  double maternal_child_probability[3] = {0.0, 0.0, 0.0};
  for (int child = 0; child < 3; ++child) {
    for (int dam = 0; dam < 3; ++dam) {
      for (int sire = 0; sire < 3; ++sire) {
        child_probability[child] +=
          state_probability[sire][dam] * transmission[sire][dam][child];
        paternal_child_probability[child] +=
          sire_margin[sire] * prior[dam] * transmission[sire][dam][child];
        maternal_child_probability[child] +=
          prior[sire] * dam_margin[dam] * transmission[sire][dam][child];
      }
    }
  }

  double max_background_difference = 0.0;
  double max_relationship_difference = 0.0;
  bool allowed_genotypes[3] = {true, true, true};
  if (!sire_missing && !dam_missing) {
    for (int child = 0; child < 3; ++child) {
      allowed_genotypes[child] =
        transmission[sire_dosage][dam_dosage][child] > 0.0;
    }
  }
  double conflict_mass = 0.0;
  for (int observed = 0; observed < 3; ++observed) {
    double probability = 0.0;
    double paternal_probability = 0.0;
    double maternal_probability = 0.0;
    for (int child = 0; child < 3; ++child) {
      const double emission =
        child == observed ? emission_match : emission_mismatch;
      probability += child_probability[child] * emission;
      paternal_probability += paternal_child_probability[child] * emission;
      maternal_probability += maternal_child_probability[child] * emission;
    }
    if (request_conflict_probability && !allowed_genotypes[observed]) {
      conflict_mass += probability;
    }
    cell->predictive[observed] = std::log(probability);
    cell->paternal[observed] = std::log(paternal_probability);
    cell->maternal[observed] = std::log(maternal_probability);
    const double background_probability =
      background_obs[marker + static_cast<size_t>(n_markers) * observed];
    max_background_difference = std::max(
      max_background_difference,
      std::fabs(probability - background_probability)
    );
    max_relationship_difference = std::max(
      max_relationship_difference,
      std::max(
        std::fabs(probability - paternal_probability),
        std::fabs(probability - maternal_probability)
      )
    );
  }
  cell->conflict_mass = conflict_mass;
  cell->informative =
    has_evidence && max_background_difference > 64.0 * DBL_EPSILON ? 1 : 0;
  cell->relationship_informative =
    has_evidence && max_relationship_difference > 64.0 * DBL_EPSILON ? 1 : 0;
  cell->built = true;
}

void joint_state_relationship_predictive(
    const double *log_state,
    const double *offspring_probability,
    const double *population_prior,
    int marker,
    int n_markers,
    double *full_sib,
    double *paternal_half_sib,
    double *maternal_half_sib) {
  double maximum = R_NegInf;
  for (int index = 0; index < 9; ++index) {
    maximum = std::max(maximum, log_state[index]);
  }

  double state_probability[9];
  double state_sum = 0.0;
  for (int index = 0; index < 9; ++index) {
    state_probability[index] = std::exp(log_state[index] - maximum);
    state_sum += state_probability[index];
  }
  double sire_margin[3] = {0.0, 0.0, 0.0};
  double dam_margin[3] = {0.0, 0.0, 0.0};
  for (int dam = 0; dam < 3; ++dam) {
    for (int sire = 0; sire < 3; ++sire) {
      const int index = sire + 3 * dam;
      state_probability[index] /= state_sum;
      sire_margin[sire] += state_probability[index];
      dam_margin[dam] += state_probability[index];
    }
  }

  for (int observed = 0; observed < 3; ++observed) {
    full_sib[observed] = 0.0;
    paternal_half_sib[observed] = 0.0;
    maternal_half_sib[observed] = 0.0;
    for (int dam = 0; dam < 3; ++dam) {
      for (int sire = 0; sire < 3; ++sire) {
        const double kernel = offspring_probability[
          joint_kernel_index(marker, observed, sire, dam, n_markers)
        ];
        full_sib[observed] += state_probability[sire + 3 * dam] * kernel;
        paternal_half_sib[observed] +=
          sire_margin[sire] * population_prior[dam] * kernel;
        maternal_half_sib[observed] +=
          population_prior[sire] * dam_margin[dam] * kernel;
      }
    }
  }
}

bool joint_marker_informative(const double *predictive,
                              const double *background_obs,
                              int marker, int n_markers) {
  for (int observed = 0; observed < 3; ++observed) {
    const double background = background_obs[
      marker + static_cast<size_t>(n_markers) * observed
    ];
    if (std::fabs(predictive[observed] - background) > 64.0 * DBL_EPSILON) {
      return true;
    }
  }
  return false;
}

bool joint_relationship_marker_informative(const double *full_sib,
                                           const double *paternal_half_sib,
                                           const double *maternal_half_sib) {
  for (int observed = 0; observed < 3; ++observed) {
    if (
      std::fabs(full_sib[observed] - paternal_half_sib[observed]) >
        64.0 * DBL_EPSILON ||
      std::fabs(full_sib[observed] - maternal_half_sib[observed]) >
        64.0 * DBL_EPSILON
    ) {
      return true;
    }
  }
  return false;
}

} // namespace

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
        return std::strcmp(CHAR(STRING_ELT(family_id_sexp, left)),
          CHAR(STRING_ELT(family_id_sexp, right))) < 0;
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

extern "C" SEXP family_predictive_scores_cpp(SEXP test_geno_sexp,
                                                    SEXP sire_sexp,
                                                    SEXP dam_sexp,
                                                    SEXP ref_sib_geno_sexp,
                                                    SEXP ref_sib_family_sexp,
                                                    SEXP ref_sib_weight_sexp,
                                                    SEXP error_rate_sexp,
                                                    SEXP population_af_sexp,
                                                    SEXP ref_sib_contamination_sexp,
                                                    SEXP return_model_sexp,
                                                    SEXP request_conflict_probability_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!isReal(test_geno_sexp) || !isReal(sire_sexp) || !isReal(dam_sexp) ||
      !isReal(ref_sib_geno_sexp) || !isInteger(ref_sib_family_sexp) ||
      !isReal(ref_sib_weight_sexp) || !isReal(error_rate_sexp) ||
      !isReal(population_af_sexp) || !isReal(ref_sib_contamination_sexp)) {
    raise_internal_error("Invalid input types for family_predictive_scores_cpp.");
  }

  SEXP test_dim = getAttrib(test_geno_sexp, R_DimSymbol);
  SEXP sire_dim = getAttrib(sire_sexp, R_DimSymbol);
  SEXP dam_dim = getAttrib(dam_sexp, R_DimSymbol);
  SEXP ref_sib_dim = getAttrib(ref_sib_geno_sexp, R_DimSymbol);
  if (TYPEOF(test_dim) != INTSXP || TYPEOF(sire_dim) != INTSXP ||
      TYPEOF(dam_dim) != INTSXP || TYPEOF(ref_sib_dim) != INTSXP ||
      LENGTH(test_dim) != 2 || LENGTH(sire_dim) != 2 ||
      LENGTH(dam_dim) != 2 || LENGTH(ref_sib_dim) != 2) {
    raise_internal_error("Genotype inputs must be matrices.");
  }

  const int n_test = INTEGER(test_dim)[0];
  const int n_markers = INTEGER(test_dim)[1];
  const int n_family = INTEGER(sire_dim)[0];
  const int n_ref_sib = INTEGER(ref_sib_dim)[0];

  if (INTEGER(sire_dim)[1] != n_markers || INTEGER(dam_dim)[0] != n_family ||
      INTEGER(dam_dim)[1] != n_markers || INTEGER(ref_sib_dim)[1] != n_markers) {
    raise_internal_error("Family predictive genotype matrices have incompatible dimensions.");
  }
  if (LENGTH(ref_sib_family_sexp) != n_ref_sib || LENGTH(ref_sib_weight_sexp) != n_ref_sib ||
      LENGTH(error_rate_sexp) != n_markers || LENGTH(population_af_sexp) != n_markers ||
      LENGTH(ref_sib_contamination_sexp) != 1 || LENGTH(return_model_sexp) != 1 ||
      LENGTH(request_conflict_probability_sexp) != 1) {
    raise_internal_error("Family predictive vectors have incompatible lengths.");
  }

  const double *test_geno = REAL(test_geno_sexp);
  const double *sire = REAL(sire_sexp);
  const double *dam = REAL(dam_sexp);
  const double *ref_sib_geno = REAL(ref_sib_geno_sexp);
  const int *ref_sib_family = INTEGER(ref_sib_family_sexp);
  const double *ref_sib_weight = REAL(ref_sib_weight_sexp);
  const double *error_rate = REAL(error_rate_sexp);
  const double *population_af = REAL(population_af_sexp);
  const double ref_sib_contamination = REAL(ref_sib_contamination_sexp)[0];
  const bool return_model = asLogical(return_model_sexp) == TRUE;
  const bool request_conflict_probability =
    asLogical(request_conflict_probability_sexp) == TRUE;

  const size_t family_marker_count =
    static_cast<size_t>(n_family) * static_cast<size_t>(n_markers);
  const int output_length =
    10 + (request_conflict_probability ? 1 : 0) + (return_model ? 1 : 0);

  // Allocate every R output before constructing any nontrivial C++ object. A
  // later R allocation or interrupt longjmp cannot then skip a C++ destructor.
  SEXP log_bf = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP predictive_loglik = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP paternal_half_sib_loglik = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP maternal_half_sib_loglik = PROTECT(allocMatrix(REALSXP, n_test, n_family));
  SEXP background_loglik = PROTECT(allocVector(REALSXP, n_test));
  SEXP effective_marker_count = PROTECT(allocMatrix(INTSXP, n_test, n_family));
  SEXP relationship_effective_marker_count = PROTECT(
    allocMatrix(INTSXP, n_test, n_family)
  );
  SEXP informative_marker = PROTECT(allocMatrix(LGLSXP, n_family, n_markers));
  SEXP relationship_informative_marker = PROTECT(
    allocMatrix(LGLSXP, n_family, n_markers)
  );
  SEXP conflict_probability_out = R_NilValue;
  if (request_conflict_probability) {
    conflict_probability_out = PROTECT(
      allocMatrix(REALSXP, n_family, n_markers)
    );
  }
  SEXP record_log_bf_out = PROTECT(allocVector(REALSXP, n_family));
  int n_protect = 10 + (request_conflict_probability ? 1 : 0);

  SEXP family_log_state_out = R_NilValue;
  SEXP predictive_obs_out = R_NilValue;
  SEXP paternal_half_sib_obs_out = R_NilValue;
  SEXP maternal_half_sib_obs_out = R_NilValue;
  SEXP background_obs_out = R_NilValue;
  SEXP joint_model = R_NilValue;
  SEXP joint_names = R_NilValue;
  SEXP family_log_state_dim = R_NilValue;
  SEXP predictive_obs_dim = R_NilValue;
  if (return_model) {
    family_log_state_out = PROTECT(allocVector(
      REALSXP, static_cast<R_xlen_t>(family_marker_count * 9U)
    ));
    family_log_state_dim = PROTECT(allocVector(INTSXP, 4));
    INTEGER(family_log_state_dim)[0] = n_family;
    INTEGER(family_log_state_dim)[1] = n_markers;
    INTEGER(family_log_state_dim)[2] = 3;
    INTEGER(family_log_state_dim)[3] = 3;
    setAttrib(family_log_state_out, R_DimSymbol, family_log_state_dim);

    predictive_obs_out = PROTECT(allocVector(
      REALSXP, static_cast<R_xlen_t>(family_marker_count * 3U)
    ));
    predictive_obs_dim = PROTECT(allocVector(INTSXP, 3));
    INTEGER(predictive_obs_dim)[0] = n_family;
    INTEGER(predictive_obs_dim)[1] = n_markers;
    INTEGER(predictive_obs_dim)[2] = 3;
    setAttrib(predictive_obs_out, R_DimSymbol, predictive_obs_dim);

    paternal_half_sib_obs_out = PROTECT(allocVector(
      REALSXP, static_cast<R_xlen_t>(family_marker_count * 3U)
    ));
    maternal_half_sib_obs_out = PROTECT(allocVector(
      REALSXP, static_cast<R_xlen_t>(family_marker_count * 3U)
    ));
    setAttrib(paternal_half_sib_obs_out, R_DimSymbol, predictive_obs_dim);
    setAttrib(maternal_half_sib_obs_out, R_DimSymbol, predictive_obs_dim);

    background_obs_out = PROTECT(allocMatrix(REALSXP, n_markers, 3));
    joint_model = PROTECT(allocVector(VECSXP, 8));
    SET_VECTOR_ELT(joint_model, 0, predictive_obs_out);
    SET_VECTOR_ELT(joint_model, 1, paternal_half_sib_obs_out);
    SET_VECTOR_ELT(joint_model, 2, maternal_half_sib_obs_out);
    SET_VECTOR_ELT(joint_model, 3, background_obs_out);
    SET_VECTOR_ELT(joint_model, 4, informative_marker);
    SET_VECTOR_ELT(joint_model, 5, relationship_informative_marker);
    SET_VECTOR_ELT(joint_model, 6, family_log_state_out);
    SET_VECTOR_ELT(joint_model, 7, record_log_bf_out);
    joint_names = PROTECT(allocVector(STRSXP, 8));
    SET_STRING_ELT(joint_names, 0, mkChar("predictive_obs"));
    SET_STRING_ELT(joint_names, 1, mkChar("paternal_half_sib_obs"));
    SET_STRING_ELT(joint_names, 2, mkChar("maternal_half_sib_obs"));
    SET_STRING_ELT(joint_names, 3, mkChar("background_obs"));
    SET_STRING_ELT(joint_names, 4, mkChar("informative"));
    SET_STRING_ELT(joint_names, 5, mkChar("relationship_informative"));
    SET_STRING_ELT(joint_names, 6, mkChar("family_log_state"));
    SET_STRING_ELT(joint_names, 7, mkChar("record_log_bf"));
    setAttrib(joint_model, R_NamesSymbol, joint_names);
    n_protect += 9;
  }

  SEXP out = PROTECT(allocVector(VECSXP, output_length));
  ++n_protect;
  SET_VECTOR_ELT(out, 0, log_bf);
  SET_VECTOR_ELT(out, 1, predictive_loglik);
  SET_VECTOR_ELT(out, 2, paternal_half_sib_loglik);
  SET_VECTOR_ELT(out, 3, maternal_half_sib_loglik);
  SET_VECTOR_ELT(out, 4, background_loglik);
  SET_VECTOR_ELT(out, 5, effective_marker_count);
  SET_VECTOR_ELT(out, 6, relationship_effective_marker_count);
  SET_VECTOR_ELT(out, 7, informative_marker);
  SET_VECTOR_ELT(out, 8, relationship_informative_marker);
  SET_VECTOR_ELT(out, 9, record_log_bf_out);
  int output_index = 10;
  if (request_conflict_probability) {
    SET_VECTOR_ELT(out, output_index, conflict_probability_out);
    ++output_index;
  }
  if (return_model) {
    SET_VECTOR_ELT(out, output_index, joint_model);
    ++output_index;
  }
  SEXP names = PROTECT(allocVector(STRSXP, output_length));
  ++n_protect;
  SET_STRING_ELT(names, 0, mkChar("log_bf_matrix"));
  SET_STRING_ELT(names, 1, mkChar("predictive_loglik_matrix"));
  SET_STRING_ELT(names, 2, mkChar("paternal_half_sib_loglik_matrix"));
  SET_STRING_ELT(names, 3, mkChar("maternal_half_sib_loglik_matrix"));
  SET_STRING_ELT(names, 4, mkChar("background_loglik"));
  SET_STRING_ELT(names, 5, mkChar("effective_marker_count"));
  SET_STRING_ELT(names, 6, mkChar("relationship_effective_marker_count"));
  SET_STRING_ELT(names, 7, mkChar("informative_marker"));
  SET_STRING_ELT(names, 8, mkChar("relationship_informative_marker"));
  SET_STRING_ELT(names, 9, mkChar("record_log_bf"));
  output_index = 10;
  if (request_conflict_probability) {
    SET_STRING_ELT(names, output_index, mkChar("conflict_probability"));
    ++output_index;
  }
  if (return_model) {
    SET_STRING_ELT(names, output_index, mkChar("joint_model"));
  }
  setAttrib(out, R_NamesSymbol, names);

  std::vector<std::vector<int> > family_ref_sibs(n_family);
  for (int aa = 0; aa < n_ref_sib; ++aa) {
    const int family = ref_sib_family[aa] - 1;
    if (family < 0 || family >= n_family) {
      raise_internal_error("Reference sibling family indices must refer to candidate families.");
    }
    family_ref_sibs[family].push_back(aa);
  }

  double transmission[3][3][3];
  for (int ss = 0; ss < 3; ++ss) {
    for (int dd = 0; dd < 3; ++dd) {
      const double p_sire = ss / 2.0;
      const double p_dam = dd / 2.0;
      transmission[ss][dd][0] = (1.0 - p_sire) * (1.0 - p_dam);
      transmission[ss][dd][1] =
        p_sire * (1.0 - p_dam) + (1.0 - p_sire) * p_dam;
      transmission[ss][dd][2] = p_sire * p_dam;
    }
  }

  std::vector<double> predictive_log_obs(family_marker_count * 3U, NA_REAL);
  std::vector<double> paternal_half_sib_log_obs(family_marker_count * 3U, NA_REAL);
  std::vector<double> maternal_half_sib_log_obs(family_marker_count * 3U, NA_REAL);
  std::vector<double> background_obs(static_cast<size_t>(n_markers) * 3U, NA_REAL);
  std::vector<double> background_log_obs(
    static_cast<size_t>(n_markers) * 3U,
    NA_REAL
  );
  std::vector<int> informative(family_marker_count, 0);
  std::vector<int> relationship_informative(family_marker_count, 0);
  std::vector<double> conflict_probability;
  if (request_conflict_probability) {
    conflict_probability.assign(family_marker_count, 0.0);
  }
  std::vector<double> record_log_bf(n_family, 0.0);
  std::vector<double> family_log_state;
  if (return_model) {
    family_log_state.assign(family_marker_count * 9U, NA_REAL);
  }
  const bool reuse_zero_ref_sib = n_ref_sib == 0;
  std::vector<ZeroRefSibCell> zero_cells(reuse_zero_ref_sib ? 16U : 0U);

  for (int mm = 0; mm < n_markers; ++mm) {
    const double p = population_af[mm];
    const double prior[3] = {
      (1.0 - p) * (1.0 - p),
      2.0 * p * (1.0 - p),
      p * p
    };
    const double marker_error = error_rate[mm];
    // H13c: the same log calls on the same marker-level inputs, hoisted out
    // of the family loop. Each cached value is the identical std::log result;
    // the additions below keep their original order.
    const double emission_match = 1.0 - marker_error;
    const double emission_mismatch = marker_error / 2.0;
    const double log_emission_match = std::log(emission_match);
    const double log_emission_mismatch = std::log(emission_mismatch);
    const double log_prior[3] = {
      std::log(prior[0]),
      std::log(prior[1]),
      std::log(prior[2])
    };
    if (reuse_zero_ref_sib) {
      for (int index = 0; index < 16; ++index) {
        zero_cells[index].built = false;
      }
    }

    for (int observed = 0; observed < 3; ++observed) {
      double probability = 0.0;
      for (int truth = 0; truth < 3; ++truth) {
        const double emission = truth == observed ? 1.0 - marker_error : marker_error / 2.0;
        probability += prior[truth] * emission;
      }
      const size_t background_index =
        mm + static_cast<size_t>(n_markers) * observed;
      background_obs[background_index] = probability;
      background_log_obs[background_index] = std::log(probability);
    }

    for (int ff = 0; ff < n_family; ++ff) {
      if (reuse_zero_ref_sib) {
        const double sire_observed = matrix_value(sire, n_family, ff, mm);
        const bool sire_is_missing = is_missing(sire_observed);
        int sire_dosage = -1;
        if (!sire_is_missing) {
          sire_dosage = static_cast<int>(sire_observed);
          if (sire_dosage < 0 || sire_dosage > 2 ||
              sire_observed != sire_dosage) {
            raise_internal_error("Parent genotypes must use dosage encoding 0/1/2/NA.");
          }
        }
        const double dam_observed = matrix_value(dam, n_family, ff, mm);
        const bool dam_is_missing = is_missing(dam_observed);
        int dam_dosage = -1;
        if (!dam_is_missing) {
          dam_dosage = static_cast<int>(dam_observed);
          if (dam_dosage < 0 || dam_dosage > 2 || dam_observed != dam_dosage) {
            raise_internal_error("Parent genotypes must use dosage encoding 0/1/2/NA.");
          }
        }
        const int cell_index =
          (sire_is_missing ? 3 : sire_dosage) +
          4 * (dam_is_missing ? 3 : dam_dosage);
        ZeroRefSibCell &cell = zero_cells[cell_index];
        if (!cell.built) {
          build_zero_ref_sib_cell(
            &cell, prior, log_prior, emission_match, emission_mismatch,
            log_emission_match, log_emission_mismatch,
            background_obs.data(), background_log_obs.data(),
            n_markers, mm, sire_is_missing, sire_dosage,
            dam_is_missing, dam_dosage, return_model,
            request_conflict_probability, transmission
          );
        }
        if (return_model) {
          for (int dd = 0; dd < 3; ++dd) {
            for (int ss = 0; ss < 3; ++ss) {
              family_log_state[
                joint_state_index(ff, mm, ss, dd, n_family, n_markers)
              ] = cell.log_state[ss][dd];
            }
          }
        }
        record_log_bf[ff] += cell.record_increment;
        for (int observed = 0; observed < 3; ++observed) {
          const size_t output_index =
            ff + static_cast<size_t>(n_family) *
              (mm + static_cast<size_t>(n_markers) * observed);
          predictive_log_obs[output_index] = cell.predictive[observed];
          paternal_half_sib_log_obs[output_index] = cell.paternal[observed];
          maternal_half_sib_log_obs[output_index] = cell.maternal[observed];
        }
        if (request_conflict_probability) {
          conflict_probability[ff + static_cast<size_t>(n_family) * mm] =
            cell.conflict_mass;
        }
        informative[ff + static_cast<size_t>(n_family) * mm] =
          cell.informative;
        relationship_informative[ff + static_cast<size_t>(n_family) * mm] =
          cell.relationship_informative;
        continue;
      }
      double log_state[3][3];
      for (int dd = 0; dd < 3; ++dd) {
        for (int ss = 0; ss < 3; ++ss) {
          log_state[ss][dd] = log_prior[ss] + log_prior[dd];
        }
      }
      bool has_evidence = false;
      double log_background = 0.0;

      const double sire_observed = matrix_value(sire, n_family, ff, mm);
      if (!is_missing(sire_observed)) {
        const int observed = static_cast<int>(sire_observed);
        if (observed < 0 || observed > 2 || sire_observed != observed) {
          raise_internal_error("Parent genotypes must use dosage encoding 0/1/2/NA.");
        }
        for (int dd = 0; dd < 3; ++dd) {
          for (int ss = 0; ss < 3; ++ss) {
            log_state[ss][dd] +=
              ss == observed ? log_emission_match : log_emission_mismatch;
          }
        }
        log_background += background_log_obs[
          mm + static_cast<size_t>(n_markers) * observed
        ];
        has_evidence = true;
      }

      const double dam_observed = matrix_value(dam, n_family, ff, mm);
      if (!is_missing(dam_observed)) {
        const int observed = static_cast<int>(dam_observed);
        if (observed < 0 || observed > 2 || dam_observed != observed) {
          raise_internal_error("Parent genotypes must use dosage encoding 0/1/2/NA.");
        }
        for (int dd = 0; dd < 3; ++dd) {
          const double log_emission =
            dd == observed ? log_emission_match : log_emission_mismatch;
          for (int ss = 0; ss < 3; ++ss) {
            log_state[ss][dd] += log_emission;
          }
        }
        log_background += background_log_obs[
          mm + static_cast<size_t>(n_markers) * observed
        ];
        has_evidence = true;
      }

      const std::vector<int> &ref_sibs = family_ref_sibs[ff];
      for (size_t index = 0; index < ref_sibs.size(); ++index) {
        const int aa = ref_sibs[index];
        const double ref_sib_observed = matrix_value(ref_sib_geno, n_ref_sib, aa, mm);
        if (is_missing(ref_sib_observed) || ref_sib_weight[aa] == 0.0) {
          continue;
        }
        const int observed = static_cast<int>(ref_sib_observed);
        if (observed < 0 || observed > 2 || ref_sib_observed != observed) {
          raise_internal_error("Reference-sibling genotypes must use dosage encoding 0/1/2/NA.");
        }

        const double background_probability =
          background_obs[mm + static_cast<size_t>(n_markers) * observed];
        for (int dd = 0; dd < 3; ++dd) {
          for (int ss = 0; ss < 3; ++ss) {
            double family_probability = 0.0;
            for (int child = 0; child < 3; ++child) {
              const double emission =
                child == observed ? 1.0 - marker_error : marker_error / 2.0;
              family_probability += transmission[ss][dd][child] * emission;
            }
            const double robust_probability =
              (1.0 - ref_sib_contamination) * family_probability +
              ref_sib_contamination * background_probability;
            log_state[ss][dd] += ref_sib_weight[aa] * std::log(robust_probability);
          }
        }
        log_background += ref_sib_weight[aa] * background_log_obs[
          mm + static_cast<size_t>(n_markers) * observed
        ];
        has_evidence = true;
      }

      if (return_model) {
        for (int dd = 0; dd < 3; ++dd) {
          for (int ss = 0; ss < 3; ++ss) {
            family_log_state[
              joint_state_index(ff, mm, ss, dd, n_family, n_markers)
            ] = log_state[ss][dd];
          }
        }
      }

      double maximum = R_NegInf;
      for (int dd = 0; dd < 3; ++dd) {
        for (int ss = 0; ss < 3; ++ss) {
          if (ISNAN(log_state[ss][dd])) {
            raise_internal_error("Family evidence has zero probability under the requested error model.");
          }
          maximum = std::max(maximum, log_state[ss][dd]);
        }
      }
      if (!R_FINITE(maximum)) {
        raise_internal_error("Family evidence has zero probability under the requested error model.");
      }

      double state_probability[3][3];
      double state_sum = 0.0;
      for (int dd = 0; dd < 3; ++dd) {
        for (int ss = 0; ss < 3; ++ss) {
          state_probability[ss][dd] = std::exp(log_state[ss][dd] - maximum);
          state_sum += state_probability[ss][dd];
        }
      }
      record_log_bf[ff] += maximum + std::log(state_sum) - log_background;
      for (int dd = 0; dd < 3; ++dd) {
        for (int ss = 0; ss < 3; ++ss) {
          state_probability[ss][dd] /= state_sum;
        }
      }

      double child_probability[3] = {0.0, 0.0, 0.0};
      double sire_margin[3] = {0.0, 0.0, 0.0};
      double dam_margin[3] = {0.0, 0.0, 0.0};
      for (int dd = 0; dd < 3; ++dd) {
        for (int ss = 0; ss < 3; ++ss) {
          sire_margin[ss] += state_probability[ss][dd];
          dam_margin[dd] += state_probability[ss][dd];
        }
      }
      double paternal_child_probability[3] = {0.0, 0.0, 0.0};
      double maternal_child_probability[3] = {0.0, 0.0, 0.0};
      for (int child = 0; child < 3; ++child) {
        for (int dd = 0; dd < 3; ++dd) {
          for (int ss = 0; ss < 3; ++ss) {
            child_probability[child] +=
              state_probability[ss][dd] * transmission[ss][dd][child];
            paternal_child_probability[child] +=
              sire_margin[ss] * prior[dd] * transmission[ss][dd][child];
            maternal_child_probability[child] +=
              prior[ss] * dam_margin[dd] * transmission[ss][dd][child];
          }
        }
      }

      double max_background_difference = 0.0;
      double max_relationship_difference = 0.0;
      // Design 4.2.2: mass on offspring dosages the observed parents cannot
      // produce. Either parent missing means "all dosages allowed", matching
      // `.compute_allowed_genotypes()`.
      bool allowed_genotypes[3] = {true, true, true};
      if (!is_missing(sire_observed) && !is_missing(dam_observed)) {
        const int sire_dosage = static_cast<int>(sire_observed);
        const int dam_dosage = static_cast<int>(dam_observed);
        for (int child = 0; child < 3; ++child) {
          allowed_genotypes[child] =
            transmission[sire_dosage][dam_dosage][child] > 0.0;
        }
      }
      double conflict_mass = 0.0;
      for (int observed = 0; observed < 3; ++observed) {
        double probability = 0.0;
        double paternal_probability = 0.0;
        double maternal_probability = 0.0;
        for (int child = 0; child < 3; ++child) {
          const double emission =
            child == observed ? emission_match : emission_mismatch;
          probability += child_probability[child] * emission;
          paternal_probability += paternal_child_probability[child] * emission;
          maternal_probability += maternal_child_probability[child] * emission;
        }
        if (request_conflict_probability && !allowed_genotypes[observed]) {
          conflict_mass += probability;
        }
        const size_t output_index =
          ff + static_cast<size_t>(n_family) *
            (mm + static_cast<size_t>(n_markers) * observed);
        predictive_log_obs[output_index] = std::log(probability);
        paternal_half_sib_log_obs[output_index] = std::log(paternal_probability);
        maternal_half_sib_log_obs[output_index] = std::log(maternal_probability);
        const double background_probability =
          background_obs[mm + static_cast<size_t>(n_markers) * observed];
        max_background_difference = std::max(
          max_background_difference,
          std::fabs(probability - background_probability)
        );
        max_relationship_difference = std::max(
          max_relationship_difference,
          std::max(
            std::fabs(probability - paternal_probability),
            std::fabs(probability - maternal_probability)
          )
        );
      }
      if (request_conflict_probability) {
        conflict_probability[ff + static_cast<size_t>(n_family) * mm] =
          conflict_mass;
      }
      informative[ff + static_cast<size_t>(n_family) * mm] =
        has_evidence && max_background_difference > 64.0 * DBL_EPSILON ? 1 : 0;
      relationship_informative[ff + static_cast<size_t>(n_family) * mm] =
        has_evidence && max_relationship_difference > 64.0 * DBL_EPSILON ? 1 : 0;
    }
  }

  double *log_bf_ptr = REAL(log_bf);
  double *predictive_ptr = REAL(predictive_loglik);
  double *paternal_ptr = REAL(paternal_half_sib_loglik);
  double *maternal_ptr = REAL(maternal_half_sib_loglik);
  double *background_ptr = REAL(background_loglik);
  int *effective_ptr = INTEGER(effective_marker_count);
  int *relationship_effective_ptr = INTEGER(relationship_effective_marker_count);
  int *informative_ptr = LOGICAL(informative_marker);
  int *relationship_informative_ptr = LOGICAL(relationship_informative_marker);
  const size_t output_size = static_cast<size_t>(n_test) * n_family;
  std::fill(log_bf_ptr, log_bf_ptr + output_size, 0.0);
  std::fill(predictive_ptr, predictive_ptr + output_size, 0.0);
  std::fill(paternal_ptr, paternal_ptr + output_size, 0.0);
  std::fill(maternal_ptr, maternal_ptr + output_size, 0.0);
  std::fill(effective_ptr, effective_ptr + static_cast<size_t>(n_test) * n_family, 0);
  std::fill(relationship_effective_ptr, relationship_effective_ptr + output_size, 0);
  std::copy(informative.begin(), informative.end(), informative_ptr);
  std::copy(
    relationship_informative.begin(),
    relationship_informative.end(),
    relationship_informative_ptr
  );
  std::copy(record_log_bf.begin(), record_log_bf.end(), REAL(record_log_bf_out));
  if (request_conflict_probability) {
    std::copy(
      conflict_probability.begin(),
      conflict_probability.end(),
      REAL(conflict_probability_out)
    );
  }
  const std::vector<unsigned char> test_code = encode_dosage_matrix(
    test_geno, n_test, n_markers, "Test"
  );
  std::vector<int> observed_count(n_test, 0);
  std::fill(background_ptr, background_ptr + n_test, 0.0);

  for (int mm = 0; mm < n_markers; ++mm) {
    for (int ii = 0; ii < n_test; ++ii) {
      const unsigned char observed = test_code[
        ii + static_cast<size_t>(n_test) * mm
      ];
      if (observed == missing_dosage) {
        continue;
      }
      background_ptr[ii] += background_log_obs[
        mm + static_cast<size_t>(n_markers) * observed
      ];
      ++observed_count[ii];
    }
  }

  for (int ff = 0; ff < n_family; ++ff) {
    const size_t family_output = static_cast<size_t>(n_test) * ff;
    for (int mm = 0; mm < n_markers; ++mm) {
      const bool marker_informative = informative[
        ff + static_cast<size_t>(n_family) * mm
      ] != 0;
      const bool marker_relationship_informative = relationship_informative[
        ff + static_cast<size_t>(n_family) * mm
      ] != 0;
      double family_log_probability[3];
      double paternal_log_probability[3];
      double maternal_log_probability[3];
      double marker_log_bf[3];
      for (int observed = 0; observed < 3; ++observed) {
        family_log_probability[observed] = predictive_log_obs[
          ff + static_cast<size_t>(n_family) *
            (mm + static_cast<size_t>(n_markers) * observed)
        ];
        paternal_log_probability[observed] = paternal_half_sib_log_obs[
          ff + static_cast<size_t>(n_family) *
            (mm + static_cast<size_t>(n_markers) * observed)
        ];
        maternal_log_probability[observed] = maternal_half_sib_log_obs[
          ff + static_cast<size_t>(n_family) *
            (mm + static_cast<size_t>(n_markers) * observed)
        ];
        marker_log_bf[observed] = family_log_probability[observed] -
          background_log_obs[
            mm + static_cast<size_t>(n_markers) * observed
          ];
      }
      for (int ii = 0; ii < n_test; ++ii) {
        const unsigned char observed = test_code[
          ii + static_cast<size_t>(n_test) * mm
        ];
        if (observed == missing_dosage) {
          continue;
        }
        const size_t output = family_output + ii;
        predictive_ptr[output] += family_log_probability[observed];
        paternal_ptr[output] += paternal_log_probability[observed];
        maternal_ptr[output] += maternal_log_probability[observed];
        if (marker_informative) {
          log_bf_ptr[output] += marker_log_bf[observed];
          ++effective_ptr[output];
        }
        if (marker_relationship_informative) {
          ++relationship_effective_ptr[output];
        }
      }
    }
  }

  for (int ii = 0; ii < n_test; ++ii) {
    if (observed_count[ii] == 0) {
      background_ptr[ii] = NA_REAL;
      for (int ff = 0; ff < n_family; ++ff) {
        const size_t output = ii + static_cast<size_t>(n_test) * ff;
        log_bf_ptr[output] = NA_REAL;
        predictive_ptr[output] = NA_REAL;
        paternal_ptr[output] = NA_REAL;
        maternal_ptr[output] = NA_REAL;
      }
    }
  }

  if (return_model) {
    std::copy(
      family_log_state.begin(),
      family_log_state.end(),
      REAL(family_log_state_out)
    );
    for (size_t index = 0; index < predictive_log_obs.size(); ++index) {
      REAL(predictive_obs_out)[index] = std::exp(predictive_log_obs[index]);
    }
    for (size_t index = 0; index < paternal_half_sib_log_obs.size(); ++index) {
      REAL(paternal_half_sib_obs_out)[index] = std::exp(
        paternal_half_sib_log_obs[index]
      );
      REAL(maternal_half_sib_obs_out)[index] = std::exp(
        maternal_half_sib_log_obs[index]
      );
    }
    std::copy(
      background_obs.begin(),
      background_obs.end(),
      REAL(background_obs_out)
    );
  }

  UNPROTECT(n_protect);
  return out;
  });
}

extern "C" SEXP pair_scores_cpp(SEXP genotype, SEXP pairs, SEXP log_probability, SEXP threads) {
  return call_boundary([&]() -> SEXP {
  if (!Rf_isReal(genotype) || !Rf_isInteger(pairs) || !Rf_isReal(log_probability) ||
      !Rf_isInteger(threads) || XLENGTH(threads) != 1) {
    raise_internal_error("pair_scores_cpp expects real genotype/log-probability matrices, an integer pair matrix and one integer thread count.");
  }
  SEXP genotype_dim = Rf_getAttrib(genotype, R_DimSymbol);
  SEXP pairs_dim = Rf_getAttrib(pairs, R_DimSymbol);
  SEXP probability_dim = Rf_getAttrib(log_probability, R_DimSymbol);
  if (TYPEOF(genotype_dim) != INTSXP || Rf_length(genotype_dim) != 2 ||
      TYPEOF(pairs_dim) != INTSXP || Rf_length(pairs_dim) != 2 ||
      TYPEOF(probability_dim) != INTSXP ||
      !(Rf_length(probability_dim) == 2 || Rf_length(probability_dim) == 3)) {
    raise_internal_error("pair_scores_cpp inputs must retain matrix dimensions.");
  }
  const int n = INTEGER(genotype_dim)[0];
  const int m = INTEGER(genotype_dim)[1];
  const int p = INTEGER(pairs_dim)[0];
  const int pair_columns = INTEGER(pairs_dim)[1];
  const bool probability_shape_ok = Rf_length(probability_dim) == 3
    ? INTEGER(probability_dim)[0] == m && INTEGER(probability_dim)[1] == 9 &&
      INTEGER(probability_dim)[2] == 5
    : XLENGTH(log_probability) == 45 * static_cast<R_xlen_t>(m);
  if (n < 1 || m < 1 || p < 0 || pair_columns != 2 || !probability_shape_ok ||
      XLENGTH(log_probability) != 45 * static_cast<R_xlen_t>(m)) {
    raise_internal_error("pair_scores_cpp input dimensions are incompatible.");
  }
  const int requested_threads = INTEGER(threads)[0];
  if (requested_threads == NA_INTEGER || requested_threads < 1) {
    raise_internal_error("pair_scores_cpp requires a positive thread count.");
  }
  const int *pair_indices = INTEGER(pairs);
  for (R_xlen_t i = 0; i < XLENGTH(pairs); ++i) {
    if (pair_indices[i] == NA_INTEGER || pair_indices[i] < 1 || pair_indices[i] > n) {
      raise_internal_error("pair_scores_cpp pair indices must refer to genotype rows.");
    }
  }
  SEXP scores = PROTECT(Rf_allocMatrix(REALSXP, p, 5));
  SEXP effective = PROTECT(Rf_allocVector(INTSXP, p));
  const double *g = REAL(genotype);
  const double *table = REAL(log_probability);
  const int *indices = INTEGER(pairs);
  double *score_ptr = REAL(scores);
  int *effective_ptr = INTEGER(effective);
  const double missing_value = NA_REAL;
  // The relation table's column layout is `observed + 9 * relation` (9 = 3 x 3
  // observed genotype pairs, 5 relations). For a fixed marker the inner loop
  // needs five values by relation, and those five values are strided by 9 over
  // a span of 45 doubles (360 bytes) -- scattered across five places, one cache
  // line each.
  //
  // After reordering to `marker * 45 + observed * 5 + relation`, the five
  // relations are contiguous. The reordering only moves values; it does **not**
  // change the order of any addition, so the result is bit-for-bit identical.
  // Controlled local A/B on arm64 (pairs=200000 / markers=1129, same code with
  // only this change): 0.935 s -> 0.741 s.
  //
  // The reordering is serial O(45m). For tiny shapes (tens of pairs) it does
  // cost more than the main loop itself, but in absolute terms it is tens of
  // thousands of sequential writes (about 20 microseconds at production
  // m=1129), the same order as one `.Call` boundary, so there is no conditional
  // branch -- keeping a single read path avoids two indexing conventions each
  // going wrong.
  double *table_compact = reinterpret_cast<double*>(
    R_alloc(static_cast<size_t>(45) * static_cast<size_t>(m), sizeof(double))
  );
  for (int marker = 0; marker < m; ++marker) {
    for (int observed = 0; observed < 9; ++observed) {
      for (int relation = 0; relation < 5; ++relation) {
        table_compact[static_cast<size_t>(marker) * 45 + static_cast<size_t>(observed) * 5 + relation] =
          table[marker + static_cast<R_xlen_t>(m) * (observed + 9 * relation)];
      }
    }
  }
  const double *compact = table_compact;
#ifdef _OPENMP
  // Under nested parallelism the main loop no longer runs in parallel;
  // semantically it is single-threaded, so use 1.
  const int n_threads = omp_in_parallel()
    ? 1
    : std::max(1, std::min(requested_threads, omp_get_num_procs()));
#else
  const int n_threads = 1;
#endif
  // Transposed "marker x individual" buffer.
  //
  // The original layout is `g[individual + n * marker]` (individual x marker,
  // column-major). Fixing one individual and walking markers has stride n --
  // n = 11000 in production, 88 KB per step. Reading 8 bytes pulls a whole
  // 64-byte cache line, and the hardware prefetcher cannot chain them, so the
  // kernel is **memory-bandwidth-bound** rather than compute-bound. Controlled
  // local A/B (same code, only the safety valve below set to 0 to force the old
  // path) measured:
  //
  //   production prediction shape (10 million pairs, 1 thread)  65.1 / 72.1 s -> 47.7 / 50.9 s
  //   dispersed-individual shape (100000 pairs, 1 thread)        1.001 s       -> 0.426 s
  //
  // The two paths are bit-for-bit identical (`/tmp/kernel-transpose-verify.R`;
  // full test suite 2694 passed / 0 failed).
  // The gain depends on the size of "individuals in the batch x markers"
  // relative to the last-level cache: the production prediction shape's working
  // set is only about 10 MB and mostly cache-resident, so the speed-up is
  // limited; the more dispersed the individuals, the larger the gain.
  //
  // The transpose covers only **individuals used by this batch**: the same
  // parent is reused by thousands of pairs, so the number of individuals
  // actually moved is far smaller than the number of pairs and the cost is
  // amortized. `transpose_budget` is the safety valve -- when
  // "individuals x markers" exceeds it (for example ultra-dense markers, or a
  // batch whose individuals are almost all distinct), the transpose's own reads
  // and writes would outweigh the gain, so the old path is used unchanged to
  // ensure no shape becomes slower.
  const size_t transpose_budget = 16000000U;
  // **Benchmark comparison** switch for the memory-access path, for A/B only;
  // production leaves it unset and uses the cost criterion above:
  //   SIBSWIFT_KERNEL_TRANSPOSE=0  force the non-transposed path
  //   SIBSWIFT_KERNEL_TRANSPOSE=1  force the transposed path
  // AAPA_KERNEL_TRANSPOSE is the historical alias, kept so recorded benchmark
  // commands stay reproducible.
  // The criterion is an **estimate** of gain vs cost, and estimates can be
  // biased; a switch inside the same compiled artifact lets the two paths be
  // measured **alternately within one process**. This machine has heterogeneous
  // cores, and run-to-run variation across processes or conditions can reach
  // 1.3-2.4x, so without alternating they are not comparable. The
  // `transpose_budget` safety valve still applies in forced mode.
  int transpose_override = -1;
  const char *transpose_env = std::getenv("SIBSWIFT_KERNEL_TRANSPOSE");
  if (transpose_env == NULL) {
    transpose_env = std::getenv("AAPA_KERNEL_TRANSPOSE");
  }
  if (transpose_env != NULL) {
    transpose_override = (transpose_env[0] == '0') ? 0 : 1;
  }
  int *remap = reinterpret_cast<int*>(R_alloc(static_cast<size_t>(n), sizeof(int)));
  const size_t pair_batch = static_cast<size_t>(std::min(4096, p));
  int *gather = reinterpret_cast<int*>(R_alloc(static_cast<size_t>(2) * pair_batch, sizeof(int)));
  const size_t used_capacity = std::min(static_cast<size_t>(n), static_cast<size_t>(2) * pair_batch);
  double *block = reinterpret_cast<double*>(
    R_alloc(used_capacity * static_cast<size_t>(m), sizeof(double))
  );

  for (int first_pair = 0; first_pair < p; first_pair += std::min(4096, p - first_pair)) {
    R_CheckUserInterrupt();
    const int last_pair = first_pair + std::min(4096, p - first_pair);

    size_t gather_size = 0;
    for (int pair = first_pair; pair < last_pair; ++pair) {
      gather[gather_size++] = indices[pair] - 1;
      gather[gather_size++] = indices[static_cast<R_xlen_t>(pair) + p] - 1;
    }
    std::sort(gather, gather + gather_size);
    gather_size = static_cast<size_t>(std::unique(gather, gather + gather_size) - gather);
    const int used = static_cast<int>(gather_size);
    // The transpose's gain (the pair main loop reads contiguous memory) goes
    // entirely to the **parallel** main loop, while the transpose itself is
    // serial -- the more threads, the more expensive the serial part is
    // relative to the whole. The criterion is therefore
    //
    //     rho * threads <= C,   rho = used / (2 * pairs in this batch)
    //
    // The cost is the serial `used * m` strided writes and the gain is the
    // parallel main loop's sequential reads; their ratio is exactly rho, which
    // scales with the thread count -- the measurements below support this
    // **form**. Only C is debatable.
    //
    // C = 0.15 is the **measured break-even point**. Alternating A/B within the
    // same compiled artifact (the transpose switch on vs off, minimum of 5
    // rounds, bitwise equivalence already verified), with pairs=1000 and
    // m=1129 fixed and only used varied. Two independent runs (>1 means the
    // transpose is faster):
    //
    //   rho     1 thread transpose/non-transpose   4 threads transpose/non-transpose
    //   0.050   1.250x  / 1.176x                    1.000x  / 0.857x
    //   0.100   1.071x  / 1.133x                    0.833x  / 0.778x
    //   0.250   0.842x  / 0.810x                    0.455x  / 0.538x
    //   0.500   0.571x  / 0.590x                    0.250x  / 0.259x
    //          (left = first run, right = second run; the second run's machine
    //           was hotter so absolute milliseconds are higher, but every
    //           decision agrees between the two runs)
    //
    // Two patterns are clear: **non-transposed time barely changes with rho**
    // (15-23 ms at 1 thread, 5-7 ms at 4 threads), while **transposed time
    // rises clearly with rho** (12 -> 39 ms at 1 thread). So total transposed
    // time = serial transpose cost (proportional to rho) + parallel main loop
    // (amortized over threads; the main loop itself also speeds up by about
    // 2.5x). Their intersection is C: the single-thread crossing interpolates
    // to rho ~= 0.147 / 0.162 across the two runs, lower at 4 threads
    // (consistent with the "rho * threads" form). C = 0.15 lies between the two
    // runs' crossings and is compatible with all 16 measurement points -- at
    // 1 thread it opens up to rho <= 0.15 (measured +7% / +13% at 0.10), while
    // at 4 threads it tightens to rho <= 0.0375 (measured 1.000x / 0.857x at
    // 0.05; turning it off loses nothing). With the old value C = 1, the two
    // runs chose wrongly on 4/8 and 5/8 measurement points respectively.
    //
    // An older comment at this location recorded a different set of numbers
    // ("single-thread scan is also 1.14x at rho=0.5", "8 threads find shape
    // 0.74x"), opposite in direction to this table. Those numbers can no longer
    // be checked, and "8 threads find shape 0.74x" is self-contradictory:
    // rho*8 = 4 > 1 means the criterion **already disables** the transpose at 8
    // threads, so it should be exactly the same as the "budget set to 0"
    // control (1.00x). They appear to have been measured **before** the
    // thread-count criterion was merged in; their single-thread numbers came
    // from cross-run comparisons after modifying and recompiling the code, and
    // this machine has heterogeneous cores with run-to-run variation up to
    // 1.3-2.4x, so cross-run comparisons are not comparable. This table,
    // measured by alternating the switch within one artifact, replaces them.
    //
    // Boundary: the readings above are for m=1129, pairs=1000 (9 MB working
    // set, cache-resident). Both transpose cost and gain are proportional to m,
    // so rho as the independent variable is independent of m; but once the
    // absolute working set exceeds the cache, the transpose's strided writes
    // become more expensive, and the `transpose_budget` below covers that case.
    const bool affordable =
      used > 0 && static_cast<size_t>(used) * static_cast<size_t>(m) <= transpose_budget;
    const bool transposed = transpose_override >= 0
      ? (transpose_override == 1 && affordable)
      : (affordable &&
         static_cast<size_t>(used) * static_cast<size_t>(n_threads) * 10U <=
           static_cast<size_t>(3) * static_cast<size_t>(last_pair - first_pair));
    if (transposed) {
      std::fill(remap, remap + n, -1);
      for (int u = 0; u < used; ++u) {
        remap[gather[u]] = u;
      }
      std::fill(block, block + static_cast<size_t>(used) * static_cast<size_t>(m), missing_value);
      for (int marker = 0; marker < m; ++marker) {
        const double *src = g + static_cast<R_xlen_t>(n) * marker;
        double *dst = block + marker;
        // gather is sorted ascending, so the src reads here are sequential.
        for (int u = 0; u < used; ++u) {
          dst[static_cast<size_t>(m) * u] = src[gather[u]];
        }
      }
    }

    if (transposed) {
#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
#endif
      for (int pair = first_pair; pair < last_pair; ++pair) {
        // The accumulator stays long double: downstream decisions use the
        // **difference** between relation likelihoods (`max.col` picks the
        // maximum, `gap >= threshold`), and with many markers that difference
        // can be as small as double-precision accumulation error, so lowering
        // precision could flip the decision. The table reordering above only
        // changes where values are stored, not the addition order.
        long double sums[5] = {0, 0, 0, 0, 0};
        int count = 0;
        const double *row_a = block + static_cast<size_t>(m) * remap[indices[pair] - 1];
        const double *row_b =
          block + static_cast<size_t>(m) * remap[indices[static_cast<R_xlen_t>(pair) + p] - 1];
        for (int marker = 0; marker < m; ++marker) {
          const double a = row_a[marker];
          const double b = row_b[marker];
          if (std::isnan(a) || std::isnan(b)) continue;
          ++count;
          const int observed = static_cast<int>(a) + 3 * static_cast<int>(b);
          const double *cell = compact + static_cast<R_xlen_t>(marker) * 45 + observed * 5;
          for (int relation = 0; relation < 5; ++relation) {
            sums[relation] += cell[relation];
          }
        }
        effective_ptr[pair] = count;
        for (int relation = 0; relation < 5; ++relation) {
          score_ptr[pair + static_cast<R_xlen_t>(p) * relation] =
          count ? static_cast<double>(sums[relation]) : missing_value;
        }
      }
      continue;
    }

#ifdef _OPENMP
#pragma omp parallel for schedule(static) num_threads(n_threads) if(n_threads > 1)
#endif
    for (int pair = first_pair; pair < last_pair; ++pair) {
      // Same accumulator as the transposed path (see the comment above): keep
      // the compact table layout and still accumulate in long double.
      long double sums[5] = {0, 0, 0, 0, 0};
      int count = 0;
      const int first = indices[pair] - 1;
      const int second = indices[static_cast<R_xlen_t>(pair) + p] - 1;
      for (int marker = 0; marker < m; ++marker) {
        const double a = g[first + static_cast<R_xlen_t>(n) * marker];
        const double b = g[second + static_cast<R_xlen_t>(n) * marker];
        if (std::isnan(a) || std::isnan(b)) continue;
        ++count;
        const int observed = static_cast<int>(a) + 3 * static_cast<int>(b);
        const double *cell = compact + static_cast<R_xlen_t>(marker) * 45 + observed * 5;
        for (int relation = 0; relation < 5; ++relation) {
          sums[relation] += cell[relation];
        }
      }
      effective_ptr[pair] = count;
      for (int relation = 0; relation < 5; ++relation) {
        score_ptr[pair + static_cast<R_xlen_t>(p) * relation] =
        count ? static_cast<double>(sums[relation]) : missing_value;
      }
    }
  }
  SEXP result = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(result, 0, scores);
  SET_VECTOR_ELT(result, 1, effective);
  UNPROTECT(3);
  return result;
  });
}

extern "C" SEXP pair_openmp_cpp(void) {
  return call_boundary([&]() -> SEXP {
#ifdef _OPENMP
  return Rf_ScalarLogical(1);
#else
  return Rf_ScalarLogical(0);
#endif
  });
}

// ---------------------------------------------------------------------------
// score_tests_block_cpp -- compiled kernel for the inner individual loop
// of `.score_tests()`.
//
// The input is the **already log-transformed** within-block probability table
// (the R side splits by `family_block` and passes it in). The kernel only takes
// columns and sums for each "individual x family"; it **does not build any
// column-subset copy** -- and the column-subset copy is the main cost on the R
// side (see benchmarks/reviews/joint-reconstruction-20260915/
// W5-phase-decomposition §5.3: column subset 0.393 ms vs rowSums itself
// 0.033 ms).
//
// Numerical convention -- must be bit-for-bit identical to the R version
// (same directory, §6.1):
//   * Each individual's pass accumulates in **increasing column order**, with a
//     `long double` accumulator. R's `rowSums()` and `sum()` also use an
//     LDOUBLE accumulator for double input, so this **matches** rather than
//     approximates;
//   * Each `log_bf` term first computes `log_probability - log_background` in
//     **double**, then **widens** it to long double for accumulation -- this
//     corresponds to the R version building a `log_ratio` matrix first (double
//     rounding element by element) and then calling `rowSums`;
//   * Non-evidence markers **add 0** rather than multiply by a mask, avoiding
//     bringing NaN from excluded positions into the sum;
//   * When the evidence count is 0, `log_bf` writes 0 **exactly** (matching the
//     R version's `evidence[n == 0L] <- 0`).
//
// Invariants (guaranteed by how the R side constructs the input; the caller is
// responsible; if violated, the R side falls back to the pure R path):
//   * `informative` / `relationship_informative` are **pure** logical vectors
//     with no NA. With NA, `ci[f] != 0` below would treat `NA_LOGICAL` (a
//     nonzero integer value) as "has evidence", while the R side's
//     `as.integer(rowSums(x))` gives NA for rows containing NA -- the two
//     **silently disagree** (this kernel counts one more) and neither raises an
//     error, so the R side must fall back rather than let the disagreement
//     happen quietly;
//   * All three probability tables have the same shape and `3 * n_marker`
//     columns;
//   * Each individual's `markers` and `genotype` (values 1..3) have equal
//     length and correspond one-to-one.
// ---------------------------------------------------------------------------
extern "C" SEXP score_tests_block_cpp(SEXP log_predictive_sexp,
                                           SEXP log_paternal_sexp,
                                           SEXP log_maternal_sexp,
                                           SEXP informative_sexp,
                                           SEXP relationship_informative_sexp,
                                           SEXP markers_sexp,
                                           SEXP genotype_sexp,
                                           SEXP log_background_sexp,
                                           SEXP n_marker_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!Rf_isReal(log_predictive_sexp) || !Rf_isReal(log_paternal_sexp) ||
      !Rf_isReal(log_maternal_sexp) || !Rf_isLogical(informative_sexp) ||
      !Rf_isLogical(relationship_informative_sexp) ||
      !Rf_isNewList(markers_sexp) || !Rf_isNewList(genotype_sexp) ||
      !Rf_isNewList(log_background_sexp) || !Rf_isInteger(n_marker_sexp) ||
      XLENGTH(n_marker_sexp) != 1) {
    raise_internal_error("Invalid input types for score_tests_block_cpp.");
  }
  SEXP dim_pred = Rf_getAttrib(log_predictive_sexp, R_DimSymbol);
  SEXP dim_inf = Rf_getAttrib(informative_sexp, R_DimSymbol);
  SEXP dim_rinf = Rf_getAttrib(relationship_informative_sexp, R_DimSymbol);
  if (TYPEOF(dim_pred) != INTSXP || Rf_length(dim_pred) != 2 ||
      TYPEOF(dim_inf) != INTSXP || Rf_length(dim_inf) != 2 ||
      TYPEOF(dim_rinf) != INTSXP || Rf_length(dim_rinf) != 2) {
    raise_internal_error("Probability tables and evidence masks must retain matrix dimensions.");
  }
  const int size = INTEGER(dim_pred)[0];
  const int width = INTEGER(dim_pred)[1];
  const int n_marker = INTEGER(n_marker_sexp)[0];
  const int n_test = Rf_length(markers_sexp);
  if (size < 1 || n_marker <= 0 || n_test < 0 ||
      static_cast<R_xlen_t>(width) != 3 * static_cast<R_xlen_t>(n_marker) ||
      static_cast<R_xlen_t>(size) * width != XLENGTH(log_predictive_sexp)) {
    raise_internal_error("Probability tables must have 3 * n_marker columns and matching lengths.");
  }
  if (INTEGER(dim_inf)[0] != size || INTEGER(dim_inf)[1] != n_marker ||
      static_cast<R_xlen_t>(size) * n_marker != XLENGTH(informative_sexp) ||
      XLENGTH(relationship_informative_sexp) != XLENGTH(informative_sexp) ||
      INTEGER(dim_rinf)[0] != size || INTEGER(dim_rinf)[1] != n_marker) {
    raise_internal_error("Evidence masks must have one row per family and one column per marker.");
  }
  if (Rf_length(genotype_sexp) != n_test ||
      Rf_length(log_background_sexp) != n_test) {
    raise_internal_error("Per-individual inputs must have one entry per scored individual.");
  }
  if (XLENGTH(log_paternal_sexp) != XLENGTH(log_predictive_sexp) ||
      XLENGTH(log_maternal_sexp) != XLENGTH(log_predictive_sexp)) {
    raise_internal_error("The three probability tables must have identical dimensions.");
  }

  SEXP log_bf = PROTECT(allocMatrix(REALSXP, n_test, size));
  SEXP out_pred = PROTECT(allocMatrix(REALSXP, n_test, size));
  SEXP out_pat = PROTECT(allocMatrix(REALSXP, n_test, size));
  SEXP out_mat = PROTECT(allocMatrix(REALSXP, n_test, size));
  SEXP out_eff = PROTECT(allocMatrix(INTSXP, n_test, size));
  SEXP out_reff = PROTECT(allocMatrix(INTSXP, n_test, size));

  const double *lp = REAL(log_predictive_sexp);
  const double *lpa = REAL(log_paternal_sexp);
  const double *lma = REAL(log_maternal_sexp);
  const int *inf = LOGICAL(informative_sexp);
  const int *rinf = LOGICAL(relationship_informative_sexp);
  double *o_bf = REAL(log_bf);
  double *o_pred = REAL(out_pred);
  double *o_pat = REAL(out_pat);
  double *o_mat = REAL(out_mat);
  int *o_eff = INTEGER(out_eff);
  int *o_reff = INTEGER(out_reff);
  SEXP out = PROTECT(allocVector(VECSXP, 6));
  SET_VECTOR_ELT(out, 0, log_bf);
  SET_VECTOR_ELT(out, 1, out_pred);
  SET_VECTOR_ELT(out, 2, out_pat);
  SET_VECTOR_ELT(out, 3, out_mat);
  SET_VECTOR_ELT(out, 4, out_eff);
  SET_VECTOR_ELT(out, 5, out_reff);
  SEXP names = PROTECT(allocVector(STRSXP, 6));
  SET_STRING_ELT(names, 0, Rf_mkChar("log_bf"));
  SET_STRING_ELT(names, 1, Rf_mkChar("predictive_loglik"));
  SET_STRING_ELT(names, 2, Rf_mkChar("paternal_half_sib_loglik"));
  SET_STRING_ELT(names, 3, Rf_mkChar("maternal_half_sib_loglik"));
  SET_STRING_ELT(names, 4, Rf_mkChar("effective"));
  SET_STRING_ELT(names, 5, Rf_mkChar("relationship_effective"));
  Rf_setAttrib(out, R_NamesSymbol, names);

  const size_t block = static_cast<size_t>(size);
  const size_t ld_bytes = 4U * block * sizeof(long double) + 15U;
  char *acc_raw = static_cast<char*>(R_alloc(ld_bytes, 1));
  const uintptr_t acc_aligned =
    (reinterpret_cast<uintptr_t>(acc_raw) + 15U) & ~uintptr_t(15U);
  long double *acc_pred = reinterpret_cast<long double*>(acc_aligned);
  long double *acc_pat = acc_pred + block;
  long double *acc_mat = acc_pred + 2U * block;
  long double *acc_bf = acc_pred + 3U * block;
  int *cnt_eff = reinterpret_cast<int*>(R_alloc(block, sizeof(int)));
  int *cnt_reff = reinterpret_cast<int*>(R_alloc(block, sizeof(int)));

  for (int i = 0; i < n_test; ++i) {
    R_CheckUserInterrupt();
    SEXP markers_i = VECTOR_ELT(markers_sexp, i);
    SEXP geno_i = VECTOR_ELT(genotype_sexp, i);
    SEXP bg_i = VECTOR_ELT(log_background_sexp, i);
    // Element-wise type guard: `INTEGER()` on a non-INTSXP input yields a
    // garbage pointer instead of an error. Note that `genotype` on the R side is
    // `row[markers] + 1L`, i.e. **double**, so the caller (the
    // `.score_tests_block_cpp()` wrapper) converts with `as.integer()`
    // first.
    if (!Rf_isInteger(markers_i) || !Rf_isInteger(geno_i) || !Rf_isReal(bg_i)) {
      raise_internal_error("Per-individual inputs must be integer markers, integer genotypes and numeric log-background.");
    }
    if (Rf_length(geno_i) != Rf_length(markers_i) || Rf_length(bg_i) != Rf_length(markers_i)) {
      raise_internal_error("Per-individual marker, genotype and log-background vectors must be equally long.");
    }
    const int *markers = INTEGER(markers_i);
    const int *geno = INTEGER(geno_i);
    const double *bg = REAL(bg_i);
    const int k = Rf_length(markers_i);

    std::fill(acc_pred, acc_pred + block, 0.0L);
    std::fill(acc_pat, acc_pat + block, 0.0L);
    std::fill(acc_mat, acc_mat + block, 0.0L);
    std::fill(acc_bf, acc_bf + block, 0.0L);
    std::fill(cnt_eff, cnt_eff + block, 0);
    std::fill(cnt_reff, cnt_reff + block, 0);

    // Column numbers are zero-based: the R version's `cols` is
    // `markers + n_marker * (genotype - 1L)` (one-based), which becomes
    // `(marker - 1) + n_marker * (genotype - 1)` in zero-based form.
    // The loop order is "column outer, family inner": for a fixed family f the
    // accumulation order is still increasing column order (the same as rowSums)
    // while `cp[f]` and `ci[f]` are accessed contiguously along f.
    for (int j = 0; j < k; ++j) {
      const int marker = markers[j] - 1;
      const R_xlen_t col = static_cast<R_xlen_t>(marker) +
        static_cast<R_xlen_t>(n_marker) * (geno[j] - 1);
      if (marker < 0 || marker >= n_marker || col < 0 || col >= width) {
        raise_internal_error("Individual marker/genotype indices fall outside the probability tables.");
      }
      const double *cp = lp + block * static_cast<size_t>(col);
      const double *cpa = lpa + block * static_cast<size_t>(col);
      const double *cma = lma + block * static_cast<size_t>(col);
      const int *ci = inf + block * static_cast<size_t>(marker);
      const int *cri = rinf + block * static_cast<size_t>(marker);
      const double bgj = bg[j];
      for (int f = 0; f < size; ++f) {
        acc_pred[f] += static_cast<long double>(cp[f]);
        acc_pat[f] += static_cast<long double>(cpa[f]);
        acc_mat[f] += static_cast<long double>(cma[f]);
        if (ci[f] != 0) {
          ++cnt_eff[f];
          // Subtract in double first, then widen for accumulation: matches the
          // element-wise rounding of the R version's `log_ratio`.
          acc_bf[f] += static_cast<long double>(cp[f] - bgj);
        }
        if (cri[f] != 0) {
          ++cnt_reff[f];
        }
      }
    }

    for (int f = 0; f < size; ++f) {
      const size_t idx = static_cast<size_t>(i) + static_cast<size_t>(n_test) *
        static_cast<size_t>(f);
      o_pred[idx] = static_cast<double>(acc_pred[f]);
      o_pat[idx] = static_cast<double>(acc_pat[f]);
      o_mat[idx] = static_cast<double>(acc_mat[f]);
      o_eff[idx] = cnt_eff[f];
      o_reff[idx] = cnt_reff[f];
      o_bf[idx] = cnt_eff[f] == 0 ? 0.0 : static_cast<double>(acc_bf[f]);
    }
  }

  UNPROTECT(8);
  return out;
  });
}

// ---------------------------------------------------------------------------
// parent_loglik_block_cpp -- compiled kernel for the inner loop of
// `.parent_predictive_loglik()`. Same source and numerical convention as
// `score_tests_block_cpp`, but with a single table and a single summation
// pass: each individual computes `sum_j log_probability[family, cols[j]]` for
// each family.
//
// The numerical conventions and invariants match `score_tests_block_cpp`
// (long double accumulation, element-wise double values first, increasing
// column order); see that kernel's comment above.
// All-missing individuals are **not handled by this kernel**: the R side leaves
// them as NA in `result`.
// ---------------------------------------------------------------------------
extern "C" SEXP parent_loglik_block_cpp(SEXP log_probability_sexp,
                                             SEXP markers_sexp,
                                             SEXP genotype_sexp,
                                             SEXP n_marker_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!Rf_isReal(log_probability_sexp) || !Rf_isNewList(markers_sexp) ||
      !Rf_isNewList(genotype_sexp) || !Rf_isInteger(n_marker_sexp) ||
      XLENGTH(n_marker_sexp) != 1) {
    raise_internal_error("Invalid input types for parent_loglik_block_cpp.");
  }
  SEXP dim_prob = Rf_getAttrib(log_probability_sexp, R_DimSymbol);
  if (TYPEOF(dim_prob) != INTSXP || Rf_length(dim_prob) != 2) {
    raise_internal_error("The probability table must retain matrix dimensions.");
  }
  const int size = INTEGER(dim_prob)[0];
  const int width = INTEGER(dim_prob)[1];
  const int n_marker = INTEGER(n_marker_sexp)[0];
  const int n_test = Rf_length(markers_sexp);
  // Only require that the number of genotype layers per marker **divides** the
  // column width: the R version writes `dim(probability)[3L] * n_marker` here
  // (general), while `3` is currently the only value (`R/reconstruction.R:598`).
  // The column formula `marker + n_marker * (geno - 1)` itself uses only
  // `n_marker`; the real safety guarantee is the element-wise `col < width`
  // check below.
  if (size < 1 || n_marker <= 0 || n_test < 0 || width % n_marker != 0 ||
      width / n_marker < 1 ||
      static_cast<R_xlen_t>(size) * width != XLENGTH(log_probability_sexp)) {
    raise_internal_error("The probability table must have a whole number of genotype layers per marker.");
  }
  if (Rf_length(genotype_sexp) != n_test) {
    raise_internal_error("Per-individual inputs must have one entry per scored individual.");
  }

  SEXP out = PROTECT(allocMatrix(REALSXP, n_test, size));
  const double *lp = REAL(log_probability_sexp);
  double *o = REAL(out);
  const size_t block = static_cast<size_t>(size);
  std::vector<long double> acc(block);

  for (int i = 0; i < n_test; ++i) {
    SEXP markers_i = VECTOR_ELT(markers_sexp, i);
    SEXP geno_i = VECTOR_ELT(genotype_sexp, i);
    if (!Rf_isInteger(markers_i) || !Rf_isInteger(geno_i)) {
      raise_internal_error("Per-individual inputs must be integer markers and integer genotypes.");
    }
    if (Rf_length(geno_i) != Rf_length(markers_i)) {
      raise_internal_error("Per-individual marker and genotype vectors must be equally long.");
    }
    const int *markers = INTEGER(markers_i);
    const int *geno = INTEGER(geno_i);
    const int k = Rf_length(markers_i);
    std::fill(acc.begin(), acc.end(), 0.0L);
    for (int j = 0; j < k; ++j) {
      const int marker = markers[j] - 1;
      const R_xlen_t col = static_cast<R_xlen_t>(marker) +
        static_cast<R_xlen_t>(n_marker) * (geno[j] - 1);
      if (marker < 0 || marker >= n_marker || col < 0 || col >= width) {
        raise_internal_error("Individual marker/genotype indices fall outside the probability table.");
      }
      const double *cp = lp + block * static_cast<size_t>(col);
      for (int f = 0; f < size; ++f) {
        acc[f] += static_cast<long double>(cp[f]);
      }
    }
    for (int f = 0; f < size; ++f) {
      o[static_cast<size_t>(i) + static_cast<size_t>(n_test) *
        static_cast<size_t>(f)] = static_cast<double>(acc[f]);
    }
  }
  UNPROTECT(1);
  return out;
  });
}

// Candidate scoring's reduction must be byte-for-byte identical to R's
// `colSums()`. R is compiled with -O2 by the distribution; if this section were
// compiled with -O0 (the development-load default), the two operand positions
// of x87 addition swap, and the NaN payload left in the result differs when a
// column contains both `NA` and `NaN`. So from this section on the optimization
// level is pinned to -O2, making the arithmetic compile the same way under any
// build method. The directive applies only to functions defined after it; the
// kernels above are unaffected. Non-GCC compilers ignore this directive:
// whether their artifacts may be enabled is decided by the runtime
// floating-point environment readings and the probe battery, not by which
// compiler they are.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("O2")
#endif

// ---------------------------------------------------------------------------
// Candidate scoring reduction kernel
//
// `.candidate_from_cache()` indexes `cache$contribution` by
// `m + M * (parent[m] - 1) + M * 16 * s` (m and s zero-based) into an M x S
// matrix and sums each column. These functions are called only when the R side's
// qualification check passes; the pure-R version of the same rows is always
// kept.
//
// Numerical convention: each column has its own accumulator starting at +0, adds
// terms in increasing marker order into a long double, and converts back to
// double once at the end of the column. No background is added, no
// post-processing is done, and NA/NaN/Inf receive no special handling.
// Indices are always computed with R_xlen_t, never with int times M*16*S.
// ---------------------------------------------------------------------------

extern "C" SEXP candidate_ld_meta_cpp(void) {
  return call_boundary([&]() -> SEXP {
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 5));
  double *y = REAL(out);
  y[0] = static_cast<double>(sizeof(long double));
  y[1] = static_cast<double>(LDBL_MANT_DIG);
  y[2] = static_cast<double>(LDBL_MAX_EXP);
  y[3] = static_cast<double>(LDBL_MIN_EXP);
  y[4] = static_cast<double>(R_XLEN_T_MAX);
  UNPROTECT(1);
  return out;
  });
}

// Six runtime floating-point control readings. The single-candidate entry and
// the batch entry share this one implementation: the batch entry re-checks with
// the same readings after allocating output, and writing it twice would drift
// sooner or later.
static void candidate_fp_read(double *y) {
  y[0] = static_cast<double>(FLT_EVAL_METHOD);
  y[1] = static_cast<double>(fegetround());
#if defined(__x86_64__) || defined(__i386__)
  const unsigned int mxcsr = _mm_getcsr();
  y[2] = static_cast<double>((mxcsr >> 15) & 1u);
  y[3] = static_cast<double>((mxcsr >> 6) & 1u);
  unsigned short control = 0;
  __asm__ __volatile__ ("fnstcw %0" : "=m" (control));
  y[4] = static_cast<double>((control >> 8) & 3u);
  y[5] = static_cast<double>((control >> 10) & 3u);
#else
  y[2] = NA_REAL;
  y[3] = NA_REAL;
  y[4] = NA_REAL;
  y[5] = NA_REAL;
#endif
}

// Runtime state readings: re-read on every entry into the C++ path, never
// cached.
extern "C" SEXP candidate_fp_env_cpp(void) {
  return call_boundary([&]() -> SEXP {
  SEXP out = PROTECT(Rf_allocVector(REALSXP, 6));
  candidate_fp_read(REAL(out));
  UNPROTECT(1);
  return out;
  });
}

// Compile-time admission fact for the R layer.  Installed packages compiled
// with relaxed arithmetic still work; they simply never enter this kernel.
extern "C" SEXP sibswift_compile_fp_safe_cpp(void) {
  return call_boundary([&]() -> SEXP {
  return Rf_ScalarLogical(SIB_CANDIDATE_FP_SAFE);
  });
}

// Reduction for one (candidate, state). Both the per-candidate entry and the
// batch entry call this one implementation: the arithmetic exists in one place
// only, so the batch entry cannot by construction take a different addition
// path. `base` is this state's starting offset in contribution;
// `out_loglik`/`out_effective` point to their result slots.
//
// Force inlining: instruction evidence is obtained by disassembling by symbol,
// and x87 operations must be visible in the entry point's own function body. If
// this were left as a separate function, the two entries would contain only a
// `call`, the evidence would move under this static symbol, and
// `instruction_evidence` in the record would drop from "x87" to "unverified".
#if defined(__GNUC__)
#define CAND_REDUCE_INLINE inline __attribute__((always_inline))
#else
#define CAND_REDUCE_INLINE inline
#endif

static CAND_REDUCE_INLINE void candidate_reduce_state(
                                   const double *x, const int *effective,
                                   const int *parent, R_xlen_t n_marker,
                                   R_xlen_t base, double *out_loglik,
                                   double *out_effective) {
  long double acc = 0.0L;
  R_xlen_t count = 0;
  Rboolean missing = FALSE;
  for (R_xlen_t m = 0; m < n_marker; ++m) {
    const R_xlen_t index = base + m + n_marker *
      static_cast<R_xlen_t>(parent[m] - 1);
    acc += static_cast<long double>(x[index]);
    if (!missing) {
      const int value = effective[index];
      if (value == NA_LOGICAL) {
        missing = TRUE;
      } else if (value == TRUE) {
        ++count;
      }
    }
  }
  *out_loglik = static_cast<double>(acc);
  *out_effective = missing ? NA_REAL : static_cast<double>(count);
}

// Main kernel: returns the M x S reduced loglik and effective counts in one call.
// `contribution_sexp` is a double array with dim = c(M, 16, S),
// `effective_sexp` is a logical array of the same shape, and `parent_sexp` is an
// integer index vector of length M.
extern "C" SEXP candidate_reduce_cpp(SEXP contribution_sexp,
                                          SEXP effective_sexp,
                                          SEXP parent_sexp,
                                          SEXP n_state_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!SIB_CANDIDATE_FP_SAFE) return R_NilValue;
  if (TYPEOF(contribution_sexp) != REALSXP ||
      TYPEOF(effective_sexp) != LGLSXP ||
      TYPEOF(parent_sexp) != INTSXP ||
      TYPEOF(n_state_sexp) != INTSXP ||
      XLENGTH(n_state_sexp) != 1) {
    error("Invalid input types for candidate_reduce_cpp.");
  }
  SEXP dim = Rf_getAttrib(contribution_sexp, R_DimSymbol);
  if (TYPEOF(dim) != INTSXP || Rf_length(dim) != 3) {
    error("The candidate contribution array must keep its three dimensions.");
  }
  const int *dims = INTEGER(dim);
  const R_xlen_t n_marker = static_cast<R_xlen_t>(dims[0]);
  const R_xlen_t n_parent = static_cast<R_xlen_t>(dims[1]);
  const R_xlen_t n_state = static_cast<R_xlen_t>(dims[2]);
  if (n_state != static_cast<R_xlen_t>(INTEGER(n_state_sexp)[0])) {
    error("The state count does not match the contribution array.");
  }
  if (n_parent != 16) {
    error("The candidate contribution array must have 16 parent observations.");
  }
  if (XLENGTH(parent_sexp) != n_marker) {
    error("The parent index vector must have one entry per marker.");
  }
  const R_xlen_t stride = n_marker * 16;
  if (n_state > 0 && stride > R_XLEN_T_MAX / n_state) {
    error("The candidate contribution array exceeds the addressable range.");
  }
  const R_xlen_t expected = stride * n_state;
  if (XLENGTH(contribution_sexp) != expected ||
      XLENGTH(effective_sexp) != expected) {
    error("The candidate contribution arrays do not match their dimensions.");
  }
  SEXP effective_dim = Rf_getAttrib(effective_sexp, R_DimSymbol);
  if (TYPEOF(effective_dim) != INTSXP || Rf_length(effective_dim) != 3) {
    error("The candidate effective array must keep its three dimensions.");
  }
  const int *effective_dims = INTEGER(effective_dim);
  if (effective_dims[0] != dims[0] || effective_dims[1] != dims[1] ||
      effective_dims[2] != dims[2]) {
    error("The candidate effective array does not match the contribution array.");
  }
  const double *x = REAL(contribution_sexp);
  const int *effective = LOGICAL(effective_sexp);
  const int *parent = INTEGER(parent_sexp);
  for (R_xlen_t m = 0; m < n_marker; ++m) {
    if (parent[m] < 1 || parent[m] > 16) {
      error("Parent observation indices must fall in 1..16.");
    }
  }

  SEXP loglik = PROTECT(Rf_allocVector(REALSXP, n_state));
  SEXP effective_out = PROTECT(Rf_allocVector(REALSXP, n_state));
  double *out_loglik = REAL(loglik);
  double *out_effective = REAL(effective_out);
  for (R_xlen_t s = 0; s < n_state; ++s) {
    candidate_reduce_state(x, effective, parent, n_marker, stride * s,
                           &out_loglik[s], &out_effective[s]);
  }

  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SET_VECTOR_ELT(out, 0, loglik);
  SET_VECTOR_ELT(out, 1, effective_out);
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_STRING_ELT(names, 0, Rf_mkChar("loglik"));
  SET_STRING_ELT(names, 1, Rf_mkChar("effective"));
  Rf_setAttrib(out, R_NamesSymbol, names);
  UNPROTECT(4);
  return out;
  });
}

// Batch entry: reduce several candidates of the same family at once, calling the
// shared function candidate by candidate and state by state in the given order.
// `parents_sexp` is a list of length B, each element an integer index vector of
// length M. `fp_expected_sexp` holds the six floating-point control readings R
// just read before the call: this entry reads them again after allocating output
// and before the first accumulation, compares each item, and returns NULL if any
// differs (this batch is not admitted), leaving the caller on the retained
// per-candidate path. Returning NULL is not an error: only invalid arguments
// call error(), and when an error occurs no result has been written to the
// output yet.
extern "C" SEXP candidate_reduce_batch_cpp(SEXP contribution_sexp,
                                                SEXP effective_sexp,
                                                SEXP parents_sexp,
                                                SEXP n_state_sexp,
                                                SEXP fp_expected_sexp) {
  return call_boundary([&]() -> SEXP {
  if (!SIB_CANDIDATE_FP_SAFE) return R_NilValue;
  // 1. Shape and type: the same checks as the per-candidate entry.
  if (TYPEOF(contribution_sexp) != REALSXP ||
      TYPEOF(effective_sexp) != LGLSXP ||
      TYPEOF(parents_sexp) != VECSXP ||
      TYPEOF(n_state_sexp) != INTSXP ||
      XLENGTH(n_state_sexp) != 1 ||
      TYPEOF(fp_expected_sexp) != REALSXP ||
      XLENGTH(fp_expected_sexp) != 6) {
    error("Invalid input types for candidate_reduce_batch_cpp.");
  }
  SEXP dim = Rf_getAttrib(contribution_sexp, R_DimSymbol);
  if (TYPEOF(dim) != INTSXP || Rf_length(dim) != 3) {
    error("The candidate contribution array must keep its three dimensions.");
  }
  const int *dims = INTEGER(dim);
  const R_xlen_t n_marker = static_cast<R_xlen_t>(dims[0]);
  const R_xlen_t n_parent = static_cast<R_xlen_t>(dims[1]);
  const R_xlen_t n_state = static_cast<R_xlen_t>(dims[2]);
  if (n_state != static_cast<R_xlen_t>(INTEGER(n_state_sexp)[0])) {
    error("The state count does not match the contribution array.");
  }
  if (n_parent != 16) {
    error("The candidate contribution array must have 16 parent observations.");
  }
  const R_xlen_t n_batch = XLENGTH(parents_sexp);
  if (n_batch < 1) {
    error("The candidate batch must contain at least one candidate.");
  }
  const R_xlen_t stride = n_marker * 16;
  if (n_state > 0 && stride > R_XLEN_T_MAX / n_state) {
    error("The candidate contribution array exceeds the addressable range.");
  }
  const R_xlen_t expected = stride * n_state;
  if (XLENGTH(contribution_sexp) != expected ||
      XLENGTH(effective_sexp) != expected) {
    error("The candidate contribution arrays do not match their dimensions.");
  }
  SEXP effective_dim = Rf_getAttrib(effective_sexp, R_DimSymbol);
  if (TYPEOF(effective_dim) != INTSXP || Rf_length(effective_dim) != 3) {
    error("The candidate effective array must keep its three dimensions.");
  }
  const int *effective_dims = INTEGER(effective_dim);
  if (effective_dims[0] != dims[0] || effective_dims[1] != dims[1] ||
      effective_dims[2] != dims[2]) {
    error("The candidate effective array does not match the contribution array.");
  }

  // 2. Indices for each candidate: type, length, values. All checked before any
  //    allocation.
  for (R_xlen_t c = 0; c < n_batch; ++c) {
    SEXP item = VECTOR_ELT(parents_sexp, c);
    if (TYPEOF(item) != INTSXP || XLENGTH(item) != n_marker) {
      error("Each parent index vector must be an integer vector with one entry per marker.");
    }
    const int *parent = INTEGER(item);
    for (R_xlen_t m = 0; m < n_marker; ++m) {
      if (parent[m] < 1 || parent[m] > 16) {
        error("Parent observation indices must fall in 1..16.");
      }
    }
  }

  // 3. Output size: each axis fits in the integer range and the product is
  //    addressable.
  if (n_state > 0 && n_batch > R_XLEN_T_MAX / n_state) {
    error("The candidate batch output exceeds the addressable range.");
  }
  if (n_batch * n_state > static_cast<R_xlen_t>(INT_MAX)) {
    error("The candidate batch output exceeds the integer range.");
  }

  // 4. Output: two B x S matrices plus the shell and names. Allocate before
  //    constructing the C++ pointer table so an R allocation failure cannot
  //    longjmp across live C++ destructors.
  SEXP loglik = PROTECT(Rf_allocMatrix(REALSXP, static_cast<int>(n_batch),
                                       static_cast<int>(n_state)));
  SEXP effective_out = PROTECT(Rf_allocMatrix(REALSXP,
                                              static_cast<int>(n_batch),
                                              static_cast<int>(n_state)));
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
  SEXP names = PROTECT(Rf_allocVector(STRSXP, 2));
  SET_VECTOR_ELT(out, 0, loglik);
  SET_VECTOR_ELT(out, 1, effective_out);
  SET_STRING_ELT(names, 0, Rf_mkChar("loglik"));
  SET_STRING_ELT(names, 1, Rf_mkChar("effective"));
  Rf_setAttrib(out, R_NamesSymbol, names);

  // 4b. Obtain all data pointers. REAL()/LOGICAL()/INTEGER() may materialize
  //     ALTREP; this now follows the last allocation.
  const double *x = REAL(contribution_sexp);
  const int *effective = LOGICAL(effective_sexp);
  const int **parent_ptr = reinterpret_cast<const int**>(
    R_alloc(static_cast<size_t>(n_batch), sizeof(const int*))
  );
  for (R_xlen_t c = 0; c < n_batch; ++c) {
    parent_ptr[static_cast<size_t>(c)] =
      INTEGER(VECTOR_ELT(parents_sexp, c));
  }
  const double *fp_expected = REAL(fp_expected_sexp);

  // 5. After allocation and before the first accumulation, read the
  //    floating-point control state again. An expected reading that contains
  //    missing values is treated the same as a measured reading that differs:
  //    this batch is not admitted.
  double fp_now[6];
  candidate_fp_read(fp_now);
  for (int i = 0; i < 6; ++i) {
    if (ISNAN(fp_expected[i]) || fp_now[i] != fp_expected[i]) {
      UNPROTECT(4);
      return R_NilValue;
    }
  }

  // 6. Reduce candidate by candidate and state by state. After this line there
  //    are no more allocations and no more R callbacks.
  double *out_loglik = REAL(loglik);
  double *out_effective = REAL(effective_out);
  for (R_xlen_t c = 0; c < n_batch; ++c) {
    R_CheckUserInterrupt();
    const int *parent = parent_ptr[static_cast<size_t>(c)];
    for (R_xlen_t s = 0; s < n_state; ++s) {
      candidate_reduce_state(x, effective, parent, n_marker, stride * s,
                             &out_loglik[c + n_batch * s],
                             &out_effective[c + n_batch * s]);
    }
  }

  UNPROTECT(4);
  return out;
  });
}
