// Numerical kernels for H3 family-model construction.
//
// The independently checkable primitives and the production component share
// one arithmetic implementation. Their R reference implementations live in
// `R/predictive_likelihood.R`.
//
// Arithmetic conventions:
//   - `sum()`, `rowSums()` and `colSums()` accumulate sequentially in long
//     double;
//   - 1x3 by 3x3 `%*%` calls `dgemv("T")`, whose accumulation differs from
//     both `sum()` and dgemm;
//   - Every multiply-add rounds to double before adding: `volatile`
//     temporaries stop the compiler from merging them into an FMA, because the
//     same expression in R is two independent roundings;
//   - Transcendental functions use `std::` directly; runtime probes and proof
//     comparisons confirm byte-for-byte equivalence;
//   - Do not substitute `pow(x, 0.5)` for `sqrt`.
//
// There are two entry points in this file and one copy of the arithmetic:
//   - `h3_primitive_cpp()` is the proof entry, serving only tests and the
//     proof script; it validates arguments, may raise errors, and returns a
//     single value for a single marker;
//   - `h3_family_model_cpp()` is the production component entry (M3): it
//     processes all families at one marker in one call and returns the base
//     block, `log_state`, `log_background` and evidence masks. It performs only
//     internal invariant checks, and any error is an internal error; the
//     floating-point control state is re-checked after allocating output and
//     returns `NULL` on a mismatch, leaving the original R path in charge.

// A build that relaxes IEEE arithmetic must still install; the original R
// family-model construction is the correctness path.  The flag below makes
// the production entry return NULL, and the R admission layer reports the
// reason.  It is never used to admit a kernel.
#if defined(__FAST_MATH__) || \
    (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__) || \
    defined(__UNSAFE_MATH_OPTIMIZATIONS__) || defined(__ASSOCIATIVE_MATH__) || \
    defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__) || \
    defined(__NO_TRAPPING_MATH__) || \
    (defined(__FLT_EVAL_METHOD__) && __FLT_EVAL_METHOD__ != 0)
#define SIB_H3_FP_SAFE 0
#else
#define SIB_H3_FP_SAFE 1
#endif

#include <cfloat>
#include <climits>
#include <cmath>
#include <cstring>

#include <R.h>
#include <R_ext/Arith.h>
#include <R_ext/BLAS.h>
#include <Rinternals.h>
#include "native_boundary.h"

// Same discipline as the candidate kernel: when development loads at -O0 and
// installation compiles at -O2, the same multiply-add can produce different NaN
// payloads under the two optimization levels. Pinning the optimization level
// makes the proof hold for both methods. This affects only functions defined
// after it.
#if defined(__GNUC__) && !defined(__clang__)
#pragma GCC optimize("O2")
#endif

namespace {

// ---------------------------------------------------------------------------
// P00: parental observed dosage
//
// Rules of `.parent_observation()`: if the element is absent or its value
// is NA/NaN, return `NA_integer_`; otherwise return `as.integer()`. R's
// `as.integer()` truncates toward zero first and then checks the range: after
// truncation, a value greater than `INT_MAX` or less than or equal to `INT_MIN`
// gives NA. Note that `INT_MIN` itself gives NA (it is R's NA_integer_), so
// `-2147483648.0` is NA while `-2147483647.9` is `-2147483647`; at the upper
// end `2147483647.9` truncates to `2147483647` and remains valid. A cold review
// on 2026-10-24 confirmed this empirically with R 4.5.2.
//
// Two differences are **intentional** and are recorded in the preregistration
// correction section:
//   - When `which` is not "sire"/"dam", R cannot find `*_geno` and returns NA;
//     the caller applies the same rule at the entry point (unknown values are no
//     longer treated as dam).
//   - When `marker` is out of bounds, R reports "subscript out of bounds" while
//     this returns NA: the production kernel does no input validation and emits
//     no messages; the caller validates the marker position against the marker
//     count.
// ---------------------------------------------------------------------------

SEXP h3_list_element(SEXP list, const char* name) {
  if (TYPEOF(list) != VECSXP) {
    return R_NilValue;
  }
  SEXP names = Rf_getAttrib(list, R_NamesSymbol);
  if (TYPEOF(names) != STRSXP || XLENGTH(names) != XLENGTH(list)) {
    return R_NilValue;
  }
  for (R_xlen_t i = 0; i < XLENGTH(list); ++i) {
    if (strcmp(CHAR(STRING_ELT(names, i)), name) == 0) {
      return VECTOR_ELT(list, i);
    }
  }
  return R_NilValue;
}

int h3_parent_observation(SEXP parent, bool sire, R_xlen_t marker) {
  SEXP genotype = h3_list_element(parent, sire ? "sire_geno" : "dam_geno");
  if (genotype == R_NilValue || marker < 0 || marker >= XLENGTH(genotype)) {
    return NA_INTEGER;
  }
  double value;
  switch (TYPEOF(genotype)) {
  case REALSXP:
    value = REAL(genotype)[marker];
    break;
  case INTSXP:
    value = static_cast<double>(INTEGER(genotype)[marker]);
    break;
  case LGLSXP:
    value = static_cast<double>(LOGICAL(genotype)[marker]);
    break;
  default:
    return NA_INTEGER;
  }
  if (ISNAN(value)) {
    return NA_INTEGER;
  }
  double truncated = std::trunc(value);
  if (!R_FINITE(truncated) || truncated > INT_MAX || truncated <= INT_MIN) {
    return NA_INTEGER;
  }
  return static_cast<int>(truncated);
}

// Dosage in the ref_sib table. Production uses an integer matrix
// (`read_genotype()` pins the storage mode to integer), so it cannot always be
// read as REALSXP: converting `NA_INTEGER` directly to double gives
// -2147483648.0 rather than `NA_real_`, and the ref_sib would be consumed as a
// valid dosage. Decide by type, consistent with the value rules of
// `h3_parent_observation()`.
double h3_dose_at(SEXP x, R_xlen_t index) {
  switch (TYPEOF(x)) {
  case REALSXP:
    return REAL(x)[index];
  case INTSXP:
    return INTEGER(x)[index] == NA_INTEGER
      ? NA_REAL
      : static_cast<double>(INTEGER(x)[index]);
  case LGLSXP:
    return LOGICAL(x)[index] == NA_LOGICAL
      ? NA_REAL
      : static_cast<double>(LOGICAL(x)[index]);
  default:
    return NA_REAL;
  }
}

// ---------------------------------------------------------------------------
// P06: static base block
//
// `outer(log(prior), log(prior), "+")`, then add the sire emission log by row
// and the dam emission log by column; the background starts at +0 and adds sire
// and then dam in that order. All of it is two independent double roundings,
// with no reduction.
// ---------------------------------------------------------------------------

bool h3_base(int sire_observed, int dam_observed, const double* prior,
             const double* emission, const double* background, double* state,
             double* log_background, bool* has_evidence) {
  double log_prior[3];
  for (int i = 0; i < 3; ++i) {
    log_prior[i] = std::log(prior[i]);
  }
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      state[i + 3 * j] = log_prior[i] + log_prior[j];
    }
  }
  *log_background = 0.0;
  *has_evidence = false;
  // The production entry performs no input validation: an out-of-range dosage
  // would fail in the R path at `emission[, k + 1]`. The kernel only checks the
  // range before addressing, refuses to compute that cell when it is out of
  // range (returns false, and the entry falls back to R), and never reads the
  // 3x3 table with an out-of-range index.
  if (sire_observed != NA_INTEGER && (sire_observed < 0 || sire_observed > 2)) {
    return false;
  }
  if (dam_observed != NA_INTEGER && (dam_observed < 0 || dam_observed > 2)) {
    return false;
  }
  if (sire_observed != NA_INTEGER) {
    double log_emission[3];
    for (int i = 0; i < 3; ++i) {
      log_emission[i] = std::log(emission[i + 3 * sire_observed]);
    }
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 3; ++i) {
        state[i + 3 * j] = state[i + 3 * j] + log_emission[i];
      }
    }
    *log_background = *log_background + std::log(background[sire_observed]);
    *has_evidence = true;
  }
  if (dam_observed != NA_INTEGER) {
    double log_emission[3];
    for (int j = 0; j < 3; ++j) {
      log_emission[j] = std::log(emission[j + 3 * dam_observed]);
    }
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 3; ++i) {
        state[i + 3 * j] = state[i + 3 * j] + log_emission[j];
      }
    }
    *log_background = *log_background + std::log(background[dam_observed]);
    *has_evidence = true;
  }
  return true;
}

// ---------------------------------------------------------------------------
// P07: accumulate ref_sib by ref_sib
//
// Follows the original order of `ref_sib_index`; ref_sibs with a missing dosage
// or zero weight are skipped. For each ref_sib the nine elements first compute
// `weight * ref_sib_log` (double rounding) and then add to the current
// log_state; the background is likewise multiplied and then added.
// ---------------------------------------------------------------------------

bool h3_accumulate(double* state, double* log_background, bool* has_evidence,
                   const double* ref_sib_table_marker, const double* ref_sib_geno,
                   const int* ref_sib_index, const double* weight,
                   R_xlen_t n_ref_sib, const double* background) {
  for (R_xlen_t a = 0; a < n_ref_sib; ++a) {
    R_xlen_t position = ref_sib_index[a] - 1;
    double observed_value = ref_sib_geno[position];
    if (ISNAN(observed_value)) {
      continue;
    }
    double ref_sib_weight = weight[position];
    if (ref_sib_weight == 0.0) {
      continue;
    }
    // Truncate toward zero like `as.integer()`, but first confirm the truncated
    // value falls in 0..2: otherwise the 27-double ref_sib table and the
    // length-3 background below would be read out of bounds. Out of range is
    // not an error; return false so the entry falls back to R (which reports
    // the error there under the original rules).
    double truncated = std::trunc(observed_value);
    if (!R_FINITE(truncated) || truncated < 0.0 || truncated > 2.0) {
      return false;
    }
    int observed = static_cast<int>(truncated);
    // `ref_sib_log_probability` has dimensions (observed dosage, sire, dam):
    // `[observed + 1, , ]` is not nine contiguous values in column-major order,
    // but nine values starting at observed with stride 3.
    const double* ref_sib_log = ref_sib_table_marker + observed;
    for (int k = 0; k < 9; ++k) {
      volatile double product = ref_sib_weight * ref_sib_log[3 * k];
      state[k] = state[k] + product;
    }
    volatile double background_product =
      ref_sib_weight * std::log(background[observed]);
    *log_background = *log_background + background_product;
    *has_evidence = true;
  }
  return true;
}

// ---------------------------------------------------------------------------
// P08: log-sum-exp
//
// First find the maximum under R `max()` rules; when the maximum is
// NA/NaN/Inf/-Inf, return `finite = FALSE` so the R side reports the same error
// from the original function. An -Inf item does not itself cause failure (its
// exponential is 0); only a non-finite maximum fails.
// ---------------------------------------------------------------------------

double h3_log_sum_exp(const double* state, bool* finite) {
  // R's `max()`: any NA returns NA (regardless of where NaN sits), otherwise
  // any NaN returns NaN. Both make `is.finite()` false, and the R side reports
  // the same error.
  bool any_na = false;
  bool any_nan = false;
  double maximum = state[0];
  for (int k = 0; k < 9; ++k) {
    if (ISNA(state[k])) {
      any_na = true;
    } else if (ISNAN(state[k])) {
      any_nan = true;
    } else if (state[k] > maximum || ISNAN(maximum)) {
      maximum = state[k];
    }
  }
  if (any_na) {
    maximum = NA_REAL;
  } else if (any_nan) {
    maximum = R_NaN;
  }
  if (!R_FINITE(maximum)) {
    *finite = false;
    return NA_REAL;
  }
  *finite = true;
  long double total = 0.0L;
  for (int k = 0; k < 9; ++k) {
    total += std::exp(state[k] - maximum);
  }
  return maximum + std::log(static_cast<double>(total));
}

// ---------------------------------------------------------------------------
// P09: nine-state posterior
// ---------------------------------------------------------------------------

void h3_posterior(const double* state, double normalizer, double* out) {
  for (int k = 0; k < 9; ++k) {
    out[k] = std::exp(state[k] - normalizer);
  }
}

// ---------------------------------------------------------------------------
// P10: row sums and column sums (sequential long double accumulation along
// each direction)
// ---------------------------------------------------------------------------

void h3_margins(const double* state, double* row, double* column) {
  for (int i = 0; i < 3; ++i) {
    long double total = 0.0L;
    for (int j = 0; j < 3; ++j) {
      total += state[i + 3 * j];
    }
    row[i] = static_cast<double>(total);
  }
  for (int j = 0; j < 3; ++j) {
    long double total = 0.0L;
    for (int i = 0; i < 3; ++i) {
      total += state[i + 3 * j];
    }
    column[j] = static_cast<double>(total);
  }
}

// ---------------------------------------------------------------------------
// P11: full-sib true offspring distribution
//
// R first computes `state_probability * transmission[, , genotype]` (nine double
// products) and then sums in long double in column-major order.
// ---------------------------------------------------------------------------

void h3_child(const double* state, const double* transmission, double* out) {
  for (int genotype = 0; genotype < 3; ++genotype) {
    long double total = 0.0L;
    for (int j = 0; j < 3; ++j) {
      for (int i = 0; i < 3; ++i) {
        int k = i + 3 * j;
        volatile double product = state[k] * transmission[k + 9 * genotype];
        total += product;
      }
    }
    out[genotype] = static_cast<double>(total);
  }
}

// ---------------------------------------------------------------------------
// P12: half-sib true offspring distribution
//
// The sire side is `outer(sire_margin, prior)` and the dam side is
// `outer(prior, dam_margin)`; the multiplication order of the two outer
// products is not interchangeable.
// ---------------------------------------------------------------------------

void h3_partial_child(const double* shared, const double* unrelated,
                      const double* transmission, bool sire_role,
                      double* out) {
  double state[9];
  for (int j = 0; j < 3; ++j) {
    for (int i = 0; i < 3; ++i) {
      state[i + 3 * j] = sire_role
        ? shared[i] * unrelated[j]
        : unrelated[i] * shared[j];
    }
  }
  h3_child(state, transmission, out);
}

// ---------------------------------------------------------------------------
// P13: true offspring distribution times emission
//
// R's `child %*% emission` (1x3 by 3x3) goes through the vector-matrix routine,
// not dgemm: on 2026-10-24, 20,000 cases were measured on Dell (reference BLAS)
// and on H100 (OpenBLAS), and `dgemv("T")` was 20,000/20,000 byte-for-byte
// identical on both; dgemm on H100 matched only 12,526/20,000. On Dell dgemm
// also matched every case, because the reference BLAS computes both as the same
// naive loop -- that machine's readings therefore cannot distinguish the two
// paths, and only the variant that matched on both machines is written here.
// The transposed problem: y = emission^T %*% child, which is the result of
// `child %*% emission`.
void h3_matmul(const double* child, const double* emission, double* out) {
  const double one = 1.0;
  const double zero = 0.0;
  const int size = 3;
  const int inc = 1;
  F77_CALL(dgemv)("T", &size, &size, &one, emission, &size, child, &inc, &zero,
                  out, &inc FCONE);
}

// ---------------------------------------------------------------------------
// P14: two informativeness masks
//
// The R expressions are
//   has_evidence && any(abs(predictive - background_obs) > 64 * eps)
//   has_evidence && any(abs(predictive - paternal) > 64 * eps |
//                       abs(predictive - maternal) > 64 * eps)
// The threshold is passed in from R (`64 * .Machine$double.eps`); no separate
// number is written here.
//
// Three pieces of semantics must be mirrored item by item:
//   - Subtraction and `abs` are each one double rounding; when the difference is
//     NA/NaN the comparison for that item is NA, not FALSE;
//   - `any()` is TRUE if any item is TRUE (NA does not override TRUE), otherwise
//     NA if any item is NA;
//   - `&&` short-circuits to FALSE when the left side is FALSE (even if the
//     right side is NA).
// ---------------------------------------------------------------------------

// `any()` over item-wise `abs(a - b) > threshold`. Returns TRUE/FALSE/NA_LOGICAL.
int h3_any_above(const double* candidate, const double* reference, int n,
                 double threshold) {
  bool any_true = false;
  bool any_na = false;
  for (int i = 0; i < n; ++i) {
    volatile double difference = candidate[i] - reference[i];
    const double magnitude = std::fabs(difference);
    if (ISNAN(magnitude)) {
      any_na = true;
    } else if (magnitude > threshold) {
      any_true = true;
    }
  }
  if (any_true) return TRUE;
  if (any_na) return NA_LOGICAL;
  return FALSE;
}

// Three-valued version of `any(A | B)`: TRUE if any item is TRUE, otherwise NA
// if any item is NA.
int h3_relationship_any(const double* predictive, const double* paternal,
                        const double* maternal, double threshold) {
  const int left = h3_any_above(predictive, paternal, 3, threshold);
  const int right = h3_any_above(predictive, maternal, 3, threshold);
  if (left == TRUE || right == TRUE) return TRUE;
  if (left == NA_LOGICAL || right == NA_LOGICAL) return NA_LOGICAL;
  return FALSE;
}

// R's `&&`: the left FALSE short-circuits to FALSE, and when the left is NA the
// result is FALSE only if the right is FALSE.
int h3_and(int left, int right) {
  if (left == FALSE) return FALSE;
  if (left == TRUE) return right;
  if (right == FALSE) return FALSE;
  return NA_LOGICAL;
}

// ---------------------------------------------------------------------------
// P15: one-step record BF delta and the cross-marker recursion
//
// R first rounds `normalizer - evidence$log_background` to double and then adds
// `record_log_bf[[family]] + state$record_log_bf` as a double addition; across
// markers the steps follow the original marker order. Each step is one
// independent rounding, and the two cannot be merged into a single long-double
// total.
// ---------------------------------------------------------------------------

double h3_record_delta(double normalizer, double log_background) {
  volatile double difference = normalizer - log_background;
  return difference;
}

double h3_record_total(double initial, double delta) {
  volatile double total = initial + delta;
  return total;
}

// ---------------------------------------------------------------------------
// P16: optional conflict probability
//
// The R expression is `sum(predictive[!allowed])`: the items selected by
// `!allowed` follow the original `sum()` rules -- long double accumulation in
// vector order; if NA/NaN appears, the first one is returned unchanged; if
// ±Inf is present the sum switches to double order (+Inf and -Inf together give
// NaN); an empty set is +0. When NA appears in the allowed set, the selected
// item is NA and follows the same first-item rule.
//
// `allowed` is `allowed_grid[sire + 1, dam + 1, ]` with column-major stride 9.
// When either parent is missing, R uses `rep(TRUE, 3L)`, the set is empty and
// the result is +0.
// ---------------------------------------------------------------------------

// The NA that R's `sum()` returns on encountering NA has already been made
// quiet; an `NA_real_` literal itself carries a signaling payload. The criterion
// compares raw bytes, so a run-time addition is used here to make the payload
// quiet instead of returning `NA_REAL` directly (the P16 task on 2026-10-24
// caught this).
double h3_quiet_na() {
  volatile double missing = NA_REAL;
  volatile double zero = 0.0;
  return missing + zero;
}

double h3_conflict_probability(const double* predictive, const int* allowed,
                               int sire, int dam) {
  if (sire == NA_INTEGER || dam == NA_INTEGER) {
    return 0.0;
  }
  const int* row = allowed + sire + 3 * dam;
  long double total = 0.0L;
  bool infinite = false;
  for (int k = 0; k < 3; ++k) {
    const int flag = row[9 * k];
    double value;
    if (flag == NA_LOGICAL) {
      value = NA_REAL;
    } else if (flag == FALSE) {
      value = predictive[k];
    } else {
      continue;
    }
    if (ISNAN(value)) {
      return R_IsNA(value) ? h3_quiet_na() : value;
    }
    if (!R_FINITE(value)) {
      infinite = true;
    } else {
      total += value;
    }
  }
  if (!infinite) {
    return static_cast<double>(total);
  }
  // R's second pass: with infinities present, add the selected items again in
  // double order.
  double sum = 0.0;
  for (int k = 0; k < 3; ++k) {
    const int flag = row[9 * k];
    if (flag == NA_LOGICAL) {
      sum += h3_quiet_na();
    } else if (flag == FALSE) {
      sum += predictive[k];
    }
  }
  return sum;
}

// ---------------------------------------------------------------------------
// Proof entry
// ---------------------------------------------------------------------------

SEXP h3_scalar_real(SEXP x, const char* what) {
  if (TYPEOF(x) != REALSXP || XLENGTH(x) != 1) {
    Rf_error("h3 proof: `%s` must be a double scalar", what);
  }
  return x;
}

SEXP h3_vector_real(SEXP x, R_xlen_t n, const char* what) {
  if (TYPEOF(x) != REALSXP || XLENGTH(x) != n) {
    Rf_error("h3 proof: `%s` must be a double vector of length %lld",
             what, static_cast<long long>(n));
  }
  return x;
}

SEXP h3_vector_logical(SEXP x, R_xlen_t n, const char* what) {
  if (TYPEOF(x) != LGLSXP || XLENGTH(x) != n) {
    Rf_error("h3 proof: `%s` must be a logical vector of length %lld",
             what, static_cast<long long>(n));
  }
  return x;
}

SEXP h3_scalar_int(SEXP x, const char* what) {
  if (TYPEOF(x) != INTSXP || XLENGTH(x) != 1) {
    Rf_error("h3 proof: `%s` must be an integer scalar", what);
  }
  return x;
}

SEXP h3_scalar_logical(SEXP x, const char* what) {
  if (TYPEOF(x) != LGLSXP || XLENGTH(x) != 1) {
    Rf_error("h3 proof: `%s` must be a logical scalar", what);
  }
  if (LOGICAL(x)[0] == NA_LOGICAL) {
    Rf_error("h3 proof: `%s` must not be NA", what);
  }
  return x;
}

SEXP h3_list_scalar(SEXP x, R_xlen_t length, const char* what) {
  if (TYPEOF(x) != VECSXP || XLENGTH(x) != length) {
    Rf_error("h3 proof: `%s` must be a list of length %lld",
             what, static_cast<long long>(length));
  }
  return x;
}

// Lists returned by the proof entry always carry field names: the structural
// layer must see field order and names, not only the flattened values. The
// production kernel still returns internal buffers without SEXP structure.
SEXP h3_names(SEXP out, const char* const* names, R_xlen_t n) {
  SEXP labels = PROTECT(Rf_allocVector(STRSXP, n));
  for (R_xlen_t i = 0; i < n; ++i) {
    SET_STRING_ELT(labels, i, Rf_mkChar(names[i]));
  }
  Rf_setAttrib(out, R_NamesSymbol, labels);
  UNPROTECT(1);
  return out;
}

SEXP h3_base_result(const double* state, double log_background,
                    bool has_evidence) {
  static const char* const fields[] = {"log_state", "log_background",
                                       "has_evidence"};
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 3));
  SEXP state_out = PROTECT(Rf_allocVector(REALSXP, 9));
  memcpy(REAL(state_out), state, 9 * sizeof(double));
  SET_VECTOR_ELT(out, 0, state_out);
  SEXP background_out = PROTECT(Rf_allocVector(REALSXP, 1));
  REAL(background_out)[0] = log_background;
  SET_VECTOR_ELT(out, 1, background_out);
  SEXP evidence_out = PROTECT(Rf_allocVector(LGLSXP, 1));
  LOGICAL(evidence_out)[0] = has_evidence ? TRUE : FALSE;
  SET_VECTOR_ELT(out, 2, evidence_out);
  h3_names(out, fields, 3);
  UNPROTECT(4);
  return out;
}

// ---------------------------------------------------------------------------
// Production component entry (M3): all families at one marker
//
// Inputs are given once per marker: `prior` (3), `emission` (9), `background` (3)
// and the ref_sib-table slice `ref_sib_log_probability` (27) are the same for all
// families at this marker; families differ only in their parent observations and
// their own ref_sib subsets. This way the main loop on the R side (markers outer,
// families inner) stays as it is, and each marker costs only one extra `.Call`.
//
// Cache-hit families do not rebuild the base block inside the kernel: R has
// already taken that copy from the cache and marks which families need computing
// through `compute`; the kernel copies the rest unchanged. Which family comes
// from where is orchestration and stays in R.
//
// Three cases return `NULL` (no error, no partial result):
//   - the floating-point control state re-check differs from the expected values
//     passed in by R, or cannot be read;
//   - an empty family axis, or a family axis too long to fit in a `dim`
//     attribute;
//   - the parent or ref_sib observed dosage used by a cell, after truncation, is
//     not in 0..2 (the R path would fail at the subscript; this refuses to
//     compute first and lets the original R path report the same error; it never
//     reads the 3x3 or 27-item tables out of bounds).
// Any other wrong shape, out-of-range index or zero-probability evidence
// terminates as an internal error rather than quietly switching to another
// path.
// ---------------------------------------------------------------------------

SEXP h3_real_of(SEXP x, R_xlen_t n, const char* what) {
  if (TYPEOF(x) != REALSXP || XLENGTH(x) != n) {
    Rf_error("h3 family model: `%s` must be a double vector of length %lld",
             what, static_cast<long long>(n));
  }
  return x;
}

SEXP h3_dim3(SEXP x, int third) {
  SEXP dim = PROTECT(Rf_allocVector(INTSXP, 3));
  INTEGER(dim)[0] = 3;
  INTEGER(dim)[1] = 3;
  INTEGER(dim)[2] = third;
  Rf_setAttrib(x, R_DimSymbol, dim);
  UNPROTECT(1);
  return x;
}

}  // namespace

// Floating-point reading entry of the candidate kernel: the six readings share
// one implementation with the candidate kernel; H3 does not keep a second copy.
extern "C" SEXP candidate_fp_env_cpp(void);

// Compile-time admission fact for the R layer; the original R construction
// remains available when this is FALSE.
extern "C" SEXP h3_compile_fp_safe_cpp(void) {
  return Rf_ScalarLogical(SIB_H3_FP_SAFE);
}

extern "C" SEXP h3_family_model_cpp(SEXP payload) {
  return sibswift_native_boundary([&]() -> SEXP {
  if (!SIB_H3_FP_SAFE) return R_NilValue;
  if (TYPEOF(payload) != VECSXP) {
    Rf_error("h3 family model: the payload must be a list");
  }
  SEXP parents = h3_list_element(payload, "parents");
  SEXP prior = h3_list_element(payload, "prior");
  SEXP emission = h3_list_element(payload, "emission");
  SEXP background = h3_list_element(payload, "background");
  SEXP ref_sib_table = h3_list_element(payload, "ref_sib_log_probability");
  SEXP ref_sib_geno = h3_list_element(payload, "ref_sib_geno");
  SEXP weight = h3_list_element(payload, "weight");
  SEXP ref_sib_index = h3_list_element(payload, "ref_sib_index");
  SEXP marker_in = h3_list_element(payload, "marker");
  SEXP compute_in = h3_list_element(payload, "compute");
  SEXP base_state_in = h3_list_element(payload, "base_log_state");
  SEXP base_background_in = h3_list_element(payload, "base_log_background");
  SEXP base_evidence_in = h3_list_element(payload, "base_has_evidence");
  SEXP expected_fp = h3_list_element(payload, "expected_fp");
  SEXP stage_in = h3_list_element(payload, "stage");
  SEXP transmission_in = h3_list_element(payload, "transmission");
  SEXP threshold_in = h3_list_element(payload, "threshold");
  SEXP want_conflict_in = h3_list_element(payload, "want_conflict");
  SEXP allowed_grid_in = h3_list_element(payload, "allowed_grid");
  SEXP record_in = h3_list_element(payload, "record_log_bf");

  if (TYPEOF(parents) != VECSXP) {
    Rf_error("h3 family model: `parents` must be a list");
  }
  R_xlen_t n_family = XLENGTH(parents);
  if (TYPEOF(marker_in) != INTSXP || XLENGTH(marker_in) != 1) {
    Rf_error("h3 family model: `marker` must be an integer scalar");
  }
  const int marker_value = INTEGER(marker_in)[0];
  if (marker_value == NA_INTEGER || marker_value < 1) {
    Rf_error("h3 family model: `marker` must be a positive position");
  }
  const R_xlen_t marker = static_cast<R_xlen_t>(marker_value - 1);

  h3_real_of(prior, 3, "prior");
  h3_real_of(emission, 9, "emission");
  h3_real_of(background, 3, "background");
  h3_real_of(ref_sib_table, 27, "ref_sib_log_probability");
  if (TYPEOF(weight) != REALSXP) {
    Rf_error("h3 family model: `weight` must be a double vector");
  }
  const R_xlen_t n_ref_sib = XLENGTH(weight);
  SEXP geno_dim = Rf_getAttrib(ref_sib_geno, R_DimSymbol);
  if (TYPEOF(geno_dim) != INTSXP || XLENGTH(geno_dim) != 2) {
    Rf_error("h3 family model: `ref_sib_geno` must be a matrix");
  }
  if (INTEGER(geno_dim)[0] != static_cast<int>(n_ref_sib) ||
      INTEGER(geno_dim)[1] < marker_value) {
    Rf_error("h3 family model: `ref_sib_geno` must have one row per reference "
             "sibling and at least `marker` columns");
  }
  if (TYPEOF(ref_sib_geno) != REALSXP && TYPEOF(ref_sib_geno) != INTSXP) {
    Rf_error("h3 family model: `ref_sib_geno` must be numeric");
  }
  if (TYPEOF(ref_sib_index) != VECSXP || XLENGTH(ref_sib_index) != n_family) {
    Rf_error("h3 family model: `ref_sib_index` must have one element per family");
  }
  if (TYPEOF(compute_in) != LGLSXP || XLENGTH(compute_in) != n_family) {
    Rf_error("h3 family model: `compute` must have one element per family");
  }
  if (TYPEOF(expected_fp) != REALSXP || XLENGTH(expected_fp) != 6) {
    Rf_error("h3 family model: `expected_fp` must be six readings");
  }
  if (n_family > 0) {
    for (R_xlen_t f = 0; f < n_family; ++f) {
      if (LOGICAL(compute_in)[f] == NA_LOGICAL) {
        Rf_error("h3 family model: `compute` must not be NA");
      }
    }
  }

  // Input shapes of the two stages. The first stage (P06/P07) has only the keys
  // above; the second stage adds the three predictive tables, the two
  // informativeness masks, and the inputs needed by the cross-marker record-BF
  // recursion and the optional conflict probability.
  int stage = 1;
  if (stage_in != R_NilValue) {
    if (TYPEOF(stage_in) != INTSXP || XLENGTH(stage_in) != 1 ||
        INTEGER(stage_in)[0] == NA_INTEGER) {
      Rf_error("h3 family model: `stage` must be an integer scalar");
    }
    stage = INTEGER(stage_in)[0];
  }
  if (stage != 1 && stage != 2) {
    Rf_error("h3 family model: `stage` must be 1 or 2");
  }
  const bool full_stage = stage == 2;
  bool want_conflict = false;
  const double* transmission_values = NULL;
  double threshold = 0.0;
  const int* allowed_values = NULL;
  const double* record_values = NULL;
  if (full_stage) {
    h3_real_of(transmission_in, 27, "transmission");
    h3_real_of(threshold_in, 1, "threshold");
    h3_real_of(record_in, n_family, "record_log_bf");
    if (TYPEOF(want_conflict_in) != LGLSXP ||
        XLENGTH(want_conflict_in) != 1 ||
        LOGICAL(want_conflict_in)[0] == NA_LOGICAL) {
      Rf_error("h3 family model: `want_conflict` must be a logical scalar");
    }
    transmission_values = REAL(transmission_in);
    threshold = REAL(threshold_in)[0];
    record_values = REAL(record_in);
    want_conflict = LOGICAL(want_conflict_in)[0] == TRUE;
    if (want_conflict) {
      if (TYPEOF(allowed_grid_in) != LGLSXP || XLENGTH(allowed_grid_in) != 27) {
        Rf_error("h3 family model: `allowed_grid` must be 27 logical values");
      }
      allowed_values = LOGICAL(allowed_grid_in);
    }
  }

  // An empty family axis and a family axis that does not fit in `dim`: valid
  // input beyond the supported range, so return to R.
  if (n_family == 0 || n_family > INT_MAX) {
    return R_NilValue;
  }

  const int n_field = full_stage ? (want_conflict ? 14 : 13) : 6;
  int protect_count = 0;
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n_field));
  ++protect_count;
  SEXP base_state_out = PROTECT(Rf_allocVector(REALSXP, 9 * n_family));
  ++protect_count;
  SEXP base_background_out = PROTECT(Rf_allocVector(REALSXP, n_family));
  ++protect_count;
  SEXP base_evidence_out = PROTECT(Rf_allocVector(LGLSXP, n_family));
  ++protect_count;
  SEXP state_out = PROTECT(Rf_allocVector(REALSXP, 9 * n_family));
  ++protect_count;
  SEXP background_out = PROTECT(Rf_allocVector(REALSXP, n_family));
  ++protect_count;
  SEXP evidence_out = PROTECT(Rf_allocVector(LGLSXP, n_family));
  ++protect_count;
  SEXP predictive_out = R_NilValue;
  SEXP paternal_out = R_NilValue;
  SEXP maternal_out = R_NilValue;
  SEXP informative_out = R_NilValue;
  SEXP relationship_out = R_NilValue;
  SEXP record_out = R_NilValue;
  SEXP first_failure_out = R_NilValue;
  SEXP conflict_out = R_NilValue;
  if (full_stage) {
    predictive_out = PROTECT(Rf_allocVector(REALSXP, 3 * n_family));
    ++protect_count;
    paternal_out = PROTECT(Rf_allocVector(REALSXP, 3 * n_family));
    ++protect_count;
    maternal_out = PROTECT(Rf_allocVector(REALSXP, 3 * n_family));
    ++protect_count;
    informative_out = PROTECT(Rf_allocVector(LGLSXP, n_family));
    ++protect_count;
    relationship_out = PROTECT(Rf_allocVector(LGLSXP, n_family));
    ++protect_count;
    record_out = PROTECT(Rf_allocVector(REALSXP, n_family));
    ++protect_count;
    first_failure_out = PROTECT(Rf_allocVector(INTSXP, 1));
    ++protect_count;
    INTEGER(first_failure_out)[0] = 0;
    if (want_conflict) {
      conflict_out = PROTECT(Rf_allocVector(REALSXP, n_family));
      ++protect_count;
    }
  }

  // Re-check the floating-point control state after allocating output and
  // before the first accumulation (preregistration §6.2).
  bool fp_ok = false;
  {
    SEXP fp = PROTECT(candidate_fp_env_cpp());
    if (TYPEOF(fp) == REALSXP && XLENGTH(fp) == 6) {
      fp_ok = true;
      for (int k = 0; k < 6; ++k) {
        const double want = REAL(expected_fp)[k];
        const double got = REAL(fp)[k];
        if (ISNAN(want) || ISNAN(got) || want != got) {
          fp_ok = false;
          break;
        }
      }
    }
    UNPROTECT(1);
  }
  if (!fp_ok) {
    UNPROTECT(protect_count);
    return R_NilValue;
  }

  // This ref_sib-table column is read once: the integer matrix is taken by type
  // as double, after which accumulation has a single path.
  double* geno_column = NULL;
  if (n_ref_sib > 0) {
    geno_column = static_cast<double*>(static_cast<void*>(
      R_alloc(static_cast<size_t>(n_ref_sib), sizeof(double))));
    for (R_xlen_t a = 0; a < n_ref_sib; ++a) {
      geno_column[a] = h3_dose_at(ref_sib_geno, a + n_ref_sib * marker);
    }
  }

  double* base_state_values = REAL(base_state_out);
  double* base_background_values = REAL(base_background_out);
  int* base_evidence_values = LOGICAL(base_evidence_out);
  double* state_values = REAL(state_out);
  double* background_values = REAL(background_out);
  int* evidence_values = LOGICAL(evidence_out);

  double* predictive_values = full_stage ? REAL(predictive_out) : NULL;
  double* paternal_values = full_stage ? REAL(paternal_out) : NULL;
  double* maternal_values = full_stage ? REAL(maternal_out) : NULL;
  int* informative_values = full_stage ? LOGICAL(informative_out) : NULL;
  int* relationship_values = full_stage ? LOGICAL(relationship_out) : NULL;
  double* record_out_values = full_stage ? REAL(record_out) : NULL;
  double* conflict_values = want_conflict ? REAL(conflict_out) : NULL;

  int first_failure = 0;
  for (R_xlen_t f = 0; f < n_family; ++f) {
    double* base = base_state_values + 9 * f;
    double base_background;
    bool base_evidence;
    int sire = NA_INTEGER;
    int dam = NA_INTEGER;
    if (LOGICAL(compute_in)[f] == TRUE) {
      sire = h3_parent_observation(VECTOR_ELT(parents, f), true, marker);
      dam = h3_parent_observation(VECTOR_ELT(parents, f), false, marker);
      if (!h3_base(sire, dam, REAL(prior), REAL(emission), REAL(background),
                   base, &base_background, &base_evidence)) {
        UNPROTECT(protect_count);
        return R_NilValue;
      }
    } else {
      if (TYPEOF(base_state_in) != REALSXP ||
          XLENGTH(base_state_in) != 9 * n_family) {
        Rf_error("h3 family model: a reused base block was not supplied");
      }
      std::memcpy(base, REAL(base_state_in) + 9 * f, 9 * sizeof(double));
      base_background = REAL(base_background_in)[f];
      base_evidence = LOGICAL(base_evidence_in)[f] != FALSE;
    }
    double* state = state_values + 9 * f;
    std::memcpy(state, base, 9 * sizeof(double));
    double log_background = base_background;
    bool has_evidence = base_evidence;

    SEXP index = VECTOR_ELT(ref_sib_index, f);
    if (TYPEOF(index) != INTSXP) {
      Rf_error("h3 family model: each `ref_sib_index` element must be integer");
    }
    const R_xlen_t n_subset = XLENGTH(index);
    for (R_xlen_t a = 0; a < n_subset; ++a) {
      const int position = INTEGER(index)[a];
      if (position == NA_INTEGER || position < 1 || position > n_ref_sib) {
        Rf_error("h3 family model: reference-sibling index out of range");
      }
    }
    if (!h3_accumulate(state, &log_background, &has_evidence,
                       REAL(ref_sib_table), geno_column, INTEGER(index),
                       REAL(weight), n_subset, REAL(background))) {
      UNPROTECT(protect_count);
      return R_NilValue;
    }

    base_background_values[f] = base_background;
    base_evidence_values[f] = base_evidence ? TRUE : FALSE;
    background_values[f] = log_background;
    evidence_values[f] = has_evidence ? TRUE : FALSE;
    if (!full_stage) {
      continue;
    }

    // Second-stage evidence chain: after P08 the computation continues directly
    // on the same state without returning to R. If the maximum is not finite for
    // any cell, R would terminate the whole build at that family; here the
    // 1-based position is recorded, the loop stops, and later positions are
    // filled with NA so uninitialized memory never appears in the result.
    bool finite = false;
    const double normalizer = h3_log_sum_exp(state, &finite);
    if (!finite) {
      first_failure = static_cast<int>(f) + 1;
      break;
    }
    double posterior[9];
    h3_posterior(state, normalizer, posterior);
    double row[3];
    double column[3];
    h3_margins(posterior, row, column);
    double child[3];
    double paternal_child[3];
    double maternal_child[3];
    double predictive[3];
    double paternal[3];
    double maternal[3];
    h3_child(posterior, transmission_values, child);
    h3_matmul(child, REAL(emission), predictive);
    h3_partial_child(row, REAL(prior), transmission_values, true,
                     paternal_child);
    h3_matmul(paternal_child, REAL(emission), paternal);
    h3_partial_child(column, REAL(prior), transmission_values, false,
                     maternal_child);
    h3_matmul(maternal_child, REAL(emission), maternal);
    // The conflict probability needs the parent observations; cache-hit families
    // did not read them in the earlier branch.
    if (want_conflict && LOGICAL(compute_in)[f] != TRUE) {
      sire = h3_parent_observation(VECTOR_ELT(parents, f), true, marker);
      dam = h3_parent_observation(VECTOR_ELT(parents, f), false, marker);
      if ((sire != NA_INTEGER && (sire < 0 || sire > 2)) ||
          (dam != NA_INTEGER && (dam < 0 || dam > 2))) {
        UNPROTECT(protect_count);
        return R_NilValue;
      }
    }
    const int evidence = has_evidence ? TRUE : FALSE;
    const int informative = h3_and(
      evidence, h3_any_above(predictive, REAL(background), 3, threshold));
    const int relationship = h3_and(
      evidence,
      h3_relationship_any(predictive, paternal, maternal, threshold));
    const double delta = h3_record_delta(normalizer, log_background);
    const double total = h3_record_total(record_values[f], delta);
    for (int k = 0; k < 3; ++k) {
      predictive_values[3 * f + k] = predictive[k];
      paternal_values[3 * f + k] = paternal[k];
      maternal_values[3 * f + k] = maternal[k];
    }
    informative_values[f] = informative;
    relationship_values[f] = relationship;
    record_out_values[f] = total;
    if (want_conflict) {
      conflict_values[f] =
        h3_conflict_probability(predictive, allowed_values, sire, dam);
    }
  }

  if (first_failure > 0) {
    INTEGER(first_failure_out)[0] = first_failure;
    for (R_xlen_t f = static_cast<R_xlen_t>(first_failure - 1); f < n_family;
         ++f) {
      for (int k = 0; k < 9; ++k) {
        base_state_values[9 * f + k] = NA_REAL;
        state_values[9 * f + k] = NA_REAL;
      }
      base_background_values[f] = NA_REAL;
      base_evidence_values[f] = NA_LOGICAL;
      background_values[f] = NA_REAL;
      evidence_values[f] = NA_LOGICAL;
      for (int k = 0; k < 3; ++k) {
        predictive_values[3 * f + k] = NA_REAL;
        paternal_values[3 * f + k] = NA_REAL;
        maternal_values[3 * f + k] = NA_REAL;
      }
      informative_values[f] = NA_LOGICAL;
      relationship_values[f] = NA_LOGICAL;
      record_out_values[f] = NA_REAL;
      if (want_conflict) {
        conflict_values[f] = NA_REAL;
      }
    }
  }

  h3_dim3(base_state_out, static_cast<int>(n_family));
  h3_dim3(state_out, static_cast<int>(n_family));
  SET_VECTOR_ELT(out, 0, base_state_out);
  SET_VECTOR_ELT(out, 1, base_background_out);
  SET_VECTOR_ELT(out, 2, base_evidence_out);
  SET_VECTOR_ELT(out, 3, state_out);
  SET_VECTOR_ELT(out, 4, background_out);
  SET_VECTOR_ELT(out, 5, evidence_out);
  if (full_stage) {
    SET_VECTOR_ELT(out, 6, predictive_out);
    SET_VECTOR_ELT(out, 7, paternal_out);
    SET_VECTOR_ELT(out, 8, maternal_out);
    SET_VECTOR_ELT(out, 9, informative_out);
    SET_VECTOR_ELT(out, 10, relationship_out);
    SET_VECTOR_ELT(out, 11, record_out);
    SET_VECTOR_ELT(out, 12, first_failure_out);
    if (want_conflict) {
      SET_VECTOR_ELT(out, 13, conflict_out);
    }
    static const char* const full_fields[] = {
      "base_log_state", "base_log_background", "base_has_evidence",
      "log_state", "log_background", "has_evidence",
      "predictive", "paternal_half_sib", "maternal_half_sib",
      "informative", "relationship_informative", "record_log_bf",
      "first_failure", "conflict_probability"
    };
    h3_names(out, full_fields, n_field);
  } else {
    static const char* const fields[] = {
      "base_log_state", "base_log_background", "base_has_evidence",
      "log_state", "log_background", "has_evidence"
    };
    h3_names(out, fields, 6);
  }
  UNPROTECT(protect_count);
  return out;
  });
}

extern "C" SEXP h3_primitive_cpp(SEXP op, SEXP payload) {
  return sibswift_native_boundary([&]() -> SEXP {
  SEXP operation_in = h3_scalar_int(op, "op");
  int operation = INTEGER(operation_in)[0];
  switch (operation) {
  case 1: {  // P00: list(parent, which, marker)
    h3_list_scalar(payload, 3, "payload");
    SEXP parent = VECTOR_ELT(payload, 0);
    SEXP which = VECTOR_ELT(payload, 1);
    if (TYPEOF(which) != STRSXP || XLENGTH(which) != 1) {
      Rf_error("h3 proof: `which` must be a character scalar");
    }
    const char* side = CHAR(STRING_ELT(which, 0));
    SEXP marker = h3_scalar_int(VECTOR_ELT(payload, 2), "marker");
    int marker_value = INTEGER(marker)[0];
    int value;
    if (strcmp(side, "sire") == 0) {
      value = marker_value == NA_INTEGER
        ? NA_INTEGER
        : h3_parent_observation(parent, true,
                                static_cast<R_xlen_t>(marker_value - 1));
    } else if (strcmp(side, "dam") == 0) {
      value = marker_value == NA_INTEGER
        ? NA_INTEGER
        : h3_parent_observation(parent, false,
                                static_cast<R_xlen_t>(marker_value - 1));
    } else {
      // R takes `parent[[paste0(which, "_geno")]]`; when it is absent that is
      // NULL -> NA.
      value = NA_INTEGER;
    }
    SEXP out = PROTECT(Rf_allocVector(INTSXP, 1));
    INTEGER(out)[0] = value;
    UNPROTECT(1);
    return out;
  }
  case 2: {  // P06: list(sire_obs, dam_obs, prior, emission, background)
    h3_list_scalar(payload, 5, "payload");
    SEXP sire = h3_scalar_int(VECTOR_ELT(payload, 0), "sire_obs");
    SEXP dam = h3_scalar_int(VECTOR_ELT(payload, 1), "dam_obs");
    SEXP prior = h3_vector_real(VECTOR_ELT(payload, 2), 3, "prior");
    SEXP emission = h3_vector_real(VECTOR_ELT(payload, 3), 9, "emission");
    SEXP background = h3_vector_real(VECTOR_ELT(payload, 4), 3, "background");
    int sire_value = INTEGER(sire)[0];
    int dam_value = INTEGER(dam)[0];
    if ((sire_value != NA_INTEGER && (sire_value < 0 || sire_value > 2)) ||
        (dam_value != NA_INTEGER && (dam_value < 0 || dam_value > 2))) {
      Rf_error("h3 proof: parent observations must be NA or 0..2");
    }
    double state[9];
    double log_background;
    bool has_evidence;
    if (!h3_base(sire_value, dam_value, REAL(prior), REAL(emission),
                 REAL(background), state, &log_background, &has_evidence)) {
      Rf_error("h3 proof: parent observations must be NA or 0..2");
    }
    return h3_base_result(state, log_background, has_evidence);
  }
  case 3: {  // P07: list(log_state, log_background, has_evidence,
             //           ref_sib_table_marker, ref_sib_geno, ref_sib_index,
             //           weight, background)
    h3_list_scalar(payload, 8, "payload");
    SEXP state_in = h3_vector_real(VECTOR_ELT(payload, 0), 9, "log_state");
    SEXP background_in =
      h3_scalar_real(VECTOR_ELT(payload, 1), "log_background");
    SEXP evidence_in =
      h3_scalar_logical(VECTOR_ELT(payload, 2), "has_evidence");
    SEXP table =
      h3_vector_real(VECTOR_ELT(payload, 3), 27, "ref_sib_table_marker");
    SEXP geno = VECTOR_ELT(payload, 4);
    SEXP index = VECTOR_ELT(payload, 5);
    SEXP weight = VECTOR_ELT(payload, 6);
    SEXP background = h3_vector_real(VECTOR_ELT(payload, 7), 3, "background");
    if (TYPEOF(geno) != REALSXP) {
      Rf_error("h3 proof: `ref_sib_geno` must be a double vector");
    }
    // The production call is "whole ref_sib table + family subset index":
    // `ref_sib_geno` and `weight` are both whole tables (same length) and
    // `ref_sib_index` names some of their rows. R takes
    // `ref_sib_geno[ref_sib, marker]` and `ref_sib_table$weight[[ref_sib]]` by row
    // number, so the only requirements here are that the two whole tables have
    // the same length and that indices fall inside the table; indices may be
    // unordered, repeated, or cover only part of it.
    if (TYPEOF(index) != INTSXP || TYPEOF(weight) != REALSXP ||
        XLENGTH(weight) != XLENGTH(geno)) {
      Rf_error("h3 proof: `ref_sib_geno` and `weight` must be the same length");
    }
    for (R_xlen_t a = 0; a < XLENGTH(index); ++a) {
      int position = INTEGER(index)[a];
      if (position == NA_INTEGER || position < 1 ||
          position > XLENGTH(geno)) {
        Rf_error("h3 proof: ref_sib index out of range");
      }
      double observed = REAL(geno)[position - 1];
      if (!ISNAN(observed) && (observed < 0 || observed > 2)) {
        Rf_error("h3 proof: ref_sib observations must be NA or 0..2");
      }
    }
    double state[9];
    memcpy(state, REAL(state_in), 9 * sizeof(double));
    double log_background = REAL(background_in)[0];
    bool has_evidence = LOGICAL(evidence_in)[0] != FALSE;
    if (!h3_accumulate(state, &log_background, &has_evidence, REAL(table),
                       REAL(geno), INTEGER(index), REAL(weight),
                       XLENGTH(index), REAL(background))) {
      Rf_error("h3 proof: ref_sib observations must be NA or 0..2");
    }
    return h3_base_result(state, log_background, has_evidence);
  }
  case 4: {  // P08: list(log_state)
    h3_list_scalar(payload, 1, "payload");
    SEXP state = h3_vector_real(VECTOR_ELT(payload, 0), 9, "log_state");
    bool finite;
    double normalizer = h3_log_sum_exp(REAL(state), &finite);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP normalizer_out = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(normalizer_out)[0] = normalizer;
    SET_VECTOR_ELT(out, 0, normalizer_out);
    SEXP finite_out = PROTECT(Rf_allocVector(LGLSXP, 1));
    LOGICAL(finite_out)[0] = finite ? TRUE : FALSE;
    SET_VECTOR_ELT(out, 1, finite_out);
    static const char* const fields[] = {"normalizer", "finite"};
    h3_names(out, fields, 2);
    UNPROTECT(3);
    return out;
  }
  case 5: {  // P09: list(log_state, normalizer)
    h3_list_scalar(payload, 2, "payload");
    SEXP state = h3_vector_real(VECTOR_ELT(payload, 0), 9, "log_state");
    SEXP normalizer =
      h3_scalar_real(VECTOR_ELT(payload, 1), "normalizer");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 9));
    h3_posterior(REAL(state), REAL(normalizer)[0], REAL(out));
    UNPROTECT(1);
    return out;
  }
  case 6: {  // P10: list(state)
    h3_list_scalar(payload, 1, "payload");
    SEXP state = h3_vector_real(VECTOR_ELT(payload, 0), 9, "state");
    double row[3];
    double column[3];
    h3_margins(REAL(state), row, column);
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP row_out = PROTECT(Rf_allocVector(REALSXP, 3));
    SEXP column_out = PROTECT(Rf_allocVector(REALSXP, 3));
    memcpy(REAL(row_out), row, 3 * sizeof(double));
    memcpy(REAL(column_out), column, 3 * sizeof(double));
    SET_VECTOR_ELT(out, 0, row_out);
    SET_VECTOR_ELT(out, 1, column_out);
    static const char* const fields[] = {"row", "column"};
    h3_names(out, fields, 2);
    UNPROTECT(3);
    return out;
  }
  case 7: {  // P11: list(state, transmission)
    h3_list_scalar(payload, 2, "payload");
    SEXP state = h3_vector_real(VECTOR_ELT(payload, 0), 9, "state");
    SEXP transmission =
      h3_vector_real(VECTOR_ELT(payload, 1), 27, "transmission");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 3));
    h3_child(REAL(state), REAL(transmission), REAL(out));
    UNPROTECT(1);
    return out;
  }
  case 8: {  // P12: list(shared, unrelated, transmission, role)
    h3_list_scalar(payload, 4, "payload");
    SEXP shared = h3_vector_real(VECTOR_ELT(payload, 0), 3, "shared");
    SEXP unrelated = h3_vector_real(VECTOR_ELT(payload, 1), 3, "unrelated");
    SEXP transmission =
      h3_vector_real(VECTOR_ELT(payload, 2), 27, "transmission");
    SEXP role = h3_scalar_int(VECTOR_ELT(payload, 3), "role");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 3));
    h3_partial_child(REAL(shared), REAL(unrelated), REAL(transmission),
                     INTEGER(role)[0] == 0, REAL(out));
    UNPROTECT(1);
    return out;
  }
  case 9: {  // P13: list(child, emission)
    h3_list_scalar(payload, 2, "payload");
    SEXP child = h3_vector_real(VECTOR_ELT(payload, 0), 3, "child");
    SEXP emission = h3_vector_real(VECTOR_ELT(payload, 1), 9, "emission");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 3));
    h3_matmul(REAL(child), REAL(emission), REAL(out));
    UNPROTECT(1);
    return out;
  }
  case 10: {  // P14: list(has_evidence, predictive, background, paternal,
              //            maternal, threshold)
    h3_list_scalar(payload, 6, "payload");
    SEXP evidence =
      h3_scalar_logical(VECTOR_ELT(payload, 0), "has_evidence");
    SEXP predictive = h3_vector_real(VECTOR_ELT(payload, 1), 3, "predictive");
    SEXP background = h3_vector_real(VECTOR_ELT(payload, 2), 3, "background");
    SEXP paternal = h3_vector_real(VECTOR_ELT(payload, 3), 3,
                                   "paternal_half_sib");
    SEXP maternal = h3_vector_real(VECTOR_ELT(payload, 4), 3,
                                   "maternal_half_sib");
    SEXP threshold = h3_scalar_real(VECTOR_ELT(payload, 5), "threshold");
    const int informative = h3_and(
      LOGICAL(evidence)[0],
      h3_any_above(REAL(predictive), REAL(background), 3,
                   REAL(threshold)[0]));
    const int relationship = h3_and(
      LOGICAL(evidence)[0],
      h3_relationship_any(REAL(predictive), REAL(paternal), REAL(maternal),
                          REAL(threshold)[0]));
    SEXP out = PROTECT(Rf_allocVector(VECSXP, 2));
    SEXP informative_out = PROTECT(Rf_allocVector(LGLSXP, 1));
    SEXP relationship_out = PROTECT(Rf_allocVector(LGLSXP, 1));
    LOGICAL(informative_out)[0] = informative;
    LOGICAL(relationship_out)[0] = relationship;
    SET_VECTOR_ELT(out, 0, informative_out);
    SET_VECTOR_ELT(out, 1, relationship_out);
    static const char* const fields[] = {
      "informative", "relationship_informative"
    };
    h3_names(out, fields, 2);
    UNPROTECT(3);
    return out;
  }
  case 11: {  // P15: list(initial, normalizer, log_background)
    h3_list_scalar(payload, 3, "payload");
    SEXP initial = h3_scalar_real(VECTOR_ELT(payload, 0), "initial");
    SEXP normalizer = VECTOR_ELT(payload, 1);
    SEXP log_background = VECTOR_ELT(payload, 2);
    if (TYPEOF(normalizer) != REALSXP || TYPEOF(log_background) != REALSXP ||
        XLENGTH(normalizer) != XLENGTH(log_background)) {
      Rf_error("h3 proof: `normalizer` and `log_background` must be doubles "
               "of the same length");
    }
    SEXP out = PROTECT(Rf_allocVector(REALSXP, XLENGTH(normalizer)));
    double total = REAL(initial)[0];
    for (R_xlen_t i = 0; i < XLENGTH(normalizer); ++i) {
      const double delta =
        h3_record_delta(REAL(normalizer)[i], REAL(log_background)[i]);
      total = h3_record_total(total, delta);
      REAL(out)[i] = total;
    }
    UNPROTECT(1);
    return out;
  }
  case 12: {  // P16: list(predictive, allowed, sire, dam)
    h3_list_scalar(payload, 4, "payload");
    SEXP predictive = h3_vector_real(VECTOR_ELT(payload, 0), 3, "predictive");
    SEXP allowed = h3_vector_logical(VECTOR_ELT(payload, 1), 27, "allowed");
    SEXP sire = h3_scalar_int(VECTOR_ELT(payload, 2), "sire");
    SEXP dam = h3_scalar_int(VECTOR_ELT(payload, 3), "dam");
    SEXP out = PROTECT(Rf_allocVector(REALSXP, 1));
    REAL(out)[0] = h3_conflict_probability(
      REAL(predictive), LOGICAL(allowed), INTEGER(sire)[0], INTEGER(dam)[0]);
    UNPROTECT(1);
    return out;
  }
  default:
    Rf_error("h3 proof: unknown operation %d", operation);
  }
  return R_NilValue;
  });
}
