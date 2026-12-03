#ifndef SIBSWIFT_NATIVE_DOSAGE_H
#define SIBSWIFT_NATIVE_DOSAGE_H

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

#include <R.h>
#include <R_ext/Arith.h>
#include <Rinternals.h>

#include "native_matrix.h"

// Shared dosage boundary and internal error type for the native kernels.
// R errors and interrupts still use R's longjmp; callers must keep those paths
// free of live nontrivial C++ objects.

inline bool is_missing(double x) {
  return ISNAN(x);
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

// Native dosage boundary for entries that index an observed-genotype layer.
// NA is the missing dosage; NaN, infinities, fractions and values outside 0..2
// are rejected before any integer conversion or array index is formed.
inline int decode_dosage(double value, const char *label) {
  if (R_IsNA(value)) return NA_INTEGER;
  if (ISNAN(value) || !R_FINITE(value) || value < 0.0 || value > 2.0 ||
      value != std::trunc(value)) {
    raise_dosage_error(label);
  }
  return static_cast<int>(value);
}

inline void validate_dosage_matrix(const double *x, int n_row, int n_col,
                                   const char *label) {
  for (int column = 0; column < n_col; ++column) {
    if ((column & 63) == 0) R_CheckUserInterrupt();
    const R_xlen_t offset = static_cast<R_xlen_t>(n_row) * column;
    for (int row = 0; row < n_row; ++row) {
      (void) decode_dosage(x[offset + row], label);
    }
  }
}

const unsigned char missing_dosage = 3U;

struct PackedDosage {
  int n_sample;
  int n_word;
  std::vector<std::uint64_t> valid;
  std::vector<std::uint64_t> ge_one;
  std::vector<std::uint64_t> eq_two;
};

// Encode the observed dosage matrix into one byte per cell; missing cells keep
// the sentinel dosage.
std::vector<unsigned char> encode_dosage_matrix(const double *genotype,
                                                int n_sample, int n_marker,
                                                const char *label);

// Pack the observed dosage matrix into three bit planes (valid, >= 1, == 2).
PackedDosage pack_dosage_matrix(const double *genotype, int n_sample,
                                int n_marker, const char *label);

#endif
