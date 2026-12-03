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

#include <vector>

#include "native_dosage.h"
#include "native_fp_safe.h"

int sibswift_fp_safe_native_dosage() {
  return SIB_CANDIDATE_FP_SAFE;
}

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
      // Check the double before converting it: an out-of-range conversion is
      // undefined even when the converted value would later fail a range test.
      if (!R_FINITE(value) || value < 0.0 || value > 2.0 ||
          value != std::trunc(value)) {
        raise_dosage_error(label);
      }
      const int dosage = static_cast<int>(value);
      encoded[sample + static_cast<size_t>(n_sample) * marker] =
        static_cast<unsigned char>(dosage);
    }
  }
  return encoded;
}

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
      // Check the double before converting it: an out-of-range conversion is
      // undefined even when the converted value would later fail a range test.
      if (!R_FINITE(value) || value < 0.0 || value > 2.0 ||
          value != std::trunc(value)) {
        raise_dosage_error(label);
      }
      const int dosage = static_cast<int>(value);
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
