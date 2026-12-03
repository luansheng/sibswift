#ifndef SIBSWIFT_NATIVE_MATRIX_H
#define SIBSWIFT_NATIVE_MATRIX_H

#include <cstdint>

#include <Rinternals.h>

// Matrix indexing and bit-population helpers. These are header-only and do not
// call the R API.

inline R_xlen_t matrix_offset(int nrow, int row, int col) {
  return static_cast<R_xlen_t>(row) + static_cast<R_xlen_t>(nrow) * col;
}

inline double matrix_value(const double *x, int nrow, int row, int col) {
  return x[matrix_offset(nrow, row, col)];
}

inline int popcount64(std::uint64_t value) {
  return __builtin_popcountll(value);
}

#endif
