// Byte-level strict genotype validator.
//
// The R implementation of the strict reader used to walk every byte of every
// chunk in interpreted R. For a CSV with one quote per row that meant one R
// iteration per byte (about 14x slower than the default reader). This routine
// is a direct translation of the same state machine; the R side only reads
// chunks and formats errors.
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include "native_boundary.h"

extern "C" SEXP sibswift_validate_chunk(SEXP bytes, SEXP sep, SEXP state_s,
                                         SEXP field_text_s, SEXP active_s,
                                         SEXP fields_s, SEXP records_s,
                                         SEXP expected_s, SEXP previous_s) {
  return sibswift_native_boundary([&]() -> SEXP {
  const int n = Rf_length(bytes);
  const int *b = INTEGER(bytes);
  const int sep_code = Rf_asInteger(sep);
  int state = Rf_asInteger(state_s);          // 0 plain, 1 quoted, 2 after quote, 3 closed
  int field_text = Rf_asInteger(field_text_s);
  int active = Rf_asInteger(active_s);
  int fields = Rf_asInteger(fields_s);
  int records = Rf_asInteger(records_s);
  int expected = Rf_asInteger(expected_s);
  int previous = Rf_asInteger(previous_s);
  int error = 0;
  int error_pos = 0;
  int error_record = 0;
  int error_fields = 0;
  int error_expected = 0;

  for (int i = 0; i < n; ++i) {
    const int ch = b[i];
    const int separator = (ch == sep_code || ch == 10 || ch == 13);
    const int white = (ch == 9 || ch == 11 || ch == 12 || ch == 32);
    if (state == 1) {
      if (ch == 34) state = 2;
      active = 1;
    } else if (state == 2 && ch == 34) {
      state = 1;
      active = 1;
    } else if (separator) {
      if (ch == sep_code) {
        fields += 1;
        active = 1;
      } else if (!(ch == 10 && previous == 13)) {
        if (expected == 0) {
          expected = fields;
        } else if (fields != expected) {
          error = 1;
          error_record = records + 1;
          error_fields = fields;
          error_expected = expected;
          break;
        }
        records += 1;
        fields = 1;
        active = 0;
      }
      state = 0;
      field_text = 0;
    } else if (state == 2 || state == 3) {
      if (!white) {
        error = 2;
        error_pos = i + 1;
        break;
      }
      state = 3;
      active = 1;
    } else if (ch == 34) {
      if (field_text) {
        error = 3;
        error_pos = i + 1;
        break;
      }
      state = 1;
      active = 1;
    } else {
      field_text = field_text || !white;
      active = 1;
    }
    previous = ch;
  }

  SEXP out = PROTECT(Rf_allocVector(INTSXP, 12));
  int *o = INTEGER(out);
  o[0] = state;
  o[1] = field_text;
  o[2] = active;
  o[3] = fields;
  o[4] = records;
  o[5] = expected;
  o[6] = previous;
  o[7] = error;
  o[8] = error_pos;
  o[9] = error_record;
  o[10] = error_fields;
  o[11] = error_expected;
  UNPROTECT(1);
  return out;
  });
}
