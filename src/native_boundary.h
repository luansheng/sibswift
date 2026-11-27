#ifndef SIBSWIFT_NATIVE_BOUNDARY_H
#define SIBSWIFT_NATIVE_BOUNDARY_H

#include <cstdio>
#include <exception>
#include <new>

#include "native_dosage.h"

#include <R.h>
#include <Rinternals.h>

// Translate C++ exceptions after the lambda's local objects have unwound. R
// errors and interrupts still use R's longjmp; callers must keep those paths
// free of live nontrivial C++ objects.
template <typename Function>
SEXP sibswift_native_boundary(Function body) {
  char message[512] = {0};
  try {
    return body();
  } catch (const std::bad_alloc &) {
    std::snprintf(message, sizeof(message),
                  "Native computation could not allocate working memory.");
  } catch (const std::exception &error) {
    std::snprintf(message, sizeof(message), "%s", error.what());
  } catch (...) {
    std::snprintf(message, sizeof(message),
                  "Native computation failed with an unknown C++ exception.");
  }
  Rf_error("%s", message[0] != '\0' ? message : "Native computation failed.");
  return R_NilValue;
}

// Kernel call boundary: translates the package's internal_error message/label
// and generic C++ exceptions. This remains separate from
// sibswift_native_boundary() so the existing FS/H3 error paths are unchanged.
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

#endif
