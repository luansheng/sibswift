#ifndef SIBSWIFT_NATIVE_BOUNDARY_H
#define SIBSWIFT_NATIVE_BOUNDARY_H

#include <cstdio>
#include <exception>
#include <new>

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

#endif
