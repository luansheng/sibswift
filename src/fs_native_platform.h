#ifndef SIB_FS_NATIVE_PLATFORM_H
#define SIB_FS_NATIVE_PLATFORM_H

#if defined(__GLIBC__)
#include <gnu/libc-version.h>
#endif

// Reproduction diagnostics only. Ordinary FS admission does not read the
// runtime floating-point mode, x87 control word, or BLAS state.
static inline const char* sib_fs_libc_version() {
#if defined(__GLIBC__)
  return gnu_get_libc_version();
#else
  return "not_applicable";
#endif
}

#endif
