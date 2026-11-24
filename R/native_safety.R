# ============================================================================
# native_safety.R — compile-time floating-point admission for numerical native
# kernels
#
# `src/kernels.cpp` records whether the translation unit that holds the
# scoring, ranking and likelihood kernels was compiled with strict
# floating-point settings (`sibswift_compile_fp_safe_cpp()`). The candidate
# reduction and the H3 family model have their own build records and probes;
# the FS fused kernels compile with forced strict flags and run their own
# capability and numerical-probe admission. Every remaining numerical native
# entry point is admitted through this common gate.
#
# A relaxed build (for example one with `-ffast-math`) is allowed to install.
# For an `"auto"` request this gate answers FALSE, so the caller's existing
# pure-R branch runs. An explicit `"cpp"` request stops with a clear error
# rather than silently running different arithmetic. A strict build keeps the
# previous behaviour: the gate answers TRUE and the existing `is.loaded()`
# availability check decides.
# ============================================================================

# One reading shared by every dispatch site. The underlying entry point is
# compiled into `src/kernels.cpp` and reports that translation unit's
# predefined floating-point macros.
.native_compile_fp_safe <- function() {
  .sibswift_compile_fp_safe()
}

.native_fp_abort <- function(component, kernel = NULL) {
  detail <- if (is.null(kernel)) "" else paste0(" (`", kernel, "`)")
  cli::cli_abort(c(
    paste0(
      "The compiled ", component, " backend", detail,
      " is unavailable in this installation."
    ),
    "x" = paste(
      "The package was compiled with relaxed floating-point settings, so",
      "numerical native kernels without a verified strict-FP contract are",
      "disabled."
    ),
    "i" = paste(
      "Install with strict floating-point settings, or use",
      "`backend = \"auto\"` or `backend = \"R\"` to run the pure-R",
      "reference path."
    )
  ))
}

# Admission for a public/internal dispatch site. `"cpp"` is a request, not a
# hint: when the build cannot satisfy it, stop here with the reason instead of
# running a different kernel or R silently. `"auto"` returns FALSE and the
# caller's existing pure-R branch runs.
.native_fp_admit <- function(backend, component) {
  if (.native_compile_fp_safe()) {
    return(invisible(TRUE))
  }
  if (identical(backend, "cpp")) {
    .native_fp_abort(component)
  }
  invisible(FALSE)
}

# The single replacement for `is.loaded()` at numerical dispatch sites.
.native_kernel_available <- function(kernel, backend = "auto",
                                     component = kernel) {
  if (!.native_compile_fp_safe()) {
    if (identical(backend, "cpp")) {
      .native_fp_abort(component, kernel)
    }
    return(FALSE)
  }
  is.loaded(kernel, PACKAGE = .pkg_name())
}

# Defence in depth for the `.Call` wrappers themselves: even a caller that
# bypassed a dispatch site cannot enter an unverified numerical kernel from a
# relaxed build.
.native_require_fp <- function(component, kernel = NULL) {
  if (!.native_compile_fp_safe()) {
    .native_fp_abort(component, kernel)
  }
  invisible(TRUE)
}

# Some public entries use `options(sibswift.score_backend = "cpp")` instead of
# a `backend` argument. An explicit option request is subject to the same
# early failure as an explicit argument.
.native_fp_admit_score_option <- function(component) {
  backend <- getOption(.pkg_opt("score_backend"), "auto")
  if (identical(backend, "cpp")) {
    .native_fp_admit("cpp", component)
  }
  invisible(TRUE)
}
