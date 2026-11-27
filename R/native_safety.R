# ============================================================================
# native_safety.R — compile-time floating-point admission for numerical native
# kernels
#
# The numerical native translation units (kernels, dosage, Mendelian conflict,
# parent likelihood, reference-sibling IBS, top-k and relative likelihood) each
# report their own compile-time floating-point flag; the existing
# `sibswift_compile_fp_safe_cpp()` entry AND-combines them. Candidate and H3
# use this build-safety flag plus native-symbol checks; their numerical
# comparisons run in testthat. FS keeps its separately compiled strict flags
# and capability checks. Every remaining numerical native entry point is
# admitted through this common build-safety gate.
#
# The gate reads predefined compiler macros only. It recognizes relaxed
# floating-point settings that the compiler exposes through those macros; it
# does not prove that every possible floating-point optimization is disabled.
# This gate does not add -ffp-contract=off or any other flag, and the numerical
# paths remain unchanged.
#
# `"auto"` is the default C++ route: when the required symbol or safe build is
# unavailable, the call stops with a toolchain-oriented error instead of
# running the pure-R implementation. `"R"` is the explicit pure-R reference for
# numerical comparison, debugging and user choice. A strict build keeps the
# previous behaviour: the gate answers TRUE and the existing `is.loaded()`
# availability check decides.
# ============================================================================

# One reading shared by every dispatch site. The underlying entry point
# reports the AND of the numerical translation units' predefined
# floating-point macros.
.native_compile_fp_safe <- function() {
  .sibswift_compile_fp_safe()
}

.native_toolchain_hint <- function() {
  paste0(
    "Reinstall the package from source with a working C++ toolchain: ",
    "gcc/g++ and GNU make on Linux, Xcode Command Line Tools on macOS, ",
    "or Rtools on Windows; then restart R."
  )
}

# Assignment and discovery need three independent settings before a fully
# pure-R call succeeds on a build whose native kernels are unavailable. The
# context below is message-only: it never changes dispatch, and it is restored
# by the entry point that set it.
.native_message_state <- new.env(parent = emptyenv())
.native_message_state$full_pure_r <- FALSE

.native_full_pure_r_recipe <- function() {
  paste0(
    "`backend = \"R\"` together with `options(",
    "sibswift.candidate_kernel = \"R\", ",
    "sibswift.score_backend = \"R\", ",
    "sibswift.h3_family_model = \"r\")`"
  )
}

.native_recipe_hint <- function(default) {
  if (isTRUE(.native_message_state$full_pure_r)) {
    .native_full_pure_r_recipe()
  } else {
    default
  }
}

.native_message_context_begin <- function() {
  previous <- .native_message_state$full_pure_r
  .native_message_state$full_pure_r <- TRUE
  previous
}

.native_message_context_end <- function(previous) {
  .native_message_state$full_pure_r <- previous
  invisible(NULL)
}

# One error shape for every required-native dispatch site. `pure_r` names the
# explicit request that selects the pure-R numerical reference for this entry.
.native_cpp_abort <- function(component, kernel = NULL, reason = NULL,
                              pure_r = "`backend = \"R\"`") {
  detail <- if (is.null(kernel)) "" else paste0(" (`", kernel, "`)")
  if (is.null(reason) || !length(reason) || !nzchar(paste(reason, collapse = " "))) {
    reason <- "the required native symbol or safe build is unavailable"
  }
  reason <- sub("[.]+$", "", paste(reason, collapse = "; "))
  pure_r <- .native_recipe_hint(pure_r)
  cli::cli_abort(c(
    paste0(
      "The C++ backend required for ", component, detail,
      " is unavailable."
    ),
    "x" = paste0("Reason: ", reason, "."),
    "i" = .native_toolchain_hint(),
    "i" = paste0(
      "Use ", pure_r,
      " to run the pure-R numerical reference instead."
    )
  ))
}

.native_fp_abort <- function(component, kernel = NULL) {
  .native_cpp_abort(
    component, kernel,
    reason = paste0(
      "the package was compiled with relaxed floating-point settings; ",
      "the native kernel is disabled"
    )
  )
}

# Admission for a public/internal dispatch site. `"R"` is the explicit
# pure-R route. `"auto"` and `"cpp"` both require the safe native build; when
# it is unavailable they stop with the reason and repair instructions.
.native_fp_admit <- function(backend, component,
                             pure_r = "`backend = \"R\"`") {
  if (.native_compile_fp_safe()) {
    return(invisible(TRUE))
  }
  if (identical(backend, "R")) {
    return(invisible(FALSE))
  }
  .native_cpp_abort(
    component,
    reason = paste0(
      "the package was compiled with relaxed floating-point settings; ",
      "the native kernel is disabled"
    ),
    pure_r = pure_r
  )
}

# The single replacement for `is.loaded()` at numerical dispatch sites.
.native_kernel_available <- function(kernel, backend = "auto",
                                     component = kernel,
                                     pure_r = "`backend = \"R\"`") {
  if (identical(backend, "R")) {
    return(FALSE)
  }
  if (!.native_compile_fp_safe()) {
    .native_cpp_abort(
      component, kernel,
      reason = paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native kernel is disabled"
      ),
      pure_r = pure_r
    )
  }
  if (!is.loaded(kernel, PACKAGE = .pkg_name())) {
    .native_cpp_abort(
      component, kernel,
      reason = paste0("the `", kernel, "` symbol is not loaded"),
      pure_r = pure_r
    )
  }
  TRUE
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
# a `backend` argument. The score option has the same required-native contract
# as an explicit argument, and `"R"` remains the pure-R reference.
.native_fp_admit_score_option <- function(
    component,
    pure_r = "`options(sibswift.score_backend = \"R\")`") {
  backend <- getOption(.pkg_opt("score_backend"), "auto")
  if (!is.character(backend) || length(backend) != 1L ||
      is.na(backend) || !backend %in% c("auto", "R", "cpp")) {
    cli::cli_abort(c(
      "`sibswift.score_backend` must be one of \"auto\", \"R\" or \"cpp\".",
      "x" = "It is {.val {backend}}."
    ))
  }
  if (identical(backend, "R")) {
    return(invisible(TRUE))
  }
  .native_fp_admit(
    backend, component,
    pure_r = pure_r
  )
}
