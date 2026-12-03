# H3 family-model construction: proof entry point and production entry points.
#
# Two entry points:
#   - `.h3_primitive()` serves proof scripts and package tests, calling the
#     kernel directly;
#   - `.h3_begin()` / `.h3_block()` are the production component entry points.
#     Both stages share one native entry: `"assembly"` connects P06/P07,
#     `"full"` also connects P08-P16, and `"auto"` selects the first stage.
#     The option default is `"auto"` after the three-platform numerical matrix;
#     `"auto"` and the explicit native stages require the kernel and stop rather
#     than falling back to R.
#
# Ordinary dispatch is the classic R package pattern: the native entry is
# called when its symbol is loaded, the package was compiled without relaxed
# floating-point settings, and the input dimensions are legal. It does not run
# numerical probes, read `matprod` or BLAS state, inspect the shared library,
# or re-check floating-point controls during construction.
#
# R/C++ numerical comparisons for the first stage, reused base blocks, the
# second stage and P13 live in testthat.

# Build-safety fact from the native translation unit.
.h3_compile_fp_safe <- function() {
  tryCatch(
    isTRUE(.Call("h3_compile_fp_safe_cpp", PACKAGE = .pkg_name())),
    error = function(e) FALSE
  )
}

.h3_state <- new.env(parent = emptyenv())

# Counts and most recent reasons. `builds == assembly + full + fallback + r` is
# the invariant checked by tests and proof scripts; it holds only for builds
# that completed. A build that exits with an error has already been counted in
# `builds` at the entry point, `.h3_finish()` did not run, and the other
# four do not increase. `assembly` counts only completed first-stage
# (P06/P07) builds, and `full` only completed second-stage (P08–P16 also in
# the kernel) builds; the two never increase together.
.h3_counts <- function() {
  counts <- .h3_state$counts
  if (is.null(counts)) {
    counts <- list(
      builds = 0L, assembly = 0L, full = 0L, fallback = 0L, r = 0L
    )
  }
  counts
}

.h3_count <- function(name) {
  counts <- .h3_counts()
  counts[[name]] <- counts[[name]] + 1L
  .h3_state$counts <- counts
  invisible(NULL)
}

# For tests and proof scripts only: clear this session's counters and warning
# de-duplication.
.h3_reset <- function() {
  rm(
    list = ls(.h3_state, all.names = TRUE),
    envir = .h3_state
  )
  invisible(NULL)
}

.h3_status <- function() {
  counts <- .h3_counts()
  list(
    builds = counts$builds,
    assembly = counts$assembly,
    full = counts$full,
    fallback = counts$fallback,
    r = counts$r,
    reasons = .h3_state$reasons
  )
}

.h3_native_abort <- function(reason) {
  .native_cpp_abort(
    "H3 family-model construction", "h3_family_model_cpp",
    reason = reason,
    pure_r = "`options(sibswift.h3_family_model = \"r\")`"
  )
}

# Static-stage reasons that describe an unsupported input rather than a
# missing symbol or unsafe build. These errors name the supported path and the
# explicit pure-R option; reinstalling the toolchain would not change them.
.h3_input_contract_reasons <- c(
  "the family axis or the marker axis is empty",
  "the model dimensions fall outside the addressable range"
)

.h3_input_contract_stage <- function(reason) {
  is.character(reason) && length(reason) == 1L &&
    reason %in% .h3_input_contract_reasons
}

.h3_input_abort <- function(reason) {
  pure_r <- .native_recipe_hint(
    "`options(sibswift.h3_family_model = \"r\")`"
  )
  cli::cli_abort(c(
    "The H3 family-model C++ stage cannot be used for this input.",
    "x" = paste0("Reason: ", reason, "."),
    "i" = paste0(
      "Use a supported input with non-empty, addressable dimensions."
    ),
    "i" = paste0(
      "Use ", pure_r,
      " to run the pure-R numerical reference instead."
    )
  ))
}

# Address ranges are derived from this model's own dimensions (pre-registration
# §6.3): `F*M*9`, `F*M`, and `A*M` are all computed in double precision — these
# values are exactly representable below 2^53, so they cannot overflow before
# the comparison.
.h3_range_ok <- function(n_family, n_marker, n_ref_sib) {
  # R's integer range bounds the dimensions and the native allocation sizes.
  limit <- as.double(.Machine$integer.max)
  all(c(
    as.double(n_family) * as.double(n_marker) * 9 <= limit,
    as.double(n_family) * as.double(n_marker) <= limit,
    as.double(n_ref_sib) * as.double(n_marker) <= limit
  ))
}

# Same discipline as the candidate kernels: only the four valid backend values
# below are accepted; an unknown value is treated as not passing with a reason,
# never quietly treated as the default.
.h3_backends <- c("r", "auto", "assembly", "full")

# Static gate before construction: option value, whether the kernel is loaded,
# whether any axis is empty, and address ranges. Returns NULL to allow; otherwise
# returns the reason to record (an empty string means falling back to original R
# by user choice).
.h3_backend_known <- function(backend) {
  is.character(backend) && length(backend) == 1L && !is.na(backend) &&
    nzchar(backend) && backend %in% .h3_backends
}

# Read-only static assessment for status and dispatch. It checks the option,
# the native symbol, and build safety; it does not read `matprod`, BLAS state,
# floating-point controls, or the file system.
.h3_assess <- function() {
  option <- getOption(.pkg_opt("h3_family_model"), "auto")
  valid <- .h3_backend_known(option)
  symbol_available <- is.loaded(
    "h3_family_model_cpp", PACKAGE = .pkg_name()
  )
  compile_fp_safe <- .h3_compile_fp_safe()
  if (!valid) {
    return(list(
      requested = option,
      valid_option = FALSE,
      explicit_r = FALSE,
      eligible = FALSE,
      symbol_available = symbol_available,
      compile_fp_safe = compile_fp_safe,
      reasons = "the `sibswift.h3_family_model` option has an unknown value"
    ))
  }
  if (identical(option, "r")) {
    return(list(
      requested = option,
      valid_option = TRUE,
      explicit_r = TRUE,
      eligible = symbol_available && compile_fp_safe,
      symbol_available = symbol_available,
      compile_fp_safe = compile_fp_safe,
      reasons = character(0)
    ))
  }
  reasons <- character(0)
  if (!symbol_available) {
    reasons <- c(
      reasons,
      "the `h3_family_model_cpp` symbol is not available in this installation"
    )
  }
  if (!compile_fp_safe) {
    reasons <- c(
      reasons,
      paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native H3 kernel is disabled"
      )
    )
  }
  list(
    requested = option,
    valid_option = TRUE,
    explicit_r = FALSE,
    eligible = symbol_available && compile_fp_safe,
    symbol_available = symbol_available,
    compile_fp_safe = compile_fp_safe,
    reasons = reasons
  )
}

.h3_static_stage <- function(backend, n_family, n_marker, n_ref_sib) {
  if (!.h3_backend_known(backend)) {
    return("the `sibswift.h3_family_model` option has an unknown value")
  }
  if (identical(backend, "r")) {
    return("")
  }
  if (!is.loaded("h3_family_model_cpp", PACKAGE = .pkg_name())) {
    return("the `h3_family_model_cpp` symbol is not available in this installation")
  }
  if (!.h3_compile_fp_safe()) {
    return(
      paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native H3 kernel is disabled"
      )
    )
  }
  if (n_family == 0L || n_marker == 0L) {
    return("the family axis or the marker axis is empty")
  }
  if (!.h3_range_ok(n_family, n_marker, n_ref_sib)) {
    return("the model dimensions fall outside the addressable range")
  }
  NULL
}

# Which families to build: families that hit the cache are passed in with
# reuse_family = TRUE.
.h3_compute_mask <- function(reuse_family, n_family) {
  compute <- if (is.null(reuse_family)) {
    rep(TRUE, n_family)
  } else {
    !as.logical(reuse_family)
  }
  if (anyNA(compute)) compute <- rep(TRUE, n_family)
  compute
}

.h3_begin <- function(parent_entries, family_ids, n_marker,
                           ref_sib_geno, ref_sib_table, ref_sib_index_by_family,
                           reuse_family = NULL,
                           transmission = NULL, allowed_grid = NULL) {
  .h3_count("builds")
  handle <- new.env(parent = emptyenv())
  handle$active <- FALSE
  handle$started <- FALSE
  handle$reason <- NULL
  handle$parents <- NULL
  handle$compute <- NULL
  handle$ref_sib_geno <- NULL
  handle$ref_sib_index <- NULL
  handle$base_state <- NULL
  handle$base_background <- NULL
  handle$base_evidence <- NULL
  handle$stage <- 1L
  handle$threshold <- NULL
  handle$transmission <- NULL
  handle$allowed_grid <- NULL
  handle$want_conflict <- FALSE
  n_family <- length(family_ids)

  # `"r"` is the explicit pure-R reference; `"auto"` is the default. Every
  # native request (`"auto"`, `"assembly"`, `"full"`) requires the kernel and
  # never drops back to R after selecting the native path.
  decline <- function() {
    .h3_count("r")
    handle
  }

  backend <- getOption(.pkg_opt("h3_family_model"), "auto")
  if (!.h3_backend_known(backend)) {
    cli::cli_abort(c(
      "`sibswift.h3_family_model` must be one of \"r\", \"auto\", \"assembly\" or \"full\".",
      "x" = "It is {.val {backend}}."
    ))
  }
  n_ref_sib <- if (is.null(ref_sib_table)) 0L else nrow(ref_sib_table)
  stage <- .h3_static_stage(backend, n_family, n_marker, n_ref_sib)
  if (identical(stage, "")) {
    return(decline())
  }
  if (!is.null(stage)) {
    if (.h3_input_contract_stage(stage)) {
      .h3_input_abort(stage)
    }
    .h3_native_abort(stage)
  }

  handle$compute <- .h3_compute_mask(reuse_family, n_family)
  handle$stage <- if (identical(backend, "full")) 2L else 1L
  if (handle$stage == 2L) {
    stopifnot(is.numeric(transmission), length(transmission) == 27L)
    handle$transmission <- as.numeric(transmission)
    # The threshold is passed from R; no separate number is written in C++
    # (pre-registration §3.2).
    handle$threshold <- 64 * .Machine$double.eps
    handle$want_conflict <- !is.null(allowed_grid)
    if (handle$want_conflict) {
      stopifnot(is.logical(allowed_grid), length(allowed_grid) == 27L)
      handle$allowed_grid <- allowed_grid
    }
  }
  handle$parents <- unname(lapply(family_ids, function(id) {
    parent_entries[[id]]
  }))
  handle$ref_sib_geno <- if (is.null(ref_sib_geno)) {
    matrix(numeric(0), nrow = 0L, ncol = n_marker)
  } else {
    ref_sib_geno
  }
  handle$weight <- if (is.null(ref_sib_table)) {
    numeric(0)
  } else {
    as.numeric(ref_sib_table$weight)
  }
  handle$ref_sib_index <- unname(ref_sib_index_by_family)
  # For families that hit the cache, R has already prepared the base blocks by
  # marker; the other families are computed in the kernel, with shapes prepared
  # for the full axis and allocated once per build.
  handle$base_state <- array(0, dim = c(3L, 3L, n_family))
  handle$base_background <- numeric(n_family)
  handle$base_evidence <- logical(n_family)
  handle$started <- TRUE
  handle$active <- TRUE
  handle
}

# Native boundary: after a build has selected the C++ path, returning no block
# is an input-boundary error, not a missing symbol or unsafe build. `"auto"` is
# no longer a permission to recompute the cell with R; explicit `"r"` is the
# only pure-R route. An error leaves no published result; the session counters
# record the started build but no completed stage.
.h3_fall_back <- function(handle, reason) {
  if (isTRUE(handle$active)) {
    handle$active <- FALSE
    handle$reason <- reason
    .h3_state$reasons <- unique(c(.h3_state$reasons, reason))
  }
  .h3_input_abort(reason)
}

.h3_finish <- function(handle) {
  if (isTRUE(handle$started) && isTRUE(handle$active)) {
    .h3_count(if (identical(handle$stage, 2L)) "full" else "assembly")
  }
  invisible(NULL)
}

# Families that hit the cache: take the base blocks from the cache by marker
# and hand them to the kernel unchanged later.
.h3_cache_base <- function(handle, static_cache, family_slot, family,
                                marker) {
  slice <- .static_base_slice(static_cache, family_slot[[family]], marker)
  handle$base_state[, , family] <- slice$log_state
  handle$base_background[[family]] <- slice$log_background
  handle$base_evidence[[family]] <- slice$has_evidence
  invisible(NULL)
}

# One native block. `matprod` and BLAS state are not read before or after the
# call; the numerical comparison belongs to testthat. The C++ entry checks its
# input shapes and returns no block only for a defensive boundary case.
.h3_block <- function(handle, marker, prior, emission, background,
                           ref_sib_log_probability, record_log_bf = NULL) {
  payload <- list(
    parents = handle$parents,
    prior = as.numeric(prior),
    emission = as.numeric(emission),
    background = as.numeric(background),
    ref_sib_log_probability = as.numeric(ref_sib_log_probability),
    ref_sib_geno = handle$ref_sib_geno,
    weight = handle$weight,
    ref_sib_index = handle$ref_sib_index,
    marker = as.integer(marker),
    compute = handle$compute,
    base_log_state = handle$base_state,
    base_log_background = handle$base_background,
    base_has_evidence = handle$base_evidence
  )
  if (identical(handle$stage, 2L)) {
    # The four input classes for the second stage appear only there: the raw
    # materials for the three prediction tables, the threshold shared by the
    # two masks, the current value of the cross-marker recursion, and the
    # optional conflict probability.
    stopifnot(!is.null(record_log_bf), length(record_log_bf) == length(handle$parents))
    payload$stage <- 2L
    payload$transmission <- handle$transmission
    payload$threshold <- handle$threshold
    payload$want_conflict <- handle$want_conflict
    payload$record_log_bf <- as.numeric(record_log_bf)
    if (handle$want_conflict) {
      payload$allowed_grid <- handle$allowed_grid
    }
  }
  .Call("h3_family_model_cpp", payload, PACKAGE = .pkg_name())
}

# ---------------------------------------------------------------------------
# Proof entry point
# ---------------------------------------------------------------------------

# This layer serves only `benchmarks/h3_proof_primitives.R` and package tests;
# it performs argument checks and may raise errors outside production dispatch.
.h3_primitive <- function(op, payload) {
  if (!.h3_compile_fp_safe()) {
    .native_fp_abort("H3 primitive", "h3_primitive_cpp")
  }
  .Call("h3_primitive_cpp", as.integer(op), payload, PACKAGE = .pkg_name())
}
