# Native acceleration status -------------------------------------------------
#
# Native dispatch is static: a loaded symbol, a safe compile-time floating-point
# build, and legal input dimensions. These helpers describe that decision; they
# never run numerical probes, read the file system, inspect the shared library,
# or change call counts.

# Counters are session totals inside the kernel state. A public result reports
# only the work of one call, so `assign_families()` takes a mark before it
# starts and subtracts it when it publishes `params$native_status`. The
# `counts_scope` field makes that distinction visible: `"run"` for a public
# result, `"session"` for a direct diagnostic query. Repeated identical calls
# therefore publish identical counters, while the session totals remain
# available to the internal status helpers. Counters are process-local: in a
# forked call the parent reports its own work, not the workers'.
.native_status_marks <- function() {
  list(candidate = .cand_kernel_status(), h3 = .h3_status())
}

.status_count_delta <- function(current, before) {
  as.integer(max(0L, as.integer(current) - as.integer(before)))
}

# Candidate status reads the static assessment and the last dispatch counters.
# It never prompts. `eligible` is the single-candidate entry; `batch_eligible`
# is the optional batch entry.
.candidate_native_status <- function(marks = NULL) {
  assessed <- tryCatch(
    .cand_kernel_assess(),
    error = function(e) {
      list(
        requested = getOption(.pkg_opt("candidate_kernel"), "auto"),
        valid_option = FALSE,
        explicit_r = FALSE,
        eligible = FALSE,
        batch_eligible = FALSE,
        symbol_available = FALSE,
        batch_symbol_available = FALSE,
        compile_fp_safe = FALSE,
        reasons = conditionMessage(e)
      )
    }
  )
  counts <- .cand_kernel_status()
  counts_scope <- "session"
  if (!is.null(marks) && !is.null(marks$candidate)) {
    counts$cpp_calls <- .status_count_delta(
      counts$cpp_calls, marks$candidate$cpp_calls
    )
    counts$batch_calls <- .status_count_delta(
      counts$batch_calls, marks$candidate$batch_calls
    )
    counts_scope <- "run"
  }
  reason <- if (isTRUE(assessed$explicit_r)) {
    "backend_requested_R"
  } else if (!isTRUE(assessed$valid_option)) {
    "unknown_option_value"
  } else if (!isTRUE(assessed$eligible)) {
    paste(assessed$reasons, collapse = "; ")
  } else {
    "symbol_available"
  }
  list(
    requested = assessed$requested,
    dispatch = if (!isTRUE(assessed$explicit_r) &&
                   isTRUE(assessed$eligible)) "cpp_candidate" else "R",
    eligible = isTRUE(assessed$eligible),
    batch_eligible = isTRUE(assessed$batch_eligible),
    reason = reason,
    symbol_available = isTRUE(assessed$symbol_available),
    batch_symbol_available = isTRUE(assessed$batch_symbol_available),
    compile_fp_safe = isTRUE(assessed$compile_fp_safe),
    counts_scope = counts_scope,
    cpp_calls = counts$cpp_calls,
    batch_calls = counts$batch_calls
  )
}

# H3 status uses the same static contract. The default is `"auto"` after the
# three-platform numerical matrix; `eligible` reports symbol and build safety,
# not a numerical probe result.
.h3_native_status <- function(marks = NULL) {
  assessed <- tryCatch(
    .h3_assess(),
    error = function(e) {
      list(
        requested = getOption(.pkg_opt("h3_family_model"), "auto"),
        valid_option = FALSE,
        explicit_r = FALSE,
        eligible = FALSE,
        symbol_available = FALSE,
        compile_fp_safe = FALSE,
        reasons = conditionMessage(e)
      )
    }
  )
  counts <- .h3_status()
  counts_scope <- "session"
  if (!is.null(marks) && !is.null(marks$h3)) {
    for (name in c("builds", "assembly", "full", "fallback", "r")) {
      counts[[name]] <- .status_count_delta(
        counts[[name]], marks$h3[[name]]
      )
    }
    counts_scope <- "run"
  }
  reason <- if (isTRUE(assessed$explicit_r)) {
    "backend_requested_R"
  } else if (!isTRUE(assessed$valid_option)) {
    "unknown_option_value"
  } else if (!isTRUE(assessed$eligible)) {
    paste(assessed$reasons, collapse = "; ")
  } else {
    "symbol_available"
  }
  list(
    requested = assessed$requested,
    dispatch = if (!isTRUE(assessed$explicit_r) &&
                   isTRUE(assessed$eligible)) "cpp_h3" else "R",
    eligible = isTRUE(assessed$eligible),
    reason = reason,
    reasons = assessed$reasons,
    symbol_available = isTRUE(assessed$symbol_available),
    compile_fp_safe = isTRUE(assessed$compile_fp_safe),
    counts_scope = counts_scope,
    builds = counts$builds,
    assembly = counts$assembly,
    full = counts$full,
    fallback = counts$fallback,
    r = counts$r
  )
}

.assign_native_status <- function(marks = NULL) {
  list(
    compile_fp_safe = .sibswift_compile_fp_safe(),
    candidate = .candidate_native_status(marks),
    h3 = .h3_native_status(marks)
  )
}
