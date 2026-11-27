# ============================================================================
# Candidate-scoring C++ reduction dispatch
#
# The compiled entry points are ordinary R package native routines. The
# default `"auto"` and explicit `"cpp"` paths require the symbol, a build
# without relaxed floating-point settings, and the input contract; otherwise
# they stop with a toolchain-oriented error. `"R"` is the explicit pure-R
# reference. Ordinary scoring does not run numerical probes, inspect the shared
# library path or metadata, or read floating-point control state.
#
# Numerical equivalence with the pure-R `colSums()` reference is verified in
# testthat. Input shape, index range, address range, native symbol and native
# exception boundaries remain checked here and in C++.
# ============================================================================

.cand_kernel_state <- new.env(parent = emptyenv())

# Build safety is a compile-time constant reported by the numerical native
# translation units. Cache it once per session: it is not a numerical probe
# and it does not read the floating-point environment.
.sibswift_compile_fp_safe <- function() {
  cached <- .cand_kernel_state$compile_fp_safe
  if (!is.null(cached)) return(cached)
  value <- tryCatch(
    isTRUE(.Call("sibswift_compile_fp_safe_cpp", PACKAGE = .pkg_name())),
    error = function(e) FALSE
  )
  .cand_kernel_state$compile_fp_safe <- value
  value
}

# ---------------------------------------------------------------------------
# Symbol and build assessment
# ---------------------------------------------------------------------------

.cand_kernel_symbol_name <- function(batch = FALSE) {
  if (isTRUE(batch)) "candidate_reduce_batch_cpp" else "candidate_reduce_cpp"
}

.cand_kernel_symbol_loaded <- function(batch = FALSE) {
  is.loaded(.cand_kernel_symbol_name(batch), PACKAGE = .pkg_name())
}

# Read-only static assessment shared by dispatch and status. It checks the
# option, the two native symbols, and the compile-time floating-point flag.
# It never emits a message, touches the file system, or changes call counts.
.cand_kernel_assess <- function() {
  requested <- getOption(.pkg_opt("candidate_kernel"), "auto")
  valid <- is.character(requested) && length(requested) == 1L &&
    !is.na(requested) && requested %in% c("auto", "cpp", "R")
  if (!valid) {
    return(list(
      requested = requested,
      valid_option = FALSE,
      explicit_r = FALSE,
      eligible = FALSE,
      batch_eligible = FALSE,
      symbol_available = FALSE,
      batch_symbol_available = FALSE,
      compile_fp_safe = .sibswift_compile_fp_safe(),
      reasons = "the `sibswift.candidate_kernel` option has an unknown value"
    ))
  }
  symbol_available <- .cand_kernel_symbol_loaded(FALSE)
  batch_symbol_available <- .cand_kernel_symbol_loaded(TRUE)
  compile_fp_safe <- .sibswift_compile_fp_safe()
  if (identical(requested, "R")) {
    return(list(
      requested = requested,
      valid_option = TRUE,
      explicit_r = TRUE,
      eligible = symbol_available && compile_fp_safe,
      batch_eligible = batch_symbol_available && compile_fp_safe,
      symbol_available = symbol_available,
      batch_symbol_available = batch_symbol_available,
      compile_fp_safe = compile_fp_safe,
      reasons = character(0)
    ))
  }
  reasons <- character(0)
  if (!symbol_available) {
    reasons <- c(
      reasons,
      "the `candidate_reduce_cpp` symbol is not available in this installation"
    )
  }
  if (!compile_fp_safe) {
    reasons <- c(
      reasons,
      paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native candidate kernel is disabled"
      )
    )
  }
  list(
    requested = requested,
    valid_option = TRUE,
    explicit_r = FALSE,
    eligible = symbol_available && compile_fp_safe,
    batch_eligible = batch_symbol_available && compile_fp_safe,
    symbol_available = symbol_available,
    batch_symbol_available = batch_symbol_available,
    compile_fp_safe = compile_fp_safe,
    reasons = reasons
  )
}

.cand_kernel_abort <- function(reasons, batch = FALSE) {
  kernel <- if (isTRUE(batch)) {
    "candidate_reduce_batch_cpp"
  } else {
    "candidate_reduce_cpp"
  }
  .native_cpp_abort(
    "candidate scoring", kernel,
    reason = reasons,
    pure_r = "`options(sibswift.candidate_kernel = \"R\")`"
  )
}

# Dispatch decision. `"auto"` requires the safe native kernel; `"R"` is the
# explicit pure-R reference; both `"auto"` and `"cpp"` stop with the concrete
# reason when the symbol or safe build is unavailable.
.cand_kernel_admit <- function(batch = FALSE) {
  assessed <- .cand_kernel_assess()
  if (!isTRUE(assessed$valid_option)) {
    .cand_kernel_state$qualified <- FALSE
    cli::cli_abort(c(
      "`sibswift.candidate_kernel` must be one of \"auto\", \"cpp\" or \"R\".",
      "x" = "It is {.val {assessed$requested}}."
    ))
  }
  if (isTRUE(assessed$explicit_r)) {
    .cand_kernel_state$qualified <- FALSE
    return(NULL)
  }
  if (!isTRUE(assessed$eligible)) {
    .cand_kernel_state$qualified <- FALSE
    .cand_kernel_abort(assessed$reasons, batch = FALSE)
  }
  if (isTRUE(batch) && !isTRUE(assessed$batch_eligible)) {
    reasons <- assessed$reasons
    if (!isTRUE(assessed$batch_symbol_available)) {
      reasons <- c(
        reasons,
        paste0(
          "the `candidate_reduce_batch_cpp` symbol is not available ",
          "in this installation"
        )
      )
    }
    .cand_kernel_state$qualified <- FALSE
    .cand_kernel_abort(reasons, batch = TRUE)
  }
  .cand_kernel_state$qualified <- TRUE
  list(backend = assessed$requested)
}

.cand_kernel_available <- function() {
  !is.null(.cand_kernel_admit())
}

.cand_kernel_batch_admit <- function() {
  .cand_kernel_admit(batch = TRUE)
}

# Address ranges: 16M and 16MS must both fit within R's integer range, which
# also bounds the array dimensions used by the native entry. Outside that
# range, use the original pure-R index expression unchanged, preserving its
# integer-overflow warning and result. A single numeric value that is a
# non-negative integer no greater than integer.max.
.cand_kernel_whole <- function(x) {
  length(x) == 1L && is.numeric(x) && !is.na(x) && is.finite(x) &&
    x >= 0 && x == floor(x) && x <= .Machine$integer.max
}

.cand_kernel_range_ok <- function(n_marker, n_state) {
  if (!all(c(
    .cand_kernel_whole(n_marker),
    .cand_kernel_whole(n_state)
  ))) {
    return(FALSE)
  }
  limit <- as.double(.Machine$integer.max)
  block <- as.double(n_marker) * 16
  product <- block * as.double(n_state)
  all(c(
    is.finite(block), block <= limit,
    is.finite(product), product <= limit
  ))
}

.cand_kernel_reduce_cpp <- function(contribution, effective, parent_index,
                                         n_state) {
  .Call(
    "candidate_reduce_cpp",
    contribution,
    effective,
    as.integer(parent_index),
    as.integer(n_state),
    PACKAGE = .pkg_name()
  )
}

# Input validation stays in R: type, three-dimensional shape, parent-side
# indices, and state count must match the approved index formula. If any item
# fails, fall back to pure R and let the original path handle it in its own
# way rather than sending a wrongly shaped array into the kernel.
.cand_kernel_inputs_ok <- function(contribution, effective, parent_index,
                                        n_state) {
  if (!all(c(
    is.double(contribution),
    is.logical(effective),
    is.integer(parent_index)
  ))) {
    return(FALSE)
  }
  dims <- dim(contribution)
  if (length(dims) != 3L || anyNA(dims) || dims[[2L]] != 16L) {
    return(FALSE)
  }
  n_marker <- dims[[1L]]
  # The storage length has to match the dimensions as well; an array whose
  # `dim` and `length` disagree is not the cache this reduction was written
  # for, and the kernel would refuse it after a partial pass.
  cells <- as.double(dims[[1L]]) * as.double(dims[[2L]]) *
    as.double(dims[[3L]])
  if (!all(c(
    identical(dim(effective), dims),
    length(effective) == length(contribution),
    as.double(length(contribution)) == cells,
    length(parent_index) == n_marker
  ))) {
    return(FALSE)
  }
  if (!all(c(
    length(n_state) == 1L,
    is.numeric(n_state),
    !is.na(n_state)
  ))) {
    return(FALSE)
  }
  if (n_state != dims[[3L]]) return(FALSE)
  all(!is.na(parent_index) & parent_index >= 1L & parent_index <= 16L)
}

# Trusted path: the caller has constructed the input to be an (M, 16, S)
# double three-dimensional array, a logical array of the same shape, and
# integer indices of length M with values in 1..16. The C kernel still checks
# type, dimensions, length, and index range item by item (the entry checks in
# `src/kernels.cpp`), so only the duplicated checks in the R layer are
# skipped here; a wrongly shaped array still does not enter the kernel.
# Address range and the native symbol/build check are still applied every time;
# if any item fails, control returns to the full path, which runs the R-layer
# checks again.
.cand_reduce_trusted <- function(contribution, effective,
                                      parent_index, n_state) {
  dims <- dim(contribution)
  if (length(dims) == 3L &&
      .cand_kernel_range_ok(dims[[1L]], n_state) &&
      .cand_kernel_available()) {
    out <- .cand_kernel_reduce_cpp(
      contribution = contribution,
      effective = effective,
      parent_index = parent_index,
      n_state = n_state
    )
    calls <- .cand_kernel_state$cpp_calls
    .cand_kernel_state$cpp_calls <- if (is.null(calls)) 1L else calls + 1L
    return(out)
  }
  .cand_kernel_reduce(contribution, effective, parent_index, n_state)
}

.cand_kernel_reduce <- function(contribution, effective, parent_index,
                                     n_state) {
  dims <- dim(contribution)
  if (length(dims) != 3L) {
    stop("The candidate contribution cache must have three dimensions.")
  }
  n_marker <- dims[[1L]]
  eligible <- .cand_kernel_inputs_ok(
    contribution, effective, parent_index, n_state
  ) &&
    .cand_kernel_range_ok(n_marker, n_state) &&
    .cand_kernel_available()
  if (eligible) {
    out <- .cand_kernel_reduce_cpp(
      contribution = contribution,
      effective = effective,
      parent_index = parent_index,
      n_state = n_state
    )
    # Count only calls that returned: a failed call is not a reduction the
    # kernel performed.
    calls <- .cand_kernel_state$cpp_calls
    .cand_kernel_state$cpp_calls <- if (is.null(calls)) 1L else calls + 1L
    return(out)
  }
  # Pure-R path: the same index construction and two-line colSums as before
  # the change, word for word.
  marker_offset <- seq_len(n_marker) + n_marker * (parent_index - 1L)
  state_stride <- n_marker * 16L * (seq_len(n_state) - 1L)
  gather_index <- rep(marker_offset, times = n_state) +
    rep(state_stride, each = n_marker)
  list(
    loglik = colSums(matrix(
      contribution[gather_index],
      nrow = n_marker,
      ncol = n_state
    )),
    effective = colSums(matrix(
      effective[gather_index],
      nrow = n_marker,
      ncol = n_state
    ))
  )
}

# ---------------------------------------------------------------------------
# Bounded batch reduction
#
# Combine several candidates from the same family into one kernel call. The
# batch kernel replaces only the reduction step: candidate order,
# post-processing, background addition, and the decision formula are
# unchanged. Admission is per **batch entry point** — the next batch after
# returning to R inherits no conclusion from this batch, and nothing is
# marked "passed" at family level.
# ---------------------------------------------------------------------------

# Resident memory per candidate: 4-byte index × M, plus two output matrices of
# 2 × S doubles per candidate.
.cand_batch_budget <- 16 * 1024^2
.cand_batch_cap <- 1024

# Maximum number of candidates per batch. The denominator includes both the
# index and the two output matrices; when fewer than 1 fit, return 1 anyway —
# a batch call with a single candidate must also work at the boundary.
.cand_batch_limit <- function(n_marker, n_state) {
  if (!all(c(
    .cand_kernel_whole(n_marker),
    .cand_kernel_whole(n_state)
  ))) {
    return(0L)
  }
  per_candidate <- 4 * as.double(n_marker) + 16 * as.double(n_state)
  if (!is.finite(per_candidate)) return(0L)
  room <- if (per_candidate <= 0) {
    .cand_batch_cap
  } else {
    floor(.cand_batch_budget / per_candidate)
  }
  as.integer(max(1, min(.cand_batch_cap, room)))
}

# Split 1..n_total into contiguous segments of at most limit. Segment order is
# candidate order; the last segment may be shorter.
.cand_batch_segments <- function(n_total, limit) {
  if (!length(n_total) || !length(limit) || is.na(n_total) || is.na(limit) ||
      n_total < 1L || limit < 1L) {
    return(list())
  }
  starts <- seq.int(1L, n_total, by = limit)
  ends <- pmin(as.double(starts) + as.double(limit) - 1, as.double(n_total))
  lapply(seq_along(starts), function(index) {
    seq.int(starts[[index]], as.integer(ends[[index]]))
  })
}

# The segment plan used by the caller. When the batch width cannot be computed
# (extreme scale or non-finite values), fall back to one whole segment: the
# batch reduction for that segment returns NULL, the per-candidate entry
# recomputes as before, and readings are unchanged. The segment list must never
# be handed to the caller empty — that would produce zero results with no
# error.
.cand_batch_plan <- function(n_total, n_marker, n_state) {
  limit <- .cand_batch_limit(n_marker, n_state)
  segments <- if (limit >= 1L) {
    .cand_batch_segments(n_total, limit)
  } else {
    list()
  }
  if (length(segments) == 0L && isTRUE(n_total >= 1L)) {
    return(list(seq_len(n_total)))
  }
  segments
}

# Input checks for the batch entry. Type checks are the same as the
# per-candidate entry; shape is checked in two steps, and the candidate axis
# checks only the type, length, and values of each index vector (one range
# scan, no per-element logical vector).
.cand_batch_types_ok <- function(contribution, effective, n_state) {
  is.double(contribution) && is.logical(effective) &&
    is.integer(n_state) && length(n_state) == 1L && !is.na(n_state)
}

.cand_batch_dims_ok <- function(contribution, effective, n_state) {
  dims <- dim(contribution)
  if (length(dims) != 3L || anyNA(dims) || dims[[2L]] != 16L) return(FALSE)
  cells <- as.double(dims[[1L]]) * as.double(dims[[2L]]) *
    as.double(dims[[3L]])
  identical(dim(effective), dims) &&
    length(effective) == length(contribution) &&
    as.double(length(contribution)) == cells &&
    n_state == dims[[3L]]
}

.cand_batch_parent_ok <- function(parent, n_marker) {
  if (!is.integer(parent) || length(parent) != n_marker) return(FALSE)
  if (n_marker == 0L) return(TRUE)
  bounds <- range(parent)
  !anyNA(bounds) && bounds[[1L]] >= 1L && bounds[[2L]] <= 16L
}

.cand_batch_parents_ok <- function(parents, n_marker) {
  is.list(parents) && length(parents) >= 1L &&
    all(vapply(
      parents, .cand_batch_parent_ok, logical(1L),
      n_marker = n_marker
    ))
}

.cand_batch_inputs_ok <- function(contribution, effective, parents,
                                       n_state) {
  if (!.cand_batch_types_ok(contribution, effective, n_state)) {
    return(FALSE)
  }
  .cand_batch_dims_ok(contribution, effective, n_state) &&
    .cand_batch_parents_ok(parents, dim(contribution)[[1L]])
}

.cand_batch_cpp <- function(contribution, effective, parents, n_state) {
  # The fifth argument is retained for the registered `.Call` arity. It is
  # `NULL` and is ignored by the native entry: dispatch no longer passes or
  # compares floating-point control readings.
  .Call(
    "candidate_reduce_batch_cpp",
    contribution,
    effective,
    parents,
    as.integer(n_state),
    NULL,
    PACKAGE = .pkg_name()
  )
}

# Request shape and address ranges: options, three-dimensional shape, number
# of candidates, batch width, the inputs themselves, and the K1 range.
.cand_batch_request_ok <- function(contribution, effective, parents,
                                        n_state) {
  if (!identical(getOption(.pkg_opt("candidate_batch"), TRUE), TRUE)) return(FALSE)
  dims <- dim(contribution)
  if (length(dims) != 3L) return(FALSE)
  n_batch <- if (is.list(parents)) length(parents) else 0L
  if (n_batch < 1L) return(FALSE)
  n_marker <- dims[[1L]]
  if (n_batch > .cand_batch_limit(n_marker, n_state)) return(FALSE)
  if (!.cand_batch_inputs_ok(contribution, effective, parents, n_state)) {
    return(FALSE)
  }
  .cand_kernel_range_ok(n_marker, n_state)
}

# Pre-publication recheck: if the option changed between dispatch and the
# result being returned, discard the whole batch; the two output axes must
# also be exactly the candidate count and state count.
.cand_batch_publish_ok <- function(out, n_batch, n_state, admitted) {
  if (is.null(out) || !is.list(out)) return(FALSE)
  if (!identical(
    getOption(.pkg_opt("candidate_kernel"), "auto"), admitted$backend
  )) {
    return(FALSE)
  }
  expected_dim <- c(n_batch, as.integer(n_state))
  identical(dim(out$loglik), expected_dim) &&
    identical(dim(out$effective), expected_dim)
}

.cand_batch_count <- function(n_batch) {
  calls <- .cand_kernel_state$cpp_calls
  .cand_kernel_state$cpp_calls <- if (is.null(calls)) {
    n_batch
  } else {
    calls + n_batch
  }
  batches <- .cand_kernel_state$batch_calls
  .cand_kernel_state$batch_calls <- if (is.null(batches)) {
    1L
  } else {
    batches + 1L
  }
  invisible(NULL)
}

# One kernel call per batch of candidates. This is the only batch entry.
# Dispatch checks the option, the batch symbol, and build safety; input shape
# and range are checked before the call. Returning NULL only means "this batch
# did not use the kernel"; the caller falls back to per-candidate calls in the
# original order, and that path makes its own symbol check. There is no retry.
.cand_reduce_batch <- function(contribution, effective, parents, n_state) {
  if (!.cand_batch_request_ok(
    contribution, effective, parents, n_state
  )) {
    return(NULL)
  }
  admitted <- .cand_kernel_batch_admit()
  if (is.null(admitted)) return(NULL)
  n_batch <- length(parents)
  out <- .cand_batch_cpp(
    contribution = contribution,
    effective = effective,
    parents = parents,
    n_state = n_state
  )
  if (!.cand_batch_publish_ok(
    out, n_batch, n_state, admitted
  )) {
    return(NULL)
  }
  .cand_batch_count(n_batch)
  out
}

# For tests and status recording only: clear the cached build-safety reading
# and counters for this session.
.cand_kernel_reset <- function() {
  rm(
    list = ls(.cand_kernel_state, all.names = TRUE),
    envir = .cand_kernel_state
  )
  invisible(NULL)
}

# Diagnostic readings answer only what has happened so far and do not re-run
# dispatch: a status query should not emit warnings or change counts.
# `qualified` is the last dispatch verdict.
.cand_kernel_status <- function() {
  calls <- .cand_kernel_state$cpp_calls
  if (is.null(calls)) calls <- 0L
  batches <- .cand_kernel_state$batch_calls
  if (is.null(batches)) batches <- 0L
  list(
    qualified = isTRUE(.cand_kernel_state$qualified),
    cpp_calls = calls,
    batch_calls = batches
  )
}
