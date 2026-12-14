.fs_pair_info <- function() {
  tryCatch(.Call("fs_pair_info_cpp", PACKAGE = "sibswift"), error = function(e) NULL)
}

.fs_pair_admitted <- function() {
  isTRUE(.fs_fused_state$pair_status$eligible)
}

.fs_pair_capability <- function() {
  info <- .fs_pair_info()
  capability <- .fs_capability_check(info)
  fail <- function(reason) {
    list(eligible = FALSE, reason = reason, info = info,
         certified = FALSE, capability = capability, pointer = NULL)
  }
  if (!isTRUE(capability$eligible)) return(fail(capability$reason))
  pointer <- tryCatch(
    getNativeSymbolInfo("fs_pairs_cpp", PACKAGE = "sibswift")$address,
    error = function(e) NULL
  )
  if (is.null(pointer)) return(fail("native_symbol_unavailable"))
  certified <- .fs_profile_certified(info)
  list(
    eligible = TRUE,
    reason = if (certified) "certified_profile" else "symbol_and_build_ready",
    info = info,
    certified = certified,
    capability = capability,
    pointer = pointer
  )
}

.fs_pair_within_capacity <- function(n, max_individuals = .fs_capacity_max_individuals) {
  length(n) == 1L && !is.na(n) && n >= 1L && n <= max_individuals && n == as.integer(n)
}

.fs_pair_fallback <- function(kern, idx, reason) {
  # A subset lookup is pure R by design, and a scope that did not admit the
  # pair kernel (`"R"`) never asked for it. Only a whole-cohort request that
  # native admission accepted but the input contract refused is reported.
  if (is.null(idx) && .fs_pair_admitted()) .fs_note_fallback("pair", reason) # nolint: object_usage_linter.
  .fs_pair_matrices(kern, idx)
}

.fs_pair_codes_valid <- function(codes, n, m) {
  if (isFALSE(all(c(
    is.matrix(codes), isFALSE(is.object(codes)),
    typeof(codes) == "integer"
  )))) {
    return(FALSE)
  }
  all(c(
    identical(dim(codes), c(as.integer(n), as.integer(m))),
    m >= 1L, m <= .fs_native_max_markers, isFALSE(anyNA(codes)), # nolint: object_usage_linter.
    all(codes >= 1L & codes <= 4L)
  ))
}

.fs_pair_kern_valid <- function(kern, m) {
  all(c(
    identical(kern$tiny, 2^-996),
    identical(dim(kern$h), c(as.integer(m), 3L)),
    identical(dim(kern$TE), c(4L, 3L, 3L)),
    identical(dim(kern$giE), c(as.integer(m), 4L, 3L)),
    identical(dim(kern$lp), c(as.integer(m), 4L)),
    all(is.finite(kern$h)), all(kern$h >= 0),
    all(is.finite(kern$TE)), all(is.finite(kern$giE)),
    all(is.finite(kern$lp))
  ))
}

.fs_pair_thread_count <- function(requested) {
  if (.parallel_worker_active() || isFALSE(.fs_fused_state$status$use_cpp)) {
    return(1L)
  }
  info <- .fs_pair_info()
  if (!isTRUE(info$openmp)) {
    return(1L)
  }
  as.integer(max(1L, min(as.integer(requested), info$num_procs)))
}

.fs_pair_lookup <- function(kern, idx = NULL) {
  if (!is.null(idx)) {
    return(.fs_pair_fallback(kern, idx, "subset pair lookup"))
  }
  if (!identical(kern$delta, .001) || !identical(kern$floor_bits, 996)) {
    return(.fs_pair_fallback(kern, idx, "non-default dropout rate or floor"))
  }
  if (!isTRUE(tryCatch(.fs_pair_admitted(), error = function(e) FALSE))) {
    return(.fs_pair_fallback(kern, idx, "pair backend not admitted"))
  }
  codes <- kern$codes
  m <- kern$m
  n <- kern$n
  max_individuals <- if (is.null(kern$max_individuals)) {
    .fs_capacity_max_individuals
  } else {
    as.integer(kern$max_individuals)
  }
  if (!.fs_pair_within_capacity(n, max_individuals)) {
    return(.fs_pair_fallback(
      kern, idx, "individual count outside the native pair capacity"
    ))
  }
  valid <- .fs_pair_codes_valid(codes, n, m) &&
    .fs_pair_kern_valid(kern, m)
  if (!isTRUE(valid)) {
    return(.fs_pair_fallback(
      kern, idx, .fs_fallback_reason(kern, "invalid pair input fields") # nolint: object_usage_linter.
    ))
  }
  tab <- .fs_pair_tables(kern) # nolint: object_usage_linter. # Cross-file helper.
  threads <- if (.parallel_worker_active() || is.null(kern$fs_pair_threads)) {
    1L
  } else {
    as.integer(kern$fs_pair_threads)
  }
  .fs_count_call("pair")
  value <- .Call("fs_pairs_cpp", codes, tab$fs, tab$hs, tab$ff, tab$hf, tab$lp, tab$symmetric,
                 as.integer(max_individuals), threads, PACKAGE = "sibswift")
  if (is.null(value)) {
    cli::cli_abort(c(
      "Native pair scoring returned no result after native dispatch.",
      "i" = "No pure-R retry is performed after a native computation failure.",
      "i" = "Use `control$backend = \"R\"` to request the pure-R path explicitly."
    ))
  }
  value
}
