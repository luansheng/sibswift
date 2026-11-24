# H3 family-model construction: proof entry point, build eligibility, and
# production component entry points.
#
# Two entry points:
#   - `.h3_primitive()` serves proof scripts and package tests, calling
#     the kernel directly without going through admission;
#   - `.h3_begin()` / `.h3_block()` are the production component
#     entry points; both stages share one entry. The first stage (option
#     `"assembly"`; `"auto"` meant the same before PR-D) connects only
#     P06/P07 to the kernel, with P08 onward still handled in R; the second
#     stage (option `"full"`) also connects P08–P16 through the same entry.
#     The default uses original R; the kernel is tried only when requested
#     explicitly.
#
# The build record is written by `src/install.libs.R` from the final artifact
# after copying and trimming. A missing record, a record that does not match
# the `.so`, an R identity outside the verified configurations, or a mismatch
# in the six floating-point control states or `matprod` all select original R
# before construction starts and leave the reason and counts in
# `.h3_status()`. The second stage additionally rechecks `matprod` before
# entering each block and after the kernel returns: the reading at the entry
# does not represent the configuration during block execution (final review
# R96-1); see `.h3_block()`.

.h3_proof_version <- "h3-family-model-proof-2"
.h3_proof_scope <- paste0(
  "P00,P06,P07,P08,P09,P10,P11,P12,P13,P14,P15,P16"
)

# This is the field order in the record. Installation writes it in this order;
# runtime reads by name. Extra or missing fields do not affect the verdict,
# which looks only at the items listed below.
.h3_record_fields <- c(
  "record_format", "proof_version", "proof_scope", "r_version", "r_svn_rev",
  "r_platform", "r_executable_sha256", "producer", "instruction_evidence",
  "kernel_sha256", "matprod"
)

# Persisted proof identifier, not a brand: see the note in
# `R/candidate_kernel.R`.
.h3_compile_fp_safe <- function() {
  tryCatch(
    isTRUE(.Call("h3_compile_fp_safe_cpp", PACKAGE = .pkg_name())),
    error = function(e) FALSE
  )
}

.h3_expected <- list(
  record_format = "aapa-h3-family-model-record-1",
  proof_version = .h3_proof_version,
  proof_scope = .h3_proof_scope
)

# `matprod` selects which routine `%*%` uses. The proof was made under the
# default value; if it changed at runtime (for example, someone set
# `options(matprod = "internal")`), P13's multiply-add is no longer the proven
# one, and the whole record is treated as not passing.
.h3_matprod <- function() {
  value <- getOption("matprod", "default")
  if (!is.character(value) || length(value) != 1L || is.na(value)) {
    return(NA_character_)
  }
  value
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

# For tests and proof scripts only: clear this session's admission record,
# counts, and warning de-duplication.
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

.h3_warn <- function(reasons) {
  reason <- paste(reasons, collapse = "; ")
  if (!nzchar(reason)) reason <- "the qualification conditions are not met"
  if (identical(.h3_state$warned, reason)) {
    return(invisible(NULL))
  }
  .h3_state$warned <- reason
  cli::cli_alert_warning(
    "The H3 family-model C++ kernel is not enabled; using the pure R path. Reason: {reason}"
  )
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Build record: written at install time, read back at runtime
# ---------------------------------------------------------------------------

.h3_record_path <- function(dll = .cand_kernel_dll_path()) {
  option <- getOption(.pkg_opt("h3_family_model_record"))
  if (!is.null(option)) {
    if (is.character(option) && length(option) == 1L &&
        !is.na(option) && nzchar(option)) {
      return(option)
    }
    # A record path was supplied explicitly but is not a usable path: treat it
    # as "cannot confirm" and do not quietly switch to the one written at
    # install time.
    return("")
  }
  if (length(dll) == 1L && !is.na(dll) && nzchar(dll)) {
    return(file.path(dirname(dll), "h3-family-model-record.dcf"))
  }
  ""
}

.h3_record <- function(path = .h3_record_path()) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  record <- tryCatch(read.dcf(path), error = function(e) NULL)
  if (is.null(record) || nrow(record) != 1L) return(NULL)
  as.list(record[1L, , drop = TRUE])
}

# Check whether the entry point is present in the artifact by symbol. This is
# for after-the-fact tracing only: P06/P07 are all double arithmetic and do
# not carry a "must show x87" requirement, so x87 is not judged here; only
# whether the symbol exists is recorded. It is read before trimming; after
# trimming it cannot be read, so record "unverified".
.h3_instr_evidence <- function(kernel_path) {
  if (!length(kernel_path) || is.na(kernel_path) || !nzchar(kernel_path) ||
      !file.exists(kernel_path)) {
    return("unverified")
  }
  out <- tryCatch(
    suppressWarnings(system2(
      "objdump",
      c("-d", "--disassemble=h3_family_model_cpp", shQuote(kernel_path)),
      stdout = TRUE,
      stderr = FALSE
    )),
    error = function(e) character()
  )
  if (!any(grepl("<h3_family_model_cpp>:", out, fixed = TRUE))) {
    return("unverified")
  }
  "symbol-present"
}

.h3_write_record <- function(path, kernel_path, instruction_evidence = NULL,
                                  producer = NULL) {
  identity <- .cand_kernel_r_identity()
  if (is.null(instruction_evidence)) {
    instruction_evidence <- .h3_instr_evidence(kernel_path)
  }
  if (is.null(producer)) producer <- .cand_kernel_producer(kernel_path)
  values <- c(
    record_format = .h3_expected$record_format,
    proof_version = .h3_expected$proof_version,
    proof_scope = .h3_expected$proof_scope,
    r_version = identity$version,
    r_svn_rev = identity$svn_rev,
    r_platform = identity$platform,
    r_executable_sha256 = identity$executable_sha256,
    producer = producer,
    instruction_evidence = instruction_evidence,
    kernel_sha256 = .cand_kernel_sha256(kernel_path),
    matprod = .h3_matprod()
  )
  values[is.na(values)] <- "NA"
  record <- as.data.frame(as.list(values[.h3_record_fields]),
                          stringsAsFactors = FALSE)
  write.dcf(record, file = path)
  invisible(values)
}

# ---------------------------------------------------------------------------
# Eligibility checks
# ---------------------------------------------------------------------------

# One item in the record: missing, not a single value, or NA all count as
# "this item is absent".
.h3_field <- function(record, name) {
  if (is.null(record)) return(NULL)
  value <- record[[name]]
  if (is.null(value) || length(value) != 1L || is.na(value)) return(NULL)
  value
}

# The four R identity items must match one verified configuration in the
# record item by item.
.h3_r_identity_ok <- function(record) {
  configs <- .cand_kernel_id_configs(.cand_kernel_r_identity())
  matches <- function(config) {
    identical(.h3_field(record, "r_version"), config$r_version) &&
      identical(.h3_field(record, "r_svn_rev"), config$r_svn_rev) &&
      identical(.h3_field(record, "r_platform"), config$r_platform) &&
      identical(
        .h3_field(record, "r_executable_sha256"),
        config$r_executable_sha256
      )
  }
  length(configs) > 0L && any(vapply(configs, matches, logical(1L)))
}

# Static part of the record: format, proof version and scope, the four R
# identity items, and the `.so` digest. Returns a list of reasons; empty means
# pass. `matprod` and the six floating-point readings are not here — they are
# read fresh on every build.
.h3_build <- function(record) {
  field <- function(name) .h3_field(record, name)
  why <- character(0)
  if (!identical(field("record_format"), .h3_expected$record_format)) {
    why <- c(why, "there is no H3 build record for this build or its format is unknown")
  }
  if (!identical(field("proof_version"), .h3_expected$proof_version) ||
      !identical(field("proof_scope"), .h3_expected$proof_scope)) {
    why <- c(
      why,
      "the proof version or scope in the record is not the one this code expects"
    )
  }
  # The record's `matprod` must be the value used for the proof (pre-registration
  # §6.1). The current runtime value is read fresh by `.h3_qualify()` each
  # time; this check blocks records that were already non-default at install
  # time.
  if (!identical(field("matprod"), "default")) {
    why <- c(
      why,
      "`matprod` is not the value the proof was taken under or is unknown"
    )
  }
  if (!.h3_r_identity_ok(record)) {
    why <- c(
      why,
      "this R build is not one of the verified configurations or is unknown"
    )
  }
  actual_sha <- .cand_kernel_sha256(.cand_kernel_dll_path())
  if (is.na(actual_sha) || !identical(field("kernel_sha256"), actual_sha)) {
    why <- c(
      why,
      "the H3 kernel digest does not match the loaded shared object or is unknown"
    )
  }
  why
}

# Whether the record applies is decided by this identity: record file + loaded
# `.so` + current R identity. If the identity is unchanged, the record is not
# re-read. Floating-point readings and `matprod` are not cached — the caller
# can change the rounding mode, x87 precision, or `matprod` between two builds,
# so they are read fresh on every entry (pre-registration §6.2).
.h3_identity <- function() {
  dll <- .cand_kernel_dll_path()
  record <- .cand_kernel_record_stat(.h3_record_path(dll), dll)
  dll_stat <- .cand_kernel_file_stat(dll)
  list(
    option = getOption(.pkg_opt("h3_family_model_record")),
    record = record$path,
    record_mtime = record$mtime,
    record_ctime = record$ctime,
    record_size = record$size,
    dll = dll,
    dll_mtime = dll_stat$mtime,
    dll_ctime = dll_stat$ctime,
    dll_size = dll_stat$size,
    r_identity = .cand_kernel_r_build_id()
  )
}

.h3_admission <- function() {
  identity <- .h3_identity()
  cached <- .h3_state$admission
  if (!is.null(cached) && identical(cached$identity, identity)) {
    return(cached)
  }
  entry <- list(
    identity = identity,
    static = .h3_build(.h3_record(identity$record))
  )
  .h3_state$admission <- entry
  entry
}

# Returns list(qualified, reasons, fp, matprod). `fp` and `matprod` are the
# values read for this entry: the verdict and the expected values passed to the
# C entry (or used for second-stage block-boundary rechecks) must come from the
# same readings, not from a separate read after the verdict.
.h3_qualify <- function(entry, fp) {
  why <- entry$static
  if (!.h3_compile_fp_safe()) {
    why <- c(why, "the package was compiled with relaxed floating-point settings; the native H3 kernel is disabled")
  }
  if (!.cand_kernel_fp_ok(fp)) {
    why <- c(why, "the runtime floating-point control state is not the verified configuration or is unknown")
  }
  matprod <- .h3_matprod()
  if (is.na(matprod) || !identical(matprod, "default")) {
    why <- c(why, "`matprod` is not the value the proof was taken under or is unknown")
  }
  list(
    qualified = length(why) == 0L,
    reasons = why,
    fp = .cand_kernel_fp_vector(fp),
    matprod = matprod
  )
}

# ---------------------------------------------------------------------------
# Choice at the start of construction
# ---------------------------------------------------------------------------

# Address ranges are derived from this model's own dimensions (pre-registration
# §6.3): `F*M*9`, `F*M`, and `A*M` are all computed in double precision — these
# values are exactly representable below 2^53, so they cannot overflow before
# the comparison.
.h3_range_ok <- function(n_family, n_marker, n_ref_sib) {
  xlen_max <- .cand_kernel_xlen_max()
  if (!is.finite(xlen_max)) return(FALSE)
  limit <- as.double(xlen_max)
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

.h3_static_stage <- function(backend, n_family, n_marker, n_ref_sib,
                                  cache_active = FALSE) {
  if (!.h3_backend_known(backend)) {
    return("the `sibswift.h3_family_model` option has an unknown value")
  }
  if (identical(backend, "r")) {
    return("")
  }
  # Both stages connect only the complete/partial ref_check builds (pre-registration
  # §1.2): other calls do not carry the reference check cache, and bypass to original R
  # here by construction, not by relying on the caller.
  if (!isTRUE(cache_active)) {
    return("the builder was called outside the reference check's cached build path")
  }
  if (!is.loaded("h3_family_model_cpp", PACKAGE = .pkg_name())) {
    return("the H3 family-model kernel is not loaded")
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
                           reuse_family = NULL, cache_active = FALSE,
                           transmission = NULL, allowed_grid = NULL) {
  .h3_count("builds")
  handle <- new.env(parent = emptyenv())
  handle$active <- FALSE
  handle$started <- FALSE
  handle$reason <- NULL
  handle$expected_fp <- NULL
  handle$expected_matprod <- NULL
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

  # A build that selected original R before starting is recorded as `r`; one
  # that selected the kernel and then dropped back mid-way is `fallback`.
  decline <- function(reason) {
    .h3_count("r")
    handle$reason <- reason
    if (!identical(reason, "")) {
      .h3_state$reasons <- unique(c(.h3_state$reasons, reason))
      .h3_warn(reason)
    }
    handle
  }

  backend <- getOption(.pkg_opt("h3_family_model"), "r")
  n_ref_sib <- if (is.null(ref_sib_table)) 0L else nrow(ref_sib_table)
  stage <- .h3_static_stage(
    backend, n_family, n_marker, n_ref_sib, cache_active = cache_active
  )
  if (!is.null(stage)) {
    return(decline(stage))
  }

  entry <- .h3_admission()
  verdict <- .h3_qualify(entry, .cand_kernel_fp_env())
  if (!isTRUE(verdict$qualified)) {
    return(decline(paste(verdict$reasons, collapse = "; ")))
  }

  handle$compute <- .h3_compute_mask(reuse_family, n_family)
  handle$expected_fp <- verdict$fp
  # Used for second-stage block-boundary rechecks: the `matprod` value at
  # admission must still equal the current value before each kernel entry and
  # after it returns (final review R96-1).
  handle$expected_matprod <- verdict$matprod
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

# The kernel declines at some cell (floating-point readings changed between the
# R read and C entry): that cell and all later cells are computed by the
# original R path, and earlier cells are unaffected. The whole build is
# recorded as `fallback`.
.h3_fall_back <- function(handle, reason) {
  if (isTRUE(handle$active)) {
    .h3_count("fallback")
    handle$active <- FALSE
    handle$reason <- reason
    .h3_state$reasons <- unique(c(.h3_state$reasons, reason))
    .h3_warn(reason)
  }
  invisible(handle)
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

# Second-stage eligibility boundary. `matprod` selects which BLAS routine `%*%`
# uses, but P13 in the kernel is a fixed `dgemv("T")`; the check at build start
# cannot replace this one — the option can still be changed after admission
# (final review R96-1). Read it again before entering the kernel and skip if it
# differs from the admitted value; read it again after the kernel returns and
# discard this block if it changed. Both cases use the existing R fallback and
# record the reason; a non-qualifying computation is not published as success.
# The first-stage kernel has no BLAS calls, and P13 is still computed in R under
# the current option, so those two rechecks are not set there.
.h3_block <- function(handle, marker, prior, emission, background,
                           ref_sib_log_probability, record_log_bf = NULL) {
  if (identical(handle$stage, 2L) &&
      !identical(.h3_matprod(), handle$expected_matprod)) {
    .h3_fall_back(
      handle,
      paste(
        "`matprod` changed after the H3 family-model build was qualified;",
        "the full block was not entered and the original R path was used"
      )
    )
    return(NULL)
  }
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
    base_has_evidence = handle$base_evidence,
    expected_fp = handle$expected_fp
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
  block <- .Call("h3_family_model_cpp", payload, PACKAGE = .pkg_name())
  if (identical(handle$stage, 2L) &&
      !identical(.h3_matprod(), handle$expected_matprod)) {
    .h3_fall_back(
      handle,
      paste(
        "`matprod` changed while the H3 family-model block was being computed;",
        "the block was discarded and the original R path was used"
      )
    )
    return(NULL)
  }
  block
}

# ---------------------------------------------------------------------------
# Proof entry point
# ---------------------------------------------------------------------------

# This layer serves only `benchmarks/h3_proof_primitives.R` and package tests;
# it performs argument checks and may raise errors without going through
# admission.
.h3_primitive <- function(op, payload) {
  if (!.h3_compile_fp_safe()) {
    .native_fp_abort("H3 primitive", "h3_primitive_cpp")
  }
  .Call("h3_primitive_cpp", as.integer(op), payload, PACKAGE = .pkg_name())
}
