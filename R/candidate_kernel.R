# ============================================================================
# Admission, build record, and reduction dispatch for the candidate-scoring
# C++ kernel
#
# The reduction in `.candidate_from_cache()` is only two lines: index
# `cache$contribution` and `cache$effective` with
# `m + M * (parent[m] - 1) + M * 16 * s` (m and s zero-based) into an M×S
# matrix, then sum each column. This file replaces only those two lines: when
# every eligibility check passes it calls the compiled kernel; otherwise it
# runs the same pure-R lines as before the change, word for word.
#
# Eligibility has two layers, both behavioral; neither inspects the build
# process:
#
#   1. Compile time: the macro checks at the top of `src/kernels.cpp`.
#      Compilers report switches that relax IEEE semantics as predefined
#      macros; a hit makes the kernel entry points return early and is
#      reported at run time, regardless of how the switch arrived. This layer
#      needs no makefile parsing and never prevents installation.
#   2. Runtime: the record matches this machine and this `.so`, the
#      floating-point environment readings are normal, and the probe battery
#      matches R's own `colSums` byte for byte. The probes go through the same
#      reduction entry point that scoring actually calls. If arithmetic
#      changed by means other than a macro, this layer catches it.
#
# Build information does not take part in admission: the record carries only
# the R identity, the R executable digest, and the `.so` digest, plus two
# tracing fields (the object file's self-reported compile options and
# instruction evidence). An unknown reading is always treated as "cannot
# confirm" and reported with a reason; there is no `if (NA)`. Build readings,
# accumulator format, and probe results live in one admission record, checked
# once against an identity made of the record file, the loaded `.so`, and the
# current R identity; runtime floating-point state is re-read on every entry.
#
# Known residual risk: a finite set of probes cannot prove equivalence
# everywhere. This is a deliberate trade-off — verifying behavior is simpler
# than tracing the provenance of every option and covers channels that
# provenance tracing cannot see; the cost is that a miscompilation the probes
# happen not to hit can still be admitted. "Miscompilation" here means a
# rewrite that the macros do not report and the runtime probes happen not to
# touch, such as a reassociation that only affects an untested path.
# ============================================================================

# Verified configurations: R build, R executable digest, accumulator format,
# and exponent range. The first comes from
# `20261022-candidate-kernel-proof/out/06-build-env.txt`; the second is
# R 4.5.3 on H100-ls, registered only after checking colSums accumulation
# order and special-value propagation there with the same proof scripts
# (01/02/07) and finding them byte-identical to the first.
# The record token is a persisted proof identifier, not a brand. Changing it
# would invalidate every installed record and require the proof gates to be
# re-run, so it keeps the historical spelling until a versioned format change.
.cand_kernel_expected <- list(
  record_format = "aapa-candidate-kernel-record-4",
  configurations = list(
    list(
      r_version = "4.5.2",
      r_svn_rev = "88974",
      r_platform = "x86_64-pc-linux-gnu",
      r_executable_sha256 =
        "75f1eead484c35f2cb5ef5d6ed76fdfb260ab2dd80854619aae21bcace02140e"
    ),
    list(
      r_version = "4.5.3",
      r_svn_rev = "89597",
      r_platform = "x86_64-pc-linux-gnu",
      r_executable_sha256 =
        "de149476c35f886694c6bf8c9150073b7d55d8ebd126785469c3c760cd385b4b"
    )
  ),
  sizeof = 16,
  mant_dig = 64,
  min_exp = -16381,
  max_exp = 16384
)

# Which verified configuration the current R identity matches. R version,
# svn revision, platform, and executable digest must all match item by item;
# use `identical()` rather than `==`, so any difference in length, type, or
# missingness falls through to "no match".
.cand_kernel_id_matches <- function(identity, config) {
  identical(identity$version, config$r_version) &&
    identical(identity$svn_rev, config$r_svn_rev) &&
    identical(identity$platform, config$r_platform) &&
    identical(identity$executable_sha256, config$r_executable_sha256)
}

# The list of matching configurations. Zero means this machine is not a
# verified configuration; one is the usual case.
.cand_kernel_id_configs <- function(
    identity = .cand_kernel_r_identity()) {
  Filter(
    function(config) .cand_kernel_id_matches(identity, config),
    .cand_kernel_expected$configurations
  )
}

.cand_kernel_state <- new.env(parent = emptyenv())

# Package-wide compile-time predicate: TRUE only when the numerical
# translation unit in `src/kernels.cpp` was compiled without relaxed
# floating-point settings. Candidate reduction, H3 and the FS fused kernels
# keep their own stricter build records and probes.
.sibswift_compile_fp_safe <- function() {
  tryCatch(
    isTRUE(.Call("sibswift_compile_fp_safe_cpp", PACKAGE = .pkg_name())),
    error = function(e) FALSE
  )
}

# A single reading must be a known numeric value. Unknown values (missing,
# non-numeric, length not 1) are always treated as "cannot confirm" and added
# to the reasons; there is no `if (NA)`.
.cand_kernel_known <- function(x) {
  length(x) == 1L && is.numeric(x) && !is.na(x)
}

.cand_kernel_same <- function(x, expected) {
  .cand_kernel_known(x) && x == expected
}

# ---------------------------------------------------------------------------
# Eligibility: every item must explicitly pass; any unknown item fails
# ---------------------------------------------------------------------------

# The three static items: build identity, accumulator format, and A/B probe
# results. All three depend only on the admission record itself, and whether
# the record still applies has already been decided once by the identity check
# in `.cand_kernel_admission()`; if the record is unchanged, these three
# conclusions cannot change. Re-running them on every reduction only
# recomputes the same booleans, so `.cand_kernel_admission()` computes
# them once when it builds the record.
#
# Runtime floating-point control state does **not** belong here: the caller
# can change the rounding mode, x87 precision control, or FTZ/DAZ between two
# calls, so `.cand_kernel_fp_env()` still reads them fresh every time.
.cand_kernel_static_check <- function(build, meta, aux) {
  list(
    build_ok = isTRUE(build$r_build_id_ok) && isTRUE(build$kernel_sha_ok),
    meta_ok = .cand_kernel_same(meta$sizeof, 16) &&
      .cand_kernel_same(meta$mant_dig, 64) &&
      .cand_kernel_same(meta$min_exp, -16381) &&
      .cand_kernel_same(meta$max_exp, 16384),
    ab_ok = isTRUE(aux$ab_match)
  )
}

.cand_kernel_qualify <- function(build, meta, fp, aux, static = NULL) {
  if (is.null(static)) {
    static <- .cand_kernel_static_check(build, meta, aux)
  }
  why <- character(0)

  if (!.sibswift_compile_fp_safe()) {
    why <- c(
      why,
      paste0(
        "the package was compiled with relaxed floating-point settings; ",
        "the native candidate kernel is disabled"
      )
    )
  }
  if (!static$build_ok) {
    why <- c(why, "build identity does not match the verified record or is unknown")
  }
  if (!static$meta_ok) {
    why <- c(why, "accumulator format or exponent range is not the verified configuration or is unknown")
  }
  if (!.cand_kernel_same(fp$flt_eval_method, 0)) {
    why <- c(why, "FLT_EVAL_METHOD is not 0 or is unknown")
  }
  if (!.cand_kernel_same(fp$fegetround, 0)) {
    why <- c(why, "rounding mode is not round-to-nearest-even or is unknown")
  }
  if (!(.cand_kernel_same(fp$ftz, 0) &&
        .cand_kernel_same(fp$daz, 0))) {
    why <- c(why, "FTZ/DAZ is enabled or unknown")
  }
  if (!.cand_kernel_same(fp$x87_precision, 3)) {
    why <- c(why, "x87 precision control is not a 64-bit mantissa or is unknown")
  }
  if (!.cand_kernel_same(fp$x87_rounding, 0)) {
    why <- c(why, "x87 rounding control is not round-to-nearest-even or is unknown")
  }
  if (!static$ab_ok) {
    why <- c(why, "the A/B auxiliary behaviour check does not pass or is unknown")
  }
  # Only the batch entry point asks this item: the old single-candidate entry
  # keeps its original eligibility, but it cannot stand in for the new entry's
  # own probe. Unknown and fail are indistinguishable here; neither admits.
  if (!is.null(aux$batch_ok) && !isTRUE(aux$batch_ok)) {
    why <- c(why, "the batch entry behaviour check does not pass or is unknown")
  }
  list(qualified = length(why) == 0L, reasons = why)
}

# The verified values of the six runtime floating-point control states. The
# per-candidate path judges them item by item above; the batch path also
# passes them to the C entry as "readings before the call", so the kernel can
# read them again after allocating its output and compare item by item; a
# passable vector is therefore needed. The two places must agree: the reason
# text in `.cand_kernel_qualify()` is written item by item above, and a
# test pins the two together with "change one item, get exactly one reason".
.cand_kernel_fp_expected <- list(
  flt_eval_method = 0,
  fegetround = 0,
  ftz = 0,
  daz = 0,
  x87_precision = 3,
  x87_rounding = 0
)

# All six must equal the verified values to pass. An unknown reading (missing,
# non-numeric, length not 1) falls back to "cannot confirm", consistent with
# `.cand_kernel_qualify()`.
.cand_kernel_fp_ok <- function(fp) {
  all(vapply(
    names(.cand_kernel_fp_expected),
    function(name) {
      .cand_kernel_same(fp[[name]], .cand_kernel_fp_expected[[name]])
    },
    logical(1L)
  ))
}

# Expected readings passed to the C entry, laid out as doubles in a fixed
# field order. Unknown readings are written as NA: when the C entry sees a
# missing value it returns NULL for "this batch is not admitted" rather than
# comparing against a guessed value.
.cand_kernel_fp_vector <- function(fp) {
  vapply(
    names(.cand_kernel_fp_expected),
    function(name) {
      value <- fp[[name]]
      if (.cand_kernel_known(value)) as.double(value) else NA_real_
    },
    numeric(1L)
  )
}

# ---------------------------------------------------------------------------
# Build record: written at install time, read back at runtime
# ---------------------------------------------------------------------------

.cand_kernel_sha256 <- function(path) {
  if (!length(path) || is.na(path) || !nzchar(path) || !file.exists(path)) {
    return(NA_character_)
  }
  out <- tryCatch(
    suppressWarnings(system2(
      "sha256sum",
      c("--", shQuote(path)),
      stdout = TRUE,
      stderr = FALSE
    )),
    error = function(e) character()
  )
  if (length(out) != 1L) return(NA_character_)
  token <- sub("[[:space:]].*$", "", out[[1L]])
  if (!grepl("^[0-9a-f]{64}$", token)) return(NA_character_)
  token
}

.cand_kernel_r_identity <- function() {
  executable <- file.path(R.home("bin"), "exec", "R")
  if (!file.exists(executable)) {
    executable <- file.path(R.home("bin"), "R")
  }
  list(
    version = paste(R.version$major, R.version$minor, sep = "."),
    svn_rev = as.character(R.version[["svn rev"]]),
    platform = R.version$platform,
    executable_sha256 = .cand_kernel_sha256(executable)
  )
}

# The current R identity is constant for this process, but its digest requires
# an external process (`sha256sum`), so it cannot be computed on every
# reduction. Compute once and remember; `reset()` clears it together with the
# admission record. This is an input to the identity, not an admission
# reading, and does not change within the process.
.cand_kernel_r_build_id <- function() {
  cached <- .cand_kernel_state$r_identity
  if (!is.null(cached)) return(cached)
  identity <- .cand_kernel_r_identity()
  .cand_kernel_state$r_identity <- identity
  identity
}

# The actual compile options recorded in the object file: GCC writes the
# options for this compilation into debug information (`DW_AT_producer`).
# This string says "what this object file was actually compiled with",
# independent of what make prints. It is written into the record for
# after-the-fact tracing only: admission is decided by the runtime probe
# battery and floating-point environment readings, and whatever is found here
# cannot change the verdict. Returns NA when `strings` cannot find the C++
# compilation unit line.
.cand_kernel_producer <- function(path) {
  if (!length(path) || is.na(path) || !nzchar(path) || !file.exists(path)) {
    return(NA_character_)
  }
  out <- tryCatch(
    suppressWarnings(system2(
      "strings",
      c("-a", shQuote(path)),
      stdout = TRUE,
      stderr = FALSE
    )),
    error = function(e) character()
  )
  lines <- grep("^GNU C\\+\\+", out, value = TRUE)
  if (!length(lines)) NA_character_ else paste(unique(lines), collapse = "\n")
}

# Instruction evidence for the reduction entry points by symbol: the x87
# 80-bit path is present, and the marker loop is not reduced with SIMD
# horizontal summation. Each entry point is checked separately — the shared
# reduction function is force-inlined, so both entry-point bodies should
# contain their own x87 operations; checking only one would miss an arithmetic
# change in the other. Written into the record for tracing only; records
# "unverified" when evidence cannot be obtained.
.cand_instr_symbols <- c(
  "candidate_reduce_cpp",
  "candidate_reduce_batch_cpp"
)

.cand_kernel_instr_ok <- function(kernel_path) {
  if (!length(kernel_path) || is.na(kernel_path) || !nzchar(kernel_path) ||
      !file.exists(kernel_path)) {
    return(FALSE)
  }
  all(vapply(
    .cand_instr_symbols,
    function(symbol) .cand_kernel_instr_one(kernel_path, symbol),
    logical(1L)
  ))
}

.cand_kernel_instr_one <- function(kernel_path, symbol) {
  out <- tryCatch(
    suppressWarnings(system2(
      "objdump",
      c("-d", paste0("--disassemble=", symbol), shQuote(kernel_path)),
      stdout = TRUE,
      stderr = FALSE
    )),
    error = function(e) character()
  )
  start <- grep(paste0("<", symbol, ">:"), out, fixed = TRUE)
  if (!length(start) || start[[1L]] >= length(out)) return(FALSE)
  body <- out[(start[[1L]] + 1L):length(out)]
  stop_at <- grep("^$|^[[:xdigit:]]+ <", body)
  if (length(stop_at)) {
    body <- body[seq_len(stop_at[[1L]] - 1L)]
  }
  # Any x87 load, store or arithmetic instruction is evidence of the 80-bit
  # path; every SSE/AVX form of a floating add, subtract, multiply, divide or
  # horizontal add -- scalar and packed, VEX and legacy -- is evidence that
  # the marker loop was vectorized instead.
  has_x87 <- any(grepl(
    "\\b(f(add|sub|mul|div|ld|stp|nst)[[:alnum:]]*)\\b",
    body, perl = TRUE
  ))
  has_simd <- any(grepl(
    paste0(
      "\\b(v?(add|sub|mul|div|hadd|hsub)(pd|ps|sd|ss)",
      "|vf(n)?m(add|sub)[[:alnum:]]*)\\b"
    ),
    body, perl = TRUE
  ))
  has_x87 && !has_simd
}

# The six fixed identity items of the record (record format, R version, svn
# revision, platform, R executable digest, `.so` digest), plus two build
# items kept only for tracing (`producer`, `instruction_evidence`). Admission
# compares only the first group; the last two are for after-the-fact review
# and do not take part in the verdict.
.cand_kernel_dcf_values <- function(expected, identity, producer,
                                         instruction_ok, kernel_sha) {
  values <- c(
    record_format = expected$record_format,
    r_version = identity$version,
    r_svn_rev = identity$svn_rev,
    r_platform = identity$platform,
    r_executable_sha256 = identity$executable_sha256,
    # Compile options reported by the object file itself. They come from the
    # artifact rather than make's printed text, so they record the options
    # actually used for this compilation.
    producer = producer,
    instruction_evidence = if (isTRUE(instruction_ok)) "x87" else "unverified",
    kernel_sha256 = kernel_sha
  )
  values[is.na(values)] <- "NA"
  values
}

.cand_kernel_write_record <- function(path, kernel_path,
                                           instruction_ok = NULL,
                                           producer = NULL) {
  expected <- .cand_kernel_expected
  identity <- .cand_kernel_r_identity()
  # Instruction evidence can be taken by the caller before trimming and
  # passed in: `strip` removes the symbol table, after which disassembling by
  # symbol cannot find the entry points and the evidence is unavailable.
  if (is.null(instruction_ok)) {
    instruction_ok <- .cand_kernel_instr_ok(kernel_path)
  }
  if (is.null(producer)) producer <- .cand_kernel_producer(kernel_path)
  kernel_sha <- .cand_kernel_sha256(kernel_path)
  values <- .cand_kernel_dcf_values(
    expected, identity, producer, instruction_ok, kernel_sha
  )
  record <- as.data.frame(as.list(values), stringsAsFactors = FALSE)
  write.dcf(record, file = path)
  invisible(values)
}

.cand_kernel_record_path <- function(dll = .cand_kernel_dll_path()) {
  option <- getOption(.pkg_opt("candidate_kernel_record"))
  if (!is.null(option)) {
    if (is.character(option) && length(option) == 1L &&
        !is.na(option) && nzchar(option)) {
      return(option)
    }
    # A record path was supplied explicitly but is not a usable path: treat it
    # as "cannot confirm" and do not quietly read the one written at install
    # time — otherwise the caller would think the kernel read the record it
    # specified.
    return("")
  }
  # The install hook writes the record into the `libs` directory containing
  # the `.so`, so the default location can be derived directly from the
  # already-resolved `.so` path. This path is recomputed each time and not
  # cached: a record that appears later or was just replaced will be seen on
  # the next reduction. `system.file()` costs about 0.4 ms per call, and the
  # admission check runs on every reduction, so using it for default
  # resolution would slow a whole ref_check run by tens of seconds.
  if (length(dll) == 1L && !is.na(dll) && nzchar(dll)) {
    return(file.path(dirname(dll), "candidate-kernel-record.dcf"))
  }
  # No `.so` is loaded (tests or unusual loading): fall back to a lookup
  # inside the package.
  .cand_kernel_pkg_record()
}

# The in-package record location does not change within a session, so its
# resolution is cached; the caller still puts the file's modification time
# and size into the admission key, so replacing the file forces a new verdict.
.cand_kernel_pkg_record <- function() {
  cached <- .cand_kernel_state$record_path
  if (!is.null(cached)) return(cached)
  installed <- tryCatch(
    system.file(
      "libs", "candidate-kernel-record.dcf",
      package = .pkg_name()
    ),
    error = function(e) ""
  )
  if (!nzchar(installed) || !file.exists(installed)) {
    package_root <- tryCatch(find.package(.pkg_name()), error = function(e) "")
    installed <- if (!nzchar(package_root)) {
      ""
    } else {
      hits <- Sys.glob(file.path(
        package_root, "libs", "*", "candidate-kernel-record.dcf"
      ))
      hits <- hits[file.exists(hits)]
      if (length(hits) == 1L) hits[[1L]] else ""
    }
  }
  .cand_kernel_state$record_path <- installed
  installed
}

.cand_kernel_record <- function(path = .cand_kernel_record_path()) {
  if (!nzchar(path) || !file.exists(path)) return(NULL)
  record <- tryCatch(read.dcf(path), error = function(e) NULL)
  if (is.null(record) || nrow(record) != 1L) return(NULL)
  as.list(record[1L, , drop = TRUE])
}

# Three file-state items: modification time, ctime, and size. One
# `file.info()` call gets all three, cheaper than separate `file.mtime()` and
# `file.size()` calls (measured locally at about 28 and 40 µs). Size can be
# fooled by fixed-width fields (the digest is always 64 hex characters), and
# `cp -p` or `touch -r` can restore the modification time; ctime changes with
# content and metadata on Linux and macOS and cannot be set directly by the
# caller, so this layer also detects replacement (on Windows this column is
# creation time, which also changes when the file is replaced). All three are
# NA when the file is absent.
.cand_kernel_file_stat <- function(path) {
  missing <- list(mtime = NA_real_, ctime = NA_real_, size = NA_real_)
  if (length(path) != 1L || is.na(path) || !nzchar(path)) return(missing)
  info <- tryCatch(
    suppressWarnings(file.info(path)),
    error = function(e) NULL
  )
  if (is.null(info) || nrow(info) != 1L) return(missing)
  list(
    mtime = as.numeric(info$mtime[[1L]]),
    ctime = as.numeric(info$ctime[[1L]]),
    size = as.numeric(info$size[[1L]])
  )
}

# Identity of the record file: make the path absolute, then take the three
# items above. Option values can stay exactly the same while the file is
# replaced, and a relative path can resolve to a different file depending on
# the working directory — looking only at the option string would carry the
# previous verdict over to the new file. A content digest would be more
# thorough, but this code runs on every reduction and reading the whole file
# each time is not worth it. Symbolic links are not resolved here: the three
# items already change when the file at the same path is replaced.
.cand_kernel_record_stat <- function(
    path = NULL, dll = .cand_kernel_dll_path()) {
  if (is.null(path)) path <- .cand_kernel_record_path(dll)
  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    return(list(
      path = "", mtime = NA_real_, ctime = NA_real_, size = NA_real_
    ))
  }
  full <- path.expand(path)
  # Relative paths are completed against the current working directory. `~`
  # has already been expanded by `path.expand()`; Windows drive-letter and
  # leading-backslash forms are also treated as absolute. Only string checks
  # are done here; no regular expression parses the path.
  first <- substr(full, 1L, 1L)
  absolute <- first == "/" || grepl("^[A-Za-z]:", full) ||
    (.Platform$OS.type == "windows" && first == "\\")
  if (!absolute) full <- file.path(getwd(), full)
  # All three are NA when the file is absent; when the file appears, they move
  # from NA to real values and the identity changes with them.
  info <- .cand_kernel_file_stat(full)
  list(
    path = full,
    mtime = info$mtime,
    ctime = info$ctime,
    size = info$size
  )
}

.cand_kernel_dll_path <- function() {
  dll <- getLoadedDLLs()[[.pkg_name()]]
  if (is.null(dll)) return(NA_character_)
  path <- dll[["path"]]
  if (!length(path) || is.na(path)) NA_character_ else path
}

# Two immutable pieces of build identity: whether this machine is among the
# verified configurations, and whether the record digest matches the `.so`
# loaded this time. If either cannot be read or does not match, return FALSE
# and add to the eligibility reasons. Build information in the record (the
# object file's self-reported compile options and instruction evidence) is for
# tracing only and does not take part in this verdict.
.cand_kernel_build <- function(record = .cand_kernel_record()) {
  expected <- .cand_kernel_expected
  identity <- .cand_kernel_r_identity()
  actual_sha <- .cand_kernel_sha256(.cand_kernel_dll_path())
  field <- function(name) {
    if (is.null(record)) return(NULL)
    value <- record[[name]]
    if (is.null(value) || length(value) != 1L || is.na(value)) {
      return(NULL)
    }
    value
  }
  configs <- .cand_kernel_id_configs(identity)
  # The five items in the record must match "the configuration this machine
  # matches" item by item. First filter candidate configurations by the
  # current identity, then compare the record, so a record from another
  # verified machine cannot be reused here.
  record_matches <- function(config) {
    all(vapply(
      c(
        "r_version", "r_svn_rev", "r_platform",
        "r_executable_sha256"
      ),
      function(name) identical(field(name), config[[name]]),
      logical(1L)
    ))
  }
  record_ok <- identical(field("record_format"), expected$record_format)
  r_build_id_ok <- record_ok && length(configs) > 0L &&
    any(vapply(configs, record_matches, logical(1L)))
  kernel_sha_ok <- record_ok && !is.na(actual_sha) &&
    identical(field("kernel_sha256"), actual_sha)
  list(
    r_build_id_ok = r_build_id_ok,
    kernel_sha_ok = kernel_sha_ok
  )
}

# ---------------------------------------------------------------------------
# Runtime readings
# ---------------------------------------------------------------------------

# A reading vector with the wrong length or type, or a failed call, counts as
# "cannot confirm": the whole set of fields becomes NA, eligibility reports
# the reason, and the code stays on pure R rather than raising an error here.
.cand_kernel_read <- function(name, fields) {
  values <- tryCatch(
    {
      raw <- switch(
        name,
        candidate_ld_meta_cpp = .Call(
          "candidate_ld_meta_cpp",
          PACKAGE = .pkg_name()
        ),
        candidate_fp_env_cpp = .Call(
          "candidate_fp_env_cpp",
          PACKAGE = .pkg_name()
        ),
        stop("unknown candidate-kernel probe")
      )
      if (!is.numeric(raw) || length(raw) != length(fields)) {
        stop("unexpected reading length")
      }
      as.double(raw)
    },
    error = function(e) NULL
  )
  if (is.null(values)) values <- rep(NA_real_, length(fields))
  stats::setNames(as.list(values), fields)
}

# Accumulator format and exponent range. The admission record stores the same
# readings; the address-range check also needs them outside admission, so they
# are read directly here with no second cache — one more cache is one more
# place to go stale.
.cand_kernel_meta <- function() {
  .cand_kernel_read(
    "candidate_ld_meta_cpp",
    c("sizeof", "mant_dig", "max_exp", "min_exp", "xlen_max")
  )
}

# The address-range check only uses `xlen_max`. It depends only on this
# machine's R build, not on the record file or the `.so`, and does not take
# part in admission. The admission record stores the same reading and the
# range check takes that copy; only when the record has not been built yet is
# it read directly. When the identity changes the whole record is recomputed
# at the next admission, and this value does not change on the same machine
# anyway.
.cand_kernel_xlen_max <- function() {
  entry <- .cand_kernel_state$admission
  if (!is.null(entry)) return(as.double(entry$meta$xlen_max))
  value <- tryCatch(
    .Call("candidate_ld_meta_cpp", PACKAGE = .pkg_name())[[5L]],
    error = function(e) NA_real_
  )
  as.double(value)
}

# Runtime floating-point control state is not cached: the caller can change
# the rounding mode, x87 precision control, or FTZ/DAZ between two calls.
.cand_kernel_fp_env <- function() {
  .cand_kernel_read(
    "candidate_fp_env_cpp",
    c(
      "flt_eval_method", "fegetround", "ftz", "daz",
      "x87_precision", "x87_rounding"
    )
  )
}

# The probes go through the reduction that scoring actually calls rather than
# a separate equivalent: otherwise drift inside the index loop would be
# invisible. Each case separates one property of the verified arithmetic from
# a plausible wrong implementation — double-precision accumulation, reordered
# summation, an unsaturating exponent range, and reversed operand order for
# NaN (the same source built at `-O0` does not apply the pragma above, which
# is exactly this order).
#
# Two `DBL_MAX` cases target the exponent range specifically: an intermediate
# sum exceeds the double upper bound and is then cancelled back into range.
# A long-double accumulator gives `DBL_MAX` and 0; a double accumulator gives
# `Inf`, distinguishable byte for byte. The last group targets subnormal
# output: the exact long-double result `2^-1074` is still subnormal when
# returned as double, and a result flushed to zero cannot produce it.
# Probe value set: the runtime battery and package tests share this one. If
# each kept its own copy, tightening or loosening the battery would leave the
# tests green while no longer testing the inputs the runtime actually runs.
.cand_kernel_probe_values <- function() {
  list(
    c(1, 2^-53, 2^-53),
    c(2^64, 1, -2^64),
    c(.Machine$double.xmax, .Machine$double.xmax,
      -.Machine$double.xmax),
    c(.Machine$double.xmax, .Machine$double.xmax,
      -.Machine$double.xmax, -.Machine$double.xmax),
    c(NA_real_, NaN, 1),
    c(NaN, NA_real_, 1),
    c(2^-1074, 2^-1074, -2^-1073),
    c(2^-1074, 2^-1074, -2^-1074)
  )
}

# The two entry points each have a probe battery and share the reference
# arithmetic here. The old entry's eight value probes and layout probes depend
# only on the loaded kernel itself; the new entry's probes also pass the
# floating-point readings from this pass to the C entry as expected values,
# and cannot run at all when those readings are unknown. Their results
# therefore cannot be merged into one boolean: merged, a single unknown
# reading would record "the new entry's probes did not run" as "pass"
# (PR #93 final review R93-1). The old entry's battery runs once when the
# admission record is built; the new entry's battery runs on the first batch
# entry with verifiable readings, see `.cand_batch_evidence()`.
.cand_kernel_probes <- function() {
  bytes <- function(x) writeBin(as.double(x), raw(), size = 8)
  # Pure-R reference: the same index construction and two-line `colSums` as
  # the fallback path, word for word.
  reference <- function(contribution, effective, parent, n_state) {
    n_marker <- dim(contribution)[[1L]]
    gather_index <- rep(
      seq_len(n_marker) + n_marker * (parent - 1L), times = n_state
    ) + rep(n_marker * 16L * (seq_len(n_state) - 1L), each = n_marker)
    list(
      loglik = colSums(matrix(
        contribution[gather_index],
        nrow = n_marker,
        ncol = n_state
      )),
      effective = as.integer(colSums(matrix(
        effective[gather_index],
        nrow = n_marker,
        ncol = n_state
      )))
    )
  }
  matches <- function(kernel, want) {
    !is.null(kernel) &&
      identical(bytes(kernel$loglik), bytes(want$loglik)) &&
      identical(as.integer(kernel$effective), want$effective)
  }
  # Value probes: each case checks only the one-dimensional accumulation along
  # markers (parent position all 1, one state).
  probe <- function(values) {
    n_marker <- length(values)
    contribution <- array(0, dim = c(n_marker, 16L, 1L))
    contribution[, 1L, 1L] <- values
    effective <- array(TRUE, dim = c(n_marker, 16L, 1L))
    parent <- rep(1L, n_marker)
    kernel <- tryCatch(
      .Call(
        "candidate_reduce_cpp",
        contribution, effective, parent, 1L,
        PACKAGE = .pkg_name()
      ),
      error = function(e) NULL
    )
    matches(kernel, reference(contribution, effective, parent, 1L))
  }
  # Layout probes: the index formula also has a parent-position term and a
  # state-block term, so a non-trivial layout goes through the same entry
  # point: parent positions 1/4/2/16, three state blocks, one column of the
  # second state set to NA, another column of the first state set to FALSE
  # (the kernel counts only TRUE as observed; FALSE must be skipped).
  layout_arrays <- function() {
    n_marker <- 4L
    n_state <- 3L
    contribution <- array(
      seq_len(n_marker * 16L * n_state) / 7,
      dim = c(n_marker, 16L, n_state)
    )
    effective <- array(TRUE, dim = c(n_marker, 16L, n_state))
    effective[2L, 4L, 2L] <- NA
    effective[3L, 2L, 1L] <- FALSE
    list(
      contribution = contribution,
      effective = effective,
      n_state = n_state
    )
  }
  layout_probe <- function() {
    arrays <- layout_arrays()
    parent <- c(1L, 4L, 2L, 16L)
    kernel <- tryCatch(
      .Call(
        "candidate_reduce_cpp",
        arrays$contribution, arrays$effective, parent, arrays$n_state,
        PACKAGE = .pkg_name()
      ),
      error = function(e) NULL
    )
    matches(
      kernel,
      reference(
        arrays$contribution, arrays$effective, parent, arrays$n_state
      )
    )
  }
  # The batch entry runs the same value probes once each; the layout probes
  # expand to three candidates to cover the candidate axis: different parent
  # positions, one of them an all-missing candidate (parent code all 4).
  layout_parents <- function() {
    list(c(1L, 4L, 2L, 16L), c(16L, 1L, 4L, 2L), rep(4L, 4L))
  }
  batch_probe <- function(values, fp) {
    n_marker <- length(values)
    contribution <- array(0, dim = c(n_marker, 16L, 1L))
    contribution[, 1L, 1L] <- values
    effective <- array(TRUE, dim = c(n_marker, 16L, 1L))
    parent <- rep(1L, n_marker)
    kernel <- tryCatch(
      .Call(
        "candidate_reduce_batch_cpp",
        contribution, effective, list(parent), 1L, fp,
        PACKAGE = .pkg_name()
      ),
      error = function(e) NULL
    )
    matches(kernel, reference(contribution, effective, parent, 1L))
  }
  batch_layout_probe <- function(fp) {
    arrays <- layout_arrays()
    parents <- layout_parents()
    kernel <- tryCatch(
      .Call(
        "candidate_reduce_batch_cpp",
        arrays$contribution, arrays$effective, parents, arrays$n_state, fp,
        PACKAGE = .pkg_name()
      ),
      error = function(e) NULL
    )
    if (is.null(kernel)) return(FALSE)
    if (!identical(dim(kernel$loglik), c(length(parents), arrays$n_state))) {
      return(FALSE)
    }
    all(vapply(seq_along(parents), function(index) {
      want <- reference(
        arrays$contribution, arrays$effective, parents[[index]],
        arrays$n_state
      )
      identical(bytes(kernel$loglik[index, ]), bytes(want$loglik)) &&
        identical(as.integer(kernel$effective[index, ]), want$effective)
    }, logical(1L)))
  }
  list(
    legacy = function() {
      all(vapply(
        .cand_kernel_probe_values(),
        probe, logical(1L)
      )) && layout_probe()
    },
    batch = function(fp_vector) {
      all(vapply(
        .cand_kernel_probe_values(),
        batch_probe, logical(1L), fp = fp_vector
      )) && batch_layout_probe(fp_vector)
    }
  )
}

.cand_kernel_ab_match <- function() {
  .cand_kernel_probes()$legacy()
}

# The new entry's probes: only `TRUE` counts. An unknown reading returns NA
# ("unverified"), and the caller treats it like FALSE — not admitted, never as
# a pass. Expected readings come from **this pass's** floating-point readings,
# not from verified constants: with constants, a caller who temporarily
# changes a control word and changes it back would make the probes fail, and
# the failure would stay keyed by identity in the admission record forever.
# The readings under which the probes ran are recorded too; if readings change,
# the probes are genuinely re-run.
.cand_kernel_batch_match <- function(fp_vector) {
  if (anyNA(fp_vector)) return(NA)
  .cand_kernel_probes()$batch(fp_vector)
}

.cand_kernel_warn <- function(reasons) {
  reason <- paste(reasons, collapse = "; ")
  if (!nzchar(reason)) reason <- "the qualification conditions are not met"
  if (identical(.cand_kernel_state$warned, reason)) {
    return(invisible(NULL))
  }
  .cand_kernel_state$warned <- reason
  cli::cli_alert_warning(
    "The candidate scoring C++ kernel is not enabled; using the pure R path. Reason: {reason}"
  )
  invisible(NULL)
}

# ---------------------------------------------------------------------------
# Admission and reduction dispatch
# ---------------------------------------------------------------------------

# Admission identity. Record file, actually loaded `.so`, and current R
# identity are combined: the record side does not record only option values,
# because a file at the same path can be replaced and a relative path can
# resolve to a different file depending on the working directory; the `.so`
# side does not look only at path and modification time, because `cp -p` can
# restore the modification time while ctime and size still change. If any item
# changes, the whole admission record is invalidated. This is the single place
# that decides whether the cached verdict is still valid.
.cand_kernel_identity <- function() {
  dll <- .cand_kernel_dll_path()
  record <- .cand_kernel_record_stat(dll = dll)
  dll_stat <- .cand_kernel_file_stat(dll)
  list(
    option = getOption(.pkg_opt("candidate_kernel_record")),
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

# Admission has exactly one cached record: build readings, accumulator format,
# and probe results all live in it and are checked once against the identity
# above. Same identity reuses the whole record; a different one recomputes it
# entirely. There is no per-field invalidation path, so there is no "the `.so`
# changed but one item was missed" class of bug.
#
# When build readings do not match, probes are not run: the result is already
# unusable, probes cannot change the verdict, and they would cost hundreds of
# microseconds on every reduction — on a machine that fails (for example, a
# different R version), this would make the pure-R path nearly twice as slow.
# Probe results stay in this record with the build readings and accumulator
# format and are recomputed together when the identity next changes.
.cand_kernel_admission <- function() {
  identity <- .cand_kernel_identity()
  cached <- .cand_kernel_state$admission
  if (!is.null(cached) && identical(cached$identity, identity)) {
    return(cached)
  }
  build <- .cand_kernel_build(
    .cand_kernel_record(identity$record)
  )
  build_ok <- isTRUE(build$r_build_id_ok) && isTRUE(build$kernel_sha_ok)
  entry <- list(
    identity = identity,
    build = build,
    meta = .cand_kernel_meta(),
    ab_match = if (build_ok) .cand_kernel_ab_match() else NA,
    # The new entry's evidence is recorded separately from the old entry's:
    # `fp` is the set of readings when the probes ran, and `ok` is
    # `TRUE`/`FALSE`/`NA` (unverified). The record starts as "unverified" —
    # the probes do not actually run until the first batch entry with
    # verifiable floating-point readings, so one unknown reading cannot mark a
    # battery that never ran as a pass.
    batch = if (build_ok) list(fp = NULL, ok = NA) else NULL
  )
  # Static verdict and record live and die together: same identity means no
  # recomputation; a changed identity rebuilds the whole record.
  entry$static <- .cand_kernel_static_check(
    build = entry$build,
    meta = entry$meta,
    aux = list(ab_match = entry$ab_match)
  )
  .cand_kernel_state$admission <- entry
  entry
}

# The new entry's evidence: whether the probes ran, under which readings, and
# with what result. The probes run only when all six current readings are
# available and equal the verified values — when a reading is unknown or
# wrong, the batch is not admitted anyway, and running the probes would only
# record "the reading is wrong" as "the kernel behaves wrongly". Once readings
# recover, a set that differs from the one in the record causes a genuine
# re-run; an unknown is not cached as a permanent result.
#
# Evidence stays inside the same admission record (`entry$batch`); no
# separate time-expiring pass cache is built. Invalidation of the record is
# still decided solely by the identity above, and the reading axis is decided
# by `fp`.
.cand_batch_evidence <- function(entry, fp) {
  if (is.null(entry$batch)) return(entry)
  if (!.cand_kernel_fp_ok(fp)) return(entry)
  vector <- .cand_kernel_fp_vector(fp)
  batch <- entry$batch
  if (!is.null(batch) && identical(batch$fp, vector) && !is.na(batch$ok)) {
    return(entry)
  }
  entry$batch <- list(
    fp = vector,
    ok = .cand_kernel_batch_match(vector)
  )
  .cand_kernel_state$admission <- entry
  entry
}

# Admit once and return the evidence this verdict was based on: record
# identity, backend, and floating-point readings all come from the same
# snapshot. The batch entry publishes from this snapshot — taking another
# identity from global state after the verdict is true would pair a different
# record (even one already rejected) with this old boolean (PR #93 final
# review R93-2).
.cand_kernel_admit <- function(batch = FALSE) {
  backend <- getOption(.pkg_opt("candidate_kernel"), "auto")
  if (identical(backend, "R")) {
    .cand_kernel_state$qualified <- FALSE
    return(NULL)
  }
  if (!identical(backend, "auto")) {
    .cand_kernel_state$qualified <- FALSE
    .cand_kernel_warn(
      "the `sibswift.candidate_kernel` option has an unknown value"
    )
    return(NULL)
  }
  # Build readings, accumulator format, and the old entry's probe results come
  # from the same admission record; whether the record still applies is
  # decided by the identity made of the record file, the loaded `.so`, and the
  # current R identity. Runtime floating-point state is not in this record and
  # is re-read on every entry; the batch entry additionally requires the new
  # entry's evidence.
  entry <- .cand_kernel_admission()
  fp <- .cand_kernel_fp_env()
  aux <- list(ab_match = entry$ab_match)
  if (isTRUE(batch)) {
    entry <- .cand_batch_evidence(entry, fp)
    aux$batch_ok <- if (is.null(entry$batch)) FALSE else entry$batch$ok
  }
  verdict <- .cand_kernel_qualify(
    build = entry$build,
    meta = entry$meta,
    fp = fp,
    aux = aux,
    static = entry$static
  )
  .cand_kernel_state$qualified <- isTRUE(verdict$qualified)
  if (!isTRUE(verdict$qualified)) {
    .cand_kernel_warn(verdict$reasons)
    return(NULL)
  }
  list(
    identity = entry$identity,
    backend = backend,
    fp_expected = .cand_kernel_fp_vector(fp)
  )
}

.cand_kernel_available <- function() {
  !is.null(.cand_kernel_admit())
}

# Admission evidence for the batch entry. The verdict uses the same checks as
# `.cand_kernel_available()`, plus the new entry's probes; on success it
# returns the same snapshot.
.cand_kernel_batch_admit <- function() {
  .cand_kernel_admit(batch = TRUE)
}

# Address ranges: 16M and 16MS must both fit within
# min(integer.max, R_XLEN_T_MAX). Outside that range, use the original pure-R
# index expression unchanged, preserving its integer-overflow warning and
# result. A single numeric value that is a non-negative integer no greater
# than integer.max.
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
  xlen_max <- .cand_kernel_xlen_max()
  if (length(xlen_max) != 1L || !is.finite(xlen_max) || xlen_max < 1) {
    return(FALSE)
  }
  limit <- min(.Machine$integer.max, xlen_max)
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
# Address range and admission are still judged every time; if any item fails,
# control returns to the full path, which runs the R-layer checks again.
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

.cand_batch_cpp <- function(contribution, effective, parents,
                                 n_state, fp_expected) {
  .Call(
    "candidate_reduce_batch_cpp",
    contribution,
    effective,
    parents,
    as.integer(n_state),
    as.double(fp_expected),
    PACKAGE = .pkg_name()
  )
}

# Request shape and address ranges: options, three-dimensional shape, number
# of candidates, batch width, the inputs themselves, and the K1 range. This
# section completes before any admission and does not touch the admission
# record.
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

# Pre-publication recheck: if any option or identity item changed between the
# kernel finishing and the result being returned, discard the whole batch; the
# two output axes must also be exactly the candidate count and state count.
# Comparison is against the snapshot left by admission (`admitted`), not a
# record freshly taken from global state — a re-entrant query could have just
# replaced the record.
.cand_batch_publish_ok <- function(out, n_batch, n_state, admitted) {
  if (is.null(out) || !is.list(out)) return(FALSE)
  if (!identical(
    getOption(.pkg_opt("candidate_kernel"), "auto"), admitted$backend
  )) {
    return(FALSE)
  }
  if (!identical(.cand_kernel_identity(), admitted$identity)) {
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

# One kernel call per batch of candidates. This is the only batch entry, and
# admission is decided only here: every call goes through
# `.cand_kernel_batch_admit()` again (which recomputes identity, rebuilds
# the whole admission record when needed, reads floating-point state fresh,
# and checks the new entry's probes) and, on success, returns the identity it
# verified along with the verdict. Later calls and the pre-publication recheck
# use this snapshot and do not take another identity from global state.
# Returning NULL only means "this batch did not use the kernel"; the caller
# falls back to per-candidate calls in the original order, and that path runs
# its own admission again. There is no retry here.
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
    n_state = n_state,
    fp_expected = admitted$fp_expected
  )
  if (!.cand_batch_publish_ok(
    out, n_batch, n_state, admitted
  )) {
    return(NULL)
  }
  .cand_batch_count(n_batch)
  out
}

# For tests and status recording only: clear the immutable readings cached for
# this session.
.cand_kernel_reset <- function() {
  rm(
    list = ls(.cand_kernel_state, all.names = TRUE),
    envir = .cand_kernel_state
  )
  invisible(NULL)
}

# Diagnostic readings answer only what has happened so far and do not run
# admission again: a status query should not emit warnings or change counts.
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
