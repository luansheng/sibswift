# ============================================================================
# test-candidate-kernel.R -- the compiled candidate-scoring reduction
#
# The kernel guarantees:
#   * `loglik`: the raw bytes of the double vector, marker order preserved,
#     each column starting at +0 and converted to double once at column end.
#   * `effective`: only the integer outlet `as.integer()` is guaranteed. The
#     intermediate double differs in the quiet bit on NA columns
#     (`a20700000000f87f` against `a20700000000f07f`); the tests below record
#     that difference and never normalize it away.
#
# The kernel is enabled only on a verified local configuration, and admission
# is decided from the built product: the record identifies the R build and the
# loaded shared object, the floating-point environment is read at run time,
# and a probe battery is compared byte for byte with R's own `colSums`. The
# tests that need the kernel write a build record for the DLL this session
# loaded, then ask the package's own admission function. They skip where that
# admission fails (another R build or platform): the pure R path is the
# contract there, and the qualification tests below still run.
# ============================================================================

# The package's internal helpers carry the leading dot; the tests below name
# them without it. Anything missing is an error, not a skip: a comparison
# against a function that does not exist would otherwise pass unnoticed.
.cand_kernel_call <- function(name) {
  dotted <- paste0(".", name)
  namespace <- asNamespace(test_pkg_name()) # nolint: object_usage_linter. # helper fn
  if (!exists(dotted, envir = namespace, inherits = FALSE)) {
    stop("The package namespace has no `", dotted, "`.")
  }
  get(dotted, envir = namespace, inherits = FALSE)
}

# Registered native symbols are `NativeSymbolInfo` lists, not functions;
# `.Call()` by name is how they are invoked.
.cand_kernel_native <- function(name) {
  function(...) .Call(name, ..., PACKAGE = test_pkg_name()) # nolint: object_usage_linter. # helper fn
}

.cand_kernel_bytes <- function(x) {
  writeBin(as.double(x), raw(), size = 8)
}

.cand_kernel_hex <- function(x) {
  vapply(x, function(value) {
    paste(sprintf("%02x", as.integer(
      writeBin(as.double(value), raw(), size = 8)
    )), collapse = "")
  }, character(1), USE.NAMES = FALSE)
}

# The reduction as it was written before the kernel: same index construction,
# same two `colSums()` calls.
.cand_kernel_r_reduce <- function(contribution, effective, parent_index,
                                  n_state) {
  n_marker <- dim(contribution)[[1L]]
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

.cand_kernel_reset <- function() {
  .cand_kernel_call("cand_kernel_reset")()
}

.cand_kernel_available_now <- function() {
  isTRUE(.cand_kernel_call("cand_kernel_available")())
}

# Whether this session is running the configuration the numerical proof pinned:
# the R build and executable, and the accumulator's width and exponent range.
# This is a property of the machine, and it is asked without reading any build
# record -- the record is a property of the build, and the two are kept apart
# below. The compiler is not part of it: admission is decided from what the
# built product does, so a machine the proof covered stays covered whichever
# compiler produced the working tree's object.
.cand_kernel_host_verified <- function() {
  expected <- .cand_kernel_call("cand_kernel_expected")
  identity <- .cand_kernel_call("cand_kernel_r_identity")()
  meta <- .cand_kernel_call("cand_kernel_meta")()
  same <- function(actual, want) {
    length(actual) == 1L && !is.na(actual) && identical(actual, want)
  }
  configs <- .cand_kernel_call("cand_kernel_id_configs")(identity)
  length(configs) > 0L &&
    same(meta$sizeof, expected$sizeof) &&
    same(meta$mant_dig, expected$mant_dig) &&
    same(meta$min_exp, expected$min_exp) &&
    same(meta$max_exp, expected$max_exp)
}

# Skip on a machine the proof never covered; on the pinned machine, demand that
# admission pass. The distinction matters: with one combined check, a regression
# in the admission logic on the verified machine would skip the kernel tests
# instead of failing them, and the run would stay green while the compiled path
# was no longer used.
.cand_kernel_require <- function() {
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "this machine is not the verified build configuration"
  )
  testthat::expect_true(
    .cand_kernel_available_now(),
    info = "the verified configuration must admit the candidate kernel"
  )
}

.cand_kernel_cpp_calls <- function() {
  calls <- .cand_kernel_call("cand_kernel_status")()$cpp_calls
  if (is.null(calls)) 0L else as.integer(calls)
}

# The source tree this test is running from. Under `test_local()` that is the
# package root; `R CMD check` runs the tests from `sibswift.Rcheck/tests`, whose
# copy of the source sits under `00_pkg_src/`. An installed package without
# sources has neither. Only the real-install tests need it: they build a
# stand-in package from the working tree's `src/`.
.cand_kernel_source_dir <- function() {
  candidates <- c(
    Sys.getenv("AAPA_SOURCE_DIR", unset = ""),
    testthat::test_path("..", ".."),
    testthat::test_path("..", "..", "00_pkg_src", test_pkg_name()) # nolint: object_usage_linter. # helper fn
  )
  for (path in candidates) {
    if (!nzchar(path)) next
    if (file.exists(file.path(path, "R", "candidate_kernel.R")) &&
        file.exists(file.path(path, "src", "kernels.cpp"))) {
      return(normalizePath(path))
    }
  }
  NA_character_
}

# The record writer shells out to these three. Missing any of them is an
# environment problem, not a package defect, so the affected tests skip.
.cand_kernel_skip_tools <- function() {
  missing <- c("sha256sum", "objdump", "strings")
  missing <- missing[!nzchar(Sys.which(missing))]
  testthat::skip_if(
    length(missing) > 0L,
    paste("not available:", paste(missing, collapse = ", "))
  )
}

# One record for the DLL this session actually loaded, written exactly as the
# install hook writes it. Cached by DLL path; the record is immutable.
.cand_kernel_test_record <- local({
  cached <- NULL
  function() {
    .cand_kernel_skip_tools()
    dll <- .cand_kernel_call("cand_kernel_dll_path")()
    if (!is.null(cached) && identical(cached$dll, dll) &&
        file.exists(cached$path)) {
      return(cached$path)
    }
    path <- tempfile(fileext = ".dcf")
    write_record <- .cand_kernel_call("cand_kernel_write_record")
    # The record carries the build's own traceability fields (the object's
    # reported options and the instruction evidence), plus the digest of the
    # DLL this session loaded. Nothing here reads make or the source tree.
    write_record(path, dll)
    cached <<- list(dll = dll, path = path)
    path
  }
})

# Puts the record option and the backend option in the calling test frame.
.cand_kernel_local_record <- function(env = parent.frame()) {
  path <- .cand_kernel_test_record()
  withr::local_options(
    list(
      sibswift.candidate_kernel_record = path,
      sibswift.candidate_kernel = "auto"
    ),
    .local_envir = env
  )
  path
}

# Three layers for `loglik`, the documented outlet for `effective`:
# structure, exact `identical()` (edition 3 compares doubles without
# tolerance), then the raw bytes. `effective` is only pinned at its integer
# outlet, so its bytes are compared to report the documented quiet-bit
# difference rather than to require sameness.
.cand_kernel_check_reduction <- function(old, new, info = NULL) {
  testthat::expect_named(new, c("loglik", "effective"), info = info)
  testthat::expect_type(new$loglik, "double")
  testthat::expect_type(new$effective, "double")
  testthat::expect_length(new$loglik, length(old$loglik))
  testthat::expect_length(new$effective, length(old$effective))
  testthat::expect_identical(new$loglik, old$loglik, info = info)
  testthat::expect_identical(
    .cand_kernel_bytes(new$loglik), .cand_kernel_bytes(old$loglik),
    info = info
  )
  hex_old <- .cand_kernel_hex(old$effective)
  hex_new <- .cand_kernel_hex(new$effective)
  differ <- hex_old != hex_new
  if (any(differ)) {
    # Report section 9: the only allowed intermediate difference is the quiet
    # bit on an NA column. Not normalized, not folded away.
    testthat::expect_setequal(unique(hex_old[differ]), "a20700000000f87f")
    testthat::expect_setequal(unique(hex_new[differ]), "a20700000000f07f")
    testthat::expect_true(all(is.na(old$effective[differ])), info = info)
    testthat::expect_true(all(is.na(new$effective[differ])), info = info)
  }
  testthat::expect_identical(
    as.integer(new$effective), as.integer(old$effective),
    info = info
  )
  invisible(NULL)
}

.cand_kernel_cache <- function(n_marker, n_state, values, effective) {
  list(
    contribution = array(values, dim = c(n_marker, 16L, n_state)),
    effective = array(effective, dim = c(n_marker, 16L, n_state))
  )
}

.cand_kernel_value_bytes <- function(x) {
  if (is.double(x)) {
    writeBin(x, raw(), size = 8L)
  } else if (is.integer(x) || is.logical(x)) {
    writeBin(as.integer(x), raw(), size = 4L)
  } else {
    NULL
  }
}

# Three layers over the whole candidate return value: structure, strict value
# equality (no tolerance, no NA normalization) and the raw bytes of every
# element. This is the comparison the numerical proof used.
.cand_kernel_full_compare <- function(reference, kernel) {
  structure_ok <- identical(typeof(reference), typeof(kernel)) &&
    identical(class(reference), class(kernel)) &&
    identical(names(reference), names(kernel)) &&
    identical(length(reference), length(kernel)) &&
    all(vapply(names(reference), function(name) {
      identical(typeof(reference[[name]]), typeof(kernel[[name]])) &&
        identical(length(reference[[name]]), length(kernel[[name]]))
    }, logical(1L)))
  value_ok <- identical(reference, kernel, num.eq = FALSE, single.NA = FALSE)
  bytes_ok <- structure_ok && all(vapply(names(reference), function(name) {
    old <- .cand_kernel_value_bytes(reference[[name]])
    new <- .cand_kernel_value_bytes(kernel[[name]])
    !is.null(old) && !is.null(new) && identical(old, new)
  }, logical(1L)))
  list(structure = structure_ok, value = value_ok, bytes = bytes_ok)
}

# The 2054 fixed constructions of the numerical proof
# (`scripts/02-kernel-bitwise.R`): 4 real-structure cases, 1800 grid cases
# (marker axes 0/1/2/3/7/64 x child states 0..4 x ten value generators x six
# parent-input makers), 24 scale cases (M = 999/10000), 200 candidate sweep
# cases, 9 cases with a NULL background, 12 with an explicit background
# (including NA, NaN, +/-Inf, -0 and a subnormal value), 4 subnormal cases and
# 1 case with NA in `effective`.
#
# Every draw is made in the same order, from the same seed, with the same
# generators and candidate makers as that script, so this is the same fixed
# construction set -- not a similar-looking sweep. The real-structure part is
# built before `set.seed(20261022)` exactly as the script does, because
# `simulate_sibswift_data()` seeds itself.
#
# `visit()` is called once per case with (label, group, cache, spec, sire,
# dam, state_background) and must not draw random numbers: the draws below
# depend on their order being unchanged. Returns the number of cases.
#
# The pieces are separate functions (rather than one long body) so each stays
# readable and lint-clean; their call order in `.cand_kernel_proof_cases()` is
# what fixes the random stream.
.cand_kernel_proof_spec <- function(n_child) {
  n_state <- 2^n_child
  state <- if (n_child == 0L) {
    matrix(logical(0), nrow = 1L, ncol = 0L)
  } else {
    index <- 0:(n_state - 1L)
    out <- vapply(seq_len(n_child), function(bit) {
      bitwAnd(index, bitwShiftL(1L, bit - 1L)) != 0L
    }, logical(n_state))
    matrix(out, nrow = n_state, ncol = n_child)
  }
  weighted_background <- if (n_child == 0L) {
    numeric(0)
  } else {
    -c(5, 6, 7, 8)[seq_len(n_child)]
  }
  list(
    exceeded = FALSE,
    state_count = n_state,
    state = state,
    state_log_prior = if (n_child == 0L) 0 else -log(n_state) - 0.01 * seq_len(n_state),
    child_ids = paste0("child", seq_len(n_child)),
    child_weight = if (n_child == 0L) numeric(0) else seq_len(n_child) / 2,
    weighted_background = weighted_background,
    background_loglik = sum(weighted_background)
  )
}

.cand_kernel_values_normal <- function(n) stats::rnorm(n, mean = -5, sd = 1)

.cand_kernel_values_zero <- function(n) rep(0, n)

.cand_kernel_values_negzero <- function(n) rep(-0, n)

.cand_kernel_values_na <- function(n) {
  x <- stats::rnorm(n, mean = -5, sd = 1)
  x[stats::runif(n) < 0.05] <- NA_real_
  x
}

.cand_kernel_values_nan <- function(n) {
  x <- stats::rnorm(n, mean = -5, sd = 1)
  x[stats::runif(n) < 0.05] <- NaN
  x
}

.cand_kernel_values_neginf <- function(n) {
  x <- stats::rnorm(n, mean = -5, sd = 1)
  x[stats::runif(n) < 0.05] <- -Inf
  x
}

.cand_kernel_values_posneg_inf <- function(n) {
  x <- stats::rnorm(n, mean = -5, sd = 1)
  u <- stats::runif(n)
  x[u < 0.03] <- Inf
  x[u >= 0.03 & u < 0.06] <- -Inf
  x
}

.cand_kernel_values_extreme <- function(n) {
  sign <- ifelse(stats::runif(n) < 0.5, -1, 1)
  sign * 10^stats::runif(n, -300, 300)
}

.cand_kernel_values_cancel <- function(n) {
  if (n == 0L) return(numeric(0))
  x <- stats::rnorm(n, mean = -5, sd = 1)
  if (n >= 3L) {
    block <- seq(1L, n - 2L, by = 3L)
    x[block] <- 2^100
    x[block + 1L] <- 2^-100
    x[block + 2L] <- -2^100
  }
  x
}

.cand_kernel_values_mixed <- function(n) {
  if (n == 0L) return(numeric(0))
  x <- stats::rnorm(n, mean = -5, sd = 1)
  x[seq(1L, n, by = 7L)] <- NA_real_
  x[seq(2L, n, by = 11L)] <- NaN
  x[seq(3L, n, by = 13L)] <- Inf
  x[seq(4L, n, by = 17L)] <- -Inf
  x[seq(5L, n, by = 19L)] <- -0
  x
}

.cand_kernel_proof_generators <- list(
  normal = .cand_kernel_values_normal,
  zero = .cand_kernel_values_zero,
  negzero = .cand_kernel_values_negzero,
  na = .cand_kernel_values_na,
  nan = .cand_kernel_values_nan,
  neginf = .cand_kernel_values_neginf,
  posneg_inf = .cand_kernel_values_posneg_inf,
  extreme = .cand_kernel_values_extreme,
  cancel = .cand_kernel_values_cancel,
  mixed_special = .cand_kernel_values_mixed
)

.cand_kernel_proof_parent <- function(n_marker) {
  x <- sample(0:2, n_marker, replace = TRUE)
  x[stats::runif(n_marker) < 0.15] <- NA_real_
  as.numeric(x)
}

.cand_kernel_proof_makers <- list(
  both_null = function(n_marker) list(sire = NULL, dam = NULL),
  sire_only = function(n_marker) {
    list(sire = .cand_kernel_proof_parent(n_marker), dam = NULL)
  },
  dam_only = function(n_marker) {
    list(sire = NULL, dam = .cand_kernel_proof_parent(n_marker))
  },
  both = function(n_marker) {
    list(
      sire = .cand_kernel_proof_parent(n_marker),
      dam = .cand_kernel_proof_parent(n_marker)
    )
  },
  all_na = function(n_marker) {
    list(sire = rep(NA_real_, n_marker), dam = rep(NA_real_, n_marker))
  },
  zero_dose = function(n_marker) {
    list(sire = rep(0, n_marker), dam = rep(0, n_marker))
  }
)

.cand_kernel_proof_cache <- function(n_marker, n_state, contribution, effective) {
  list(
    contribution = array(contribution, dim = c(n_marker, 16L, n_state)),
    effective = array(effective, dim = c(n_marker, 16L, n_state))
  )
}

.cand_kernel_proof_emit <- function(ctx, label, group, n_marker, n_state,
                                    n_child, values, eff_values, candidate,
                                    state_background = NULL, spec = NULL) {
  if (is.null(spec)) spec <- .cand_kernel_proof_spec(n_child)
  ctx$visit(
    label, group,
    .cand_kernel_proof_cache(n_marker, n_state, values, eff_values),
    spec, candidate$sire, candidate$dam, state_background
  )
}

# ---- Real structure (built before the fixed seed, as in the proof) ----------
.cand_kernel_proof_real <- function(ctx) {
  sim <- suppressMessages(sibswift::simulate_sibswift_data(
    n_families = 2,
    n_snps = 23,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0.15,
    error_rate = 0.01,
    seed = 8106
  ))
  parent_entries <- .cand_kernel_call("normalize_parents")(
    sim$parents, sim$genotype
  )
  ref_sibs_prepared <- .cand_kernel_call("prepare_ref_sibs")(
    sim$ref_sibs, sim$genotype
  )
  family_id <- names(parent_entries)[[1L]]
  child_ids <- ref_sibs_prepared$individual_id[
    ref_sibs_prepared$family_id == family_id
  ]
  population_af <- .cand_kernel_call("population_af")(sim$genotype)
  error_rate <- rep(0.01, ncol(sim$genotype))
  spec_real <- .cand_kernel_call("bundle_state_spec")(
    genotype = sim$genotype,
    child_ids = child_ids,
    child_weight = c(1, 0.7, 1.3),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = 0.08,
    max_bundle_states = 4096L
  )
  cache_real <- .cand_kernel_call("bundle_candidate_cache")(
    genotype = sim$genotype,
    spec = spec_real,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.03
  )
  other_family <- names(parent_entries)[[2L]]
  real_candidates <- list(
    true_pair = list(
      sire = parent_entries[[family_id]]$sire_geno,
      dam = parent_entries[[family_id]]$dam_geno
    ),
    cross_pair = list(
      sire = parent_entries[[other_family]]$sire_geno,
      dam = parent_entries[[family_id]]$dam_geno
    ),
    sire_only = list(sire = parent_entries[[family_id]]$sire_geno, dam = NULL),
    both_null = list(sire = NULL, dam = NULL)
  )
  real <- list(
    marker = nrow(cache_real$contribution),
    state = dim(cache_real$contribution)[[3L]],
    n_child = ncol(spec_real$state),
    values = as.vector(cache_real$contribution),
    effective = as.vector(cache_real$effective),
    spec = spec_real,
    candidates = real_candidates
  )
  ctx$real <- real
  for (name in names(real_candidates)) {
    candidate <- real_candidates[[name]]
    candidate$name <- name
    .cand_kernel_proof_emit(
      ctx, paste0("real/", name), "real", real$marker, real$state, real$n_child,
      real$values, real$effective, candidate, spec = spec_real
    )
  }
  invisible(real)
}

# ---- Grid: 6 marker axes x 5 child states x 10 generators x 6 makers --------
.cand_kernel_proof_grid <- function(ctx) {
  for (n_marker in c(0L, 1L, 2L, 3L, 7L, 64L)) {
    for (n_child in c(0L, 1L, 2L, 3L, 4L)) {
      n_state <- 2^n_child
      for (generator in names(.cand_kernel_proof_generators)) {
        values <- .cand_kernel_proof_generators[[generator]](
          n_marker * 16L * n_state
        )
        eff_values <- sample(
          c(TRUE, FALSE), n_marker * 16L * n_state,
          replace = TRUE
        )
        if (n_marker == 0L) eff_values <- logical(0)
        for (maker in names(.cand_kernel_proof_makers)) {
          candidate <- .cand_kernel_proof_makers[[maker]](n_marker)
          candidate$name <- maker
          .cand_kernel_proof_emit(
            ctx,
            paste0("grid/", generator, "/M", n_marker, "/S", n_state, "/", maker),
            "grid", n_marker, n_state, n_child, values, eff_values, candidate
          )
        }
      }
    }
  }
}

# ---- Scale: M = 999 and 10000, S = 8 and 16 --------------------------------
.cand_kernel_proof_scale <- function(ctx) {
  for (n_marker in c(999L, 10000L)) {
    for (n_child in c(3L, 4L)) {
      n_state <- 2^n_child
      for (generator in c("normal", "extreme", "cancel")) {
        values <- .cand_kernel_proof_generators[[generator]](
          n_marker * 16L * n_state
        )
        eff_values <- sample(
          c(TRUE, FALSE), n_marker * 16L * n_state,
          replace = TRUE
        )
        for (maker in c("both_null", "both")) {
          candidate <- .cand_kernel_proof_makers[[maker]](n_marker)
          candidate$name <- maker
          .cand_kernel_proof_emit(
            ctx,
            paste0("scale/", generator, "/M", n_marker, "/S", n_state, "/", maker),
            "scale", n_marker, n_state, n_child, values, eff_values, candidate
          )
        }
      }
    }
  }
}

# ---- 200 candidates on one cache -------------------------------------------
.cand_kernel_proof_sweep <- function(ctx) {
  n_marker <- 64L
  n_child <- 4L
  n_state <- 2^n_child
  values <- .cand_kernel_proof_generators$normal(n_marker * 16L * n_state)
  eff_values <- sample(c(TRUE, FALSE), n_marker * 16L * n_state, replace = TRUE)
  for (index in seq_len(200L)) {
    candidate <- list(
      sire = .cand_kernel_proof_parent(n_marker),
      dam = .cand_kernel_proof_parent(n_marker),
      name = paste0("cand", index)
    )
    .cand_kernel_proof_emit(
      ctx, paste0("sweep/", index), "sweep", n_marker, n_state, n_child,
      values, eff_values, candidate
    )
  }
}

# ---- NULL background (the function computes it) -----------------------------
.cand_kernel_proof_null_bg <- function(ctx) {
  for (n_marker in c(0L, 7L, 64L)) {
    for (n_child in c(0L, 2L, 4L)) {
      n_state <- 2^n_child
      values <- .cand_kernel_proof_generators$normal(n_marker * 16L * n_state)
      eff_values <- sample(
        c(TRUE, FALSE), n_marker * 16L * n_state,
        replace = TRUE
      )
      if (n_marker == 0L) eff_values <- logical(0)
      candidate <- .cand_kernel_proof_makers$both(n_marker)
      candidate$name <- "both"
      .cand_kernel_proof_emit(
        ctx, paste0("nullsb/M", n_marker, "/S", n_state), "nullsb",
        n_marker, n_state, n_child, values, eff_values, candidate,
        state_background = NULL
      )
    }
  }
}

# ---- Explicit background, synthetic ----------------------------------------
.cand_kernel_proof_synthetic <- function(ctx, label, n_marker, n_child,
                                         generator, maker, background) {
  n_state <- 2^n_child
  values <- .cand_kernel_proof_generators[[generator]](
    n_marker * 16L * n_state
  )
  eff_values <- sample(c(TRUE, FALSE), n_marker * 16L * n_state, replace = TRUE)
  if (n_marker == 0L) eff_values <- logical(0)
  candidate <- .cand_kernel_proof_makers[[maker]](n_marker)
  candidate$name <- maker
  .cand_kernel_proof_emit(
    ctx, label, "bg", n_marker, n_state, n_child, values, eff_values, candidate,
    state_background = background
  )
}

.cand_kernel_proof_explicit <- function(ctx) {
  synthetic <- function(label, n_marker, n_child, generator, maker, background) {
    .cand_kernel_proof_synthetic(
      ctx, label, n_marker, n_child, generator, maker, background
    )
  }
  synthetic("bg/grid/M7/S2/inf", 7L, 1L, "normal", "both", c(Inf, -Inf))
  synthetic("bg/grid/M7/S2/na", 7L, 1L, "normal", "both", c(NA_real_, 0))
  synthetic("bg/grid/M7/S2/nan", 7L, 1L, "normal", "both", c(NaN, -1))
  synthetic("bg/grid/M64/S16/normal", 64L, 4L, "normal", "both", -seq_len(16))
  synthetic("bg/grid/M64/S16/zero", 64L, 4L, "normal", "both", rep(0, 16))
  synthetic(
    "bg/grid/M64/S16/extreme", 64L, 4L, "normal", "both",
    c(1e300, -1e300, rep(0, 14))
  )
  synthetic("bg/grid/M0/S4", 0L, 2L, "normal", "both_null", c(-5, -6, -7, -8))
  synthetic("bg/scale/M999/S8", 999L, 3L, "normal", "both", rep(-1e300, 8))
  synthetic("bg/grid/M7/S8/negzero", 7L, 3L, "normal", "both", rep(-0, 8))
  synthetic(
    "bg/grid/M7/S16/subnormal", 7L, 4L, "normal", "both",
    c(rep(-1, 15), -1e-310)
  )

  # Explicit background, real structure (no draws).
  real <- ctx$real
  for (name in c("true_pair", "cross_pair")) {
    candidate <- real$candidates[[name]]
    candidate$name <- name
    .cand_kernel_proof_emit(
      ctx, paste0("bg/real/", name), "bg", real$marker, real$state, real$n_child,
      real$values, real$effective, candidate,
      state_background = seq(-8, -1), spec = real$spec
    )
  }
}

# ---- Subnormal values inside the full return value --------------------------
.cand_kernel_proof_subn_values <- function(n_marker, n_state, pattern) {
  n <- n_marker * 16L * n_state
  x <- stats::rnorm(n, mean = -5, sd = 1)
  if (n == 0L) return(x)
  k <- max(1L, n %/% 10L)
  index <- seq_len(k)
  x[index] <- switch(
    pattern,
    tiny = rep(5e-324, k),
    small = rep(1e-310, k),
    mixed = rep(c(5e-324, -5e-324, 1e-310, -1e-310), length.out = k),
    blocks = rep(c(1e-310, 1, -1), length.out = k)
  )
  x
}

.cand_kernel_proof_subnormal <- function(ctx, label, n_marker, n_child, pattern) {
  n_state <- 2^n_child
  values <- .cand_kernel_proof_subn_values(n_marker, n_state, pattern)
  eff_values <- sample(c(TRUE, FALSE), n_marker * 16L * n_state, replace = TRUE)
  candidate <- .cand_kernel_proof_makers$both(n_marker)
  candidate$name <- "both"
  .cand_kernel_proof_emit(
    ctx, label, "subn", n_marker, n_state, n_child, values, eff_values, candidate,
    state_background = rep(-0.5, n_state)
  )
}

.cand_kernel_proof_subn_cases <- function(ctx) {
  .cand_kernel_proof_subnormal(ctx, "subn/M7/S2/tiny", 7L, 1L, "tiny")
  .cand_kernel_proof_subnormal(ctx, "subn/M7/S2/mixed", 7L, 1L, "mixed")
  .cand_kernel_proof_subnormal(ctx, "subn/M64/S16/blocks", 64L, 4L, "blocks")
  .cand_kernel_proof_subnormal(ctx, "subn/M999/S8/small", 999L, 3L, "small")
}

# ---- NA in `effective` (outside the production cache, contract boundary) ----
.cand_kernel_proof_eff_na <- function(ctx) {
  n_marker <- 7L
  n_child <- 1L
  n_state <- 2^n_child
  values <- .cand_kernel_proof_generators$normal(n_marker * 16L * n_state)
  eff_values <- sample(c(TRUE, FALSE), n_marker * 16L * n_state, replace = TRUE)
  eff_values[[5L]] <- NA
  candidate <- list(
    sire = rep(0, n_marker), dam = rep(0, n_marker), name = "zero_dose"
  )
  .cand_kernel_proof_emit(
    ctx, "eff_na/M7/S2", "eff_na", n_marker, n_state, n_child,
    values, eff_values, candidate
  )
}

.cand_kernel_proof_cases <- function(visit) {
  ctx <- new.env(parent = emptyenv())
  ctx$visit <- visit

  # Restore the caller's random stream on exit; the constructions below need
  # the script's own seed, not whatever the previous test left behind.
  seed_state <- if (exists(".Random.seed", envir = globalenv())) {
    get(".Random.seed", envir = globalenv())
  }
  on.exit({
    if (is.null(seed_state)) {
      if (exists(".Random.seed", envir = globalenv())) {
        rm(".Random.seed", envir = globalenv())
      }
    } else {
      # nolint start: object_name_linter. -- base's own name, cannot be renamed
      .GlobalEnv[[".Random.seed"]] <- seed_state
      # nolint end
    }
  }, add = TRUE)

  .cand_kernel_proof_real(ctx)
  set.seed(20261022)
  .cand_kernel_proof_grid(ctx)
  .cand_kernel_proof_scale(ctx)
  .cand_kernel_proof_sweep(ctx)
  .cand_kernel_proof_null_bg(ctx)
  .cand_kernel_proof_explicit(ctx)
  .cand_kernel_proof_subn_cases(ctx)
  .cand_kernel_proof_eff_na(ctx)

  4L + 1800L + 24L + 200L + 9L + 12L + 4L + 1L
}

# ---------------------------------------------------------------------------
# Reduction: fixed special values, then randomized sweeps
# ---------------------------------------------------------------------------

test_that("the compiled reduction matches R on special values", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  cases <- list(
    signed_zero = c(0, -0, -0, -0, 0),
    subnormal = c(2^-1074, 2^-1074, -2^-1073, 0, 0),
    non_finite = c(Inf, -Inf, NaN, NA_real_, 1),
    huge = c(.Machine$double.xmax, .Machine$double.xmax,
             -.Machine$double.xmax, 1, -1),
    mixed = c(-1, -1, -2^-53, -1, -1)
  )
  for (case_name in names(cases)) {
    values <- cases[[case_name]]
    n_marker <- length(values)
    n_state <- 3L
    contribution <- array(0, dim = c(n_marker, 16L, n_state))
    effective <- array(TRUE, dim = c(n_marker, 16L, n_state))
    for (state in seq_len(n_state)) {
      contribution[, 1L, state] <- values
    }
    effective[, 1L, 2L] <- NA
    parent <- rep(1L, n_marker)

    old <- .cand_kernel_r_reduce(contribution, effective, parent, n_state)
    new <- .cand_kernel_call("cand_kernel_reduce")(
      contribution, effective, parent, n_state
    )
    .cand_kernel_check_reduction(old, new, info = case_name)
  }
  expect_gt(.cand_kernel_cpp_calls(), 0L)
})

test_that("the compiled reduction matches R on randomized special values", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  special <- c(
    0, -0, NA_real_, NaN, Inf, -Inf, .Machine$double.xmax,
    2^-1074, -2^-1074, 2^-53, 2^64, -2^64
  )
  withr::local_seed(424242L)
  for (trial in seq_len(60L)) {
    n_marker <- sample(0:12, 1L)
    n_state <- sample(0:8, 1L)
    size <- n_marker * 16L * n_state
    contribution <- array(
      sample(c(special, stats::runif(24L)), size, replace = TRUE),
      dim = c(n_marker, 16L, n_state)
    )
    effective <- array(
      sample(c(TRUE, FALSE, NA), size, replace = TRUE),
      dim = c(n_marker, 16L, n_state)
    )
    parent <- sample.int(16L, n_marker, replace = TRUE)
    old <- .cand_kernel_r_reduce(contribution, effective, parent, n_state)
    new <- .cand_kernel_call("cand_kernel_reduce")(
      contribution, effective, parent, n_state
    )
    .cand_kernel_check_reduction(
      old, new,
      info = paste("trial", trial, "M", n_marker, "S", n_state)
    )
  }
})

test_that("the fixed grid covers markers, states and all 16 parent observations", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  reduce <- .cand_kernel_call("cand_kernel_reduce")

  # This is a supplementary sweep over the reduction layer: the marker axis takes
  # 0/1/2/3/7/64 and the state axis takes 1/2/4/8/16, while the parent position
  # cycles through all of 1..16. The fixed construction set required by the
  # contract is another test ("the 2054 proof constructions replay through the
  # production entry"); this one covers only the reduction entry itself and is
  # not a replay of those 2054 cases.
  withr::local_seed(20261022L)
  special <- c(
    0, -0, NA_real_, NaN, Inf, -Inf, .Machine$double.xmax,
    -.Machine$double.xmax, 2^-1074, 2^-53, 2^64, -2^64
  )
  cases <- 0L
  for (n_marker in c(0L, 1L, 2L, 3L, 7L, 64L)) {
    for (n_state in c(1L, 2L, 4L, 8L, 16L)) {
      size <- n_marker * 16L * n_state
      contribution <- array(
        sample(c(special, stats::runif(16L, -8, 8)), size, replace = TRUE),
        dim = c(n_marker, 16L, n_state)
      )
      effective <- array(
        sample(c(TRUE, FALSE, NA), size, replace = TRUE),
        dim = c(n_marker, 16L, n_state)
      )
      parent <- if (n_marker > 0L) rep_len(1:16, n_marker) else integer(0)
      old <- .cand_kernel_r_reduce(contribution, effective, parent, n_state)
      new <- reduce(contribution, effective, parent, n_state)
      .cand_kernel_check_reduction(
        old, new, info = paste("grid M", n_marker, "S", n_state)
      )
      cases <- cases + 1L
    }
  }
  expect_identical(cases, 30L)
})

test_that("the trusted reduction matches the full entry on the same arrays", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  full <- .cand_kernel_call("cand_kernel_reduce")
  trusted <- .cand_kernel_call("cand_reduce_trusted")
  withr::local_seed(20261024L)
  special <- c(
    0, -0, NA_real_, NaN, Inf, -Inf, .Machine$double.xmax,
    -.Machine$double.xmax, 2^-1074, -2^-1074, 2^-53, 2^64, -2^64
  )
  before <- .cand_kernel_cpp_calls()
  cases <- 0L
  for (n_marker in c(0L, 1L, 3L, 64L)) {
    for (n_state in c(1L, 2L, 4L)) {
      size <- n_marker * 16L * n_state
      contribution <- array(
        sample(c(special, stats::runif(16L)), size, replace = TRUE),
        dim = c(n_marker, 16L, n_state)
      )
      effective <- array(
        sample(c(TRUE, FALSE, NA), size, replace = TRUE),
        dim = c(n_marker, 16L, n_state)
      )
      parent <- if (n_marker > 0L) rep_len(1:16, n_marker) else integer(0)
      reference <- full(contribution, effective, parent, n_state)
      observed <- trusted(contribution, effective, parent, n_state)
      .cand_kernel_check_reduction(
        reference, observed,
        info = paste("M", n_marker, "S", n_state)
      )
      cases <- cases + 1L
    }
  }
  expect_identical(cases, 12L)
  # The trusted path saves R-layer checks, not the kernel itself: the full entry
  # and the trusted entry each run once, so every construction must make the
  # kernel really execute twice.
  expect_identical(.cand_kernel_cpp_calls() - before, 2L * cases)
})

test_that("the trusted reduction falls back when the kernel is unavailable", {
  withr::local_options(sibswift.candidate_kernel = "R")
  withr::local_seed(20261025L)
  n_marker <- 7L
  n_state <- 3L
  size <- n_marker * 16L * n_state
  contribution <- array(
    stats::runif(size, -8, 8),
    dim = c(n_marker, 16L, n_state)
  )
  effective <- array(
    sample(c(TRUE, FALSE, NA), size, replace = TRUE),
    dim = c(n_marker, 16L, n_state)
  )
  parent <- rep_len(1:16, n_marker)
  reference <- .cand_kernel_r_reduce(
    contribution, effective, parent, n_state
  )
  observed <- .cand_kernel_call("cand_reduce_trusted")(
    contribution, effective, parent, n_state
  )
  .cand_kernel_check_reduction(reference, observed)
})

test_that("the trusted reduction still rejects a malformed cache", {
  bad <- matrix(0, nrow = 2L, ncol = 16L)
  expect_error(
    .cand_kernel_call("cand_reduce_trusted")(
      bad, array(TRUE, dim = dim(bad)), c(1L, 2L), 1L
    ),
    "must have three dimensions"
  )
})

test_that("the 2054 proof constructions replay through the production entry", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  production <- .cand_kernel_call("candidate_from_cache")
  total <- 0L
  # Counted per construction group, not only in total: a generator that
  # quietly stops emitting its cases while another one grows would keep the
  # sum at 2054 and still be a different construction set.
  counts <- c(
    real = 0L, grid = 0L, scale = 0L, sweep = 0L, nullsb = 0L,
    bg = 0L, subn = 0L, eff_na = 0L
  )
  .cand_kernel_proof_cases(function(label, group, cache, spec, sire, dam,
                                    state_background) {
    total <<- total + 1L
    counts[[group]] <<- counts[[group]] + 1L
    reference <- withr::with_options(
      list(sibswift.candidate_kernel = "R"),
      production(cache, spec, sire, dam, state_background = state_background)
    )
    kernel <- withr::with_options(
      list(sibswift.candidate_kernel = "auto"),
      production(cache, spec, sire, dam, state_background = state_background)
    )
    verdict <- .cand_kernel_full_compare(reference, kernel)
    expect_true(
      verdict$structure && verdict$value && verdict$bytes,
      info = paste0(
        label, ": structure ", verdict$structure,
        ", value ", verdict$value, ", bytes ", verdict$bytes
      )
    )
  })

  # The composition is fixed: 4 real + 1800 grid + 24 scale + 200 sweep +
  # 9 NULL background + 12 explicit background + 4 subnormal + 1 effective-NA.
  expect_identical(total, 2054L)
  expect_identical(
    unname(counts),
    c(4L, 1800L, 24L, 200L, 9L, 12L, 4L, 1L)
  )
  # Every one of the 2054 kernel-side calls went through the compiled
  # reduction: a case that silently fell back to R would leave this short.
  expect_identical(.cand_kernel_cpp_calls(), 2054L)
})

test_that("a long marker axis stays bitwise equal", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  n_marker <- 10000L
  n_state <- 2L
  size <- n_marker * 16L * n_state
  withr::local_seed(9001L)
  values <- stats::runif(size, -2, 2)
  values[c(3L, 100L, 160001L)] <- c(NA_real_, NaN, Inf)
  effective <- sample(c(TRUE, FALSE), size, replace = TRUE)
  effective[[7L]] <- NA
  contribution <- array(values, dim = c(n_marker, 16L, n_state))
  effective <- array(effective, dim = c(n_marker, 16L, n_state))
  parent <- rep_len(1:16, n_marker)
  old <- .cand_kernel_r_reduce(contribution, effective, parent, n_state)
  new <- .cand_kernel_call("cand_kernel_reduce")(
    contribution, effective, parent, n_state
  )
  .cand_kernel_check_reduction(old, new, info = "10000 markers")
})

test_that("empty marker and state axes keep their shapes", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  reduce <- .cand_kernel_call("cand_kernel_reduce")

  cache <- .cand_kernel_cache(0L, 3L, numeric(0), logical(0))
  old <- .cand_kernel_r_reduce(cache$contribution, cache$effective,
                               integer(0), 3L)
  new <- reduce(cache$contribution, cache$effective, integer(0), 3L)
  .cand_kernel_check_reduction(old, new, info = "zero markers")
  expect_identical(new$loglik, c(0, 0, 0))

  cache <- .cand_kernel_cache(4L, 0L, numeric(0), logical(0))
  old <- .cand_kernel_r_reduce(cache$contribution, cache$effective,
                               rep(1L, 4L), 0L)
  new <- reduce(cache$contribution, cache$effective, rep(1L, 4L), 0L)
  .cand_kernel_check_reduction(old, new, info = "zero states")
  expect_length(new$loglik, 0L)
})

test_that("a wide state axis stays bitwise equal", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  n_marker <- 3L
  n_state <- 2048L
  withr::local_seed(8080L)
  values <- stats::runif(n_marker * 16L * n_state, -4, 4)
  effective <- sample(c(TRUE, FALSE), n_marker * 16L * n_state, TRUE)
  contribution <- array(values, dim = c(n_marker, 16L, n_state))
  effective <- array(effective, dim = c(n_marker, 16L, n_state))
  parent <- c(1L, 8L, 16L)
  old <- .cand_kernel_r_reduce(contribution, effective, parent, n_state)
  new <- .cand_kernel_call("cand_kernel_reduce")(
    contribution, effective, parent, n_state
  )
  .cand_kernel_check_reduction(old, new, info = "2048 states")
})

test_that("malformed inputs stay on the pure R path", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  .cand_kernel_reset()

  cache <- .cand_kernel_cache(4L, 2L, as.numeric(1:128), rep(TRUE, 128))
  expect_identical(
    reduce(cache$contribution, cache$effective, c(1L, NA, 2L, 3L), 2L),
    .cand_kernel_r_reduce(cache$contribution, cache$effective,
                          c(1L, NA, 2L, 3L), 2L)
  )
  expect_identical(
    reduce(cache$contribution, cache$effective, c(1L, 17L, 2L, 3L), 2L),
    .cand_kernel_r_reduce(cache$contribution, cache$effective,
                          c(1L, 17L, 2L, 3L), 2L)
  )
  expect_identical(
    reduce(cache$contribution, cache$effective, c(1, 2, 3, 4), 2L),
    .cand_kernel_r_reduce(cache$contribution, cache$effective,
                          c(1, 2, 3, 4), 2L)
  )
  expect_identical(
    reduce(cache$contribution, cache$effective, c(1L, 2L, 3L, 4L), 5L),
    .cand_kernel_r_reduce(cache$contribution, cache$effective,
                          c(1L, 2L, 3L, 4L), 5L)
  )
  # A cache that is not a three-dimensional array is refused with a message:
  # the index arithmetic below has no meaning for it, and the pure R lines
  # would fail on `dim()[1L]` in a way that says nothing about the input.
  expect_error(
    reduce(as.numeric(1:128), rep(TRUE, 128), rep(1L, 4L), 2L),
    "three dimensions"
  )
  expect_identical(.cand_kernel_cpp_calls(), 0L)
})

# ---------------------------------------------------------------------------
# K1: the addressable range
# ---------------------------------------------------------------------------

test_that("the K1 range judgement keeps 16M and 16MS inside the bound", {
  range_ok <- .cand_kernel_call("cand_kernel_range_ok")
  top <- .Machine$integer.max
  expect_true(range_ok(134217727, 1))
  expect_false(range_ok(134217728, 1))
  expect_false(range_ok(134217727, 2))
  expect_false(range_ok(top, 1))
  expect_true(range_ok(0, 0))
  expect_true(range_ok(0, 7))
  expect_false(range_ok(-1, 1))
  expect_false(range_ok(1.5, 1))
  expect_false(range_ok(NA_real_, 1))
  expect_false(range_ok(Inf, 1))
  expect_false(range_ok(1, NA_real_))
  expect_false(range_ok(NULL, 1))
  expect_false(range_ok(1, NULL))
})

# ---------------------------------------------------------------------------
# Qualification: unknown fields are rejected, and the A/B probe is not enough
# ---------------------------------------------------------------------------

.cand_kernel_qualify_inputs <- function() {
  list(
    build = list(
      r_build_id_ok = TRUE,
      kernel_sha_ok = TRUE
    ),
    meta = list(sizeof = 16, mant_dig = 64, max_exp = 16384, min_exp = -16381),
    fp = list(
      flt_eval_method = 0, fegetround = 0, ftz = 0, daz = 0,
      x87_precision = 3, x87_rounding = 0
    ),
    aux = list(ab_match = TRUE)
  )
}

test_that("qualification is fail-closed on every input", {
  qualify <- .cand_kernel_call("cand_kernel_qualify")
  base <- .cand_kernel_qualify_inputs()
  expect_true(qualify(base$build, base$meta, base$fp, base$aux)$qualified)

  numeric_fields <- list(
    meta = c("sizeof", "mant_dig", "max_exp", "min_exp"),
    fp = c(
      "flt_eval_method", "fegetround", "ftz", "daz",
      "x87_precision", "x87_rounding"
    )
  )
  unknown <- list(NA_real_, NaN, NULL, c(0, 0), "0", TRUE)
  for (group in names(numeric_fields)) {
    for (field in numeric_fields[[group]]) {
      for (index in seq_along(unknown)) {
        broken <- base
        broken[[group]][[field]] <- unknown[[index]]
        verdict <- qualify(
          broken$build, broken$meta, broken$fp, broken$aux
        )
        expect_false(
          verdict$qualified,
          info = paste(group, field, "variant", index)
        )
        expect_gt(length(verdict$reasons), 0L)
      }
    }
  }

  wrong <- list(
    sizeof = 8, mant_dig = 53, max_exp = 1024, min_exp = -1021,
    flt_eval_method = 2, fegetround = 1, ftz = 1, daz = 1,
    x87_precision = 2, x87_rounding = 1
  )
  for (field in names(wrong)) {
    group <- if (field %in% names(base$meta)) "meta" else "fp"
    broken <- base
    broken[[group]][[field]] <- wrong[[field]]
    expect_false(
      qualify(broken$build, broken$meta, broken$fp, broken$aux)$qualified,
      info = paste("known but unqualified", field)
    )
  }

  switch_fields <- list(
    build = c("r_build_id_ok", "kernel_sha_ok"),
    aux = "ab_match"
  )
  for (group in names(switch_fields)) {
    for (field in switch_fields[[group]]) {
      for (value in list(NA, NULL, 0, "TRUE", FALSE, 1)) {
        broken <- base
        broken[[group]][[field]] <- value
        expect_false(
          qualify(broken$build, broken$meta, broken$fp, broken$aux)$qualified,
          info = paste(group, field, "switch")
        )
      }
    }
  }
})

test_that("compile-time unsafe floating point disables candidate admission", {
  qualify <- .cand_kernel_call("cand_kernel_qualify")
  base <- .cand_kernel_qualify_inputs()
  testthat::local_mocked_bindings(
    .sibswift_compile_fp_safe = function() FALSE,
    .package = test_pkg_name()
  )
  verdict <- qualify(base$build, base$meta, base$fp, base$aux)
  expect_false(verdict$qualified)
  expect_true(any(grepl("compiled with relaxed", verdict$reasons)))
})

test_that("the A/B probe alone cannot qualify a build", {
  qualify <- .cand_kernel_call("cand_kernel_qualify")
  base <- .cand_kernel_qualify_inputs()

  # This is the regression for the third review round: a qualification that
  # only looked at `ab_match` would return TRUE here, and the expectations
  # below would fail.
  broken <- base
  broken$meta[] <- lapply(broken$meta, function(value) NA_real_)
  broken$fp[] <- lapply(broken$fp, function(value) NA_real_)
  expect_false(qualify(broken$build, broken$meta, broken$fp, broken$aux)$qualified)

  broken <- base
  broken$build$r_build_id_ok <- FALSE
  expect_false(qualify(broken$build, broken$meta, broken$fp, broken$aux)$qualified)

  broken <- base
  broken$fp$x87_precision <- NA_real_
  verdict <- qualify(broken$build, broken$meta, broken$fp, broken$aux)
  expect_false(verdict$qualified)
  expect_true(any(grepl("x87", verdict$reasons)))
})

# ---------------------------------------------------------------------------
# CR-A A5: the three static readings are cached with the admission record.
# The cached verdict must be exactly the one the uncached call produces, and
# the floating-point readings must still be taken on every call.
# ---------------------------------------------------------------------------

test_that("the cached static verdict is exactly the qualification it replaces", {
  static_check <- .cand_kernel_call("cand_kernel_static_check")
  qualify <- .cand_kernel_call("cand_kernel_qualify")
  base <- .cand_kernel_qualify_inputs()

  variants <- list(base)
  broken <- base
  broken$build$r_build_id_ok <- FALSE
  variants[[length(variants) + 1L]] <- broken
  broken <- base
  broken$build$kernel_sha_ok <- NA
  variants[[length(variants) + 1L]] <- broken
  broken <- base
  broken$meta$sizeof <- 8
  variants[[length(variants) + 1L]] <- broken
  broken <- base
  broken$meta$mant_dig <- NA_real_
  variants[[length(variants) + 1L]] <- broken
  broken <- base
  broken$aux$ab_match <- FALSE
  variants[[length(variants) + 1L]] <- broken
  # A dynamic item broken on its own: the static cache must not carry these five
  # items through together.
  broken <- base
  broken$fp$fegetround <- 1
  variants[[length(variants) + 1L]] <- broken
  broken <- base
  broken$fp$ftz <- NA_real_
  variants[[length(variants) + 1L]] <- broken

  for (index in seq_along(variants)) {
    variant <- variants[[index]]
    without <- qualify(variant$build, variant$meta, variant$fp, variant$aux)
    with_static <- qualify(
      variant$build, variant$meta, variant$fp, variant$aux,
      static = static_check(variant$build, variant$meta, variant$aux)
    )
    # The verdict and the reason list (including order) must be literally
    # identical.
    expect_identical(with_static, without, info = sprintf("variant %d", index))
  }

  # The same static verdict paired with a bad set of floating-point readings:
  # the verdict must flip with the dynamic items; the static verdict is not to
  # blame for this.
  static <- static_check(base$build, base$meta, base$aux)
  expect_true(qualify(base$build, base$meta, base$fp, base$aux, static = static)$qualified)
  bad_fp <- base$fp
  bad_fp$x87_rounding <- 1
  verdict <- qualify(base$build, base$meta, bad_fp, base$aux, static = static)
  expect_false(verdict$qualified)
  expect_true(any(grepl("x87 rounding", verdict$reasons)))
})

test_that("the static verdict is computed once per admission record", {
  .cand_kernel_reset()
  calls <- 0L
  real <- .cand_kernel_call("cand_kernel_static_check")
  testthat::local_mocked_bindings(
    .cand_kernel_static_check = function(build, meta, aux) {
      calls <<- calls + 1L
      real(build, meta, aux)
    },
    .package = test_pkg_name()
  )
  admission <- .cand_kernel_call("cand_kernel_admission")
  entry <- admission()
  expect_identical(calls, 1L)
  expect_named(
    entry, c("identity", "build", "meta", "ab_match", "batch", "static")
  )
  # The evidence of the new entry hangs only on a record that can be
  # established; at establishment it must be "unverified": the probes have not
  # run, so it cannot be recorded as passing.
  if (is.null(entry$batch)) {
    expect_false(isTRUE(entry$static$build_ok))
  } else {
    expect_identical(entry$batch, list(fp = NULL, ok = NA))
  }
  # Identity unchanged: the whole record is reused and the static verdict is not
  # recomputed.
  again <- admission()
  expect_identical(calls, 1L)
  expect_identical(again$static, entry$static)
  .cand_kernel_reset()
})

# The values qualification feeds the real reduction. Each separates one
# property of the verified arithmetic from a plausible wrong one: a double
# accumulator, a reassociated sum, a non-saturating exponent range (an
# intermediate sum beyond the double range that cancels back inside it), a
# swapped operand order on a NaN, or flush-to-zero on subnormal output.
.cand_kernel_probes <- function() {
  .cand_kernel_call("cand_kernel_probe_values")()
}

# The set the battery must contain, written out here on purpose: the values the
# test runs come from the package, so a narrowed battery would still be
# exercised, and this copy is the one thing that notices the narrowing.
.cand_kernel_probe_reference <- function() {
  list(
    c(1, 2^-53, 2^-53),
    c(2^64, 1, -2^64),
    c(.Machine$double.xmax, .Machine$double.xmax, -.Machine$double.xmax),
    c(.Machine$double.xmax, .Machine$double.xmax,
      -.Machine$double.xmax, -.Machine$double.xmax),
    c(NA_real_, NaN, 1),
    c(NaN, NA_real_, 1),
    c(2^-1074, 2^-1074, -2^-1073),
    c(2^-1074, 2^-1074, -2^-1074)
  )
}

# One probe through `candidate_reduce_cpp`, the entry scoring calls --
# the auxiliary check has to watch that loop, not a stand-in next to it.
.cand_kernel_probe_loglik <- function(values) {
  n_marker <- length(values)
  contribution <- array(0, dim = c(n_marker, 16L, 1L))
  contribution[, 1L, 1L] <- values
  effective <- array(TRUE, dim = c(n_marker, 16L, 1L))
  .cand_kernel_native("candidate_reduce_cpp")(
    contribution, effective, rep(1L, n_marker), 1L
  )$loglik
}

test_that("the probes pin the verified arithmetic through the real reduction", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  probes <- .cand_kernel_probes()
  expect_identical(probes, .cand_kernel_probe_reference())
  for (values in probes) {
    expect_identical(
      .cand_kernel_bytes(.cand_kernel_probe_loglik(values)),
      .cand_kernel_bytes(colSums(matrix(values, ncol = 1L)))
    )
  }
  # `sum()` also accumulates in long double (report section 4), so it lands
  # on the same bytes as the kernel. Double arithmetic does not: `+` in R
  # loses both 2^-53 terms and returns 1 for probe A, while the verified
  # build returns 1 + 2^-52. That gap is why the probe is an auxiliary check
  # and why the format and exponent range are checked separately.
  probe_a <- probes[[1L]]
  expect_identical(
    .cand_kernel_bytes(sum(probe_a)),
    .cand_kernel_bytes(.cand_kernel_probe_loglik(probe_a))
  )
  expect_identical(Reduce(`+`, probe_a), 1)
  expect_false(identical(
    .cand_kernel_bytes(Reduce(`+`, probe_a)),
    .cand_kernel_bytes(.cand_kernel_probe_loglik(probe_a))
  ))
  # The two NaN probes differ only in operand order, and the verified build
  # keeps the destination operand's payload. A build that swaps the operands
  # (the -O0 case the pragma exists for) returns the other payload and fails
  # here rather than passing as "both are NaN".
  expect_false(identical(
    .cand_kernel_bytes(.cand_kernel_probe_loglik(probes[[5L]])),
    .cand_kernel_bytes(.cand_kernel_probe_loglik(probes[[6L]]))
  ))
  # The exponent-range pair: the long double accumulator keeps an intermediate
  # sum of two `DBL_MAX` values, and the final cancellation brings the result
  # back into the double range. Stepwise double addition overflows at the
  # second term and stays there, so these values separate the two accumulators
  # by their final value, not by an intermediate that is thrown away.
  expect_identical(.cand_kernel_probe_loglik(probes[[3L]]),
                   .Machine$double.xmax)
  expect_identical(.cand_kernel_probe_loglik(probes[[4L]]), 0)
  expect_true(is.infinite(Reduce(`+`, probes[[3L]])))
  expect_true(is.infinite(Reduce(`+`, probes[[4L]])))
  # Subnormal output: an exact 2^-1074 result is kept, not flushed to zero.
  expect_identical(.cand_kernel_probe_loglik(probes[[8L]]), 2^-1074)
  expect_true(.cand_kernel_call("cand_kernel_ab_match")())
})

# ---------------------------------------------------------------------------
# Build record: install-time writing, runtime reading, mismatch rejection
# ---------------------------------------------------------------------------

.cand_kernel_record_file <- function(path, field, value) {
  record <- read.dcf(path)
  record[1L, field] <- value
  out <- tempfile(fileext = ".dcf")
  write.dcf(record, file = out)
  out
}

test_that("a failing build reading skips the A/B probes", {
  calls <- 0L
  real <- .cand_kernel_call("cand_kernel_ab_match")
  testthat::local_mocked_bindings(
    .cand_kernel_ab_match = function() {
      calls <<- calls + 1L
      real()
    },
    .package = test_pkg_name()
  )
  withr::local_options(list(
    sibswift.candidate_kernel_record = tempfile(),
    sibswift.candidate_kernel = "auto"
  ))
  .cand_kernel_reset()
  expect_false(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 0L)
})

test_that("the A/B probes run once and the runtime state is still re-read", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  calls <- 0L
  real <- .cand_kernel_call("cand_kernel_ab_match")
  testthat::local_mocked_bindings(
    .cand_kernel_ab_match = function() {
      calls <<- calls + 1L
      real()
    },
    .package = test_pkg_name()
  )
  .cand_kernel_reset()
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 1L)
  # The second entry does not run the probes again: their result depends only on
  # the loaded .so and R's own colSums.
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 1L)

  # Run state is not cached: with the x87 precision control read as something
  # other than 64-bit, the next entry must fail on the spot instead of reusing
  # the previous pass.
  bad <- .cand_kernel_call("cand_kernel_fp_env")()
  bad$x87_precision <- 2
  testthat::local_mocked_bindings(
    .cand_kernel_fp_env = function() bad,
    .package = test_pkg_name()
  )
  expect_false(suppressMessages(.cand_kernel_available_now()))
})

test_that("replacing the record file under the same option re-decides admission", {
  good <- .cand_kernel_test_record()
  path <- tempfile(fileext = ".dcf")
  file.copy(good, path)
  withr::local_options(list(
    sibswift.candidate_kernel_record = path,
    sibswift.candidate_kernel = "auto"
  ))
  .cand_kernel_reset()
  .cand_kernel_require()

  # Same path, same option value, only the digest is wrong. If the cache key
  # looked only at the option string, the previous pass would be reused and this
  # would read TRUE.
  bad <- .cand_kernel_record_file(path, "kernel_sha256", "deadbeef")
  file.copy(bad, path, overwrite = TRUE)
  expect_false(suppressMessages(.cand_kernel_available_now()))

  # Swapping a good record back in at the same path: one failed read must not
  # keep the kernel off until the process ends.
  file.copy(good, path, overwrite = TRUE)
  expect_true(suppressMessages(.cand_kernel_available_now()))

  # Modification time pinned back to the current value with only the file size
  # different: the only thing left to tell the two files apart is size, showing
  # that it really is in the key rather than an optional extra (with a coarse
  # file-system timestamp, two replacements may land on the same tick).
  current <- as.numeric(file.info(path)$mtime)
  file.copy(bad, path, overwrite = TRUE)
  Sys.setFileTime(path, as.POSIXct(current, origin = "1970-01-01"))
  expect_identical(as.numeric(file.info(path)$mtime), current)
  expect_false(suppressMessages(.cand_kernel_available_now()))

  # A same-length, same-modification-time replacement: change one character of
  # the digest so the length stays the same. First let the good record pass
  # admission at the same path and modification time, then replace it with the
  # same-length bad record and pin the modification time back. The only thing
  # left to tell the two files apart is ctime -- `cp -p` and `touch -r` can move
  # the modification time but not it.
  file.copy(good, path, overwrite = TRUE)
  current <- as.numeric(file.info(path)$mtime)
  Sys.setFileTime(path, as.POSIXct(current, origin = "1970-01-01"))
  expect_identical(as.numeric(file.info(path)$mtime), current)
  expect_true(suppressMessages(.cand_kernel_available_now()))
  sha <- read.dcf(good)[1L, "kernel_sha256"]
  altered <- paste0(
    substr(sha, 1L, 63L),
    if (identical(unname(substr(sha, 64L, 64L)), "0")) "1" else "0"
  )
  same_size <- .cand_kernel_record_file(path, "kernel_sha256", altered)
  # The ctime tick on this machine is about 1 millisecond. When two writes land
  # on the same tick, the record file has new content but the cache key cannot
  # see the change and this cell would report a false failure. Wait until the
  # tick really advances before replacing; if it does not, the local file system
  # cannot separate the two writes, and the test says so and skips.
  ctime_before <- as.numeric(file.info(path)$ctime)
  for (attempt in seq_len(50L)) {
    Sys.sleep(0.005)
    file.copy(same_size, path, overwrite = TRUE)
    Sys.setFileTime(path, as.POSIXct(current, origin = "1970-01-01"))
    if (!identical(as.numeric(file.info(path)$ctime), ctime_before)) {
      break
    }
  }
  if (identical(as.numeric(file.info(path)$ctime), ctime_before)) {
    .cand_kernel_reset()
    testthat::skip("the filesystem did not record a new ctime within 250 ms")
  }
  expect_identical(as.numeric(file.info(path)$mtime), current)
  expect_identical(
    as.numeric(file.size(path)),
    as.numeric(file.size(good))
  )
  expect_false(suppressMessages(.cand_kernel_available_now()))
  .cand_kernel_reset()
})

test_that("replacing the loaded DLL under the same path re-decides admission", {
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "this machine is not the verified build configuration"
  )
  .cand_kernel_skip_tools()
  dll <- .cand_kernel_call("cand_kernel_dll_path")()
  testthat::skip_if(
    length(dll) != 1L || is.na(dll) || !file.exists(dll),
    "no loaded sibswift DLL to copy"
  )
  copy <- file.path(withr::local_tempdir(), paste0("package", .Platform$dynlib.ext))
  file.copy(dll, copy)
  record <- tempfile(fileext = ".dcf")
  .cand_kernel_call("cand_kernel_write_record")(record, copy)
  withr::local_options(list(
    sibswift.candidate_kernel_record = record,
    sibswift.candidate_kernel = "auto"
  ))
  calls <- 0L
  real_build <- .cand_kernel_call("cand_kernel_build")
  testthat::local_mocked_bindings(
    .cand_kernel_dll_path = function() copy,
    .cand_kernel_build = function(record) {
      calls <<- calls + 1L
      real_build(record)
    },
    .package = test_pkg_name()
  )
  .cand_kernel_reset()
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 1L)
  # The second entry with the same `.so` reuses the cache.
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 1L)

  # Same path, same modification time, same length: only ctime can tell the two
  # files apart. The digest changed, so the build readings must be recomputed and
  # admission turns FALSE.
  current <- as.numeric(file.info(copy)$mtime)
  size <- as.numeric(file.size(copy))
  bytes <- readBin(copy, "raw", n = as.integer(size))
  bytes[[1L]] <- as.raw(bitwXor(as.integer(bytes[[1L]]), 1L))
  writeBin(bytes, copy)
  Sys.setFileTime(copy, as.POSIXct(current, origin = "1970-01-01"))
  expect_identical(as.numeric(file.info(copy)$mtime), current)
  expect_identical(as.numeric(file.size(copy)), size)
  expect_false(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, 2L)
  .cand_kernel_reset()
})

test_that("one identity change recomputes every admission reading", {
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "this machine is not the verified build configuration"
  )
  .cand_kernel_skip_tools()
  dll <- .cand_kernel_call("cand_kernel_dll_path")()
  testthat::skip_if(
    length(dll) != 1L || is.na(dll) || !file.exists(dll),
    "no loaded sibswift DLL to copy"
  )
  dir <- withr::local_tempdir()
  copy <- file.path(dir, paste0("package", .Platform$dynlib.ext))
  file.copy(dll, copy)
  record <- file.path(dir, "record.dcf")
  write_record <- .cand_kernel_call("cand_kernel_write_record")
  write_record(record, copy)
  withr::local_options(list(
    sibswift.candidate_kernel_record = record,
    sibswift.candidate_kernel = "auto"
  ))
  calls <- c(build = 0L, meta = 0L, probe = 0L)
  real_build <- .cand_kernel_call("cand_kernel_build")
  real_meta <- .cand_kernel_call("cand_kernel_meta")
  real_probe <- .cand_kernel_call("cand_kernel_ab_match")
  testthat::local_mocked_bindings(
    .cand_kernel_dll_path = function() copy,
    .cand_kernel_build = function(record) {
      calls[["build"]] <<- calls[["build"]] + 1L
      real_build(record)
    },
    .cand_kernel_meta = function() {
      calls[["meta"]] <<- calls[["meta"]] + 1L
      real_meta()
    },
    .cand_kernel_ab_match = function() {
      calls[["probe"]] <<- calls[["probe"]] + 1L
      real_probe()
    },
    .package = test_pkg_name()
  )
  .cand_kernel_reset()
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, c(build = 1L, meta = 1L, probe = 1L))
  # When identity is unchanged the whole record is reused: none of the three
  # readings is recomputed.
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, c(build = 1L, meta = 1L, probe = 1L))

  # Swap the record: changing only a tracing field that does not take part in
  # admission leaves the verdict TRUE, but identity has changed, so the build
  # readings, accumulator format and probe results must all be recomputed
  # together.
  evidence <- unname(read.dcf(record)[1L, "instruction_evidence"])
  altered <- .cand_kernel_record_file(
    record,
    "instruction_evidence",
    if (identical(evidence, "x87")) "unverified" else "x87"
  )
  file.copy(altered, record, overwrite = TRUE)
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, c(build = 2L, meta = 2L, probe = 2L))

  # Swap the `.so`: replace the content at the same path with the same length,
  # then write a matching record for the replaced artifact; the verdict is still
  # TRUE, and the three readings must all be recomputed again together.
  size <- as.numeric(file.size(copy))
  bytes <- readBin(copy, "raw", n = as.integer(size))
  bytes[[1L]] <- as.raw(bitwXor(as.integer(bytes[[1L]]), 1L))
  writeBin(bytes, copy)
  write_record(record, copy)
  expect_true(suppressMessages(.cand_kernel_available_now()))
  expect_identical(calls, c(build = 3L, meta = 3L, probe = 3L))
  .cand_kernel_reset()
})

test_that("a relative record path follows the working directory", {
  good <- .cand_kernel_test_record()
  first <- withr::local_tempdir()
  second <- withr::local_tempdir()
  file.copy(good, file.path(first, "record.dcf"))
  bad <- .cand_kernel_record_file(good, "kernel_sha256", "deadbeef")
  file.copy(bad, file.path(second, "record.dcf"))
  withr::local_options(list(
    sibswift.candidate_kernel_record = "record.dcf",
    sibswift.candidate_kernel = "auto"
  ))
  withr::local_dir(first)
  .cand_kernel_reset()
  .cand_kernel_require()

  # The option value is character for character unchanged while the resolved
  # file differs: the key must record the resolved path.
  withr::local_dir(second)
  expect_false(suppressMessages(.cand_kernel_available_now()))
  .cand_kernel_reset()
})

test_that("the default record path is derived from the loaded library", {
  dll <- file.path(withr::local_tempdir(), "libs", paste0("package", .Platform$dynlib.ext))
  dir.create(dirname(dll), recursive = TRUE)
  withr::local_options(sibswift.candidate_kernel_record = NULL)
  testthat::local_mocked_bindings(
    .cand_kernel_dll_path = function() dll,
    .package = test_pkg_name()
  )
  expected <- file.path(dirname(dll), "candidate-kernel-record.dcf")
  expect_identical(
    .cand_kernel_call("cand_kernel_record_path")(),
    expected
  )
  stat <- .cand_kernel_call("cand_kernel_record_stat")(dll = dll)
  expect_identical(stat$path, expected)
  expect_true(is.na(stat$mtime))
  expect_true(is.na(stat$ctime))
  expect_true(is.na(stat$size))
  .cand_kernel_reset()
})

test_that("an unusable record option does not fall back to the installed record", {
  record_path <- .cand_kernel_call("cand_kernel_record_path")
  withr::local_options(sibswift.candidate_kernel_record = 17)
  expect_identical(record_path(), "")
  withr::local_options(sibswift.candidate_kernel_record = c("a", "b"))
  expect_identical(record_path(), "")
  withr::local_options(sibswift.candidate_kernel_record = NA_character_)
  expect_identical(record_path(), "")
  withr::local_options(sibswift.candidate_kernel_record = "")
  expect_identical(record_path(), "")
  path <- .cand_kernel_test_record()
  withr::local_options(sibswift.candidate_kernel_record = path)
  expect_identical(record_path(), path)
})

test_that("the build record round-trips and rejects mismatches", {
  path <- .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  read_record <- .cand_kernel_call("cand_kernel_record")
  build <- .cand_kernel_call("cand_kernel_build")
  sha256 <- .cand_kernel_call("cand_kernel_sha256")
  dll <- .cand_kernel_call("cand_kernel_dll_path")()

  record <- read_record(path)
  expect_type(record, "list")
  expect_identical(
    record$record_format,
    .cand_kernel_call("cand_kernel_expected")$record_format
  )
  expect_identical(record$kernel_sha256, sha256(dll))
  # The record's four identity fields select exactly the configuration this
  # machine is running, through the package's own matcher.
  expect_length(
    .cand_kernel_call("cand_kernel_id_configs")(list(
      version = record$r_version,
      svn_rev = record$r_svn_rev,
      platform = record$r_platform,
      executable_sha256 = record$r_executable_sha256
    )),
    1L
  )
  # The object's own report of how it was compiled is carried for
  # traceability. It is not an admission condition: the two fields below may
  # say anything, and the build identity is still decided by the four
  # R-identity fields and the digest.
  expect_true(nzchar(record$producer))
  # The producer line is traceability only. A verified R build without debug
  # info would carry the literal "NA", so the -O level check applies only when
  # the object actually reports one.
  if (!identical(record$producer, "NA")) {
    expect_match(record$producer, "-O[0-9s]", perl = TRUE)
  }
  expect_true(record$instruction_evidence %in% c("x87", "unverified"))
  baseline <- build(record = record)
  expect_true(baseline$r_build_id_ok)
  expect_true(baseline$kernel_sha_ok)
  expect_named(baseline, c("r_build_id_ok", "kernel_sha_ok"))

  expect_null(read_record(tempfile()))
  # A foreign format is read as it stands; what matters is that the build
  # comparison rejects it on both checks.
  foreign <- read_record(.cand_kernel_record_file(
    path, "record_format", "some-other-format"
  ))
  expect_identical(foreign$record_format, "some-other-format")
  expect_false(build(record = foreign)$r_build_id_ok)
  expect_false(build(record = foreign)$kernel_sha_ok)

  tampered <- list(
    kernel_sha256 = strrep("0", 64L),
    r_version = "0.0.0",
    r_svn_rev = "0",
    r_platform = "not-a-platform",
    r_executable_sha256 = strrep("0", 64L)
  )
  checks <- c(
    kernel_sha256 = "kernel_sha_ok",
    r_version = "r_build_id_ok",
    r_svn_rev = "r_build_id_ok",
    r_platform = "r_build_id_ok",
    r_executable_sha256 = "r_build_id_ok"
  )
  for (field in names(tampered)) {
    broken <- build(record = read_record(.cand_kernel_record_file(
      path, field, tampered[[field]]
    )))
    expect_false(broken[[checks[[field]]]], info = field)
  }
  # The traceability fields are not admission conditions: changing either one
  # leaves both build checks exactly as they were.
  for (field in c("producer", "instruction_evidence")) {
    unchanged <- build(record = read_record(.cand_kernel_record_file(
      path, field, "anything at all"
    )))
    expect_identical(unchanged, baseline, info = field)
  }

  absent <- build(record = NULL)
  expect_false(absent$r_build_id_ok)
  expect_false(absent$kernel_sha_ok)

  two_rows <- read.dcf(path)
  doubled <- tempfile(fileext = ".dcf")
  write.dcf(rbind(two_rows, two_rows), file = doubled)
  expect_null(read_record(doubled))
})

# More than one verified configuration may be registered (the proof machine's R
# 4.5.2 and the timing machine's R 4.5.3). Each has to stand on its own: a
# record is only admitted when it belongs to the configuration this machine is
# running, never to whichever entry happens to be first in the list.
test_that("each verified configuration is complete and selects only itself", {
  expected <- .cand_kernel_call("cand_kernel_expected")
  identity_configs <- .cand_kernel_call("cand_kernel_id_configs")
  configs <- expected$configurations
  expect_gte(length(configs), 1L)
  for (config in configs) {
    identity <- list(
      version = config$r_version,
      svn_rev = config$r_svn_rev,
      platform = config$r_platform,
      executable_sha256 = config$r_executable_sha256
    )
    matched <- identity_configs(identity)
    expect_length(matched, 1L)
    expect_identical(matched[[1L]]$r_version, config$r_version)
    # One wrong identity field anywhere selects no configuration at all: the
    # four fields are compared together, not any-one-of.
    for (field in names(identity)) {
      wrong <- identity
      wrong[[field]] <- if (field == "executable_sha256") {
        strrep("0", 64L)
      } else {
        paste0(identity[[field]], "-not-verified")
      }
      expect_length(identity_configs(wrong), 0L)
    }
  }
})

test_that("a record from another verified configuration is not admitted here", {
  path <- .cand_kernel_local_record()
  build <- .cand_kernel_call("cand_kernel_build")
  record <- .cand_kernel_call("cand_kernel_record")(path)
  identity <- .cand_kernel_call("cand_kernel_r_identity")()
  matches <- .cand_kernel_call("cand_kernel_id_matches")
  configs <- .cand_kernel_call("cand_kernel_expected")$configurations
  here <- vapply(
    configs,
    function(config) matches(identity, config),
    logical(1L)
  )
  expect_lte(sum(here), 1L)
  for (index in seq_along(configs)) {
    config <- configs[[index]]
    spliced <- record
    spliced$r_version <- config$r_version
    spliced$r_svn_rev <- config$r_svn_rev
    spliced$r_platform <- config$r_platform
    spliced$r_executable_sha256 <- config$r_executable_sha256
    checked <- build(record = spliced)
    expect_identical(checked$r_build_id_ok, here[[index]],
                     info = config$r_version)
  }
})

# ---------------------------------------------------------------------------
# Real installs: the record comes from the built product, and a relaxed
# option reaching the compiler still installs with the native entry disabled
# ---------------------------------------------------------------------------

# A minimal package that installs the real record code and the real install
# hook, without the rest of sibswift. It compiles only the candidate kernel.
.cand_kernel_temp_package <- function(source_dir) {
  package <- file.path(tempfile("cand-kernel-install-"), "sibswiftkerneltest")
  dir.create(file.path(package, "R"), recursive = TRUE)
  dir.create(file.path(package, "src"), recursive = TRUE)
  description <- c(
    "Package: sibswiftkerneltest",
    "Type: Package",
    "Title: Candidate Kernel Install Probe",
    "Version: 0.0.1",
    "Author: Install Probe",
    "Maintainer: Install Probe <probe@example.com>",
    "Description: A minimal package that exercises the candidate kernel",
    "    install hook without the rest of sibswift.",
    "License: MIT",
    "Encoding: UTF-8",
    "NeedsCompilation: yes"
  )
  writeLines(description, file.path(package, "DESCRIPTION"))
  writeLines("", file.path(package, "NAMESPACE"))
  file.copy(
    file.path(source_dir, "R", "candidate_kernel.R"),
    file.path(package, "R", "candidate_kernel.R")
  )
  for (name in c(
    "kernels.cpp", "install.libs.R", "Makevars", "Makevars.win"
  )) {
    from <- file.path(source_dir, "src", name)
    if (file.exists(from)) file.copy(from, file.path(package, "src", name))
  }
  # A probe-only registration file. The production `init.c` registers every
  # native entry point, including symbols from translation units this probe
  # does not compile, so loading its shared object would fail. Registering the
  # candidate entries alone lets the tests load the probe DLL and read the
  # compile-time flag that `kernels.cpp` actually produced.
  writeLines(c(
    "#include <R.h>",
    "#include <Rinternals.h>",
    "#include <R_ext/Rdynload.h>",
    "",
    "extern SEXP candidate_ld_meta_cpp(void);",
    "extern SEXP candidate_fp_env_cpp(void);",
    "extern SEXP sibswift_compile_fp_safe_cpp(void);",
    "extern SEXP candidate_reduce_cpp(SEXP, SEXP, SEXP, SEXP);",
    "extern SEXP candidate_reduce_batch_cpp(SEXP, SEXP, SEXP, SEXP, SEXP);",
    "",
    "static const R_CallMethodDef CallEntries[] = {",
    "  {\"candidate_ld_meta_cpp\", (DL_FUNC) &candidate_ld_meta_cpp, 0},",
    "  {\"candidate_fp_env_cpp\", (DL_FUNC) &candidate_fp_env_cpp, 0},",
    "  {\"sibswift_compile_fp_safe_cpp\", (DL_FUNC) &sibswift_compile_fp_safe_cpp, 0},",
    "  {\"candidate_reduce_cpp\", (DL_FUNC) &candidate_reduce_cpp, 4},",
    "  {\"candidate_reduce_batch_cpp\", (DL_FUNC) &candidate_reduce_batch_cpp, 5},",
    "  {NULL, NULL, 0}",
    "};",
    "",
    "void R_init_sibswiftkerneltest(DllInfo *dll) {",
    "  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);",
    "  R_useDynamicSymbols(dll, FALSE);",
    "}"
  ), file.path(package, "src", "init.c"))
  package
}

# Installs the probe package into a fresh library. `makevars` is always passed
# as `R_MAKEVARS_USER`, so the machine's own `~/.R/Makevars` cannot decide the
# outcome of the regression; the normal install passes an empty file. Every
# install is `--preclean`: the probe package is reused between installs, and a
# stale object would otherwise carry the previous compile's options.
.cand_kernel_install <- function(package, makevars, strip = FALSE) {
  library <- tempfile("cand-kernel-lib-")
  dir.create(library)
  args <- c(
    "CMD", "INSTALL", "--no-docs", "--no-help",
    "--no-byte-compile", "--no-test-load", "--preclean", "-l", library
  )
  if (strip) args <- c(args, "--strip")
  args <- c(args, package)
  output <- suppressWarnings(system2(
    file.path(R.home("bin"), "R"),
    args,
    stdout = TRUE,
    stderr = TRUE,
    env = c(
      "R_TESTS=",
      "R_PROFILE_USER=",
      paste0("R_MAKEVARS_USER=", makevars)
    )
  ))
  status <- attr(output, "status")
  found <- c(
    file.path(
      library, "sibswiftkerneltest", "libs", "candidate-kernel-record.dcf"
    ),
    Sys.glob(file.path(
      library, "sibswiftkerneltest", "libs", "*",
      "candidate-kernel-record.dcf"
    ))
  )
  list(
    status = if (is.null(status)) 0L else as.integer(status),
    output = output,
    library = library,
    record = found[file.exists(found)]
  )
}

# Reads the compile-time admission fact from the just-installed probe package,
# not from the sibswift DLL already loaded by this test session.
.cand_kernel_installed_fp_safe <- function(installed) {
  libs <- list.files(
    file.path(installed$library, "sibswiftkerneltest", "libs"),
    pattern = "\\.so$", full.names = TRUE
  )
  testthat::expect_length(libs, 1L)
  dll <- dyn.load(libs)
  on.exit(dyn.unload(dll[["path"]]), add = TRUE)
  isTRUE(.Call(
    "sibswift_compile_fp_safe_cpp",
    PACKAGE = dll[["name"]]
  ))
}

test_that("a real install writes an admissible record, with and without strip", {
  source_dir <- .cand_kernel_source_dir()
  testthat::skip_if(is.na(source_dir), "the package source tree is not available")
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "real-install admission is a verified-configuration regression"
  )
  .cand_kernel_skip_tools()

  package <- .cand_kernel_temp_package(source_dir)
  empty <- tempfile(fileext = ".mk")
  writeLines(character(0), empty)
  build <- .cand_kernel_call("cand_kernel_build")
  identity <- .cand_kernel_call("cand_kernel_r_identity")()
  expected <- .cand_kernel_call("cand_kernel_expected")

  for (strip in c(FALSE, TRUE)) {
    installed <- .cand_kernel_install(package, empty, strip = strip)
    info <- if (strip) "strip" else "normal"
    expect_identical(installed$status, 0L, info = info)
    expect_identical(length(installed$record), 1L, info = info)
    record <- .cand_kernel_call("cand_kernel_record")(installed$record)
    expect_identical(record$record_format, expected$record_format,
                     info = info)
    expect_identical(record$r_version, identity$version, info = info)
    expect_identical(record$r_svn_rev, identity$svn_rev, info = info)
    expect_identical(record$r_platform, identity$platform, info = info)
    expect_identical(
      record$r_executable_sha256, identity$executable_sha256, info = info
    )
    # The digest is taken from the file as it ends up, so a `--strip` install
    # records the stripped object and still matches.
    built <- list.files(
      dirname(installed$record), pattern = "\\.so$", full.names = TRUE
    )
    expect_identical(length(built), 1L, info = info)
    expect_match(built, "\\.so$", info = info)
    expect_identical(
      record$kernel_sha256,
      .cand_kernel_call("cand_kernel_sha256")(built),
      info = info
    )
    # The two traceability fields are written by the install hook; the
    # instruction evidence is read before a possible strip.
    expect_true(nzchar(record$producer), info = info)
    if (!identical(record$producer, "NA")) {
      expect_match(record$producer, "-O[0-9s]", perl = TRUE, info = info)
    }
    expect_true(record$instruction_evidence %in% c("x87", "unverified"),
                info = info)
    expect_true(build(record = record)$r_build_id_ok, info = info)
  }
})

test_that("a real install continues when include injects a relaxed flag", {
  source_dir <- .cand_kernel_source_dir()
  testthat::skip_if(is.na(source_dir), "the package source tree is not available")
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "real-install admission is a verified-configuration regression"
  )

  package <- .cand_kernel_temp_package(source_dir)
  # The exact shape the review reproduced: the user Makevars only includes
  # another file, and the relaxed flag arrives through that include. The
  # package must still install; the compiled entry point stays disabled and
  # the R implementation remains responsible for correctness.
  included <- tempfile(fileext = ".mk")
  writeLines("CXXFLAGS += -ffast-math", included)
  makevars <- tempfile(fileext = ".mk")
  writeLines(paste0("include ", included), makevars)

  installed <- .cand_kernel_install(package, makevars)
  expect_identical(installed$status, 0L)
  expect_false(any(grepl(
    "forbidden reassociation flags",
    installed$output, fixed = TRUE
  )))
  expect_false(.cand_kernel_installed_fp_safe(installed))
  expect_length(installed$record, 1L)
})

test_that("a forced include in either spelling installs and is admitted", {
  source_dir <- .cand_kernel_source_dir()
  testthat::skip_if(is.na(source_dir), "the package source tree is not available")
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "real-install admission is a verified-configuration regression"
  )
  .cand_kernel_skip_tools()

  package <- .cand_kernel_temp_package(source_dir)
  header <- tempfile(fileext = ".h")
  writeLines(
    c(
      "#pragma message(\"ADMISSION_HEADER_TEST\")",
      "#define ADMISSION_HEADER_TEST 1"
    ),
    header
  )
  # Both spellings GCC accepts for a forced include whose value is attached to
  # the option. Under the behaviour-only contract the spelling no longer
  # decides anything: the build is judged from the product, so a harmless
  # header is admitted whichever way it is named, and the probe battery is the
  # only thing that speaks about the arithmetic.
  spellings <- c(
    joined = paste0("-include", header),
    preprocessor = paste0("-Wp,-include,", header)
  )
  expected <- .cand_kernel_call("cand_kernel_expected")
  identity <- .cand_kernel_call("cand_kernel_r_identity")()
  for (name in names(spellings)) {
    makevars <- tempfile(fileext = ".mk")
    writeLines(paste0("CXXFLAGS += ", spellings[[name]]), makevars)
    installed <- .cand_kernel_install(package, makevars)
    expect_identical(installed$status, 0L, info = name)
    # The header carries a `#pragma message`, so this proves the compiler
    # actually read it through this spelling; a toolchain that silently
    # dropped `-include` would fail here instead of passing as "admitted".
    expect_true(any(grepl(
      "ADMISSION_HEADER_TEST", installed$output, fixed = TRUE
    )), info = name)
    expect_identical(length(installed$record), 1L, info = name)
    record <- .cand_kernel_call("cand_kernel_record")(installed$record)
    expect_identical(record$record_format, expected$record_format,
                     info = name)
    expect_identical(record$r_version, identity$version, info = name)
    expect_identical(record$r_svn_rev, identity$svn_rev, info = name)
    expect_identical(record$r_platform, identity$platform, info = name)
    expect_identical(
      record$r_executable_sha256, identity$executable_sha256,
      info = name
    )
    # The digest is of the shared object that install produced, taken from
    # the file itself rather than from the command that built it.
    built <- list.files(
      dirname(installed$record), pattern = "\\.so$", full.names = TRUE
    )
    expect_identical(length(built), 1L, info = name)
    expect_identical(
      record$kernel_sha256,
      .cand_kernel_call("cand_kernel_sha256")(built),
      info = name
    )
    expect_true(
      .cand_kernel_call("cand_kernel_build")(record = record)$r_build_id_ok,
      info = name
    )
  }
})

test_that("a response file that injects a relaxed flag still installs", {
  source_dir <- .cand_kernel_source_dir()
  testthat::skip_if(is.na(source_dir), "the package source tree is not available")
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "real-install admission is a verified-configuration regression"
  )

  package <- .cand_kernel_temp_package(source_dir)
  # GCC expands `@file` during compilation, so the flag is in the compiler's
  # own option set even though no printed command carries it. The package still
  # installs; the compiled entry point must remain disabled, with the R path
  # responsible for correctness.
  response <- tempfile(fileext = ".rsp")
  writeLines("-ffast-math", response)
  makevars <- tempfile(fileext = ".mk")
  writeLines(paste0("CXXFLAGS += @", response), makevars)

  installed <- .cand_kernel_install(package, makevars)
  expect_identical(installed$status, 0L)
  expect_false(any(grepl("forbidden reassociation flags", installed$output, fixed = TRUE)))
  expect_false(.cand_kernel_installed_fp_safe(installed))
  expect_length(installed$record, 1L)
})

# ---------------------------------------------------------------------------
# Public candidate function: background stays in R, kernel and R agree
# ---------------------------------------------------------------------------

test_that("the candidate function agrees between the kernel and pure R", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  candidate <- .cand_kernel_call("candidate_from_cache")
  withr::local_seed(9090L)
  n_marker <- 7L
  # The report's section 8.6 counterexample: reducing c(-1, -2^-53) gives -1,
  # and adding the -2^-53 background in R also gives -1; folding the
  # background into the long double accumulator would give -1 - 2^-52 and
  # change the marginal. The second state carries that background.
  cache <- .cand_kernel_cache(
    n_marker, 2L,
    round(stats::runif(n_marker * 16L * 2L, -2, 2), 3),
    sample(c(TRUE, FALSE), n_marker * 16L * 2L, TRUE)
  )
  for (state in 1:2) {
    cache$contribution[, 1L, state] <- c(-1, -2^-53, 0, 0, 0, 0, 0)
  }
  spec <- list(
    state = rbind(c(TRUE, TRUE), c(FALSE, TRUE)),
    state_count = 2L,
    state_log_prior = c(0, 0),
    weighted_background = c(-2^-53, 0),
    background_loglik = -1
  )
  sire <- sample(c(0, 1, NA), n_marker, replace = TRUE)
  dam <- sample(c(0, 1, NA), n_marker, replace = TRUE)
  background <- c(0, -2^-53)

  run <- function(backend, state_background) {
    withr::with_options(
      list(sibswift.candidate_kernel = backend),
      candidate(cache, spec, sire, dam, state_background = state_background)
    )
  }
  for (state_background in list(NULL, background)) {
    reference <- run("R", state_background)
    .cand_kernel_reset()
    compiled <- run("auto", state_background)
    label <- if (is.null(state_background)) "NULL background" else "explicit"
    expect_identical(compiled, reference, info = label)
    expect_identical(
      serialize(compiled, NULL), serialize(reference, NULL),
      info = label
    )
  }
  expect_gt(.cand_kernel_cpp_calls(), 0L)
})

# ---------------------------------------------------------------------------
# Serial and family-level parallel checks
# ---------------------------------------------------------------------------

.cand_kernel_check_fixture <- function(n_families = 2L, n_snps = 100L,
                                       n_ref_sibs = 2L, seed = 5150L) {
  sim <- simulate_sibswift_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = n_ref_sibs,
    n_unknown = 0L,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  )
  list(genotype = sim$genotype, parents = sim$parents, ref_sibs = sim$ref_sibs)
}

.cand_kernel_check_run <- function(fixture, n_cores) {
  suppressMessages(sibswift_check_references(
    fixture$genotype, fixture$parents, fixture$ref_sibs,
    n_cores = n_cores
  ))
}

.cand_kernel_drop_run <- function(x) {
  x$params$n_cores <- NULL
  x$params$n_cores_requested <- NULL
  x
}

test_that("serial and family-level parallel checks agree bitwise", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  skip_without_fork()
  fixture <- .cand_kernel_check_fixture()
  .cand_kernel_reset()
  serial <- .cand_kernel_check_run(fixture, 1L)
  used <- .cand_kernel_cpp_calls()
  expect_gt(used, 0L)
  lanes <- test_lanes(2L)
  parallel <- .cand_kernel_check_run(fixture, lanes)
  kept_parallel <- .cand_kernel_drop_run(parallel)
  kept_serial <- .cand_kernel_drop_run(serial)
  expect_identical(kept_parallel, kept_serial)
  expect_identical(
    serialize(kept_parallel, NULL), serialize(kept_serial, NULL)
  )
})

# ---------------------------------------------------------------------------
# The two switches travel with the dispatch
# ---------------------------------------------------------------------------

test_that("the candidate kernel switches travel with the dispatch", {
  record <- .cand_kernel_local_record()
  withr::local_options(sibswift.candidate_kernel = "R")

  # The socket backend is asked what it was handed instead of starting a real
  # cluster: a cluster costs seconds and would only re-test `parallel`'s own
  # transport. The worker-side half of the handoff is the next test.
  captured <- NULL
  testthat::local_mocked_bindings(
    .parallel_can_fork = function() FALSE,
    .parallel_psock = function(jobs, fun, jit_level, score_backend, wrap,
                                    candidate = NULL) {
      captured <<- candidate
      list(
        value = lapply(jobs, function(job) {
          list(
            block = job$block,
            value = lapply(job$values, fun),
            warnings = list()
          )
        }),
        workers = length(jobs)
      )
    },
    .package = test_pkg_name()
  )
  expect_identical(.parallel_map(1:2, identity, 2L), as.list(1:2))
  expect_identical(captured, list(kernel = "R", record = record))
})

test_that("a worker applies the master's switches before its first task", {
  record <- .cand_kernel_test_record()
  withr::local_options(sibswift.candidate_kernel = "auto")
  worker <- .cand_kernel_call("parallel_worker")
  # The worker writes into the package's process-wide state; a test that calls
  # it directly has to put that state back, or a later parallel test would find
  # itself inside a worker and refuse to dispatch.
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  old_in_worker <- state$in_worker
  old_backend <- state$score_backend
  jit <- compiler::enableJIT(-1L)
  withr::defer({
    state$in_worker <- old_in_worker
    state$score_backend <- old_backend
    compiler::enableJIT(jit)
  })

  seen <- function(i) {
    list(
      kernel = getOption("sibswift.candidate_kernel", "auto"),
      record = getOption("sibswift.candidate_kernel_record", NULL)
    )
  }
  job <- list(block = 1L, values = list(1L))
  result <- worker(
    job, seen, jit, NULL, FALSE, list(kernel = "R", record = record)
  )
  expect_identical(result$value[[1L]], list(kernel = "R", record = record))
  # A switch the master did not set is left unset here, not left at a default
  # this session happened to carry: the two paths have to make the same choice.
  result <- worker(
    job, function(i) getOption("sibswift.candidate_kernel_record"), jit, NULL, FALSE,
    list(kernel = "auto", record = NULL)
  )
  expect_null(result$value[[1L]])
})

test_that("a worker runs its first reduction in the kernel", {
  record <- .cand_kernel_test_record()
  withr::local_options(list(
    sibswift.candidate_kernel = "auto",
    sibswift.candidate_kernel_record = record
  ))
  .cand_kernel_reset()
  .cand_kernel_require()
  worker <- .cand_kernel_call("parallel_worker")
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  old_in_worker <- state$in_worker
  old_backend <- state$score_backend
  jit <- compiler::enableJIT(-1L)
  withr::defer({
    state$in_worker <- old_in_worker
    state$score_backend <- old_backend
    compiler::enableJIT(jit)
  })
  reduce_once <- function(i) {
    cache <- .cand_kernel_cache(
      3L, 2L, as.numeric(1:96) / 3, rep(TRUE, 96)
    )
    invisible(.cand_kernel_call("cand_kernel_reduce")(
      cache$contribution, cache$effective, c(1L, 5L, 16L), 2L
    ))
    .cand_kernel_cpp_calls()
  }
  job <- list(block = 1L, values = list(1L))
  result <- worker(
    job, reduce_once, jit, NULL, FALSE, list(kernel = "auto", record = record)
  )
  # The child-process entry does not merely write the two switches back: it
  # really sends the reduction into the kernel under those switches.
  expect_identical(result$value[[1L]], 1L)
})

test_that("fork workers run the reduction in the kernel", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  skip_without_fork()
  lanes <- test_lanes(2L)
  testthat::skip_if(
    lanes < 2L,
    "this test needs two real workers, and this session may run only one"
  )
  counts <- .cand_kernel_call("parallel_map")(
    1:2,
    function(i) {
      cache <- .cand_kernel_cache(
        2L, 2L, as.numeric(1:64), rep(TRUE, 64)
      )
      invisible(.cand_kernel_call("cand_kernel_reduce")(
        cache$contribution, cache$effective, c(1L, 9L), 2L
      ))
      .cand_kernel_cpp_calls()
    },
    lanes
  )
  # Each fork child decides qualification itself from the switches sent by the
  # main process, and each ran the kernel once.
  expect_identical(counts, list(1L, 1L))
})

# ---------------------------------------------------------------------------
# Whole public entry on real data (requested explicitly by environment)
#
# Set AAPA_CANDIDATE_KERNEL_REALDATA_CLEAN to a clean input directory with
# genotype_qc.csv, population_af.csv, candidate_parents.csv, ref_sibs.csv and
# registered_parents.csv. The test runs the whole ref_check twice, once on the
# pure R path and once on the kernel, and compares the complete object
# bitwise. It is skipped in ordinary runs.
# ---------------------------------------------------------------------------

test_that("the whole public ref_check agrees between the kernel and pure R", {
  clean <- Sys.getenv("AAPA_CANDIDATE_KERNEL_REALDATA_CLEAN", "")
  skip_if_not(
    nzchar(clean) && dir.exists(clean),
    "set AAPA_CANDIDATE_KERNEL_REALDATA_CLEAN to run the real-data comparison"
  )
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()

  genotype <- read_genotype(file.path(clean, "genotype_qc.csv"))
  afdf <- data.table::fread(
    file.path(clean, "population_af.csv"),
    data.table = FALSE
  )
  af <- stats::setNames(afdf$af, afdf$marker_id)
  candidates <- read_candidate_parents(
    file.path(clean, "candidate_parents.csv"),
    genotype
  )
  ref_sibs <- read_ref_sibs(file.path(clean, "ref_sibs.csv"), genotype)
  registered <- data.table::fread(
    file.path(clean, "registered_parents.csv"),
    data.table = FALSE
  )
  registered$family_id <- as.character(registered$family_id)
  registered$sire_id <- as.character(registered$sire_id)
  registered$dam_id <- as.character(registered$dam_id)

  ref_check <- function(backend) {
    withr::with_options(
      list(sibswift.candidate_kernel = backend),
      sibswift_check_references(
        genotype = genotype,
        parents = registered,
        ref_sibs = ref_sibs,
        error_rate = 0.001,
        population_af = af,
        candidate_parents = candidates,
        n_cores = 1L
      )
    )
  }
  reference <- ref_check("R")
  .cand_kernel_reset()
  compiled <- ref_check("auto")
  expect_gt(.cand_kernel_cpp_calls(), 0L)
  expect_identical(compiled, reference)
  expect_identical(serialize(compiled, NULL), serialize(reference, NULL))
})

# ---------------------------------------------------------------------------
# Bounded batch reduction (H1')
#
# The batch kernel replaces only the reduction step of
# `.candidate_from_cache()`: candidate order, the background addition and
# every later decision are unchanged. Admission is decided once per batch entry;
# nothing about a batch survives the return to R.
#
# Comparison rule: the same three layers as the per-candidate kernel --
# structure, exact `identical()`, raw bytes -- with the documented NA quiet-bit
# difference on `effective` reported rather than folded away.
# ---------------------------------------------------------------------------

.cb_entry <- function() .cand_kernel_call("cand_reduce_batch")
.cb_limit <- function() .cand_kernel_call("cand_batch_limit")
.cb_segments <- function() .cand_kernel_call("cand_batch_segments")
.cb_plan <- function() .cand_kernel_call("cand_batch_plan")
.cb_batch_cpp <- function() {
  .cand_kernel_native("candidate_reduce_batch_cpp")
}

.cb_batch_calls <- function() {
  value <- .cand_kernel_call("cand_kernel_status")()$batch_calls
  if (is.null(value)) 0L else as.integer(value)
}

# One cache and a set of candidate pairs. Values stay inside a range where the
# long double accumulator and R's double summation agree; the constructions
# where they do not are built by `.cb_pattern()` below and compared against the
# per-candidate kernel only.
.cb_fixture <- function(n_marker, n_state, n_batch, seed = 24680L) {
  withr::local_seed(seed)
  size <- n_marker * 16L * n_state
  values <- round(stats::runif(size, -6, 2), 3)
  effective <- sample(c(TRUE, FALSE), size, replace = TRUE)
  if (size > 0L) {
    values[sample.int(size, max(1L, size %/% 40L))] <- NA_real_
    effective[sample.int(size, max(1L, size %/% 25L))] <- NA
  }
  parent <- lapply(seq_len(n_batch), function(i) {
    sample.int(16L, n_marker, replace = TRUE)
  })
  list(
    contribution = array(values, dim = c(n_marker, 16L, n_state)),
    effective = array(effective, dim = c(n_marker, 16L, n_state)),
    parent = parent,
    n_state = n_state
  )
}

.cb_reference <- function(fixture) {
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  lapply(fixture$parent, function(index) {
    reduce(fixture$contribution, fixture$effective, index, fixture$n_state)
  })
}

.cb_r_reference <- function(fixture) {
  lapply(fixture$parent, function(index) {
    .cand_kernel_r_reduce(
      fixture$contribution, fixture$effective, index, fixture$n_state
    )
  })
}

# Row `i` of the batch answer is candidate `i`, in the order the caller asked.
.cb_compare <- function(observed, references, info = NULL) {
  n_state <- length(references[[1L]]$loglik)
  dims <- c(length(references), n_state)
  testthat::expect_identical(dim(observed$loglik), dims, info = info)
  testthat::expect_identical(dim(observed$effective), dims, info = info)
  for (i in seq_along(references)) {
    .cand_kernel_check_reduction(
      references[[i]],
      list(
        loglik = observed$loglik[i, ],
        effective = observed$effective[i, ]
      ),
      info = paste0(info, " candidate ", i)
    )
  }
  invisible(NULL)
}

.cb_split <- function(fixture, width) {
  entry <- .cb_entry()
  starts <- seq.int(1L, length(fixture$parent), by = width)
  rows <- lapply(starts, function(start) {
    selected <- start:min(start + width - 1L, length(fixture$parent))
    entry(
      fixture$contribution, fixture$effective,
      fixture$parent[selected], fixture$n_state
    )
  })
  list(
    loglik = do.call(rbind, lapply(rows, `[[`, "loglik")),
    effective = do.call(rbind, lapply(rows, `[[`, "effective"))
  )
}

# Every observation column carries `pattern` in marker order, so the parent
# index only chooses which copy to read and the accumulated order is the order
# of the pattern. The two indices visit the markers forwards and backwards.
.cb_pattern <- function(pattern, n_state, effective = TRUE) {
  n_marker <- length(pattern)
  values <- array(0, dim = c(n_marker, 16L, n_state))
  flags <- array(effective, dim = c(n_marker, 16L, n_state))
  for (s in seq_len(n_state)) {
    values[, , s] <- pattern
    flags[, , s] <- effective
  }
  list(
    contribution = values,
    effective = flags,
    parent = list(seq_len(n_marker), rev(seq_len(n_marker))),
    n_state = as.integer(n_state)
  )
}

.cb_from_hex <- function(hex) {
  bytes <- substring(hex, seq(1, 15, 2), seq(2, 16, 2))
  readBin(
    as.raw(strtoi(bytes, 16L)), "double",
    n = 1L, size = 8L, endian = "little"
  )
}

# The comparison the acceptance script has to be able to fail on: raw bytes
# for `loglik`, strict value equality without NA normalization for
# `effective`, no tolerance anywhere.
.cb_same <- function(left, right) {
  identical(
    .cand_kernel_bytes(left$loglik),
    .cand_kernel_bytes(right$loglik)
  ) && identical(
    left$effective, right$effective,
    num.eq = FALSE, single.NA = FALSE
  )
}

.cb_fp <- function() .cand_kernel_call("cand_kernel_fp_env")()
.cb_fp_vector <- function() {
  .cand_kernel_call("cand_kernel_fp_vector")(.cb_fp())
}

test_that("a bounded batch reproduces every per-candidate result byte for byte", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(9L, 3L, 7L)
  kernel <- .cb_reference(fixture)
  r_path <- .cb_r_reference(fixture)
  .cand_kernel_reset()
  observed <- .cb_entry()(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  )
  expect_named(observed, c("loglik", "effective"))
  .cb_compare(observed, kernel, info = "per candidate")
  .cb_compare(observed, r_path, info = "pure R")
  # One row per candidate, one physical batch.
  expect_identical(.cand_kernel_cpp_calls(), 7L)
  expect_identical(.cb_batch_calls(), 1L)
})

test_that("a batch split at any width keeps the original candidate order", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(11L, 2L, 13L)
  whole <- .cb_split(fixture, 13L)
  for (width in c(1L, 2L, 5L, 6L, 12L)) {
    split <- .cb_split(fixture, width)
    label <- paste("width", width)
    expect_identical(
      .cand_kernel_bytes(split$loglik),
      .cand_kernel_bytes(whole$loglik),
      info = label
    )
    expect_identical(
      split$effective, whole$effective, info = label
    )
  }
  .cand_kernel_reset()
  .cand_kernel_require()
  .cb_split(fixture, 5L)
  # 13 candidates over widths of 5 = three batches; rows are counted per
  # candidate, batches per published call.
  expect_identical(.cand_kernel_cpp_calls(), 13L)
  expect_identical(.cb_batch_calls(), 3L)
})

test_that("the batch width is bounded by memory and by the candidate count", {
  limit <- .cb_limit()
  expect_identical(limit(1L, 1L), 1024L)
  expect_identical(limit(10209L, 1L), 410L)
  expect_identical(limit(10209L, 2L), 410L)
  expect_identical(limit(0L, 0L), 1024L)
  # Every width keeps one candidate's index and its two output columns inside
  # the 16 MiB budget, and never exceeds the 1024-candidate cap.
  for (n_marker in c(1L, 97L, 10209L)) {
    for (n_state in c(1L, 2L, 7L)) {
      width <- limit(n_marker, n_state)
      expect_lte(width, 1024L)
      expect_lte(width * (4 * n_marker + 16 * n_state), 16 * 1024^2)
      expect_gte(width, 1L)
    }
  }
  # Anything that is not a non-negative whole number has no width at all.
  expect_identical(limit(NA_integer_, 1L), 0L)
  expect_identical(limit(1L, NA_integer_), 0L)
  expect_identical(limit(-1L, 1L), 0L)
  expect_identical(limit(1L, Inf), 0L)
  expect_identical(limit(1.5, 1L), 0L)
  expect_identical(limit("1", 1L), 0L)

  segments <- .cb_segments()
  expect_identical(segments(10L, 3L), list(1:3, 4:6, 7:9, 10L))
  expect_identical(segments(3L, 1024L), list(1:3))
  expect_identical(segments(1L, 1L), list(1L))
  expect_identical(segments(0L, 3L), list())
  expect_identical(segments(NA_integer_, 3L), list())
  expect_identical(segments(3L, 0L), list())
  expect_identical(segments(3L, NA_integer_), list())

  # The plan the two scoring call sites use. When no width can be derived it
  # falls back to one segment rather than an empty list: an empty plan would
  # score zero candidates and report them as if they had been scored.
  plan <- .cb_plan()
  expect_identical(plan(10L, 9L, 3L), segments(10L, limit(9L, 3L)))
  expect_identical(plan(3L, NA_real_, 1L), list(1:3))
  expect_identical(plan(3L, 1L, Inf), list(1:3))
  expect_identical(plan(3L, 1L, -1L), list(1:3))
  expect_identical(plan(0L, 1L, 1L), list())
  # A candidate count that is not a number produces no segment rather than a
  # plan built from an unknown count.
  expect_identical(plan(NA_integer_, 1L, 1L), list())
})

test_that("the batch request keeps the K1 range judgement in the entry", {
  request <- .cand_kernel_call("cand_batch_request_ok")
  range_ok <- .cand_kernel_call("cand_kernel_range_ok")
  # Every shape the batch entry accepts is inside the per-candidate range
  # judgement too. The batch's own shape checks sit beside that judgement
  # rather than replacing it.
  for (n_marker in c(1L, 2L, 97L)) {
    for (n_state in c(1L, 3L)) {
      small <- .cb_fixture(n_marker, n_state, 2L)
      expect_identical(
        request(small$contribution, small$effective, small$parent, n_state),
        range_ok(n_marker, n_state),
        info = paste("markers", n_marker, "states", n_state)
      )
    }
  }
  # Forcing the range judgement to refuse turns the same otherwise valid
  # request off: the entry asks it, rather than replicating an approximation.
  fixture <- .cb_fixture(4L, 2L, 3L)
  expect_true(request(
    fixture$contribution, fixture$effective, fixture$parent, 2L
  ))
  testthat::local_mocked_bindings(
    .cand_kernel_range_ok = function(n_marker, n_state) FALSE,
    .package = test_pkg_name()
  )
  expect_false(request(
    fixture$contribution, fixture$effective, fixture$parent, 2L
  ))
})

test_that("a batch runs at one candidate and refuses one past the width", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  entry <- .cb_entry()
  limit <- .cb_limit()(1L, 1L)
  fixture <- .cb_fixture(1L, 1L, limit + 1L)
  base <- list(
    contribution = fixture$contribution,
    effective = fixture$effective,
    n_state = 1L
  )
  run <- function(n) {
    do.call(entry, c(base, list(parents = fixture$parent[seq_len(n)])))
  }
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(run(limit + 1L))
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
  expect_identical(nrow(run(limit)$loglik), limit)
  expect_identical(nrow(run(limit - 1L)$loglik), limit - 1L)
  expect_identical(nrow(run(1L)$loglik), 1L)
  expect_null(do.call(entry, c(base, list(parents = list()))))
  expect_identical(.cb_batch_calls(), before_batch + 3L)

  # The same boundary on a width that comes from the memory budget rather than
  # the 1024-candidate cap.
  large <- .cb_fixture(10209L, 1L, 411L)
  wide <- list(
    contribution = large$contribution,
    effective = large$effective,
    n_state = 1L
  )
  expect_null(do.call(entry, c(wide, list(parents = large$parent))))
  out <- do.call(entry, c(wide, list(parents = large$parent[1:410])))
  expect_identical(dim(out$loglik), c(410L, 1L))
  one <- .cand_kernel_call("cand_kernel_reduce")(
    large$contribution, large$effective, large$parent[[1L]], 1L
  )
  expect_identical(.cand_kernel_bytes(out$loglik[1L, ]),
                   .cand_kernel_bytes(one$loglik))
})

test_that("empty marker axes and single markers keep their shapes", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  entry <- .cb_entry()
  empty <- .cb_fixture(0L, 2L, 3L)
  observed <- entry(
    empty$contribution, empty$effective, empty$parent, empty$n_state
  )
  expect_identical(dim(observed$loglik), c(3L, 2L))
  .cb_compare(observed, .cb_reference(empty), info = "no markers")
  .cb_compare(observed, .cb_r_reference(empty), info = "no markers, R")
  # A sum over no markers starts at +0 and counts nothing.
  expect_identical(.cand_kernel_hex(observed$loglik),
                   rep("0000000000000000", 6L))
  expect_identical(as.integer(observed$effective), rep(0L, 6L))

  single <- .cb_fixture(1L, 3L, 5L, seed = 13579L)
  observed <- entry(
    single$contribution, single$effective, single$parent, single$n_state
  )
  .cb_compare(observed, .cb_reference(single), info = "one marker")
  .cb_compare(observed, .cb_r_reference(single), info = "one marker, R")
})

test_that("the batch reduction covers small, odd and large state axes", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  entry <- .cb_entry()
  for (n_state in c(1L, 2L, 3L, 5L, 16L)) {
    fixture <- .cb_fixture(6L, n_state, 4L, seed = 1000L + n_state)
    observed <- entry(
      fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
    )
    .cb_compare(observed, .cb_reference(fixture),
                info = paste("states", n_state))
    .cb_compare(observed, .cb_r_reference(fixture),
                info = paste("states", n_state, "R"))
  }
  # A state axis far wider than the 16-child families that occur in the reference check.
  # The K1 boundary itself is pinned by its own test above; here the subject is
  # that the real entry walks a wide axis without an integer overflow.
  wide <- .cb_fixture(1L, 4096L, 3L, seed = 24601L)
  observed <- entry(
    wide$contribution, wide$effective, wide$parent, wide$n_state
  )
  .cb_compare(observed, .cb_reference(wide), info = "4096 states")
  .cb_compare(observed, .cb_r_reference(wide), info = "4096 states, R")
})

test_that("special values keep their exact bits through a batch", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  entry <- .cb_entry()
  cases <- list(
    signed_zero = c(0, -0, 0, -0, 0),
    nan = c(NaN, 1, 2, 3, 4),
    na = c(NA_real_, 1, 2, 3, 4),
    infinities = c(Inf, 1, -Inf, 2, 3),
    subnormal = c(2^-1074, 3 * 2^-1074, -2^-1074, 0, -0),
    carry = c(-1, -2^-53, 0, 0, 0)
  )
  for (name in names(cases)) {
    fixture <- .cb_pattern(cases[[name]], 2L)
    observed <- entry(
      fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
    )
    .cb_compare(observed, .cb_reference(fixture), info = name)
    .cb_compare(observed, .cb_r_reference(fixture), info = paste(name, "R"))
  }
  # All-negative-zero columns still start the accumulator at +0: the result is
  # positive zero in every byte, not the sign the inputs carried.
  zero <- .cb_pattern(c(-0, -0, -0), 1L)
  observed <- entry(
    zero$contribution, zero$effective, zero$parent, zero$n_state
  )
  expect_identical(.cand_kernel_hex(observed$loglik),
                   rep("0000000000000000", 2L))

  # `xmax + xmax - xmax - xmax` overflows to Inf when summed in double. R's
  # own `colSums()` and both kernel entries accumulate in the 80-bit type, so
  # all three answer exactly 0; the construction pins the accumulator width
  # rather than the order of the additions.
  overflow <- .cb_pattern(
    c(.Machine$double.xmax, .Machine$double.xmax,
      -.Machine$double.xmax, -.Machine$double.xmax, 0),
    1L
  )
  observed <- entry(
    overflow$contribution, overflow$effective, overflow$parent,
    overflow$n_state
  )
  .cb_compare(observed, .cb_reference(overflow), info = "double range")
  .cb_compare(observed, .cb_r_reference(overflow), info = "double range, R")
  expect_identical(.cand_kernel_hex(observed$loglik),
                   rep("0000000000000000", 2L))
})

test_that("the batch counts effective markers with the same NA rule", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  entry <- .cb_entry()
  fixture <- .cb_pattern(c(1, 2, 3, 4), 2L)
  fixture$effective[2L, , ] <- FALSE
  observed <- entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  )
  # Three of four markers counted, in both parent orders.
  expect_identical(as.integer(observed$effective[, 1L]), c(3L, 3L))
  .cb_compare(observed, .cb_r_reference(fixture), info = "one FALSE")
  fixture$effective[3L, , ] <- NA
  observed <- entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  )
  # One NA anywhere in the column makes the count NA; later markers still add.
  expect_true(all(is.na(observed$effective)))
  .cb_compare(observed, .cb_reference(fixture), info = "effective NA")
})

test_that("the batch entry refuses malformed input without counting a call", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(4L, 2L, 3L)
  entry <- .cb_entry()
  base <- list(
    contribution = fixture$contribution,
    effective = fixture$effective,
    parents = fixture$parent,
    n_state = 2L
  )
  bad <- list()
  bad$integer_contribution <- base
  bad$integer_contribution$contribution <- array(
    as.integer(fixture$contribution), dim = dim(fixture$contribution)
  )
  bad$double_effective <- base
  bad$double_effective$effective <- as.double(fixture$effective)
  bad$integer_parents <- base
  bad$integer_parents$parents <- fixture$parent[[1L]]
  bad$double_index <- base
  bad$double_index$parents <- lapply(fixture$parent, as.double)
  bad$short_index <- base
  bad$short_index$parents <- lapply(fixture$parent, function(x) x[-1L])
  bad$no_candidates <- base
  bad$no_candidates$parents <- list()
  bad$state_mismatch <- base
  bad$state_mismatch$n_state <- 3L
  bad$state_double <- base
  bad$state_double$n_state <- 2
  bad$state_na <- base
  bad$state_na$n_state <- NA_integer_
  bad$state_length <- base
  bad$state_length$n_state <- c(2L, 2L)
  bad$effective_dims <- base
  bad$effective_dims$effective <- structure(
    as.logical(fixture$effective), dim = c(8L, 16L, 1L)
  )
  bad$effective_length <- base
  bad$effective_length$effective <- fixture$effective[-1L]
  for (name in names(bad)) {
    expect_null(do.call(entry, bad[[name]]), info = name)
  }

  # Index values are checked once per vector by a range scan.
  for (value in c(0L, 17L, NA_integer_, -1L)) {
    parents <- fixture$parent
    parents[[2L]][[1L]] <- value
    arguments <- base
    arguments$parents <- parents
    expect_null(do.call(entry, arguments), info = paste("index", value))
  }
  # Nothing above was a kernel call, so nothing was counted.
  expect_identical(.cand_kernel_cpp_calls(), 0L)
  expect_identical(.cb_batch_calls(), 0L)
})

test_that("the batch kernel refuses malformed input before writing a result", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  kernel <- .cb_batch_cpp()
  fp <- .cb_fp_vector()
  expect_false(anyNA(fp))
  fixture <- .cb_fixture(3L, 2L, 2L)
  call <- function(contribution, effective, parents, n_state, expected) {
    kernel(contribution, effective, parents, as.integer(n_state),
           as.double(expected))
  }
  good <- function() {
    call(
      fixture$contribution, fixture$effective, fixture$parent, 2L, fp
    )
  }
  out <- good()
  expect_identical(dim(out$loglik), c(2L, 2L))

  expect_error(
    call(array(as.integer(fixture$contribution), dim = dim(fixture$contribution)),
         fixture$effective, fixture$parent, 2L, fp),
    "Invalid input types"
  )
  expect_error(
    call(fixture$contribution, as.double(fixture$effective),
         fixture$parent, 2L, fp),
    "Invalid input types"
  )
  expect_error(
    call(fixture$contribution, fixture$effective,
         fixture$parent[[1L]], 2L, fp),
    "Invalid input types"
  )
  # The C entry sees the state count without the R helper's coercion.
  expect_error(
    kernel(fixture$contribution, fixture$effective, fixture$parent,
           2, as.double(fp)),
    "Invalid input types"
  )
  expect_error(
    call(fixture$contribution, fixture$effective,
         fixture$parent, 2L, fp[-1L]),
    "Invalid input types"
  )
  expect_error(
    call(as.numeric(fixture$contribution), fixture$effective,
         fixture$parent, 2L, fp),
    "three dimensions"
  )
  expect_error(
    call(fixture$contribution, fixture$effective, fixture$parent, 3L, fp),
    "does not match the contribution array"
  )
  expect_error(
    call(structure(as.numeric(fixture$contribution), dim = c(3L, 8L, 4L)),
         fixture$effective, fixture$parent, 4L, fp),
    "16 parent observations"
  )
  expect_error(
    call(fixture$contribution, fixture$effective, list(), 2L, fp),
    "at least one candidate"
  )
  wrong_type <- fixture$parent
  wrong_type[[1L]] <- as.double(wrong_type[[1L]])
  expect_error(
    call(fixture$contribution, fixture$effective, wrong_type, 2L, fp),
    "Each parent index vector"
  )
  short <- fixture$parent
  short[[2L]] <- short[[2L]][-1L]
  expect_error(
    call(fixture$contribution, fixture$effective, short, 2L, fp),
    "Each parent index vector"
  )
  for (value in c(0L, 17L)) {
    outside <- fixture$parent
    outside[[1L]][[1L]] <- value
    expect_error(
      call(fixture$contribution, fixture$effective, outside, 2L, fp),
      "1..16"
    )
  }
  # `effective` must describe the same array, not merely the same length.
  wrong_dims <- structure(as.logical(fixture$effective), dim = c(6L, 16L, 1L))
  expect_error(
    call(fixture$contribution, wrong_dims, fixture$parent, 2L, fp),
    "does not match the contribution array"
  )
})

test_that("the batch kernel re-reads the floating-point state after allocating", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  kernel <- .cb_batch_cpp()
  fp <- .cb_fp_vector()
  fixture <- .cb_fixture(2L, 2L, 3L)
  call <- function(expected) {
    kernel(fixture$contribution, fixture$effective, fixture$parent,
           2L, as.double(expected))
  }
  expect_identical(dim(call(fp)$loglik), c(3L, 2L))
  # Each of the six fields is compared on its own: moving any one of them by
  # one leaves this batch unadmitted.
  for (index in seq_len(6L)) {
    moved <- fp
    moved[[index]] <- moved[[index]] + 1
    expect_null(call(moved), info = paste("field", index))
  }
  expect_null(call(rep(NA_real_, 6L)), info = "NA reading")
  expect_error(call(fp[-1L]), "Invalid input types")
})

test_that("a batch is discarded when the options move under it", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 2L)
  entry <- .cb_entry()
  real <- .cand_kernel_call("cand_batch_cpp")
  withr::local_options(sibswift.candidate_kernel = "auto")
  testthat::local_mocked_bindings(
    .cand_batch_cpp = function(...) {
      out <- real(...)
      options(sibswift.candidate_kernel = "R")
      out
    },
    .package = test_pkg_name()
  )
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  ))
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
})

test_that("a batch is discarded when the identity moves under it", {
  record <- .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 2L)
  entry <- .cb_entry()
  real_identity <- .cand_kernel_call("cand_kernel_identity")
  real <- .cand_kernel_call("cand_batch_cpp")
  switched <- new.env(parent = emptyenv())
  switched$on <- FALSE
  testthat::local_mocked_bindings(
    .cand_kernel_identity = function() {
      if (isTRUE(switched$on)) "a different identity" else real_identity()
    },
    .cand_batch_cpp = function(...) {
      out <- real(...)
      switched$on <- TRUE
      out
    },
    .package = test_pkg_name()
  )
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  ))
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
  expect_true(switched$on)
  expect_identical(getOption("sibswift.candidate_kernel_record"), record)
})

# The positive control is the test above: the identity moves under a batch that
# nobody re-enters, and the batch is discarded. This is the reverse: the batch's
# admission passes, then a *real* admission query inside the batch call rejects a
# real bad record and files it in the global state. The outer call must still
# discard -- the passing verdict belongs to the record it verified, not to
# whatever the global state holds afterwards.
test_that("a re-entrant query cannot hand a rejected record to a passing batch", {
  good <- .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  # A real record for this DLL with one field wrong: same shape, same writer.
  fields <- read.dcf(good)
  fields[1L, "kernel_sha256"] <- strrep("0", 64L)
  bad <- tempfile(fileext = ".dcf")
  write.dcf(fields, bad)
  fixture <- .cb_fixture(3L, 2L, 2L)
  entry <- .cb_entry()
  real <- .cand_kernel_call("cand_batch_cpp")
  state <- getFromNamespace(".cand_kernel_state", test_pkg_name())
  switched <- new.env(parent = emptyenv())
  switched$on <- FALSE
  reentrant <- new.env(parent = emptyenv())
  reentrant$verdict <- NULL
  withr::defer(options(sibswift.candidate_kernel_record = good))
  testthat::local_mocked_bindings(
    .cand_batch_cpp = function(...) {
      out <- real(...)
      if (!isTRUE(switched$on)) {
        switched$on <- TRUE
        # After the kernel, back in R: point the option at the bad record and
        # ask the package's own admission. It refuses, and files that record.
        options(sibswift.candidate_kernel_record = bad)
        reentrant$verdict <- suppressMessages(
          .cand_kernel_call("cand_kernel_available")()
        )
      }
      out
    },
    .package = test_pkg_name()
  )
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  ))
  expect_identical(switched$on, TRUE)
  expect_false(reentrant$verdict)
  expect_false(isTRUE(state$admission$static$build_ok))
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
})

# The new entry's probe must be run, not assumed. The old entry's qualification
# is kept and must not stand in for it.
test_that("an unread floating-point state neither passes nor caches the batch probe", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 4L)
  entry <- .cb_entry()
  run <- function() {
    entry(
      fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
    )
  }
  real_fp <- .cand_kernel_call("cand_kernel_fp_env")
  real_probe <- .cand_kernel_call("cand_kernel_batch_match")
  reads <- new.env(parent = emptyenv())
  reads$count <- 0L
  probes <- new.env(parent = emptyenv())
  probes$count <- 0L
  # The first reading of the session is unknown; every later reading is normal.
  # This is the shape of the counterexample: on the first call the probe cannot
  # run, so it must not be recorded as passed, and the batch must not publish.
  testthat::local_mocked_bindings(
    .cand_kernel_fp_env = function() {
      reads$count <- reads$count + 1L
      fp <- real_fp()
      if (identical(reads$count, 1L)) fp$fegetround <- NA_real_
      fp
    },
    .cand_kernel_batch_match = function(fp_vector) {
      probes$count <- probes$count + 1L
      real_probe(fp_vector)
    },
    .package = test_pkg_name()
  )
  state <- getFromNamespace(".cand_kernel_state", test_pkg_name())
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(run())
  expect_identical(reads$count, 1L)
  expect_identical(probes$count, 0L)
  expect_identical(state$admission$batch, list(fp = NULL, ok = NA))
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)

  # Readings verifiable again: the probe is really run, under these readings,
  # and the batch is published with both counters.
  expect_false(is.null(run()))
  expect_identical(probes$count, 1L)
  expect_true(isTRUE(state$admission$batch$ok))
  expect_identical(state$admission$batch$fp, .cb_fp_vector())
  expect_identical(.cand_kernel_cpp_calls(), before_cpp + 4L)
  expect_identical(.cb_batch_calls(), before_batch + 1L)

  # The evidence stays in the admission record with the readings it was made
  # under: the next batch reuses it instead of re-probing.
  expect_false(is.null(run()))
  expect_identical(probes$count, 1L)
  expect_identical(.cand_kernel_cpp_calls(), before_cpp + 8L)
  expect_identical(.cb_batch_calls(), before_batch + 2L)
})

# Reverse control: the new entry's probe really fails (the expected readings
# handed to the C entry are moved, so its own comparison refuses), and that
# failure must block the batch while leaving the old entry alone.
test_that("a failing new-entry probe blocks the batch without turning off the old entry", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 4L)
  entry <- .cb_entry()
  real_vector <- .cand_kernel_call("cand_kernel_fp_vector")
  real_probe <- .cand_kernel_call("cand_kernel_batch_match")
  probes <- new.env(parent = emptyenv())
  probes$count <- 0L
  testthat::local_mocked_bindings(
    .cand_kernel_fp_vector = function(fp) {
      vector <- real_vector(fp)
      vector[[2L]] <- vector[[2L]] + 1
      vector
    },
    .cand_kernel_batch_match = function(fp_vector) {
      probes$count <- probes$count + 1L
      real_probe(fp_vector)
    },
    .package = test_pkg_name()
  )
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  expect_null(entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  ))
  expect_identical(probes$count, 1L)
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
  state <- getFromNamespace(".cand_kernel_state", test_pkg_name())
  expect_false(isTRUE(state$admission$batch$ok))
  # The old single-candidate entry keeps its qualification: its battery does not
  # depend on the readings, and the batch's failure is not written onto it.
  expect_true(.cand_kernel_available_now())
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  reduce(fixture$contribution, fixture$effective, fixture$parent[[1L]], 2L)
  expect_identical(.cand_kernel_cpp_calls(), before_cpp + 1L)
  expect_identical(.cb_batch_calls(), before_batch)
})

test_that("the batch entry falls back to per-candidate calls on every refusal", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(5L, 2L, 3L)
  entry <- .cb_entry()
  run <- function() {
    entry(
      fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
    )
  }
  expect_false(is.null(run()))
  # Only the literal `TRUE` enables the batch; every other value falls back.
  for (value in list(FALSE, 1, "TRUE", NA)) {
    withr::with_options(
      list(sibswift.candidate_batch = value),
      expect_null(run(), info = paste("batch option", format(value)))
    )
  }
  withr::with_options(
    list(sibswift.candidate_kernel = "R"),
    expect_null(run())
  )
  # The kernel's refusal is a cli alert, not an R warning.
  withr::with_options(
    list(sibswift.candidate_kernel = "gpu"),
    expect_message(expect_null(run()), "unknown value")
  )
  withr::with_options(
    list(sibswift.candidate_kernel_record = tempfile()),
    expect_message(expect_null(run()))
  )
  testthat::with_mocked_bindings(
    expect_null(run()),
    .cand_kernel_batch_admit = function() NULL,
    .package = test_pkg_name()
  )
  # Reading unknown: the batch entry does not admit. The old single-candidate
  # entry's qualification is unaffected, but it cannot stand in for this item.
  unknown <- .cb_fp()
  unknown$fegetround <- NA_real_
  testthat::with_mocked_bindings(
    expect_null(run()),
    .cand_kernel_fp_env = function() unknown,
    .package = test_pkg_name()
  )
  testthat::with_mocked_bindings(
    expect_null(run()),
    .cand_kernel_fp_vector = function(fp) rep(NA_real_, 6L),
    .package = test_pkg_name()
  )
  # K1 is a shared gate, not a substitute for the batch's own checks: when it
  # says no the batch does not run, and the batch still checks its own shapes
  # when K1 says yes.
  testthat::with_mocked_bindings(
    expect_null(run()),
    .cand_kernel_range_ok = function(n_marker, n_state) FALSE,
    .package = test_pkg_name()
  )
  bad <- list(
    contribution = fixture$contribution,
    effective = fixture$effective,
    parents = list(as.double(fixture$parent[[1L]])),
    n_state = 2L
  )
  testthat::with_mocked_bindings(
    expect_null(do.call(entry, bad)),
    .cand_kernel_range_ok = function(n_marker, n_state) TRUE,
    .package = test_pkg_name()
  )
})

test_that("only a published batch is counted, once per row and once per batch", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 4L)
  entry <- .cb_entry()
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  )
  expect_identical(.cand_kernel_cpp_calls(), 4L)
  expect_identical(.cb_batch_calls(), 1L)
  entry(
    fixture$contribution, fixture$effective, fixture$parent[1:2],
    fixture$n_state
  )
  expect_identical(.cand_kernel_cpp_calls(), 6L)
  expect_identical(.cb_batch_calls(), 2L)
  # The per-candidate entry keeps its own arithmetic: one candidate, one call,
  # and the batch counter does not move.
  reduce(
    fixture$contribution, fixture$effective, fixture$parent[[1L]],
    fixture$n_state
  )
  expect_identical(.cand_kernel_cpp_calls(), 7L)
  expect_identical(.cb_batch_calls(), 2L)
  # A batch the kernel refuses to publish is not a reduction it performed.
  testthat::local_mocked_bindings(
    .cand_batch_cpp = function(...) NULL,
    .package = test_pkg_name()
  )
  expect_null(entry(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  ))
  expect_identical(.cand_kernel_cpp_calls(), 7L)
  expect_identical(.cb_batch_calls(), 2L)
  # Asking for the counters does not admit anything and does not count.
  status <- .cand_kernel_call("cand_kernel_status")()
  expect_identical(status$cpp_calls, 7L)
  expect_identical(status$batch_calls, 2L)
})

test_that("a failed kernel call adds nothing to either counter", {
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 2L)
  entry <- .cb_entry()
  before_cpp <- .cand_kernel_cpp_calls()
  before_batch <- .cb_batch_calls()
  testthat::local_mocked_bindings(
    .cand_batch_cpp = function(...) {
      stop("the kernel stopped")
    },
    .package = test_pkg_name()
  )
  expect_error(
    entry(
      fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
    ),
    "the kernel stopped"
  )
  expect_identical(.cand_kernel_cpp_calls(), before_cpp)
  expect_identical(.cb_batch_calls(), before_batch)
})

test_that("the comparison notices one differing bit or one moved row", {
  reference <- list(loglik = c(1, 2), effective = c(1, 1))
  expect_true(.cb_same(reference, reference))
  # Positive and negative zero are one value and two byte strings. The value
  # layer alone would call them equal; the byte layer is what separates them.
  expect_true(identical(0, -0))
  expect_false(.cb_same(
    list(loglik = 0, effective = 1),
    list(loglik = -0, effective = 1)
  ))
  # One unit in the last place differs in value, so the value layer sees it on
  # its own. What the value layer cannot see is the sign of zero and the
  # payload of an NA; those are why the bytes are compared separately.
  expect_false(identical(1, 1 + 2^-52))
  expect_false(.cb_same(
    list(loglik = 1, effective = 1),
    list(loglik = 1 + 2^-52, effective = 1)
  ))
  payload <- .cb_from_hex("a30700000000f07f")
  expect_true(is.na(payload))
  expect_false(identical(NA_real_, payload))
  expect_false(identical(NA_real_, payload, single.NA = FALSE))
  expect_false(.cb_same(
    list(loglik = NA_real_, effective = 1),
    list(loglik = payload, effective = 1)
  ))
  # Axis misalignment: row `i` of a batch is candidate `i`, not state `i`.
  fixture <- .cb_fixture(4L, 1L, 2L, seed = 31337L)
  .cand_kernel_local_record()
  .cand_kernel_reset()
  .cand_kernel_require()
  observed <- .cb_entry()(
    fixture$contribution, fixture$effective, fixture$parent, fixture$n_state
  )
  references <- .cb_reference(fixture)
  expect_false(identical(references[[1L]]$loglik, references[[2L]]$loglik))
  row <- function(i) {
    list(loglik = observed$loglik[i, ], effective = observed$effective[i, ])
  }
  expect_true(.cb_same(row(1L), references[[1L]]))
  expect_false(.cb_same(row(2L), references[[1L]]))
  # A missing element changes the structure, not only a value.
  expect_false(identical(
    names(list(loglik = reference$loglik)), c("loglik", "effective")
  ))
})

test_that("the whole ref_check agrees between the batch and per-candidate paths", {
  .cand_kernel_local_record()
  .cand_kernel_require()
  fixture <- .cand_kernel_check_fixture()
  # One family with no registered parents also exercises the 0P search, whose
  # candidate grid is scored in batches of its own.
  parents <- fixture$parents
  zero <- parents$family_id[[1L]]
  parents$sire_id[parents$family_id == zero] <- NA_character_
  parents$dam_id[parents$family_id == zero] <- NA_character_
  run <- function(batch) {
    withr::with_options(
      list(sibswift.candidate_batch = batch),
      suppressMessages(sibswift_check_references(
        fixture$genotype, parents, fixture$ref_sibs, n_cores = 1L
      ))
    )
  }
  .cand_kernel_reset()
  batched <- run(TRUE)
  expect_gt(.cb_batch_calls(), 0L)
  expect_gt(.cand_kernel_cpp_calls(), 0L)
  batch_rows <- .cand_kernel_cpp_calls()
  .cand_kernel_reset()
  plain <- run(FALSE)
  expect_identical(.cb_batch_calls(), 0L)
  # The per-candidate path is still the kernel; only the batch step is off.
  expect_identical(.cand_kernel_cpp_calls(), batch_rows)
  expect_identical(batched, plain)
  expect_identical(serialize(batched, NULL), serialize(plain, NULL))
})

# This calls the worker entry point in *this* process. It checks the dispatch
# wrapper -- the JIT level, the option hand-over, the envelope -- and nothing
# about a second process: no cluster is started and no second PID exists. The
# real socket acceptance, with two worker PIDs each admitting on its own, is the
# test after it. Read this one for the wrapper, not for PSOCK.
test_that("the worker entry point runs its first batch in the kernel in this process", {
  record <- .cand_kernel_test_record()
  withr::local_options(list(
    sibswift.candidate_kernel = "auto",
    sibswift.candidate_kernel_record = record,
    sibswift.candidate_batch = TRUE
  ))
  .cand_kernel_reset()
  .cand_kernel_require()
  worker <- .cand_kernel_call("parallel_worker")
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  old_in_worker <- state$in_worker
  old_backend <- state$score_backend
  jit <- compiler::enableJIT(-1L)
  withr::defer({
    state$in_worker <- old_in_worker
    state$score_backend <- old_backend
    compiler::enableJIT(jit)
  })
  batch_once <- function(i) {
    cache <- .cand_kernel_cache(2L, 2L, as.numeric(1:64) / 3, rep(TRUE, 64))
    out <- .cb_entry()(
      cache$contribution, cache$effective, list(c(1L, 9L), c(2L, 10L)), 2L
    )
    list(
      rows = dim(out$loglik)[[1L]],
      cpp = .cand_kernel_cpp_calls(),
      batch = .cb_batch_calls()
    )
  }
  job <- list(block = 1L, values = list(1L))
  result <- worker(
    job, batch_once, jit, NULL, FALSE, list(kernel = "auto", record = record)
  )
  expect_identical(result$value[[1L]],
                   list(rows = 2L, cpp = 2L, batch = 1L))
})

# The acceptance the verdict asks for, at small scale and with real processes:
# two socket workers, each a separate R session with its own PID, each admitting
# the batch entry against the record installed beside its own DLL. Worker one
# passes and runs the batch kernel. Worker two breaks its own record (a copy with
# a wrong digest, kept in its own temp directory) and must refuse, then fall back
# to the old path on its own. Neither worker can borrow a qualification from the
# master or from the other one: in a fresh session there is no admission to
# borrow, and the master never makes one either.
test_that("two socket workers admit separately, one passing and one refusing", {
  .cand_kernel_skip_tools()
  lib <- test_socket_library()
  testthat::skip_if_not(
    .cand_kernel_host_verified(),
    "this machine is not the verified build configuration"
  )
  testthat::skip_if_not(
    file.exists("/proc/self/status"),
    "no /proc/self/status to read a resident size from"
  )
  installed_dir <- if (is.null(lib)) {
    dirname(getLoadedDLLs()[[test_pkg_name()]][["path"]])
  } else {
    file.path(lib, test_pkg_name(), "libs")
  }
  testthat::skip_if_not(
    file.exists(file.path(installed_dir, "candidate-kernel-record.dcf")),
    "the installed package carries no build record for its kernel"
  )
  lanes <- test_lanes(2L)
  withr::local_options(list(
    sibswift.parallel_backend = "psock",
    sibswift.candidate_kernel = "auto",
    sibswift.candidate_kernel_record = NULL,
    sibswift.candidate_batch = TRUE
  ))
  # Exactly representable values, so the kernel and R's colSums agree in every
  # bit without either being the standard for the other.
  contribution <- array(
    (seq_len(3L * 16L * 2L) - 48) / 8,
    dim = c(3L, 16L, 2L)
  )
  effective <- array(
    rep(c(TRUE, FALSE), length.out = 3L * 16L * 2L),
    dim = c(3L, 16L, 2L)
  )
  parents <- list(c(1L, 5L, 9L), c(2L, 6L, 10L))
  read_rss <- function() {
    line <- grep(
      "^VmRSS:", readLines("/proc/self/status", warn = FALSE), value = TRUE
    )
    as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", line[[1L]]))
  }
  worker <- function(job) {
    ns <- asNamespace(job$package)
    take <- function(name) get(name, envir = ns)
    state <- take(".cand_kernel_state")
    status <- take(".cand_kernel_status")
    count <- function(x) if (is.null(x)) 0L else as.integer(x)
    rss <- function() {
      line <- grep(
        "^VmRSS:", readLines("/proc/self/status", warn = FALSE), value = TRUE
      )
      as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", line[[1L]]))
    }
    started <- list(
      pid = Sys.getpid(), time = Sys.time(), rss = rss(),
      fresh = is.null(state$admission)
    )
    if (isTRUE(job$fail)) {
      # The record this process would admit against, copied with a wrong
      # digest. Nothing outside this process is touched.
      path <- take(".cand_kernel_record_path")()
      fields <- read.dcf(path)
      fields[1L, "kernel_sha256"] <- strrep("0", 64L)
      broken <- tempfile(fileext = ".dcf")
      write.dcf(fields, broken)
      options(sibswift.candidate_kernel_record = broken)
    }
    take(".cand_kernel_reset")()
    before <- status()
    out <- take(".cand_reduce_batch")(
      job$contribution, job$effective, job$parents, job$n_state
    )
    after_batch <- status()
    fallback <- lapply(job$parents, function(index) {
      take(".cand_kernel_reduce")(
        job$contribution, job$effective, index, job$n_state
      )
    })
    after_fallback <- status()
    list(
      started = started,
      published = !is.null(out),
      rows = if (is.null(out)) 0L else dim(out$loglik)[[1L]],
      answer = if (is.null(out)) NULL else lapply(
        seq_along(job$parents),
        function(i) list(loglik = out$loglik[i, ], effective = out$effective[i, ])
      ),
      fallback = fallback,
      qualified = isTRUE(take(".cand_kernel_available")()),
      build_ok = isTRUE(state$admission$static$build_ok),
      cpp = c(
        before = count(before$cpp_calls),
        batch = count(after_batch$cpp_calls),
        fallback = count(after_fallback$cpp_calls)
      ),
      batches = c(
        before = count(before$batch_calls),
        batch = count(after_batch$batch_calls),
        fallback = count(after_fallback$batch_calls)
      ),
      rss_after = rss(),
      time_after = Sys.time()
    )
  }
  environment(worker) <- baseenv()
  index <- list(
    list(fail = FALSE),
    list(fail = TRUE)
  )
  index <- lapply(index, function(job) {
    c(job, list(
      contribution = contribution, effective = effective,
      parents = parents, n_state = 2L,
      package = test_pkg_name()
    ))
  })
  master <- list(pid = Sys.getpid(), time = Sys.time(), rss = read_rss())
  .cand_kernel_reset()
  results <- .cand_kernel_call("parallel_map")(index, worker, lanes)
  master$time_after <- Sys.time()
  master$rss_after <- read_rss()
  good <- results[[1L]]
  bad <- results[[2L]]
  # Two real worker processes, neither of them this one.
  expect_false(identical(good$started$pid, bad$started$pid))
  expect_false(identical(good$started$pid, master$pid))
  expect_false(identical(bad$started$pid, master$pid))
  expect_identical(good$started$fresh, TRUE)
  expect_identical(bad$started$fresh, TRUE)
  # The passing worker ran the batch kernel: one call, both candidate rows.
  expect_identical(good$published, TRUE)
  expect_identical(good$rows, 2L)
  expect_identical(unname(good$cpp), c(0L, 2L, 4L))
  expect_identical(unname(good$batches), c(0L, 1L, 1L))
  expect_identical(good$qualified, TRUE)
  # The refusing worker stopped at the batch and fell back by itself. Its
  # per-candidate path then ran the pure R reduction -- no kernel call at all,
  # which is what proves the refusal reached that process too.
  expect_identical(bad$published, FALSE)
  expect_identical(bad$build_ok, FALSE)
  expect_identical(bad$qualified, FALSE)
  expect_identical(unname(bad$cpp), c(0L, 0L, 0L))
  expect_identical(unname(bad$batches), c(0L, 0L, 0L))
  # The kernel's batch answer and the other process's pure R answer are the same
  # bytes: the refusal changed the route, not the numbers.
  for (i in seq_along(parents)) {
    expect_identical(
      serialize(good$answer[[i]], NULL),
      serialize(bad$fallback[[i]], NULL)
    )
  }
  # Time-aligned resident sizes: the master before it dispatched and after the
  # workers returned, each worker before and after its own work.
  expect_true(is.finite(master$rss) && master$rss > 0)
  expect_true(is.finite(good$started$rss) && good$started$rss > 0)
  expect_true(is.finite(bad$started$rss) && bad$started$rss > 0)
  expect_true(is.finite(good$rss_after) && good$rss_after > 0)
  expect_true(is.finite(bad$rss_after) && bad$rss_after > 0)
  expect_gte(as.numeric(good$started$time), as.numeric(master$time))
  expect_gte(as.numeric(bad$started$time), as.numeric(master$time))
  expect_lte(as.numeric(good$time_after), as.numeric(master$time_after))
  expect_lte(as.numeric(bad$time_after), as.numeric(master$time_after))
  # The master made no admission and counted nothing: the two readings above
  # are each process's own.
  expect_identical(.cand_kernel_cpp_calls(), 0L)
  expect_identical(.cb_batch_calls(), 0L)
})
