testthat::skip_on_cran()
# ============================================================================
# test-candidate-kernel.R -- the compiled candidate-scoring reduction
#
# The kernel guarantees:
#   * `loglik`: the raw bytes of the double vector, marker order preserved,
#     each column starting at +0 and converted to double once at column end.
#   * `effective`: only the integer outlet `as.integer()` is guaranteed. On
#     x86 the intermediate double differs in the quiet bit on NA columns
#     (`a20700000000f87f` against `a20700000000f07f`); the tests below record
#     that x86 pattern and never normalize it away. Other platforms require
#     both sides to be missing and the integer outlet to agree.
#
# Dispatch is static: the native symbol must be loaded and the build must be
# floating-point safe. The single-candidate and batch entries are compared
# with R's own `colSums` byte for byte here, in testthat, rather than at run
# time. Tests that need the kernel fail when it is unavailable; they do not
# skip on a standard target.
# ============================================================================

# Resolve the shared package-name helper from the test environment. This file
# is linted independently from helper-package.R, so the lookup keeps the
# dependency explicit without duplicating the helper.
.cand_test_pkg_name <- function() {
  get("test_pkg_name", envir = environment(), mode = "function")()
}

# The package's internal helpers carry the leading dot; the tests below name
# them without it. Anything missing is an error, not a skip: a comparison
# against a function that does not exist would otherwise pass unnoticed.
.cand_kernel_call <- function(name) {
  dotted <- paste0(".", name)
  namespace <- asNamespace(.cand_test_pkg_name())
  if (!exists(dotted, envir = namespace, inherits = FALSE)) {
    stop("The package namespace has no `", dotted, "`.")
  }
  get(dotted, envir = namespace, inherits = FALSE)
}

# Registered native symbols are `NativeSymbolInfo` lists, not functions;
# `.Call()` by name is how they are invoked.
.cand_kernel_native <- function(name) {
  function(...) .Call(name, ..., PACKAGE = .cand_test_pkg_name())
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

# Standard targets must have the symbol and a safe build. A missing symbol or
# unsafe build is an acceptance failure, not a skip.
.cand_kernel_require <- function() {
  available <- suppressMessages(.cand_kernel_available_now())
  if (!available) {
    testthat::fail(
      "the installed candidate kernel must be loaded and built with safe floating point"
    )
  }
  testthat::expect_true(available)
}

.cand_kernel_cpp_calls <- function() {
  calls <- .cand_kernel_call("cand_kernel_status")()$cpp_calls
  if (is.null(calls)) 0L else as.integer(calls)
}

# A path-like value only: parallel tests use it to check that the master's
# option switch reaches a worker. Ordinary dispatch never reads a record.
.cand_kernel_test_record <- function() {
  tempfile("candidate-record-", fileext = ".dcf")
}

# Puts the backend and batch switches the tests rely on in the calling test
# frame. The batch option defaults to TRUE in the package, but a test of the
# batch entry must not silently follow a changed default.
.cand_kernel_local_cpp <- function(env = parent.frame()) {
  withr::local_options(
    list(
      sibswift.candidate_kernel = "cpp",
      sibswift.candidate_batch = TRUE
    ),
    .local_envir = env
  )
  invisible(NULL)
}

# Whether this platform's `long double` is the x86 80-bit type. The documented
# intermediate NA payload difference on `effective` is an x87 artefact; on
# other platforms the test still requires both sides to be NA and the integer
# outlet to agree, but does not pin an x86-specific bit pattern.
.cand_kernel_x87_accumulator <- function() {
  # Test-only platform diagnostic; ordinary dispatch never calls this entry.
  meta <- .Call("candidate_ld_meta_cpp", PACKAGE = .cand_test_pkg_name())
  isTRUE(identical(as.double(meta[[1L]]), 16) &&
           identical(as.double(meta[[2L]]), 64))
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
    # Report section 9: on x86 the only allowed intermediate difference is the
    # quiet bit on an NA column. Not normalized, not folded away. Other
    # platforms must still keep both sides missing and agree at the integer
    # outlet; their NA payload is not required to be the x87 pattern.
    if (.cand_kernel_x87_accumulator()) {
      testthat::expect_setequal(unique(hex_old[differ]), "a20700000000f87f")
      testthat::expect_setequal(unique(hex_new[differ]), "a20700000000f07f")
    }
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

# Whether this platform's accumulator carries more precision than a double.
# That includes x86 `long double` (64-bit mantissa) and Linux arm64
# `long double` (113-bit mantissa); macOS arm64 uses 53 bits and is not
# extended. The tests below state the correct expectation for each case
# instead of assuming one platform's width.
.cand_extended_accumulator <- function() {
  # Test-only platform diagnostic; ordinary dispatch never calls this entry.
  meta <- .Call("candidate_ld_meta_cpp", PACKAGE = .cand_test_pkg_name())
  mant_dig <- meta[[2L]]
  isTRUE(is.numeric(mant_dig) && length(mant_dig) == 1L &&
           !is.na(mant_dig) && mant_dig > 53)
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
# `simulate_sibship_data()` seeds itself.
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
  sim <- suppressMessages(sibswift::simulate_sibship_data(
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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

test_that("the trusted reduction uses explicit R when the kernel is unavailable", {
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
  .cand_kernel_local_cpp()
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
      list(sibswift.candidate_kernel = "cpp"),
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
# Public candidate function: background stays in R, kernel and R agree
# ---------------------------------------------------------------------------

test_that("the candidate function agrees between the kernel and pure R", {
  .cand_kernel_local_cpp()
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
    compiled <- run("cpp", state_background)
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
  sim <- simulate_sibship_data(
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
  suppressMessages(check_reference_records(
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
  .cand_kernel_local_cpp()
  .cand_kernel_reset()
  .cand_kernel_require()
  skip_without_fork()
  fixture <- .cand_kernel_check_fixture()
  .cand_kernel_reset()
  serial <- .cand_kernel_check_run(fixture, 1L)
  used <- .cand_kernel_cpp_calls()
  expect_gt(used, 0L)
  expect_identical(serial$params$n_cores, 1L)
  lanes <- test_lanes(2L)
  withr::local_options(sibswift.parallel_backend = "fork")
  pids_dir <- tempfile("family-kernel-pids-")
  dir.create(pids_dir)
  withr::defer(unlink(pids_dir, recursive = TRUE))
  original <- .check_parent_family
  testthat::local_mocked_bindings(
    .check_parent_family = function(...) {
      before <- .cand_kernel_cpp_calls()
      answer <- original(...)
      after <- .cand_kernel_cpp_calls()
      pid <- as.character(Sys.getpid())
      writeLines(as.character(after - before), file.path(pids_dir, pid))
      answer
    },
    .package = test_pkg_name()
  )
  parallel <- .cand_kernel_check_run(fixture, lanes)
  native_counts <- as.integer(vapply(
    list.files(pids_dir, full.names = TRUE), readLines, character(1)
  ))
  expect_gte(length(native_counts), 2L)
  expect_true(all(native_counts > 0L))
  # The run record proves this call actually dispatched the two workers, not
  # merely that its numbers match a serial run. Per-worker kernel use is
  # asserted by the fork-worker test below.
  expect_identical(parallel$params$n_cores, lanes)
  expect_identical(parallel$params$n_cores_requested, lanes)
  expect_gte(parallel$params$n_cores, 2L)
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
  .cand_kernel_local_cpp()
  record <- NULL
  withr::local_options(sibswift.candidate_kernel = "R")

  # The socket backend is asked what it was handed instead of starting a real
  # cluster: a cluster costs seconds and would only re-test `parallel`'s own
  # transport. The worker-side half of the handoff is the next test.
  captured <- NULL
  testthat::local_mocked_bindings(
    .parallel_can_fork = function() FALSE,
    .parallel_psock = function(jobs, fun, jit_level, score_backend, wrap,
                                    worker_options = NULL) {
      captured <<- worker_options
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
  expect_identical(captured, list(
    matprod = getOption("matprod"),
    sibswift.candidate_kernel = "R",
    sibswift.candidate_kernel_record = record,
    sibswift.candidate_batch = getOption("sibswift.candidate_batch")
  ))
})

test_that("a worker applies the master's switches before its first task", {
  record <- .cand_kernel_test_record()
  withr::local_options(sibswift.candidate_kernel = "cpp")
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
      kernel = getOption("sibswift.candidate_kernel", "cpp"),
      record = getOption("sibswift.candidate_kernel_record", NULL)
    )
  }
  job <- list(block = 1L, values = list(1L))
  result <- worker(
    job, seen, jit, NULL, FALSE,
    list(sibswift.candidate_kernel = "R", sibswift.candidate_kernel_record = record)
  )
  expect_identical(result$value[[1L]], list(kernel = "R", record = record))
  # A switch the master did not set is left unset here, not left at a default
  # this session happened to carry: the two paths have to make the same choice.
  result <- worker(
    job, function(i) getOption("sibswift.candidate_kernel_record"), jit, NULL, FALSE,
    list(sibswift.candidate_kernel = "cpp", sibswift.candidate_kernel_record = NULL)
  )
  expect_null(result$value[[1L]])
})

test_that("a worker runs its first reduction in the kernel", {
  record <- .cand_kernel_test_record()
  withr::local_options(list(
    sibswift.candidate_kernel = "cpp",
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
    job, reduce_once, jit, NULL, FALSE,
    list(sibswift.candidate_kernel = "cpp", sibswift.candidate_kernel_record = record)
  )
  # The child-process entry does not merely write the two switches back: it
  # really sends the reduction into the kernel under those switches.
  expect_identical(result$value[[1L]], 1L)
})

test_that("fork workers run the reduction in the kernel", {
  .cand_kernel_local_cpp()
  .cand_kernel_reset()
  .cand_kernel_require()
  skip_without_fork()
  withr::local_options(sibswift.parallel_backend = "fork")
  lanes <- test_lanes(2L)
  testthat::skip_if(
    lanes < 2L,
    "this test needs two real workers, and this session may run only one"
  )
  master <- Sys.getpid()
  workers <- .cand_kernel_call("parallel_map")(
    1:2,
    function(i) {
      cache <- .cand_kernel_cache(
        2L, 2L, as.numeric(1:64), rep(TRUE, 64)
      )
      invisible(.cand_kernel_call("cand_kernel_reduce")(
        cache$contribution, cache$effective, c(1L, 9L), 2L
      ))
      list(pid = Sys.getpid(), cpp = .cand_kernel_cpp_calls())
    },
    lanes
  )
  pids <- vapply(workers, `[[`, integer(1L), "pid")
  counts <- vapply(workers, `[[`, integer(1L), "cpp")
  # Two distinct child processes, neither the master: a serial fallback would
  # return the master PID twice and must not pass as a fork test.
  expect_identical(length(unique(pids)), 2L)
  expect_false(any(pids == master))
  # Each fork child decides qualification itself from the switches sent by the
  # main process, and each ran the kernel once.
  expect_identical(counts, c(1L, 1L))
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
  .cand_kernel_local_cpp()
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
      check_reference_records(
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
  compiled <- ref_check("cpp")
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
# kernel's accumulator and R's summation agree on this platform; the
# constructions where widths differ are built by `.cb_pattern()` below and
# compared against the per-candidate kernel only.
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

# A second NA payload, built from this platform's own NA bytes. The test must
# not hard-code a little-endian word: the same bit-level comparison is also
# exercised on other platforms.
.cb_na_payload <- function() {
  bytes <- writeBin(NA_real_, raw(), size = 8L)
  payload_byte <- which(bytes == as.raw(0xa2))
  if (length(payload_byte) != 1L) {
    stop("cannot locate the NA payload byte on this platform")
  }
  bytes[[payload_byte]] <- as.raw(0xa3)
  readBin(bytes, "double", n = 1L, size = 8L)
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

test_that("a bounded batch reproduces every per-candidate result byte for byte", {
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  withr::local_options(sibswift.candidate_batch = TRUE)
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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

  # `xmax + xmax - xmax - xmax` overflows to Inf when summed in double. With
  # an accumulator wider than double (x86 80-bit or Linux arm64 quad), R's
  # `colSums()` and both kernel entries answer exactly 0; with a double-width
  # accumulator all three answer Inf. The byte comparisons above already
  # require the kernel and each R path to agree on this platform; the branch
  # below states which value that is.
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
  if (.cand_extended_accumulator()) {
    expect_identical(.cand_kernel_hex(observed$loglik),
                     rep("0000000000000000", 2L))
  } else {
    expect_true(all(is.infinite(observed$loglik)))
  }
})

test_that("the batch counts effective markers with the same NA rule", {
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
  .cand_kernel_reset()
  .cand_kernel_require()
  kernel <- .cb_batch_cpp()
  fixture <- .cb_fixture(3L, 2L, 2L)
  call <- function(contribution, effective, parents, n_state) {
    kernel(contribution, effective, parents, as.integer(n_state), NULL)
  }
  good <- function() {
    call(fixture$contribution, fixture$effective, fixture$parent, 2L)
  }
  out <- good()
  expect_identical(dim(out$loglik), c(2L, 2L))

  expect_error(
    call(array(as.integer(fixture$contribution), dim = dim(fixture$contribution)),
         fixture$effective, fixture$parent, 2L),
    "Invalid input types"
  )
  expect_error(
    call(fixture$contribution, as.double(fixture$effective),
         fixture$parent, 2L),
    "Invalid input types"
  )
  expect_error(
    call(fixture$contribution, fixture$effective,
         fixture$parent[[1L]], 2L),
    "Invalid input types"
  )
  # The C entry sees the state count without the R helper's coercion.
  expect_error(
    kernel(fixture$contribution, fixture$effective, fixture$parent,
           2, NULL),
    "Invalid input types"
  )
  expect_error(
    call(as.numeric(fixture$contribution), fixture$effective,
         fixture$parent, 2L),
    "three dimensions"
  )
  expect_error(
    call(fixture$contribution, fixture$effective, fixture$parent, 3L),
    "does not match the contribution array"
  )
  expect_error(
    call(structure(as.numeric(fixture$contribution), dim = c(3L, 8L, 4L)),
         fixture$effective, fixture$parent, 4L),
    "16 parent observations"
  )
  expect_error(
    call(fixture$contribution, fixture$effective, list(), 2L),
    "at least one candidate"
  )
  wrong_type <- fixture$parent
  wrong_type[[1L]] <- as.double(wrong_type[[1L]])
  expect_error(
    call(fixture$contribution, fixture$effective, wrong_type, 2L),
    "Each parent index vector"
  )
  short <- fixture$parent
  short[[2L]] <- short[[2L]][-1L]
  expect_error(
    call(fixture$contribution, fixture$effective, short, 2L),
    "Each parent index vector"
  )
  for (value in c(0L, 17L)) {
    outside <- fixture$parent
    outside[[1L]][[1L]] <- value
    expect_error(
      call(fixture$contribution, fixture$effective, outside, 2L),
      "1..16"
    )
  }
  # `effective` must describe the same array, not merely the same length.
  wrong_dims <- structure(as.logical(fixture$effective), dim = c(6L, 16L, 1L))
  expect_error(
    call(fixture$contribution, wrong_dims, fixture$parent, 2L),
    "does not match the contribution array"
  )
})

test_that("a batch is discarded when the options move under it", {
  .cand_kernel_local_cpp()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(3L, 2L, 2L)
  entry <- .cb_entry()
  real <- .cand_kernel_call("cand_batch_cpp")
  withr::local_options(sibswift.candidate_kernel = "cpp")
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

test_that("the batch entry falls back to per-candidate calls on every refusal", {
  .cand_kernel_local_cpp()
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
  # An unknown option value is a configuration error, not a fallback.
  withr::with_options(
    list(sibswift.candidate_kernel = "gpu"),
    expect_error(run(), "must be one of")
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

# ---------------------------------------------------------------------------
# Prompt policy, option values, and static dispatch
# ---------------------------------------------------------------------------

.cand_kernel_capture_messages <- function(code) {
  messages <- character(0)
  withCallingHandlers(
    code,
    message = function(condition) {
      messages <<- c(messages, conditionMessage(condition))
      invokeRestart("muffleMessage")
    }
  )
  messages
}

test_that("the default kernel stops for both batch and single candidate on an unsafe build", {
  .cand_kernel_local_cpp()
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(5L, 2L, 3L)
  testthat::local_mocked_bindings(
    .sibswift_compile_fp_safe = function() FALSE,
    .package = test_pkg_name()
  )
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  entry <- .cb_entry()
  first_status <- .candidate_native_status()
  expect_false(first_status$eligible)
  expect_match(first_status$reason, "relaxed floating-point")

  expect_error(
    reduce(
      fixture$contribution, fixture$effective, fixture$parent[[1L]],
      fixture$n_state
    ),
    "relaxed floating-point"
  )
  expect_error(
    entry(
      fixture$contribution, fixture$effective, fixture$parent,
      fixture$n_state
    ),
    "relaxed floating-point"
  )

  # Status queries stay diagnostic and silent.
  messages <- .cand_kernel_capture_messages({
    status <- .candidate_native_status()
  })
  expect_length(messages, 0L)
  expect_false(status$eligible)
  expect_match(status$reason, "relaxed floating-point")
  .cand_kernel_reset()
})

test_that("explicit pure R never calls the kernel", {
  .cand_kernel_local_cpp()
  withr::local_options(sibswift.candidate_kernel = "R")
  .cand_kernel_reset()
  fixture <- .cb_fixture(4L, 2L, 2L)
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  entry <- .cb_entry()
  messages <- .cand_kernel_capture_messages({
    invisible(reduce(
      fixture$contribution, fixture$effective, fixture$parent[[1L]],
      fixture$n_state
    ))
    expect_null(entry(
      fixture$contribution, fixture$effective, fixture$parent,
      fixture$n_state
    ))
  })
  expect_length(messages, 0L)
  expect_identical(.cand_kernel_cpp_calls(), 0L)
  expect_identical(.cb_batch_calls(), 0L)
  status <- .candidate_native_status()
  expect_identical(status$requested, "R")
  expect_identical(status$dispatch, "R")
  expect_identical(status$reason, "backend_requested_R")
  expect_true(status$eligible)
  expect_identical(status$cpp_calls, 0L)
})

test_that("explicit cpp stops when the build is unsafe, and unknown values error", {
  .cand_kernel_local_cpp()
  withr::local_options(sibswift.candidate_kernel = "cpp")
  .cand_kernel_reset()
  fixture <- .cb_fixture(4L, 2L, 2L)
  testthat::local_mocked_bindings(
    .sibswift_compile_fp_safe = function() FALSE,
    .package = test_pkg_name()
  )
  expect_error(
    .cand_kernel_call("cand_kernel_reduce")(
      fixture$contribution, fixture$effective, fixture$parent[[1L]],
      fixture$n_state
    ),
    "relaxed floating-point"
  )
  withr::with_options(
    list(sibswift.candidate_kernel = "gpu"),
    expect_error(
      .cand_kernel_call("cand_kernel_reduce")(
        fixture$contribution, fixture$effective, fixture$parent[[1L]],
        fixture$n_state
      ),
      "must be one of"
    )
  )
  .cand_kernel_reset()
})

test_that("a named option value is validated and dispatched like its plain value", {
  assess <- .cand_kernel_call("cand_kernel_assess")
  admit <- .cand_kernel_call("cand_kernel_admit")
  withr::local_options(sibswift.candidate_kernel = c(backend = "R"))
  assessed <- assess()
  expect_true(assessed$valid_option)
  expect_true(assessed$explicit_r)
  expect_null(admit())
  withr::local_options(sibswift.candidate_kernel = "auto")
  expect_false(assess()$valid_option)
  expect_error(admit(), "must be one of")
  .cand_kernel_reset()
})

test_that("the batch entry is enabled by default", {
  withr::local_options(list(
    sibswift.candidate_kernel = "cpp",
    sibswift.candidate_batch = NULL
  ))
  .cand_kernel_reset()
  .cand_kernel_require()
  cache <- .cand_kernel_cache(2L, 2L, as.numeric(1:64) / 3, rep(TRUE, 64))
  answer <- .cb_entry()(
    cache$contribution, cache$effective, list(c(1L, 9L), c(2L, 10L)), 2L
  )
  expect_identical(dim(answer$loglik)[[1L]], 2L)
  expect_identical(.cb_batch_calls(), 1L)
})

test_that("the default kernel uses the compiled kernel on this platform", {
  # Do not write the option here: this test is about the package default, so a
  # changed default must be able to fail it.
  withr::local_options(list(
    sibswift.candidate_kernel = NULL,
    sibswift.candidate_batch = TRUE
  ))
  .cand_kernel_reset()
  .cand_kernel_require()
  fixture <- .cb_fixture(4L, 2L, 3L)
  reduce <- .cand_kernel_call("cand_kernel_reduce")
  reduce(
    fixture$contribution, fixture$effective, fixture$parent[[1L]],
    fixture$n_state
  )
  expect_gt(.cand_kernel_cpp_calls(), 0L)
  status <- .candidate_native_status()
  expect_identical(status$requested, "cpp")
  expect_true(status$eligible)
  expect_true(status$batch_eligible)
  expect_identical(status$dispatch, "cpp_candidate")
  expect_true(status$symbol_available)
  expect_true(status$batch_symbol_available)
  expect_true(status$compile_fp_safe)
  expect_identical(status$reason, "symbol_available")
})

test_that("assignment, top-k and rejection outcomes agree between kernel and R", {
  sim <- simulate_sibship_data(
    n_families = 3L, n_snps = 80L, n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 2L, n_unknown = 3L,
    missing_rate = 0.02, error_rate = 0.005, seed = 4242L
  )
  test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
  run <- function(kernel) {
    withr::with_options(
      list(sibswift.candidate_kernel = kernel),
      suppressMessages(assign_families(
        sim$genotype, sim$parents, sim$ref_sibs,
        test_ids = test_ids, error_rate = 0.005, n_cores = 1L
      ))
    )
  }
  .cand_kernel_reset()
  reference <- run("R")
  .cand_kernel_reset()
  compiled <- run("cpp")
  expect_gt(.cand_kernel_cpp_calls(), 0L)
  expect_identical(compiled$assignment, reference$assignment)
  expect_identical(compiled$topk, reference$topk)
  expect_identical(compiled$params$backend_used, reference$params$backend_used)
  expect_true(any(reference$assignment$status != "ASSIGNED"))
})

test_that("only a published batch is counted, once per row and once per batch", {
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
  payload <- .cb_na_payload()
  expect_true(is.na(payload))
  expect_false(identical(NA_real_, payload))
  expect_false(identical(NA_real_, payload, single.NA = FALSE))
  expect_false(.cb_same(
    list(loglik = NA_real_, effective = 1),
    list(loglik = payload, effective = 1)
  ))
  # Axis misalignment: row `i` of a batch is candidate `i`, not state `i`.
  fixture <- .cb_fixture(4L, 1L, 2L, seed = 31337L)
  .cand_kernel_local_cpp()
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
  .cand_kernel_local_cpp()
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
      suppressMessages(check_reference_records(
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
  withr::local_options(list(
    sibswift.candidate_kernel = "cpp",
    sibswift.candidate_kernel_record = NULL,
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
    job, batch_once, jit, NULL, FALSE, list(kernel = "cpp", record = NULL)
  )
  expect_identical(result$value[[1L]],
                   list(rows = 2L, cpp = 2L, batch = 1L))
})

# At small scale and with real processes: two socket workers, each a separate
# R session with its own PID. Worker one keeps the default `cpp` and must run
# the batch kernel. Worker two is explicitly set to `R` and must run no kernel
# at all, with the same numbers. Neither worker can borrow a verdict from the
# master or from the other: each makes its own decision in its own session.
test_that("two socket workers decide separately, one compiled and one pure R", {
  test_socket_library()
  state <- getFromNamespace(".parallel_state", test_pkg_name())
  withr::defer(getFromNamespace(".parallel_release_cluster", test_pkg_name())())
  has_proc <- file.exists("/proc/self/status")
  lanes <- test_lanes(2L)
  testthat::skip_if(
    lanes < 2L,
    "this test needs two real socket workers, and this session may run only one"
  )
  withr::local_options(list(
    sibswift.parallel_backend = "psock",
    sibswift.candidate_kernel = "cpp",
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
    if (!has_proc) return(NA_real_)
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
      if (!isTRUE(job$has_proc)) return(NA_real_)
      line <- grep(
        "^VmRSS:", readLines("/proc/self/status", warn = FALSE), value = TRUE
      )
      as.numeric(sub("[^0-9]*([0-9]+).*", "\\1", line[[1L]]))
    }
    started <- list(
      pid = Sys.getpid(), time = Sys.time(), rss = rss(),
      fresh = is.null(state$admission)
    )
    # Each worker applies its own request before any reduction. The master's
    # option does not travel into a fresh session by itself.
    options(sibswift.candidate_kernel = job$kernel)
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
    list(kernel = "cpp"),
    list(kernel = "R")
  )
  index <- lapply(index, function(job) {
    c(job, list(
      contribution = contribution, effective = effective,
      parents = parents, n_state = 2L,
      package = test_pkg_name(), has_proc = has_proc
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
  # The explicit-R worker made no native call at all, including on its
  # per-candidate path; the decision was made in that process.
  expect_identical(bad$published, FALSE)
  expect_identical(bad$qualified, FALSE)
  expect_identical(unname(bad$cpp), c(0L, 0L, 0L))
  expect_identical(unname(bad$batches), c(0L, 0L, 0L))
  # The kernel's batch answer and the other process's pure R answer are the same
  # bytes: the request changed the route, not the numbers.
  for (i in seq_along(parents)) {
    expect_identical(
      serialize(good$answer[[i]], NULL),
      serialize(bad$fallback[[i]], NULL)
    )
  }
  # Time-aligned resident sizes where the platform exposes them: the master
  # before it dispatched and after the workers returned, each worker before and
  # after its own work. The worker-identity contract above does not need
  # /proc, so its absence only skips this diagnostic block.
  if (has_proc) {
    expect_true(is.finite(master$rss) && master$rss > 0)
    expect_true(is.finite(good$started$rss) && good$started$rss > 0)
    expect_true(is.finite(bad$started$rss) && bad$started$rss > 0)
    expect_true(is.finite(good$rss_after) && good$rss_after > 0)
    expect_true(is.finite(bad$rss_after) && bad$rss_after > 0)
  } else {
    expect_true(all(is.na(c(
      master$rss, good$started$rss, bad$started$rss,
      good$rss_after, bad$rss_after
    ))))
  }
  expect_gte(as.numeric(good$started$time), as.numeric(master$time))
  expect_gte(as.numeric(bad$started$time), as.numeric(master$time))
  expect_lte(as.numeric(good$time_after), as.numeric(master$time_after))
  expect_lte(as.numeric(bad$time_after), as.numeric(master$time_after))
  # The master made no admission and counted nothing: the two readings above
  # are each process's own.
  expect_identical(.cand_kernel_cpp_calls(), 0L)
  expect_identical(.cb_batch_calls(), 0L)
})
