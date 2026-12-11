testthat::skip_on_cran()
# ============================================================================
# test-ref_check-h4-static-markers.R -- H4: the per-marker static layer of the
# sibling-bundle ref_check
#
# `.check_sibling_bundles()` used to evaluate, for every family, every
# validity state and every relation, the same per-marker quantities that depend
# only on (`genotype`, `population_af`, `error_rate`, `ref_sib_contamination`).
# H4 builds the reused log tables once per marker and reads them at the original
# positions. The four build-only fields (`prior`, `emission`, `background_obs`,
# and `offspring_probability`) stay NULL in the stored entry and are recomputed
# only on parent-observation or dam paths that still consume them.
#
# What is NOT in the layer, and must not move into it: parent-conditional state
# or normalisation, offspring grouping, weights, per-group reductions,
# effective counts, leave-one-out results. The single-parent model keeps its
# two computation paths (the sire table is the only one stored; the dam path
# still runs `crossprod()` where it always did).
#
# The layer is built lazily, one marker per first read. It must not call
# `.bundle_precompute()`: that builder walks all 16 parent-observation
# combinations, and the codex counterexample in this file (two 0P reference siblings, two
# markers, af = (0, 0.5), error = (0, 0.001)) turns a successful public call
# into a zero-probability error. Only the all-missing-parent state is built.
#
# Comparison rule, in three layers at every leaf: structure (type, dim,
# dimnames, class, names, attributes) -> `identical(x, y, num.eq = FALSE,
# single.NA = FALSE)` -> raw bytes of the atomic values.
#
# Most blocks compare the new path against the same code with the layer
# switched off, which catches drift between the two paths but not a mistake
# they share. The block "matches numbers frozen from the pre-change
# implementation" is the outside reference sibling: its four scores were taken once from
# origin/main's own `R/reference_check.R`, not from this code.
# ============================================================================

.h4_strict <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

.h4_raw_leaf <- function(x) {
  if (is.double(x)) {
    return(writeBin(as.vector(x), raw(), size = 8L, endian = .Platform$endian))
  }
  if (is.integer(x)) {
    return(writeBin(as.vector(x), raw(), size = 4L, endian = .Platform$endian))
  }
  if (is.logical(x)) {
    return(writeBin(as.integer(x), raw(), size = 4L, endian = .Platform$endian))
  }
  NULL
}

# A wrapper around the lazy accessor must keep its attributes: the scoring
# entry points check `attr(static, "n_marker")` against the genotype they were
# handed, and a wrapper that drops it is refused as "not this builder's layer".
.h4_wrap_static <- function(inner, fun) {
  wrapper <- function(marker) fun(inner, marker)
  attributes(wrapper) <- attributes(inner)
  wrapper
}

# The static builder takes marker metadata, never the genotype matrix: the
# accessor keeps its own construction frame, so binding the matrix there would
# put a second copy of it on the wire to every socket worker. Tests derive the
# metadata exactly as `.check_sibling_bundles()` does.
.h4_static <- function(genotype, population_af, error_rate,
                       ref_sib_contamination) {
  .sibling_static_thunk(
    n_marker = ncol(genotype),
    marker_id = colnames(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
}

.h4_presence <- function(x) {
  if (is.null(x)) {
    return("absent")
  }
  if (all(is.na(x))) {
    return("all-missing")
  }
  if (anyNA(x)) {
    return("partially-missing")
  }
  "present"
}

.h4_with_na <- function(parent, markers) {
  out <- parent
  out[markers] <- NA_real_
  out
}

.h4_expect_same <- function(observed, expected, label) {
  # Layer 1: the public shape of the leaf.
  testthat::expect_identical(typeof(observed), typeof(expected), label = label)
  testthat::expect_identical(dim(observed), dim(expected), label = label)
  testthat::expect_identical(
    dimnames(observed), dimnames(expected),
    label = label
  )
  testthat::expect_identical(class(observed), class(expected), label = label)
  testthat::expect_identical(names(observed), names(expected), label = label)
  testthat::expect_identical(
    attributes(observed), attributes(expected),
    label = label
  )
  # Layer 2: bitwise value identity (0 vs -0, NA vs NaN stay apart).
  testthat::expect_true(.h4_strict(observed, expected), label = label)
  # Layer 3: the raw bytes of the leaf.
  observed_bytes <- .h4_raw_leaf(observed)
  if (!is.null(observed_bytes)) {
    testthat::expect_identical(
      observed_bytes, .h4_raw_leaf(expected),
      label = paste(label, "| raw bytes")
    )
  }
}

# Recursive form: every list node is compared as a structure first, then every
# leaf through `.h4_expect_same()`. The path names make a failure point at the
# exact column of the exact table.
.h4_expect_same_deep <- function(observed, expected, label = "object") {
  if (!is.list(observed) && !is.list(expected)) {
    .h4_expect_same(observed, expected, label)
    return(invisible(NULL))
  }
  testthat::expect_true(is.list(observed), label = paste(label, "| is list"))
  testthat::expect_true(is.list(expected), label = paste(label, "| is list"))
  if (!is.list(observed) || !is.list(expected)) {
    return(invisible(NULL))
  }
  testthat::expect_identical(
    is.data.frame(observed), is.data.frame(expected),
    label = paste(label, "| data frame")
  )
  testthat::expect_identical(
    attributes(observed), attributes(expected),
    label = paste(label, "| attributes")
  )
  testthat::expect_identical(
    length(observed), length(expected),
    label = paste(label, "| length")
  )
  if (length(observed) != length(expected)) {
    return(invisible(NULL))
  }
  child_names <- names(observed)
  for (index in seq_along(observed)) {
    child <- if (is.null(child_names)) {
      paste0("[[", index, "]]")
    } else {
      child_names[[index]]
    }
    .h4_expect_same_deep(
      observed[[index]], expected[[index]],
      paste0(label, "$", child)
    )
  }
  invisible(NULL)
}

# --- deterministic fixtures -------------------------------------------------

.h4_genotype <- function(n_child, n_marker, phase = 0L) {
  values <- outer(
    seq_len(n_child), seq_len(n_marker),
    function(i, m) (i + m - 2L + phase) %% 3L
  )
  storage.mode(values) <- "double"
  rownames(values) <- paste0("C", seq_len(n_child))
  colnames(values) <- paste0("M", seq_len(n_marker))
  values
}

.h4_af <- function(n_marker) {
  seq(0.1, 0.9, length.out = n_marker)
}

.h4_allele <- function(genotype, index) {
  if (genotype == 2) {
    return(1L)
  }
  if (genotype == 0) {
    return(0L)
  }
  if (index == 1L) 1L else 0L
}

# One meiosis draw per child and marker. Deterministic, so the fixture is the
# same in every session; siblings share both parents, half sibs share one.
.h4_meiosis <- function(sire, dam, n_child, offset = 0L) {
  n_marker <- length(sire)
  out <- matrix(0, n_child, n_marker)
  for (child in seq_len(n_child)) {
    for (marker in seq_len(n_marker)) {
      sire_index <- (child + marker + offset) %% 2L + 1L
      dam_index <- (child + 2L * marker + offset) %% 2L + 1L
      out[[child, marker]] <- .h4_allele(sire[[marker]], sire_index) +
        .h4_allele(dam[[marker]], dam_index)
    }
  }
  rownames(out) <- paste0("C", seq_len(n_child))
  colnames(out) <- paste0("M", seq_len(n_marker))
  out
}

.h4_parents <- function(n_marker) {
  list(
    sire = rep(c(0L, 1L, 2L, 1L, 0L, 2L), length.out = n_marker),
    dam = rep(c(2L, 1L, 0L, 0L, 1L, 2L), length.out = n_marker),
    other_sire = rep(c(1L, 2L, 0L, 2L, 1L, 0L), length.out = n_marker),
    other_dam = rep(c(0L, 0L, 1L, 1L, 2L, 2L), length.out = n_marker)
  )
}

# --- oracle helpers ---------------------------------------------------------

.h4_oracle <- function(genotype, child_ids = rownames(genotype),
                       child_weight = rep(1, length(child_ids)),
                       population_af = .h4_af(ncol(genotype)),
                       error_rate = rep(0.001, ncol(genotype)),
                       ref_sib_contamination = 0.01,
                       ref_sib_mislabel_prior = 0.05,
                       max_bundle_states = 4096L,
                       static = NULL) {
  .bundle_relation_oracle(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    static = static
  )
}

.h4_compare_oracle <- function(label, genotype, ...) {
  arguments <- list(...)
  reference <- do.call(.h4_oracle, c(list(genotype = genotype), arguments))
  if (is.null(arguments$population_af)) {
    arguments$population_af <- .h4_af(ncol(genotype))
  }
  if (is.null(arguments$error_rate)) {
    arguments$error_rate <- rep(0.001, ncol(genotype))
  }
  contamination <- if (is.null(arguments$ref_sib_contamination)) {
    0.01
  } else {
    arguments$ref_sib_contamination
  }
  static <- .h4_static(
    genotype = genotype,
    population_af = arguments$population_af,
    error_rate = arguments$error_rate,
    ref_sib_contamination = contamination
  )
  observed <- do.call(.h4_oracle, c(list(genotype = genotype, static = static), arguments))
  .h4_expect_same_deep(observed, reference, label)
  invisible(observed)
}

.h4_check <- function(...) {
  suppressMessages(check_reference_records(...))
}

# A hand-built reference set with three families: one with recorded parents and
# three reference siblings, one 0P family with two reference siblings, one 0P family with six
# registered reference siblings of which one is all-missing and one carries zero weight
# (four usable, enough for the split model to have partitions).
.h4_public_case <- function() {
  n_marker <- 60L
  parents <- .h4_parents(n_marker)
  genotype <- rbind(
    S1 = parents$sire,
    D1 = parents$dam,
    A1 = .h4_meiosis(parents$sire, parents$dam, 1L, 0L)[1L, ],
    A2 = .h4_meiosis(parents$sire, parents$dam, 1L, 1L)[1L, ],
    A3 = .h4_meiosis(parents$sire, parents$dam, 1L, 2L)[1L, ],
    A4 = .h4_meiosis(parents$other_sire, parents$other_dam, 1L, 0L)[1L, ],
    A5 = .h4_meiosis(parents$other_sire, parents$other_dam, 1L, 1L)[1L, ],
    A6 = .h4_meiosis(parents$other_dam, parents$other_sire, 3L, 0L)[1L, ],
    A7 = .h4_meiosis(parents$other_dam, parents$other_sire, 3L, 0L)[2L, ],
    A8 = .h4_meiosis(parents$other_dam, parents$other_sire, 3L, 0L)[3L, ],
    A9 = .h4_meiosis(parents$other_dam, parents$other_sire, 3L, 1L)[1L, ],
    A10 = .h4_meiosis(parents$other_dam, parents$other_sire, 3L, 1L)[2L, ],
    A11 = rep(NA_real_, n_marker)
  )
  storage.mode(genotype) <- "double"
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  list(
    genotype = genotype,
    parents = data.frame(
      family_id = c("FAM001", "FAM002", "FAM003"),
      sire_id = c("S1", NA_character_, NA_character_),
      dam_id = c("D1", NA_character_, NA_character_),
      stringsAsFactors = FALSE
    ),
    ref_sibs = data.frame(
      individual_id = paste0("A", seq_len(11L)),
      family_id = c(rep("FAM001", 3L), rep("FAM002", 2L), rep("FAM003", 6L)),
      weight = c(1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 1),
      stringsAsFactors = FALSE
    ),
    population_af = seq(0.2, 0.8, length.out = n_marker),
    error_rate = rep(0.005, n_marker)
  )
}

.h4_run_public <- function(case, ...) {
  .h4_check(
    case$genotype, case$parents, case$ref_sibs,
    population_af = case$population_af,
    error_rate = case$error_rate,
    min_effective_markers = 10L,
    ...
  )
}

# --- the static entry itself ------------------------------------------------

test_that("H4 static entry holds exactly the reference expressions", {
  n_marker <- 7L
  genotype <- .h4_genotype(3L, n_marker)
  af <- c(0, 0.1, 0.5, 0.9, 1, 0.3, 0.7)
  error_rate <- c(0.001, 0.2, 0, 0.001, 0.001, 0.05, 0.5)
  contamination <- 0.07

  static <- .h4_static(genotype, af, error_rate, contamination)
  transmission <- .transmission_array()
  for (marker in seq_len(n_marker)) {
    entry <- static(marker)
    prior <- .hwe_probs(af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    background_obs <- as.numeric(prior %*% emission)
    offspring_probability <- lapply(0:2, function(observed) {
      .offspring_obs_prob(transmission, emission, observed)
    })
    reference <- list(
      prior = NULL,
      emission = NULL,
      background_obs = NULL,
      parent_log_state = outer(log(prior), log(prior), "+"),
      parent_normalizer = .log_sum_exp(
        outer(log(prior), log(prior), "+"),
        family_id = "BUNDLE",
        marker_id = colnames(genotype)[[marker]]
      ),
      offspring_probability = NULL,
      full_emission_log = .offspring_emission_log(
        transmission, emission, background_obs, contamination, 0:2
      ),
      sire_emission_log = .shared_parent_emit_log(
        transmission, emission, prior, background_obs, contamination,
        "sire", 0:2
      ),
      shared_parent_log_state = log(prior),
      shared_parent_normalizer = .log_sum_exp_values(log(prior))
    )
    .h4_expect_same_deep(
      entry, reference,
      sprintf("marker %d (af=%s error=%s)", marker, af[[marker]],
              error_rate[[marker]])
    )
    on_demand <- .sibling_static_parent_values(
      marker, af, error_rate, transmission
    )
    .h4_expect_same_deep(
      on_demand,
      list(
        prior = prior,
        emission = emission,
        background_obs = background_obs,
        offspring_probability = offspring_probability
      ),
      sprintf("on-demand parent values, marker %d", marker)
    )
    .h4_expect_same_deep(
      .sibling_static_parent_values(
        marker, af, error_rate, transmission, state_only = TRUE
      ),
      list(prior = prior, emission = emission),
      sprintf("state-only parent values, marker %d", marker)
    )
  }
})

test_that("compact static entries omit build-only payloads", {
  genotype <- .h4_genotype(3L, 7L)
  static <- .h4_static(
    genotype, .h4_af(7L), rep(0.001, 7L), 0.01
  )
  entry <- static(1L)
  testthat::expect_null(entry$prior)
  testthat::expect_null(entry$emission)
  testthat::expect_null(entry$background_obs)
  testthat::expect_null(entry$offspring_probability)
  testthat::expect_false(is.null(entry$full_emission_log))
  testthat::expect_false(is.null(entry$sire_emission_log))
  testthat::expect_lt(as.numeric(object.size(entry)), 4000)
})

test_that("H4 compact cache computes only values consumed by each parent path", {
  n_marker <- 9L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.004, n_marker)
  parents <- .h4_parents(n_marker)
  genotype <- .h4_meiosis(parents$sire, parents$dam, 3L)
  rownames(genotype) <- paste0("C", seq_len(nrow(genotype)))
  static <- .h4_static(genotype, af, error_rate, 0.01)
  calls <- logical()
  original <- .sibling_static_parent_values
  testthat::local_mocked_bindings(
    .sibling_static_parent_values = function(marker, population_af, error_rate,
                                              transmission, state_only = FALSE) {
      calls <<- c(calls, state_only)
      original(
        marker, population_af, error_rate, transmission,
        state_only = state_only
      )
    },
    .package = test_pkg_name()
  )

  invisible(.shared_offspring_loglik(
    genotype, rownames(genotype), rep(1, 3L), parents$sire, NULL,
    af, error_rate, 0.01, static = static
  ))
  testthat::expect_length(calls, n_marker)
  testthat::expect_true(all(calls))

  for (role in c("sire", "dam")) {
    calls <- logical()
    invisible(.shared_parent_loglik(
      genotype, rownames(genotype), rep(1, 3L), parents[[role]], role,
      af, error_rate, 0.01, static = static
    ))
    testthat::expect_length(calls, n_marker)
    if (role == "sire") {
      testthat::expect_true(all(calls))
    } else {
      testthat::expect_false(any(calls))
    }
  }

  calls <- logical()
  invisible(.shared_parent_loglik(
    genotype, rownames(genotype), rep(1, 3L), NULL, "dam",
    af, error_rate, 0.01, static = static
  ))
  testthat::expect_length(calls, n_marker)
  testthat::expect_false(any(calls))
})

test_that("H4 static entry is built one marker at a time and kept", {
  n_marker <- 8L
  genotype <- .h4_genotype(3L, n_marker)
  af <- .h4_af(n_marker)
  error_rate <- rep(0.001, n_marker)
  builds <- 0L
  original <- .genotype_emission
  testthat::local_mocked_bindings(
    .genotype_emission = function(...) {
      builds <<- builds + 1L
      original(...)
    },
    .package = test_pkg_name()
  )

  static <- .h4_static(genotype, af, error_rate, 0.01)
  testthat::expect_identical(builds, 0L)
  first <- static(3L)
  testthat::expect_identical(builds, 1L)
  again <- static(3L)
  testthat::expect_identical(builds, 1L)
  testthat::expect_identical(first, again)
  static(7L)
  testthat::expect_identical(builds, 2L)
  testthat::expect_named(
    first,
    c(
      "prior", "emission", "background_obs", "parent_log_state",
      "parent_normalizer", "offspring_probability", "full_emission_log",
      "sire_emission_log", "shared_parent_log_state",
      "shared_parent_normalizer"
    )
  )
})

test_that("H4 static entry never reads a marker with no observed child", {
  n_marker <- 6L
  genotype <- .h4_genotype(4L, n_marker)
  genotype[, 2L] <- NA_real_
  genotype[1L, 5L] <- NA_real_
  reads <- integer(n_marker)
  inner <- .h4_static(
    genotype, .h4_af(n_marker), rep(0.001, n_marker), 0.01
  )
  counting <- .h4_wrap_static(inner, function(accessor, marker) {
    reads[[marker]] <<- reads[[marker]] + 1L
    accessor(marker)
  })

  .h4_oracle(genotype, static = counting)
  testthat::expect_identical(reads[[2L]], 0L)
  testthat::expect_true(all(reads[-2L] > 0L))
})

test_that("H4 oracle reads the static entry it is given", {
  genotype <- .h4_genotype(5L, 20L)
  af <- .h4_af(20L)
  error_rate <- rep(0.001, 20L)
  inner <- .h4_static(genotype, af, error_rate, 0.01)
  reference <- .h4_oracle(genotype)

  # A wrapper that shifts one marker's offspring log table must move the
  # result: this is what proves the layer is consumed rather than accepted and
  # ignored. The table is read by every relation branch, so the shift cannot
  # hide in a branch the fixture does not reach.
  disturbed <- .h4_wrap_static(inner, function(accessor, marker) {
    entry <- accessor(marker)
    if (marker == 4L) {
      entry$full_emission_log <- lapply(
        entry$full_emission_log,
        function(value) value + 1e-6
      )
    }
    entry
  })
  observed <- .h4_oracle(genotype, static = disturbed)
  testthat::expect_false(.h4_strict(observed, reference))
  testthat::expect_true(is.finite(observed$score[["full_sib"]]))

  # The untouched same entry reproduces the reference bit for bit.
  plain <- .h4_oracle(genotype, static = inner)
  .h4_expect_same_deep(plain, reference, "untouched static entry")
})

test_that("H4 static layer is refused when it came from another genotype", {
  n_marker <- 12L
  genotype <- .h4_genotype(3L, n_marker)
  af <- .h4_af(n_marker)
  error_rate <- rep(0.001, n_marker)
  static <- .h4_static(genotype, af, error_rate, 0.01)
  narrower <- genotype[, seq_len(10L), drop = FALSE]
  narrower_af <- af[seq_len(10L)]
  narrower_error <- error_rate[seq_len(10L)]

  testthat::expect_error(
    .shared_offspring_loglik(
      genotype = narrower,
      child_ids = rownames(narrower),
      child_weight = rep(1, nrow(narrower)),
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = narrower_af,
      error_rate = narrower_error,
      ref_sib_contamination = 0.01,
      static = static
    ),
    "n_marker"
  )
  testthat::expect_error(
    .shared_parent_loglik(
      genotype = narrower,
      child_ids = rownames(narrower),
      child_weight = rep(1, nrow(narrower)),
      shared_parent_geno = NULL,
      shared_role = "sire",
      population_af = narrower_af,
      error_rate = narrower_error,
      ref_sib_contamination = 0.01,
      static = static
    ),
    "n_marker"
  )
  # A wrapper that drops the attribute is not the builder's layer either.
  stripped <- function(marker) static(marker)
  testthat::expect_error(
    .shared_offspring_loglik(
      genotype = genotype,
      child_ids = rownames(genotype),
      child_weight = rep(1, nrow(genotype)),
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = af,
      error_rate = error_rate,
      ref_sib_contamination = 0.01,
      static = stripped
    ),
    "n_marker"
  )
})

# --- what the accessor keeps alive -----------------------------------------
#
# The accessor's construction frame is what a socket worker receives when the
# ref_check dispatches `one_family`. `one_family` already carries the genotype
# matrix; a second binding of the same matrix in the accessor's frame is a
# second copy on the wire, because R's serialiser does not de-duplicate
# ordinary atomic vectors across environments.

test_that("H4 static accessor does not retain the genotype matrix", {
  n_marker <- 24L
  genotype <- .h4_genotype(12L, n_marker)
  static <- .h4_static(genotype, .h4_af(n_marker), rep(0.001, n_marker), 0.01)
  # A read must not bring the matrix back into the frame either.
  static(1L)

  env <- environment(static)
  testthat::expect_false(exists("genotype", envir = env, inherits = FALSE))
  testthat::expect_false("genotype" %in% ls(env, all.names = TRUE))
  # No other name in the frame holds the matrix or an equal copy of it.
  for (name in ls(env, all.names = TRUE)) {
    value <- get(name, envir = env, inherits = FALSE)
    if (is.matrix(value)) {
      testthat::expect_false(identical(value, genotype), label = name)
    }
    if (is.list(value) && length(value) > 0L) {
      for (entry in value) {
        if (is.matrix(entry)) {
          testthat::expect_false(identical(entry, genotype), label = name)
        }
      }
    }
  }
})

test_that("H4 static accessor serialises without a copy of the matrix", {
  n_marker <- 40L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.001, n_marker)
  narrow <- .h4_genotype(50L, n_marker)
  wide <- .h4_genotype(2000L, n_marker)
  narrow_static <- .h4_static(narrow, af, error_rate, 0.01)
  wide_static <- .h4_static(wide, af, error_rate, 0.01)
  narrow_static(1L)
  wide_static(1L)

  narrow_bytes <- length(serialize(narrow_static, NULL, version = 3L))
  wide_bytes <- length(serialize(wide_static, NULL, version = 3L))

  # The row count does not enter the frame: 40 times the rows, same bytes.
  testthat::expect_identical(wide_bytes, narrow_bytes)

  # The shape the accessor used to have: a frame that also binds the matrix.
  retaining <- function(marker) wide_static(marker)
  retaining_env <- new.env(parent = emptyenv())
  retaining_env$genotype <- wide
  retaining_env$static <- wide_static
  environment(retaining) <- retaining_env
  retaining_bytes <- length(serialize(retaining, NULL, version = 3L))
  matrix_bytes <- length(serialize(wide, NULL, version = 3L))
  testthat::expect_gt(retaining_bytes - wide_bytes, 0.75 * matrix_bytes)
})

test_that("H4 dispatch payload carries one copy of the genotype matrix", {
  test_socket_library()
  n_marker <- 40L
  genotype <- .h4_genotype(2000L, n_marker)
  static <- .h4_static(genotype, .h4_af(n_marker), rep(0.001, n_marker), 0.01)
  # Marker 1 is built here, marker 2 is built by the worker on its first read.
  static(1L)

  # Shaped like `one_family`: the closure captures the matrix and the accessor.
  worker <- function(index) {
    list(
      index = index,
      rows = nrow(genotype),
      markers = ncol(genotype),
      prior = static(2L)$prior,
      retains_genotype = exists(
        "genotype",
        envir = environment(static),
        inherits = FALSE
      )
    )
  }
  worker_env <- new.env(parent = baseenv())
  worker_env$genotype <- genotype
  worker_env$static <- static
  environment(worker) <- worker_env

  # The old shape, for the byte comparison: the same closure, but its accessor
  # also binds the matrix.
  old_static <- function(marker) static(marker)
  old_static_env <- new.env(parent = emptyenv())
  old_static_env$genotype <- genotype
  old_static_env$static <- static
  environment(old_static) <- old_static_env
  old_worker <- function(index) old_static(1L)$prior
  old_worker_env <- new.env(parent = baseenv())
  old_worker_env$genotype <- genotype
  old_worker_env$old_static <- old_static
  environment(old_worker) <- old_worker_env

  matrix_bytes <- length(serialize(genotype, NULL, version = 3L))
  payload_bytes <- length(serialize(list(worker), NULL, version = 3L))
  old_payload_bytes <- length(serialize(list(old_worker), NULL, version = 3L))
  testthat::expect_gt(old_payload_bytes - payload_bytes, 0.75 * matrix_bytes)

  lanes <- test_lanes(2L)
  cluster <- parallel::makePSOCKcluster(lanes, type = "PSOCK")
  withr::defer(try(parallel::stopCluster(cluster), silent = TRUE))
  # The workers start from a fresh session; hand them this session's library
  # paths so the package namespace behind the accessor can be loaded.
  parallel::clusterCall(cluster, eval, call(".libPaths", .libPaths()))
  results <- parallel::clusterApply(cluster, seq_len(lanes), worker)

  expected <- static(2L)$prior
  testthat::expect_length(results, lanes)
  for (result in results) {
    testthat::expect_identical(result$rows, nrow(genotype))
    testthat::expect_identical(result$markers, ncol(genotype))
    testthat::expect_identical(result$prior, expected)
    testthat::expect_false(result$retains_genotype)
  }
  # Identical on every field; `index` names the task, so it differs by design.
  strip_index <- function(result) result[names(result) != "index"]
  testthat::expect_identical(strip_index(results[[1L]]), strip_index(results[[2L]]))
})

# The block above shapes two closures by hand. This one asks the question the
# hand-shaped block cannot: what does the reference check itself put on the wire? The
# public entry runs with the socket backend, and the object handed to
# `.psock_export_context()` -- `one_family` and the frame it keeps -- is
# serialised where the transport would serialise it, before the real exporter
# runs. Two checks on the same reference set, the second with 1,000 genotyped
# individuals that are neither parents nor reference siblings, differ only in the
# genotype's row count, so the payload must carry one copy of the matrix and
# grow by what the matrix grows by. A second copy arrives through a promise
# left unevaluated in that frame, because the promise carries the environment
# it would be evaluated in -- the public reference check's own frame, where `genotype` is
# bound too.
#
# The observer reads no binding of the frame it measures. Reading one -- the
# genotype above all -- evaluates the promise in place, replaces it with a
# value, and hides exactly the copy this test looks for.
test_that("H4 sibling dispatch carries one copy of the genotype matrix", {
  test_socket_library()
  small <- .h4_public_case()
  large <- .h4_public_case()
  large$genotype <- rbind(
    large$genotype,
    .h4_genotype(1000L, ncol(large$genotype))
  )

  payloads <- list()
  original <- .psock_export_context
  observe <- function(cl, fun) {
    frame <- environment(fun)
    # The sibling stage is the dispatch whose frame holds `sibling_static`;
    # the parent and reference-sibling stages dispatch closures of their own.
    if (is.environment(frame) &&
        exists("sibling_static", envir = frame, inherits = FALSE)) {
      payloads[[length(payloads) + 1L]] <<- serialize(fun, NULL, version = 3L)
    }
    original(cl, fun)
  }
  testthat::local_mocked_bindings(
    .psock_export_context = observe,
    .package = test_pkg_name()
  )
  withr::local_options(list(sibswift.parallel_backend = "psock"))

  run <- function(case) {
    before <- length(payloads)
    result <- .h4_run_public(case, n_cores = 2L)
    # One export per ref_check, and it really ran on two lanes.
    testthat::expect_length(payloads, before + 1L)
    testthat::expect_identical(result$params$n_cores, 2L)
    payloads[[length(payloads)]]
  }
  payload_small <- run(small)
  payload_large <- run(large)

  # A matrix reaches the payload as its doubles in column order, big endian, so
  # an exact byte search counts how many copies the frame carries. This reading
  # does not depend on how the package was loaded.
  copies <- function(genotype, payload) {
    bytes <- writeBin(as.vector(genotype), raw(), size = 8L, endian = "big")
    length(grepRaw(bytes, payload, fixed = TRUE, all = TRUE))
  }
  testthat::expect_identical(copies(small$genotype, payload_small), 1L)
  testthat::expect_identical(copies(large$genotype, payload_large), 1L)

  matrix_bytes <- function(genotype) {
    length(serialize(genotype, NULL, version = 3L))
  }
  matrix_growth <- matrix_bytes(large$genotype) - matrix_bytes(small$genotype)
  # 1,000 rows of 60 doubles, plus their row names and the attribute headers.
  testthat::expect_gt(matrix_growth, 1000L * ncol(small$genotype) * 8L)

  # The byte-growth reading is exact only in an installed package. A source
  # tree is parsed on load, and pkgload hangs that parse -- `srcref`,
  # `wholeSrcref`, `expressionsIndex` -- beside the functions it hands out;
  # serialised, those annotations add about 15 KB per 1,000 rows and carry no
  # genotype data (neither payload holds a single byte of the matrix's row
  # names). `R CMD check` and the review's own `assert-dispatch-growth.R` both
  # measure the installed shape, so this reading runs there.
  installed <- file.exists(file.path(
    getNamespaceInfo(asNamespace(test_pkg_name()), "path"), "R", paste0(test_pkg_name(), ".rdb")
  ))
  if (installed) {
    testthat::expect_identical(
      length(payload_large) - length(payload_small),
      matrix_growth
    )
  }
})

# --- oracle-level equivalence across the input axes -------------------------

test_that("H4 static layer is bitwise identical across the marker axes", {
  n_marker <- 30L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.001, n_marker)
  genotype <- .h4_genotype(5L, n_marker)

  .h4_compare_oracle("base", genotype)
  .h4_compare_oracle(
    "non-integer weights", genotype,
    child_weight = c(0.25, 0.5, 1.5, 2, 0.75)
  )
  .h4_compare_oracle("zero weights", genotype, child_weight = rep(0, 5L))
  .h4_compare_oracle(
    "mixed zero weights", genotype,
    child_weight = c(0, 1, 0, 1, 0)
  )
  .h4_compare_oracle(
    "error zero", genotype,
    error_rate = rep(0, n_marker)
  )
  .h4_compare_oracle(
    "error high", genotype,
    error_rate = rep(0.2, n_marker)
  )
  .h4_compare_oracle(
    "contamination zero", genotype,
    ref_sib_contamination = 0
  )
  .h4_compare_oracle(
    "contamination one", genotype,
    ref_sib_contamination = 1
  )
  .h4_compare_oracle(
    "mislabel prior small", genotype,
    ref_sib_mislabel_prior = 0.01
  )

  endpoints <- af
  endpoints[c(1L, 2L)] <- 0
  endpoints[c(3L, 4L)] <- 1
  .h4_compare_oracle(
    "endpoint af", genotype,
    population_af = endpoints,
    error_rate = rep(0.001, n_marker),
    ref_sib_contamination = 0
  )
  .h4_compare_oracle(
    "endpoint af, contamination one", genotype,
    population_af = endpoints,
    error_rate = rep(0.2, n_marker),
    ref_sib_contamination = 1
  )
})

test_that("H4 static layer is bitwise identical with missing dosages", {
  n_marker <- 24L
  af <- rep(0.35, n_marker)
  error_rate <- rep(0.001, n_marker)

  genotype <- .h4_genotype(4L, n_marker)
  genotype[, 1L] <- NA_real_
  genotype[1L, 2L] <- NA_real_
  genotype[2L, 3L] <- NA_real_
  genotype[3L, 4L] <- NA_real_
  genotype[4L, 5L] <- NA_real_
  .h4_compare_oracle("missing markers", genotype)
  .h4_compare_oracle(
    "missing markers, contamination one", genotype,
    ref_sib_contamination = 1
  )
  .h4_compare_oracle(
    "missing markers, zero weight", genotype,
    child_weight = rep(0, 4L)
  )
  .h4_compare_oracle(
    "missing markers, error zero", genotype,
    error_rate = rep(0, n_marker)
  )
})

test_that("H4 static layer is bitwise identical for every offspring grouping", {
  n_marker <- 20L
  genotype <- .h4_genotype(6L, n_marker)
  # `C1` alone is the smallest shape there is. It is also the one shape where
  # this layer is not a time saver: one family, one child, one consumer per
  # marker means the build is paid once and read once, so the wall clock is
  # about what it was before (and can be slightly worse). It still must be
  # correct.
  groupings <- list(
    c("C1"),
    c("C1", "C2"),
    c("C5", "C1", "C3"),
    c("C4", "C2", "C1", "C3"),
    c("C1", "C2", "C3", "C4", "C5"),
    rownames(genotype),
    c("C6", "C4", "C2"),
    c("C2", "C6", "C3", "C5")
  )
  for (ids in groupings) {
    .h4_compare_oracle(
      paste("children", paste(ids, collapse = ",")),
      genotype,
      child_ids = ids,
      child_weight = seq(0.5, 1.5, length.out = length(ids))
    )
  }
})

test_that("H4 static layer is bitwise identical under reordering", {
  n_marker <- 20L
  genotype <- .h4_genotype(5L, n_marker)
  af <- .h4_af(n_marker)
  error_rate <- seq(0.001, 0.05, length.out = n_marker)

  children <- c("C3", "C5", "C1", "C4", "C2")
  .h4_compare_oracle(
    "child order reversed", genotype,
    child_ids = children,
    population_af = af, error_rate = error_rate
  )
  marker_order <- c(7L, 2L, 19L, 1L, 13L, 5L, 20L, 3L, 11L, 9L,
                    4L, 17L, 6L, 15L, 8L, 12L, 10L, 18L, 14L, 16L)
  permuted <- genotype[, marker_order, drop = FALSE]
  .h4_compare_oracle(
    "marker order permuted", permuted,
    population_af = af[marker_order],
    error_rate = error_rate[marker_order]
  )
})

# --- each kinship alternative ----------------------------------------------

test_that("H4 static layer is bitwise identical in every relation branch", {
  n_marker <- 30L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.005, n_marker)
  parents <- .h4_parents(n_marker)

  full_sib <- .h4_meiosis(parents$sire, parents$dam, 4L)
  half_sib <- rbind(
    .h4_meiosis(parents$sire, parents$dam, 2L),
    .h4_meiosis(parents$sire, parents$other_dam, 2L)
  )
  rownames(half_sib) <- paste0("H", seq_len(nrow(half_sib)))
  split <- rbind(
    .h4_meiosis(parents$sire, parents$dam, 2L),
    .h4_meiosis(parents$other_sire, parents$other_dam, 2L, offset = 1L)
  )
  rownames(split) <- paste0("S", seq_len(nrow(split)))

  cases <- list(full_sib = full_sib, half_sib = half_sib, split = split)
  for (case in names(cases)) {
    observed <- .h4_compare_oracle(
      paste("relation", case), cases[[case]],
      population_af = af, error_rate = error_rate
    )
    testthat::expect_true(
      all(c("full_sib", "half_sib", "split", "unrelated") %in%
            names(observed$score)),
      label = paste("relation", case, "| all four scores")
    )
    testthat::expect_true(
      is.finite(observed$score[["full_sib"]]),
      label = paste("relation", case, "| full sib score")
    )
    testthat::expect_true(
      is.finite(observed$score[["half_sib"]]),
      label = paste("relation", case, "| half sib score")
    )
    testthat::expect_true(
      is.finite(observed$score[["unrelated"]]),
      label = paste("relation", case, "| unrelated score")
    )
  }
  # Four or more children enable the split model; three do not.
  four <- .h4_oracle(full_sib, population_af = af, error_rate = error_rate)
  testthat::expect_gt(four$split$partition_count, 0L)
  testthat::expect_true(is.finite(four$split$loglik))
  three <- .h4_oracle(
    full_sib[1:3, , drop = FALSE],
    population_af = af, error_rate = error_rate
  )
  testthat::expect_identical(three$split$partition_count, 0L)
  testthat::expect_identical(three$split$loglik, -Inf)
})

test_that("H4 oracle matches numbers frozen from the pre-change implementation", {
  # Everything else in this file compares the new path against the same new
  # code with the layer switched off. That catches a drift between the two
  # paths but not a mistake both of them share. This block is the outside
  # reference sibling: the four scores below were computed once (2026-10-23) by loading
  # `R/reference_check.R` exactly as it stands at origin/main 53b6a05 into an
  # environment whose parent is the package namespace, and calling that file's
  # own `.bundle_relation_oracle()` on the fixture below. They do not come
  # from the current code. Tolerance, not raw bytes, because the values are
  # floating point and this reference sibling is meant to survive a different BLAS.
  n_marker <- 12L
  af <- seq(0.1, 0.9, length.out = n_marker)
  error_rate <- rep(0.002, n_marker)
  genotype <- outer(
    seq_len(4L), seq_len(n_marker),
    function(i, m) (i + m - 2L) %% 3L
  )
  storage.mode(genotype) <- "double"
  rownames(genotype) <- paste0("C", seq_len(4L))
  colnames(genotype) <- paste0("M", seq_len(n_marker))

  observed <- .h4_oracle(
    genotype,
    child_weight = c(0.5, 1, 1.5, 2),
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L,
    static = .h4_static(genotype, af, error_rate, 0.01)
  )

  testthat::expect_equal(
    observed$score,
    c(
      full_sib = -87.537010946685967,
      half_sib = -85.069408568908116,
      split = -74.694693523534198,
      unrelated = -85.469084097959126
    ),
    tolerance = 1e-10
  )
  testthat::expect_equal(
    observed$posterior,
    c(
      full_sib = 2.646236255459608e-06,
      half_sib = 3.121006775634813e-05,
      split = 9.999452161726612e-01,
      unrelated = 2.092752332704434e-05
    ),
    tolerance = 1e-10
  )
  testthat::expect_equal(observed$full_sib_gap, -12.842317423151769,
                         tolerance = 1e-10)
  testthat::expect_equal(observed$relationship_gap, 10.374715045373918,
                         tolerance = 1e-10)
  testthat::expect_identical(observed$state_count, 14)
  testthat::expect_identical(observed$best_relationship, "split")
  testthat::expect_identical(observed$full_sib$effective, 12L)
})

test_that("H4 static layer leaves parent-conditional states on the original expression", {
  n_marker <- 18L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.004, n_marker)
  parents <- .h4_parents(n_marker)
  genotype <- .h4_meiosis(parents$sire, parents$dam, 4L)
  rownames(genotype) <- paste0("C", seq_len(nrow(genotype)))
  weights <- c(0.5, 1, 1.5, 2)
  static <- .h4_static(genotype, af, error_rate, 0.01)

  # A parent that is present but has missing dosages must not take the cached
  # all-missing state: the cache only covers `is.null(parent)`. Both a partial
  # and an all-NA vector are checked on each side.
  partial_sire <- .h4_with_na(parents$sire, c(2L, 5L, 9L))
  partial_dam <- .h4_with_na(parents$dam, c(1L, 7L, 18L))
  blank_sire <- .h4_with_na(parents$sire, seq_len(n_marker))
  blank_dam <- .h4_with_na(parents$dam, seq_len(n_marker))

  for (cavity in c(FALSE, TRUE)) {
    for (argument in list(
      list(sire = NULL, dam = NULL),
      list(sire = parents$sire, dam = NULL),
      list(sire = NULL, dam = parents$dam),
      list(sire = parents$sire, dam = parents$dam),
      list(sire = partial_sire, dam = NULL),
      list(sire = parents$sire, dam = partial_dam),
      list(sire = partial_sire, dam = partial_dam),
      list(sire = blank_sire, dam = NULL),
      list(sire = parents$sire, dam = blank_dam)
    )) {
      reference <- .shared_offspring_loglik(
        genotype = genotype,
        child_ids = rownames(genotype),
        child_weight = weights,
        sire_geno = argument$sire,
        dam_geno = argument$dam,
        population_af = af,
        error_rate = error_rate,
        ref_sib_contamination = 0.01,
        cavity = cavity
      )
      observed <- .shared_offspring_loglik(
        genotype = genotype,
        child_ids = rownames(genotype),
        child_weight = weights,
        sire_geno = argument$sire,
        dam_geno = argument$dam,
        population_af = af,
        error_rate = error_rate,
        ref_sib_contamination = 0.01,
        cavity = cavity,
        static = static
      )
      .h4_expect_same_deep(
        observed, reference,
        sprintf(
          "offspring: sire %s, dam %s, cavity %s",
          .h4_presence(argument$sire),
          .h4_presence(argument$dam),
          cavity
        )
      )
    }
  }

  for (role in c("sire", "dam")) {
    for (shared in list(
      NULL, parents[[role]],
      .h4_with_na(parents[[role]], c(3L, 11L, 17L)),
      .h4_with_na(parents[[role]], seq_len(n_marker))
    )) {
      for (cavity in c(FALSE, TRUE)) {
        reference <- .shared_parent_loglik(
          genotype = genotype,
          child_ids = rownames(genotype),
          child_weight = weights,
          shared_parent_geno = shared,
          shared_role = role,
          population_af = af,
          error_rate = error_rate,
          ref_sib_contamination = 0.01,
          cavity = cavity
        )
        observed <- .shared_parent_loglik(
          genotype = genotype,
          child_ids = rownames(genotype),
          child_weight = weights,
          shared_parent_geno = shared,
          shared_role = role,
          population_af = af,
          error_rate = error_rate,
          ref_sib_contamination = 0.01,
          cavity = cavity,
          static = static
        )
        .h4_expect_same_deep(
          observed, reference,
          sprintf(
            "shared parent: role %s, parent %s, cavity %s",
            role,
            .h4_presence(shared),
            cavity
          )
        )
      }
    }
  }
})

test_that("H4 static layer does not replace the dam computation path", {
  n_marker <- 12L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.004, n_marker)
  parents <- .h4_parents(n_marker)
  genotype <- .h4_meiosis(parents$sire, parents$dam, 3L)
  rownames(genotype) <- paste0("C", seq_len(nrow(genotype)))
  static <- .h4_static(genotype, af, error_rate, 0.01)
  # Build every entry before the mock is installed, so `calls` only records
  # what the scoring body itself evaluates.
  for (marker in seq_len(n_marker)) {
    static(marker)
  }

  calls <- character()
  original <- .shared_parent_emit_log
  testthat::local_mocked_bindings(
    .shared_parent_emit_log = function(transmission, emission, prior,
                                            background_obs,
                                            ref_sib_contamination, shared_role,
                                            observed_values,
                                            offspring_probability = NULL) {
      calls <<- c(calls, shared_role)
      original(
        transmission, emission, prior, background_obs,
        ref_sib_contamination, shared_role, observed_values,
        offspring_probability = offspring_probability
      )
    },
    .package = test_pkg_name()
  )

  run <- function(role) {
    .shared_parent_loglik(
      genotype = genotype,
      child_ids = rownames(genotype),
      child_weight = rep(1, 3L),
      shared_parent_geno = NULL,
      shared_role = role,
      population_af = af,
      error_rate = error_rate,
      ref_sib_contamination = 0.01,
      static = static
    )
  }
  run("sire")
  testthat::expect_length(calls, 0L)
  run("dam")
  testthat::expect_true(all(calls == "dam"))
  testthat::expect_gt(length(calls), 0L)
})

test_that("H4 static layer agrees with a supplied precompute", {
  n_marker <- 15L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.003, n_marker)
  parents <- .h4_parents(n_marker)
  genotype <- .h4_meiosis(parents$sire, parents$dam, 3L)
  rownames(genotype) <- paste0("C", seq_len(nrow(genotype)))
  precompute <- .bundle_precompute(genotype, af, error_rate)
  static <- .h4_static(genotype, af, error_rate, 0.01)

  reference <- .shared_parent_loglik(
    genotype = genotype,
    child_ids = rownames(genotype),
    child_weight = rep(1, 3L),
    shared_parent_geno = parents$sire,
    shared_role = "sire",
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    precompute = precompute
  )
  observed <- .shared_parent_loglik(
    genotype = genotype,
    child_ids = rownames(genotype),
    child_weight = rep(1, 3L),
    shared_parent_geno = parents$sire,
    shared_role = "sire",
    population_af = af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01,
    precompute = precompute,
    static = static
  )
  .h4_expect_same_deep(observed, reference, "precompute with static")
})

# --- the whole public ref_check -------------------------------------------------

test_that("H4 leaves the whole ref_check bitwise identical", {
  case <- .h4_public_case()
  reference <- .h4_run_public(case)
  testthat::local_mocked_bindings(
    .sibling_static_thunk = function(...) NULL,
    .package = test_pkg_name()
  )
  observed <- .h4_run_public(case)

  .h4_expect_same_deep(observed, reference, "whole ref_check")

  # The evidence tables must carry real values, so the comparison above is not
  # a comparison of empty rows. Grouping evidence first, then the registered
  # records that the reference check kept or dropped.
  bundles <- observed$bundles
  testthat::expect_identical(
    sort(bundles$family_id), c("FAM001", "FAM002", "FAM003")
  )
  testthat::expect_true(all(is.finite(bundles$sibling_posterior)))
  testthat::expect_true(all(is.finite(bundles$sibling_bundle_gap_log_bf)))
  testthat::expect_true(all(is.finite(bundles$relationship_gap_log_bf)))
  testthat::expect_true(any(bundles$sibling_best_relationship == "full_sib"))
  testthat::expect_true(any(bundles$sibling_best_relationship == "split"))
  testthat::expect_true(any(bundles$split_partition_count > 0L))
  testthat::expect_true(any(bundles$split_posterior > 0.5))
  testthat::expect_true(any(bundles$relationship_status == "SPLIT_LIKELY"))
  testthat::expect_true(any(bundles$suggested_outlier == "A2"))
  testthat::expect_true(all(bundles$winner_certified))
  testthat::expect_false(any(bundles$state_space_exceeded))
  testthat::expect_identical(
    sort(unique(bundles$reference_composition)),
    c("0P+2O", "0P+6O", "2P+3O")
  )
  testthat::expect_true(any(bundles$n_recorded_ref_sibs == 6L))

  # Every registered reference sibling is checked; the zero-weight one keeps its record,
  # the all-missing one is recorded as insufficient.
  testthat::expect_identical(
    sort(observed$ref_sibs$individual_id), sort(paste0("A", seq_len(11L)))
  )
  testthat::expect_true(any(observed$ref_sibs$original_weight == 0))
  testthat::expect_true(
    observed$ref_sibs$status[
      observed$ref_sibs$individual_id == "A11"
    ] == "INSUFFICIENT_INFORMATION"
  )
  # Only confirmed reference siblings survive into the checked reference set.
  testthat::expect_identical(
    sort(observed$checked_ref_sibs$individual_id), c("A1", "A2", "A3")
  )
  testthat::expect_identical(
    sort(observed$families$family_id), c("FAM001", "FAM002", "FAM003")
  )
  testthat::expect_true(
    observed$families$assignment_ready[
      observed$families$family_id == "FAM001"
    ]
  )
  testthat::expect_false(any(
    observed$families$assignment_ready[
      observed$families$family_id != "FAM001"
    ]
  ))
  testthat::expect_identical(nrow(observed$parents), 3L)
  testthat::expect_identical(
    observed$parents$status[observed$parents$family_id == "FAM001"],
    "SUPPORTED"
  )
  # Support is counted only where a parent record exists; the two 0P families
  # keep their row with a missing support weight rather than a fabricated one.
  testthat::expect_identical(
    observed$parents$support_n, c(3L, 2L, 5L)
  )
  testthat::expect_identical(
    observed$parents$support_weight, c(3, NA_real_, NA_real_)
  )
  testthat::expect_identical(
    observed$parents$status,
    c("SUPPORTED", "NOT_APPLICABLE", "NOT_APPLICABLE")
  )
  testthat::expect_identical(length(observed$checked_parents), 1L)
  testthat::expect_identical(names(observed$checked_parents), "FAM001")
})

test_that("H4 leaves the reference check bitwise identical under reordering and missingness", {
  case <- .h4_public_case()

  reordered <- case
  reordered$ref_sibs <- case$ref_sibs[rev(seq_len(nrow(case$ref_sibs))), ]
  marker_order <- rev(seq_len(ncol(case$genotype)))
  reordered$genotype <- case$genotype[, marker_order, drop = FALSE]
  reordered$population_af <- case$population_af[marker_order]
  reordered$error_rate <- case$error_rate[marker_order]

  reference <- .h4_run_public(reordered)
  testthat::local_mocked_bindings(
    .sibling_static_thunk = function(...) NULL,
    .package = test_pkg_name()
  )
  observed <- .h4_run_public(reordered)
  .h4_expect_same_deep(observed, reference, "reordered ref_check")
})

test_that("H4 keeps the whole ref_check free of static construction on early exits", {
  reads <- integer()
  original <- .sibling_static_thunk
  testthat::local_mocked_bindings(
    .sibling_static_thunk = function(n_marker, marker_id, population_af,
                                          error_rate, ref_sib_contamination) {
      inner <- original(n_marker, marker_id, population_af, error_rate,
                        ref_sib_contamination)
      .h4_wrap_static(inner, function(accessor, marker) {
        reads[[length(reads) + 1L]] <<- marker
        accessor(marker)
      })
    },
    .package = test_pkg_name()
  )

  n_marker <- 40L
  af <- .h4_af(n_marker)
  error_rate <- rep(0.001, n_marker)
  parents <- .h4_parents(n_marker)
  child <- .h4_meiosis(parents$sire, parents$dam, 1L)[1L, ]
  genotype <- rbind(
    A1 = child,
    A2 = .h4_meiosis(parents$sire, parents$dam, 1L, 1L)[1L, ]
  )
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  run <- function(...) {
    .h4_check(
      genotype, NULL, ref_sibs,
      population_af = af,
      error_rate = error_rate,
      min_effective_markers = 10L,
      ...
    )
  }

  # No usable reference sibling: the family returns before the bundle oracle.
  missing_genotype <- genotype
  missing_genotype[, ] <- NA_real_
  reads <- integer()
  invisible(suppressMessages(.h4_check(
    missing_genotype, NULL, ref_sibs,
    population_af = af,
    error_rate = error_rate,
    min_effective_markers = 10L
  )))
  testthat::expect_length(reads, 0L)

  # State space over the cap: the oracle returns exceeded before scoring.
  reads <- integer()
  testthat::expect_warning(run(max_bundle_states = 1L), "max_bundle_states")
  testthat::expect_length(reads, 0L)

  # A scorable family reads the layer.
  reads <- integer()
  invisible(run())
  testthat::expect_gt(length(reads), 0L)
})

test_that("H4 ref_check agrees bitwise across serial and parallel lanes", {
  skip_on_os("windows")
  lanes <- test_lanes(2L)
  testthat::skip_if(lanes < 2L, "this session allows only one child process")
  case <- .h4_public_case()
  strip_record <- function(x) {
    x$params$n_cores <- NULL
    x$params$n_cores_requested <- NULL
    x
  }
  serial <- strip_record(.h4_run_public(case, n_cores = 1L))
  parallel <- .h4_run_public(case, n_cores = lanes)
  testthat::expect_gt(parallel$params$n_cores, 1L)
  parallel <- strip_record(parallel)
  .h4_expect_same_deep(parallel, serial, "serial vs parallel lanes")
})

# --- the codex public-entry counterexample ---------------------------------

test_that("H4 keeps the 0P call that prebuilding all parent states breaks", {
  genotype <- rbind(
    A1 = c(0, 0),
    A2 = c(0, 1)
  )
  colnames(genotype) <- c("m1", "m2")
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  run <- function() {
    .h4_check(
      genotype, NULL, ref_sibs,
      population_af = c(0, 0.5),
      error_rate = c(0, 0.001),
      min_effective_markers = 2L
    )
  }

  ref_check <- run()
  testthat::expect_identical(ref_check$families$reference_composition, "0P+2O")
  testthat::expect_identical(
    ref_check$bundles$n_recorded_ref_sibs, 2L
  )

  # The all-16-combination builder cannot run on this fixture. This is the
  # evidence behind building only the all-missing-parent state, one marker at
  # a time; the layer must not route through it.
  testthat::expect_error(
    .bundle_precompute(genotype, c(0, 0.5), c(0, 0.001)),
    "zero probability"
  )

  testthat::local_mocked_bindings(
    .sibling_static_thunk = function(...) NULL,
    .package = test_pkg_name()
  )
  reference <- run()
  .h4_expect_same_deep(ref_check, reference, "codex counterexample")
})
