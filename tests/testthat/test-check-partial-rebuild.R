testthat::skip_on_cran()
# ============================================================================
# test-ref_check-partial-rebuild.R -- section C of the reference check rebuild governance
# (design sibswift-X section 10.5.8.3): within one ref_check call, only the families
# whose inputs moved are rebuilt. This file covers rows 13-15, 18 and 23-26 of
# the regression matrix (section 10.5.8.7).
#
# The comparison rule is the design's: identical(x, y, num.eq = FALSE,
# single.NA = FALSE). Integers and logicals are compared strictly, NA and NaN
# stay apart, names and dimnames must match.
#
# The reference arm is always a call with `state = NULL` (every build in full);
# the candidate arm is the same call sequence with one state environment
# carried across steps. End-to-end the reference arm drops the state argument
# before every scoring call, which is exactly the pre-C rebuild path.
# ============================================================================

.partial_strict <- function(x, y) {
  identical(x, y, num.eq = FALSE, single.NA = FALSE)
}

.partial_expect <- function(observed, expected, info) {
  testthat::expect_true(.partial_strict(observed, expected), info = info)
}

.partial_expect_fields <- function(observed, expected, fields, info) {
  for (field in fields) {
    .partial_expect(
      observed[[field]], expected[[field]],
      paste(info, "|", field)
    )
  }
}

.partial_fixture <- function(n_families = 6L, n_snps = 60L,
                             n_offspring_per_family = 3L,
                             n_ref_sibs_per_family = 2L,
                             ref_sib_mislabel_rate = 0.3,
                             parent_error_rate = 0,
                             seed = 20201L) {
  suppressMessages(simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = n_offspring_per_family,
    n_ref_sibs_per_family = n_ref_sibs_per_family,
    n_unknown = 0L,
    ref_sib_mislabel_rate = ref_sib_mislabel_rate,
    parent_error_rate = parent_error_rate,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = seed
  ))
}

.partial_components <- function(sim, parents = sim$parents,
                                ref_sibs = sim$ref_sibs, family_axis = NULL) {
  genotype <- sim$genotype
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_object <- .prepare_ref_sibs(ref_sibs, genotype)
  if (is.null(family_axis)) {
    family_axis <- sort(union(
      names(parent_entries), unique(ref_sib_object$family_id)
    ))
  }
  list(
    genotype = genotype,
    parent_entries = .complete_parent_entries(parent_entries, family_axis),
    ref_sibs = ref_sib_object,
    family_ids = family_axis,
    population_af = .population_af(genotype),
    error_rate = rep(0.001, ncol(genotype)),
    ref_sib_contamination = 0.01
  )
}

# The effective-weight expression of `.ref_sib_loo_scores()`, kept here so
# the reference model is built from the same reference-sibling table the candidate sees.
.partial_weighted <- function(ref_sibs, responsibility) {
  weighted <- ref_sibs
  weighted$weight <- ref_sibs$weight * responsibility[ref_sibs$individual_id]
  weighted$weight[
    !is.finite(weighted$weight) |
      weighted$weight <= .Machine$double.eps
  ] <- 0
  attr(weighted, "geno") <- attr(ref_sibs, "geno")
  weighted
}

.partial_responsibility <- function(comp, value = 1) {
  stats::setNames(rep(value, nrow(comp$ref_sibs)), comp$ref_sibs$individual_id)
}

.partial_scores <- function(comp, responsibility, state = NULL,
                            n_cores = 1L, static_cache = NULL) {
  .ref_sib_loo_scores(
    genotype = comp$genotype,
    parent_entries = comp$parent_entries,
    ref_sibs = comp$ref_sibs,
    family_ids = comp$family_ids,
    responsibility = responsibility,
    population_af = comp$population_af,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    n_cores = n_cores,
    static_cache = static_cache,
    state = state
  )
}

# The full model and leave-one-out cache for one input set, built without a
# state and without the static cache: the reference the candidate's retained
# objects must equal field by field.
.partial_reference <- function(comp, responsibility) {
  weighted <- .partial_weighted(comp$ref_sibs, responsibility)
  model <- .build_family_models(
    genotype = comp$genotype,
    parent_entries = comp$parent_entries,
    ref_sib_table = weighted,
    family_ids = comp$family_ids,
    population_af = comp$population_af,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    return_log_state = TRUE,
    static_cache = NULL
  )
  cache <- .ref_sib_loo_cache(
    parent_entries = comp$parent_entries,
    ref_sibs = weighted,
    family_ids = comp$family_ids,
    background_obs = model$background_obs,
    error_rate = comp$error_rate,
    ref_sib_contamination = comp$ref_sib_contamination,
    ref_sib_log_probability = NULL
  )
  list(model = model, cache = cache)
}

.partial_change_sire <- function(parent_entries, family_id) {
  changed <- parent_entries
  entry <- changed[[family_id]]
  sire <- entry$sire_geno
  entry$sire_geno <- ifelse(is.na(sire), 0L, (sire + 1L) %% 3L)
  storage.mode(entry$sire_geno) <- "integer"
  changed[[family_id]] <- entry
  changed
}

.partial_ref_sibs_of <- function(comp, family_id) {
  comp$ref_sibs$individual_id[comp$ref_sibs$family_id == family_id]
}

# ----------------------------------------------------------------------------
# Rows 13, 14, 23: the score matrices, the model and the cache after every
# kind of trigger
# ----------------------------------------------------------------------------

test_that("a partial build is bitwise the full build on every trigger", {
  sim <- .partial_fixture(n_families = 6L, n_snps = 60L, seed = 20201L)
  comp <- .partial_components(sim)
  state <- new.env(parent = emptyenv())
  static_cache <- .static_cache_new()
  family <- comp$family_ids
  score_fields <- c(
    "log_bf_matrix", "effective_marker_count", "peer_count", "parent_count"
  )

  check <- function(comp_now, responsibility, label,
                    mode, affected = NULL) {
    reference <- .partial_scores(comp_now, responsibility, state = NULL)
    observed <- .partial_scores(
      comp_now, responsibility,
      state = state, static_cache = static_cache
    )
    .partial_expect_fields(observed, reference, score_fields, label)
    testthat::expect_identical(state$last_mode, mode, info = label)
    if (!is.null(affected)) {
      testthat::expect_setequal(state$last_affected, affected)
    }
    full <- .partial_reference(comp_now, responsibility)
    .partial_expect_fields(
      state$previous$model, full$model, names(full$model),
      paste(label, "| model")
    )
    .partial_expect_fields(
      state$previous$cache, full$cache, names(full$cache),
      paste(label, "| cache")
    )
    invisible(observed)
  }

  r0 <- .partial_responsibility(comp)
  # The first build has no previous state to compare against, so it records no
  # affected families even though every family was built.
  check(comp, r0, "first build", "full", character(0))

  # No input moved: every score column and every retained row stays.
  check(comp, r0, "unchanged", "none", character(0))

  # One family's weights move to zero.
  r1 <- r0
  r1[.partial_ref_sibs_of(comp, family[[2L]])] <- 0
  check(comp, r1, "one family zeroed", "partial", family[[2L]])

  check(comp, r1, "zeroed and unchanged", "none", character(0))

  # The same family comes back from zero.
  check(comp, r0, "one family restored", "partial", family[[2L]])

  # Five of six families move: still a partial build.
  r2 <- r0
  for (index in seq_len(5L)) {
    r2[.partial_ref_sibs_of(comp, family[[index]])] <- 0.4
  }
  check(comp, r2, "five families", "partial", family[seq_len(5L)])

  # Every family moves: the full path is the cheaper and is taken.
  r3 <- .partial_responsibility(comp, 0.7)
  check(comp, r3, "every family", "full", family)

  # Rule two: one family's parent genotypes move.
  comp_parent <- comp
  comp_parent$parent_entries <- .partial_change_sire(
    comp$parent_entries, family[[3L]]
  )
  check(comp_parent, r3, "parent genotype", "partial", family[[3L]])

  # Rule three is a safety net: it rebuilds a family whose recomputed counts or
  # evidence no longer match what the previous build recorded, even when no
  # weight and no parent field moved. Drive it through the recorded count
  # directly, because every real input that changes the count also changes a
  # parent genotype and is caught by rule two first.
  previous_count <- state$previous$cache$parent_count[
    match(family[[4L]], family)
  ]
  state$previous$cache$parent_count[
    match(family[[4L]], family)
  ] <- previous_count + 99L
  check(comp_parent, r3, "recorded count drift", "partial", family[[4L]])
  testthat::expect_identical(
    state$previous$cache$parent_count[match(family[[4L]], family)],
    previous_count
  )

  # Removing the genotype drops the evidence count from two to one. Removing
  # only the ID afterwards leaves both the model and the count unchanged: the
  # ID remains provenance, not genetic evidence.
  comp_no_geno <- comp_parent
  comp_no_geno$parent_entries[[family[[4L]]]]$sire_geno <- NULL
  check(comp_no_geno, r3, "sire genotype removed", "partial", family[[4L]])
  comp_no_id <- comp_no_geno
  comp_no_id$parent_entries[[family[[4L]]]]$sire_id <- NA_character_
  check(comp_no_id, r3, "parent ID removed", "none", character(0))

  # A responsibility move entirely below the weight floor: the responsibility
  # vector changes, the effective weight does not, so no family is affected.
  r4 <- r3
  floored <- .partial_ref_sibs_of(comp_no_id, family[[5L]])[[1L]]
  r4[[floored]] <- 1e-20
  check(comp_no_id, r4, "weight floored", "partial", family[[5L]])
  r5 <- r4
  r5[[floored]] <- 2e-20
  check(comp_no_id, r5, "below the floor", "none", character(0))

  # A frozen input moves: the full path is taken and the new values are right.
  comp_af <- comp_no_id
  movable <- which(comp_af$population_af > 0.01 & comp_af$population_af < 0.99)[[1L]]
  comp_af$population_af[[movable]] <-
    comp_af$population_af[[movable]] + 1e-12
  check(comp_af, r5, "population_af moved", "full", NULL)

  sim_axis <- .partial_fixture(n_families = 6L, n_snps = 60L, seed = 20201L)
  comp_axis <- .partial_components(sim_axis)
  colnames(comp_axis$genotype)[[1L]] <- "renamed_marker"
  check(comp_axis, r5, "marker axis moved", "full", NULL)

  # The family order is part of the domain.
  comp_order <- .partial_components(sim_axis, family_axis = rev(comp$family_ids))
  check(comp_order, r5, "family order moved", "full", NULL)

  # The reference-sibling roster is part of the domain; one reference sibling fewer is a full build.
  comp_drop <- .partial_components(sim_axis, ref_sibs = sim_axis$ref_sibs[-1L, ])
  r_drop <- r5[comp_drop$ref_sibs$individual_id]
  check(comp_drop, r_drop, "reference-sibling roster moved", "full", NULL)
})

# ----------------------------------------------------------------------------
# P1 (review of PR #70): a malformed retained field is never reused
# ----------------------------------------------------------------------------

# Each fault changes one retained field that the reuse path could read without
# another look. None of them touches an input, so every fault must close the
# partial path, rebuild in full, and still return the reference scores.
.partial_faults <- list(
  score_family_axis = function(previous) {
    colnames(previous$log_bf_matrix) <- rev(colnames(previous$log_bf_matrix))
    previous
  },
  score_ref_sib_axis = function(previous) {
    rownames(previous$log_bf_matrix) <- rev(rownames(previous$log_bf_matrix))
    previous
  },
  score_effective_type = function(previous) {
    storage.mode(previous$effective_marker_count) <- "double"
    previous
  },
  model_half_sib_shape = function(previous) {
    previous$model$paternal_half_sib_obs <- array(0, c(1L, 1L, 3L))
    previous
  },
  model_informative_axis = function(previous) {
    colnames(previous$model$informative) <-
      rev(colnames(previous$model$informative))
    previous
  },
  model_state_axes = function(previous) {
    axis <- dimnames(previous$model$family_log_state)[[1L]]
    dimnames(previous$model$family_log_state)[[1L]] <- rev(axis)
    previous
  },
  model_background_axis = function(previous) {
    rownames(previous$model$background_obs) <-
      rev(rownames(previous$model$background_obs))
    previous
  },
  model_record_log_bf = function(previous) {
    previous$model$record_log_bf <- NULL
    previous
  },
  cache_ref_sib_table_shape = function(previous) {
    previous$cache$ref_sib_log_probability <- array(0, c(1L, 1L))
    previous
  },
  cache_parent_evidence_axis = function(previous) {
    rownames(previous$cache$parent_evidence) <-
      rev(rownames(previous$cache$parent_evidence))
    previous
  },
  cache_evidence_count_axis = function(previous) {
    rownames(previous$cache$ref_sib_evidence_count) <-
      rev(rownames(previous$cache$ref_sib_evidence_count))
    previous
  },
  cache_parent_count_type = function(previous) {
    storage.mode(previous$cache$parent_count) <- "double"
    previous
  },
  cache_emission_type = function(previous) {
    storage.mode(previous$cache$emission) <- "integer"
    previous
  },
  cache_transmission_type = function(previous) {
    storage.mode(previous$cache$transmission) <- "integer"
    previous
  }
)

test_that("a malformed retained field forces a full rebuild, never a silent reuse", {
  sim <- .partial_fixture(n_families = 4L, n_snps = 40L, seed = 401L)
  comp <- .partial_components(sim)
  responsibility <- .partial_responsibility(comp)
  reference <- .partial_scores(comp, responsibility)
  fields <- c(
    "log_bf_matrix", "effective_marker_count", "peer_count", "parent_count"
  )

  # Negative control: the same fixture, untouched, does reuse the previous
  # build. Without this line a broken fixture could pass every fault case by
  # rebuilding in full anyway.
  control <- new.env(parent = emptyenv())
  .partial_scores(comp, responsibility, state = control)
  reused <- .partial_scores(comp, responsibility, state = control)
  expect_identical(control$last_mode, "none")
  .partial_expect_fields(reused, reference, fields, "control")

  for (name in names(.partial_faults)) {
    state <- new.env(parent = emptyenv())
    .partial_scores(comp, responsibility, state = state)
    expect_identical(state$last_mode, "full", info = name)

    previous <- .partial_faults[[name]](state$previous)
    state$previous <- previous
    expect_false(
      .check_state_ok(
        previous, comp$ref_sibs$individual_id, comp$family_ids,
        colnames(comp$genotype)
      ),
      info = name
    )
    scores <- .partial_scores(comp, responsibility, state = state)
    expect_identical(state$last_mode, "full", info = name)
    .partial_expect_fields(scores, reference, fields, name)
  }
})

# ----------------------------------------------------------------------------
# Row 24: a family returning from unsupported to supported is rescored
# ----------------------------------------------------------------------------

test_that("support returning from TRUE to FALSE is rescored, never unmasked", {
  sim <- .partial_fixture(n_families = 4L, n_snps = 60L, seed = 301L)
  family <- sort(unique(sim$ref_sibs$family_id))[[3L]]
  # A family with no parent record and one reference sibling: the only evidence is that
  # reference sibling, so zeroing it flips `unsupported` to TRUE.
  parents <- sim$parents[sim$parents$family_id != family, , drop = FALSE]
  comp <- .partial_components(sim, parents = parents)
  one_ref_sib <- .partial_ref_sibs_of(comp, family)[[1L]]
  other <- setdiff(.partial_ref_sibs_of(comp, family), one_ref_sib)
  state <- new.env(parent = emptyenv())
  static_cache <- .static_cache_new()
  score_fields <- c(
    "log_bf_matrix", "effective_marker_count", "peer_count", "parent_count"
  )

  check <- function(responsibility, label, mode) {
    reference <- .partial_scores(comp, responsibility, state = NULL)
    observed <- .partial_scores(
      comp, responsibility,
      state = state, static_cache = static_cache
    )
    .partial_expect_fields(observed, reference, score_fields, label)
    testthat::expect_identical(state$last_mode, mode, info = label)
    full <- .partial_reference(comp, responsibility)
    .partial_expect_fields(
      state$previous$model, full$model, names(full$model),
      paste(label, "| model")
    )
    .partial_expect_fields(
      state$previous$cache, full$cache, names(full$cache),
      paste(label, "| cache")
    )
    invisible(observed)
  }

  r <- .partial_responsibility(comp)
  if (length(other) > 0L) {
    r[other] <- 0
  }
  check(r, "one positive reference sibling", "full")

  # Positive -> zero: the whole column is masked NA after scoring.
  r_zero <- r
  r_zero[one_ref_sib] <- 0
  check(r_zero, "zeroed to unsupported", "partial")
  previous <- state$previous$log_bf_matrix
  expect_true(all(is.na(previous[, family])))
  expect_identical(
    state$previous$cache$positive_ref_sib_count[
      match(family, comp$family_ids)
    ],
    0L
  )

  # Zero -> positive: the old NA cannot be opened; the cell is rescored. The
  # reference sibling's own leave-one-out cell is legitimately still NA (after removing
  # its own evidence nothing is left), so the check is that other cells scored.
  r_back <- r
  check(r_back, "support restored", "partial")
  restored <- state$previous$log_bf_matrix
  expect_true(any(!is.na(restored[, family])))
  expect_identical(
    state$previous$cache$positive_ref_sib_count[
      match(family, comp$family_ids)
    ],
    1L
  )
})

# ----------------------------------------------------------------------------
# Rows 13, 14: the whole ref_check object, with and without partial rebuilds
# ----------------------------------------------------------------------------

.partial_check_run <- function(sim, force_full = FALSE, ...) {
  original <- .ref_sib_loo_scores
  if (force_full) {
    testthat::local_mocked_bindings(
      .ref_sib_loo_scores = function(...) {
        arguments <- list(...)
        arguments$state <- NULL
        do.call(original, arguments)
      },
      .package = test_pkg_name() # nolint: object_usage_linter. # helper fn
    )
  }
  suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs, ...
  ))
}

.partial_without_run_record <- function(x) {
  x$params$n_cores <- NULL
  x$params$n_cores_requested <- NULL
  x
}

test_that("the whole ref_check object is bitwise identical on every run shape", {
  settled <- .partial_fixture(
    n_families = 6L, n_snps = 120L, n_ref_sibs_per_family = 4L, seed = 1L
  )
  no_ref_sib <- .partial_fixture(
    n_families = 5L, n_snps = 100L, n_ref_sibs_per_family = 3L, seed = 11L
  )
  dropped_family <- sort(unique(no_ref_sib$ref_sibs$family_id))[[2L]]
  no_ref_sib$ref_sibs <- no_ref_sib$ref_sibs[
    no_ref_sib$ref_sibs$family_id != dropped_family, , drop = FALSE
  ]
  damping <- .partial_fixture(
    n_families = 4L, n_snps = 50L, n_ref_sibs_per_family = 2L,
    ref_sib_mislabel_rate = 0.4, seed = 6L
  )
  second_pass <- .partial_fixture(
    n_families = 4L, n_snps = 400L, n_ref_sibs_per_family = 3L,
    parent_error_rate = 0.5, seed = 17L
  )

  cases <- list(
    settled = list(sim = settled, args = list()),
    non_converged = list(
      sim = settled, args = list(max_iter = 1L, tol = 0)
    ),
    no_ref_sib_family = list(sim = no_ref_sib, args = list()),
    damping = list(sim = damping, args = list()),
    second_pass = list(sim = second_pass, args = list())
  )
  for (name in names(cases)) {
    case <- cases[[name]]
    with_partial <- do.call(
      .partial_check_run, c(list(sim = case$sim), case$args)
    )
    without_partial <- do.call(
      .partial_check_run,
      c(list(sim = case$sim, force_full = TRUE), case$args)
    )
    .partial_expect(with_partial, without_partial, name)
  }

  # The shapes the cases claim to cover are really in the runs.
  expect_false(
    .partial_check_run(settled, max_iter = 1L, tol = 0)$convergence$converged
  )
  expect_true(
    .partial_check_run(damping)$convergence$adaptive_damping_used
  )
  second <- .partial_check_run(second_pass)
  expect_true(any(second$parents$status %in% c(
    "POSSIBLE_ERROR", "RELATIONSHIP_CONFLICT", "CONTRADICTED",
    "AMBIGUOUS", "INSUFFICIENT_INFORMATION"
  )))
})

# ----------------------------------------------------------------------------
# Row 18: lane counts
# ----------------------------------------------------------------------------

test_that("partial rebuilds are bitwise identical at every lane count", {
  sim <- .partial_fixture(
    n_families = 6L, n_snps = 100L, n_ref_sibs_per_family = 4L, seed = 5L
  )
  lanes <- unique(c(1L, test_lanes(c(2L, 3L, 5L))))
  runs <- lapply(lanes, function(n_cores) {
    list(
      candidate = .partial_check_run(sim, n_cores = n_cores),
      reference = .partial_check_run(sim, force_full = TRUE, n_cores = n_cores)
    )
  })
  for (index in seq_along(lanes)) {
    .partial_expect(
      .partial_without_run_record(runs[[index]]$candidate),
      .partial_without_run_record(runs[[index]]$reference),
      paste("lanes", lanes[[index]], "candidate vs full")
    )
  }
  for (index in seq_along(lanes)[-1L]) {
    .partial_expect(
      .partial_without_run_record(runs[[index]]$candidate),
      .partial_without_run_record(runs[[1L]]$candidate),
      paste("lanes", lanes[[index]], "vs lanes", lanes[[1L]])
    )
  }
})

# ----------------------------------------------------------------------------
# Row 26: each fixed backend on its own
# ----------------------------------------------------------------------------

.partial_backend_contract <- function(choice) {
  sim <- .partial_fixture(
    n_families = 5L, n_snps = 150L, n_ref_sibs_per_family = 3L, seed = 701L
  )
  withr::with_options(list(sibswift.score_backend = choice), {
    candidate <- .partial_check_run(sim)
    reference <- .partial_check_run(sim, force_full = TRUE)
    testthat::expect_true(.partial_strict(candidate, reference))
  })
}

test_that("partial rebuilds hold on the pure-R scoring path", {
  .partial_backend_contract("R")
})

test_that("partial rebuilds hold on the compiled scoring path", {
  testthat::skip_if_not(
    is.loaded("score_tests_block_cpp", PACKAGE = test_pkg_name()),
    "compiled scoring kernel is not available"
  )
  .partial_backend_contract("cpp")
})
