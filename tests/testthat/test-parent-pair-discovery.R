testthat::skip_on_cran()
.parent_pair_fixture <- function(n_markers = 160L, seed = 20261106L) {
  set.seed(seed)
  parent_ids <- c("S1", "S2", "D1", "D2")
  parents <- matrix(
    sample(0:2, length(parent_ids) * n_markers, replace = TRUE),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, paste0("M", seq_len(n_markers)))
  )
  transmit <- function(parent) {
    apply(parent, 2L, function(g) {
      if (g == 0L) {
        0L
      } else if (g == 2L) {
        1L
      } else {
        sample(c(0L, 1L), 1L)
      }
    })
  }
  offspring <- transmit(parents["S1", , drop = FALSE]) +
    transmit(parents["D2", , drop = FALSE])
  offspring <- matrix(
    offspring,
    nrow = 1L,
    dimnames = list("O1", colnames(parents))
  )
  genotype <- rbind(parents, offspring)
  storage.mode(genotype) <- "numeric"
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = parent_ids,
      role = c("SIRE", "SIRE", "DAM", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    candidates = candidates,
    population_af = rep(0.5, n_markers)
  )
}

.parent_pair_call <- function(fixture, test_ids = "O1", ...) {
  discover_parent_pairs( # nolint: object_usage_linter.
    genotype = fixture$genotype,
    candidate_parents = fixture$candidates,
    test_ids = test_ids,
    population_af = fixture$population_af,
    error_rate = 0.01,
    min_effective_markers = 10L,
    ...
  )
}

# nolint start: object_usage_linter.
.parent_pair_block_budget <- function(n_test, n_marker, n_candidates, backend,
                                      top_k = 5L) {
  state_bytes <- .cross_state_peak_bytes(
    n_test,
    top_k,
    n_candidates
  )
  fixed <- max(
    .cross_block_fixed_bytes(n_test, n_marker, backend),
    .cross_block_fixed_bytes(
      n_test,
      n_marker,
      backend,
      state_bytes = state_bytes
    )
  )
  per_column <- max(
    .cross_block_column_bytes(n_test, n_marker),
    .bounded_column_bytes(n_test, n_marker)
  )
  fixed + 2 * per_column
}
# nolint end: object_usage_linter.

test_that("zero-registration discovery returns a clean singleton candidate without a family ID", {
  fixture <- .parent_pair_fixture()
  result <- .parent_pair_call(fixture, top_k = 3L)

  expect_s3_class(result, "sibswift_parent_pair_discovery")
  expect_equal(result$discovery$individual_id, "O1")
  expect_equal(result$discovery$sire_id, "S1")
  expect_equal(result$discovery$dam_id, "D2")
  expect_equal(result$discovery$discovery_status, "CANDIDATE")
  expect_true(result$discovery$clean_new_mating_candidate)
  expect_equal(result$discovery$n_candidate_support, 1L)
  expect_false(result$discovery$cohort_supported)
  expect_equal(result$discovery$reject_reason, "new_mating_candidate;")
  expect_equal(result$discovery$search_status, "COMPLETE")
  expect_false(any(c("family_id", "assigned_family", "status") %in% names(result$discovery)))
  expect_false(any(result$discovery$discovery_status %in% c("ASSIGNED", "PAIR_ASSIGNED")))

  expect_named(result$topk, "O1")
  expect_equal(nrow(result$topk$O1), 3L)
  expect_equal(result$topk$O1$rank, 1:3)
  expect_equal(result$topk$O1$candidate_id[[1L]], result$discovery$candidate_id)
  expect_false("family_id" %in% names(result$topk$O1))
  expect_equal(nrow(result$candidates), 4L)
  expect_false("family_id" %in% names(result$candidates))
  expect_null(result$score_matrix)
  expect_equal(result$params$n_examined, 4L)
  expect_equal(result$params$search_status, "COMPLETE")
})

test_that("single-marker discovery keeps marker names and returns normally", {
  fixture <- .parent_pair_fixture(n_markers = 1L)

  crosses <- data.frame(
    proposed_family_id = "VIRTUAL:S1xD1",
    sire_id = "S1",
    dam_id = "D1",
    stringsAsFactors = FALSE
  )
  cross_parents <- .cross_parents(crosses, fixture$genotype)
  expect_identical(names(cross_parents[[1L]]$sire_geno), "M1")
  expect_identical(names(cross_parents[[1L]]$dam_geno), "M1")

  result <- discover_parent_pairs(
    genotype = fixture$genotype,
    candidate_parents = fixture$candidates,
    test_ids = "O1",
    population_af = fixture$population_af,
    error_rate = 0.01,
    min_effective_markers = 1L,
    top_k = 1L,
    backend = "R"
  )
  expect_s3_class(result, "sibswift_parent_pair_discovery")
  expect_equal(result$discovery$individual_id, "O1")
  expect_equal(nrow(result$candidates), 4L)
})

test_that("full and bounded layouts preserve every decision-bearing output", {
  fixture <- .parent_pair_fixture(n_markers = 80L)
  for (backend in c("R", "cpp")) {
    skip_if_not(
      backend != "cpp" || is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
      "Compiled candidate kernel is unavailable"
    )
    budget <- .parent_pair_block_budget(1L, 80L, 4L, backend, top_k = 1L)
    bounded <- .parent_pair_call(
      fixture,
      backend = backend,
      top_k = 1L,
      store_full_matrices = FALSE,
      cross_block_bytes = budget
    )
    full <- .parent_pair_call(
      fixture,
      backend = backend,
      top_k = 1L,
      store_full_matrices = TRUE,
      cross_block_bytes = budget
    )

    expect_identical(bounded$discovery, full$discovery)
    expect_identical(bounded$topk, full$topk)
    expect_identical(bounded$candidates, full$candidates)
    expect_identical(bounded$background_loglik, full$background_loglik)
    expect_gt(nrow(bounded$params$cross_blocks), 1L)
    expect_gt(nrow(full$params$cross_blocks), 1L)
    expect_equal(sum(bounded$params$cross_blocks$n_columns), 4L)
    expect_equal(sum(full$params$cross_blocks$n_columns), 4L)
    expect_equal(nrow(full$topk$O1), 1L)
    expect_null(bounded$score_matrix)
    expect_equal(dim(full$score_matrix), c(1L, 4L))
    expect_equal(dim(full$conflict_matrix), c(1L, 4L))
    expect_equal(dim(full$effective_marker_count), c(1L, 4L))

    ranked <- .rank_family_indices(
      full$score_matrix[1L, ],
      colnames(full$score_matrix)
    )
    expected_gap <- unname(
      full$score_matrix[1L, ranked[[1L]]] -
        full$score_matrix[1L, ranked[[2L]]]
    )
    expect_equal(full$discovery$pair_gap_log_bf, expected_gap)
    expect_equal(
      full$topk$O1$candidate_id,
      colnames(full$score_matrix)[ranked[[1L]]]
    )
  }
})

test_that("R and compiled backends agree on discovery and top-k", {
  skip_if_not(
    is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
    "Compiled candidate kernel is unavailable"
  )
  fixture <- .parent_pair_fixture(n_markers = 80L)
  reference <- .parent_pair_call(fixture, backend = "R")
  compiled <- .parent_pair_call(fixture, backend = "cpp")

  expect_equal(reference$discovery, compiled$discovery, tolerance = 1e-10)
  expect_equal(reference$topk, compiled$topk, tolerance = 1e-10)
  expect_equal(reference$candidates, compiled$candidates, tolerance = 1e-10)
  expect_equal(reference$background_loglik, compiled$background_loglik, tolerance = 1e-10)
  expect_equal(reference$params$backend_used, "R")
  expect_equal(compiled$params$backend_used, "cpp")
})

test_that("serial and actual multi-block parallel scans return identical decisions", {
  testthat::skip_on_cran()
  fixture <- .parent_pair_fixture(n_markers = 60L)
  fixture$genotype <- rbind(fixture$genotype, O2 = fixture$genotype["O1", ])
  budget <- .parent_pair_block_budget(2L, 60L, 4L, "R", top_k = 1L)
  withr::local_options(sibswift.parallel_backend = "auto")
  for (store_full_matrices in c(FALSE, TRUE)) {
    serial <- .parent_pair_call(
      fixture,
      test_ids = c("O1", "O2"),
      backend = "R",
      n_cores = 1L,
      top_k = 1L,
      store_full_matrices = store_full_matrices,
      cross_block_bytes = budget
    )
    parallel <- .parent_pair_call(
      fixture,
      test_ids = c("O1", "O2"),
      backend = "R",
      n_cores = 2L,
      top_k = 1L,
      store_full_matrices = store_full_matrices,
      cross_block_bytes = budget
    )

    expect_equal(parallel$params$n_cores_requested, 2L)
    expect_gt(nrow(parallel$params$cross_blocks), 1L)
    skip_if(parallel$params$n_cores <= 1L, "Parallel workers are unavailable")
    expect_identical(serial$discovery, parallel$discovery)
    expect_identical(serial$topk, parallel$topk)
    expect_identical(serial$candidates, parallel$candidates)
    expect_identical(serial$background_loglik, parallel$background_loglik)
  }
})

test_that("multiplicity correction changes only the corrected pair gap and its decision", {
  fixture <- .parent_pair_fixture(n_markers = 80L)
  corrected <- .parent_pair_call(fixture, cross_multiplicity_correction = "log_n")
  uncorrected <- .parent_pair_call(fixture, cross_multiplicity_correction = "none")

  expect_equal(
    corrected$discovery$pair_gap_log_bf,
    uncorrected$discovery$pair_gap_log_bf
  )
  expect_equal(
    corrected$discovery$pair_gap_corrected_log_bf,
    uncorrected$discovery$pair_gap_corrected_log_bf - log(4L)
  )
  expect_equal(corrected$params$multiplicity_penalty_log_bf, log(4L))
  expect_equal(uncorrected$params$multiplicity_penalty_log_bf, 0)

  threshold <- uncorrected$discovery$pair_gap_log_bf - log(4L) / 2
  accepted <- .parent_pair_call(
    fixture,
    tau_gap_bf = threshold,
    cross_multiplicity_correction = "none"
  )
  rejected <- .parent_pair_call(
    fixture,
    tau_gap_bf = threshold,
    cross_multiplicity_correction = "log_n"
  )
  expect_equal(accepted$discovery$discovery_status, "CANDIDATE")
  expect_equal(rejected$discovery$discovery_status, "UNCERTAIN")
  expect_match(
    rejected$discovery$reject_reason,
    "parent_pair_gap_below_threshold;",
    fixed = TRUE
  )
  expect_equal(accepted$discovery$candidate_id, rejected$discovery$candidate_id)
  expect_equal(
    accepted$discovery$cross_vs_unknown_log_bf,
    rejected$discovery$cross_vs_unknown_log_bf
  )
  expect_equal(accepted$discovery$pair_gap_log_bf, rejected$discovery$pair_gap_log_bf)
})

test_that("high conflict remains visible and prevents a clean candidate", {
  sire_dam <- matrix(
    0,
    nrow = 4L,
    ncol = 100L,
    dimnames = list(c("S1", "S2", "D1", "D2"), paste0("M", 1:100))
  )
  sire_dam["S2", ] <- 2
  sire_dam["D2", ] <- 2
  offspring <- matrix(
    c(rep(0, 80), rep(2, 20)),
    nrow = 1L,
    dimnames = list("O1", colnames(sire_dam))
  )
  genotype <- rbind(sire_dam, offspring)
  storage.mode(genotype) <- "numeric"
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = rownames(sire_dam),
      role = c("SIRE", "SIRE", "DAM", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  result <- discover_parent_pairs(
    genotype,
    candidates,
    test_ids = "O1",
    population_af = rep(0.5, 100L),
    error_rate = 0.05,
    min_effective_markers = 10L
  )

  expect_equal(result$discovery$sire_id, "S1")
  expect_equal(result$discovery$dam_id, "D1")
  expect_equal(result$discovery$discovery_status, "UNCERTAIN")
  expect_false(result$discovery$clean_new_mating_candidate)
  expect_gt(result$discovery$conflict_rate, 0.1)
  expect_match(result$discovery$reject_reason, "conflict_too_high;", fixed = TRUE)
})

test_that("an all-missing test row returns uncertainty rather than a fabricated pair", {
  fixture <- .parent_pair_fixture(n_markers = 40L)
  fixture$genotype["O1", ] <- NA_real_
  result <- .parent_pair_call(fixture)

  expect_equal(result$discovery$individual_id, "O1")
  expect_true(is.na(result$discovery$candidate_id))
  expect_true(is.na(result$discovery$sire_id))
  expect_true(is.na(result$discovery$dam_id))
  expect_equal(result$discovery$discovery_status, "UNCERTAIN")
  expect_false(result$discovery$clean_new_mating_candidate)
  expect_equal(nrow(result$topk$O1), 0L)
  expect_equal(result$discovery$search_status, "COMPLETE")
})

test_that("assign_families keeps its zero-registration error", {
  fixture <- .parent_pair_fixture(n_markers = 20L)
  expect_error(
    assign_families(fixture$genotype, parents = NULL, ref_sibs = NULL,
    candidate_parents = fixture$candidates, test_ids = "O1", population_af = fixture$
      population_af, control = list(min_effective_markers = 2L)),
    "At least one parent family or reference-sibling family is required",
    fixed = TRUE
  )
})

test_that("top_k one still retains second-place evidence for the pair gap", {
  fixture <- .parent_pair_fixture()
  result <- .parent_pair_call(fixture, top_k = 1L)

  expect_equal(nrow(result$topk$O1), 1L)
  expect_true(is.finite(result$discovery$pair_gap_log_bf))
  expect_true(is.finite(result$discovery$pair_gap_corrected_log_bf))
  expect_equal(result$discovery$discovery_status, "CANDIDATE")
})

test_that("mixed observed and all-missing tests agree across layouts", {
  fixture <- .parent_pair_fixture(n_markers = 60L)
  fixture$genotype <- rbind(fixture$genotype, O2 = NA_real_)
  call <- function(store_full_matrices) {
    discover_parent_pairs(
      fixture$genotype,
      fixture$candidates,
      test_ids = c("O1", "O2"),
      population_af = fixture$population_af,
      error_rate = 0.01,
      min_effective_markers = 10L,
      store_full_matrices = store_full_matrices
    )
  }
  bounded <- call(FALSE)
  full <- call(TRUE)

  expect_identical(bounded$discovery, full$discovery)
  expect_identical(bounded$topk, full$topk)
  expect_identical(bounded$candidates, full$candidates)
  expect_equal(bounded$discovery$individual_id, c("O1", "O2"))
  expect_equal(bounded$discovery$discovery_status, c("CANDIDATE", "UNCERTAIN"))
  expect_true(is.na(bounded$discovery$candidate_id[[2L]]))
  expect_equal(nrow(bounded$topk$O2), 0L)
})

test_that("identical parental genotypes produce a stable tie and uncertainty across blocks", {
  fixture <- .parent_pair_fixture(n_markers = 40L)
  fixture$genotype["S2", ] <- fixture$genotype["S1", ]
  fixture$genotype["D2", ] <- fixture$genotype["D1", ]
  attr(fixture$candidates, "geno") <- fixture$genotype[
    fixture$candidates$parent_id,
    ,
    drop = FALSE
  ]
  for (backend in c("R", "cpp")) {
    skip_if_not(
      backend != "cpp" || is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
      "Compiled candidate kernel is unavailable"
    )
    budget <- .parent_pair_block_budget(1L, 40L, 4L, backend)
    result <- .parent_pair_call(
      fixture,
      backend = backend,
      cross_block_bytes = budget
    )

    expect_gt(nrow(result$params$cross_blocks), 1L)
    expect_equal(result$discovery$sire_id, "S1")
    expect_equal(result$discovery$dam_id, "D1")
    expect_equal(result$discovery$pair_gap_log_bf, 0)
    expect_equal(result$discovery$discovery_status, "UNCERTAIN")
    expect_match(result$discovery$reject_reason, "insufficient_gap;", fixed = TRUE)
  }
})

test_that("a single candidate has no second-place competitor", {
  fixture <- .parent_pair_fixture()
  keep <- fixture$candidates$parent_id %in% c("S1", "D2")
  fixture$candidates <- fixture$candidates[keep, , drop = FALSE]
  attr(fixture$candidates, "geno") <- attr(fixture$candidates, "geno")[keep, , drop = FALSE]
  result <- .parent_pair_call(fixture)

  expect_equal(result$params$n_examined, 1L)
  expect_equal(nrow(result$topk$O1), 1L)
  expect_equal(result$discovery$pair_gap_log_bf, Inf)
  expect_equal(result$discovery$pair_gap_corrected_log_bf, Inf)
  expect_equal(result$discovery$discovery_status, "CANDIDATE")
})

test_that("sparse parental coverage cannot produce a clean pair", {
  fixture <- .parent_pair_fixture()
  fixture$genotype["D2", -1L] <- NA_real_
  attr(fixture$candidates, "geno") <- fixture$genotype[
    fixture$candidates$parent_id,
    ,
    drop = FALSE
  ]
  result <- .parent_pair_call(fixture)

  expect_equal(sum(!is.na(fixture$genotype["D2", ])), 1L)
  # The true pair can still lead the ranking, but one observed call cannot
  # distinguish the parent from a first-degree relative of that parent.
  expect_equal(result$discovery$sire_id, "S1")
  expect_equal(result$discovery$dam_id, "D2")
  expect_equal(result$discovery$top_alternative_relationship, "DAM_RELATIVE_PO_FS")
  expect_lt(result$discovery$relation_gap_log_bf, log(10))
  expect_equal(result$discovery$discovery_status, "UNCERTAIN")
  expect_false(result$discovery$clean_new_mating_candidate)
  expect_false(any(result$discovery$discovery_status %in% c("CONFIRMED", "PAIR_ASSIGNED")))
})

test_that("an off-roster true sire cannot produce a confirmation claim", {
  fixture <- .parent_pair_fixture()
  set.seed(99L)
  off_roster <- matrix(
    sample(0:2, ncol(fixture$genotype), replace = TRUE),
    nrow = 1L,
    dimnames = list("S_OFF", colnames(fixture$genotype))
  )
  fixture$genotype <- rbind(fixture$genotype, off_roster)
  transmit <- function(geno) {
    vapply(geno, function(g) {
      if (g == 0L) {
        0L
      } else if (g == 2L) {
        1L
      } else {
        sample(c(0L, 1L), 1L)
      }
    }, integer(1))
  }
  fixture$genotype["O1", ] <- transmit(off_roster[1L, ]) +
    transmit(fixture$genotype["D2", ])
  result <- .parent_pair_call(fixture)

  expect_false("S_OFF" %in% result$candidates$sire_id)
  expect_equal(result$discovery$discovery_status, "UNCERTAIN")
  expect_false(any(result$discovery$discovery_status %in% c("CONFIRMED", "PAIR_ASSIGNED")))
})

test_that("an off-roster true sire's close relative is not a clean candidate", {
  fixture <- .parent_pair_fixture(n_markers = 2000L)
  set.seed(114L)
  relative <- fixture$genotype["S1", ]
  change <- sample.int(length(relative), round(0.15 * length(relative)))
  relative[change] <- sample(0:2, length(change), replace = TRUE)
  fixture$genotype <- rbind(fixture$genotype, S1_REL = relative)

  keep <- fixture$candidates$parent_id != "S1"
  roles <- data.frame(
    sample_id = c(fixture$candidates$parent_id[keep], "S1_REL"),
    role = c(fixture$candidates$role[keep], "SIRE"),
    stringsAsFactors = FALSE
  )
  fixture$candidates <- .build_candidate_parents(
    role_table = roles,
    genotype = fixture$genotype
  )

  result <- .parent_pair_call(fixture)

  expect_false("S1" %in% result$candidates$sire_id)
  expect_false(result$discovery$clean_new_mating_candidate)
  expect_identical(result$discovery$discovery_status, "UNCERTAIN")
  expect_match(
    result$discovery$reject_reason,
    "relative_parent_like|conflict_too_high|no_parent_pair_passes_absolute_gates"
  )
})

test_that("a sparse close relative must not bypass the relationship gate", {
  fixture <- .parent_pair_fixture(n_markers = 2000L)
  set.seed(115L)
  relative <- rep(NA_real_, ncol(fixture$genotype))
  calls <- seq_len(9L)
  relative[calls] <- fixture$genotype["D2", calls]
  relative[calls[1:2]] <- sample(0:2, 2L, replace = TRUE)
  fixture$genotype <- rbind(fixture$genotype, D2_REL = relative)

  keep <- fixture$candidates$parent_id != "D2"
  roles <- data.frame(
    sample_id = c(fixture$candidates$parent_id[keep], "D2_REL"),
    role = c(fixture$candidates$role[keep], "DAM"),
    stringsAsFactors = FALSE
  )
  fixture$candidates <- .build_candidate_parents(
    role_table = roles,
    genotype = fixture$genotype
  )

  for (store_full_matrices in c(FALSE, TRUE)) {
    result <- .parent_pair_call(
      fixture,
      store_full_matrices = store_full_matrices
    )

    expect_false("D2" %in% result$candidates$dam_id)
    expect_false(result$discovery$clean_new_mating_candidate)
    expect_identical(result$discovery$discovery_status, "UNCERTAIN")
  }
})

test_that("a two-call close relative must not bypass the relationship gate", {
  fixture <- .parent_pair_fixture(n_markers = 2000L)
  set.seed(116L)
  relative <- rep(NA_real_, ncol(fixture$genotype))
  calls <- seq_len(2L)
  relative[calls] <- fixture$genotype["D2", calls]
  relative[calls[[1L]]] <- (relative[calls[[1L]]] + 1L) %% 3L
  fixture$genotype <- rbind(fixture$genotype, D2_REL = relative)

  keep <- fixture$candidates$parent_id != "D2"
  roles <- data.frame(
    sample_id = c(fixture$candidates$parent_id[keep], "D2_REL"),
    role = c(fixture$candidates$role[keep], "DAM"),
    stringsAsFactors = FALSE
  )
  fixture$candidates <- .build_candidate_parents(
    role_table = roles,
    genotype = fixture$genotype
  )

  for (store_full_matrices in c(FALSE, TRUE)) {
    result <- .parent_pair_call(
      fixture,
      store_full_matrices = store_full_matrices
    )

    expect_false("D2" %in% result$candidates$dam_id)
    expect_false(result$discovery$clean_new_mating_candidate)
    expect_identical(result$discovery$discovery_status, "UNCERTAIN")
    expect_lt(result$discovery$relation_gap_log_bf, log(10))
  }
})

test_that("conflict calibration ignores markers that cannot contribute", {
  n_markers <- 2000L
  observed <- seq_len(200L)
  error_observed <- rep(0.02, n_markers)
  error_unobserved <- error_observed
  error_unobserved[-observed] <- 0.9

  expect_same_discovery <- function(mask) {
    fixture <- .parent_pair_fixture(n_markers = n_markers)
    fixture$genotype <- mask(fixture$genotype)
    attr(fixture$candidates, "geno") <- fixture$genotype[
      fixture$candidates$parent_id,
      ,
      drop = FALSE
    ]
    fits <- lapply(
      list(error_observed, error_unobserved),
      function(error_rate) {
        discover_parent_pairs(
          genotype = fixture$genotype,
          candidate_parents = fixture$candidates,
          test_ids = "O1",
          population_af = fixture$population_af,
          error_rate = error_rate,
          min_effective_markers = 10L
        )
      }
    )

    expect_equal(
      fits[[1L]]$params$max_conflict,
      fits[[2L]]$params$max_conflict
    )
    expect_equal(fits[[1L]]$discovery, fits[[2L]]$discovery)
  }

  # The excluded markers are unobserved in every row.
  expect_same_discovery(function(genotype) {
    genotype[, -observed] <- NA_real_
    genotype
  })
  # The excluded markers are observed in the candidate parents but not in the
  # test individual, so they still contribute to no conflict statistic.
  expect_same_discovery(function(genotype) {
    genotype["O1", -observed] <- NA_real_
    genotype
  })
})

test_that("error_rate zero announces boundary diagnostics", {
  fixture <- .parent_pair_fixture()
  expect_warning(
    discover_parent_pairs(
      genotype = fixture$genotype,
      candidate_parents = fixture$candidates,
      test_ids = "O1",
      population_af = fixture$population_af,
      error_rate = 0,
      min_effective_markers = 10L
    ),
    "error_rate = 0"
  )
})
