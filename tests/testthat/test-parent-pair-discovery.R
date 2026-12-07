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
  args <- list(...)
  do.call(
    discover_parent_pairs, # nolint: object_usage_linter.
    c(
      list(
        genotype = fixture$genotype,
        candidate_parents = fixture$candidates,
        test_ids = test_ids,
        population_af = fixture$population_af,
        error_rate = 0.01,
        min_effective_markers = 10L
      ),
      args
    )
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
  expect_null(result$params$max_conflict)
  expect_identical(result$params$conflict_calibration$method, "marker_error_tail")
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

test_that("conflict is diagnostic by default and a strict ceiling remains optional", {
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
  disabled <- discover_parent_pairs(
    genotype,
    candidates,
    test_ids = "O1",
    population_af = rep(0.5, 100L),
    error_rate = 0.05,
    min_effective_markers = 10L
  )

  expect_equal(disabled$discovery$sire_id, "S1")
  expect_equal(disabled$discovery$dam_id, "D1")
  expect_equal(disabled$discovery$discovery_status, "CANDIDATE")
  expect_true(disabled$discovery$conflict_flag)
  expect_false(disabled$discovery$clean_new_mating_candidate)
  expect_gt(disabled$discovery$conflict_rate, 0.1)
  expect_false(grepl("conflict_too_high", disabled$discovery$reject_reason, fixed = TRUE))
  expect_null(disabled$params$max_conflict)
  expect_identical(disabled$params$conflict_calibration$method, "marker_error_tail")

  strict <- discover_parent_pairs(
    genotype,
    candidates,
    test_ids = "O1",
    population_af = rep(0.5, 100L),
    error_rate = 0.05,
    max_conflict = 0.1,
    min_effective_markers = 10L
  )
  expect_equal(strict$discovery$discovery_status, "UNCERTAIN")
  expect_false(strict$discovery$clean_new_mating_candidate)
  expect_match(strict$discovery$reject_reason, "conflict_too_high;", fixed = TRUE)
})

test_that("leaving the fixed ceiling unset uses the default review for pairs and single parents", {
  fixture <- .parent_pair_fixture()
  for (role in c("pair", "dam")) {
    implicit <- suppressMessages(.parent_pair_call(fixture, parent_role = role))
    explicit <- suppressMessages(.parent_pair_call(fixture, parent_role = role, max_conflict = NULL))
    expect_identical(explicit, implicit)
    expect_identical(explicit$params$conflict_action, "flag")
    expect_identical(explicit$params$conflict_calibration$method, "marker_error_tail")
  }
  for (mode in c("auto", "legacy_0.8")) {
    expect_error(.parent_pair_call(fixture, max_conflict = mode), "max_conflict")
  }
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

test_that("a near-duplicate of an off-roster sire is diagnostic by default and rejected under strict caps", {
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

  # The candidate remains visible for review and cannot contribute clean support.
  default_res <- .parent_pair_call(fixture)
  expect_false("S1" %in% default_res$candidates$sire_id)
  expect_null(default_res$params$max_conflict)
  expect_identical(default_res$params$conflict_calibration$method, "marker_error_tail")
  expect_identical(default_res$discovery$discovery_status, "CANDIDATE")
  expect_false(default_res$discovery$clean_new_mating_candidate)
  expect_identical(default_res$discovery$review_reason, "CONFLICT_EXCESS")
  expect_gt(default_res$discovery$conflict_rate, 0.03)
  expect_false(any(default_res$discovery$discovery_status %in% c("CONFIRMED", "PAIR_ASSIGNED")))

  for (policy in list(list(conflict_action = "reject"), list(max_conflict = 0.01))) {
    strict_res <- do.call(.parent_pair_call, c(list(fixture), policy))
    expect_false(strict_res$discovery$clean_new_mating_candidate)
    expect_identical(strict_res$discovery$discovery_status, "UNCERTAIN")
    expect_match(
      strict_res$discovery$reject_reason,
      "relative_parent_like|conflict_too_high|no_parent_pair_passes_absolute_gates"
    )
  }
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

    expect_identical(
      fits[[1L]]$params$conflict_calibration$method,
      "marker_error_tail"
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

# Single-parent discovery (design §4.6.8): the searched role's parents are the
# candidates and the other parent is drawn from the population frequencies.
.single_parent_transmit <- function(geno) {
  vapply(geno, function(g) {
    if (g == 0) {
      0L
    } else if (g == 2) {
      1L
    } else {
      sample(c(0L, 1L), 1L)
    }
  }, integer(1))
}

.single_parent_catalog <- function(genotype, ids, roles) {
  .build_candidate_parents(
    role_table = data.frame(
      sample_id = ids,
      role = roles,
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
}

test_that("dam-role discovery finds the true dam with the sire unsampled", {
  fixture <- .parent_pair_fixture(n_markers = 500L)
  expect_message(
    result <- .parent_pair_call(fixture, parent_role = "dam"),
    "2 candidate parents outside role DAM are not searched",
    fixed = TRUE
  )

  expect_identical(validate_result_object(result), result)
  discovery <- result$discovery
  expect_identical(discovery$candidate_id, "DAM:D2")
  expect_identical(discovery$dam_id, "D2")
  expect_identical(discovery$sire_id, NA_character_)
  expect_identical(discovery$discovery_status, "CANDIDATE")
  expect_true(discovery$clean_new_mating_candidate)
  expect_identical(discovery$reject_reason, "new_mating_candidate;")
  expect_equal(discovery$conflict_rate, 0)
  expect_gt(discovery$relation_gap_log_bf, log(10))
  expect_match(discovery$top_alternative_relationship, "^DAM_")
  expect_identical(result$candidates$candidate_id, c("DAM:D1", "DAM:D2"))
  expect_true(all(is.na(result$candidates$sire_id)))
  expect_identical(result$topk$O1$candidate_id[[1L]], "DAM:D2")

  params <- result$params
  expect_identical(params$parent_role, "dam")
  expect_identical(params$model, "single_parent_discovery_x_v1")
  expect_identical(params$n_examined, 2L)
  expect_identical(params$n_pool_sire, 0L)
  expect_identical(params$n_pool_dam, 2L)
  expect_equal(params$multiplicity_penalty_log_bf, log(2))
  expect_identical(
    params$conflict_calibration$method,
    "marker_error_tail"
  )
  expect_identical(params$conflict_calibration$duo_tail_probability, 0.01)
  expect_null(params$max_conflict)

  pair <- .parent_pair_call(fixture)
  expect_identical(pair$params$parent_role, "pair")
  expect_identical(pair$params$model, "parent_pair_discovery_x_v1")
  expect_identical(
    pair$params$conflict_calibration$method,
    "marker_error_tail"
  )
})

test_that("single-parent discovery flags conflict excess by default", {
  fixture <- .parent_pair_fixture(n_markers = 1500L)
  hom_idx <- which(fixture$genotype["D2", ] %in% c(0, 2))[seq_len(14L)]
  fixture$genotype["O1", hom_idx] <- 2 - fixture$genotype["D2", hom_idx]

  expect_message(
    default_res <- discover_parent_pairs(
      fixture$genotype,
      fixture$candidates,
      test_ids = "O1",
      population_af = fixture$population_af,
      error_rate = 0.002,
      parent_role = "dam",
      min_effective_markers = 10L
    ),
    "2 candidate parents outside role DAM are not searched",
    fixed = TRUE
  )
  expect_identical(default_res$discovery$discovery_status, "CANDIDATE")
  expect_false(default_res$discovery$clean_new_mating_candidate)
  expect_identical(default_res$discovery$review_reason, "CONFLICT_EXCESS")
  expect_gt(default_res$discovery$conflict_rate, 0.008)
  expect_null(default_res$params$max_conflict)
  expect_identical(default_res$params$conflict_calibration$method, "marker_error_tail")

  strict_res <- suppressMessages(discover_parent_pairs(
    fixture$genotype,
    fixture$candidates,
    test_ids = "O1",
    population_af = fixture$population_af,
    error_rate = 0.002,
    parent_role = "dam",
    conflict_action = "reject",
    min_effective_markers = 10L
  ))
  expect_identical(strict_res$discovery$discovery_status, "UNCERTAIN")
  expect_false(strict_res$discovery$clean_new_mating_candidate)
  expect_identical(strict_res$discovery$reject_reason, "conflict_too_high;")
  expect_identical(strict_res$params$conflict_calibration$method, "marker_error_tail")
})

test_that("sire-role discovery mirrors the dam role and reports its role", {
  fixture <- .parent_pair_fixture(n_markers = 500L)
  expect_message(
    result <- .parent_pair_call(fixture, parent_role = "sire"),
    "2 candidate parents outside role SIRE are not searched",
    fixed = TRUE
  )

  expect_identical(validate_result_object(result), result)
  expect_identical(result$discovery$candidate_id, "SIRE:S1")
  expect_identical(result$discovery$sire_id, "S1")
  expect_identical(result$discovery$dam_id, NA_character_)
  expect_identical(result$discovery$discovery_status, "CANDIDATE")
  expect_match(result$discovery$top_alternative_relationship, "^SIRE_")
  expect_identical(result$params$n_pool_sire, 2L)
  expect_identical(result$params$n_pool_dam, 0L)

  expect_identical(summary(result)$parent_role, "sire")
  output <- capture.output(print(result), type = "message")
  expect_true(any(grepl("Single-Parent Discovery Summary", output, fixed = TRUE)))
  expect_false(any(grepl("Parent-Pair Discovery Summary", output, fixed = TRUE)))

  files <- write_result_tables(result, withr::local_tempdir())
  run <- utils::read.csv(files[["run_summary.csv"]], stringsAsFactors = FALSE)
  expect_identical(run$parent_role, "sire")
  expect_identical(run$model, "single_parent_discovery_x_v1")
  pairs <- utils::read.csv(
    files[["candidate_pairs.csv"]],
    stringsAsFactors = FALSE
  )
  expect_identical(pairs$candidate_id, c("SIRE:S1", "SIRE:S2"))
  expect_true(all(is.na(pairs$dam_id)))

  bad <- result
  bad$candidates$dam_id[[1L]] <- "D1"
  expect_error(validate_result_object(bad), "candidates")
  bad <- result
  bad$params$parent_role <- "both"
  expect_error(validate_result_object(bad), "parent_role")
})

test_that("a dam-only roster without the true dam stays uncertain", {
  fixture <- .parent_pair_fixture(n_markers = 500L)
  fixture$candidates <- .single_parent_catalog(fixture$genotype, "D1", "DAM")
  result <- .parent_pair_call(fixture, parent_role = "dam")

  expect_identical(result$params$n_examined, 1L)
  expect_identical(result$params$n_pool_sire, 0L)
  expect_identical(result$discovery$candidate_id, "DAM:D1")
  expect_identical(result$discovery$discovery_status, "UNCERTAIN")
  expect_match(
    result$discovery$reject_reason,
    "known_vs_unknown_below_threshold;",
    fixed = TRUE
  )
  expect_identical(result$discovery$pair_gap_log_bf, Inf)
})

test_that("a full sib of the test individual is not taken for its dam", {
  fixture <- .parent_pair_fixture(n_markers = 1000L)
  set.seed(20261203L)
  sib <- .single_parent_transmit(fixture$genotype["S1", ]) +
    .single_parent_transmit(fixture$genotype["D2", ])
  fixture$genotype <- rbind(fixture$genotype, O1_SIB = sib)
  fixture$candidates <- .single_parent_catalog(
    fixture$genotype, c("D1", "O1_SIB"), c("DAM", "DAM")
  )

  for (store_full_matrices in c(FALSE, TRUE)) {
    result <- .parent_pair_call(
      fixture,
      parent_role = "dam",
      store_full_matrices = store_full_matrices
    )

    expect_identical(result$discovery$candidate_id, "DAM:O1_SIB")
    expect_identical(result$discovery$discovery_status, "UNCERTAIN")
    expect_identical(
      result$discovery$top_alternative_relationship,
      "DAM_FULL_SIB_OF_OFFSPRING"
    )
    expect_lt(result$discovery$relation_gap_log_bf, log(10))
    expect_match(
      result$discovery$reject_reason,
      "offspring_full_sib_like;",
      fixed = TRUE
    )
  }
})

test_that("a full sister of the true dam is reported as a relative", {
  fixture <- .parent_pair_fixture(n_markers = 2000L)
  set.seed(20261204L)
  grandparents <- matrix(sample(0:2, 2L * 2000L, replace = TRUE), nrow = 2L)
  full_sib <- function() {
    .single_parent_transmit(grandparents[1L, ]) +
      .single_parent_transmit(grandparents[2L, ])
  }
  dam <- full_sib()
  fixture$genotype["D2", ] <- dam
  fixture$genotype["O1", ] <-
    .single_parent_transmit(fixture$genotype["S1", ]) +
    .single_parent_transmit(dam)
  fixture$genotype <- rbind(fixture$genotype, D2_SIS = full_sib())
  fixture$candidates <- .single_parent_catalog(
    fixture$genotype, c("D1", "D2_SIS"), c("DAM", "DAM")
  )
  result <- .parent_pair_call(fixture, parent_role = "dam")

  expect_identical(result$discovery$candidate_id, "DAM:D2_SIS")
  expect_identical(result$discovery$discovery_status, "UNCERTAIN")
  expect_match(result$discovery$top_alternative_relationship, "^DAM_RELATIVE_")
  expect_lt(result$discovery$relation_gap_log_bf, log(10))
  expect_match(
    result$discovery$reject_reason,
    "relative_parent_like;",
    fixed = TRUE
  )
})

test_that("single-parent layouts and backends agree", {
  fixture <- .parent_pair_fixture(n_markers = 500L)
  fits <- list()
  for (backend in c("R", "cpp")) {
    skip_if_not(
      backend != "cpp" || is.loaded("family_predictive_scores_cpp", PACKAGE = test_pkg_name()),
      "Compiled candidate kernel is unavailable"
    )
    budget <- .parent_pair_block_budget(1L, 500L, 2L, backend, top_k = 1L)
    layouts <- lapply(c(FALSE, TRUE), function(store_full_matrices) {
      suppressMessages(.parent_pair_call(
        fixture,
        parent_role = "dam",
        backend = backend,
        top_k = 1L,
        store_full_matrices = store_full_matrices,
        cross_block_bytes = budget
      ))
    })
    bounded <- layouts[[1L]]
    full <- layouts[[2L]]

    expect_identical(bounded$discovery, full$discovery)
    expect_identical(bounded$topk, full$topk)
    expect_identical(bounded$candidates, full$candidates)
    expect_gt(nrow(bounded$params$cross_blocks), 1L)
    expect_gt(nrow(full$params$cross_blocks), 1L)
    expect_equal(sum(bounded$params$cross_blocks$n_columns), 2L)
    expect_equal(sum(full$params$cross_blocks$n_columns), 2L)
    expect_equal(dim(full$score_matrix), c(1L, 2L))
    expect_identical(bounded$discovery$candidate_id, "DAM:D2")
    fits[[backend]] <- bounded
  }
  expect_equal(fits$R$discovery, fits$cpp$discovery, tolerance = 1e-10)
  expect_equal(fits$R$topk, fits$cpp$topk, tolerance = 1e-10)
  expect_equal(fits$R$candidates, fits$cpp$candidates, tolerance = 1e-10)
})

test_that("single-parent likelihood and conflict helpers keep their one-parent meaning", {
  set.seed(20261205L)
  n_marker <- 40L
  af <- stats::runif(n_marker, 0.05, 0.95)
  error_rate <- stats::runif(n_marker, 0.001, 0.05)
  dam <- sample(c(0, 1, 2, NA), n_marker, replace = TRUE)
  test <- matrix(
    sample(c(0, 1, 2, NA), 3L * n_marker, replace = TRUE),
    nrow = 3L,
    dimnames = list(c("T1", "T2", "T3"), paste0("M", seq_len(n_marker)))
  )
  test["T3", ] <- NA_real_

  # IBD (0, 1, 0) is the parent-offspring relation, so the relative table
  # reproduces the one-parent column of the pair alternatives.
  parent_offspring <- .relative_offspring_table(af, error_rate, ibd = c(0, 1, 0))
  expect_equal(
    .relative_offspring_loglik(dam, test, parent_offspring, error_rate)[, 1L],
    .relative_pair_loglik_r(
      rep(NA_real_, n_marker), dam, test,
      .relative_parent_model(af, error_rate)
    )[, "DAM_ONLY"],
    tolerance = 1e-12
  )
  full_sib <- .relative_offspring_table(af, error_rate)
  expect_equal(apply(full_sib, c(1L, 3L), sum), matrix(1, 4L, n_marker))
  expect_true(is.na(
    .relative_offspring_loglik(dam, test, full_sib, error_rate)["T3", 1L]
  ))

  genotype <- rbind(
    P1 = c(0, 2, 1, NA, 2),
    P2 = c(2, 2, 0, 1, NA),
    T1 = c(2, 0, 2, 2, 0),
    T2 = rep(NA_real_, 5L)
  )
  colnames(genotype) <- paste0("M", 1:5)
  parents <- .cross_parents(
    data.frame(
      proposed_family_id = c("DAM:P1", "SIRE:P2"),
      sire_id = c(NA_character_, "P2"),
      dam_id = c("P1", NA_character_),
      stringsAsFactors = FALSE
    ),
    genotype
  )
  conflict <- .cross_conflict(genotype, parents, c("T1", "T2"), backend = "R")
  ids <- list(c("T1", "T2"), c("DAM:P1", "SIRE:P2"))
  # P1 and T1 are opposite homozygotes at three of four shared calls, P2 and
  # T1 at two; T2 has no call.
  expect_identical(
    attr(conflict, "effective_marker_count"),
    matrix(c(4L, 0L, 4L, 0L), 2L, dimnames = ids)
  )
  attr(conflict, "effective_marker_count") <- NULL
  expect_equal(conflict, matrix(c(0.75, NA, 0.5, NA), 2L, dimnames = ids))

  error_bound <- 1 - 0.99^2
  expect_equal(.duo_conflict_tail(1L, rep(error_bound, 5L)), 1 - (1 - error_bound)^5)
  expect_equal(.duo_conflict_tail(3L, c(0.01, 0.02, 0.03)), exp(3 - 0.06 - 3 * log(3 / 0.06)))
  expect_identical(.duo_conflict_tail(1L, rep(0, 5L)), 0)
})

test_that("a lower-ranked dam cannot replace an uncertain raw leader", {
  # D and A are simulated full sisters. D is the true dam of X.
  calls <- c(
    D = "10111111222102011211112111101101010102001120221212010010120212112000112001022211",
    A = "10111101221112111221111010102002011100001120221210010010120112112100112010112110",
    X = "10012111112002010211100011111111010111000120222111020011111112011000122011022100"
  )
  genotype <- t(vapply(strsplit(calls, "", fixed = TRUE), as.integer, integer(80L)))
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  catalog <- .single_parent_catalog(genotype, c("D", "A"), rep("DAM", 2L))
  for (full in c(FALSE, TRUE)) {
    result <- discover_parent_pairs(
      genotype, catalog, test_ids = "X", parent_role = "dam",
      population_af = 0.5, error_rate = 0.02, store_full_matrices = full,
      tau_relation_bf = -Inf
    )
    top <- result$topk$X
    expect_identical(top$dam_id, c("D", "A"))
    expect_identical(result$discovery$dam_id, "D")
    expect_identical(result$discovery$discovery_status, "UNCERTAIN")
    expect_equal(result$discovery$pair_gap_log_bf, top$log_bf[[1L]] - top$log_bf[[2L]])
    expect_lt(top$relation_gap_log_bf[[1L]], 0)
    expect_gt(top$relation_gap_log_bf[[2L]], log(10))
  }
})

test_that("single-parent discovery requires supplied frequencies", {
  fixture <- .parent_pair_fixture(n_markers = 500L)
  expect_error(
    discover_parent_pairs(
      fixture$genotype, fixture$candidates, test_ids = "O1", parent_role = "dam"
    ),
    "Single-parent discovery requires `population_af`",
    fixed = TRUE
  )
  fixture$candidates <- .single_parent_catalog(fixture$genotype, "D2", "DAM")
  result <- .parent_pair_call(fixture, parent_role = "dam")
  expect_identical(result$discovery$discovery_status, "CANDIDATE")
  expect_identical(result$discovery$dam_id, "D2")
})

test_that("single-parent conflict limits use each test's comparable markers", {
  n_high <- 200L
  n_low <- 1800L
  genotype <- rbind(
    D = rep(0L, n_high + n_low),
    X = c(rep(0L, 100L), rep(1L, 97L), rep(2L, 3L), rep(NA_integer_, n_low)),
    Y = c(rep(NA_integer_, n_high), rep(0:1, n_low / 2L)),
    Z = c(rep(NA_integer_, n_high), rep(2L, 3L), rep(0L, n_low - 3L))
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  catalog <- .single_parent_catalog(genotype, "D", "DAM")
  error_rate <- c(rep(0.04, n_high), rep(0.00001, n_low))
  run <- function(ids, full, max_conflict = NULL) {
    discover_parent_pairs(
      genotype, catalog, test_ids = ids, parent_role = "dam",
      population_af = 0.5, error_rate = error_rate,
      conflict_action = "reject", max_conflict = max_conflict, store_full_matrices = full
    )
  }
  for (full in c(FALSE, TRUE)) {
    alone <- run("X", full)
    together <- run(c("X", "Y", "Z"), full)
    expect_identical(alone$discovery$discovery_status, "CANDIDATE")
    expect_identical(together$discovery$discovery_status[[1L]], "CANDIDATE")
    expect_equal(together$discovery$conflict_rate[[1L]], 0.015)
    expect_match(together$discovery$reject_reason[[3L]], "conflict_too_high;", fixed = TRUE)
    fixed_limit <- run("X", full, max_conflict = 0.01)
    expect_identical(fixed_limit$discovery$discovery_status, "UNCERTAIN")
    expect_match(fixed_limit$discovery$reject_reason, "conflict_too_high;", fixed = TRUE)
  }
})

test_that("retained single-parent alternatives are invariant to batch size", {
  n_marker <- 100L
  parent <- c(rep(0L, 62L), rep(1L, 38L))
  child <- parent
  child[61:62] <- 2L
  other <- matrix(
    2L, 99L, n_marker,
    dimnames = list(paste0("D", seq_len(99L)), NULL)
  )
  missing <- matrix(
    NA_integer_, 100L, n_marker,
    dimnames = list(paste0("X", seq_len(100L)), NULL)
  )
  genotype <- rbind(D = parent, other, X = child, missing)
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  catalog <- .single_parent_catalog(genotype, c("D", rownames(other)), rep("DAM", 100L))
  run <- function(ids, full) {
    discover_parent_pairs(
      genotype, catalog, test_ids = ids, parent_role = "dam",
      population_af = 0.5, max_conflict = 0.001, top_k = 2L, store_full_matrices = full
    )
  }
  for (full in c(FALSE, TRUE)) {
    small <- run(c("X", rownames(missing)[1:99]), full)
    large <- run(c("X", rownames(missing)), full)
    expect_identical(small$discovery[1L, ], large$discovery[1L, ])
    expect_identical(small$topk$X, large$topk$X)
    expect_identical(large$discovery$top_alternative_relationship[[1L]], "DAM_FULL_SIB_OF_OFFSPRING")
    expect_lt(large$discovery$relation_gap_log_bf[[1L]], 0)
    expect_match(large$discovery$reject_reason[[1L]], "offspring_full_sib_like;", fixed = TRUE)
  }
})
