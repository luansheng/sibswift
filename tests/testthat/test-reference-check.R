# ============================================================================
# test-reference-check.R — Parent, reference-sibling, and family reference checking
# ============================================================================

test_that("clean parent and reference-sibling references pass the frozen ref_check", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 701
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))

  expect_s3_class(ref_check, "sibswift_reference_check")
  expect_true(all(ref_check$ref_sibs$status == "CONFIRMED"))
  expect_true(all(ref_check$parents$status == "SUPPORTED"))
  expect_true(all(ref_check$families$status == "PASS"))
  expect_true(all(ref_check$families$assignment_ready))
  expect_identical(rownames(ref_check$ref_sib_log_bf_matrix), sim$ref_sibs$individual_id)
  expect_identical(colnames(ref_check$ref_sib_log_bf_matrix), sort(sim$parents$family_id))
  expected_support <- vapply(ref_check$parents$family_id, function(family_id) {
    family_ref_sib <- ref_check$ref_sibs$recorded_family == family_id
    sum(ref_check$ref_sibs$original_weight[family_ref_sib] * ref_check$ref_sibs$responsibility[family_ref_sib])
  }, numeric(1))
  expect_equal(ref_check$parents$support_weight, unname(expected_support))
  expect_length(ref_check$convergence$max_change_trace, ref_check$convergence$iterations)
})

test_that("cached reference-sibling leave-one-out scores equal direct model rebuilding", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 35,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    missing_rate = 0.05,
    seed = 20260714
  ))
  parent_entries <- .normalize_parents(sim$parents, sim$genotype)
  ref_sibs <- .prepare_ref_sibs(sim$ref_sibs, sim$genotype)
  family_ids <- names(parent_entries)
  background <- .reference_background(
    sim$genotype,
    parent_entries,
    ref_sibs,
    population_af = NULL
  )
  error_rate <- rep(0.001, ncol(sim$genotype))
  responsibility <- stats::setNames(
    seq(0.55, 0.95, length.out = nrow(ref_sibs)),
    ref_sibs$individual_id
  )
  expected_log_bf <- matrix(
    NA_real_,
    nrow(ref_sibs),
    length(family_ids),
    dimnames = list(ref_sibs$individual_id, family_ids)
  )
  expected_effective <- matrix(
    0L,
    nrow(ref_sibs),
    length(family_ids),
    dimnames = dimnames(expected_log_bf)
  )
  ref_sib_genotype <- attr(ref_sibs, "geno")
  for (index in seq_len(nrow(ref_sibs))) {
    reduced_index <- setdiff(seq_len(nrow(ref_sibs)), index)
    reduced_weight <- ref_sibs$weight[reduced_index] *
      responsibility[ref_sibs$individual_id[reduced_index]]
    reduced_index <- reduced_index[reduced_weight > .Machine$double.eps]
    reduced <- ref_sibs[reduced_index, , drop = FALSE]
    reduced$weight <- ref_sibs$weight[reduced_index] *
      responsibility[ref_sibs$individual_id[reduced_index]]
    attr(reduced, "geno") <- ref_sib_genotype[reduced_index, , drop = FALSE]
    class(reduced) <- c("sibswift_ref_sibs", "data.frame")
    direct <- .predictive_scores_r(
      genotype = sim$genotype,
      parents = parent_entries,
      ref_sibs = reduced,
      test_ids = ref_sibs$individual_id[[index]],
      error_rate = error_rate,
      population_af = background$population_af,
      ref_sib_contamination = 0.01
    )
    scored_family <- colnames(direct$log_bf_matrix)
    expected_log_bf[index, scored_family] <- direct$log_bf_matrix[1L, scored_family]
    expected_effective[index, scored_family] <-
      direct$effective_marker_count[1L, scored_family]
  }
  observed <- .ref_sib_loo_scores(
    genotype = sim$genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sibs,
    family_ids = family_ids,
    responsibility = responsibility,
    population_af = background$population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.01
  )

  expect_equal(observed$log_bf_matrix, expected_log_bf, tolerance = 1e-12)
  expect_identical(observed$effective_marker_count, expected_effective)
})

test_that("whole-reference-sibling leave-one-out ref_check detects a mislabeled individual", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 702
  ))
  ref_sibs <- sim$ref_sibs
  true_family <- ref_sibs$family_id[[1L]]
  ref_sibs$family_id[[1L]] <- setdiff(unique(ref_sibs$family_id), true_family)[[1L]]
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    ref_sibs,
    min_effective_markers = 20
  ))

  flagged <- ref_check$ref_sibs[ref_check$ref_sibs$individual_id == ref_sibs$individual_id[[1L]], ]
  expect_equal(flagged$status, "MISASSIGNED")
  expect_equal(flagged$suggested_family, true_family)
  expect_lt(flagged$recorded_family_posterior, 0.05)
  expect_false(flagged$individual_id %in% ref_check$checked_ref_sibs$individual_id)
})

test_that("a reference-sibling-only family cannot validate a single reference sibling with itself", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 120,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 703
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$ref_sibs$status == "INSUFFICIENT_INFORMATION"))
  expect_false(any(ref_check$families$assignment_ready))
  expect_true(all(ref_check$families$status == "INSUFFICIENT_INFORMATION"))
})

test_that("Stage R2 freezes clean 2P+1O trios without a second offspring", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8101
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$parents$status == "SUPPORTED"))
  expect_true(all(ref_check$parents$support_n == 1L))
  expect_true(all(ref_check$parents$required_support_n == 1L))
  expect_true(all(ref_check$families$reference_composition == "2P+1O"))
  expect_true(all(ref_check$families$assignment_ready))
  expect_true(all(ref_check$families$genetic_status == "SUPPORTED"))
  expect_true(all(ref_check$families$label_status == "REGISTERED_SUPPORTED"))
  expect_true(all(ref_check$families$cohort_check_status == "NOT_USED"))
})

test_that("Stage R2 does not freeze swapped parents in 2P+1O trios", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8102
  ))
  parents <- sim$parents
  parents$sire_id[1:2] <- rev(parents$sire_id[1:2])
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))
  affected <- parents$family_id[1:2]
  parent_rows <- ref_check$parents[ref_check$parents$family_id %in% affected, ]
  family_rows <- ref_check$families[ref_check$families$family_id %in% affected, ]

  expect_true(all(parent_rows$status == "POSSIBLE_ERROR"))
  expect_true(all(parent_rows$recorded_posterior < 0.5))
  expect_false(any(family_rows$assignment_ready))
  expect_true(all(family_rows$genetic_status == "CONFLICT"))
})

test_that("a one-way 2P+1O reference-sibling move retains the parent-conditioned source", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8112
  ))
  ref_sibs <- sim$ref_sibs
  moved_id <- ref_sibs$individual_id[[1L]]
  true_family <- ref_sibs$family_id[[1L]]
  ref_sibs$family_id[[1L]] <- ref_sibs$family_id[[2L]]
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    ref_sibs,
    min_effective_markers = 20
  ))
  moved <- ref_check$ref_sibs[ref_check$ref_sibs$individual_id == moved_id, ]

  expect_equal(moved$parent_conditioned_status, "MISASSIGNED")
  expect_equal(moved$parent_conditioned_suggested_family, true_family)
  expect_false(any(ref_check$families$cross_family_component_ambiguity))
  expect_false(moved_id %in% ref_check$checked_ref_sibs$individual_id)
})

test_that("reciprocal offspring and parent-pair swaps are one component ambiguity", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8113
  ))
  affected <- sim$parents$family_id[1:2]
  swapped_ref_sibs <- sim$ref_sibs
  swapped_ref_sibs$family_id[1:2] <- rev(swapped_ref_sibs$family_id[1:2])
  ref_sib_swap <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    swapped_ref_sibs,
    min_effective_markers = 20
  ))
  swapped_parents <- sim$parents
  swapped_parents[1:2, c("sire_id", "dam_id")] <-
    swapped_parents[2:1, c("sire_id", "dam_id")]
  parent_swap <- suppressMessages(sibswift_check_references(
    sim$genotype,
    swapped_parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))

  for (ref_check in list(ref_sib_swap, parent_swap)) {
    family_rows <- ref_check$families[ref_check$families$family_id %in% affected, ]
    parent_rows <- ref_check$parents[ref_check$parents$family_id %in% affected, ]
    expect_true(all(family_rows$cross_family_component_ambiguity))
    expect_length(unique(family_rows$component_ambiguity_id), 1L)
    expect_equal(unique(family_rows$component_ambiguity_set), paste(affected, collapse = "|"))
    expect_true(all(family_rows$status == "AMBIGUOUS"))
    expect_false(any(family_rows$assignment_ready))
    expect_false(any(family_rows$family_identifiable))
    expect_true(all(parent_rows$best_alternative_pair_families %in% affected))
    expect_true(all(
      family_rows$component_repair_options ==
        "REF_SIB_LABEL_PERMUTATION|PARENT_RECORD_PERMUTATION"
    ))
  }
})

test_that("cross-family component ambiguity generalises to a three-family cycle", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 400,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8114
  ))
  ref_sibs <- sim$ref_sibs
  ref_sibs$family_id <- c(ref_sibs$family_id[2:3], ref_sibs$family_id[[1L]])
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$families$cross_family_component_ambiguity))
  expect_length(unique(ref_check$families$component_ambiguity_id), 1L)
  expect_equal(
    unique(ref_check$families$component_ambiguity_set),
    paste(sort(sim$parents$family_id), collapse = "|")
  )
  expect_false(any(ref_check$families$assignment_ready))
})

test_that("component ambiguity tolerates one-sided cycle targets", {
  conditioned <- data.frame(
    recorded_family = c("F1", "F1"),
    status = c("MISASSIGNED", "MISASSIGNED"),
    suggested_family = c("F2", "F2"),
    stringsAsFactors = FALSE
  )
  parent_check <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    status = c("OK", "OK", "POSSIBLE_ERROR", "OK"),
    best_alternative_type = c(NA_character_, NA_character_, "alternative", NA_character_),
    best_alternative_pair_families = c(NA_character_, NA_character_, "F4", NA_character_),
    stringsAsFactors = FALSE
  )
  out <- .component_ambiguity(conditioned, parent_check, c("F1", "F2", "F3", "F4"))

  expect_false(any(out$cross_family_component_ambiguity))
  expect_equal(out$parent_conditioned_ref_sib_target[out$family_id == "F1"], "F2")
  expect_equal(out$ref_sib_conditioned_parent_target[out$family_id == "F3"], "F4")
})

test_that("a coherent whole-trio label permutation is only internally supported", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8115
  ))
  parents <- sim$parents
  ref_sibs <- sim$ref_sibs
  parents$family_id[1:2] <- rev(parents$family_id[1:2])
  ref_sibs$family_id[1:2] <- rev(ref_sibs$family_id[1:2])
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$families$status == "PASS"))
  expect_true(all(ref_check$families$assignment_ready))
  expect_false(any(ref_check$families$cross_family_component_ambiguity))
  expect_true(all(ref_check$families$label_status == "REGISTERED_SUPPORTED"))
  expect_true(all(ref_check$families$label_evidence_scope == "WITHIN_REFERENCE_BUNDLE"))
})

test_that("incomplete-parent bundles require shared-parent group evidence", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 300,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8103
  ))
  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))
  one_ref_sib <- sim$ref_sibs[!duplicated(sim$ref_sibs$family_id), , drop = FALSE]
  provisional <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    one_ref_sib,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$parents$status == "SUPPORTED"))
  expect_true(all(ref_check$parents$required_support_n == 2L))
  expect_true(all(ref_check$parents$bundle_gap_log_bf > log(100)))
  expect_true(all(ref_check$families$assignment_ready))
  expect_true(all(provisional$parents$status == "INSUFFICIENT_INFORMATION"))
  expect_false(any(provisional$families$assignment_ready))
})

test_that("0P+3O bundles separate genetic support from registered labels", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 400,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8105
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(all(ref_check$bundles$sibling_status == "SUPPORTED"))
  expect_true(all(ref_check$bundles$sibling_best_relationship == "full_sib"))
  expect_true(all(ref_check$families$assignment_ready))
  expect_true(all(ref_check$families$genetic_status == "SUPPORTED"))
  expect_true(all(ref_check$families$label_status == "REGISTERED_ONLY"))
})

test_that("reference-sibling-only half-sib bundles are not frozen as full-sib families", {
  set.seed(8110)
  n_marker <- 800L
  sire <- stats::rbinom(n_marker, 2, 0.5)
  dams <- replicate(3L, stats::rbinom(n_marker, 2, 0.5))
  offspring <- vapply(seq_len(3L), function(index) {
    stats::rbinom(n_marker, 1, sire / 2) +
      stats::rbinom(n_marker, 1, dams[, index] / 2)
  }, numeric(n_marker))
  genotype <- t(offspring)
  rownames(genotype) <- paste0("A", seq_len(3L))
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = rownames(genotype),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, n_marker),
    min_effective_markers = 20,
    tau_bundle_bf = log(10)
  ))

  expect_equal(ref_check$bundles$sibling_status, "RELATIONSHIP_CONFLICT")
  expect_equal(ref_check$bundles$sibling_best_relationship, "half_sib")
  expect_false(ref_check$families$assignment_ready)
  expect_equal(ref_check$families$genetic_status, "CONFLICT")
})

test_that("cached bundle candidate likelihood matches the pure R marker loop", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 23,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0.15,
    error_rate = 0.01,
    seed = 8106
  ))
  parent_entries <- .normalize_parents(sim$parents, sim$genotype)
  ref_sibs <- .prepare_ref_sibs(sim$ref_sibs, sim$genotype)
  family_id <- names(parent_entries)[[1L]]
  child_ids <- ref_sibs$individual_id[ref_sibs$family_id == family_id]
  child_weight <- c(1, 0.7, 1.3)
  population_af <- .population_af(sim$genotype)
  error_rate <- rep(0.01, ncol(sim$genotype))
  spec <- .bundle_state_spec(
    genotype = sim$genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = 0.08,
    max_bundle_states = 4096L
  )
  cache <- .bundle_candidate_cache(
    genotype = sim$genotype,
    spec = spec,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0.03
  )
  other_family <- names(parent_entries)[[2L]]
  candidates <- list(
    list(
      sire = parent_entries[[family_id]]$sire_geno,
      dam = parent_entries[[family_id]]$dam_geno
    ),
    list(
      sire = parent_entries[[other_family]]$sire_geno,
      dam = parent_entries[[family_id]]$dam_geno
    ),
    list(sire = parent_entries[[family_id]]$sire_geno, dam = NULL),
    list(sire = NULL, dam = NULL)
  )

  for (candidate in candidates) {
    expected <- .bundle_candidate_loglik(
      genotype = sim$genotype,
      spec = spec,
      sire_geno = candidate$sire,
      dam_geno = candidate$dam,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = 0.03
    )
    observed <- .candidate_from_cache(
      cache = cache,
      spec = spec,
      sire_geno = candidate$sire,
      dam_geno = candidate$dam
    )

    expect_equal(observed, expected, tolerance = 1e-10)
  }
})

test_that("truncated parent competition cannot freeze a recorded pair", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8107
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20,
    max_parent_pairs = 2L
  ))

  expect_true(all(ref_check$parents$candidate_truncated))
  expect_true(all(ref_check$parents$status == "AMBIGUOUS"))
  expect_false(any(ref_check$families$assignment_ready))
})

test_that("bundle state limits fail closed without a silent approximation", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 100,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 8111
  ))
  run <- function(max_bundle_states) {
    suppressMessages(sibswift_check_references(
      sim$genotype,
      sim$parents,
      sim$ref_sibs,
      min_effective_markers = 20,
      max_bundle_states = max_bundle_states
    ))
  }
  ref_check <- NULL
  warned <- expect_warning(ref_check <- run(4L), "max_bundle_states")

  expect_true(all(ref_check$bundles$state_space_exceeded))
  expect_false(any(ref_check$families$assignment_ready))
  expect_true(all(ref_check$families$status == "INSUFFICIENT_INFORMATION"))

  # A cap is a computational limit, not a shortage of evidence. A caller
  # reading only `status` cannot tell the two apart, so the reference check must name the
  # affected families, the remedy, and the column that separates the causes.
  detail <- conditionMessage(warned)
  expect_match(detail, "max_bundle_states")
  expect_match(detail, "state_space_exceeded")
  expect_match(detail, "lack of computation, not lack of evidence")
  for (family_id in ref_check$families$family_id) {
    expect_match(detail, family_id, fixed = TRUE)
  }
  print_output <- cli::cli_fmt(utils::capture.output(print(ref_check)))
  expect_true(any(grepl("State-space capped: 2", print_output, fixed = TRUE)))
  expect_true(any(grepl(
    "Structurally assignment-ready (not genetic validation)",
    print_output,
    fixed = TRUE
  )))

  # An ref_check that stays inside the cap must not warn at all.
  uncapped <- expect_silent(run(4096L))
  expect_false(any(uncapped$bundles$state_space_exceeded))
  expect_false(any(uncapped$parents$state_space_exceeded))
})

test_that("a strong alternative can identify a mislabel when its recorded family has no model", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 200,
    n_offspring_per_family = 1,
    n_ref_sibs_per_family = 4,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 7031
  ))
  ref_sibs <- sim$ref_sibs
  target_id <- ref_sibs$individual_id[[1L]]
  ref_sibs$family_id[[1L]] <- "FAM003"
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    min_effective_markers = 20
  ))
  target <- ref_check$ref_sibs[ref_check$ref_sibs$individual_id == target_id, ]

  expect_equal(target$status, "MISASSIGNED")
  expect_equal(target$suggested_family, "FAM001")
  expect_equal(target$effective_marker_count, 0L)
  expect_gte(target$best_effective_marker_count, 20L)
})

test_that("parent records need marker evidence and explicit trust when offspring are uninformative", {
  genotype <- rbind(
    S = rep(0, 40),
    D = rep(2, 40),
    A1 = rep(NA_real_, 40),
    A2 = rep(NA_real_, 40)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  parents <- data.frame(family_id = "F1", sire_id = "S", dam_id = "D")
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype,
    parents,
    ref_sibs,
    population_af = rep(0.5, ncol(genotype)),
    min_effective_markers = 20
  ))
  trusted <- suppressMessages(sibswift_check_references(
    genotype,
    parents,
    ref_sibs,
    population_af = rep(0.5, ncol(genotype)),
    min_effective_markers = 20,
    allow_unverified_parents = TRUE
  ))

  expect_equal(ref_check$parents$status, "INSUFFICIENT_INFORMATION")
  expect_equal(ref_check$parents$effective_ref_sib_n, 0L)
  expect_false(ref_check$families$assignment_ready)
  expect_equal(trusted$families$status, "PASS_UNVERIFIED")
  expect_equal(trusted$families$genetic_status, "EXTERNAL_ONLY")
  expect_equal(trusted$families$label_status, "EXTERNAL_ONLY")
  expect_equal(trusted$families$validation_source, "unverified_parent")
})

test_that("a non-converged reference-sibling ref_check is never frozen as trusted reference", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 1,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 999
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 5,
    max_iter = 1,
    tol = 0
  ))

  expect_false(ref_check$convergence$converged)
  expect_true(all(ref_check$ref_sibs$status == "NON_CONVERGED"))
  expect_false(any(ref_check$ref_sibs$loo_converged))
  expect_equal(nrow(ref_check$checked_ref_sibs), 0L)
  expect_false(any(ref_check$families$assignment_ready))
})

test_that("reference-sibling ref_check damping resolves a clean fixed-point two-cycle", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 4,
    n_snps = 180,
    n_offspring_per_family = 6,
    n_ref_sibs_per_family = 2,
    n_unknown = 12,
    n_unknown_families = 3,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = 20260719
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents = NULL,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 20
  ))

  expect_true(ref_check$convergence$converged)
  expect_true(ref_check$convergence$adaptive_damping_used)
  expect_equal(ref_check$convergence$damping, 0.5)
  expect_lte(ref_check$convergence$max_change, ref_check$params$tol)
  expect_false(any(ref_check$ref_sibs$status == "NON_CONVERGED"))
})

test_that("swapped parent records are isolated and families fall back to clean reference siblings", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 200,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 704
  ))
  parents <- sim$parents
  parents$sire_id[1:2] <- rev(parents$sire_id[1:2])
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))
  swapped_family <- sim$parents$family_id[1:2]
  parent_rows <- ref_check$parents[ref_check$parents$family_id %in% swapped_family, ]
  family_rows <- ref_check$families[ref_check$families$family_id %in% swapped_family, ]

  expect_true(all(parent_rows$status == "POSSIBLE_ERROR"))
  expect_true(all(parent_rows$delta_loglik > log(100)))
  expect_true(all(family_rows$n_usable_parents == 0L))
  expect_true(all(family_rows$n_confirmed_ref_sibs == 3L))
  expect_true(all(family_rows$assignment_ready))
})

test_that("autosomal parent ref_check does not treat sire-dam order as genetic evidence", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 7041
  ))
  parents <- sim$parents
  original_sire <- parents$sire_id[[1L]]
  parents$sire_id[[1L]] <- parents$dam_id[[1L]]
  parents$dam_id[[1L]] <- original_sire
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))
  parent_row <- ref_check$parents[ref_check$parents$family_id == parents$family_id[[1L]], ]

  expect_equal(parent_row$status, "SUPPORTED")
  expect_false(parent_row$possible_parent_error)
  expect_true(ref_check$families$assignment_ready[[1L]])
})

test_that("0P+2O full-sib evidence remains provisional and fail-closed", {
  set.seed(20260720L)
  n_marker <- 800L
  sire <- stats::rbinom(n_marker, 2L, 0.5)
  dam <- stats::rbinom(n_marker, 2L, 0.5)
  offspring <- replicate(2L, {
    stats::rbinom(n_marker, 1L, sire / 2) +
      stats::rbinom(n_marker, 1L, dam / 2)
  })
  genotype <- t(offspring)
  rownames(genotype) <- c("A1", "A2")
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = rownames(genotype),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype = genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    tau_bundle_bf = log(10),
    min_parent_posterior = 0.8,
    min_effective_markers = 20L
  ))

  expect_equal(ref_check$bundles$sibling_status, "INSUFFICIENT_INFORMATION")
  expect_equal(ref_check$bundles$relationship_status, "PROVISIONAL_FS")
  expect_equal(ref_check$families$status, "INSUFFICIENT_INFORMATION")
  expect_equal(ref_check$families$genetic_status, "INSUFFICIENT_INFORMATION")
  expect_equal(ref_check$families$label_status, "REGISTERED_ONLY")
  expect_equal(ref_check$families$label_evidence_scope, "REGISTERED_RECORD_ONLY")
  expect_false(ref_check$families$assignment_ready)
  expect_false(ref_check$families$pairwise_relationship_warning)
  expect_setequal(ref_check$ref_sibs$individual_id, c("A1", "A2"))
})

test_that("0P+2O half-sib evidence is a warning rather than a hard failure", {
  set.seed(20260721L)
  n_marker <- 1000L
  shared_sire <- stats::rbinom(n_marker, 2L, 0.5)
  dam_1 <- stats::rbinom(n_marker, 2L, 0.5)
  dam_2 <- stats::rbinom(n_marker, 2L, 0.5)
  offspring <- rbind(
    A1 = stats::rbinom(n_marker, 1L, shared_sire / 2) +
      stats::rbinom(n_marker, 1L, dam_1 / 2),
    A2 = stats::rbinom(n_marker, 1L, shared_sire / 2) +
      stats::rbinom(n_marker, 1L, dam_2 / 2)
  )
  colnames(offspring) <- paste0("M", seq_len(n_marker))
  storage.mode(offspring) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = rownames(offspring),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype = offspring,
    parents = NULL,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    tau_bundle_bf = log(10),
    min_parent_posterior = 0.8,
    min_effective_markers = 20L
  ))

  expect_equal(ref_check$bundles$sibling_best_relationship, "half_sib")
  expect_equal(ref_check$bundles$relationship_status, "HS_LIKELY")
  expect_true(ref_check$bundles$pairwise_relationship_warning)
  expect_equal(ref_check$families$status, "INSUFFICIENT_INFORMATION")
  expect_equal(ref_check$families$genetic_status, "INSUFFICIENT_INFORMATION")
  expect_true(ref_check$families$pairwise_relationship_warning)
  expect_false(ref_check$families$assignment_ready)
})

test_that("two full-sib groups are marginalized over exact split partitions", {
  set.seed(20260722L)
  n_marker <- 800L
  parent <- replicate(4L, stats::rbinom(n_marker, 2L, 0.5))
  make_offspring <- function(sire, dam) {
    stats::rbinom(n_marker, 1L, sire / 2) +
      stats::rbinom(n_marker, 1L, dam / 2)
  }
  genotype <- rbind(
    A1 = make_offspring(parent[, 1L], parent[, 2L]),
    A2 = make_offspring(parent[, 1L], parent[, 2L]),
    B1 = make_offspring(parent[, 3L], parent[, 4L]),
    B2 = make_offspring(parent[, 3L], parent[, 4L])
  )
  colnames(genotype) <- paste0("M", seq_len(n_marker))
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = rownames(genotype),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype = genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    tau_bundle_bf = log(10),
    min_parent_posterior = 0.8,
    min_effective_markers = 20L
  ))

  expect_equal(ref_check$bundles$sibling_best_relationship, "split")
  expect_equal(ref_check$bundles$relationship_status, "SPLIT_LIKELY")
  expect_equal(ref_check$bundles$split_partition_count, 3L)
  expect_equal(ref_check$bundles$split_search_coverage, 1)
  expect_true(ref_check$bundles$winner_certified)
  expect_match(ref_check$bundles$best_split, "A1\\|A2|A2\\|A1")
  expect_equal(ref_check$families$status, "FAIL")
  expect_false(ref_check$families$assignment_ready)
})

test_that("relationship validity states disable k=2 outlier degeneracy", {
  set.seed(20260723L)
  genotype <- matrix(
    stats::rbinom(80L, 2L, 0.5),
    nrow = 2L,
    dimnames = list(c("A1", "A2"), paste0("M", seq_len(40L)))
  )
  oracle <- .bundle_relation_oracle(
    genotype = genotype,
    child_ids = rownames(genotype),
    child_weight = c(1, 1),
    population_af = rep(0.5, ncol(genotype)),
    error_rate = rep(0.001, ncol(genotype)),
    ref_sib_contamination = 0,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L
  )

  expect_false(oracle$exceeded)
  expect_equal(oracle$state_count, 3)
  expect_equal(unname(oracle$full_sib$valid_posterior), c(1, 1))
  expect_true(is.na(oracle$suggested_outlier))
  expect_equal(oracle$partition_count, 0)
})

test_that("split evidence marginalizes every legal partition", {
  set.seed(20260725L)
  genotype <- matrix(
    stats::rbinom(240L, 2L, 0.5),
    nrow = 4L,
    dimnames = list(
      paste0("A", seq_len(4L)),
      paste0("M", seq_len(60L))
    )
  )
  error_rate <- rep(0.001, ncol(genotype))
  population_af <- rep(0.5, ncol(genotype))
  oracle <- .bundle_relation_oracle(
    genotype = genotype,
    child_ids = rownames(genotype),
    child_weight = rep(1, nrow(genotype)),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0,
    ref_sib_mislabel_prior = 0.05,
    max_bundle_states = 4096L
  )
  partition <- .split_partitions(rownames(genotype))
  score <- vapply(partition, function(candidate) {
    left <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = rownames(genotype)[candidate$left],
      child_weight = rep(1, length(candidate$left)),
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = 0
    )
    right <- .shared_offspring_loglik(
      genotype = genotype,
      child_ids = rownames(genotype)[candidate$right],
      child_weight = rep(1, length(candidate$right)),
      sire_geno = NULL,
      dam_geno = NULL,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = 0
    )
    left$loglik + right$loglik
  }, numeric(1))
  expected <- .log_sum_exp_values(score) - log(length(score))

  expect_equal(oracle$split$loglik, expected, tolerance = 1e-10)
  expect_lte(oracle$split$loglik, max(score))
  expect_equal(oracle$split$partition_count, length(partition))
})

test_that("bundle decisions do not depend on LOO convergence", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 1,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 1
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    min_effective_markers = 5L,
    max_iter = 1L,
    tol = 0
  ))

  expect_false(ref_check$convergence$converged)
  expect_true(all(ref_check$ref_sibs$status == "NON_CONVERGED"))
  expect_true(all(ref_check$parents$effective_ref_sib_n == 3L))
  expect_true(all(ref_check$parents$status == "SUPPORTED"))
  expect_true(all(ref_check$bundles$parent_status == "SUPPORTED"))
  expect_true(all(ref_check$families$assignment_ready))
  expect_true(all(ref_check$families$status == "PASS"))
  expect_equal(nrow(ref_check$checked_ref_sibs), 0L)
})

test_that("identical parent pairs produce a non-identifiable family set", {
  genotype <- rbind(
    S = rep(0, 40),
    D = rep(1, 40),
    T = rep(c(0, 1), 20)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F2", "F1"),
    sire_id = c("S", "S"),
    dam_id = c("D", "D"),
    stringsAsFactors = FALSE
  )
  ref_check <- suppressMessages(sibswift_check_references(
    genotype,
    parents,
    population_af = rep(0.5, ncol(genotype)),
    min_effective_markers = 1,
    allow_unverified_parents = TRUE
  ))
  result <- suppressMessages(sibswift_assign(genotype, parents, test_ids = "T", population_af = rep(0.5,
                               ncol(genotype)), reference_check = ref_check, backend = "R", control = list(
                               min_effective_markers = 1, tau_gap_bf = 0)))

  expect_equal(result$assignment$status, "REJECT")
  expect_match(result$assignment$reject_reason, "non_identifiable_family_set")
  expect_equal(result$assignment$candidate_family_set, "F1|F2")
  expect_false(result$assignment$family_identifiable)
})

test_that("a frozen ref_check is reusable and rejects changed reference records", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 100,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 3,
    n_unknown = 1,
    missing_rate = 0,
    error_rate = 0,
    seed = 705
  ))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 10
  ))
  result <- suppressMessages(sibswift_assign(sim$genotype, sim$parents, sim$ref_sibs, reference_check = ref_check,
                             backend = "R", control = list(min_effective_markers = 10)))
  changed <- sim$ref_sibs
  changed$family_id[[1L]] <- setdiff(unique(changed$family_id), changed$family_id[[1L]])[[1L]]

  expect_identical(result$reference_check, ref_check)
  expect_error(
    suppressMessages(sibswift_assign(sim$genotype, sim$parents, changed, reference_check = ref_check,
                     backend = "R", control = list(min_effective_markers = 10))),
    "reference-sibling-family mapping"
  )
})

test_that("a frozen ref_check also freezes background and observation parameters", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 80,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 3,
    n_unknown = 1,
    missing_rate = 0,
    error_rate = 0,
    seed = 7051
  ))
  population_af <- rep(0.4, ncol(sim$genotype))
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    error_rate = 0.01,
    population_af = population_af,
    ref_sib_contamination = 0.02,
    min_effective_markers = 10
  ))
  result <- suppressMessages(sibswift_assign(sim$genotype, sim$parents, sim$ref_sibs, reference_check = ref_check,
                             backend = "R", control = list(min_effective_markers = 10)))

  expect_equal(result$params$population_af, population_af)
  expect_equal(result$params$error_rate, rep(0.01, ncol(sim$genotype)))
  expect_equal(result$params$ref_sib_contamination, 0.02)
  expect_error(
    suppressMessages(sibswift_assign(
      sim$genotype,
      sim$parents,
      sim$ref_sibs,
      reference_check = ref_check,
      population_af = rep(0.5, ncol(sim$genotype))
    )),
    "does not match the frequencies frozen"
  )
  expect_error(
    suppressMessages(sibswift_assign(
      sim$genotype,
      sim$parents,
      sim$ref_sibs,
      reference_check = ref_check,
      error_rate = 0.02
    )),
    "does not match the values frozen"
  )
  expect_error(
    suppressMessages(sibswift_assign(sim$genotype, sim$parents, sim$ref_sibs, reference_check = ref_check,
                     control = list(ref_sib_contamination = 0.03))),
    "does not match the value frozen"
  )
})

test_that("reference objects cannot override genotype rows or reuse one individual as both parents", {
  genotype <- rbind(
    S = rep(0, 30),
    D = rep(2, 30),
    A = rep(1, 30)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  stale_parent <- list(F1 = list(
    family_id = "F1",
    sire_id = "S",
    dam_id = "D",
    sire_geno = rep(2, ncol(genotype)),
    dam_geno = genotype["D", ]
  ))
  same_parent <- data.frame(
    family_id = "F1",
    sire_id = "S",
    dam_id = "S"
  )
  ref_sibs <- make_ref_sibs_object(
    genotype,
    data.frame(individual_id = "A", family_id = "F1", weight = 1)
  )
  stale_ref_sib <- ref_sibs
  stale_genotype <- attr(stale_ref_sib, "geno")
  stale_genotype[[1L, 1L]] <- 0
  attr(stale_ref_sib, "geno") <- stale_genotype

  expect_error(
    sibswift_check_references(genotype, stale_parent),
    "does not match the genotype row"
  )
  expect_error(
    sibswift_check_references(genotype, same_parent),
    "cannot be the same individual"
  )
  expect_error(
    sibswift_check_references(genotype, parents = NULL, ref_sibs = stale_ref_sib),
    "Stored reference-sibling genotypes do not match"
  )
})

test_that("the selected family must pass its own unknown gate", {
  genotype <- rbind(
    S1 = rep(0, 30),
    D1 = rep(0, 30),
    S2 = rep(2, 30),
    D2 = rep(2, 30),
    T = rep(0, 30)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("S1", "S2"),
    dam_id = c("D1", "D2"),
    stringsAsFactors = FALSE
  )
  result <- suppressMessages(sibswift_assign(genotype, parents, test_ids = "T", population_af = rep(0.5,
                               ncol(genotype)), reference_policy = "none", family_prior = c(F1 = 1e-200, F2 = 0.9),
                             unknown_prior = 0.1, backend = "R", control = list(min_effective_markers = 1,
                               tau_gap_bf = 0)))

  expect_equal(result$assignment$top1_family, "F2")
  expect_equal(
    result$score_matrix,
    sweep(
      result$conditional_score_matrix,
      2L,
      log(c(F1 = 1e-200, F2 = 0.9) / 0.1),
      "+"
    )
  )
  expect_lt(result$assignment$top1_log_bf, 0)
  expect_equal(result$assignment$status, "REJECT")
  expect_match(result$assignment$reject_reason, "known_vs_unknown_below_threshold")
  expect_equal(result$unknown_diagnostics$top1_family, "F1")
  expect_equal(
    result$unknown_diagnostics$known_vs_unknown_llr,
    max(result$conditional_score_matrix["T", ])
  )
})

test_that("ref_check is invariant to extra non-reference rows in genotype", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2, n_snps = 40, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1, n_unknown = 1, seed = 99
  ))
  reference_rows <- union(
    grep("^(SIRE|DAM)", rownames(sim$genotype), value = TRUE),
    sim$ref_sibs$individual_id
  )
  reference_genotype <- sim$genotype[reference_rows, , drop = FALSE]
  af <- rep(0.3, ncol(sim$genotype))

  # Under both the explicit-frequency and in-package-estimate paths, extra
  # non-reference (test) rows must not change the reference check.
  expect_identical(
    suppressMessages(sibswift_check_references(
      sim$genotype, sim$parents, sim$ref_sibs, population_af = af
    )),
    suppressMessages(sibswift_check_references(
      reference_genotype, sim$parents, sim$ref_sibs, population_af = af
    ))
  )
  expect_identical(
    suppressMessages(sibswift_check_references(sim$genotype, sim$parents, sim$ref_sibs)),
    suppressMessages(sibswift_check_references(reference_genotype, sim$parents, sim$ref_sibs))
  )
})

test_that("reference-sibling ref_check tracks UNKNOWN family and background hypotheses by position", {
  family_ids <- c("UNKNOWN", "F")
  ref_sibs <- data.frame(
    individual_id = paste0("A", 1:4),
    family_id = c("UNKNOWN", "F", "F", "F"),
    weight = 1,
    stringsAsFactors = FALSE
  )
  log_bf <- matrix(
    c(
      10, -20,
      10, -20,
      -20, -10,
      -20, 10
    ),
    nrow = nrow(ref_sibs),
    byrow = TRUE,
    dimnames = list(ref_sibs$individual_id, family_ids)
  )
  effective <- matrix(
    c(
      11L, 12L,
      21L, 22L,
      31L, 32L,
      41L, 42L
    ),
    nrow = nrow(ref_sibs),
    byrow = TRUE,
    dimnames = dimnames(log_bf)
  )
  classified <- .classify_ref_sib_scores(
    ref_sibs = ref_sibs,
    log_bf_matrix = log_bf,
    effective_marker_count = effective,
    peer_count = 2L,
    parent_count = 2L,
    ref_sib_mislabel_prior = 0.05,
    tau_ref_sib_bf = log(100),
    tau_ref_sib_gap_bf = log(10),
    min_ref_sib_posterior = 0.5,
    min_effective_markers = 1L
  )

  expect_identical(
    classified$status,
    c("CONFIRMED", "MISASSIGNED", "OUTLIER", "CONFIRMED")
  )
  expect_identical(classified$best_hypothesis, c("UNKNOWN", "UNKNOWN", "UNKNOWN", "F"))
  expect_identical(classified$best_alternative, c("UNKNOWN", "UNKNOWN", "UNKNOWN", "UNKNOWN"))
  expect_identical(
    classified$best_alternative_type,
    c("background", "family", "background", "background")
  )
  expect_identical(classified$suggested_family, c(NA_character_, "UNKNOWN", NA_character_, NA_character_))
  expect_identical(classified$best_effective_marker_count, c(11L, 21L, 32L, 42L))

  best_index <- c(1L, 1L, 3L, 2L)
  best_alternative_index <- c(3L, 1L, 3L, 3L)
  for (ii in seq_len(nrow(ref_sibs))) {
    recorded_index <- match(ref_sibs$family_id[[ii]], family_ids)
    log_prior <- rep(log(0.05 / 2), 3L)
    log_prior[[recorded_index]] <- log(0.95)
    expected <- exp(c(log_bf[ii, ], 0) + log_prior)
    expected <- expected / sum(expected)
    expect_equal(classified$recorded_family_posterior[[ii]], expected[[recorded_index]])
    expect_equal(classified$best_posterior[[ii]], expected[[best_index[[ii]]]])
    expect_equal(classified$unknown_posterior[[ii]], expected[[3L]])
    expect_equal(classified$best_log_bf[[ii]], c(log_bf[ii, ], 0)[[best_index[[ii]]]])
    expect_equal(
      classified$best_alternative_log_bf[[ii]],
      c(log_bf[ii, ], 0)[[best_alternative_index[[ii]]]]
    )
    expect_equal(sum(expected), 1)
  }
})

test_that("a single registered family named UNKNOWN retains its background alternative", {
  ref_sibs <- data.frame(individual_id = "A", family_id = "UNKNOWN", weight = 1)
  log_bf <- matrix(5, nrow = 1L, dimnames = list("A", "UNKNOWN"))
  classified <- .classify_ref_sib_scores(
    ref_sibs = ref_sibs,
    log_bf_matrix = log_bf,
    effective_marker_count = matrix(10L, nrow = 1L, dimnames = dimnames(log_bf)),
    peer_count = 2L,
    parent_count = 2L,
    ref_sib_mislabel_prior = 0.05,
    tau_ref_sib_bf = 0,
    tau_ref_sib_gap_bf = 0,
    min_ref_sib_posterior = 0.5,
    min_effective_markers = 1L
  )

  expected_unknown <- 1 / (1 + 0.95 / 0.05 * exp(5))
  expect_identical(classified$best_hypothesis, "UNKNOWN")
  expect_identical(classified$best_alternative, "UNKNOWN")
  expect_identical(classified$best_alternative_type, "background")
  expect_equal(classified$unknown_posterior, expected_unknown)
  expect_equal(classified$recorded_family_posterior + classified$unknown_posterior, 1)
  expect_identical(classified$status, "CONFIRMED")
})

test_that("closest confusing family keeps a registered family named UNKNOWN", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 150,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 10201
  ))
  parents <- sim$parents
  ref_sibs <- sim$ref_sibs
  parents$family_id[parents$family_id == "FAM001"] <- "UNKNOWN"
  ref_sibs$family_id[ref_sibs$family_id == "FAM001"] <- "UNKNOWN"
  moved <- which(ref_sibs$family_id == "UNKNOWN")[[1L]]
  ref_sibs$family_id[[moved]] <- "FAM002"

  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    ref_sibs,
    min_effective_markers = 20L
  ))

  expect_identical(ref_check$ref_sibs$status[[moved]], "MISASSIGNED")
  expect_identical(ref_check$ref_sibs$suggested_family[[moved]], "UNKNOWN")
  expect_identical(
    ref_check$families$closest_confusing_family[ref_check$families$family_id == "FAM002"],
    "UNKNOWN"
  )
  expect_false("best_alternative_type" %in% names(ref_check$ref_sibs))
})

test_that("registered parent ref_check validates only candidate states actually read", {
  genotype <- rbind(
    S = c(0, 2),
    D = c(0, 2),
    A1 = c(0, 2),
    A2 = c(0, 2)
  )
  colnames(genotype) <- c("m1", "m2")
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = "F1",
    sire_id = "S",
    dam_id = "D",
    stringsAsFactors = FALSE
  )
  ref_sibs <- .prepare_ref_sibs(data.frame(
    individual_id = c("A1", "A2"),
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  ), genotype)
  run_check <- function(genotype) {
    suppressMessages(.check_parent_records(
      genotype = genotype,
      parent_entries = .normalize_parents(parents, genotype),
      ref_sibs = ref_sibs,
      ref_sib_check = NULL,
      population_af = c(0, 1),
      error_rate = c(0, 0),
      parent_error_prior = 0.01,
      tau_parent_bf = log(100),
      tau_bundle_bf = log(10),
      min_parent_posterior = 0.5,
      min_effective_markers = 1L,
      min_parent_support = 2L,
      max_parent_pairs = 100L,
      ref_sib_contamination = 0,
      ref_sib_mislabel_prior = 0.05,
      max_bundle_states = 4096L
    ))
  }

  ref_check <- run_check(genotype)
  expect_identical(ref_check$family_id, "F1")
  expect_identical(ref_check$candidate_count, 4L)
  expect_identical(ref_check$bundle_effective_marker_count, 2L)
  expect_equal(ref_check$recorded_loglik, 0, tolerance = 1e-15)
  expect_equal(ref_check$bundle_log_bf, 0, tolerance = 1e-15)

  invalid <- genotype
  invalid["S", "m1"] <- 1
  expect_error(
    run_check(invalid),
    "Family evidence has zero probability.*BUNDLE_CACHE.*m1"
  )
})

test_that("parent search pools and plans exclude all-NA genetic evidence", {
  genotype <- rbind(
    S0 = rep(NA_real_, 3L),
    D0 = rep(NA_real_, 3L),
    S1 = rep(0, 3L),
    D1 = rep(2, 3L),
    SX = rep(1, 3L),
    DX = rep(1, 3L)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  entries <- list(
    F0 = list(
      family_id = "F0", sire_id = "S0", dam_id = "D0",
      sire_geno = genotype["S0", ], dam_geno = genotype["D0", ]
    ),
    F1 = list(
      family_id = "F1", sire_id = "S1", dam_id = "D1",
      sire_geno = genotype["S1", ], dam_geno = genotype["D1", ]
    ),
    F2 = list(
      family_id = "F2", sire_id = "S1", dam_id = "D0",
      sire_geno = genotype["S1", ], dam_geno = genotype["D0", ]
    )
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      parent_id = c("S0", "D0", "SX", "DX"),
      role = c("SIRE", "DAM", "SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  pools <- .parent_search_pools(entries, catalog)
  expect_identical(names(pools$sire), c("S1", "SX"))
  expect_identical(names(pools$dam), c("D1", "DX"))

  zero <- .parent_candidate_plan(entries$F0, pools$sire, pools$dam)
  one <- .parent_candidate_plan(entries$F2, pools$sire, pools$dam)
  two <- .parent_candidate_plan(entries$F1, pools$sire, pools$dam)
  expect_true(is.na(zero$recorded_side))
  expect_false(zero$completion)
  expect_identical(one$recorded_side, "sire")
  expect_true(one$completion)
  expect_identical(one$sources[[2L]]$sire_id, "S1")
  expect_identical(two$recorded_side, "sire")
  expect_false(two$completion)
})
