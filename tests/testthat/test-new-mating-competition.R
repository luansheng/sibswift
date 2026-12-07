testthat::skip_on_cran()
# test-new-mating-competition.R — X-node formal candidate competition (§4.6.2)

.new_mating_child <- function(sire, dam) {
  stats::rbinom(length(sire), 1L, sire / 2) +
    stats::rbinom(length(dam), 1L, dam / 2)
}

# realzz-7046/7047 topology: registered families F1 = S1 x D1, F2 = S2 x D2,
# F3 = S3 x D3 (single reference sibling), F4 = reference-sibling-only (0P+1O); the true parents of
# T_CROSS (SX x D1) are unregistered but SX is in the candidate catalog.
.new_mating_scenario <- function(seed = 7047L, n_markers = 400L,
                                 n_decoy_sires = 0L) {
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  parent_ids <- c("S1", "D1", "S2", "D2", "S3", "D3", "SX", "S4", "D4")
  parent_geno <- matrix(
    stats::rbinom(length(parent_ids) * n_markers, 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  test_geno <- rbind(
    T_CROSS = .new_mating_child(parent_geno["SX", ], parent_geno["D1", ]),
    T_F1 = .new_mating_child(parent_geno["S1", ], parent_geno["D1", ]),
    T_F2 = .new_mating_child(parent_geno["S2", ], parent_geno["D2", ])
  )
  ref_sib_geno <- rbind(
    A1 = .new_mating_child(parent_geno["S1", ], parent_geno["D1", ]),
    A2 = .new_mating_child(parent_geno["S2", ], parent_geno["D2", ]),
    A3 = .new_mating_child(parent_geno["S3", ], parent_geno["D3", ]),
    A4 = .new_mating_child(parent_geno["S4", ], parent_geno["D4", ])
  )
  genotype <- rbind(parent_geno, test_geno, ref_sib_geno)
  decoy_ids <- character(0)
  if (n_decoy_sires > 0L) {
    decoy_ids <- paste0("SD", seq_len(n_decoy_sires))
    decoy_geno <- matrix(
      stats::rbinom(n_decoy_sires * n_markers, 2L, 0.5),
      nrow = n_decoy_sires,
      dimnames = list(decoy_ids, marker_ids)
    )
    genotype <- rbind(genotype, decoy_geno)
  }
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2", "F3", "F4"),
    sire_id = c("S1", "S2", "S3", NA),
    dam_id = c("D1", "D2", "D3", NA),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3", "A4"),
    family_id = c("F1", "F2", "F3", "F4"),
    stringsAsFactors = FALSE
  )
  catalog_ids <- c(parent_ids, decoy_ids)
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = catalog_ids,
      role = ifelse(catalog_ids %in% c("D1", "D2", "D3", "D4"), "DAM", "SIRE"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    candidates = candidates,
    test_ids = c("T_CROSS", "T_F1", "T_F2"),
    population_af = rep(0.5, n_markers)
  )
}

.new_mating_assign <- function(scenario, ..., candidate_parents = scenario$candidates,
                               control = list()) {
  control <- utils::modifyList(
    list(min_effective_markers = 50L, store_full_matrices = TRUE),
    control
  )
  suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                     ref_sibs, test_ids = scenario$test_ids, candidate_parents = candidate_parents,
                   population_af = scenario$population_af, ..., control = control))
}

test_that("an unregistered true pair wins as REJECT + new_mating_candidate with parent IDs", {
  scenario <- .new_mating_scenario()
  result <- .new_mating_assign(scenario)
  row <- result$assignment[result$assignment$individual_id == "T_CROSS", ]

  expect_identical(row$status, "REJECT")
  expect_identical(row$assigned_family, "REJECT")
  expect_identical(row$reject_reason, "new_mating_candidate;")
  expect_identical(row$assigned_node_type, "new_mating_candidate")
  expect_identical(row$top1_family, "VIRTUAL:SXxD1")
  expect_identical(row$cross_sire_id, "SX")
  expect_identical(row$cross_dam_id, "D1")
  expect_identical(row$cross_reference_class, "UNVERIFIED")
  expect_true(is.finite(row$cross_vs_unknown_log_bf))
  expect_gte(row$cross_vs_unknown_log_bf, result$params$tau_known_bf)
  expect_true(is.finite(row$registered_gap_log_bf))
  expect_true(is.finite(row$pair_gap_log_bf))
  expect_equal(
    row$pair_gap_corrected_log_bf,
    row$pair_gap_log_bf - log(result$params$n_mating_candidates_examined)
  )
  expect_identical(row$n_candidate_support, 1L)
  expect_false(row$cohort_supported)
  expect_identical(result$params$n_mating_candidates_examined, 17L)

  summary_row <- result$new_mating_candidates$individual[
    result$new_mating_candidates$individual$individual_id == "T_CROSS",
  ]
  expect_identical(summary_row$proposed_family_id, "VIRTUAL:SXxD1")
  expect_true(summary_row$clean_new_mating_candidate)
  expect_equal(summary_row$conflict_rate, 0, tolerance = 1e-8)
  candidate_row <- result$new_mating_candidates$candidates[
    result$new_mating_candidates$candidates$proposed_family_id == "VIRTUAL:SXxD1",
  ]
  expect_identical(candidate_row$n_candidate_support, 1L)
  expect_identical(
    unlist(candidate_row$supporting_individual_ids),
    "T_CROSS"
  )
})

test_that("a fixed ceiling applies to registered and unregistered pairs", {
  scenario <- .new_mating_scenario()
  default <- .new_mating_assign(scenario)
  strict <- .new_mating_assign(scenario, control = list(max_conflict = 0.01))

  expect_null(default$params$max_conflict)
  expect_identical(default$params$cross_conflict_calibration$method, "marker_error_tail")
  expect_identical(strict$params$max_conflict, 0.01)
  expect_identical(strict$params$cross_max_conflict, 0.01)
  expect_identical(strict$params$conflict_mode, "fixed_ceiling")
  expect_identical(strict$params$conflict_calibration$method, "fixed_ceiling")
  expect_identical(strict$params$cross_conflict_calibration$method, "fixed_ceiling")

  ceiling_one <- .new_mating_assign(scenario, control = list(max_conflict = 1))
  expect_identical(ceiling_one$params$conflict_mode, "fixed_ceiling")
  expect_identical(ceiling_one$params$conflict_calibration$method, "fixed_ceiling")
  expect_false(anyNA(ceiling_one$assignment$conflict_flag[
    ceiling_one$assignment$individual_id == "T_F1"
  ]))
})

test_that("a frozen ref_check built from the same catalog can be co-passed", {
  scenario <- .new_mating_scenario()
  ref_check <- suppressMessages(check_reference_records(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    candidate_parents = scenario$candidates,
    population_af = scenario$population_af,
    min_effective_markers = 50L
  ))
  one_shot <- .new_mating_assign(scenario)
  reused <- .new_mating_assign(scenario, reference_check = ref_check)

  expect_identical(one_shot$assignment, reused$assignment)
  expect_identical(
    one_shot$new_mating_candidates,
    reused$new_mating_candidates
  )

  # An ref_check built without the catalog cannot be paired with one afterwards.
  no_catalog <- suppressMessages(check_reference_records(
    genotype = scenario$genotype,
    parents = scenario$parents,
    ref_sibs = scenario$ref_sibs,
    population_af = scenario$population_af,
    min_effective_markers = 50L
  ))
  expect_error(
    .new_mating_assign(scenario, reference_check = no_catalog),
    "does not record the source of a full candidate catalog"
  )
})

test_that("registered-family winners are unchanged and X nodes join top-k and the gap", {
  scenario <- .new_mating_scenario()
  with_catalog <- .new_mating_assign(scenario)
  baseline <- .new_mating_assign(scenario, candidate_parents = NULL)

  for (test_id in c("T_F1", "T_F2")) {
    new_row <- with_catalog$assignment[
      with_catalog$assignment$individual_id == test_id,
    ]
    old_row <- baseline$assignment[
      baseline$assignment$individual_id == test_id,
    ]
    expect_identical(new_row$status, "ASSIGNED")
    expect_identical(new_row$assigned_family, old_row$assigned_family)
    expect_identical(new_row$assigned_node_type, "registered_cross")
  }

  # The old (catalog-less) decision for the shared-dam test is preserved.
  old_cross <- baseline$assignment[
    baseline$assignment$individual_id == "T_CROSS",
  ]
  expect_false(old_cross$assigned_node_type == "new_mating_candidate")
  expect_false(grepl(
    "new_mating_candidate",
    old_cross$reject_reason,
    fixed = TRUE
  ))
  expect_null(baseline$new_mating_candidates)

  # X nodes are competitors in the score matrix, top-k, and gap denominator.
  expect_true("VIRTUAL:SXxD1" %in% colnames(with_catalog$score_matrix))
  topk_families <- with_catalog$topk$T_CROSS$family_id
  expect_identical(topk_families[[1L]], "VIRTUAL:SXxD1")
  cross_row <- with_catalog$assignment[
    with_catalog$assignment$individual_id == "T_CROSS",
  ]
  expect_equal(
    cross_row$family_gap_log_score,
    cross_row$top1_score - cross_row$top2_score
  )
  expect_false(any(with_catalog$assignment$assigned_family %in%
    grep("^VIRTUAL:", colnames(with_catalog$score_matrix), value = TRUE)))
})

test_that("the multiplicity correction shrinks the pair gap and can be switched off", {
  base <- .new_mating_scenario(seed = 91L)
  enlarged <- .new_mating_scenario(seed = 91L, n_decoy_sires = 5L)

  base_result <- .new_mating_assign(base)
  base_row <- base_result$assignment[
    base_result$assignment$individual_id == "T_CROSS",
  ]
  big <- .new_mating_assign(enlarged)
  big_row <- big$assignment[big$assignment$individual_id == "T_CROSS", ]
  off_row <- .new_mating_assign(
    enlarged,
    control = list(cross_multiplicity_correction = "none")
  )$assignment[1L, ]

  expect_gt(
    big$params$n_mating_candidates_examined,
    base_result$params$n_mating_candidates_examined
  )
  expect_identical(big_row$top1_family, "VIRTUAL:SXxD1")
  expect_identical(big_row$reject_reason, "new_mating_candidate;")
  # Same evidence: the raw pair gap is stable, the corrected gap shrinks.
  expect_equal(big_row$pair_gap_log_bf, base_row$pair_gap_log_bf)
  expect_lt(
    big_row$pair_gap_corrected_log_bf,
    base_row$pair_gap_corrected_log_bf
  )
  expect_equal(
    big_row$pair_gap_corrected_log_bf,
    big_row$pair_gap_log_bf -
      log(big$params$n_mating_candidates_examined)
  )
  expect_equal(
    base_row$pair_gap_corrected_log_bf,
    base_row$pair_gap_log_bf -
      log(base_result$params$n_mating_candidates_examined)
  )
  # Switching the correction off restores the uncorrected threshold.
  expect_equal(off_row$pair_gap_corrected_log_bf, off_row$pair_gap_log_bf)
  expect_gt(
    off_row$pair_gap_corrected_log_bf,
    big_row$pair_gap_corrected_log_bf
  )
  expect_identical(off_row$reject_reason, "new_mating_candidate;")
})

test_that("X nodes never produce ASSIGNED even with decisive evidence", {
  scenario <- .new_mating_scenario()
  result <- .new_mating_assign(
    scenario,
    control = list(tau_known_bf = 0, tau_gap_bf = 0)
  )

  x_rows <- result$assignment[
    result$assignment$assigned_node_type == "new_mating_candidate",
  ]
  expect_gt(nrow(x_rows), 0L)
  expect_true(all(x_rows$status == "REJECT"))
  expect_true(all(x_rows$assigned_family == "REJECT"))
  virtual_ids <- grep("^VIRTUAL:", colnames(result$score_matrix), value = TRUE)
  expect_false(any(result$assignment$assigned_family %in% virtual_ids))
  expect_true(all(
    result$assignment$assigned_node_type[
      result$assignment$status == "ASSIGNED"
    ] == "registered_cross"
  ))
})

test_that("single-reference-sibling families report provisional parent pairs with full fields", {
  scenario <- .new_mating_scenario()
  result <- .new_mating_assign(scenario)
  pairs <- result$provisional_parent_pairs

  expect_true(all(c(
    "family_id",
    "sire_id",
    "dam_id",
    "source",
    "best_vs_second_log_bf",
    "multiplicity_penalty_log_bf",
    "best_vs_second_corrected_log_bf",
    "conflict_rate",
    "n_examined"
  ) %in% names(pairs)))
  # R3f (option B): F4 (0P+1O) no longer enters provisional scoring, so its
  # cross-scan pair is not produced at the assignment level.
  expect_setequal(pairs$family_id, c("F1", "F2", "F3"))

  check_row <- pairs[pairs$family_id == "F3", ]
  expect_identical(check_row$source, "check_parent_search")
  expect_identical(check_row$sire_id, "S3")
  expect_identical(check_row$dam_id, "D3")
  expect_true(is.finite(check_row$best_vs_second_log_bf))
  expect_equal(check_row$conflict_rate, 0, tolerance = 1e-8)
  expect_equal(
    check_row$best_vs_second_corrected_log_bf,
    check_row$best_vs_second_log_bf - log(check_row$n_examined)
  )
})

test_that("the compiled backend matches the pure-R oracle under cross competition", {
  scenario <- .new_mating_scenario(n_markers = 200L)
  columns <- c(
    "individual_id", "status", "reject_reason", "assigned_node_type",
    "top1_family", "cross_sire_id", "cross_dam_id", "n_candidate_support",
    "cohort_supported"
  )
  reference <- .new_mating_assign(scenario, backend = "R")
  compiled <- .new_mating_assign(scenario, backend = "cpp")

  expect_identical(
    compiled$assignment[, columns],
    reference$assignment[, columns]
  )
  expect_equal(
    compiled$score_matrix,
    reference$score_matrix,
    tolerance = 1e-8
  )
  expect_equal(
    compiled$assignment$pair_gap_log_bf,
    reference$assignment$pair_gap_log_bf,
    tolerance = 1e-8
  )
  expect_identical(
    compiled$params$n_mating_candidates_examined,
    reference$params$n_mating_candidates_examined
  )
})

test_that("no candidate_parents means no cross competition and no structure change", {
  scenario <- .new_mating_scenario()
  result <- .new_mating_assign(scenario, candidate_parents = NULL)

  expect_null(result$new_mating_candidates)
  expect_null(result$provisional_parent_pairs)
  expect_null(result$params$n_mating_candidates_examined)
  expect_false("cross_sire_id" %in% names(result$assignment))
  expect_false(any(grepl("^VIRTUAL:", colnames(result$score_matrix))))
  expect_true(all(
    result$assignment$assigned_node_type == "registered_cross"
  ))
})

test_that("cross competition validates its inputs explicitly", {
  scenario <- .new_mating_scenario()
  expect_error(
    .new_mating_assign(scenario, refinement = "joint"),
    "unused argument"
  )
  one_family <- scenario$parents[scenario$parents$family_id == "F1", ]
  registered_only <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("S1", "D1"),
      role = c("SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = scenario$genotype
  )
  empty <- suppressMessages(assign_families(scenario$genotype, parents = one_family, ref_sibs = scenario$
                              ref_sibs[scenario$ref_sibs$family_id == "F1", ], test_ids = "T_F1",
                            candidate_parents = registered_only, population_af = scenario$population_af,
                            control = list(min_effective_markers = 50L)))
  expect_identical(empty$params$n_mating_candidates_examined, 0L)
  expect_null(empty$new_mating_candidates)
  expect_false("cross_sire_id" %in% names(empty$assignment))
})

# ============================================================================
# Empty candidate pools (BUG-1 regression): one-sided or empty pools must
# short-circuit to zero examined candidates instead of fabricating an all-NA
# phantom candidate through the pair key.
# ============================================================================

.one_sided_pool_scenario <- function(seed = 12011L, n_markers = 400L,
                                     kept_role = c("dam", "sire")) {
  kept_role <- match.arg(kept_role)
  set.seed(seed)
  marker_ids <- paste0("M", seq_len(n_markers))
  random_row <- function() stats::rbinom(n_markers, 2L, 0.5)
  kept1 <- random_row()
  kept2 <- random_row()
  kept3 <- random_row()
  unsampled1 <- random_row()
  unsampled2 <- random_row()
  genotype <- rbind(
    P1 = kept1,
    P2 = kept2,
    P3 = kept3,
    A1 = .new_mating_child(unsampled1, kept1),
    A2 = .new_mating_child(unsampled1, kept1),
    A3 = .new_mating_child(unsampled2, kept2),
    A4 = .new_mating_child(unsampled2, kept2),
    T1 = .new_mating_child(unsampled1, kept1),
    T2 = .new_mating_child(unsampled2, kept2),
    T_UNREL = random_row()
  )
  colnames(genotype) <- marker_ids
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = if (kept_role == "sire") c("P1", "P2") else NA_character_,
    dam_id = if (kept_role == "dam") c("P1", "P2") else NA_character_,
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3", "A4"),
    family_id = c("F1", "F1", "F2", "F2"),
    stringsAsFactors = FALSE
  )
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("P1", "P2", "P3"),
      role = rep(if (kept_role == "dam") "DAM" else "SIRE", 3L),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  list(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    candidates = candidates,
    test_ids = c("T1", "T2", "T_UNREL"),
    population_af = rep(0.5, n_markers)
  )
}

.one_sided_pool_assign <- function(scenario) {
  suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                     ref_sibs, test_ids = scenario$test_ids, candidate_parents = scenario$
                     candidates, population_af = scenario$population_af, control = list(
                     min_effective_markers = 50L)))
}

.expect_empty_cross_comp <- function(result) {
  testthat::expect_identical(result$params$n_mating_candidates_examined, 0L)
  testthat::expect_null(result$new_mating_candidates)
  testthat::expect_null(result$provisional_parent_pairs)
  testthat::expect_false(any(grepl("^VIRTUAL:", colnames(result$score_matrix))))
  testthat::expect_false(any(
    result$assignment$assigned_node_type == "new_mating_candidate"
  ))
}

test_that("the pair key is length-stable on empty inputs", {
  expect_identical(
    .reg_parent_pair_key(character(0), character(0)),
    character(0)
  )
  expect_identical(.reg_parent_pair_key("S1", "D1"), "S1xD1")

  empty_sire <- .reg_cross_candidates(
    .empty_parent_records(),
    data.frame(
      parent_id = "D1",
      role = "dam",
      stringsAsFactors = FALSE
    ),
    list()
  )
  expect_identical(nrow(empty_sire), 0L)
  expect_true(all(c(
    "proposed_family_id", "sire_id", "dam_id", "candidate_reference_class"
  ) %in% names(empty_sire)))
})

test_that("an empty sire pool (bpdata-like) returns zero candidates, no X nodes", {
  scenario <- .one_sided_pool_scenario(kept_role = "dam")
  result <- .one_sided_pool_assign(scenario)

  .expect_empty_cross_comp(result)
  assignment <- result$assignment[
    match(scenario$test_ids, result$assignment$individual_id),
  ]
  expect_identical(assignment$status[1:2], c("ASSIGNED", "ASSIGNED"))
  expect_identical(assignment$assigned_family[1:2], c("F1", "F2"))
  expect_identical(assignment$status[[3L]], "REJECT")
})

test_that("an empty dam pool returns zero candidates, no X nodes", {
  scenario <- .one_sided_pool_scenario(kept_role = "sire")
  result <- .one_sided_pool_assign(scenario)

  .expect_empty_cross_comp(result)
  assignment <- result$assignment[
    match(scenario$test_ids, result$assignment$individual_id),
  ]
  expect_identical(assignment$status[1:2], c("ASSIGNED", "ASSIGNED"))
  expect_identical(assignment$assigned_family[1:2], c("F1", "F2"))
  expect_identical(assignment$status[[3L]], "REJECT")
})

test_that("both pools empty (ungenotyped catalog) with reference-sibling-only families is safe", {
  set.seed(33L)
  n_markers <- 400L
  marker_ids <- paste0("M", seq_len(n_markers))
  sire <- stats::rbinom(n_markers, 2L, 0.5)
  dam <- stats::rbinom(n_markers, 2L, 0.5)
  genotype <- rbind(
    A1 = .new_mating_child(sire, dam),
    A2 = .new_mating_child(sire, dam),
    A3 = .new_mating_child(sire, dam),
    T1 = .new_mating_child(sire, dam),
    T_UNREL = stats::rbinom(n_markers, 2L, 0.5),
    GX1 = rep(NA_real_, n_markers),
    GX2 = rep(NA_real_, n_markers)
  )
  colnames(genotype) <- marker_ids
  storage.mode(genotype) <- "numeric"
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2", "A3"),
    family_id = "F1",
    stringsAsFactors = FALSE
  )
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c("GX1", "GX2"),
      role = c("SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )
  result <- suppressMessages(assign_families(genotype, parents = NULL, ref_sibs = ref_sibs, test_ids = c(
                               "T1", "T_UNREL"), candidate_parents = catalog, population_af = rep(0.5,
                               n_markers), control = list(min_effective_markers = 50L)))

  .expect_empty_cross_comp(result)
  assignment <- result$assignment[
    match(c("T1", "T_UNREL"), result$assignment$individual_id),
  ]
  expect_identical(assignment$status[[1L]], "ASSIGNED")
  expect_identical(assignment$assigned_family[[1L]], "F1")
  expect_identical(assignment$status[[2L]], "REJECT")
})

test_that("non-empty pools still produce X candidates (control)", {
  scenario <- .new_mating_scenario()
  result <- .new_mating_assign(scenario)

  expect_identical(result$params$n_mating_candidates_examined, 17L)
  expect_true(any(grepl("^VIRTUAL:", colnames(result$score_matrix))))
  expect_false(is.null(result$new_mating_candidates))
  row <- result$assignment[result$assignment$individual_id == "T_CROSS", ]
  expect_identical(row$top1_family, "VIRTUAL:SXxD1")
  expect_identical(row$assigned_node_type, "new_mating_candidate")
})

test_that("X/L node columns are slimmed by default and restorable in full", {
  scenario <- .new_mating_scenario()
  slim <- suppressMessages(assign_families(scenario$genotype, parents = scenario$parents, ref_sibs = scenario$
                             ref_sibs, test_ids = scenario$test_ids, candidate_parents = scenario$
                             candidates, population_af = scenario$population_af, control = list(
                             min_effective_markers = 50L)))
  full <- .new_mating_assign(scenario)

  expect_identical(slim$params$store_full_matrices, FALSE)
  expect_identical(full$params$store_full_matrices, TRUE)
  expect_false(any(grepl("^VIRTUAL:", colnames(slim$score_matrix))))
  expect_true(any(grepl("^VIRTUAL:", colnames(full$score_matrix))))
  registered_ids <- colnames(slim$score_matrix)
  expect_identical(
    registered_ids,
    colnames(full$score_matrix)[
      !grepl("^VIRTUAL:", colnames(full$score_matrix))
    ]
  )

  matrix_fields <- c(
    "conflict_matrix",
    "conflict_effective_marker_count",
    "ibs_matrix",
    "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix",
    "maternal_half_sib_loglik_matrix",
    "relation_gap_matrix",
    "relationship_alternative_loglik",
    "top_alternative_relationship",
    "top_alternative_family",
    "shared_parent_annotation",
    "effective_marker_count",
    "effective_block_count",
    "relationship_effective_marker_count",
    "conditional_score_matrix",
    "reliability_matrix",
    "score_matrix"
  )
  for (field in matrix_fields) {
    expect_identical(
      colnames(slim[[field]]),
      registered_ids,
      info = field
    )
    expect_identical(
      slim[[field]],
      full[[field]][, registered_ids, drop = FALSE],
      info = field
    )
  }

  expect_identical(slim$assignment, full$assignment)
  expect_identical(slim$topk, full$topk)
  expect_identical(slim$new_mating_candidates, full$new_mating_candidates)
  expect_identical(slim$provisional_parent_pairs, full$provisional_parent_pairs)
  expect_identical(slim$latent_parent_nodes, full$latent_parent_nodes)
  expect_identical(slim$reference_family_table, full$reference_family_table)
  expect_identical(slim$mode_table, full$mode_table)
})

test_that("X-node conflict values fill their placeholder columns and gate max_conflict", {
  scenario <- .new_mating_scenario()
  sire <- scenario$genotype["SX", ]
  dam <- scenario$genotype["D1", ]
  conflicted <- scenario$genotype["T_CROSS", ]
  homozygous <- which((sire == 0 & dam == 0) | (sire == 2 & dam == 2))
  flipped <- homozygous[seq_len(min(20L, length(homozygous)))]
  conflicted[flipped] <- 2 - conflicted[flipped]
  scenario$genotype["T_CROSS", ] <- conflicted

  full <- .new_mating_assign(scenario, control = list(max_conflict = 0))

  expect_identical(anyDuplicated(colnames(full$conflict_matrix)), 0L)
  expect_identical(
    anyDuplicated(colnames(full$conflict_effective_marker_count)),
    0L
  )
  expect_identical(colnames(full$conflict_matrix), colnames(full$score_matrix))
  expect_identical(
    colnames(full$conflict_effective_marker_count),
    colnames(full$score_matrix)
  )

  x_id <- "VIRTUAL:SXxD1"
  x_conflict <- full$conflict_matrix["T_CROSS", x_id]
  expect_true(is.finite(x_conflict))
  expect_gt(x_conflict, 0)

  row <- full$assignment[full$assignment$individual_id == "T_CROSS", ]
  expect_identical(row$top1_family, x_id)
  expect_match(row$reject_reason, "conflict_too_high", fixed = TRUE)

  summary_row <- full$new_mating_candidates$individual[
    full$new_mating_candidates$individual$individual_id == "T_CROSS",
  ]
  expect_identical(nrow(summary_row), 1L)
  expect_false(summary_row$clean_new_mating_candidate)
  expect_equal(summary_row$conflict_rate, x_conflict)
})

test_that("checked-out registered parents never re-enter the X pool from the catalog", {
  set.seed(3307L)
  marker_ids <- paste0("M", seq_len(20L))
  parent_ids <- c("S1", "D1", "S2", "D2", "S3", "D3", "SN", "DN")
  genotype <- matrix(
    stats::rbinom(length(parent_ids) * length(marker_ids), 2L, 0.5),
    nrow = length(parent_ids),
    dimnames = list(parent_ids, marker_ids)
  )
  parents <- make_parents_object(genotype, data.frame(
    family_id = c("F1", "F2", "F3"),
    sire_id = c("S1", "S2", "S3"),
    dam_id = c("D1", "D2", "D3"),
    stringsAsFactors = FALSE
  ))
  parent_entries <- .normalize_parents(parents, genotype)
  parent_check <- data.frame(
    family_id = c("F1", "F2", "F3"),
    status = c("SUPPORTED", "CONTRADICTED", "POSSIBLE_ERROR"),
    stringsAsFactors = FALSE
  )
  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = parent_ids,
      role = ifelse(grepl("^S", parent_ids), "SIRE", "DAM"),
      stringsAsFactors = FALSE
    ),
    genotype = genotype
  )

  pool <- .cross_candidate_pool(
    genotype = genotype,
    parent_entries = parent_entries,
    candidate_parents = candidates,
    parent_check = parent_check
  )

  # CONTRADICTED (F2) and flagged (F3) parents stay out of the pool even
  # though the catalog lists them; only genuinely unregistered individuals
  # (SN, DN) join as UNVERIFIED.
  expect_false(any(pool$parent_id %in% c("S2", "D2", "S3", "D3")))
  expect_true(all(c("S1", "D1") %in% pool$parent_id))
  expect_true(all(c("SN", "DN") %in% pool$parent_id))
  expect_identical(
    pool$reference_class[pool$parent_id %in% c("SN", "DN")],
    c("UNVERIFIED", "UNVERIFIED")
  )

  crosses <- .reg_cross_candidates(
    pool[pool$role == "sire", , drop = FALSE],
    pool[pool$role == "dam", , drop = FALSE],
    parent_entries
  )
  expect_false(any(crosses$sire_id %in% c("S2", "S3")))
  expect_false(any(crosses$dam_id %in% c("D2", "D3")))
  expect_true(any(crosses$sire_id == "SN" | crosses$dam_id == "DN"))
})

test_that("X-node alternatives combine registered, unsampled, and relative hypotheses", {
  scenario <- .new_mating_scenario()
  full <- .new_mating_assign(scenario)

  x_ids <- grep("^VIRTUAL:", colnames(full$score_matrix), value = TRUE)
  registered_ids <- setdiff(colnames(full$score_matrix), x_ids)
  expect_gt(length(x_ids), 0L)
  expect_false(length(x_ids) == length(registered_ids))

  x_candidates <- full$new_mating_candidates$candidates
  x_candidates <- x_candidates[match(x_ids, x_candidates$proposed_family_id), ]
  expect_false(anyNA(x_candidates$sire_id))
  expect_false(anyNA(x_candidates$dam_id))

  model <- .relative_parent_model(scenario$population_af, full$params$error_rate)
  allowed <- c(
    "PHS", "MHS", "U", "SIRE_ONLY", "DAM_ONLY",
    "SIRE_RELATIVE_PO_FS", "SIRE_RELATIVE_SECOND_DEGREE",
    "DAM_RELATIVE_PO_FS", "DAM_RELATIVE_SECOND_DEGREE"
  )
  n_reg <- length(registered_ids)

  for (ind in scenario$test_ids) {
    candidate <- c(
      full$paternal_half_sib_loglik_matrix[ind, registered_ids],
      full$maternal_half_sib_loglik_matrix[ind, registered_ids],
      full$background_loglik[[ind]]
    )
    candidate[is.na(candidate)] <- -Inf
    maximum <- max(candidate)
    winner <- if (is.finite(maximum)) {
      tolerance <- 128 * .Machine$double.eps * max(1, abs(maximum))
      which(candidate >= maximum - tolerance)[[1L]]
    } else {
      which(candidate == maximum)[[1L]]
    }
    base_relationship <- if (winner <= n_reg) {
      "PHS"
    } else if (winner <= 2L * n_reg) {
      "MHS"
    } else {
      "U"
    }
    base_family <- switch(
      base_relationship,
      PHS = registered_ids[[winner]],
      MHS = registered_ids[[winner - n_reg]],
      U = NA_character_
    )

    for (x in seq_along(x_ids)) {
      x_id <- x_ids[[x]]
      relative <- .relative_pair_loglik(
        scenario$genotype[x_candidates$sire_id[[x]], ],
        scenario$genotype[x_candidates$dam_id[[x]], ],
        scenario$genotype[ind, , drop = FALSE],
        model
      )
      values <- c(maximum, relative[1L, ])
      labels <- c(base_relationship, colnames(relative))
      families <- c(base_family, rep(NA_character_, ncol(relative)))
      values[is.na(values)] <- -Inf
      expected <- which.max(values)

      expect_identical(
        unname(full$top_alternative_relationship[ind, x_id]),
        labels[[expected]]
      )
      expect_identical(
        unname(full$top_alternative_family[ind, x_id]),
        families[[expected]]
      )
      expect_equal(
        unname(full$relationship_alternative_loglik[ind, x_id]),
        unname(values[[expected]])
      )
      expect_equal(
        unname(full$relation_gap_matrix[ind, x_id]),
        unname(full$predictive_loglik_matrix[ind, x_id] - values[[expected]])
      )
      expect_true(labels[[expected]] %in% allowed)
    }

    # PHS/MHS name a registered family; U and the one-parent/relative
    # alternatives carry no family. An X node is never its own alternative.
    relationships <- unname(full$top_alternative_relationship[ind, x_ids])
    families <- unname(full$top_alternative_family[ind, x_ids])
    expect_true(all(relationships %in% allowed))
    expect_false(any(families %in% x_ids, na.rm = TRUE))
    expect_true(all(is.na(
      families[!relationships %in% c("PHS", "MHS")]
    )))
    expect_true(all(
      families[relationships %in% c("PHS", "MHS")] %in% registered_ids
    ))
  }
})

test_that("an off-roster X sire's near-duplicate is flagged by default and rejected under strict caps", {
  # Replace 5% of the off-roster sire's calls in the candidate roster.
  scenario <- .new_mating_scenario(n_markers = 600L)
  set.seed(114L)
  relative <- scenario$genotype["SX", ]
  change <- sample.int(length(relative), round(0.05 * length(relative)))
  relative[change] <- sample(0:2, length(change), replace = TRUE)
  scenario$genotype <- rbind(scenario$genotype, SX_rel = relative)

  keep <- scenario$candidates$parent_id != "SX"
  roles <- data.frame(
    sample_id = c(scenario$candidates$parent_id[keep], "SX_rel"),
    role = c(scenario$candidates$role[keep], "SIRE"),
    stringsAsFactors = FALSE
  )
  scenario$candidates <- .build_candidate_parents(
    role_table = roles,
    genotype = scenario$genotype
  )

  default_res <- .new_mating_assign(scenario, error_rate = 0.001)
  default_row <- default_res$assignment[
    default_res$assignment$individual_id == "T_CROSS",
  ]
  default_cand <- default_res$new_mating_candidates$individual
  default_cand <- default_cand[
    default_cand$individual_id == "T_CROSS", ,
    drop = FALSE
  ]
  expect_identical(default_row$status, "REJECT")
  expect_match(default_row$reject_reason, "new_mating_candidate;", fixed = TRUE)
  expect_null(default_res$params$max_conflict)
  expect_identical(
    default_res$params$cross_conflict_calibration$method,
    "marker_error_tail"
  )
  expect_equal(nrow(default_cand), 1L)
  expect_false(isTRUE(default_cand$clean_new_mating_candidate))
  expect_identical(default_cand$review_reason, "CONFLICT_EXCESS")
  expect_gt(default_cand$conflict_rate, 0.01)

  for (policy in list(list(conflict_action = "reject"), list(max_conflict = 0.01))) {
    result <- .new_mating_assign(
      scenario,
      error_rate = 0.001,
      control = policy
    )
    row <- result$assignment[result$assignment$individual_id == "T_CROSS", ]

    expect_identical(row$status, "REJECT")
    expect_false(grepl("new_mating_candidate", row$reject_reason, fixed = TRUE))
    expect_match(
      row$reject_reason,
      "conflict_too_high|relative_parent_like|no_parent_pair_passes_absolute_gates"
    )
    candidate <- result$new_mating_candidates$individual
    candidate <- candidate[candidate$individual_id == "T_CROSS", ]
    if (nrow(candidate) > 0L) {
      expect_false(candidate$clean_new_mating_candidate)
    }
  }
})

test_that("strict conflict review checks registered families using their own conflict calibration", {
  scenario <- .new_mating_scenario(n_markers = 600L)
  # The registered offspring has about 6% Mendelian conflicts, below the fixed 0.1 ceiling.
  hom_both <- which(
    scenario$genotype["S1", ] == scenario$genotype["D1", ] &
      scenario$genotype["S1", ] %in% c(0, 2)
  )[seq_len(36L)]
  scenario$genotype["T_F1", hom_both] <- 2 - scenario$genotype["S1", hom_both]

  fit_default <- .new_mating_assign(scenario)
  fit_fixed <- .new_mating_assign(scenario, control = list(max_conflict = 0.1))
  fit_strict <- .new_mating_assign(scenario, control = list(conflict_action = "reject"))

  row_def <- fit_default$assignment[fit_default$assignment$individual_id == "T_F1", ]
  row_01 <- fit_fixed$assignment[fit_fixed$assignment$individual_id == "T_F1", ]
  row_strict <- fit_strict$assignment[fit_strict$assignment$individual_id == "T_F1", ]
  top1_conflict <- fit_default$topk[["T_F1"]]$conflict[[1L]]

  expect_null(fit_strict$params$max_conflict)
  expect_true(row_def$conflict_flag)
  expect_identical(fit_strict$params$conflict_calibration$method, "marker_error_tail")
  expect_lt(top1_conflict, 0.1)
  expect_identical(row_def$status, "ASSIGNED")
  expect_identical(row_def$assigned_family, "F1")
  expect_identical(row_01$status, "ASSIGNED")
  expect_identical(row_01$assigned_family, "F1")
  expect_identical(row_strict$status, "REJECT")
  expect_match(row_strict$reject_reason, "conflict_too_high;", fixed = TRUE)
})

test_that("strict conflict review works across bounded, screened, vector error, and parallel paths", {
  scenario <- .new_mating_scenario(n_markers = 200L)
  bounded <- .new_mating_assign(
    scenario,
    control = list(conflict_action = "reject", store_full_matrices = FALSE)
  )
  full <- .new_mating_assign(
    scenario,
    control = list(conflict_action = "reject", store_full_matrices = TRUE)
  )
  expect_null(bounded$params$max_conflict)
  expect_equal(bounded$params$max_conflict, full$params$max_conflict)
  expect_equal(bounded$assignment, full$assignment)
  expect_equal(
    bounded$new_mating_candidates$individual,
    full$new_mating_candidates$individual
  )

  vec_err <- .new_mating_assign(
    scenario,
    error_rate = rep(0.01, ncol(scenario$genotype)),
    control = list(conflict_action = "reject", store_full_matrices = FALSE)
  )
  expect_equal(vec_err$params$max_conflict, bounded$params$max_conflict)
  expect_equal(vec_err$assignment, bounded$assignment)

  screened <- withr::with_options(
    list(sibswift.x_scope = "screened"),
    .new_mating_assign(
      scenario,
      control = list(conflict_action = "reject", store_full_matrices = FALSE)
    )
  )
  expect_null(screened$params$max_conflict)
  expect_equal(screened$assignment$status, bounded$assignment$status)

  parallel_fit <- .new_mating_assign(
    scenario,
    n_cores = 2L,
    control = list(conflict_action = "reject", store_full_matrices = FALSE)
  )
  expect_equal(parallel_fit$params$max_conflict, bounded$params$max_conflict)
  expect_equal(parallel_fit$assignment, bounded$assignment)
})
