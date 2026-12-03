testthat::skip_on_cran()
# ============================================================================
# test-ref_check-record-downgrade.R — CONTRADICTED status and record-level minimal
# downgrade, replacing the previous whole-pair clearing of unverified parents
# ============================================================================

.downgrade_child <- function(sire, dam) {
  rbinom(length(sire), 1, sire / 2) + rbinom(length(sire), 1, dam / 2)
}

.downgrade_genotypes <- function(rows) {
  genotype <- do.call(rbind, rows)
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  genotype
}

.downgrade_ref_sibs <- function(ids, family_id = "F1") {
  data.frame(
    individual_id = ids,
    family_id = family_id,
    weight = 1,
    stringsAsFactors = FALSE
  )
}

.downgrade_check <- function(genotype, parents, ref_sibs, ...) {
  suppressMessages(check_reference_records(
    genotype,
    parents,
    ref_sibs,
    population_af = rep(0.5, ncol(genotype)),
    error_rate = 0.05,
    ref_sib_contamination = 0.05,
    min_effective_markers = 20,
    ...
  ))
}

.downgrade_case <- function(seed = 11, n_marker = 400L, n_ref_sibs = 2L) {
  set.seed(seed)
  true_sire <- rbinom(n_marker, 2, 0.5)
  true_dam <- rbinom(n_marker, 2, 0.5)
  wrong_sire <- rbinom(n_marker, 2, 0.5)
  wrong_dam <- rbinom(n_marker, 2, 0.5)
  ref_sib_ids <- paste0("A", seq_len(n_ref_sibs))
  rows <- c(
    list(WS = wrong_sire, WD = wrong_dam, S = true_sire, D = true_dam),
    stats::setNames(
      lapply(seq_len(n_ref_sibs), function(i) .downgrade_child(true_sire, true_dam)),
      ref_sib_ids
    )
  )
  list(
    genotype = .downgrade_genotypes(rows),
    ref_sib_ids = ref_sib_ids,
    true_sire = true_sire,
    true_dam = true_dam
  )
}

test_that("a recorded sire decisively beaten by an unsampled sire is CONTRADICTED and isolated", {
  case <- .downgrade_case()
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(case$genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids))

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "half_sib_missing_sire")
  expect_lt(ref_check$parents$recorded_posterior, 0.5)
  expect_true(ref_check$parents$isolated_sire)
  expect_false(ref_check$parents$isolated_dam)
  expect_equal(ref_check$parents$recorded_sire_id, "WS")
  expect_equal(ref_check$parents$recorded_dam_id, "D")

  frozen <- ref_check$checked_parents$F1
  expect_true(is.na(frozen$sire_id))
  expect_null(frozen$sire_geno)
  expect_equal(frozen$dam_id, "D")
  expect_false(is.null(frozen$dam_geno))

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+2O")
  expect_equal(family$downgraded_from, "2P+2O")
  expect_true(family$isolated_sire)
  expect_false(family$isolated_dam)
  expect_equal(family$n_usable_parents, 1L)
  expect_equal(family$status, "PASS")
  expect_true(family$assignment_ready)
})

test_that("a recorded dam decisively beaten by an unsampled dam is isolated symmetrically", {
  case <- .downgrade_case()
  parents <- data.frame(
    family_id = "F1", sire_id = "S", dam_id = "WD", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(case$genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids))

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "half_sib_missing_dam")
  expect_false(ref_check$parents$isolated_sire)
  expect_true(ref_check$parents$isolated_dam)

  frozen <- ref_check$checked_parents$F1
  expect_equal(frozen$sire_id, "S")
  expect_false(is.null(frozen$sire_geno))
  expect_true(is.na(frozen$dam_id))
  expect_null(frozen$dam_geno)

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+2O")
  expect_equal(family$downgraded_from, "2P+2O")
  expect_equal(family$status, "PASS")
  expect_true(family$assignment_ready)
})

test_that("a fully contradicted pair downgrades to 0P+kO and keeps the confirmed reference-sibling cluster", {
  case <- .downgrade_case(n_ref_sibs = 3L)
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "WD", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(case$genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids))

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "unsampled")
  expect_true(ref_check$parents$isolated_sire)
  expect_true(ref_check$parents$isolated_dam)

  frozen <- ref_check$checked_parents$F1
  expect_true(is.na(frozen$sire_id))
  expect_true(is.na(frozen$dam_id))
  expect_null(frozen$sire_geno)
  expect_null(frozen$dam_geno)

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+3O")
  expect_equal(family$downgraded_from, "2P+3O")
  expect_equal(family$n_usable_parents, 0L)
  expect_equal(family$status, "PASS")
  expect_true(family$assignment_ready)
  expect_equal(family$label_status, "REGISTERED_ONLY")
  expect_equal(ref_check$ref_sibs$status, rep("CONFIRMED", 3L))
})

test_that("a contradicted pair with only two reference siblings stays conservative at 0P+2O", {
  case <- .downgrade_case(n_ref_sibs = 2L)
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "WD", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(case$genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids))

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "unsampled")
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+2O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
})

test_that("a downgraded 1P+kO family assigns true offspring of the retained parent", {
  case <- .downgrade_case()
  genotype <- .downgrade_genotypes(c(
    list(WS = case$genotype["WS", ], D = case$genotype["D", ]),
    stats::setNames(
      lapply(1:2, function(i) case$genotype[paste0("A", i), ]),
      paste0("A", 1:2)
    ),
    list(
      T1 = .downgrade_child(case$true_sire, case$true_dam),
      T2 = .downgrade_child(case$true_sire, case$true_dam),
      U1 = rbinom(ncol(case$genotype), 2, 0.5)
    )
  ))
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  result <- suppressMessages(assign_families(genotype, parents, .downgrade_ref_sibs(c("A1", "A2")),
                             test_ids = c("T1", "T2", "U1"), population_af = rep(0.5, ncol(genotype)),
                             error_rate = 0.05, control = list(ref_sib_contamination = 0.05,
                               min_effective_markers = 20)))

  expect_equal(result$reference_check$parents$status, "CONTRADICTED")
  expect_equal(result$reference_check$families$reference_composition, "1P+2O")
  assignment <- result$assignment[match(c("T1", "T2", "U1"), result$assignment$individual_id), ]
  expect_equal(assignment$assigned_family[1:2], c("F1", "F1"))
  expect_equal(assignment$status[1:2], c("ASSIGNED", "ASSIGNED"))
  expect_equal(assignment$status[[3L]], "REJECT")
})

test_that("insufficient-evidence parent records are preserved as provisional instead of cleared", {
  set.seed(21)
  n_marker <- 400L
  dam <- rbinom(n_marker, 2, 0.5)
  sire <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(D = dam, A1 = .downgrade_child(sire, dam)))
  parents <- data.frame(
    family_id = "F1", sire_id = NA_character_, dam_id = "D", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(genotype, parents, .downgrade_ref_sibs("A1"))

  expect_equal(ref_check$parents$status, "INSUFFICIENT_INFORMATION")
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
  expect_true(family$provisional_parents)
  expect_false(family$isolated_sire || family$isolated_dam)
  expect_equal(family$reference_composition, "1P+1O")

  frozen <- ref_check$checked_parents$F1
  expect_equal(frozen$dam_id, "D")
  expect_false(is.null(frozen$dam_geno))

  trusted <- .downgrade_check(
    genotype, parents, .downgrade_ref_sibs("A1"),
    allow_unverified_parents = TRUE
  )
  trusted_family <- trusted$families[trusted$families$family_id == "F1", ]
  expect_equal(trusted_family$status, "PASS_UNVERIFIED")
  expect_true(trusted_family$assignment_ready)
  expect_false(trusted_family$provisional_parents)
})

test_that("a recorded pair that only fails the unsampled floor stays AMBIGUOUS and is preserved", {
  set.seed(4)
  n_marker <- 100L
  grand_sire <- rbinom(n_marker, 2, 0.5)
  grand_dam <- rbinom(n_marker, 2, 0.5)
  true_sire <- .downgrade_child(grand_sire, grand_dam)
  relative_sire <- .downgrade_child(grand_sire, grand_dam)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    REL = relative_sire,
    D = dam,
    A1 = .downgrade_child(true_sire, dam),
    A2 = .downgrade_child(true_sire, dam)
  ))
  parents <- data.frame(
    family_id = "F1", sire_id = "REL", dam_id = "D", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(genotype, parents, .downgrade_ref_sibs(c("A1", "A2")))

  # A full-sib of the unsampled true sire wins the relative posterior and only
  # fails the absolute unsampled floor; that is capped at AMBIGUOUS rather
  # than CONTRADICTED, so the records are preserved, not isolated.
  expect_equal(ref_check$parents$status, "AMBIGUOUS")
  expect_equal(ref_check$parents$best_alternative_type, "half_sib_missing_sire")
  expect_false(ref_check$parents$isolated_sire)
  expect_false(ref_check$parents$isolated_dam)

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$status, "AMBIGUOUS")
  expect_false(family$assignment_ready)
  expect_true(family$provisional_parents)
  expect_equal(family$reference_composition, "2P+2O")
  expect_true(is.na(family$downgraded_from))

  frozen <- ref_check$checked_parents$F1
  expect_equal(frozen$sire_id, "REL")
  expect_equal(frozen$dam_id, "D")
})

test_that("provisional parent records reach scoring through the static provisional channel", {
  set.seed(21)
  n_marker <- 400L
  dam <- rbinom(n_marker, 2, 0.5)
  sire <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    D = dam,
    A1 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam),
    T2 = .downgrade_child(sire, dam),
    T3 = .downgrade_child(sire, dam),
    U1 = rbinom(n_marker, 2, 0.5)
  ))
  parents <- data.frame(
    family_id = "F1", sire_id = NA_character_, dam_id = "D", stringsAsFactors = FALSE
  )
  result <- suppressMessages(assign_families(genotype, parents, .downgrade_ref_sibs("A1"), test_ids = c("T1",
                               "T2", "T3", "U1"), population_af = rep(0.5, n_marker), error_rate = 0.05,
                             control = list(ref_sib_contamination = 0.05, min_effective_markers = 20)))

  expect_equal(
    result$reference_family_table$joint_status,
    "STATIC_PROVISIONAL"
  )
  expect_false(is.null(result$reference_check$checked_parents$F1$dam_geno))
  assignment <- result$assignment[match(c("T1", "T2", "T3", "U1"), result$assignment$individual_id), ]
  expect_equal(assignment$status[1:3], rep("ASSIGNED", 3L))
  expect_equal(assignment$assigned_family[1:3], rep("F1", 3L))
  expect_equal(assignment$status[[4L]], "REJECT")
})

test_that("a specific genotyped alternative pair stays POSSIBLE_ERROR and keeps the pair quarantined", {
  case <- .downgrade_case()
  genotype <- .downgrade_genotypes(c(
    list(T = case$true_sire),
    list(WS = case$genotype["WS", ], D = case$genotype["D", ]),
    stats::setNames(
      lapply(case$ref_sib_ids, function(id) case$genotype[id, ]),
      case$ref_sib_ids
    )
  ))
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  candidates <- .build_candidate_parents(
    role_table = data.frame(sample_id = "T", role = "SIRE", stringsAsFactors = FALSE),
    genotype = genotype
  )
  ref_check <- .downgrade_check(
    genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids),
    candidate_parents = candidates
  )

  expect_equal(ref_check$parents$status, "POSSIBLE_ERROR")
  expect_equal(ref_check$parents$best_alternative_type, "alternative")
  expect_equal(ref_check$parents$best_alternative_sire, "T")
  expect_false(ref_check$parents$isolated_sire)
  expect_false(ref_check$parents$isolated_dam)
  expect_false("F1" %in% names(ref_check$checked_parents))

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$status, "FAIL")
  expect_false(family$assignment_ready)
  expect_true(is.na(family$downgraded_from))
  expect_true(ref_check$params$candidate_parents_used)
})

test_that("candidate_parents = NULL leaves the reference check identical and guards invalid combinations", {
  case <- .downgrade_case()
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  ref_sibs <- .downgrade_ref_sibs(case$ref_sib_ids)
  default_check <- .downgrade_check(case$genotype, parents, ref_sibs)
  null_check <- .downgrade_check(
    case$genotype, parents, ref_sibs, candidate_parents = NULL
  )

  expect_identical(default_check$parents, null_check$parents)
  expect_identical(default_check$families, null_check$families)
  expect_identical(default_check$checked_parents, null_check$checked_parents)
  expect_false(default_check$params$candidate_parents_used)

  candidates <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = "WS", role = "SIRE", stringsAsFactors = FALSE
    ),
    genotype = case$genotype
  )
  expect_error(
    suppressMessages(assign_families(case$genotype, parents, ref_sibs, test_ids = "A1",
                     reference_policy = "none", candidate_parents = candidates, control = list(
                       min_effective_markers = 20))),
    "candidate_parents"
  )
  # A supplied ref_check and a catalog may now be co-passed, but only when the
  # ref_check recorded that catalog as its source. This ref_check was built without
  # one, so the reuse check refuses it (design section 6.3.2).
  expect_error(
    suppressMessages(assign_families(case$genotype, parents, ref_sibs, test_ids = "S",
                     reference_check = default_check, candidate_parents = candidates, control = list(
                       min_effective_markers = 20))),
    "does not record the source of a full candidate catalog"
  )
})

test_that("candidate catalog conflicts with registered roles or genotypes abort loudly", {
  case <- .downgrade_case()
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  ref_sibs <- .downgrade_ref_sibs(case$ref_sib_ids)

  role_conflict <- .build_candidate_parents(
    role_table = data.frame(sample_id = "D", role = "SIRE", stringsAsFactors = FALSE),
    genotype = case$genotype
  )
  expect_error(
    .downgrade_check(case$genotype, parents, ref_sibs, candidate_parents = role_conflict),
    "conflict"
  )

  genotype_mismatch <- case$genotype
  genotype_mismatch["WS", ][[1L]] <- 2L - genotype_mismatch["WS", ][[1L]]
  mismatched <- structure(
    data.frame(parent_id = "WS", role = "SIRE", stringsAsFactors = FALSE),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = genotype_mismatch["WS", , drop = FALSE]
  )
  expect_error(
    .downgrade_check(case$genotype, parents, ref_sibs, candidate_parents = mismatched),
    "do not match"
  )
})

# ============================================================================
# 0P boundary configurations (R3f): conservative reference-sibling-only families and the
# safe provisional scoring channel
# ============================================================================

test_that("a strong 0P+3O full-sib cluster is ready and assigns true siblings", {
  set.seed(31)
  n_marker <- 400L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    A1 = .downgrade_child(sire, dam),
    A2 = .downgrade_child(sire, dam),
    A3 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam),
    U1 = rbinom(n_marker, 2, 0.5)
  ))
  ref_sibs <- .downgrade_ref_sibs(c("A1", "A2", "A3"))
  ref_check <- .downgrade_check(genotype, parents = NULL, ref_sibs)

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+3O")
  expect_equal(family$status, "PASS")
  expect_true(family$assignment_ready)
  expect_equal(family$genetic_status, "SUPPORTED")
  expect_equal(family$label_status, "REGISTERED_ONLY")

  result <- suppressMessages(assign_families(genotype, parents = NULL, ref_sibs, test_ids = c("T1", "U1"),
                             population_af = rep(0.5, n_marker), error_rate = 0.05, control = list(
                               ref_sib_contamination = 0.05, min_effective_markers = 20)))
  assignment <- result$assignment[
    match(c("T1", "U1"), result$assignment$individual_id), ,
    drop = FALSE
  ]
  expect_equal(assignment$status[[1L]], "ASSIGNED")
  expect_equal(assignment$assigned_family[[1L]], "F1")
  expect_equal(assignment$status[[2L]], "REJECT")
})

test_that("a medium-evidence 0P+3O cluster scores through the static provisional channel", {
  set.seed(14)
  n_marker <- 50L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    A1 = .downgrade_child(sire, dam),
    A2 = .downgrade_child(sire, dam),
    A3 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam)
  ))
  ref_sibs <- .downgrade_ref_sibs(c("A1", "A2", "A3"))
  ref_check <- suppressMessages(check_reference_records(
    genotype,
    parents = NULL,
    ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    min_effective_markers = 20
  ))

  # Informative but indecisive (not contradicted) sibling evidence is
  # information-limited at the family level, keeping the sibling diagnosis.
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+3O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_equal(family$genetic_status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
  expect_equal(family$label_status, "REGISTERED_ONLY")
  expect_equal(family$label_evidence_scope, "REGISTERED_RECORD_ONLY")
  expect_equal(ref_check$bundles$sibling_status, "AMBIGUOUS")

  mode <- classify_assignment_mode(genotype, parents = NULL, ref_sibs = ref_sibs)
  expect_equal(mode$mode, "ref_sib_only")

  result <- suppressMessages(assign_families(genotype, parents = NULL, ref_sibs, test_ids = "T1",
                               population_af = rep(0.5, n_marker), control = list(ref_sib_contamination = 0,
                                 min_effective_markers = 20)))
  expect_equal(result$reference_family_table$joint_status, "STATIC_PROVISIONAL")
  expect_true("F1" %in% colnames(result$score_matrix))
  expect_equal(result$mode_table$mode, "ref_sib_only")
  expect_true(result$assignment$status[[1L]] %in% c("ASSIGNED", "REJECT"))
})

test_that("a 0P+2O full-sib pair stays conservative and is not assignment-ready", {
  set.seed(33)
  n_marker <- 400L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    A1 = .downgrade_child(sire, dam),
    A2 = .downgrade_child(sire, dam)
  ))
  ref_check <- .downgrade_check(
    genotype,
    parents = NULL,
    .downgrade_ref_sibs(c("A1", "A2"))
  )

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+2O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
  expect_equal(family$label_status, "REGISTERED_ONLY")
})

test_that("a 0P+1O singleton stays registered-only", {
  set.seed(33)
  n_marker <- 400L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(A1 = .downgrade_child(sire, dam)))
  ref_check <- .downgrade_check(
    genotype,
    parents = NULL,
    .downgrade_ref_sibs("A1")
  )

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+1O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
  expect_equal(family$label_status, "REGISTERED_ONLY")
  expect_equal(family$label_evidence_scope, "REGISTERED_RECORD_ONLY")
})

# ============================================================================
# R3f (option B) scoring-channel regression: 0P+1O/2O never enters provisional
# scoring; 0P+kO needs k >= 3 safe reference siblings; the 1P+1O channel is unchanged
# ============================================================================

test_that("a recorded parent contradicted and stripped by the reference check does not count as known", {
  set.seed(41)
  n_marker <- 400L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  wrong_dam <- rbinom(n_marker, 2, 0.5)
  sire_2 <- rbinom(n_marker, 2, 0.5)
  dam_2 <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    WD = wrong_dam,
    A1 = .downgrade_child(sire, dam),
    A2 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam),
    B1 = .downgrade_child(sire_2, dam_2),
    B2 = .downgrade_child(sire_2, dam_2),
    B3 = .downgrade_child(sire_2, dam_2),
    T2 = .downgrade_child(sire_2, dam_2)
  ))
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c(NA_character_, NA_character_),
    dam_id = c("WD", NA_character_),
    stringsAsFactors = FALSE
  )
  ref_sibs <- rbind(
    .downgrade_ref_sibs(c("A1", "A2"), family_id = "F1"),
    .downgrade_ref_sibs(c("B1", "B2", "B3"), family_id = "F2")
  )
  ref_check <- .downgrade_check(genotype, parents, ref_sibs)
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(ref_check$parents$status[ref_check$parents$family_id == "F1"], "CONTRADICTED")
  expect_equal(family$reference_composition, "0P+2O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_false("F1" %in% names(ref_check$checked_parents))

  # The stripped dam leaves zero trusted parents, so the family is 0P+2O for
  # scoring eligibility and stays out of the provisional channel (g05 1025).
  result <- suppressMessages(assign_families(genotype, parents, ref_sibs, test_ids = c("T1", "T2"),
                             population_af = rep(0.5, n_marker), error_rate = 0.05, control = list(
                               ref_sib_contamination = 0.05, min_effective_markers = 20)))
  expect_false("F1" %in% result$reference_family_table$family_id)
  expect_false("F1" %in% colnames(result$score_matrix))
  assignment <- result$assignment[
    match(c("T1", "T2"), result$assignment$individual_id), ,
    drop = FALSE
  ]
  expect_equal(assignment$status[[1L]], "REJECT")
  expect_equal(assignment$status[[2L]], "ASSIGNED")
  expect_equal(assignment$assigned_family[[2L]], "F2")
})

test_that("a 0P+2O insufficient-information family is excluded from provisional scoring", {
  set.seed(34)
  n_marker <- 400L
  sire_1 <- rbinom(n_marker, 2, 0.5)
  dam_1 <- rbinom(n_marker, 2, 0.5)
  sire_2 <- rbinom(n_marker, 2, 0.5)
  dam_2 <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    A1 = .downgrade_child(sire_1, dam_1),
    A2 = .downgrade_child(sire_1, dam_1),
    T1 = .downgrade_child(sire_1, dam_1),
    B1 = .downgrade_child(sire_2, dam_2),
    B2 = .downgrade_child(sire_2, dam_2),
    B3 = .downgrade_child(sire_2, dam_2),
    T2 = .downgrade_child(sire_2, dam_2)
  ))
  ref_sibs <- rbind(
    .downgrade_ref_sibs(c("A1", "A2"), family_id = "F1"),
    .downgrade_ref_sibs(c("B1", "B2", "B3"), family_id = "F2")
  )
  ref_check <- .downgrade_check(genotype, parents = NULL, ref_sibs)
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+2O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")

  result <- suppressMessages(assign_families(genotype, parents = NULL, ref_sibs, test_ids = c("T1", "T2"),
                             population_af = rep(0.5, n_marker), error_rate = 0.05, control = list(
                               ref_sib_contamination = 0.05, min_effective_markers = 20)))
  expect_false("F1" %in% result$reference_family_table$family_id)
  expect_false("F1" %in% colnames(result$score_matrix))
  expect_true("F2" %in% colnames(result$score_matrix))
  assignment <- result$assignment[
    match(c("T1", "T2"), result$assignment$individual_id), ,
    drop = FALSE
  ]
  expect_equal(assignment$status[[1L]], "REJECT")
  expect_equal(assignment$status[[2L]], "ASSIGNED")
  expect_equal(assignment$assigned_family[[2L]], "F2")
})

test_that("a 0P+3O insufficient-information family still scores through the static provisional channel", {
  set.seed(14)
  n_marker <- 50L
  sire <- rbinom(n_marker, 2, 0.5)
  dam <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    A1 = .downgrade_child(sire, dam),
    A2 = .downgrade_child(sire, dam),
    A3 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam)
  ))
  ref_sibs <- .downgrade_ref_sibs(c("A1", "A2", "A3"))
  ref_check <- suppressMessages(check_reference_records(
    genotype,
    parents = NULL,
    ref_sibs,
    population_af = rep(0.5, n_marker),
    ref_sib_contamination = 0,
    min_effective_markers = 20
  ))
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "0P+3O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")

  result <- suppressMessages(assign_families(genotype, parents = NULL, ref_sibs, test_ids = "T1",
                               population_af = rep(0.5, n_marker), control = list(ref_sib_contamination = 0,
                                 min_effective_markers = 20)))
  expect_equal(result$reference_family_table$joint_status, "STATIC_PROVISIONAL")
  expect_equal(result$reference_family_table$joint_seed_source, "provisional_ref_sib")
  expect_true("F1" %in% colnames(result$score_matrix))
})

test_that("a 1P+1O insufficient-information family still scores through the static provisional channel", {
  set.seed(21)
  n_marker <- 400L
  dam <- rbinom(n_marker, 2, 0.5)
  sire <- rbinom(n_marker, 2, 0.5)
  genotype <- .downgrade_genotypes(list(
    D = dam,
    A1 = .downgrade_child(sire, dam),
    T1 = .downgrade_child(sire, dam),
    T2 = .downgrade_child(sire, dam),
    T3 = .downgrade_child(sire, dam)
  ))
  parents <- data.frame(
    family_id = "F1", sire_id = NA_character_, dam_id = "D", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(genotype, parents, .downgrade_ref_sibs("A1"))
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+1O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")

  result <- suppressMessages(assign_families(genotype, parents, .downgrade_ref_sibs("A1"), test_ids = c("T1",
                               "T2", "T3"), population_af = rep(0.5, n_marker), error_rate = 0.05, control = list(
                               ref_sib_contamination = 0.05, min_effective_markers = 20)))
  expect_equal(result$reference_family_table$joint_status, "STATIC_PROVISIONAL")
  expect_true("F1" %in% colnames(result$score_matrix))
  expect_equal(result$assignment$status, rep("ASSIGNED", 3L))
  expect_equal(result$assignment$assigned_family, rep("F1", 3L))
})

# ============================================================================
# 1P+1O downgrade rescue (design 6.3): a CONTRADICTED per-side isolation that
# leaves a single parent and a single reference sibling keeps the isolation as a hard
# conclusion while the residual configuration is evidence-limited, so the
# family is provisional (II) and scores through STATIC_PROVISIONAL.
# ============================================================================

.rescue_case <- function(seed = 7004, n_marker = 400L,
                         wrong_side = c("dam", "sire")) {
  wrong_side <- match.arg(wrong_side)
  set.seed(seed)
  true_sire <- rbinom(n_marker, 2, 0.5)
  true_dam <- rbinom(n_marker, 2, 0.5)
  wrong <- rbinom(n_marker, 2, 0.5)
  rows <- list(
    S = true_sire,
    D = true_dam,
    W = wrong,
    A1 = .downgrade_child(true_sire, true_dam),
    T1 = .downgrade_child(true_sire, true_dam),
    T2 = .downgrade_child(true_sire, true_dam),
    T3 = .downgrade_child(true_sire, true_dam),
    U1 = rbinom(n_marker, 2, 0.5)
  )
  parents <- if (wrong_side == "dam") {
    data.frame(
      family_id = "F1", sire_id = "S", dam_id = "W", stringsAsFactors = FALSE
    )
  } else {
    data.frame(
      family_id = "F1", sire_id = "W", dam_id = "D", stringsAsFactors = FALSE
    )
  }
  list(
    genotype = .downgrade_genotypes(rows),
    parents = parents,
    ref_sibs = .downgrade_ref_sibs("A1"),
    wrong_side = wrong_side
  )
}

.rescue_assign <- function(case, test_ids = c("T1", "T2", "T3", "U1")) {
  suppressMessages(assign_families(case$genotype, case$parents, case$ref_sibs, test_ids = test_ids,
                   population_af = rep(0.5, ncol(case$genotype)), error_rate = 0.05, control = list(
                     ref_sib_contamination = 0.05, min_effective_markers = 20)))
}

test_that("a contradicted-side isolation landing on 1P+1O becomes provisional, not FAIL", {
  case <- .rescue_case()
  ref_check <- .downgrade_check(case$genotype, case$parents, case$ref_sibs)

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "half_sib_missing_dam")
  expect_true(is.finite(ref_check$parents$delta_loglik))
  expect_true(ref_check$parents$isolated_dam)
  expect_false(ref_check$parents$isolated_sire)

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+1O")
  expect_equal(family$downgraded_from, "2P+1O")
  expect_equal(family$n_usable_parents, 1L)
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_equal(family$genetic_status, "INSUFFICIENT_INFORMATION")
  expect_false(family$assignment_ready)
  expect_true(family$provisional_parents)
  expect_true(family$isolated_dam)

  frozen <- ref_check$checked_parents$F1
  expect_equal(frozen$sire_id, "S")
  expect_false(is.null(frozen$sire_geno))
  expect_true(is.na(frozen$dam_id))
  expect_null(frozen$dam_geno)
})

test_that("a rescued 1P+1O family assigns true offspring through STATIC_PROVISIONAL", {
  case <- .rescue_case()
  result <- .rescue_assign(case)

  expect_equal(result$reference_check$parents$status, "CONTRADICTED")
  rft <- result$reference_family_table
  expect_equal(rft$joint_status, "STATIC_PROVISIONAL")
  expect_true(rft$assignment_ready)
  expect_false(rft$reference_assignment_ready)
  expect_true("F1" %in% colnames(result$score_matrix))

  assignment <- result$assignment[
    match(c("T1", "T2", "T3", "U1"), result$assignment$individual_id),
  ]
  expect_equal(assignment$status[1:3], rep("ASSIGNED", 3L))
  expect_equal(assignment$assigned_family[1:3], rep("F1", 3L))
  expect_equal(
    assignment$relation_gate_scope[1:3],
    rep("SINGLE_PARENT_DEGENERATE_EXEMPT", 3L)
  )
  expect_equal(assignment$status[[4L]], "REJECT")
  expect_equal(assignment$top1_family[[4L]], "F1")
})

test_that("the rescue is symmetric for an isolated sire (7016-like)", {
  case <- .rescue_case(seed = 7016, wrong_side = "sire")
  ref_check <- .downgrade_check(case$genotype, case$parents, case$ref_sibs)

  expect_equal(ref_check$parents$status, "CONTRADICTED")
  expect_equal(ref_check$parents$best_alternative_type, "half_sib_missing_sire")
  expect_true(ref_check$parents$isolated_sire)
  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+1O")
  expect_equal(family$status, "INSUFFICIENT_INFORMATION")
  expect_true(family$provisional_parents)

  frozen <- ref_check$checked_parents$F1
  expect_equal(frozen$dam_id, "D")
  expect_true(is.na(frozen$sire_id))

  result <- .rescue_assign(case)
  expect_equal(result$reference_family_table$joint_status, "STATIC_PROVISIONAL")
  assignment <- result$assignment[
    match(c("T1", "T2", "T3", "U1"), result$assignment$individual_id),
  ]
  expect_equal(assignment$status[1:3], rep("ASSIGNED", 3L))
  expect_equal(assignment$assigned_family[1:3], rep("F1", 3L))
  expect_equal(assignment$status[[4L]], "REJECT")
})

test_that("a downgraded 1P+2O family with two confirmed reference siblings stays ready", {
  case <- .downgrade_case()
  parents <- data.frame(
    family_id = "F1", sire_id = "WS", dam_id = "D", stringsAsFactors = FALSE
  )
  ref_check <- .downgrade_check(
    case$genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids)
  )

  family <- ref_check$families[ref_check$families$family_id == "F1", ]
  expect_equal(family$reference_composition, "1P+2O")
  expect_equal(family$status, "PASS")
  expect_true(family$assignment_ready)
  expect_false(family$provisional_parents)

  genotype <- .downgrade_genotypes(c(
    list(U1 = rbinom(ncol(case$genotype), 2, 0.5)),
    stats::setNames(
      lapply(rownames(case$genotype), function(id) case$genotype[id, ]),
      rownames(case$genotype)
    )
  ))
  result <- suppressMessages(assign_families(genotype, parents, .downgrade_ref_sibs(case$ref_sib_ids),
                             test_ids = "U1", population_af = rep(0.5, ncol(genotype)), error_rate = 0.05,
                             control = list(ref_sib_contamination = 0.05, min_effective_markers = 20)))
  expect_equal(result$reference_family_table$joint_status, "NOT_RUN")
  expect_true(result$reference_family_table$reference_assignment_ready)
})
