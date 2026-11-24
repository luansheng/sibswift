# ============================================================================
# test-predictive-likelihood.R — Unified family posterior-predictive model
# ============================================================================

test_that("probability primitives satisfy transmission, emission, and HWE invariants", {
  transmission <- .transmission_array()
  gamete_probability <- list(c(1, 0), c(0.5, 0.5), c(0, 1))
  enumerated <- array(0, dim = c(3, 3, 3))
  for (sire in seq_len(3)) {
    for (dam in seq_len(3)) {
      for (sire_allele in 0:1) {
        for (dam_allele in 0:1) {
          enumerated[sire, dam, sire_allele + dam_allele + 1] <-
            enumerated[sire, dam, sire_allele + dam_allele + 1] +
            gamete_probability[[sire]][[sire_allele + 1]] *
            gamete_probability[[dam]][[dam_allele + 1]]
        }
      }
    }
  }
  expect_equal(apply(transmission, c(1, 2), sum), matrix(1, nrow = 3, ncol = 3))
  expect_equal(transmission, enumerated)
  expect_equal(transmission[1, 1, ], c(1, 0, 0))
  expect_equal(transmission[3, 3, ], c(0, 0, 1))
  expect_equal(transmission[2, 2, ], c(0.25, 0.5, 0.25))

  emission <- .genotype_emission(0.02)
  expect_equal(rowSums(emission), rep(1, 3))
  expect_equal(diag(emission), rep(0.98, 3))
  expect_equal(.hwe_probs(0), c(1, 0, 0))
  expect_equal(.hwe_probs(0.5), c(0.25, 0.5, 0.25))
  expect_equal(.hwe_probs(1), c(0, 0, 1))

  prior <- .hwe_probs(0.37)
  child_marginal <- numeric(3)
  for (sire in seq_len(3)) {
    for (dam in seq_len(3)) {
      child_marginal <- child_marginal + prior[[sire]] * prior[[dam]] * transmission[sire, dam, ]
    }
  }
  expect_equal(child_marginal, prior, tolerance = 1e-15)
})

test_that("trio posterior predictive likelihood matches a manual one-marker calculation", {
  genotype <- matrix(
    c(0, 0, 0),
    ncol = 1,
    dimnames = list(c("S1", "D1", "T1"), "M1")
  )
  parents <- data.frame(
    family_id = "F1",
    sire_id = "S1",
    dam_id = "D1",
    stringsAsFactors = FALSE
  )
  error <- 0.02
  result <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    error_rate = error,
    population_af = 0.5
  )

  prior <- c(0.25, 0.5, 0.25)
  emission <- matrix(error / 2, nrow = 3, ncol = 3)
  diag(emission) <- 1 - error
  parent_posterior <- prior * emission[, 1]
  parent_posterior <- parent_posterior / sum(parent_posterior)
  transmitted_allele <- sum(parent_posterior * (0:2) / 2)
  child_true <- c(
    (1 - transmitted_allele)^2,
    2 * transmitted_allele * (1 - transmitted_allele),
    transmitted_allele^2
  )
  predictive_probability <- sum(child_true * emission[, 1])
  background_probability <- sum(prior * emission[, 1])

  expect_equal(result$predictive_loglik_matrix["T1", "F1"], log(predictive_probability))
  expect_equal(result$background_loglik[["T1"]], log(background_probability))
  expect_equal(
    result$log_bf_matrix["T1", "F1"],
    log(predictive_probability / background_probability)
  )
  expect_equal(result$effective_marker_count["T1", "F1"], 1L)
  expect_equal(result$mode_table$mode, "trio_no_ref_sib")
})

test_that("duo likelihood marginalises the missing parent through the HWE prior", {
  genotype <- matrix(
    c(0, 0),
    ncol = 1,
    dimnames = list(c("S1", "T1"), "M1")
  )
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = NA_character_)
  result <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    error_rate = 0,
    population_af = 0.5
  )

  expect_equal(exp(result$predictive_loglik_matrix["T1", "F1"]), 0.5)
  expect_equal(exp(result$background_loglik[["T1"]]), 0.25)
  expect_equal(result$log_bf_matrix["T1", "F1"], log(2))
  expect_equal(result$mode_table$mode, "duo_no_ref_sib")
})

test_that("reference siblings update the latent parent posterior rather than using IBS", {
  genotype <- matrix(
    c(0, 0),
    ncol = 1,
    dimnames = list(c("A1", "T1"), "M1")
  )
  ref_sibs <- data.frame(
    individual_id = "A1",
    family_id = "F1",
    weight = 1,
    stringsAsFactors = FALSE
  )
  result <- .predictive_scores_r(
    genotype,
    parents = NULL,
    ref_sibs = ref_sibs,
    test_ids = "T1",
    error_rate = 0,
    population_af = 0.5,
    ref_sib_contamination = 0
  )

  expect_equal(exp(result$predictive_loglik_matrix["T1", "F1"]), 0.5625)
  expect_equal(exp(result$background_loglik[["T1"]]), 0.25)
  expect_equal(result$log_bf_matrix["T1", "F1"], log(2.25))
  expect_equal(result$mode_table$mode, "ref_sib_only")
})

test_that("predictive scoring exposes frozen family-record evidence", {
  genotype <- matrix(
    c(0, 0, 0),
    ncol = 1,
    dimnames = list(c("S1", "A1", "T1"), "M1")
  )
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = NA_character_)
  ref_sibs <- data.frame(individual_id = "A1", family_id = "F1", weight = 1)
  result <- .predictive_scores_r(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = "T1",
    error_rate = 0.02,
    population_af = 0.5,
    ref_sib_contamination = 0.03
  )

  expect_true("record_log_bf" %in% names(result))
  expect_named(result$record_log_bf, "F1")
  expect_true(is.finite(result$record_log_bf[["F1"]]))
  expect_true("log_bf_matrix" %in% names(result))
})

test_that("marker-level reference-sibling contamination of one makes reference-sibling-only evidence unsupported", {
  genotype <- matrix(
    c(0, 0),
    ncol = 1,
    dimnames = list(c("A1", "T1"), "M1")
  )
  ref_sibs <- data.frame(individual_id = "A1", family_id = "F1", weight = 1)
  expect_error(
    .predictive_scores_r(
      genotype,
      ref_sibs = ref_sibs,
      test_ids = "T1",
      error_rate = 0.01,
      population_af = 0.5,
      ref_sib_contamination = 1
    ),
    "family-specific marker evidence"
  )
})

test_that("zero-weight reference siblings do not create effective family evidence", {
  genotype <- matrix(
    c(0, 2, 0),
    ncol = 1,
    dimnames = list(c("A_zero", "A_live", "T1"), "M1")
  )
  ref_sibs <- data.frame(
    individual_id = c("A_zero", "A_live"),
    family_id = c("F_zero", "F_live"),
    weight = c(0, 1)
  )
  result <- .predictive_scores_r(
    genotype,
    ref_sibs = ref_sibs,
    test_ids = "T1",
    error_rate = 0.01,
    population_af = 0.5
  )

  expect_identical(colnames(result$log_bf_matrix), "F_live")
  expect_identical(rownames(result$informative_marker), "F_live")
})

test_that("marker parameters align by name and missing test calls reduce effective evidence", {
  genotype <- matrix(
    c(
      0, 0,
      0, 0,
      0, 2
    ),
    nrow = 3,
    byrow = TRUE,
    dimnames = list(c("S1", "D1", "T1"), c("M1", "M2"))
  )
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  error_ordered <- c(M1 = 0.01, M2 = 0.2)
  af_ordered <- c(M1 = 0.4, M2 = 0.6)

  ordered <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    error_rate = error_ordered,
    population_af = af_ordered
  )
  reversed <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    error_rate = rev(error_ordered),
    population_af = rev(af_ordered)
  )
  expect_equal(reversed$log_bf_matrix, ordered$log_bf_matrix)

  genotype["T1", "M2"] <- NA
  missing <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    error_rate = error_ordered,
    population_af = af_ordered
  )
  expect_equal(missing$effective_marker_count["T1", "F1"], 1L)
  expect_error(
    .predictive_scores_r(
      genotype,
      parents,
      test_ids = "T1",
      error_rate = c(X = 0.01, Y = 0.2),
      population_af = af_ordered
    ),
    "match the genotype marker IDs"
  )
})

test_that("default background frequencies exclude the scored test individuals", {
  genotype <- rbind(
    S1 = c(0, 0),
    D1 = c(2, 2),
    T1 = c(1, 2)
  )
  colnames(genotype) <- c("M1", "M2")
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")

  estimated <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1"
  )
  supplied <- .predictive_scores_r(
    genotype,
    parents,
    test_ids = "T1",
    population_af = c(M1 = 0.4, M2 = 0.6)
  )

  expect_equal(unname(estimated$population_af), c(0.5, 0.5))
  expect_identical(
    estimated$background_metadata$frequency_source,
    "reference_records_unvalidated"
  )
  expect_identical(estimated$background_metadata$sample_ids, c("S1", "D1"))
  expect_identical(supplied$background_metadata$frequency_source, "user_supplied")
  expect_identical(supplied$background_metadata$sample_ids, character(0))
})

test_that("predictive inputs fail early on invalid marker probabilities", {
  genotype <- matrix(
    c(0, 0, 0, 0, 0, 0),
    nrow = 3,
    dimnames = list(c("S1", "D1", "T1"), c("M1", "M2"))
  )
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  score <- function(...) {
    .predictive_scores_r(
      genotype,
      parents,
      test_ids = "T1",
      ...
    )
  }

  expect_error(score(error_rate = c(0.01, 0.02, 0.03)), "one value per marker")
  expect_error(score(error_rate = c(0.01, Inf)), "must be in")
  expect_error(score(error_rate = c(0.01, 1)), "must be in")
  expect_error(score(population_af = c(0.2, 1.1)), "must be in")
  expect_error(score(population_af = c(0.2, NA_real_)))
  expect_error(score(ref_sib_contamination = c(0.01, 0.02)))
  expect_error(score(ref_sib_contamination = 1.1))

  impossible <- genotype
  impossible["S1", ] <- 2
  expect_error(
    .predictive_scores_r(
      impossible,
      parents,
      test_ids = "T1",
      error_rate = 0,
      population_af = 0
    ),
    "zero probability"
  )
})

test_that("family log Bayes factors are invariant to irrelevant candidate families", {
  genotype <- matrix(
    c(
      rep(0, 8),
      rep(0, 8),
      rep(2, 8),
      rep(2, 8),
      rep(0, 8)
    ),
    nrow = 5,
    byrow = TRUE,
    dimnames = list(c("S1", "D1", "S2", "D2", "T1"), paste0("M", 1:8))
  )
  one_family <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  two_families <- rbind(
    one_family,
    data.frame(family_id = "F2", sire_id = "S2", dam_id = "D2")
  )

  one <- .predictive_scores_r(
    genotype,
    one_family,
    test_ids = "T1",
    population_af = rep(0.5, 8)
  )
  two <- .predictive_scores_r(
    genotype,
    two_families,
    test_ids = "T1",
    population_af = rep(0.5, 8)
  )

  expect_equal(two$log_bf_matrix["T1", "F1"], one$log_bf_matrix["T1", "F1"])
  expect_equal(
    two$predictive_loglik_matrix["T1", "F1"],
    one$predictive_loglik_matrix["T1", "F1"]
  )
  expect_equal(two$background_loglik, one$background_loglik)
})

test_that("single-family assignment uses an explicit unknown model", {
  markers <- paste0("M", 1:40)
  genotype <- rbind(
    S1 = rep(0, 40),
    D1 = rep(0, 40),
    T_known = rep(0, 40),
    T_unknown = rep(1, 40)
  )
  colnames(genotype) <- markers
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")

  result <- suppressMessages(sibswift_assign(genotype, parents, test_ids = c("T_known", "T_unknown"),
                             population_af = rep(0.5, 40), reference_policy = "none", control = list(
                               min_effective_markers = 1)))

  known <- result$assignment[result$assignment$individual_id == "T_known", ]
  unknown <- result$assignment[result$assignment$individual_id == "T_unknown", ]
  expect_equal(known$assigned_family, "F1")
  expect_equal(known$status, "ASSIGNED")
  expect_gt(known$top1_log_bf, 0)
  expect_true(is.na(known$top2_family))
  expect_equal(known$family_gap_log_score, Inf)
  expect_equal(unknown$status, "REJECT")
  expect_lt(unknown$top1_log_bf, 0)
  expect_match(unknown$reject_reason, "known_vs_unknown")
})

test_that("assignment posterior distinguishes a family named UNKNOWN from background", {
  posterior <- .assignment_posterior(
    score = c(UNKNOWN = log(2), F = 0),
    enabled = TRUE
  )

  expect_identical(posterior$family, c(UNKNOWN = 0.5, F = 0.25))
  expect_identical(posterior$unknown, 0.25)
  expect_equal(sum(posterior$family) + posterior$unknown, 1)

  single <- .assignment_posterior(score = c(UNKNOWN = 0), enabled = TRUE)
  expect_identical(single$family, c(UNKNOWN = 0.5))
  expect_identical(single$unknown, 0.5)
})

test_that("sibswift_result exposes the mode-aware posterior-predictive contract", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 100,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    seed = 81
  ))
  result <- suppressMessages(sibswift_assign(sim$genotype, sim$parents, sim$ref_sibs))
  required <- c(
    "individual_id", "assigned_family", "status", "reject_reason", "best_mode",
    "top1_family", "top1_score", "top1_log_bf", "top2_family", "top2_score",
    "top1_record_log_bf", "top1_family_log_prior_odds",
    "top1_posterior", "unknown_posterior", "top2_log_bf",
    "top2_record_log_bf", "family_gap_log_score",
    "effective_marker_count", "effective_block_count",
    "parent_evidence_count", "ref_sib_evidence_count",
    "background_model_id", "calibration_id",
    "route_used", "route_fallback",
    "possible_parent_error", "possible_ref_sib_mislabel",
    "reference_family_status", "candidate_family_set", "family_identifiable"
  )

  expect_true(all(required %in% names(result$assignment)))
  expect_false(any(c("prototype_support", "route_block") %in% names(result$assignment)))
  expect_identical(rownames(result$score_matrix), result$assignment$individual_id)
  expect_identical(colnames(result$score_matrix), result$mode_table$family_id)
  expect_identical(dim(result$conditional_score_matrix), dim(result$score_matrix))
  expect_equal(result$score_matrix, result$conditional_score_matrix)
  expect_true(any(abs(result$record_log_bf) > 0))
  selected <- result$conditional_score_matrix[
    cbind(result$assignment$individual_id, result$assignment$top1_family)
  ]
  expect_equal(
    result$assignment$top1_log_bf,
    unname(selected)
  )
  expect_identical(dim(result$effective_marker_count), dim(result$score_matrix))
  expect_identical(dim(result$effective_block_count), dim(result$score_matrix))
  expect_true(all(is.na(result$effective_block_count)))
  expect_true(all(is.na(result$assignment$effective_block_count)))
  expect_identical(result$params$block_mode, "not_available")
  expect_true(all(result$assignment$route_used == "STATIC"))
  expect_false(any(result$assignment$route_fallback))
  expect_true(all(nzchar(result$assignment$background_model_id)))
  expect_true(all(is.na(result$assignment$calibration_id)))
  expect_true(all(result$assignment$best_mode == "trio+ref_sib"))
})

test_that("unsupported families are excluded and reference IDs require leave-one-out", {
  genotype <- rbind(
    S1 = rep(0, 30),
    D1 = rep(0, 30),
    T1 = rep(0, 30)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F1", "F_empty"),
    sire_id = c("S1", NA),
    dam_id = c("D1", NA),
    stringsAsFactors = FALSE
  )

  result <- suppressMessages(sibswift_assign(
    genotype,
    parents,
    test_ids = "T1",
    population_af = rep(0.5, ncol(genotype)),
    reference_policy = "none"
  ))
  expect_identical(colnames(result$score_matrix), "F1")
  expect_error(
    suppressMessages(sibswift_assign(genotype, parents, test_ids = "S1")),
    "must not also be parents or reference siblings"
  )
})

test_that("assignment rejects missing, duplicated, and reference-sibling-overlapping test IDs", {
  genotype <- rbind(
    S1 = rep(0, 30),
    D1 = rep(2, 30),
    A1 = rep(1, 30),
    T1 = rep(1, 30)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  ref_sibs <- data.frame(individual_id = "A1", family_id = "F1", weight = 1)

  expect_error(
    suppressMessages(sibswift_assign(genotype, parents, ref_sibs, test_ids = "missing")),
    "not found"
  )
  expect_error(
    suppressMessages(sibswift_assign(genotype, parents, ref_sibs, test_ids = c("T1", "T1"))),
    "unique"
  )
  expect_error(
    suppressMessages(sibswift_assign(genotype, parents, ref_sibs, test_ids = "A1")),
    "must not also be parents or reference siblings"
  )
})

test_that("identical parent pairs are rejected as a non-identifiable family set", {
  genotype <- rbind(
    S1 = rep(0, 50),
    D1 = rep(1, 50),
    S2 = rep(0, 50),
    D2 = rep(1, 50),
    T1 = rep(c(0, 1), 25)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(
    family_id = c("F2", "F1"),
    sire_id = c("S2", "S1"),
    dam_id = c("D2", "D1"),
    stringsAsFactors = FALSE
  )

  result <- suppressMessages(sibswift_assign(genotype, parents, test_ids = "T1", population_af = rep(0.5, 50),
                             reference_policy = "none", control = list(min_effective_markers = 1)))

  expect_equal(result$assignment$top1_family, "F1")
  expect_equal(result$assignment$family_gap_log_score, Inf)
  expect_equal(result$assignment$status, "REJECT")
  expect_match(result$assignment$reject_reason, "non_identifiable_family_set")
  expect_equal(result$assignment$candidate_family_set, "F1|F2")
})

test_that("an all-missing test sample is rejected without fabricating a score", {
  genotype <- rbind(
    S1 = rep(0, 25),
    D1 = rep(0, 25),
    T1 = rep(NA_real_, 25)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  result <- suppressMessages(sibswift_assign(
    genotype,
    parents,
    test_ids = "T1",
    population_af = rep(0.5, ncol(genotype)),
    reference_policy = "none"
  ))

  expect_true(is.na(result$assignment$top1_log_bf))
  expect_equal(result$assignment$effective_marker_count, 0L)
  expect_equal(result$assignment$status, "REJECT")
  expect_equal(result$assignment$reject_reason, "no_supported_evidence;")
})

test_that("all-NA parent IDs match missing IDs in strict checks and both backends", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 1L,
    n_snps = 60L,
    n_offspring_per_family = 4L,
    n_ref_sibs_per_family = 3L,
    n_unknown = 0L,
    missing_rate = 0,
    error_rate = 0,
    seed = 10203
  ))
  genotype <- sim$genotype
  parent_ids <- unique(c(sim$parents$sire_id, sim$parents$dam_id))
  genotype[parent_ids, ] <- NA_real_
  full_parents <- sim$parents
  missing_parents <- sim$parents
  missing_parents$sire_id <- NA_character_
  missing_parents$dam_id <- NA_character_
  test_ids <- grep("_OFF", rownames(genotype), value = TRUE)
  run_check <- function(parents) {
    suppressMessages(sibswift_check_references(
      genotype = genotype,
      parents = parents,
      ref_sibs = sim$ref_sibs,
      population_af = rep(0.5, ncol(genotype)),
      error_rate = 0.01,
      ref_sib_contamination = 0.01,
      min_effective_markers = 20L
    ))
  }
  full_check <- run_check(full_parents)
  missing_check <- run_check(missing_parents)

  expect_equal(full_check$families, missing_check$families)
  expect_equal(full_check$ref_sibs, missing_check$ref_sibs)
  expect_equal(
    full_check$provisional_parent_pairs,
    missing_check$provisional_parent_pairs
  )
  family_id <- full_parents$family_id[[1L]]
  expect_identical(full_check$families$reference_composition, "0P+3O")
  expect_identical(full_check$families$n_usable_parents, 0L)
  expect_identical(full_check$parents$status, "NOT_APPLICABLE")
  expect_identical(
    full_check$checked_parents[[family_id]]$sire_id,
    full_parents$sire_id[[1L]]
  )
  expect_true(is.na(missing_check$checked_parents[[family_id]]$sire_id))

  run_assign <- function(parents, reference_check, backend) {
    suppressMessages(sibswift_assign(genotype = genotype, parents = parents, ref_sibs = sim$ref_sibs,
                     reference_check = reference_check, test_ids = test_ids, population_af = rep(0.5,
                       ncol(genotype)), error_rate = 0.01, backend = backend, control = list(
                       ref_sib_contamination = 0.01, min_effective_markers = 20L,
                       store_full_matrices = TRUE)))
  }
  for (backend in c("R", "cpp")) {
    full <- run_assign(full_parents, full_check, backend)
    missing <- run_assign(missing_parents, missing_check, backend)
    expect_equal(full$assignment, missing$assignment, tolerance = 1e-12)
    expect_equal(full$score_matrix, missing$score_matrix, tolerance = 1e-12)
    expect_equal(full$mode_table, missing$mode_table)
    expect_equal(full$reference_family_table, missing$reference_family_table)
    expect_identical(full$mode_table$n_known_parents, 0L)
    expect_identical(full$assignment$best_mode, rep("ref_sib-only", length(test_ids)))
  }
})

test_that("FS reconstruction reuses the shared transmission, emission and HWE primitives", {
  expect_identical(.fs_transmission(), .transmission_array())
  expect_equal(.fs_emission(0.001, 0.001), cbind(.genotype_emission(0.001) * 0.999, 0.001))
  expect_equal(.hwe_probs(0.3), as.vector(.hwe_probs_matrix(0.3)))
})
