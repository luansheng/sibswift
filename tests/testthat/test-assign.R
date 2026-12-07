# ============================================================================
# test-assign.R — Unit tests for sibswift assignment pipeline
# ============================================================================

test_that("assign_families exposes the study-design arguments and control", {
  expect_identical(
    names(formals(assign_families)),
    c(
      "genotype", "parents", "ref_sibs", "test_ids", "reference_check",
      "reference_policy", "candidate_parents", "mating_system",
      "population_af", "error_rate", "family_prior", "unknown_prior",
      "top_k", "control", "backend", "n_cores"
    )
  )
})

test_that("assignment control supplies defaults and rejects invalid entries", {
  control_fn <- getFromNamespace(".assignment_control", test_pkg_name())
  ctl <- control_fn()
  expect_identical(ctl$tau_known_bf, log(100))
  expect_identical(ctl$tau_gap_bf, log(10))
  expect_identical(ctl$tau_relation_bf, log(10))
  expect_identical(ctl$tau_resolution_bf, log(10))
  expect_null(ctl$max_conflict)
  expect_identical(ctl$min_effective_markers, 20L)
  expect_identical(ctl$ref_sib_contamination, 0.01)
  expect_identical(ctl$research_candidates, "include")
  expect_identical(ctl$cross_multiplicity_correction, "log_n")
  expect_identical(ctl$error_consistency, "summary")
  expect_identical(ctl$cluster_self_only, TRUE)
  expect_identical(ctl$cluster_min_tests, 3L)
  expect_identical(ctl$single_parent_cluster_check, TRUE)
  expect_identical(ctl$store_full_matrices, FALSE)
  expect_identical(control_fn(list(max_conflict = 0.03))$max_conflict, 0.03)

  expect_error(control_fn(list(bogus = 1)), "control")
  expect_error(control_fn(list(1)), "control")
  expect_error(control_fn(list(tau_known_bf = 1, tau_known_bf = 2)), "control")
  expect_error(control_fn(list(tau_known_bf = "x")), "tau_known_bf")
  expect_error(control_fn(list(min_effective_markers = -1)), "min_effective_markers")
  expect_error(control_fn(list(error_consistency = "sometimes")), "arg")
})

test_that("registered-family conflict review requires no candidate roster", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 1, n_snps = 60, n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2, n_unknown = 0, seed = 205
  ))
  fit <- function(control) {
    suppressMessages(assign_families(sim$genotype, sim$parents, sim$ref_sibs, control = control))
  }
  strict <- fit(list(conflict_action = "reject"))
  expect_identical(strict$params$conflict_action, "reject")
  expect_identical(strict$params$conflict_calibration$method, "marker_error_tail")
  expect_null(strict$params$cross_conflict_calibration)
  expect_identical(fit(list(max_conflict = NULL)), fit(list()))
  expect_error(fit(list(max_conflict = "auto")), "max_conflict")
  expect_error(fit(list(max_conflict = 2)), "max_conflict")
  expect_error(fit(list(max_conflict = 0.1, conflict_action = "off")), "rejection limit")
})

test_that("fixed conflict ceilings and off mode cover registered duos", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 1, n_snps = 800, n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2, n_unknown = 0, seed = 206,
    missing_rate = 0, error_rate = 0
  ))
  sire <- sim$parents$sire_id[[1L]]
  dam <- sim$parents$dam_id[[1L]]
  sim$parents$sire_id <- NA_character_
  sim$genotype[sire, ] <- NA_real_
  ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  homozygous <- which(sim$genotype[dam, ] %in% c(0, 2))[seq_len(40L)]
  for (id in ids) {
    sim$genotype[id, homozygous] <- 2 - sim$genotype[dam, homozygous]
  }

  strict <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, test_ids = ids,
    control = list(max_conflict = 0.001)
  ))
  expect_true(all(strict$assignment$status == "REJECT"))
  expect_true(all(strict$assignment$conflict_flag))
  expect_true(all(is.na(strict$assignment$conflict_expected)))
  expect_true(all(is.na(strict$assignment$conflict_tail_p)))
  expect_identical(strict$params$conflict_mode, "fixed_ceiling")
  expect_identical(strict$params$conflict_calibration$method, "fixed_ceiling")

  off <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs, test_ids = ids,
    control = list(conflict_action = "off")
  ))
  expect_true(all(is.na(off$assignment$conflict_expected)))
  expect_true(all(is.na(off$assignment$conflict_tail_p)))
  expect_true(all(is.na(off$assignment$conflict_flag)))
  expect_true(all(is.na(off$assignment$review_reason)))
  expect_identical(validate_result_object(off), off)

  bad <- off
  bad$assignment$conflict_flag <- as.character(bad$assignment$conflict_flag)
  expect_error(validate_result_object(bad), "conflict_flag")
})

test_that("assignment conflict columns have one canonical order", {
  fields <- c(
    "conflict_expected", "conflict_tail_p", "conflict_flag", "review_reason"
  )
  first <- data.frame(label_evidence_scope = "STATIC", value = 1)
  first[fields] <- .empty_conflict_diagnostics(1L)
  second <- data.frame(value = 1)
  second[fields] <- .empty_conflict_diagnostics(1L)
  second$label_evidence_scope <- "STATIC"
  expect_identical(
    names(.canonical_assign_cols(first)),
    names(.canonical_assign_cols(second))
  )
  merged <- .merge_reject_reason(
    c("new_mating_candidate;old_reason;", "old_reason;"),
    "conflict_too_high",
    remove = "new_mating_candidate"
  )
  expect_identical(merged, rep("old_reason;conflict_too_high;", 2L))
})

test_that("explicit control defaults reproduce the ordinary assignment path", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 100,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 2,
    seed = 201
  ))
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    min_effective_markers = 20
  ))
  implicit <- suppressMessages(assign_families(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    reference_check = ref_check,
    backend = "R"
  ))
  explicit <- suppressMessages(assign_families(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    reference_check = ref_check,
    backend = "R",
    control = list(
      tau_known_bf = log(100), tau_gap_bf = log(10),
      tau_relation_bf = log(10), tau_resolution_bf = NULL,
      conflict_action = "flag", min_effective_markers = 20L,
      ref_sib_contamination = 0.01, research_candidates = "include",
      cross_multiplicity_correction = "log_n", error_consistency = "summary",
      cluster_self_only = TRUE, cluster_min_tests = 3L,
      single_parent_cluster_check = TRUE, store_full_matrices = FALSE
    )
  ))
  expect_identical(explicit, implicit)
  expect_false("refinement" %in% names(explicit))
  expect_false(any(c("refinement", "refinement_control", "refinement_backend") %in%
    names(explicit$params)))
  expect_identical(explicit$schema_version, 1L)
  expect_identical(explicit$package_version, as.character(utils::packageVersion("sibswift")))
})


test_that("assign_families runs end-to-end with simulated data", {
  sim <- simulate_sibship_data(
    n_families = 5, n_snps = 200,
    n_offspring_per_family = 8,
    n_ref_sibs_per_family = 3,
    n_unknown = 3,
    missing_rate = 0.01, error_rate = 0.001
  )

  geno <- sim$genotype
  parents_df <- sim$parents
  ref_sibs_df <- sim$ref_sibs

  parents <- make_parents_object(geno, parents_df)
  ref_sibs <- make_ref_sibs_object(geno, ref_sibs_df)

  result <- assign_families(geno, parents, ref_sibs, top_k = 3)

  expect_s3_class(result, "sibswift_result")
  expect_s3_class(result$preflight, "sibswift_preflight")
  expect_identical(result$preflight$status, "WARNING")
  expect_true(all(c(
    "ALLELE_ORIENTATION_UNVERIFIED",
    "SAMPLE_CONTEXT_UNVERIFIED"
  ) %in% result$preflight$issues$issue_id))
  expect_true(nrow(result$assignment) > 0)
  expect_true(all(result$assignment$status %in% c("ASSIGNED", "REJECT")))
  expect_equal(ncol(result$conflict_matrix), 5)
  expect_true(length(result$topk) > 0)
  expect_identical(rownames(result$conflict_matrix), result$assignment$individual_id)
  expect_identical(colnames(result$conflict_matrix), names(parents))
  expect_identical(colnames(result$ibs_matrix), names(parents))
  expect_identical(colnames(result$score_matrix), names(parents))
  expect_false("evidence_score_matrix" %in% names(result))
  expect_identical(dim(result$reliability_matrix), dim(result$score_matrix))
  expect_true(all(result$assignment$reliability >= 0 & result$assignment$reliability <= 1))
  expect_true(all(result$assignment$best_mode == "trio+ref_sib"))
})

test_that("assign_families correctly assigns perfect data", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 500,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  geno <- sim$genotype
  parents_df <- sim$parents
  ref_sibs_df <- sim$ref_sibs

  parents <- make_parents_object(geno, parents_df)
  ref_sibs <- make_ref_sibs_object(geno, ref_sibs_df)

  result <- assign_families(geno, parents, ref_sibs, top_k = 3, control = list(
              tau_known_bf = -Inf, tau_gap_bf = 0, max_conflict = 1))

  # With perfect data, most true offspring should be correctly assigned
  asgn <- result$assignment
  assigned <- asgn[asgn$status == "ASSIGNED", ]
  true_labels <- sim$true_labels

  correct <- sum(
    assigned$assigned_family == true_labels[assigned$individual_id],
    na.rm = TRUE
  )
  accuracy <- correct / nrow(assigned)

  # Expect high accuracy with perfect data

  expect_true(accuracy >= 0.8,
    info = sprintf("Accuracy %.2f is below 0.8", accuracy)
  )
})

test_that("assign_families rejects unknown-family individuals", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 500,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 5,
    missing_rate = 0, error_rate = 0
  )

  geno <- sim$genotype
  parents_df <- sim$parents
  ref_sibs_df <- sim$ref_sibs

  parents <- make_parents_object(geno, parents_df)
  ref_sibs <- make_ref_sibs_object(geno, ref_sibs_df)

  result <- assign_families(geno, parents, ref_sibs, top_k = 3)

  # Check that at least some UNKNOWN individuals are rejected
  unknown_ids <- grep("^UNKNOWN", result$assignment$individual_id,
    value = TRUE
  )
  unknown_results <- result$assignment[
    result$assignment$individual_id %in% unknown_ids,
  ]

  expect_equal(nrow(unknown_results), 5)
  expect_true(all(unknown_results$status == "REJECT"))
  expect_true(all(unknown_results$top1_log_bf < result$params$tau_known_bf))
})

test_that("assign_families aligns parents and reference siblings after QC marker filtering", {
  sim <- simulate_sibship_data(
    n_families = 4, n_snps = 200,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    missing_rate = 0.05, error_rate = 0
  )

  geno <- sim$genotype
  parents <- make_parents_object(geno, sim$parents)
  ref_sibs <- make_ref_sibs_object(geno, sim$ref_sibs)

  qc_result <- qc_filter(
    geno,
    max_snp_missing = 0.1,
    max_ind_missing = 1,
    min_maf = 0.05,
    verbose = FALSE
  )

  result <- assign_families(qc_result$genotype, parents, ref_sibs, top_k = 3)

  expect_s3_class(result, "sibswift_result")
  expect_identical(colnames(result$conflict_matrix), names(parents))
})

test_that("assign_families rejects reference siblings with unknown family IDs", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 100,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  parents <- make_parents_object(sim$genotype, sim$parents)
  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  ref_sibs$family_id[1] <- "FAM999"

  expect_error(
    assign_families(sim$genotype, parents, ref_sibs),
    "Reference sibling family IDs must exist"
  )
})

test_that("assign_families supports single-parent plus reference-sibling mode", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 200,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  parents <- sim$parents
  parents$dam_id <- NA_character_
  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)

  result <- assign_families(sim$genotype, parents, ref_sibs, top_k = 2, control = list(
              tau_gap_bf = 0))

  expect_s3_class(result, "sibswift_result")
  expect_true(nrow(result$assignment) > 0)
  expect_identical(colnames(result$score_matrix), sim$parents$family_id)
  expect_true(all(result$assignment$best_mode == "duo+ref_sib"))
})

test_that("assign_families supports reference-sibling-only mode", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 200,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  result <- assign_families(sim$genotype, parents = NULL, ref_sibs = ref_sibs, top_k = 2,
            control = list(tau_gap_bf = 0))

  expect_s3_class(result, "sibswift_result")
  expect_true(nrow(result$assignment) > 0)
  expect_true(all(is.na(result$conflict_matrix)))
  expect_true(all(result$assignment$best_mode == "ref_sib-only"))
})

test_that("parent-only mode requires explicit trust when reference siblings are absent", {
  sim <- simulate_sibship_data(
    n_families = 3, n_snps = 250,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 0,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  # Design 2.5: an unchecked parent-only reference set leaves no eligible
  # family. That is an information condition, so the call returns a structured
  # rejection result instead of aborting; explicit trust is still required
  # before any family is scored.
  untrusted <- suppressMessages(assign_families(sim$genotype, sim$parents, ref_sibs = NULL, top_k = 2, control = list(
                                  tau_gap_bf = 0)))
  expect_s3_class(untrusted, "sibswift_result")
  expect_true(all(untrusted$assignment$status == "REJECT"))
  expect_true(all(grepl(
    "no_eligible_reference;",
    untrusted$assignment$reject_reason,
    fixed = TRUE
  )))
  expect_identical(untrusted$params$eligible_family_count, 0L)
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype,
    sim$parents,
    ref_sibs = NULL,
    allow_unverified_parents = TRUE
  ))
  result <- assign_families(sim$genotype, sim$parents, ref_sibs = NULL, top_k = 2,
            reference_check = ref_check, control = list(tau_gap_bf = 0))

  expect_s3_class(result, "sibswift_result")
  expect_true(all(ref_check$families$status == "PASS_UNVERIFIED"))
  expect_true(nrow(result$assignment) > 0)
  expect_true(all(is.na(result$ibs_matrix)))
  expect_true(all(result$assignment$best_mode == "parent-only"))
})

test_that("assign_families separates probabilistic evidence from diagnostic reliability", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 100,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    seed = 88
  ))

  result <- suppressMessages(assign_families(
    sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs
  ))

  expect_equal(result$score_matrix, result$conditional_score_matrix)
  expect_true("record_log_bf" %in% names(result))
  expect_true(any(abs(result$record_log_bf) > 0))
  expect_true(all(result$reliability_matrix >= 0 & result$reliability_matrix <= 1))
  top1 <- result$assignment$top1_family
  selected <- result$score_matrix[
    cbind(result$assignment$individual_id, top1)
  ]
  selected_conditional <- result$conditional_score_matrix[
    cbind(result$assignment$individual_id, top1)
  ]
  selected_record <- result$record_log_bf[top1]
  expect_equal(result$assignment$top1_score, unname(selected))
  expect_equal(result$assignment$top1_log_bf, unname(selected_conditional))
  expect_equal(result$assignment$top1_record_log_bf, unname(selected_record))
})

test_that("conflict is diagnostic by default and strict rejection remains optional", {
  genotype <- rbind(
    S1 = rep(0, 40),
    D1 = rep(0, 40),
    T1 = rep(1, 40)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")

  disabled <- suppressMessages(assign_families(
    genotype,
    parents,
    test_ids = "T1",
    population_af = rep(0.5, ncol(genotype)),
    reference_policy = "none"
  ))
  expect_equal(
    disabled$assignment$reject_reason,
    "known_vs_unknown_below_threshold;half_sib_like;"
  )
  expect_identical(disabled$params$conflict_action, "flag")
  expect_true(disabled$assignment$conflict_flag)

  strict <- suppressMessages(assign_families(
    genotype,
    parents,
    test_ids = "T1",
    population_af = rep(0.5, ncol(genotype)),
    reference_policy = "none",
    control = list(max_conflict = 0.1)
  ))
  expect_equal(
    strict$assignment$reject_reason,
    paste0(
      "known_vs_unknown_below_threshold;conflict_too_high;",
      "half_sib_like;"
    )
  )
  expect_identical(strict$assignment$top_alternative_relationship, "PHS")
})

test_that("candidate_parents must not contain test individuals", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 40, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1, n_unknown = 1, seed = 99
  ))
  test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
  parent_id <- grep("^SIRE", rownames(sim$genotype), value = TRUE)[[1L]]
  make_catalog <- function(ids) {
    structure(
      data.frame(parent_id = ids, role = "SIRE", stringsAsFactors = FALSE),
      class = c("sibswift_candidate_parents", "data.frame"),
      geno = sim$genotype[ids, , drop = FALSE]
    )
  }

  expect_error(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids,
      candidate_parents = make_catalog(c(parent_id, test_ids[[1L]]))
    )),
    "must not contain test individuals"
  )

  # A catalog without test individuals is unaffected by this guard.
  expect_s3_class(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids,
      candidate_parents = make_catalog(parent_id)
    )),
    "sibswift_result"
  )
})

test_that("default test selection excludes the candidate-parent roster", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2,
    n_snps = 50,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 7
  ))
  extra <- matrix(
    0,
    nrow = 1,
    ncol = ncol(sim$genotype),
    dimnames = list("EXTRA_SIRE", colnames(sim$genotype))
  )
  genotype <- rbind(sim$genotype, extra)
  catalog <- .build_candidate_parents(
    role_table = data.frame(
      sample_id = c(sim$parents$sire_id, sim$parents$dam_id, "EXTRA_SIRE"),
      role = c(rep("SIRE", 2L), rep("DAM", 2L), "SIRE")
    ),
    genotype = genotype
  )

  result <- suppressMessages(assign_families(genotype, sim$parents, sim$ref_sibs, candidate_parents = catalog,
                             backend = "R", control = list(min_effective_markers = 5L)))
  expect_s3_class(result, "sibswift_result")
  expect_false("EXTRA_SIRE" %in% result$assignment$individual_id)
  expect_identical(
    sort(result$assignment$individual_id),
    sort(grep("_OFF", rownames(sim$genotype), value = TRUE))
  )
})

test_that("supplied frozen ref_check enforces the candidate/test intersection contract", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 40, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1, n_unknown = 1, seed = 99
  ))
  test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
  parent_id <- grep("^SIRE", rownames(sim$genotype), value = TRUE)[[1L]]
  make_catalog <- function(ids) {
    structure(
      data.frame(parent_id = ids, role = "SIRE", stringsAsFactors = FALSE),
      class = c("sibswift_candidate_parents", "data.frame"),
      geno = sim$genotype[ids, , drop = FALSE]
    )
  }

  # 1) The frozen reference check's candidate set contains a test individual: the
  # supplied-ref_check route refuses before any scoring.
  check_with_test <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    candidate_parents = make_catalog(c(parent_id, test_ids[[1L]]))
  ))
  expect_identical(
    check_with_test$contract$candidate_parent_ids,
    sort(c(parent_id, test_ids[[1L]]))
  )
  expect_error(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids, reference_check = check_with_test
    )),
    "must not contain test individuals"
  )

  # 2) The candidate set is disjoint from test: passes normally.
  check_disjoint <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    candidate_parents = make_catalog(parent_id)
  ))
  expect_s3_class(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids, reference_check = check_disjoint,
      candidate_parents = make_catalog(parent_id)
    )),
    "sibswift_result"
  )

  # 3) An ref_check object that used no candidates: candidate_parent_ids is
  # character(0) and the call passes normally.
  check_plain <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs
  ))
  expect_identical(check_plain$contract$candidate_parent_ids, character(0))
  expect_s3_class(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids, reference_check = check_plain
    )),
    "sibswift_result"
  )

  # 4) A legacy object that declares candidate use but lacks ID metadata:
  # fail-closed, requiring the reference check to be rerun.
  check_legacy <- check_disjoint
  check_legacy$params$candidate_parents_used <- TRUE
  check_legacy$contract$candidate_parent_ids <- NULL
  expect_error(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids, reference_check = check_legacy
    )),
    "does not record their IDs"
  )

  # 5) Candidate ID metadata survives save/reload.
  reloaded <- unserialize(serialize(check_disjoint, NULL))
  expect_identical(
    reloaded$contract$candidate_parent_ids,
    check_disjoint$contract$candidate_parent_ids
  )
  expect_s3_class(
    suppressMessages(assign_families(
      sim$genotype, sim$parents, sim$ref_sibs,
      test_ids = test_ids, reference_check = reloaded,
      candidate_parents = make_catalog(parent_id)
    )),
    "sibswift_result"
  )
})

test_that("non-ref_check reference_check still fails with the validator error", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 40, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1, n_unknown = 1, seed = 21
  ))
  test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)

  # The candidate/test overlap guard reads `contract` only on objects that
  # inherit `sibswift_reference_check`: atomic or erroneous types must not be
  # interrupted early by `$`, and the formal validator still reports
  # must-inherit (regression: atomic input used to report
  # "$ operator is invalid for atomic vectors").
  check_error <- function(ref_check) {
    tryCatch({
      suppressMessages(assign_families(
        sim$genotype, sim$parents, sim$ref_sibs,
        test_ids = test_ids, reference_check = ref_check
      ))
      NULL
    }, error = function(e) conditionMessage(e))
  }

  for (ref_check in list(5, "ref_check", data.frame(a = 1), list(families = NULL))) {
    message <- check_error(ref_check)
    expect_false(is.null(message))
    expect_false(grepl("$ operator", message, fixed = TRUE))
    expect_match(
      gsub("\\s+", " ", message),
      "must inherit from `sibswift_reference_check`",
      fixed = TRUE
    )
  }
})

test_that("checked and unchecked references share the canonical parent shape", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 60, n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2, n_unknown = 1, seed = 33
  ))
  prepared <- getFromNamespace(".prepare_assign_input", test_pkg_name())(
    sim$genotype, sim$parents, sim$ref_sibs, test_ids = NULL,
    run_preflight = FALSE
  )
  population_af <- rep(0.5, ncol(sim$genotype))
  ref_check <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    population_af = population_af, min_effective_markers = 20
  ))
  resolve <- getFromNamespace(".resolve_references", test_pkg_name())
  common <- list(
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    parent_entries = prepared$parent_entries,
    ref_sib_table = prepared$ref_sib_table,
    test_ids = prepared$test_ids,
    population_af = population_af,
    error_rate = 0.01,
    error_rate_supplied = FALSE,
    ref_sib_contamination = 0.01,
    contamination_supplied = FALSE,
    min_effective_markers = 20,
    allow_no_ready = TRUE
  )
  strict <- do.call(resolve, c(common, list(
    reference_check = ref_check,
    reference_policy = "strict"
  )))
  unchecked <- do.call(resolve, c(common, list(
    reference_check = NULL,
    reference_policy = "none"
  )))
  canonical_fields <- c(
    "family_id", "sire_id", "dam_id", "sire_geno", "dam_geno"
  )

  expect_identical(unchecked$parents, prepared$parent_entries)
  expect_identical(names(unchecked$parents), sim$parents$family_id)
  expect_gt(length(strict$parents), 0L)
  for (parents in list(strict$parents, unchecked$parents)) {
    expect_false(is.data.frame(parents))
    expect_true(all(vapply(parents, is.list, logical(1))))
    expect_true(all(vapply(
      parents,
      function(parent) identical(names(parent), canonical_fields),
      logical(1)
    )))
  }
})
