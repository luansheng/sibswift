# ============================================================================
# test-api-names.R — finalized public function names
#
# The package is unpublished, so the rename is a clean break: the finalized
# names are exported and the old names are neither exported nor callable.
# ============================================================================

test_that("the public API exports the finalized function names", {
  expected <- c(
    "as_pedigree", "assign_families", "assignment_diagnostics", "assignment_preflight",
    "check_reference_records", "classify_assignment_mode",
    "discover_parent_pairs", "estimate_marker_error", "mendelian_conflict",
    "parent_repair_candidates", "parentage_log_likelihood",
    "plot_rejection_diagnostics", "plot_score_distribution", "plot_topk",
    "qc_filter", "read_candidate_parents", "read_genotype", "read_parents",
    "read_ref_sibs", "reconstruct_sibships", "ref_sib_evidence",
    "ref_sib_ibs", "result_dictionary", "simulate_sibship_data",
    "validate_result_object", "write_result_tables"
  )
  old <- c(
    "sibswift_assign", "sibswift_check_references", "sibswift_detect_mode",
    "sibswift_discover_parent_pairs", "sibswift_estimate_marker_error",
    "sibswift_output_dictionary", "sibswift_parent_likelihood",
    "sibswift_parent_repair", "sibswift_preflight",
    "sibswift_reconstruct_sibs", "sibswift_ref_sib_trust",
    "sibswift_unknown_likelihood_ratio", "simulate_sibswift_data",
    "validate_sibswift_result", "write_sibswift_results"
  )
  exports <- getNamespaceExports(test_pkg_name())
  expect_setequal(exports, expected)
  expect_false(any(old %in% exports))
  expect_false(any(vapply(
    old, exists, logical(1),
    envir = asNamespace(test_pkg_name()), inherits = FALSE
  )))
})

test_that("renamed public functions run on a small simulated data set", {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 2, n_snps = 80, n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2, n_unknown = 1, seed = 7
  ))
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )

  preflight <- assignment_preflight(
    sim$genotype, sim$parents, sim$ref_sibs,
    duplicate_check = "none"
  )
  expect_s3_class(preflight, "sibswift_preflight")

  error_fit <- estimate_marker_error(
    sim$genotype, sim$parents, sim$ref_sibs
  )
  expect_length(error_fit$marker_error, ncol(sim$genotype))

  check <- suppressMessages(check_reference_records(
    sim$genotype, sim$parents, sim$ref_sibs,
    error_rate = error_fit$marker_error,
    min_effective_markers = 10L
  ))
  expect_s3_class(check, "sibswift_reference_check")

  mode <- classify_assignment_mode(
    sim$genotype, sim$parents, sim$ref_sibs
  )
  expect_identical(nrow(mode), nrow(sim$parents))

  fit <- suppressMessages(assign_families(
    sim$genotype, sim$parents, sim$ref_sibs,
    test_ids = test_ids, reference_check = check,
    error_rate = error_fit$marker_error,
    control = list(
      min_effective_markers = 10L,
      cluster_self_only = FALSE,
      single_parent_cluster_check = FALSE
    ),
    backend = "R", n_cores = 1L
  ))
  expect_s3_class(fit, "sibswift_result")

  likelihood <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids = test_ids[seq_len(2L)],
    error_rate = 0.001, population_af = rep(0.5, ncol(sim$genotype)),
    backend = "R"
  )
  expect_true(is.matrix(likelihood))

  members <- data.frame(
    individual_id = sim$ref_sibs$individual_id,
    family_id = sim$ref_sibs$family_id,
    stringsAsFactors = FALSE
  )
  repair <- parent_repair_candidates(
    sim$genotype, sim$parents, members,
    error_rate = 0.001, max_parent_pairs = 10,
    min_effective_markers = 10L
  )
  expect_s3_class(repair, "data.frame")

  evidence <- suppressMessages(ref_sib_evidence(
    sim$genotype, sim$ref_sibs, sim$parents,
    error_rate = 0.001, min_effective_markers = 10L, n_cores = 1L
  ))
  expect_s3_class(evidence, "data.frame")

  diagnostics <- assignment_diagnostics(
    fit$conditional_score_matrix, background = 0
  )
  expect_s3_class(diagnostics, "data.frame")

  parent_ids <- c(sim$parents$sire_id, sim$parents$dam_id)
  candidates <- structure(
    data.frame(
      parent_id = parent_ids,
      role = rep(c("SIRE", "DAM"), each = nrow(sim$parents)),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = sim$genotype[parent_ids, , drop = FALSE]
  )
  discovery <- suppressMessages(discover_parent_pairs(
    sim$genotype, candidates, test_ids = test_ids[[1L]],
    population_af = rep(0.5, ncol(sim$genotype)),
    error_rate = 0.001, min_effective_markers = 10L,
    backend = "R", n_cores = 1L
  ))
  expect_s3_class(discovery, "sibswift_parent_pair_discovery")

  reconstruction <- suppressMessages(reconstruct_sibships(
    sim$genotype, pairs = "none", verbose = FALSE, n_cores = 1L
  ))
  expect_s3_class(reconstruction, "sibswift_fs_reconstruction")

  dictionary <- result_dictionary()
  expect_true(all(c(
    "result_class", "table", "column", "type", "description", "na_meaning"
  ) %in% names(dictionary)))

  expect_identical(validate_result_object(fit), fit)
  expect_identical(validate_result_object(reconstruction), reconstruction)
  files <- write_result_tables(fit, withr::local_tempdir())
  expect_length(files, 5L)
  expect_true(all(file.exists(files)))
})
