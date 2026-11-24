# ============================================================================
# test-scoring.R — Unit tests for sibswift scoring functions
# ============================================================================

test_that("mendelian_conflict returns correct dimensions", {
  sim <- simulate_sibswift_data(
    n_families = 3, n_snps = 100,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    missing_rate = 0, error_rate = 0
  )

  geno <- sim$genotype
  parents_df <- sim$parents
  ref_sibs_df <- sim$ref_sibs

  parents <- make_parents_object(geno, parents_df)

  # Get test individuals (exclude parents and reference siblings)
  parent_ids <- c(parents_df$sire_id, parents_df$dam_id)
  ref_sib_ids <- ref_sibs_df$individual_id
  test_ids <- setdiff(rownames(geno), c(parent_ids, ref_sib_ids))

  conflict_mat <- mendelian_conflict(geno, parents, test_ids)

  expect_equal(nrow(conflict_mat), length(test_ids))
  expect_equal(ncol(conflict_mat), 3)  # 3 families
  expect_true(all(conflict_mat >= 0 & conflict_mat <= 1, na.rm = TRUE))
})

test_that("true offspring have low conflict with own family", {
  sim <- simulate_sibswift_data(
    n_families = 3, n_snps = 200,
    n_offspring_per_family = 5,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0, error_rate = 0
  )

  geno <- sim$genotype
  parents_df <- sim$parents

  parents <- make_parents_object(geno, parents_df)

  # Test offspring of FAM001
  offspring_ids <- grep("^FAM001_OFF", rownames(geno), value = TRUE)
  conflict_mat <- mendelian_conflict(geno, parents, offspring_ids)

  # With no errors, offspring should have 0 conflict with own family
  expect_true(all(conflict_mat[, "FAM001"] == 0))
})

test_that("mendelian_conflict reports unavailable parents as unscorable", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2,
    n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  ))
  parents <- make_parents_object(sim$genotype, sim$parents)
  parents[[1L]]$dam_id <- NA_character_
  parents[[1L]]$dam_geno[] <- NA_real_
  normalized <- .normalize_parents(parents, sim$genotype)
  expect_null(normalized[[1L]]$dam_geno)
  ref_check <- suppressMessages(sibswift_check_references(
    sim$genotype,
    parents,
    sim$ref_sibs,
    min_effective_markers = 5L
  ))
  expect_null(ref_check$checked_parents[[1L]]$dam_geno)
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)

  for (current in list(parents, normalized, ref_check$checked_parents)) {
    for (backend in c("R", "cpp")) {
      conflict <- mendelian_conflict(sim$genotype, current, test_ids, backend = backend)
      expect_true(all(is.na(conflict[, "FAM001"])))
      expect_identical(
        unname(attr(conflict, "effective_marker_count")[, "FAM001"]),
        rep(0L, length(test_ids))
      )
    }
  }
})
