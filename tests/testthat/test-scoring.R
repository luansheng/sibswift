# ============================================================================
# test-scoring.R — Unit tests for sibswift scoring functions
# ============================================================================

test_that("mendelian_conflict returns correct dimensions", {
  sim <- simulate_sibship_data(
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
  sim <- simulate_sibship_data(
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
  sim <- suppressMessages(simulate_sibship_data(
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
  ref_check <- suppressMessages(check_reference_records(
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

test_that("zero-weight reference families give NA in both IBS backends", {
  genotype <- matrix(
    c(
      0, 0,
      0, 0,
      0, 1,
      2, 2,
      1, 0
    ),
    nrow = 5, byrow = TRUE,
    dimnames = list(c("T1", "Z1", "Z2", "P1", "T2"), c("M1", "M2"))
  )
  ref_sibs_df <- data.frame(
    individual_id = c("Z1", "Z2", "P1"),
    family_id = c("ZERO", "ZERO", "POS"),
    weight = c(0, 0, 1),
    stringsAsFactors = FALSE
  )
  ref_sibs <- make_ref_sibs_object(genotype, ref_sibs_df)

  pure <- ref_sib_ibs(
    genotype, ref_sibs, c("T1", "T2"), backend = "R"
  )
  compiled <- ref_sib_ibs(
    genotype, ref_sibs, c("T1", "T2"), backend = "cpp"
  )

  expect_true(all(is.na(pure[, "ZERO"])))
  expect_true(all(is.na(compiled[, "ZERO"])))
  expect_false(any(is.nan(pure)))
  expect_false(any(is.nan(compiled)))
  expect_identical(is.na(compiled), is.na(pure))
  expect_equal(compiled, pure, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("scoring helpers reject missing and duplicate test IDs", {
  sim <- simulate_sibship_data(
    n_families = 2, n_snps = 40,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0, seed = 51
  )
  parents <- make_parents_object(sim$genotype, sim$parents)
  ref_sibs <- make_ref_sibs_object(sim$genotype, sim$ref_sibs)
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)

  expect_error(
    mendelian_conflict(
      sim$genotype, parents, test_ids = NA_character_, backend = "R"
    ),
    "missing|Missing"
  )
  expect_error(
    mendelian_conflict(
      sim$genotype, parents, test_ids = rep(test_ids[[1L]], 2L),
      backend = "R"
    ),
    "unique|Unique|duplicated"
  )
  expect_error(
    ref_sib_ibs(
      sim$genotype, ref_sibs, test_ids = NA_character_, backend = "R"
    ),
    "missing|Missing"
  )
  expect_error(
    ref_sib_ibs(
      sim$genotype, ref_sibs, test_ids = rep(test_ids[[1L]], 2L),
      backend = "R"
    ),
    "unique|Unique|duplicated"
  )
})

test_that("marginal trio conflict probability agrees with direct emission enumeration", {
  transmission <- .transmission_array()
  p <- c(0, 0.07, 0.3, 0.5, 0.81, 1)
  error <- c(0.03, 0.001, 0, 0.08, 0.01, 0.02)
  expected <- vapply(seq_along(p), function(i) {
    prior <- stats::dbinom(0:2, 2, p[[i]])
    emission <- .genotype_emission(error[[i]])
    sum(vapply(which(transmission == 0), function(index) {
      obs <- arrayInd(index, dim(transmission))
      joint <- outer(prior * emission[, obs[1]], prior * emission[, obs[2]])
      sum(vapply(1:3, function(child) {
        sum(joint * transmission[, , child]) * emission[child, obs[3]]
      }, numeric(1)))
    }, numeric(1)))
  }, numeric(1))
  expect_equal(.trio_conflict_probability(p, error), expected, tolerance = 1e-14)
})

test_that("small conflict counts and missing data use the individual marker set", {
  genotype <- rbind(sire = rep(0, 100), dam = rep(0, 100), child = c(2, rep(0, 98), NA))
  fit <- .conflict_fit(genotype, "child", "sire", "dam", rep(0.5, 100), rep(0.001, 100), 20L, TRUE)
  expected <- 99 * .trio_conflict_probability(0.5, 0.001)
  expect_equal(fit$diagnostics$conflict_expected, expected)
  expect_equal(fit$diagnostics$conflict_tail_p, -expm1(-expected))
  expect_false(fit$diagnostics$conflict_flag)
  sparse <- .conflict_fit(genotype, "child", "sire", "dam", rep(0.5, 100), rep(0.001, 100), 100L, TRUE)
  expect_true(is.na(sparse$diagnostics$conflict_flag))
})

test_that("conflict review broadcasts scalar error rates", {
  genotype <- rbind(sire = rep(0, 100), dam = rep(0, 100), child = rep(0, 100))
  trio <- .conflict_fit(
    genotype, "child", "sire", "dam", rep(0.5, 100), 0.01, 20L, TRUE
  )
  duo <- .conflict_fit(
    genotype, "child", NA_character_, "dam", rep(0.5, 100), 0.01, 20L, TRUE
  )
  expect_true(is.finite(trio$diagnostics$conflict_tail_p))
  expect_true(is.finite(duo$diagnostics$conflict_tail_p))
  expect_equal(trio$diagnostics$conflict_expected, 100 * .trio_conflict_probability(0.5, 0.01))
  expect_equal(duo$diagnostics$conflict_expected, 100 * 0.01 * (2 - 0.01))
})

test_that("an unobserved parent ID falls back to the other parent's duo evidence", {
  genotype <- rbind(
    sire = rep(NA_real_, 100),
    dam = rep(0, 100),
    child = c(2, rep(0, 99))
  )
  with_id <- .conflict_fit(
    genotype, "child", "sire", "dam", rep(0.5, 100), 0.01, 20L, TRUE
  )
  without_id <- .conflict_fit(
    genotype, "child", NA_character_, "dam", rep(0.5, 100), 0.01, 20L, TRUE
  )
  expect_identical(with_id$diagnostics, without_id$diagnostics)
  expect_identical(with_id$observed, 1)
  expect_equal(with_id$diagnostics$conflict_expected, 100 * 0.01 * (2 - 0.01))
})

test_that("fixed ceilings flag duo conflicts without inventing tail diagnostics", {
  genotype <- rbind(dam = rep(0, 100), child = c(2, rep(0, 99)))
  fit <- .conflict_fit(
    genotype, "child", NA_character_, "dam", rep(0.5, 100), 0.01, 20L,
    TRUE, max_conflict = 0.001
  )
  expect_true(fit$diagnostics$conflict_flag)
  expect_identical(fit$diagnostics$review_reason, "CONFLICT_EXCESS")
  expect_true(is.na(fit$diagnostics$conflict_expected))
  expect_true(is.na(fit$diagnostics$conflict_tail_p))
  expect_identical(fit$calibration$method, "fixed_ceiling")
})
