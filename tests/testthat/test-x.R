testthat::skip_on_cran()
# ============================================================================
# test-x.R — sibswift-X mode-aware likelihood and repair helpers
# ============================================================================

test_that("classify_assignment_mode covers all supported evidence modes", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 100,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0
  )

  full_mode <- classify_assignment_mode(sim$genotype, sim$parents, sim$ref_sibs)
  expect_true(all(full_mode$mode == "trio_ref_sib"))

  single_parent <- sim$parents
  single_parent$dam_id <- NA_character_
  duo_mode <- classify_assignment_mode(sim$genotype, single_parent, sim$ref_sibs)
  expect_true(all(duo_mode$mode == "duo_ref_sib"))

  sibling_mode <- classify_assignment_mode(sim$genotype, parents = NULL, ref_sibs = sim$ref_sibs)
  expect_true(all(sibling_mode$mode == "ref_sib_only"))

  parent_only <- classify_assignment_mode(sim$genotype, sim$parents, ref_sibs = NULL)
  expect_true(all(parent_only$mode == "trio_no_ref_sib"))

  result_label <- getFromNamespace(".result_mode_label", test_pkg_name())
  expect_equal(
    unname(vapply(
      c("trio_ref_sib", "duo_ref_sib", "ref_sib_only", "trio_no_ref_sib", "duo_no_ref_sib"),
      result_label,
      character(1)
    )),
    c("trio+ref_sib", "duo+ref_sib", "ref_sib-only", "parent-only", "parent-only")
  )
})

test_that("classify_assignment_mode infers known parents from IDs when genotype is omitted", {
  parents <- data.frame(
    family_id = c("F1", "F2"),
    sire_id = c("S1", "S2"),
    dam_id = c("D1", "D2"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c("A1", "A2"),
    family_id = c("F1", "F2"),
    stringsAsFactors = FALSE
  )

  mode <- classify_assignment_mode(parents = parents, ref_sibs = ref_sibs)
  expect_true(all(mode$mode == "trio_ref_sib"))
})

test_that("mode detection counts only non-missing parent genetic evidence", {
  genotype <- rbind(
    S0 = rep(NA_real_, 4L),
    D0 = rep(NA_real_, 4L),
    S1 = c(0, NA, 1, 2),
    D2 = rep(2, 4L),
    S2 = rep(0, 4L),
    A0 = rep(0, 4L),
    A1 = rep(1, 4L),
    A2 = rep(1, 4L)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  parents <- data.frame(
    family_id = c("F0", "F1", "F2"),
    sire_id = c("S0", "S1", "S2"),
    dam_id = c("D0", NA_character_, "D2"),
    stringsAsFactors = FALSE
  )
  ref_sibs <- data.frame(
    individual_id = c("A0", "A1", "A2"),
    family_id = c("F0", "F1", "F2"),
    weight = 1,
    stringsAsFactors = FALSE
  )
  parent_list <- list(
    F0 = list(
      sire_id = "S0", dam_id = "D0",
      sire_geno = rep(NA_real_, 4L), dam_geno = rep(NA_real_, 4L)
    ),
    F1 = list(
      sire_id = "S1", dam_id = NA_character_,
      sire_geno = c(0, NA, 1, 2), dam_geno = rep(NA_real_, 4L)
    ),
    F2 = list(
      sire_id = "S2", dam_id = "D2",
      sire_geno = rep(0, 4L), dam_geno = rep(2, 4L)
    )
  )

  from_df <- classify_assignment_mode(genotype, parents, ref_sibs)
  from_list <- classify_assignment_mode(genotype, parent_list, ref_sibs)
  expect_identical(from_df, from_list)
  expect_identical(from_df$has_sire, c(FALSE, TRUE, TRUE))
  expect_identical(from_df$has_dam, c(FALSE, FALSE, TRUE))
  expect_identical(from_df$n_known_parents, c(0L, 1L, 2L))
  expect_identical(
    from_df$mode,
    c("ref_sib_only", "duo_ref_sib", "trio_ref_sib")
  )

  entries <- .normalize_parents(parents, genotype)
  expect_identical(entries$F0$sire_id, "S0")
  expect_identical(entries$F0$dam_id, "D0")
  expect_null(entries$F0$sire_geno)
  expect_null(entries$F0$dam_geno)
  expect_identical(entries$F1$sire_geno, stats::setNames(c(0, NA, 1, 2), colnames(genotype)))
  expect_false(.has_genetic_evidence(numeric(0)))
  expect_identical(
    classify_assignment_mode(parents = parents, ref_sibs = ref_sibs)$mode,
    c("trio_ref_sib", "duo_ref_sib", "trio_ref_sib")
  )
})

test_that("parentage_log_likelihood ranks true families highly for clean trio data", {
  sim <- simulate_sibship_data(
    n_families = 4,
    n_snps = 300,
    n_offspring_per_family = 6,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 10
  )

  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  ll <- parentage_log_likelihood(sim$genotype, sim$parents, test_ids, error_rate = 0.001)

  expect_equal(dim(ll), c(length(test_ids), nrow(sim$parents)))
  expect_equal(dim(attr(ll, "effective_marker_count")), dim(ll))
  expect_true(all(attr(ll, "parent_mode") == "trio"))

  top1 <- colnames(ll)[max.col(ll, ties.method = "first")]
  accuracy <- mean(top1 == sim$true_labels[test_ids])
  expect_true(accuracy >= 0.8)
})

test_that("parentage_log_likelihood estimates background frequencies without test individuals", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 80,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 314
  )
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  reference_ids <- setdiff(rownames(sim$genotype), test_ids)
  reference_af <- colMeans(sim$genotype[reference_ids, , drop = FALSE]) / 2

  estimated <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001, backend = "R"
  )
  supplied <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001, population_af = reference_af, backend = "R"
  )
  expect_equal(estimated, supplied, tolerance = 1e-12, ignore_attr = TRUE)

  expect_error(
    parentage_log_likelihood(
      sim$genotype, sim$parents, rownames(sim$genotype),
      error_rate = 0.001, backend = "R"
    ),
    "population_af.*required"
  )
  expect_no_error(parentage_log_likelihood(
    sim$genotype, sim$parents, rownames(sim$genotype),
    error_rate = 0.001,
    population_af = rep(0.5, ncol(sim$genotype)),
    backend = "R"
  ))
  expect_error(
    parentage_log_likelihood(
      sim$genotype, sim$parents, test_ids,
      error_rate = 0.001,
      population_af = stats::setNames(0.5, colnames(sim$genotype)[[1L]]),
      backend = "R"
    ),
    "named .*population_af.*scalar"
  )
  expect_no_error(parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001,
    population_af = 0.5,
    backend = "R"
  ))
})

test_that("parentage_log_likelihood supports single-parent duo scoring", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 150,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0.01,
    error_rate = 0.001
  )

  single_parent <- sim$parents
  single_parent$dam_id <- NA_character_
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  ll <- parentage_log_likelihood(sim$genotype, single_parent, test_ids, error_rate = 0.001)

  expect_equal(dim(ll), c(length(test_ids), nrow(single_parent)))
  expect_true(all(attr(ll, "parent_mode") == "duo_sire"))
  expect_true(any(is.finite(ll)))
})

test_that("assignment_diagnostics returns open-set diagnostics", {
  score <- matrix(c(
    10, 5, 2,
    3, 4, 9
  ), nrow = 2, byrow = TRUE)
  rownames(score) <- c("IND1", "IND2")
  colnames(score) <- c("F1", "F2", "F3")

  background <- c(IND1 = 6, IND2 = 8)
  diag <- assignment_diagnostics(score, background = background)

  expect_equal(diag$top1_family, c("F1", "F3"))
  expect_equal(diag$score_gap, c(5, 5))
  expect_equal(diag$background_score, unname(background))
  expect_equal(diag$known_vs_unknown_llr, c(4, 1))
})

test_that("assignment_diagnostics preserves infinite evidence ordering", {
  score <- matrix(
    c(Inf, 2, NA, -Inf),
    nrow = 2,
    byrow = TRUE,
    dimnames = list(c("I1", "I2"), c("F1", "F2"))
  )
  diagnostic <- assignment_diagnostics(score)

  expect_equal(diagnostic$top1_family, c("F1", "F2"))
  expect_equal(diagnostic$known_vs_unknown_llr, c(Inf, -Inf))
  expect_equal(diagnostic$score_gap, c(Inf, Inf))
})

test_that("ref_sib_evidence flags a deliberately mislabeled reference sibling", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 500,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 3,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 20
  )

  ref_sibs <- sim$ref_sibs
  true_family <- ref_sibs$family_id[[1]]
  wrong_family <- setdiff(unique(ref_sibs$family_id), true_family)[[1]]
  ref_sibs$family_id[[1]] <- wrong_family

  trust <- ref_sib_evidence(sim$genotype, ref_sibs, sim$parents, error_rate = 0.001)

  expect_equal(trust$status[[1]], "MISASSIGNED")
  expect_equal(trust$suggested_family[[1]], true_family)
  expect_lt(trust$recorded_family_posterior[[1]], 0.05)
  expect_true(all(!is.na(trust$responsibility)))
})

test_that("parent_repair_candidates proposes better parent pairs for swapped records", {
  sim <- simulate_sibship_data(
    n_families = 3,
    n_snps = 400,
    n_offspring_per_family = 6,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 30
  )

  corrupted <- sim$parents
  corrupted[1:2, c("sire_id", "dam_id")] <- corrupted[2:1, c("sire_id", "dam_id")]
  members <- data.frame(
    individual_id = names(sim$true_labels),
    family_id = unname(sim$true_labels),
    stringsAsFactors = FALSE
  )
  members <- members[members$family_id != "UNKNOWN", ]

  repair <- parent_repair_candidates(
    sim$genotype,
    corrupted,
    members,
    error_rate = 0.001,
    max_parent_pairs = 20
  )

  fam1 <- repair[repair$family_id == sim$parents$family_id[[1]], ]
  expect_true(fam1$possible_parent_error)
  expect_gt(fam1$delta_loglik, 0)
})
