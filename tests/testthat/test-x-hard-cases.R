testthat::skip_on_cran()
# ============================================================================
# test-x-hard-cases.R — Regression tests for high-risk sibswift-X scenarios
# ============================================================================

test_that("compiled top-k retention keeps true families on clean data", {
  sim <- simulate_sibship_data(
    n_families = 6,
    n_snps = 400,
    n_offspring_per_family = 6,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 200
  )

  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  ll <- parentage_log_likelihood(
    sim$genotype, sim$parents, test_ids,
    error_rate = 0.001, backend = "cpp"
  )
  ranked <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    ll, colnames(ll), 3
  )
  family_id <- matrix(colnames(ll)[ranked$family_index], nrow = nrow(ll))

  retained <- vapply(seq_along(test_ids), function(ii) {
    sim$true_labels[[test_ids[[ii]]]] %in% family_id[ii, ]
  }, logical(1))

  expect_true(mean(retained) >= 0.95)
})

test_that("explicit background controls unknown assignments in duo-reference-sibling mode", {
  sim <- simulate_sibship_data(
    n_families = 5,
    n_snps = 800,
    n_offspring_per_family = 8,
    n_ref_sibs_per_family = 2,
    n_unknown = 25,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = 201
  )
  parents <- sim$parents
  parents$dam_id <- NA_character_
  test_ids <- c(
    grep("_OFF", rownames(sim$genotype), value = TRUE),
    grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
  )
  result <- suppressMessages(assign_families(
    sim$genotype,
    parents,
    sim$ref_sibs,
    test_ids = test_ids
  ))
  truth <- sim$true_labels[result$assignment$individual_id]
  known <- truth != "UNKNOWN"
  assigned_known <- known & result$assignment$status == "ASSIGNED"

  expect_gte(mean(result$assignment$status[known] == "ASSIGNED"), 0.95)
  expect_gte(
    mean(result$assignment$assigned_family[assigned_known] == truth[assigned_known]),
    0.98
  )
  expect_lte(mean(result$assignment$status[!known] == "ASSIGNED"), 0.1)
})

test_that("mislabeled reference siblings receive low trust and recover their genetic best family", {
  sim <- simulate_sibship_data(
    n_families = 4,
    n_snps = 600,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 4,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 202
  )

  ref_sibs <- sim$ref_sibs
  true_family <- ref_sibs$family_id[[1]]
  ref_sibs$family_id[[1]] <- setdiff(unique(ref_sibs$family_id), true_family)[[1]]

  trust <- ref_sib_evidence(sim$genotype, ref_sibs, sim$parents, error_rate = 0.001)

  expect_equal(trust$status[[1]], "MISASSIGNED")
  expect_equal(trust$suggested_family[[1]], true_family)
  expect_lt(trust$recorded_family_posterior[[1]], 0.05)
})

test_that("parent repair detects family-level parent record swaps", {
  sim <- simulate_sibship_data(
    n_families = 4,
    n_snps = 600,
    n_offspring_per_family = 8,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 203
  )

  corrupted <- sim$parents
  corrupted[1:2, c("sire_id", "dam_id")] <- corrupted[2:1, c("sire_id", "dam_id")]
  members <- data.frame(
    individual_id = names(sim$true_labels),
    family_id = unname(sim$true_labels),
    stringsAsFactors = FALSE
  )

  repair <- parent_repair_candidates(
    sim$genotype,
    corrupted,
    members,
    error_rate = 0.001,
    max_parent_pairs = 30
  )

  swapped <- repair[repair$family_id %in% sim$parents$family_id[1:2], ]
  expect_true(all(swapped$possible_parent_error))
  expect_true(all(swapped$delta_loglik > 0))
})

test_that("duo mode remains informative when one parent is missing", {
  sim <- simulate_sibship_data(
    n_families = 4,
    n_snps = 700,
    n_offspring_per_family = 8,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0.01,
    error_rate = 0.001,
    seed = 204
  )

  single_parent <- sim$parents
  single_parent$dam_id <- NA_character_
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  ll <- parentage_log_likelihood(
    sim$genotype, single_parent, test_ids,
    error_rate = 0.001, backend = "cpp"
  )
  ranked <- getFromNamespace(".topk_indices_cpp", test_pkg_name())(
    ll, colnames(ll), 3
  )
  family_id <- matrix(colnames(ll)[ranked$family_index], nrow = nrow(ll))

  retained <- vapply(seq_along(test_ids), function(ii) {
    sim$true_labels[[test_ids[[ii]]]] %in% family_id[ii, ]
  }, logical(1))

  expect_true(mean(retained) >= 0.75)
})
