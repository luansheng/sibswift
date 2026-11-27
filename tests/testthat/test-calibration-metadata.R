# ============================================================================
# test-calibration-metadata.R — Frozen calibration metadata contract
# ============================================================================

.calibration_metadata_fixture <- function(with_manifest = FALSE) {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 3,
    missing_rate = 0,
    error_rate = 0,
    seed = 20260718
  ))
  marker_ids <- colnames(sim$genotype)
  population_af <- stats::setNames(colMeans(sim$genotype) / 2, marker_ids)
  error_rate <- stats::setNames(rep(0.001, length(marker_ids)), marker_ids)
  marker_manifest <- data.frame(
    marker_id = marker_ids,
    reference_allele = "A",
    alternate_allele = "B",
    dosage_allele = "B",
    chromosome = "1",
    position = seq_along(marker_ids),
    block_id = unname(sim$marker_blocks[marker_ids]),
    platform_id = "PANEL1",
    coding_version = "ALT_DOSAGE_V1",
    stringsAsFactors = FALSE
  )
  test_ids <- setdiff(names(sim$true_labels), sim$ref_sibs$individual_id)
  fold_assignments <- data.frame(
    scheme = rep("lofo", 3L),
    fold_id = paste0("LOFO", seq_len(3L)),
    group_id = sim$parents$family_id,
    individual_id = paste0(sim$parents$family_id, "_OFF1"),
    stringsAsFactors = FALSE
  )
  metadata <- .new_calibration_metadata(
    calibration_id = "fixture-v1",
    genotype = sim$genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    population_af = population_af,
    error_rate = error_rate,
    thresholds = list(
      tau_known_bf = log(100),
      tau_gap_bf = log(10),
      tau_relation_bf = log(10),
      max_conflict = 0.1,
      min_effective_markers = 20L
    ),
    samples = list(
      training = rownames(sim$genotype),
      calibration = test_ids,
      validation = character(0)
    ),
    population = list(
      id = "simulated-population",
      batches = "simulation",
      description = "Unit-test fixture"
    ),
    marker_blocks = sim$marker_blocks,
    target_far = list(rate = 0.01, confidence = 0.95, min_unknown = 1000L),
    observed_far = list(false_assignments = 0L, unknown_n = 1002L),
    resampling = list(
      method = "family_component_grouped_crossfit",
      fold_assignments = fold_assignments
    ),
    provenance = list(
      code_commit = "test-commit",
      seed = 20260718L,
      created_at = "2026-07-18 00:00:00 UTC",
      session_info = "test-session"
    ),
    marker_manifest = if (with_manifest) marker_manifest else NULL
  )
  list(
    sim = sim,
    metadata = metadata,
    population_af = population_af,
    error_rate = error_rate,
    marker_manifest = marker_manifest
  )
}

test_that("calibration metadata freezes aligned model and provenance fields", {
  fixture <- .calibration_metadata_fixture()
  metadata <- fixture$metadata

  expect_s3_class(metadata, "sibswift_calibration_metadata")
  expect_identical(metadata$schema_version, "1.0.0")
  expect_identical(metadata$markers$ids, colnames(fixture$sim$genotype))
  expect_identical(names(metadata$parameters$population_af), metadata$markers$ids)
  expect_identical(names(metadata$parameters$error_rate), metadata$markers$ids)
  expect_identical(metadata$target_far$min_unknown, 1000L)
  expect_lt(abs(metadata$observed_far$upper - 0.003819), 1e-5)
  expect_invisible(.validate_calibration(metadata))
})

test_that("calibration schema 1.1 freezes marker allele and platform metadata", {
  fixture <- .calibration_metadata_fixture(with_manifest = TRUE)
  metadata <- fixture$metadata

  expect_identical(metadata$schema_version, "1.1.0")
  expect_identical(metadata$markers$manifest, fixture$marker_manifest)
  expect_identical(
    metadata$markers$manifest_hash,
    .contract_hash(fixture$marker_manifest)
  )
  expect_invisible(.match_calibration(
    metadata,
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    fixture$error_rate,
    fixture$sim$marker_blocks,
    marker_manifest = fixture$marker_manifest
  ))
  expect_error(.match_calibration(
    metadata,
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    fixture$error_rate,
    fixture$sim$marker_blocks
  ), "requires the frozen marker manifest")
  changed_manifest <- fixture$marker_manifest
  changed_manifest$alternate_allele[[1L]] <- "C"
  changed_manifest$dosage_allele[[1L]] <- "C"
  expect_error(.match_calibration(
    metadata,
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    fixture$error_rate,
    fixture$sim$marker_blocks,
    marker_manifest = changed_manifest
  ), "allele or platform manifest")
})

test_that("calibration metadata survives RDS round trips and new test batches", {
  fixture <- .calibration_metadata_fixture()
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(fixture$metadata, path, version = 3)
  restored <- readRDS(path)

  expect_identical(restored, fixture$metadata)
  genotype <- rbind(
    fixture$sim$genotype,
    NEW_TEST = fixture$sim$genotype["FAM001_OFF1", ]
  )
  expect_invisible(.match_calibration(
    metadata = restored,
    genotype = genotype,
    parents = fixture$sim$parents,
    ref_sibs = fixture$sim$ref_sibs,
    population_af = fixture$population_af,
    error_rate = fixture$error_rate,
    marker_blocks = fixture$sim$marker_blocks,
    ref_sib_contamination = 0.01
  ))
})

test_that("calibration compatibility fails explicitly on frozen-input drift", {
  fixture <- .calibration_metadata_fixture()
  metadata <- fixture$metadata
  genotype <- fixture$sim$genotype

  expect_error(.match_calibration(
    metadata,
    genotype[, rev(seq_len(ncol(genotype))), drop = FALSE],
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    fixture$error_rate,
    fixture$sim$marker_blocks
  ), "marker IDs")

  changed_af <- fixture$population_af
  changed_af[[1L]] <- changed_af[[1L]] + 0.001
  expect_error(.match_calibration(
    metadata,
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    changed_af,
    fixture$error_rate,
    fixture$sim$marker_blocks
  ), "population frequencies")

  changed_error <- fixture$error_rate
  changed_error[[1L]] <- 0.002
  expect_error(.match_calibration(
    metadata,
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    changed_error,
    fixture$sim$marker_blocks
  ), "error rates")

  changed_reference <- genotype
  changed_reference[fixture$sim$parents$sire_id[[1L]], 1L] <-
    (changed_reference[fixture$sim$parents$sire_id[[1L]], 1L] + 1L) %% 3L
  expect_error(.match_calibration(
    metadata,
    changed_reference,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$population_af,
    fixture$error_rate,
    fixture$sim$marker_blocks
  ), "reference records or genotypes")
})

test_that("calibration metadata rejects malformed samples and tampering", {
  fixture <- .calibration_metadata_fixture()
  metadata <- fixture$metadata
  metadata$thresholds$tau_known_bf <- 0
  expect_error(
    .validate_calibration(metadata),
    "frozen hash invariants"
  )

  expect_error(
    .new_calibration_metadata(
      calibration_id = "bad-samples",
      genotype = fixture$sim$genotype,
      parents = fixture$sim$parents,
      ref_sibs = fixture$sim$ref_sibs,
      population_af = fixture$population_af,
      error_rate = fixture$error_rate,
      thresholds = fixture$metadata$thresholds,
      samples = list(
        training = c(rownames(fixture$sim$genotype), "MISSING"),
        calibration = character(0),
        validation = character(0)
      ),
      population = list(id = "fixture"),
      resampling = list(
        method = "lofo",
        fold_assignments = fixture$metadata$resampling$fold_assignments
      )
    ),
    "must exist"
  )
})

test_that("Wilson interval rejects confidence one and covers boundaries", {
  expect_error(
    .wilson_interval(1L, 100L, confidence = 1),
    "less than 1"
  )
  expect_error(
    .wilson_interval(1L, 100L, confidence = 1.1),
    "confidence"
  )

  empty <- .wilson_interval(0L, 0L, confidence = 0.95)
  expect_true(all(is.na(empty)))

  all_fail <- .wilson_interval(0L, 5L, confidence = 0)
  expect_identical(unname(all_fail), c(0, 0))
  expect_true(all(is.finite(all_fail)))

  all_pass <- .wilson_interval(5L, 5L, confidence = 0.95)
  expect_identical(unname(all_pass[["upper"]]), 1)
  expect_lt(all_pass[["lower"]], 1)
  expect_true(all(is.finite(all_pass)))
})
