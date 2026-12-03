# test-preflight.R — Input, marker, sample identity, and batch safety checks

.preflight_fixture <- function(seed = 20260803L, n_snps = 150L) {
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = n_snps,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 2,
    missing_rate = 0,
    error_rate = 0,
    seed = seed
  ))
  marker_ids <- colnames(sim$genotype)
  marker_manifest <- data.frame(
    marker_id = marker_ids,
    reference_allele = "A",
    alternate_allele = "B",
    dosage_allele = "B",
    chromosome = "1",
    position = seq_along(marker_ids),
    block_id = marker_ids,
    platform_id = "PANEL1",
    coding_version = "ALT_DOSAGE_V1",
    stringsAsFactors = FALSE
  )
  test_ids <- setdiff(
    rownames(sim$genotype),
    c(sim$parents$sire_id, sim$parents$dam_id, sim$ref_sibs$individual_id)
  )
  sample_ids <- rownames(sim$genotype)
  role <- stats::setNames(rep("TEST", length(sample_ids)), sample_ids)
  role[sim$parents$sire_id] <- "SIRE"
  role[sim$parents$dam_id] <- "DAM"
  role[sim$ref_sibs$individual_id] <- "REF_SIB"
  family <- stats::setNames(rep("UNREGISTERED", length(sample_ids)), sample_ids)
  for (index in seq_len(nrow(sim$parents))) {
    family[c(sim$parents$sire_id[[index]], sim$parents$dam_id[[index]])] <-
      sim$parents$family_id[[index]]
  }
  family[sim$ref_sibs$individual_id] <- sim$ref_sibs$family_id
  labelled_test <- intersect(test_ids, names(sim$true_labels))
  family[labelled_test] <- sim$true_labels[labelled_test]
  sex <- stats::setNames(rep("UNKNOWN", length(sample_ids)), sample_ids)
  sex[sim$parents$sire_id] <- "MALE"
  sex[sim$parents$dam_id] <- "FEMALE"
  sample_manifest <- data.frame(
    sample_id = sample_ids,
    role = unname(role[sample_ids]),
    family_id = unname(family[sample_ids]),
    sex = unname(sex[sample_ids]),
    age_stage = ifelse(role[sample_ids] %in% c("SIRE", "DAM"), "PARENT", "OFFSPRING"),
    population_id = "POP1",
    batch_id = "BATCH1",
    platform_id = "PANEL1",
    external_identity_source = "SIMULATION",
    stringsAsFactors = FALSE
  )
  list(
    sim = sim,
    test_ids = test_ids,
    marker_manifest = marker_manifest,
    sample_manifest = sample_manifest
  )
}

test_that("preflight reports missing metadata without inventing validation", {
  fixture <- .preflight_fixture()
  result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    duplicate_check = "none"
  )

  expect_s3_class(result, "sibswift_preflight")
  expect_identical(result$status, "WARNING")
  expect_setequal(
    result$issues$issue_id,
    c("ALLELE_ORIENTATION_UNVERIFIED", "SAMPLE_CONTEXT_UNVERIFIED")
  )
  expect_identical(result$calibration_status, "NOT_CHECKED")
  expect_equal(nrow(result$sample_qc), length(rownames(fixture$sim$genotype)))
  expect_equal(nrow(result$marker_qc), ncol(fixture$sim$genotype))
})

test_that("complete aligned manifests pass and survive an RDS round trip", {
  fixture <- .preflight_fixture()
  result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )
  path <- tempfile(fileext = ".rds")
  on.exit(unlink(path), add = TRUE)
  saveRDS(result, path, version = 3L)

  expect_identical(result$status, "PASS")
  expect_equal(nrow(result$issues), 0L)
  expect_equal(result$batch_qc$batch_id, "BATCH1")
  expect_equal(result$batch_qc$p95_abs_af_shift, 0, tolerance = 1e-12)
  expect_identical(readRDS(path), result)
})

test_that("marker order and allele coding mismatches are hard failures", {
  fixture <- .preflight_fixture()
  reversed <- fixture$marker_manifest[rev(seq_len(nrow(fixture$marker_manifest))), ]
  wrong_allele <- fixture$marker_manifest
  wrong_allele$dosage_allele[[1L]] <- "A"
  order_result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = reversed,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )
  allele_result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = wrong_allele,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(order_result$status, "FAIL")
  expect_true("MARKER_ORDER_MISMATCH" %in% order_result$issues$issue_id)
  expect_identical(allele_result$status, "FAIL")
  expect_true("ALLELE_CONTRACT_MISMATCH" %in% allele_result$issues$issue_id)
})

test_that("sample role sex and reference-sibling-family conflicts are explicit", {
  fixture <- .preflight_fixture()
  manifest <- fixture$sample_manifest
  sire_id <- fixture$sim$parents$sire_id[[1L]]
  ref_sib_id <- fixture$sim$ref_sibs$individual_id[[1L]]
  manifest$role[manifest$sample_id == sire_id] <- "DAM"
  manifest$sex[manifest$sample_id == sire_id] <- "FEMALE"
  manifest$family_id[manifest$sample_id == ref_sib_id] <- "WRONG"
  result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(result$status, "FAIL")
  expect_true(all(c(
    "SAMPLE_ROLE_MISMATCH",
    "SEX_ROLE_CONFLICT",
    "REF_SIB_FAMILY_MISMATCH"
  ) %in% result$issues$issue_id))
})

test_that("reference-test genotype duplicates fail before assignment", {
  fixture <- .preflight_fixture()
  duplicate_id <- fixture$test_ids[[1L]]
  reference_id <- fixture$sim$parents$sire_id[[1L]]
  genotype <- fixture$sim$genotype
  genotype[duplicate_id, ] <- genotype[reference_id, ]
  result <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    duplicate_check = "fingerprint",
    min_duplicate_markers = 100L
  )

  expect_identical(result$status, "FAIL")
  expect_true("SAMPLE_DUPLICATE" %in% result$issues$issue_id)
  expect_equal(result$duplicate_candidates$reference_id, reference_id)
  expect_equal(result$duplicate_candidates$test_id, duplicate_id)
  expect_error(
    suppressMessages(assign_families(
      genotype,
      fixture$sim$parents,
      fixture$sim$ref_sibs,
      fixture$test_ids,
      backend = "R"
    )),
    "SAMPLE_DUPLICATE"
  )
})

test_that("a short panel reports that duplicate screening cannot decide", {
  fixture <- .preflight_fixture(n_snps = 60L)
  result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "fingerprint",
    min_duplicate_markers = 100L,
    min_batch_samples = 1L
  )

  expect_identical(result$status, "PASS")
  expect_true("DUPLICATE_PANEL_TOO_SHORT" %in% result$issues$issue_id)
  issue <- result$issues[
    result$issues$issue_id == "DUPLICATE_PANEL_TOO_SHORT", ,
    drop = FALSE
  ]
  expect_identical(issue$severity, "INFO")
  expect_match(issue$message, "does not mean", fixed = TRUE)
  expect_equal(nrow(result$duplicate_candidates), 0L)

  disabled <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "none",
    min_duplicate_markers = 100L,
    min_batch_samples = 1L
  )
  expect_false("DUPLICATE_PANEL_TOO_SHORT" %in% disabled$issues$issue_id)
})

test_that("fingerprint missing patterns are reported as a screening limit", {
  fixture <- .preflight_fixture(n_snps = 32L)
  genotype <- fixture$sim$genotype
  reference_id <- fixture$sim$parents$sire_id[[1L]]
  test_id <- fixture$test_ids[[1L]]
  markers <- colnames(genotype)
  genotype[reference_id, markers[[1L]]] <- NA_real_
  genotype[test_id, markers[[2L]]] <- NA_real_

  result <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    duplicate_check = "fingerprint",
    min_duplicate_markers = 10L,
    min_batch_samples = 1L
  )

  expect_true(
    "DUPLICATE_FINGERPRINT_MISSING_PATTERN" %in% result$issues$issue_id
  )
  issue <- result$issues[
    result$issues$issue_id == "DUPLICATE_FINGERPRINT_MISSING_PATTERN", ,
    drop = FALSE
  ]
  expect_identical(issue$severity, "INFO")
  expect_match(issue$message, "missing patterns", fixed = TRUE)
  expect_match(issue$message, "not proof", fixed = TRUE)
})

test_that("near-duplicate reference-test pairs reach the concordance check", {
  marker_ids <- sprintf("m%03d", seq_len(100L))
  genotype <- matrix(
    sample(0:2, 3 * 100, replace = TRUE),
    nrow = 3L,
    dimnames = list(c("REF1", "REF2", "TST1"), marker_ids)
  )
  genotype["TST1", ] <- genotype["REF1", ]
  genotype["TST1", "m001"] <- (genotype["REF1", "m001"] + 1) %% 3
  marker_qc <- data.frame(
    marker_id = marker_ids,
    missing_rate = 0,
    allele_frequency = 0.5,
    stringsAsFactors = FALSE
  )
  out <- .preflight_duplicates(
    genotype,
    reference_ids = c("REF1", "REF2"),
    test_ids = "TST1",
    marker_qc = marker_qc,
    duplicate_check = "fingerprint",
    duplicate_concordance = 0.98,
    min_duplicate_markers = 50L
  )

  expect_equal(out$table$reference_id, "REF1")
  expect_equal(out$table$test_id, "TST1")
  expect_equal(out$table$concordance, 0.99)
})

test_that("marker manifest hash ignores caller row names", {
  manifest <- data.frame(
    marker_id = c("m1", "m2", "m3"),
    reference_allele = "A",
    alternate_allele = "T",
    dosage_allele = "T",
    chromosome = "chr1",
    position = c(10, 20, 30),
    block_id = "chr1:0",
    platform_id = "P",
    coding_version = "V1",
    stringsAsFactors = FALSE
  )
  default <- .preflight_markers(manifest, manifest$marker_id)$data
  custom <- manifest
  row.names(custom) <- c("x", "y", "z")
  renamed <- .preflight_markers(custom, manifest$marker_id)$data

  expect_identical(.contract_hash(default), .contract_hash(renamed))
})

test_that("dual sire-dam roles fail before reference check", {
  fixture <- .preflight_fixture()
  parents <- fixture$sim$parents
  parents$dam_id[[2L]] <- parents$sire_id[[1L]]
  result <- assignment_preflight(
    fixture$sim$genotype,
    parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    duplicate_check = "none"
  )

  expect_identical(result$status, "FAIL")
  expect_true("DUAL_PARENT_ROLE" %in% result$issues$issue_id)
  expect_error(
    suppressMessages(assign_families(
      fixture$sim$genotype,
      parents,
      fixture$sim$ref_sibs,
      fixture$test_ids,
      backend = "R"
    )),
    "DUAL_PARENT_ROLE"
  )
})

test_that("batch frequency shifts remain warnings rather than assignment scores", {
  fixture <- .preflight_fixture()
  manifest <- fixture$sample_manifest
  half <- seq_len(floor(nrow(manifest) / 2L))
  manifest$batch_id[half] <- "BATCH_A"
  manifest$batch_id[-half] <- "BATCH_B"
  genotype <- fixture$sim$genotype
  genotype[manifest$sample_id[half], ] <- 0
  result <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = manifest,
    duplicate_check = "none",
    batch_shift_threshold = 0.01,
    min_batch_samples = 1L
  )

  expect_identical(result$status, "WARNING")
  expect_true("BATCH_SHIFT" %in% result$issues$issue_id)
  expect_true(all(result$batch_qc$p95_abs_af_shift > 0.01))
})

test_that("technical replicate concordance is reported from optional groups", {
  fixture <- .preflight_fixture()
  manifest <- fixture$sample_manifest
  manifest$technical_replicate_id <- NA_character_
  replicate_ids <- fixture$test_ids[1:2]
  manifest$technical_replicate_id[manifest$sample_id %in% replicate_ids] <- "REP1"
  genotype <- fixture$sim$genotype
  genotype[replicate_ids[[2L]], ] <- genotype[replicate_ids[[1L]], ]
  concordant <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )
  genotype[replicate_ids[[2L]], seq_len(20L)] <-
    (genotype[replicate_ids[[2L]], seq_len(20L)] + 1L) %% 3L
  discordant <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = manifest,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(concordant$status, "PASS")
  expect_equal(concordant$technical_replicate_qc$concordance, 1)
  expect_identical(discordant$status, "WARNING")
  expect_true(
    "TECHNICAL_REPLICATE_DISCORDANCE" %in% discordant$issues$issue_id
  )
})

test_that("replicates estimate the genotype error rate", {
  fixture <- .preflight_fixture()
  manifest <- fixture$sample_manifest
  manifest$technical_replicate_id <- NA_character_
  replicate_ids <- fixture$test_ids[1:2]
  manifest$technical_replicate_id[manifest$sample_id %in% replicate_ids] <- "REP1"
  genotype <- fixture$sim$genotype
  genotype[replicate_ids[[2L]], ] <- genotype[replicate_ids[[1L]], ]
  genotype[replicate_ids[[2L]], seq_len(20L)] <-
    (genotype[replicate_ids[[2L]], seq_len(20L)] + 1L) %% 3L

  run <- function(error_rate) {
    assignment_preflight(
      genotype,
      fixture$sim$parents,
      fixture$sim$ref_sibs,
      fixture$test_ids,
      marker_manifest = fixture$marker_manifest,
      sample_manifest = manifest,
      error_rate = error_rate,
      duplicate_check = "none",
      min_batch_samples = 1L
    )
  }

  optimistic <- run(0.001)
  qc <- optimistic$genotype_error_rate_qc
  expect_identical(qc$discordant_markers, 20L)
  expect_identical(qc$effective_markers, 150L)
  expect_equal(qc$estimate, 20 / (2 * 150))
  expect_gt(qc$lower_bound, 0.001)
  expect_true("GENOTYPE_ERROR_RATE_ESTIMATE" %in% optimistic$issues$issue_id)
  expect_true("GENOTYPE_ERROR_RATE_OPTIMISTIC" %in% optimistic$issues$issue_id)

  realistic <- run(0.1)
  expect_false("GENOTYPE_ERROR_RATE_OPTIMISTIC" %in% realistic$issues$issue_id)
  expect_true("GENOTYPE_ERROR_RATE_ESTIMATE" %in% realistic$issues$issue_id)
})

test_that("concordant replicates never look optimistic", {
  fixture <- .preflight_fixture()
  manifest <- fixture$sample_manifest
  manifest$technical_replicate_id <- NA_character_
  replicate_ids <- fixture$test_ids[1:2]
  manifest$technical_replicate_id[manifest$sample_id %in% replicate_ids] <- "REP1"
  genotype <- fixture$sim$genotype
  genotype[replicate_ids[[2L]], ] <- genotype[replicate_ids[[1L]], ]

  result <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = manifest,
    error_rate = 0.001,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(result$status, "PASS")
  expect_identical(result$genotype_error_rate_qc$discordant_markers, 0L)
  expect_equal(result$genotype_error_rate_qc$estimate, 0)
  expect_equal(result$genotype_error_rate_qc$lower_bound, 0)
  expect_false("GENOTYPE_ERROR_RATE_OPTIMISTIC" %in% result$issues$issue_id)
})

test_that("the error rate estimate is skipped without replicates", {
  fixture <- .preflight_fixture()
  result <- assignment_preflight(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    error_rate = 0.001,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(result$genotype_error_rate_qc$pairs, 0L)
  expect_true(is.na(result$genotype_error_rate_qc$estimate))
  expect_false("GENOTYPE_ERROR_RATE_ESTIMATE" %in% result$issues$issue_id)
  expect_false("GENOTYPE_ERROR_RATE_OPTIMISTIC" %in% result$issues$issue_id)
})

test_that("preflight catches frozen calibration drift", {
  fixture <- .preflight_fixture(n_snps = 80L)
  genotype <- fixture$sim$genotype
  marker_ids <- colnames(genotype)
  population_af <- stats::setNames(colMeans(genotype) / 2, marker_ids)
  error_rate <- stats::setNames(rep(0.001, length(marker_ids)), marker_ids)
  fold_assignments <- data.frame(
    scheme = "lofo",
    fold_id = "LOFO1",
    group_id = fixture$sim$parents$family_id[[1L]],
    individual_id = fixture$test_ids[[1L]],
    stringsAsFactors = FALSE
  )
  metadata <- .new_calibration_metadata(
    calibration_id = "preflight-fixture-v1",
    genotype = genotype,
    parents = fixture$sim$parents,
    ref_sibs = fixture$sim$ref_sibs,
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
      training = rownames(genotype),
      calibration = fixture$test_ids,
      validation = character(0)
    ),
    population = list(id = "POP1", batches = "BATCH1"),
    marker_blocks = stats::setNames(fixture$marker_manifest$block_id, marker_ids),
    observed_far = list(false_assignments = 0L, unknown_n = 1000L),
    resampling = list(method = "lofo", fold_assignments = fold_assignments),
    provenance = list(
      code_commit = "test",
      seed = 20260803L,
      created_at = "2026-08-03 00:00:00 UTC",
      session_info = "test"
    ),
    marker_manifest = fixture$marker_manifest
  )
  matched <- assignment_preflight(
    genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest,
    sample_manifest = fixture$sample_manifest,
    calibration_metadata = metadata,
    duplicate_check = "none",
    min_batch_samples = 1L
  )
  reversed_index <- rev(seq_len(ncol(genotype)))
  drifted <- assignment_preflight(
    genotype[, reversed_index, drop = FALSE],
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    fixture$test_ids,
    marker_manifest = fixture$marker_manifest[reversed_index, ],
    sample_manifest = fixture$sample_manifest,
    calibration_metadata = metadata,
    duplicate_check = "none",
    min_batch_samples = 1L
  )

  expect_identical(matched$status, "PASS")
  expect_identical(matched$calibration_status, "MATCHED")
  expect_identical(drifted$status, "FAIL")
  expect_identical(drifted$calibration_status, "MISMATCH")
  expect_true("CALIBRATION_CONTRACT_MISMATCH" %in% drifted$issues$issue_id)
})
