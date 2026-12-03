# ============================================================================
# preflight.R — Input, marker, sample identity, and batch safety checks
# ============================================================================

#' Preflight sibswift assignment inputs
#'
#' Validate assignment inputs before reference checking or family scoring. The
#' preflight separates hard input-contract failures from warnings about missing
#' metadata or batch drift. It never changes reference records or contributes
#' a score to the assignment model.
#'
#' @param genotype Numeric matrix with individuals in rows, markers in columns,
#'   and dosage encoding `0/1/2/NA`.
#' @param parents Optional parent information accepted by [assign_families()].
#' @param ref_sibs Optional reference-sibling information accepted by [assign_families()].
#' @param test_ids Character vector of test IDs. If `NULL`, all individuals not
#'   used as parents or reference siblings are checked as tests.
#' @param marker_manifest Optional data frame with `marker_id`,
#'   `reference_allele`, `alternate_allele`, `dosage_allele`, `chromosome`,
#'   `position`, `block_id`, `platform_id`, and `coding_version`.
#' @param sample_manifest Optional data frame with `sample_id`, `role`,
#'   `family_id`, `sex`, `age_stage`, `population_id`, `batch_id`,
#'   `platform_id`, and `external_identity_source`. An optional
#'   `technical_replicate_id` groups independently genotyped replicates.
#' @param calibration_metadata Optional frozen internal calibration metadata.
#'   When supplied, marker order, block mapping, reference records, population
#'   frequencies, error rates, and contamination are checked against it.
#' @param marker_blocks Optional marker-to-block mapping used with
#'   `calibration_metadata`. If omitted, `marker_manifest$block_id` or the
#'   frozen mapping is used.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker, in
#'   `[0, 1]`. Used with `calibration_metadata`; if omitted, the frozen values
#'   are used. This is not the `reference_allele` and not the folded
#'   minor-allele frequency.
#' @param error_rate Optional genotype error rates. When
#'   `calibration_metadata` is supplied these are checked against the frozen
#'   values. When technical replicates are available the mean is also compared
#'   with the error rate those replicates imply, and an optimistic value is
#'   reported.
#' @param ref_sib_contamination Optional reference-sibling observation-contamination rate
#'   used with `calibration_metadata`. If omitted, the frozen value is used.
#' @param duplicate_check Duplicate screening mode. `"fingerprint"` proposes
#'   reference-test pairs using a deterministic informative-marker fingerprint
#'   and verifies them on all jointly called markers. The fingerprint groups
#'   records by exact 8-marker missing patterns, so pairs whose missing patterns
#'   differ may not be proposed. Full-marker concordance verifies only proposed
#'   pairs; an empty `duplicate_candidates` table is not proof that no duplicate
#'   exists. An INFO issue records this limitation when relevant. `"none"`
#'   disables screening.
#' @param duplicate_concordance Minimum full-marker concordance for reporting a
#'   proposed reference-test duplicate.
#' @param min_duplicate_markers Minimum jointly called markers required for a
#'   duplicate decision. When the panel has fewer markers than this threshold,
#'   screening cannot decide and an INFO issue reports that the empty candidate
#'   table is not a negative duplicate result. The threshold is never lowered
#'   automatically.
#' @param batch_shift_threshold Maximum tolerated batch-versus-pooled 95th
#'   percentile absolute allele-frequency difference before a warning.
#' @param min_batch_samples Minimum batch size for applying the shift warning.
#' @param replicate_concordance Minimum concordance expected between
#'   rows sharing a non-missing `technical_replicate_id`.
#' @details Fingerprint duplicate screening is a candidate search, not a
#'   complete all-pairs comparison. Two INFO issue IDs describe its limits:
#'   `DUPLICATE_PANEL_TOO_SHORT` when the marker count is below
#'   `min_duplicate_markers`, and `DUPLICATE_FINGERPRINT_MISSING_PATTERN` when
#'   missing calls occur in the fingerprint markers. Neither issue changes
#'   `status`, `duplicate_candidates`, or the screening algorithm; they prevent
#'   an empty table from being read as proof of no duplicates.
#' @return An `sibswift_preflight` object containing `status`, structured `issues`,
#'   sample, marker, and batch QC tables, technical replicate concordance, the
#'   `genotype_error_rate_qc` estimate derived from those replicates, duplicate
#'   candidates, normalized manifests, parameters, and a reproducibility
#'   contract.
#' @family quality-control
#' @examples
#' sim <- simulate_sibship_data(n_families = 2, n_snps = 100, seed = 1)
#' checked <- assignment_preflight(
#'   sim$genotype,
#'   sim$parents,
#'   sim$ref_sibs,
#'   duplicate_check = "none"
#' )
#' checked$status
#' @export
assignment_preflight <- function(genotype, parents = NULL, ref_sibs = NULL,
                           test_ids = NULL, marker_manifest = NULL,
                           sample_manifest = NULL,
                           calibration_metadata = NULL,
                           marker_blocks = NULL, population_af = NULL,
                           error_rate = NULL, ref_sib_contamination = NULL,
                           duplicate_check = c("fingerprint", "none"),
                           duplicate_concordance = 0.999,
                           min_duplicate_markers = 100L,
                           batch_shift_threshold = 0.15,
                           min_batch_samples = 10L,
                           replicate_concordance = 0.995) {
  duplicate_check <- match.arg(duplicate_check)
  checkmate::assert_number(duplicate_concordance, lower = 0, upper = 1)
  checkmate::assert_count(min_duplicate_markers, positive = TRUE)
  checkmate::assert_number(batch_shift_threshold, lower = 0, upper = 1)
  checkmate::assert_count(min_batch_samples, positive = TRUE)
  checkmate::assert_number(
    replicate_concordance,
    lower = 0,
    upper = 1
  )
  .validate_genotype_matrix(genotype)

  input <- .prepare_assign_input(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    run_preflight = FALSE
  )
  .preflight_normalized(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    parent_entries = input$parent_entries,
    ref_sib_table = input$ref_sib_table,
    test_ids = input$test_ids,
    marker_manifest = marker_manifest,
    sample_manifest = sample_manifest,
    calibration_metadata = calibration_metadata,
    marker_blocks = marker_blocks,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    duplicate_check = duplicate_check,
    duplicate_concordance = duplicate_concordance,
    min_duplicate_markers = min_duplicate_markers,
    batch_shift_threshold = batch_shift_threshold,
    min_batch_samples = min_batch_samples,
    replicate_concordance = replicate_concordance
  )
}

#' Print an sibswift preflight result
#'
#' @param x An `sibswift_preflight` object.
#' @param ... Additional arguments, currently ignored.
#' @return `x`, invisibly.
#' @family quality-control
#' @export
print.sibswift_preflight <- function(x, ...) {
  cli::cli_h2(paste(.brand(), "input preflight"))
  cli::cli_text(sprintf("Status: %s", x$status))
  severity_n <- table(factor(
    x$issues$severity,
    levels = c("ERROR", "WARNING", "INFO")
  ))
  cli::cli_text(sprintf(
    "Issues: %d errors, %d warnings, %d information",
    severity_n[["ERROR"]],
    severity_n[["WARNING"]],
    severity_n[["INFO"]]
  ))
  cli::cli_text(sprintf(
    "Checked %d samples and %d markers.",
    nrow(x$sample_qc),
    nrow(x$marker_qc)
  ))
  invisible(x)
}

.preflight_normalized <- function(
  genotype, parents, ref_sibs, parent_entries, ref_sib_table, test_ids,
  marker_manifest = NULL, sample_manifest = NULL,
  calibration_metadata = NULL, marker_blocks = NULL, population_af = NULL,
  error_rate = NULL, ref_sib_contamination = NULL,
  duplicate_check = "fingerprint", duplicate_concordance = 0.999,
  min_duplicate_markers = 100L, batch_shift_threshold = 0.15,
  min_batch_samples = 10L, replicate_concordance = 0.995) {
  parent_map <- .parent_map(parent_entries)
  reference_ids <- union(.parent_ids(parent_entries), ref_sib_table$individual_id)
  analysed_ids <- union(reference_ids, test_ids)
  issues <- .preflight_role_issues(parent_map, ref_sib_table, test_ids)

  marker_result <- .preflight_markers(
    marker_manifest,
    colnames(genotype)
  )
  sample_result <- .preflight_samples(
    sample_manifest = sample_manifest,
    genotype_ids = rownames(genotype),
    analysed_ids = analysed_ids,
    parent_map = parent_map,
    ref_sib_table = ref_sib_table,
    test_ids = test_ids,
    marker_manifest = marker_result$data
  )
  issues <- .bind_preflight_issues(
    issues,
    marker_result$issues,
    sample_result$issues
  )

  qc <- .preflight_qc(
    genotype = genotype[analysed_ids, , drop = FALSE],
    parent_map = parent_map,
    ref_sib_table = ref_sib_table,
    test_ids = test_ids,
    marker_manifest = marker_result$data,
    sample_manifest = sample_result$data
  )
  batch_result <- .preflight_batch_qc(
    genotype = genotype,
    marker_qc = qc$marker,
    sample_manifest = sample_result$data,
    analysed_ids = analysed_ids,
    batch_shift_threshold = batch_shift_threshold,
    min_batch_samples = min_batch_samples
  )
  issues <- .bind_preflight_issues(issues, batch_result$issues)
  replicate_result <- .preflight_replicate_qc(
    genotype = genotype,
    sample_manifest = sample_result$data,
    analysed_ids = analysed_ids,
    min_effective_markers = min_duplicate_markers,
    min_concordance = replicate_concordance
  )
  issues <- .bind_preflight_issues(issues, replicate_result$issues)
  error_rate_result <- .preflight_error_rate_qc(
    replicate_table = replicate_result$table,
    error_rate = error_rate,
    min_effective_markers = min_duplicate_markers
  )
  issues <- .bind_preflight_issues(issues, error_rate_result$issues)

  duplicate_result <- .preflight_duplicates(
    genotype = genotype,
    reference_ids = reference_ids,
    test_ids = test_ids,
    marker_qc = qc$marker,
    duplicate_check = duplicate_check,
    duplicate_concordance = duplicate_concordance,
    min_duplicate_markers = min_duplicate_markers
  )
  if (nrow(duplicate_result$table) > 0L) {
    duplicate_issues <- lapply(seq_len(nrow(duplicate_result$table)), function(index) {
      row <- duplicate_result$table[index, , drop = FALSE]
      .preflight_issue(
        issue_id = "SAMPLE_DUPLICATE",
        severity = "ERROR",
        scope = "SAMPLE",
        entity_id = paste(row$reference_id, row$test_id, sep = "|"),
        message = sprintf(
          "Reference %s and test %s have %.5f concordance across %d called markers.",
          row$reference_id,
          row$test_id,
          row$concordance,
          row$effective_markers
        )
      )
    })
    issues <- .bind_preflight_issues(issues, duplicate_issues)
  }
  if (duplicate_result$truncated) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        issue_id = "DUPLICATE_SCAN_TRUNCATED",
        severity = "WARNING",
        scope = "SAMPLE",
        entity_id = NA_character_,
        message = "The fingerprint candidate limit was reached; duplicate screening is incomplete."
      )
    )
  }
  if (duplicate_result$panel_too_short) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        issue_id = "DUPLICATE_PANEL_TOO_SHORT",
        severity = "INFO",
        scope = "MARKER",
        entity_id = NA_character_,
        message = sprintf(
          paste0(
            "Duplicate screening cannot decide at min_duplicate_markers = %d ",
            "because the panel has only %d markers; an empty ",
            "duplicate_candidates table does not mean that no duplicate exists."
          ),
          as.integer(min_duplicate_markers),
          ncol(genotype)
        )
      )
    )
  }
  if (duplicate_result$missing_pattern_limited) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        issue_id = "DUPLICATE_FINGERPRINT_MISSING_PATTERN",
        severity = "INFO",
        scope = "SAMPLE",
        entity_id = NA_character_,
        message = paste0(
          "Fingerprint duplicate screening compares exact missing patterns ",
          "within 8-marker bands; pairs whose missing patterns differ may not ",
          "be proposed. Full-marker concordance verifies proposed pairs only, ",
          "so an empty duplicate_candidates table is not proof of no duplicates."
        )
      )
    )
  }

  calibration_result <- .preflight_calibration(
    metadata = calibration_metadata,
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    marker_manifest = marker_result$data,
    marker_blocks = marker_blocks,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  issues <- .bind_preflight_issues(issues, calibration_result$issues)
  status <- if (any(issues$severity == "ERROR")) {
    "FAIL"
  } else if (any(issues$severity == "WARNING")) {
    "WARNING"
  } else {
    "PASS"
  }
  contract_payload <- list(
    marker_ids = colnames(genotype),
    analysed_ids = analysed_ids,
    reference_ids = reference_ids,
    test_ids = test_ids,
    parent_map = parent_map,
    ref_sib_map = ref_sib_table[, c("individual_id", "family_id", "weight"), drop = FALSE],
    marker_manifest = marker_result$data,
    sample_manifest = sample_result$data
  )
  out <- list(
    schema_version = "1.0.0",
    status = status,
    issues = issues,
    sample_qc = qc$sample,
    marker_qc = qc$marker,
    batch_qc = batch_result$table,
    technical_replicate_qc = replicate_result$table,
    genotype_error_rate_qc = error_rate_result[
      c("estimate", "lower_bound", "pairs", "effective_markers",
        "discordant_markers")
    ],
    duplicate_candidates = duplicate_result$table,
    marker_manifest = marker_result$data,
    sample_manifest = sample_result$data,
    calibration_status = calibration_result$status,
    params = list(
      duplicate_check = duplicate_check,
      duplicate_concordance = duplicate_concordance,
      min_duplicate_markers = as.integer(min_duplicate_markers),
      batch_shift_threshold = batch_shift_threshold,
      min_batch_samples = as.integer(min_batch_samples),
      replicate_concordance = replicate_concordance
    ),
    contract = c(
      contract_payload,
      list(hash = .contract_hash(contract_payload))
    )
  )
  class(out) <- c("sibswift_preflight", "list")
  out
}

.preflight_markers <- function(marker_manifest, marker_ids) {
  if (is.null(marker_manifest)) {
    return(list(
      data = NULL,
      issues = .preflight_issue(
        issue_id = "ALLELE_ORIENTATION_UNVERIFIED",
        severity = "WARNING",
        scope = "MARKER",
        entity_id = NA_character_,
        message = "No marker manifest was supplied; allele orientation and platform remain unverified."
      )
    ))
  }
  if (!is.data.frame(marker_manifest)) {
    cli::cli_abort("`marker_manifest` must be a data frame.")
  }
  required <- c(
    "marker_id", "reference_allele", "alternate_allele", "dosage_allele",
    "chromosome", "position", "block_id", "platform_id", "coding_version"
  )
  if (!all(required %in% names(marker_manifest))) {
    cli::cli_abort(c(
      "`marker_manifest` is missing required columns.",
      "x" = "Required: {.field {required}}"
    ))
  }
  manifest <- as.data.frame(marker_manifest[, required, drop = FALSE], stringsAsFactors = FALSE)
  character_fields <- setdiff(required, "position")
  manifest[character_fields] <- lapply(manifest[character_fields], as.character)
  row.names(manifest) <- NULL
  issues <- .empty_preflight_issues()
  invalid_id <- is.na(manifest$marker_id) | manifest$marker_id == ""
  if (any(invalid_id) || anyDuplicated(manifest$marker_id)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "MARKER_ID_INVALID", "ERROR", "MARKER", NA_character_,
        "Marker manifest IDs must be unique and non-empty."
      )
    )
  }
  if (!identical(manifest$marker_id, marker_ids)) {
    issue_id <- if (setequal(manifest$marker_id, marker_ids)) {
      "MARKER_ORDER_MISMATCH"
    } else {
      "MARKER_CONTRACT_MISMATCH"
    }
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        issue_id, "ERROR", "MARKER", NA_character_,
        "Marker manifest IDs and order must match genotype columns exactly."
      )
    )
  }
  allele_fields <- c("reference_allele", "alternate_allele", "dosage_allele")
  invalid_allele <- Reduce(`|`, lapply(manifest[allele_fields], function(value) {
    is.na(value) | value == ""
  }))
  invalid_allele <- invalid_allele |
    manifest$reference_allele == manifest$alternate_allele |
    manifest$dosage_allele != manifest$alternate_allele
  if (any(invalid_allele)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "ALLELE_CONTRACT_MISMATCH", "ERROR", "MARKER",
        paste(utils::head(manifest$marker_id[invalid_allele], 5L), collapse = "|"),
        "Reference alternate and dosage alleles do not satisfy ALT-dosage coding."
      )
    )
  }
  required_text <- c("block_id", "platform_id", "coding_version")
  invalid_text <- Reduce(`|`, lapply(manifest[required_text], function(value) {
    is.na(value) | value == ""
  }))
  if (any(invalid_text)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "MARKER_METADATA_MISSING", "ERROR", "MARKER",
        paste(utils::head(manifest$marker_id[invalid_text], 5L), collapse = "|"),
        "Marker block platform and coding version must be non-missing."
      )
    )
  }
  invalid_position <- is.na(manifest$chromosome) | manifest$chromosome == "" |
    is.na(suppressWarnings(as.numeric(manifest$position)))
  if (any(invalid_position)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "MARKER_COORDINATE_UNVERIFIED", "WARNING", "MARKER",
        paste(utils::head(manifest$marker_id[invalid_position], 5L), collapse = "|"),
        "Some marker chromosome or position values are unavailable."
      )
    )
  }
  list(data = manifest, issues = issues)
}

.preflight_samples <- function(
  sample_manifest, genotype_ids, analysed_ids, parent_map, ref_sib_table,
  test_ids, marker_manifest) {
  if (is.null(sample_manifest)) {
    return(list(
      data = NULL,
      issues = .preflight_issue(
        issue_id = "SAMPLE_CONTEXT_UNVERIFIED",
        severity = "WARNING",
        scope = "SAMPLE",
        entity_id = NA_character_,
        message = "No sample manifest was supplied; role batch platform and external identity remain unverified."
      )
    ))
  }
  if (!is.data.frame(sample_manifest)) {
    cli::cli_abort("`sample_manifest` must be a data frame.")
  }
  required <- c(
    "sample_id", "role", "family_id", "sex", "age_stage",
    "population_id", "batch_id", "platform_id", "external_identity_source"
  )
  if (!all(required %in% names(sample_manifest))) {
    cli::cli_abort(c(
      "`sample_manifest` is missing required columns.",
      "x" = "Required: {.field {required}}"
    ))
  }
  optional <- intersect("technical_replicate_id", names(sample_manifest))
  manifest <- as.data.frame(
    sample_manifest[, c(required, optional), drop = FALSE],
    stringsAsFactors = FALSE
  )
  manifest[] <- lapply(manifest, as.character)
  manifest$role <- toupper(manifest$role)
  manifest$sex <- toupper(manifest$sex)
  issues <- .empty_preflight_issues()
  invalid_id <- is.na(manifest$sample_id) | manifest$sample_id == ""
  if (any(invalid_id) || anyDuplicated(manifest$sample_id)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_ID_INVALID", "ERROR", "SAMPLE", NA_character_,
        "Sample manifest IDs must be unique and non-empty."
      )
    )
  }
  missing_samples <- setdiff(analysed_ids, manifest$sample_id)
  extra_samples <- setdiff(manifest$sample_id, genotype_ids)
  if (length(missing_samples) > 0L || length(extra_samples) > 0L) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_CONTRACT_MISMATCH", "ERROR", "SAMPLE",
        paste(utils::head(c(missing_samples, extra_samples), 5L), collapse = "|"),
        "The sample manifest must cover analysed IDs and cannot contain IDs absent from genotype."
      )
    )
  }
  valid_role <- c("SIRE", "DAM", "REF_SIB", "TEST", "OTHER")
  if (anyNA(manifest$role) || any(!manifest$role %in% valid_role)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_ROLE_INVALID", "ERROR", "SAMPLE", NA_character_,
        "Sample roles must be SIRE DAM REF_SIB TEST or OTHER."
      )
    )
  }
  required_text <- setdiff(required, c("sample_id", "role", "sex"))
  invalid_text <- Reduce(`|`, lapply(manifest[required_text], function(value) {
    is.na(value) | value == ""
  }))
  if (any(invalid_text)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_METADATA_MISSING", "ERROR", "SAMPLE",
        paste(utils::head(manifest$sample_id[invalid_text], 5L), collapse = "|"),
        "Family stage population batch platform and identity-source fields must be explicit."
      )
    )
  }
  valid_sex <- c("MALE", "FEMALE", "UNKNOWN", "NOT_APPLICABLE")
  if (anyNA(manifest$sex) || any(!manifest$sex %in% valid_sex)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_SEX_INVALID", "ERROR", "SAMPLE", NA_character_,
        "Sample sex must be MALE FEMALE UNKNOWN or NOT_APPLICABLE."
      )
    )
  }
  role_map <- .preflight_expected_roles(parent_map, ref_sib_table, test_ids)
  observed_role <- manifest$role[match(role_map$sample_id, manifest$sample_id)]
  role_mismatch <- is.na(observed_role) | observed_role != role_map$role
  if (any(role_mismatch)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SAMPLE_ROLE_MISMATCH", "ERROR", "SAMPLE",
        paste(utils::head(role_map$sample_id[role_mismatch], 5L), collapse = "|"),
        "Sample manifest roles do not match the supplied parent, reference-sibling, and test records."
      )
    )
  }
  manifest_index <- match(manifest$sample_id, role_map$sample_id)
  expected_role <- role_map$role[manifest_index]
  sex_conflict <- (expected_role == "SIRE" & manifest$sex == "FEMALE") |
    (expected_role == "DAM" & manifest$sex == "MALE")
  sex_conflict[is.na(sex_conflict)] <- FALSE
  if (any(sex_conflict)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SEX_ROLE_CONFLICT", "ERROR", "SAMPLE",
        paste(utils::head(manifest$sample_id[sex_conflict], 5L), collapse = "|"),
        "Sample sex conflicts with the registered sire or dam role."
      )
    )
  }
  ref_sib_index <- match(ref_sib_table$individual_id, manifest$sample_id)
  family_mismatch <- !is.na(ref_sib_index) &
    manifest$family_id[ref_sib_index] != ref_sib_table$family_id
  if (any(family_mismatch)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "REF_SIB_FAMILY_MISMATCH", "ERROR", "SAMPLE",
        paste(utils::head(ref_sib_table$individual_id[family_mismatch], 5L), collapse = "|"),
        "Sample manifest and reference-sibling records disagree on registered family."
      )
    )
  }
  if (!is.null(marker_manifest)) {
    marker_platform <- unique(marker_manifest$platform_id)
    sample_platform <- unique(manifest$platform_id[manifest$sample_id %in% analysed_ids])
    if (!all(sample_platform %in% marker_platform)) {
      issues <- .bind_preflight_issues(
        issues,
        .preflight_issue(
          "PLATFORM_MISMATCH", "ERROR", "DATASET", NA_character_,
          "Analysed sample platforms are not represented by the marker manifest."
        )
      )
    }
  }
  list(data = manifest, issues = issues)
}

.preflight_role_issues <- function(parent_map, ref_sib_table, test_ids) {
  sire_ids <- parent_map$sire_id[.preflight_has_id(parent_map$sire_id)]
  dam_ids <- parent_map$dam_id[.preflight_has_id(parent_map$dam_id)]
  parent_ids <- union(sire_ids, dam_ids)
  issues <- .empty_preflight_issues()
  dual_role <- intersect(sire_ids, dam_ids)
  if (length(dual_role) > 0L) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "DUAL_PARENT_ROLE", "ERROR", "REFERENCE",
        paste(utils::head(dual_role, 5L), collapse = "|"),
        "The same individual is registered as both sire and dam."
      )
    )
  }
  self_cross <- .preflight_has_id(parent_map$sire_id) &
    .preflight_has_id(parent_map$dam_id) &
    parent_map$sire_id == parent_map$dam_id
  if (any(self_cross)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "SELF_PARENT_PAIR", "ERROR", "REFERENCE",
        paste(utils::head(parent_map$family_id[self_cross], 5L), collapse = "|"),
        "A family cannot use the same diploid individual as both parents."
      )
    )
  }
  parent_ref_sib <- intersect(parent_ids, ref_sib_table$individual_id)
  if (length(parent_ref_sib) > 0L) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "PARENT_REF_SIB_OVERLAP", "ERROR", "REFERENCE",
        paste(utils::head(parent_ref_sib, 5L), collapse = "|"),
        "Reference individuals cannot be both registered parents and offspring reference siblings."
      )
    )
  }
  test_reference <- intersect(test_ids, union(parent_ids, ref_sib_table$individual_id))
  if (length(test_reference) > 0L) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "REFERENCE_TEST_OVERLAP", "ERROR", "SAMPLE",
        paste(utils::head(test_reference, 5L), collapse = "|"),
        "Test IDs cannot also be registered parents or reference siblings."
      )
    )
  }
  issues
}

.preflight_expected_roles <- function(parent_map, ref_sib_table, test_ids) {
  role <- rbind(
    .preflight_role_rows(
      parent_map$sire_id[.preflight_has_id(parent_map$sire_id)],
      "SIRE"
    ),
    .preflight_role_rows(
      parent_map$dam_id[.preflight_has_id(parent_map$dam_id)],
      "DAM"
    ),
    .preflight_role_rows(ref_sib_table$individual_id, "REF_SIB"),
    .preflight_role_rows(test_ids, "TEST")
  )
  unique(role)
}

.preflight_role_rows <- function(sample_id, role) {
  data.frame(
    sample_id = sample_id,
    role = rep(role, length(sample_id)),
    stringsAsFactors = FALSE
  )
}

.preflight_has_id <- function(value) {
  !is.na(value) & nzchar(as.character(value))
}

.preflight_qc <- function(genotype, parent_map, ref_sib_table, test_ids,
                               marker_manifest, sample_manifest) {
  n_sample <- nrow(genotype)
  n_marker <- ncol(genotype)
  sample_called <- numeric(n_sample)
  sample_heterozygous <- numeric(n_sample)
  marker_called <- numeric(n_marker)
  marker_alt_sum <- numeric(n_marker)
  chunk_start <- seq.int(1L, n_marker, by = 512L)
  for (start in chunk_start) {
    index <- start:min(start + 511L, n_marker)
    chunk <- genotype[, index, drop = FALSE]
    sample_called <- sample_called + rowSums(!is.na(chunk))
    sample_heterozygous <- sample_heterozygous + rowSums(chunk == 1, na.rm = TRUE)
    marker_called[index] <- colSums(!is.na(chunk))
    marker_alt_sum[index] <- colSums(chunk, na.rm = TRUE)
  }
  role_map <- .preflight_expected_roles(parent_map, ref_sib_table, test_ids)
  sample_qc <- data.frame(
    sample_id = rownames(genotype),
    role = role_map$role[match(rownames(genotype), role_map$sample_id)],
    called_markers = as.integer(sample_called),
    missing_rate = 1 - sample_called / n_marker,
    heterozygosity = ifelse(sample_called > 0, sample_heterozygous / sample_called, NA_real_),
    stringsAsFactors = FALSE
  )
  if (!is.null(sample_manifest)) {
    manifest_index <- match(sample_qc$sample_id, sample_manifest$sample_id)
    fields <- c(
      "population_id", "batch_id", "platform_id",
      "external_identity_source", "technical_replicate_id"
    )
    fields <- intersect(fields, names(sample_manifest))
    for (field in fields) {
      sample_qc[[field]] <- sample_manifest[[field]][manifest_index]
    }
  }
  allele_frequency <- ifelse(marker_called > 0, marker_alt_sum / (2 * marker_called), NA_real_)
  marker_qc <- data.frame(
    marker_id = colnames(genotype),
    called_samples = as.integer(marker_called),
    missing_rate = 1 - marker_called / n_sample,
    allele_frequency = allele_frequency,
    maf = pmin(allele_frequency, 1 - allele_frequency),
    stringsAsFactors = FALSE
  )
  if (!is.null(marker_manifest)) {
    manifest_index <- match(marker_qc$marker_id, marker_manifest$marker_id)
    fields <- setdiff(names(marker_manifest), "marker_id")
    for (field in fields) {
      marker_qc[[field]] <- marker_manifest[[field]][manifest_index]
    }
  }
  list(sample = sample_qc, marker = marker_qc)
}

.preflight_batch_qc <- function(
  genotype, marker_qc, sample_manifest, analysed_ids,
  batch_shift_threshold, min_batch_samples) {
  empty <- data.frame(
    batch_id = character(0),
    n_samples = integer(0),
    mean_missing_rate = numeric(0),
    mean_heterozygosity = numeric(0),
    median_abs_af_shift = numeric(0),
    p95_abs_af_shift = numeric(0),
    n_informative_markers = integer(0),
    platform_ids = character(0),
    stringsAsFactors = FALSE
  )
  if (is.null(sample_manifest)) {
    return(list(table = empty, issues = .empty_preflight_issues()))
  }
  manifest <- sample_manifest[sample_manifest$sample_id %in% analysed_ids, , drop = FALSE]
  batch_ids <- sort(unique(manifest$batch_id))
  rows <- lapply(batch_ids, function(batch_id) {
    ids <- manifest$sample_id[manifest$batch_id == batch_id]
    current <- genotype[ids, , drop = FALSE]
    called <- colSums(!is.na(current))
    batch_af <- ifelse(called > 0, colSums(current, na.rm = TRUE) / (2 * called), NA_real_)
    shift <- abs(batch_af - marker_qc$allele_frequency)
    sample_missing <- rowMeans(is.na(current))
    sample_heterozygosity <- rowMeans(current == 1, na.rm = TRUE)
    data.frame(
      batch_id = batch_id,
      n_samples = length(ids),
      mean_missing_rate = mean(sample_missing),
      mean_heterozygosity = mean(sample_heterozygosity, na.rm = TRUE),
      median_abs_af_shift = stats::median(shift, na.rm = TRUE),
      p95_abs_af_shift = as.numeric(stats::quantile(shift, 0.95, na.rm = TRUE, names = FALSE)),
      n_informative_markers = sum(is.finite(shift)),
      platform_ids = paste(sort(unique(manifest$platform_id[manifest$batch_id == batch_id])), collapse = "|"),
      stringsAsFactors = FALSE
    )
  })
  table <- do.call(rbind, rows)
  rownames(table) <- NULL
  issues <- .empty_preflight_issues()
  small <- table$n_samples < min_batch_samples
  if (any(small)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "BATCH_TOO_SMALL", "WARNING", "BATCH",
        paste(table$batch_id[small], collapse = "|"),
        "Some batches are too small for a calibrated allele-frequency shift decision."
      )
    )
  }
  shifted <- !small & is.finite(table$p95_abs_af_shift) &
    table$p95_abs_af_shift > batch_shift_threshold
  if (any(shifted)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "BATCH_SHIFT", "WARNING", "BATCH",
        paste(table$batch_id[shifted], collapse = "|"),
        "Batch allele frequencies differ from the pooled cohort beyond the configured warning threshold."
      )
    )
  }
  list(table = table, issues = issues)
}

.dup_candidate_pairs <- function(
  genotype, reference_ids, test_ids, fingerprint_index, max_candidates = 10000L) {
  ids <- c(reference_ids, test_ids)
  bands <- split(fingerprint_index, ceiling(seq_along(fingerprint_index) / 8L))
  candidate <- vector("list", 0L)
  candidate_n <- 0L
  truncated <- FALSE
  seen_keys <- character(0)
  for (band in bands) {
    fingerprint <- apply(
      genotype[ids, band, drop = FALSE],
      1L,
      function(value) paste(ifelse(is.na(value), "N", value), collapse = "")
    )
    for (group in split(ids, fingerprint)) {
      group_reference <- intersect(reference_ids, group)
      group_test <- intersect(test_ids, group)
      if (length(group_reference) == 0L || length(group_test) == 0L) {
        next
      }
      pair <- expand.grid(
        reference_id = group_reference,
        test_id = group_test,
        stringsAsFactors = FALSE
      )
      keys <- paste(pair$reference_id, pair$test_id, sep = "\r")
      fresh <- !keys %in% seen_keys
      if (!any(fresh)) {
        next
      }
      pair <- pair[fresh, , drop = FALSE]
      seen_keys <- c(seen_keys, keys[fresh])
      remaining <- max_candidates - candidate_n
      if (nrow(pair) > remaining) {
        pair <- utils::head(pair, max(remaining, 0L))
        truncated <- TRUE
      }
      if (nrow(pair) > 0L) {
        candidate[[length(candidate) + 1L]] <- pair
        candidate_n <- candidate_n + nrow(pair)
      }
      if (candidate_n >= max_candidates) {
        truncated <- TRUE
        break
      }
    }
    if (candidate_n >= max_candidates) {
      break
    }
  }
  list(
    pairs = if (length(candidate) == 0L) NULL else do.call(rbind, candidate),
    truncated = truncated
  )
}

.preflight_duplicates <- function(
  genotype, reference_ids, test_ids, marker_qc, duplicate_check,
  duplicate_concordance, min_duplicate_markers, max_candidates = 10000L) {
  empty <- data.frame(
    reference_id = character(0),
    test_id = character(0),
    effective_markers = integer(0),
    concordance = numeric(0),
    stringsAsFactors = FALSE
  )
  if (duplicate_check == "none" || length(reference_ids) == 0L || length(test_ids) == 0L) {
    return(list(
      table = empty,
      truncated = FALSE,
      panel_too_short = FALSE,
      missing_pattern_limited = FALSE
    ))
  }
  panel_too_short <- ncol(genotype) < min_duplicate_markers
  informative <- order(
    marker_qc$missing_rate,
    abs(marker_qc$allele_frequency - 0.5),
    marker_qc$marker_id,
    na.last = NA
  )
  fingerprint_index <- utils::head(informative, 32L)
  if (length(fingerprint_index) == 0L) {
    return(list(
      table = empty,
      truncated = FALSE,
      panel_too_short = panel_too_short,
      missing_pattern_limited = FALSE
    ))
  }
  checked_ids <- c(reference_ids, test_ids)
  missing_pattern_limited <- anyNA(
    genotype[checked_ids, fingerprint_index, drop = FALSE]
  )
  generated <- .dup_candidate_pairs(
    genotype, reference_ids, test_ids, fingerprint_index, max_candidates
  )
  if (is.null(generated$pairs)) {
    return(list(
      table = empty,
      truncated = generated$truncated,
      panel_too_short = panel_too_short,
      missing_pattern_limited = missing_pattern_limited
    ))
  }
  candidate <- generated$pairs
  truncated <- generated$truncated
  rows <- lapply(seq_len(nrow(candidate)), function(index) {
    left <- genotype[candidate$reference_id[[index]], ]
    right <- genotype[candidate$test_id[[index]], ]
    called <- !is.na(left) & !is.na(right)
    effective <- sum(called)
    concordance <- if (effective == 0L) NA_real_ else mean(left[called] == right[called])
    data.frame(
      reference_id = candidate$reference_id[[index]],
      test_id = candidate$test_id[[index]],
      effective_markers = effective,
      concordance = concordance,
      stringsAsFactors = FALSE
    )
  })
  table <- do.call(rbind, rows)
  keep <- table$effective_markers >= min_duplicate_markers &
    is.finite(table$concordance) & table$concordance >= duplicate_concordance
  table <- table[keep, , drop = FALSE]
  rownames(table) <- NULL
  list(
    table = table,
    truncated = truncated,
    panel_too_short = panel_too_short,
    missing_pattern_limited = missing_pattern_limited
  )
}

.preflight_replicate_qc <- function(
  genotype, sample_manifest, analysed_ids, min_effective_markers,
  min_concordance, max_pairs = 10000L) {
  empty <- data.frame(
    technical_replicate_id = character(0),
    left_id = character(0),
    right_id = character(0),
    effective_markers = integer(0),
    discordant_markers = integer(0),
    concordance = numeric(0),
    stringsAsFactors = FALSE
  )
  if (is.null(sample_manifest) ||
        !"technical_replicate_id" %in% names(sample_manifest)) {
    return(list(table = empty, issues = .empty_preflight_issues()))
  }
  manifest <- sample_manifest[sample_manifest$sample_id %in% analysed_ids, , drop = FALSE]
  replicate_id <- manifest$technical_replicate_id
  usable <- !is.na(replicate_id) & replicate_id != "" &
    !toupper(replicate_id) %in% c("NONE", "UNKNOWN", "NOT_APPLICABLE")
  groups <- split(manifest$sample_id[usable], replicate_id[usable])
  groups <- groups[lengths(groups) >= 2L]
  if (length(groups) == 0L) {
    return(list(table = empty, issues = .empty_preflight_issues()))
  }
  pair_rows <- list()
  pair_n <- 0L
  truncated <- FALSE
  for (group_id in sort(names(groups))) {
    pair <- utils::combn(sort(groups[[group_id]]), 2L)
    for (index in seq_len(ncol(pair))) {
      if (pair_n >= max_pairs) {
        truncated <- TRUE
        break
      }
      left <- genotype[pair[1L, index], ]
      right <- genotype[pair[2L, index], ]
      called <- !is.na(left) & !is.na(right)
      effective <- sum(called)
      discordant <- sum(left[called] != right[called])
      concordance <- if (effective == 0L) {
        NA_real_
      } else {
        1 - discordant / effective
      }
      pair_n <- pair_n + 1L
      pair_rows[[pair_n]] <- data.frame(
        technical_replicate_id = group_id,
        left_id = pair[1L, index],
        right_id = pair[2L, index],
        effective_markers = effective,
        discordant_markers = discordant,
        concordance = concordance,
        stringsAsFactors = FALSE
      )
    }
    if (truncated) {
      break
    }
  }
  table <- if (length(pair_rows) == 0L) empty else do.call(rbind, pair_rows)
  rownames(table) <- NULL
  issues <- .empty_preflight_issues()
  insufficient <- table$effective_markers < min_effective_markers
  if (any(insufficient)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "TECHNICAL_REPLICATE_INSUFFICIENT", "WARNING", "SAMPLE",
        paste(unique(table$technical_replicate_id[insufficient]), collapse = "|"),
        "Some technical replicates have too few jointly called markers for concordance QC."
      )
    )
  }
  discordant <- !insufficient & is.finite(table$concordance) &
    table$concordance < min_concordance
  if (any(discordant)) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "TECHNICAL_REPLICATE_DISCORDANCE", "WARNING", "SAMPLE",
        paste(unique(table$technical_replicate_id[discordant]), collapse = "|"),
        "Technical replicate concordance is below the configured threshold."
      )
    )
  }
  if (truncated) {
    issues <- .bind_preflight_issues(
      issues,
      .preflight_issue(
        "TECHNICAL_REPLICATE_SCAN_TRUNCATED", "WARNING", "SAMPLE",
        NA_character_,
        "The technical replicate pair limit was reached."
      )
    )
  }
  list(table = table, issues = issues)
}

.preflight_error_rate_qc <- function(
  replicate_table, error_rate, min_effective_markers, conf_level = 0.95) {
  none <- list(
    estimate = NA_real_,
    lower_bound = NA_real_,
    pairs = 0L,
    effective_markers = 0L,
    discordant_markers = 0L,
    issues = .empty_preflight_issues()
  )
  usable <- replicate_table[
    replicate_table$effective_markers >= min_effective_markers &
      is.finite(replicate_table$concordance), ,
    drop = FALSE
  ]
  if (nrow(usable) == 0L) {
    return(none)
  }
  total_markers <- sum(usable$effective_markers)
  total_discordant <- sum(usable$discordant_markers)
  estimate <- total_discordant / (2 * total_markers)
  lower_bound <- if (total_discordant == 0L) {
    0
  } else {
    stats::qbeta(
      1 - conf_level,
      total_discordant,
      total_markers - total_discordant + 1
    ) / 2
  }
  issues <- .preflight_issue(
    "GENOTYPE_ERROR_RATE_ESTIMATE", "INFO", "SAMPLE", NA_character_,
    sprintf(
      paste0(
        "Technical replicates imply a per-call genotype error rate of %.2g ",
        "(%d discordant of %d jointly called markers across %d pair(s))."
      ),
      estimate, total_discordant, total_markers, nrow(usable)
    )
  )
  if (!is.null(error_rate)) {
    supplied <- mean(as.numeric(error_rate))
    if (is.finite(supplied) && supplied < lower_bound) {
      issues <- .bind_preflight_issues(
        issues,
        .preflight_issue(
          "GENOTYPE_ERROR_RATE_OPTIMISTIC", "WARNING", "SAMPLE", NA_character_,
          sprintf(
            paste0(
              "The supplied genotype error rate (%.2g) is below the %.0f%% ",
              "lower bound implied by technical replicates (%.2g). ",
              "An understated error rate inflates family evidence and ",
              "weakens rejection."
            ),
            supplied, 100 * conf_level, lower_bound
          )
        )
      )
    }
  }
  list(
    estimate = estimate,
    lower_bound = lower_bound,
    pairs = nrow(usable),
    effective_markers = as.integer(total_markers),
    discordant_markers = as.integer(total_discordant),
    issues = issues
  )
}

.preflight_calibration <- function(
  metadata, genotype, parents, ref_sibs, marker_manifest, marker_blocks,
  population_af, error_rate, ref_sib_contamination) {
  if (is.null(metadata)) {
    return(list(status = "NOT_CHECKED", issues = .empty_preflight_issues()))
  }
  resolved_blocks <- marker_blocks
  if (is.null(resolved_blocks) && !is.null(marker_manifest)) {
    resolved_blocks <- stats::setNames(marker_manifest$block_id, marker_manifest$marker_id)
  }
  if (is.null(resolved_blocks)) {
    resolved_blocks <- metadata$markers$blocks
  }
  resolved_af <- if (is.null(population_af)) {
    metadata$parameters$population_af
  } else {
    population_af
  }
  resolved_error <- if (is.null(error_rate)) {
    metadata$parameters$error_rate
  } else {
    error_rate
  }
  resolved_contamination <- if (is.null(ref_sib_contamination)) {
    metadata$parameters$ref_sib_contamination
  } else {
    ref_sib_contamination
  }
  error <- tryCatch({
    .match_calibration(
      metadata = metadata,
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      population_af = resolved_af,
      error_rate = resolved_error,
      marker_blocks = resolved_blocks,
      ref_sib_contamination = resolved_contamination,
      marker_manifest = marker_manifest
    )
    NULL
  }, error = identity)
  if (!is.null(error)) {
    return(list(
      status = "MISMATCH",
      issues = .preflight_issue(
        "CALIBRATION_CONTRACT_MISMATCH", "ERROR", "CALIBRATION", NA_character_,
        conditionMessage(error)
      )
    ))
  }
  list(
    status = "MATCHED",
    issues = .preflight_issue(
      "CALIBRATION_CONTRACT_MATCHED", "INFO", "CALIBRATION",
      metadata$calibration_id,
      "The frozen calibration contract matches marker order reference records and model parameters."
    )
  )
}

.preflight_issue <- function(issue_id, severity, scope, entity_id, message) {
  data.frame(
    issue_id = issue_id,
    severity = severity,
    scope = scope,
    entity_id = entity_id,
    message = message,
    stringsAsFactors = FALSE
  )
}

.empty_preflight_issues <- function() {
  data.frame(
    issue_id = character(0),
    severity = character(0),
    scope = character(0),
    entity_id = character(0),
    message = character(0),
    stringsAsFactors = FALSE
  )
}

.bind_preflight_issues <- function(...) {
  frames <- list()
  collect <- function(value) {
    if (is.data.frame(value)) {
      if (nrow(value) > 0L) {
        frames[[length(frames) + 1L]] <<- value
      }
      return(invisible(NULL))
    }
    if (is.list(value)) {
      for (item in value) {
        collect(item)
      }
    }
    invisible(NULL)
  }
  for (value in list(...)) {
    collect(value)
  }
  if (length(frames) == 0L) {
    return(.empty_preflight_issues())
  }
  out <- do.call(rbind, frames)
  rownames(out) <- NULL
  out
}

.abort_failed_preflight <- function(preflight) {
  if (!identical(preflight$status, "FAIL")) {
    return(invisible(preflight))
  }
  errors <- preflight$issues[preflight$issues$severity == "ERROR", , drop = FALSE]
  detail <- paste0(errors$issue_id, ": ", errors$message)
  cli::cli_abort(c(
    paste(.brand(), "input preflight failed before reference checking and assignment."),
    "x" = paste(utils::head(detail, 3L), collapse = " | ")
  ))
}
