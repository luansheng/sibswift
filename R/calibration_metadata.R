# ============================================================================
# calibration_metadata.R — Frozen calibration metadata contract
# ============================================================================

.md5_raw <- function(value) {
  path <- tempfile("sibswift-contract-")
  on.exit(unlink(path), add = TRUE)
  connection <- file(path, open = "wb")
  tryCatch(
    writeBin(value, connection),
    finally = close(connection)
  )
  unname(tools::md5sum(path))
}

.contract_parts <- function(object) {
  attributes <- attributes(object)
  attributes(object) <- NULL
  value_parts <- if (is.list(object)) {
    c(
      "list",
      as.character(length(object)),
      unlist(lapply(object, .contract_parts), use.names = FALSE)
    )
  } else if (is.atomic(object) || is.null(object)) {
    c(
      typeof(object),
      as.character(length(object)),
      .md5_raw(serialize(object, NULL, version = 3L))
    )
  } else {
    c(
      typeof(object),
      .md5_raw(charToRaw(enc2utf8(paste(deparse(object), collapse = "\n"))))
    )
  }
  if (is.null(attributes)) {
    return(c(value_parts, "attributes:0"))
  }
  attribute_names <- sort(names(attributes))
  attribute_parts <- unlist(lapply(attribute_names, function(name) {
    c(paste0("attribute:", name), .contract_parts(attributes[[name]]))
  }), use.names = FALSE)
  c(value_parts, paste0("attributes:", length(attribute_names)), attribute_parts)
}

.contract_hash <- function(object) {
  parts <- enc2utf8(.contract_parts(object))
  .md5_raw(charToRaw(paste(parts, collapse = "\n")))
}

.wilson_interval <- function(success, total, confidence = 0.95) {
  checkmate::assert_count(success)
  checkmate::assert_count(total)
  checkmate::assert_number(confidence, lower = 0, upper = 1)
  if (confidence >= 1) {
    cli::cli_abort("`confidence` must be less than 1.")
  }
  if (success > total) {
    cli::cli_abort("`success` cannot exceed `total`.")
  }
  if (total == 0L) {
    return(c(lower = NA_real_, upper = NA_real_))
  }
  z_value <- stats::qnorm(1 - (1 - confidence) / 2)
  estimate <- success / total
  denominator <- 1 + z_value^2 / total
  center <- (estimate + z_value^2 / (2 * total)) / denominator
  half_width <- z_value * sqrt(
    estimate * (1 - estimate) / total + z_value^2 / (4 * total^2)
  ) / denominator
  c(lower = max(0, center - half_width), upper = min(1, center + half_width))
}

.calibration_samples <- function(samples, genotype) {
  required <- c("training", "calibration", "validation")
  if (!is.list(samples) || !all(required %in% names(samples))) {
    cli::cli_abort(
      "`samples` must contain `training`, `calibration`, and `validation` ID vectors."
    )
  }
  samples <- lapply(samples[required], function(ids) {
    checkmate::assert_character(ids, any.missing = FALSE)
    if (any(ids == "") || anyDuplicated(ids)) {
      cli::cli_abort("Calibration sample ID vectors must be unique and non-empty.")
    }
    ids
  })
  if (length(samples$training) == 0L) {
    cli::cli_abort("`samples$training` must contain at least one sample ID.")
  }
  missing_ids <- setdiff(unique(unlist(samples, use.names = FALSE)), rownames(genotype))
  if (length(missing_ids) > 0L) {
    cli::cli_abort(c(
      "Calibration sample IDs must exist in `genotype` when the artifact is created.",
      "x" = "Missing: {.val {utils::head(missing_ids, 5L)}}"
    ))
  }
  samples$overlap_n <- length(intersect(samples$training, samples$calibration))
  samples$hash <- .contract_hash(samples[required])
  samples
}

.calibration_population <- function(population) {
  if (!is.list(population) || !"id" %in% names(population)) {
    cli::cli_abort("`population` must be a list containing a stable `id`.")
  }
  checkmate::assert_string(population$id)
  if (population$id == "") {
    cli::cli_abort("`population$id` cannot be empty.")
  }
  batches <- if (is.null(population$batches)) character(0) else population$batches
  checkmate::assert_character(batches, any.missing = FALSE)
  if (any(batches == "") || anyDuplicated(batches)) {
    cli::cli_abort("`population$batches` must contain unique non-empty IDs.")
  }
  description <- if (is.null(population$description)) "" else population$description
  checkmate::assert_string(description)
  list(
    id = population$id,
    batches = batches,
    description = description
  )
}

.calibration_thresholds <- function(thresholds) {
  if (is.numeric(thresholds) && !is.null(names(thresholds))) {
    thresholds <- as.list(thresholds)
  }
  required <- c(
    "tau_known_bf", "tau_gap_bf", "tau_relation_bf",
    "max_conflict", "min_effective_markers"
  )
  if (!is.list(thresholds) || !all(required %in% names(thresholds))) {
    cli::cli_abort(c(
      "`thresholds` is missing required assignment gates.",
      "x" = "Required: {.field {required}}"
    ))
  }
  thresholds <- thresholds[required]
  for (field in required[seq_len(3L)]) {
    checkmate::assert_number(thresholds[[field]], finite = FALSE)
  }
  checkmate::assert_number(thresholds$max_conflict, lower = 0, upper = 1)
  checkmate::assert_count(thresholds$min_effective_markers)
  thresholds$min_effective_markers <- as.integer(thresholds$min_effective_markers)
  thresholds$hash <- .contract_hash(thresholds)
  thresholds
}

.calibration_target <- function(target_far) {
  defaults <- list(rate = 0.01, confidence = 0.95, min_unknown = 1000L)
  if (is.null(target_far)) {
    target_far <- defaults
  }
  if (!is.list(target_far)) {
    cli::cli_abort("`target_far` must be a named list.")
  }
  target_far <- utils::modifyList(defaults, target_far)
  checkmate::assert_number(target_far$rate, lower = 0, upper = 1)
  checkmate::assert_number(target_far$confidence, lower = 0, upper = 1)
  checkmate::assert_count(target_far$min_unknown, positive = TRUE)
  target_far$min_unknown <- as.integer(target_far$min_unknown)
  target_far
}

.calibration_observed_far <- function(observed_far, confidence) {
  defaults <- list(false_assignments = 0L, unknown_n = 0L)
  if (is.null(observed_far)) {
    observed_far <- defaults
  }
  if (!is.list(observed_far)) {
    cli::cli_abort("`observed_far` must be a named list.")
  }
  observed_far <- utils::modifyList(defaults, observed_far)
  checkmate::assert_count(observed_far$false_assignments)
  checkmate::assert_count(observed_far$unknown_n)
  if (observed_far$false_assignments > observed_far$unknown_n) {
    cli::cli_abort("Observed false assignments cannot exceed the unknown sample count.")
  }
  interval <- .wilson_interval(
    observed_far$false_assignments,
    observed_far$unknown_n,
    confidence
  )
  observed_far$estimate <- if (observed_far$unknown_n == 0L) {
    NA_real_
  } else {
    observed_far$false_assignments / observed_far$unknown_n
  }
  observed_far$lower <- unname(interval[["lower"]])
  observed_far$upper <- unname(interval[["upper"]])
  observed_far
}

.calibration_resampling <- function(resampling) {
  if (!is.list(resampling) || !all(c("method", "fold_assignments") %in% names(resampling))) {
    cli::cli_abort("`resampling` must contain `method` and `fold_assignments`.")
  }
  checkmate::assert_string(resampling$method)
  assignments <- as.data.frame(resampling$fold_assignments, stringsAsFactors = FALSE)
  required <- c("scheme", "fold_id", "group_id", "individual_id")
  if (!all(required %in% names(assignments))) {
    cli::cli_abort(c(
      "`resampling$fold_assignments` is missing required columns.",
      "x" = "Required: {.field {required}}"
    ))
  }
  assignments <- assignments[, required, drop = FALSE]
  assignments[] <- lapply(assignments, as.character)
  if (anyNA(assignments) || any(assignments == "")) {
    cli::cli_abort("Resampling fold assignments cannot contain missing or empty values.")
  }
  duplicate_key <- paste(assignments$scheme, assignments$fold_id, assignments$individual_id, sep = "\r")
  if (anyDuplicated(duplicate_key)) {
    cli::cli_abort("Each individual can appear only once in an assessment fold.")
  }
  assignments <- assignments[order(
    assignments$scheme,
    assignments$fold_id,
    assignments$individual_id
  ), , drop = FALSE]
  rownames(assignments) <- NULL
  list(
    method = resampling$method,
    fold_assignments = assignments,
    fold_n = length(unique(paste(assignments$scheme, assignments$fold_id, sep = "\r"))),
    hash = .contract_hash(assignments)
  )
}

.calibration_provenance <- function(provenance) {
  defaults <- list(
    code_commit = NA_character_,
    seed = NA_integer_,
    created_at = format(Sys.time(), tz = "UTC", usetz = TRUE),
    session_info = utils::capture.output(utils::sessionInfo())
  )
  if (is.null(provenance)) {
    provenance <- defaults
  }
  if (!is.list(provenance)) {
    cli::cli_abort("`provenance` must be a named list.")
  }
  provenance <- utils::modifyList(defaults, provenance)
  checkmate::assert_string(provenance$code_commit, na.ok = TRUE)
  checkmate::assert_int(provenance$seed, na.ok = TRUE)
  checkmate::assert_string(provenance$created_at)
  checkmate::assert_character(provenance$session_info, any.missing = FALSE)
  provenance
}

.calibration_ref_sig <- function(genotype, parents, ref_sibs) {
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  .validate_ref_sib_families(parent_entries, ref_sib_table)
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  if (length(family_ids) == 0L) {
    cli::cli_abort("Calibration metadata requires at least one reference family.")
  }
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  .validate_reference_roles(parent_entries, ref_sib_table)
  contract <- .reference_contract(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_table,
    family_ids = family_ids
  )
  signature <- contract[c(
    "marker_ids", "family_ids", "parent_ids", "ref_sib_ids",
    "parent_map", "ref_sib_map"
  )]
  signature$reference_ids <- rownames(contract$reference_genotype)
  signature$reference_genotype_hash <- .contract_hash(contract$reference_genotype)
  list(signature = signature, hash = .contract_hash(signature))
}

.new_calibration_metadata <- function(
  calibration_id, genotype, parents, ref_sibs, population_af, error_rate,
  thresholds, samples, population, marker_blocks = NULL,
  ref_sib_contamination = 0.01, family_prior = NULL, unknown_prior = NULL,
  target_far = NULL, observed_far = NULL, resampling, provenance = NULL,
  marker_manifest = NULL) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_string(calibration_id)
  if (calibration_id == "") {
    cli::cli_abort("`calibration_id` cannot be empty.")
  }
  marker_ids <- colnames(genotype)
  marker_blocks <- .validate_marker_blocks(marker_blocks, marker_ids)
  if (is.null(marker_blocks)) {
    marker_blocks <- stats::setNames(marker_ids, marker_ids)
  }
  population_af <- .population_af(genotype, population_af)
  names(population_af) <- marker_ids
  error_rate <- .normalize_marker_vector(
    error_rate,
    length(marker_ids),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = marker_ids
  )
  names(error_rate) <- marker_ids
  checkmate::assert_number(ref_sib_contamination, lower = 0, upper = 1)
  reference <- .calibration_ref_sig(genotype, parents, ref_sibs)
  prior <- .prepare_priors(
    reference$signature$family_ids,
    family_prior,
    unknown_prior
  )
  target_far <- .calibration_target(target_far)
  manifest <- NULL
  manifest_hash <- NULL
  schema_version <- "1.0.0"
  if (!is.null(marker_manifest)) {
    manifest_result <- .preflight_markers(marker_manifest, marker_ids)
    manifest_error <- manifest_result$issues$severity == "ERROR"
    if (any(manifest_error)) {
      cli::cli_abort(c(
        "`marker_manifest` does not satisfy the calibration input contract.",
        "x" = paste(
          manifest_result$issues$message[manifest_error],
          collapse = " | "
        )
      ))
    }
    manifest <- manifest_result$data
    manifest_hash <- .contract_hash(manifest)
    schema_version <- "1.1.0"
  }
  metadata <- list(
    schema = "sibswift_calibration_metadata",
    schema_version = schema_version,
    calibration_id = calibration_id,
    population = .calibration_population(population),
    samples = .calibration_samples(samples, genotype),
    markers = list(
      ids = marker_ids,
      blocks = marker_blocks,
      id_hash = .contract_hash(marker_ids),
      block_hash = .contract_hash(marker_blocks),
      manifest = manifest,
      manifest_hash = manifest_hash
    ),
    reference = reference,
    parameters = list(
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      population_af_hash = .contract_hash(population_af),
      error_rate_hash = .contract_hash(error_rate)
    ),
    thresholds = .calibration_thresholds(thresholds),
    priors = prior,
    target_far = target_far,
    observed_far = .calibration_observed_far(
      observed_far,
      target_far$confidence
    ),
    resampling = .calibration_resampling(resampling),
    provenance = .calibration_provenance(provenance)
  )
  metadata$contract_hash <- .contract_hash(metadata)
  class(metadata) <- c("sibswift_calibration_metadata", "list")
  .validate_calibration(metadata)
  metadata
}

.validate_calibration <- function(metadata) {
  if (!inherits(metadata, "sibswift_calibration_metadata")) {
    cli::cli_abort("`metadata` must inherit from `sibswift_calibration_metadata`.")
  }
  required <- c(
    "schema", "schema_version", "calibration_id", "population", "samples",
    "markers", "reference", "parameters", "thresholds", "priors",
    "target_far", "observed_far", "resampling", "provenance", "contract_hash"
  )
  valid_version <- metadata$schema_version %in% c("1.0.0", "1.1.0")
  if (!all(required %in% names(metadata)) ||
        metadata$schema != "sibswift_calibration_metadata" || !valid_version) {
    cli::cli_abort("`metadata` does not satisfy a supported calibration schema.")
  }
  marker_hashes_match <- identical(
    metadata$markers$id_hash,
    .contract_hash(metadata$markers$ids)
  ) && identical(
    metadata$markers$block_hash,
    .contract_hash(metadata$markers$blocks)
  )
  if (metadata$schema_version == "1.1.0") {
    manifest_fields <- c("manifest", "manifest_hash")
    manifest_hash_matches <- all(manifest_fields %in% names(metadata$markers)) &&
      !is.null(metadata$markers$manifest) &&
      identical(
        metadata$markers$manifest_hash,
        .contract_hash(metadata$markers$manifest)
      )
    marker_hashes_match <- marker_hashes_match && manifest_hash_matches
  }
  parameter_hashes_match <- identical(
    metadata$parameters$population_af_hash,
    .contract_hash(metadata$parameters$population_af)
  ) && identical(
    metadata$parameters$error_rate_hash,
    .contract_hash(metadata$parameters$error_rate)
  )
  reference_hash_matches <- identical(
    metadata$reference$hash,
    .contract_hash(metadata$reference$signature)
  )
  threshold_payload <- metadata$thresholds[setdiff(names(metadata$thresholds), "hash")]
  threshold_hash_matches <- identical(
    metadata$thresholds$hash,
    .contract_hash(threshold_payload)
  )
  payload <- unclass(metadata)
  stored_hash <- payload$contract_hash
  payload$contract_hash <- NULL
  contract_hash_matches <- identical(stored_hash, .contract_hash(payload))
  if (!all(c(
    marker_hashes_match,
    parameter_hashes_match,
    reference_hash_matches,
    threshold_hash_matches,
    contract_hash_matches
  ))) {
    cli::cli_abort("`metadata` failed its frozen hash invariants.")
  }
  marker_ids <- metadata$markers$ids
  valid_marker_parameters <- identical(names(metadata$markers$blocks), marker_ids) &&
    identical(names(metadata$parameters$population_af), marker_ids) &&
    identical(names(metadata$parameters$error_rate), marker_ids)
  if (!valid_marker_parameters) {
    cli::cli_abort("Calibration marker-level fields are not aligned to `markers$ids`.")
  }
  invisible(metadata)
}

.match_calibration <- function(
  metadata, genotype, parents, ref_sibs, population_af, error_rate,
  marker_blocks = NULL, ref_sib_contamination = 0.01,
  marker_manifest = NULL) {
  .validate_calibration(metadata)
  .validate_genotype_matrix(genotype)
  marker_ids <- colnames(genotype)
  if (!identical(metadata$markers$ids, marker_ids)) {
    cli::cli_abort("Calibration marker IDs do not match `genotype` exactly.")
  }
  marker_blocks <- .validate_marker_blocks(marker_blocks, marker_ids)
  if (is.null(marker_blocks)) {
    marker_blocks <- stats::setNames(marker_ids, marker_ids)
  }
  if (!identical(metadata$markers$block_hash, .contract_hash(marker_blocks))) {
    cli::cli_abort("Calibration marker-block mapping does not match the frozen artifact.")
  }
  if (metadata$schema_version == "1.1.0") {
    if (is.null(marker_manifest)) {
      cli::cli_abort("Calibration schema 1.1.0 requires the frozen marker manifest.")
    }
    manifest_result <- .preflight_markers(marker_manifest, marker_ids)
    manifest_error <- manifest_result$issues$severity == "ERROR"
    if (any(manifest_error) || !identical(
      metadata$markers$manifest_hash,
      .contract_hash(manifest_result$data)
    )) {
      cli::cli_abort("Calibration marker allele or platform manifest does not match the frozen artifact.")
    }
  }
  population_af <- .population_af(genotype, population_af)
  names(population_af) <- marker_ids
  if (!identical(
    metadata$parameters$population_af_hash,
    .contract_hash(population_af)
  )) {
    cli::cli_abort("Calibration population frequencies do not match the frozen artifact.")
  }
  error_rate <- .normalize_marker_vector(
    error_rate,
    length(marker_ids),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = marker_ids
  )
  names(error_rate) <- marker_ids
  if (!identical(metadata$parameters$error_rate_hash, .contract_hash(error_rate))) {
    cli::cli_abort("Calibration genotyping error rates do not match the frozen artifact.")
  }
  if (!isTRUE(all.equal(
    metadata$parameters$ref_sib_contamination,
    ref_sib_contamination,
    tolerance = sqrt(.Machine$double.eps)
  ))) {
    cli::cli_abort("Calibration reference-sibling contamination does not match the frozen artifact.")
  }
  current_reference <- .calibration_ref_sig(genotype, parents, ref_sibs)
  if (!identical(metadata$reference$hash, current_reference$hash)) {
    cli::cli_abort("Calibration reference records or genotypes do not match the frozen artifact.")
  }
  invisible(metadata)
}
