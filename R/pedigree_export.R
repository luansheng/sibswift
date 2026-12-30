.pedigree_core_columns <- c(
  "individual_id", "parent1_id", "parent2_id", "parent1_role", "parent2_role",
  "source_group_id", "pedigree_source", "evidence_status"
)

.pedigree_reference_columns <- c(
  "audit_scope", "ref_sib_status", "parent_record_status",
  "family_check_status", "assignment_ready"
)

.pedigree_recon_columns <- c(
  "fs_status", "hs_status", "source_hs_group_id"
)

.pedigree_source_classes <- c(
  sibswift_fs_reconstruction = "RECONSTRUCTED",
  sibswift_parent_pair_discovery = "CANDIDATE",
  sibswift_reference_check = "REGISTERED"
)

.reject_unused_dots <- function(dots, method_label) {
  if (length(dots)) {
    nms <- names(dots)
    if (is.null(nms)) nms <- rep("", length(dots))
    labels <- ifelse(nzchar(nms), nms, "<unnamed>")
    msg <- paste0("Unsupported argument(s) for ", method_label, ": ",
                  paste(labels, collapse = ", "), ".")
    cli::cli_abort(c(
      msg,
      "i" = "This result class does not accept the supplied extra argument(s)."
    ))
  }
  invisible(NULL)
}

#' Convert sibswift results to an individual-level pedigree
#'
#' Convert an offspring-only reconstruction, a candidate parent-pair discovery
#' or a reference check to a common individual-parent table. The conversion
#' preserves the evidence boundary of each result: reconstructed anonymous
#' parents, candidate parents and registered parents are not interchangeable
#' pedigree confirmations.
#'
#' @param x A `sibswift_fs_reconstruction`, `sibswift_parent_pair_discovery` or
#'   `sibswift_reference_check` object.
#' @param ... Additional arguments passed to the source-specific method. Arguments not
#'   accepted by that result class are rejected with an error rather than ignored.
#' @param prefix An optional prefix for anonymous reconstruction parents. Use
#'   1-9 ASCII letters, digits or underscores. The default `"P"` produces short
#'   IDs such as `P000001`. A different short prefix can distinguish batches
#'   whose pedigrees may later be combined.
#' @param include_singleton_families Logical, default `TRUE`. For offspring-only
#'   reconstruction results, `TRUE` exports every resolved inferred family unit
#'   in `family_partition` (including singleton families) with two anonymous
#'   parents; `FALSE` exports only model-accepted FS groups and leaves singleton
#'   and unresolved rows without invented parents.
#' @param allow_provisional Logical. Candidate discovery requires
#'   `allow_provisional = TRUE` because `CANDIDATE` is not a parental
#'   assignment. The default `FALSE` stops with an explanatory error.
#' @return A data frame of class `sibswift_pedigree`, with one row per source
#'   individual and these first eight columns: `individual_id`, `parent1_id`,
#'   `parent2_id`, `parent1_role`, `parent2_role`, `source_group_id`,
#'   `pedigree_source` and `evidence_status`. Missing parents are `NA` in the R
#'   object. Attributes record the pedigree schema, package version, source
#'   class and, for reconstruction, the anonymous-ID prefix and `family_source`
#'   mode (`"family_partition"` or `"fs_status"`).
#' @details The first two parent columns are deliberately role-neutral. For
#'   typed parents, `parent1_id` is the sire and `parent2_id` is the dam, with
#'   roles `SIRE` and `DAM`; their original IDs are never rewritten. Anonymous
#'   reconstruction parents have role `UNKNOWN`; their slot order does not
#'   establish sex or parent direction. Consequently, only rows whose observed
#'   parents have typed roles can be passed directly to software that interprets
#'   the first three columns as individual, sire and dam. A missing parent ID
#'   always has a missing role, is `NA` in R and is `0` in CSV.
#'
#'   Reconstruction preserves membership order. By default (`include_singleton_families =
#'   TRUE`) it expands every resolved unit of `family_partition` (including
#'   singleton families) into two deterministic anonymous parent slots sharing
#'   that unit's `inferred_family_id` in `source_group_id`; `unresolved` rows
#'   receive missing parents. With `include_singleton_families = FALSE` it expands only
#'   model-accepted FS groups into anonymous parents and leaves all other rows
#'   without parents. In both modes `evidence_status` records either the
#'   four-level `family_partition` evidence status or the three-level `fs_status`
#'   (matching the mode attribute `family_source`), `fs_status` and `hs_status`
#'   retain original membership status, and HS group IDs are kept only in
#'   `source_hs_group_id`; HS blocks are never expanded into shared parents.
#'   Anonymous IDs consist of `prefix` and a six-digit sequence number with two
#'   consecutive IDs per exported unit. The default `P000001`, `P000002` format
#'   is always at most 15 characters. These IDs are local to one result; use
#'   distinct short prefixes when combining analyses. They are model-inferred
#'   slots, not observed parents: two units with different anonymous parent
#'   pairs are not proven to come from unrelated founders.
#'
#'   Candidate discovery retains every test individual only after explicit
#'   provisional export is enabled. Clean `CANDIDATE` rows retain their typed candidate
#'   sire and dam. Candidates flagged for review and `UNCERTAIN` rows receive
#'   missing parents even if a leading pair remains in the discovery table. `source_group_id` is the computational
#'   `candidate_id`, never a registered family ID.
#'
#'   Reference checks export the original maps frozen in `contract`, not the
#'   filtered `checked_ref_sibs` or `checked_parents`. They therefore retain
#'   original offspring and parent records even when those records were not
#'   cleared for subsequent assignment. `audit_scope = "ORIGINAL_AUDIT"`
#'   identifies the ordinary case. After a reference-label permutation,
#'   `audit_scope = "ORIGINAL_RELATIONSHIPS_ONLY"`: original relationships are
#'   retained, while effective-map audit columns and `assignment_ready` are `NA`
#'   because those conclusions do not describe the original map. Provisional
#'   parent-pair diagnostics are not expanded into individual parent links.
#'
#'   The object does not add founder rows, sort parents before offspring, infer
#'   sex or calculate generations, numeric parent indices or relationship
#'   matrices. Those are downstream pedigree-tidying and genetic-evaluation
#'   tasks. Treating missing or anonymous parents as mutually unrelated founders
#'   is an additional assumption, not a result of this conversion.
#' @family result-contract
#' @examples
#' geno <- matrix(c(0L, 0L, 2L, 2L), 2L,
#'   dimnames = list(c("offspring1", "offspring2"), c("SNP1", "SNP2"))
#' )
#' fs <- reconstruct_sibships(geno, c(SNP1 = 0.5, SNP2 = 0.5), verbose = FALSE)
#' ped <- as_pedigree(fs)
#' ped
#' @export
as_pedigree <- function(x, ...) {
  UseMethod("as_pedigree")
}

#' @rdname as_pedigree
#' @export
as_pedigree.default <- function(x, ...) {
  cli::cli_abort(c(
    "No individual-pedigree conversion is available for this object.",
    "i" = paste0(
      "Supply an offspring-only reconstruction, candidate parent-pair discovery ",
      "or reference-check result."
    )
  ))
}

#' @rdname as_pedigree
#' @export
as_pedigree.sibswift_fs_reconstruction <- function(x, prefix = "P", include_singleton_families = TRUE, ...) {
  .reject_unused_dots(list(...), "as_pedigree.sibswift_fs_reconstruction")
  validate_result_object(x)
  .validate_parent_prefix(prefix)
  checkmate::assert_flag(include_singleton_families)
  membership <- x$membership
  fp <- x$family_partition
  n <- nrow(membership)
  parent1_id <- rep(NA_character_, n)
  parent2_id <- rep(NA_character_, n)
  parent1_role <- rep(NA_character_, n)
  parent2_role <- rep(NA_character_, n)

  if (include_singleton_families) {
    unit_levels <- sort(unique(fp$inferred_family_id[!is.na(fp$inferred_family_id)]))
    n_units <- length(unit_levels)
    if (2L * n_units > 999999L) {
      cli::cli_abort("Too many anonymous parents for the compact six-digit ID format.")
    }
    parent_ids <- .anonymous_parent_ids(prefix, seq_len(2L * n_units))
    k <- match(fp$inferred_family_id, unit_levels)
    ok <- !is.na(k)
    parent1_id[ok] <- parent_ids[2L * k[ok] - 1L]
    parent2_id[ok] <- parent_ids[2L * k[ok]]
    parent1_role[ok] <- "UNKNOWN"
    parent2_role[ok] <- "UNKNOWN"
    source_group_id <- fp$inferred_family_id
    evidence_status <- fp$evidence_status
    family_source <- "family_partition"
  } else {
    is_fs <- membership$fs_status == "FS"
    fs_groups <- x$fs_groups$fs_group_id
    if (2L * length(fs_groups) > 999999L) {
      cli::cli_abort("Too many anonymous parents for the compact six-digit ID format.")
    }
    parent_ids <- .anonymous_parent_ids(prefix, seq_len(2L * length(fs_groups)))
    group_index <- match(membership$fs_group_id, fs_groups)
    parent1_id[is_fs] <- parent_ids[2L * group_index[is_fs] - 1L]
    parent2_id[is_fs] <- parent_ids[2L * group_index[is_fs]]
    parent1_role[is_fs] <- "UNKNOWN"
    parent2_role[is_fs] <- "UNKNOWN"
    source_group_id <- .pedigree_na_if_empty(membership$fs_group_id)
    evidence_status <- membership$fs_status
    family_source <- "fs_status"
  }

  .check_anonymous_parent_ids(
    c(parent1_id, parent2_id),
    c(
      membership$individual_id, membership$fs_group_id,
      membership$hs_group_id, fp$inferred_family_id, fp$internal_block_id
    )
  )
  core <- .pedigree_core(
    individual_id = membership$individual_id,
    parent1_id = parent1_id,
    parent2_id = parent2_id,
    parent1_role = parent1_role,
    parent2_role = parent2_role,
    source_group_id = source_group_id,
    pedigree_source = rep("RECONSTRUCTED", n),
    evidence_status = evidence_status
  )
  extra <- data.frame(
    fs_status = membership$fs_status,
    hs_status = membership$hs_status,
    source_hs_group_id = .pedigree_na_if_empty(membership$hs_group_id),
    stringsAsFactors = FALSE
  )
  .new_pedigree(core, extra, x, prefix = prefix, family_source = family_source)
}

#' @rdname as_pedigree
#' @export
as_pedigree.sibswift_parent_pair_discovery <- function(
    x, allow_provisional = FALSE, ...) {
  .reject_unused_dots(list(...), "as_pedigree.sibswift_parent_pair_discovery")
  checkmate::assert_flag(allow_provisional)
  if (!allow_provisional) {
    cli::cli_abort(c(
      "Candidate parent-pair discovery is not a confirmed pedigree.",
      "i" = paste0(
        "Set `allow_provisional = TRUE` to export clean CANDIDATE links explicitly; ",
        "Rows marked for review and UNCERTAIN rows will retain missing parents."
      )
    ))
  }
  validate_result_object(x)
  discovery <- x$discovery
  is_candidate <- discovery$clean_new_mating_candidate
  parent1_id <- .pedigree_na_if_empty(discovery$sire_id)
  parent2_id <- .pedigree_na_if_empty(discovery$dam_id)
  parent1_id[!is_candidate] <- NA_character_
  parent2_id[!is_candidate] <- NA_character_
  core <- .pedigree_core(
    individual_id = discovery$individual_id,
    parent1_id = parent1_id,
    parent2_id = parent2_id,
    parent1_role = .pedigree_typed_roles(parent1_id, "SIRE"),
    parent2_role = .pedigree_typed_roles(parent2_id, "DAM"),
    source_group_id = .pedigree_na_if_empty(discovery$candidate_id),
    pedigree_source = rep("CANDIDATE", nrow(discovery)),
    evidence_status = discovery$discovery_status
  )
  .new_pedigree(core, data.frame(row.names = seq_len(nrow(core))), x)
}

#' @rdname as_pedigree
#' @export
as_pedigree.sibswift_reference_check <- function(x, ...) {
  .reject_unused_dots(list(...), "as_pedigree.sibswift_reference_check")
  contract <- x$contract
  if (!is.list(contract) ||
      !is.data.frame(contract$ref_sib_map) ||
      !is.data.frame(contract$parent_map)) {
    cli::cli_abort(c(
      "The reference check does not contain the frozen original pedigree maps.",
      "i" = "Re-run `check_reference_records()` with the current package version."
    ))
  }
  ref_map <- contract$ref_sib_map
  parent_map <- contract$parent_map
  .validate_ref_ped_maps(ref_map, parent_map)
  permutation_applied <- isTRUE(x$permutation_applied)
  if (!identical(permutation_applied, isTRUE(contract$permutation_applied))) {
    cli::cli_abort("The reference-check permutation flags are inconsistent.")
  }
  family_index <- match(ref_map$family_id, parent_map$family_id)
  if (anyNA(family_index)) {
    cli::cli_abort("Every original reference-sibling family must have a parent-map row.")
  }
  parent1_id <- .pedigree_na_if_empty(parent_map$sire_id[family_index])
  parent2_id <- .pedigree_na_if_empty(parent_map$dam_id[family_index])
  n <- nrow(ref_map)
  audit_scope <- if (permutation_applied) {
    "ORIGINAL_RELATIONSHIPS_ONLY"
  } else {
    "ORIGINAL_AUDIT"
  }
  audit <- .reference_pedigree_audit(x, ref_map, permutation_applied)
  core <- .pedigree_core(
    individual_id = ref_map$individual_id,
    parent1_id = parent1_id,
    parent2_id = parent2_id,
    parent1_role = .pedigree_typed_roles(parent1_id, "SIRE"),
    parent2_role = .pedigree_typed_roles(parent2_id, "DAM"),
    source_group_id = ref_map$family_id,
    pedigree_source = rep("REGISTERED", n),
    evidence_status = rep("ORIGINAL_RECORD", n)
  )
  extra <- data.frame(
    audit_scope = rep(audit_scope, n),
    ref_sib_status = audit$ref_sib_status,
    parent_record_status = audit$parent_record_status,
    family_check_status = audit$family_check_status,
    assignment_ready = audit$assignment_ready,
    stringsAsFactors = FALSE
  )
  .new_pedigree(core, extra, x)
}

.pedigree_core <- function(individual_id, parent1_id, parent2_id,
                           parent1_role, parent2_role, source_group_id,
                           pedigree_source, evidence_status) {
  data.frame(
    individual_id = as.character(individual_id),
    parent1_id = as.character(parent1_id),
    parent2_id = as.character(parent2_id),
    parent1_role = as.character(parent1_role),
    parent2_role = as.character(parent2_role),
    source_group_id = as.character(source_group_id),
    pedigree_source = as.character(pedigree_source),
    evidence_status = as.character(evidence_status),
    stringsAsFactors = FALSE
  )
}

.new_pedigree <- function(core, extra, source, prefix = NULL, family_source = NULL) {
  if (nrow(core) != nrow(extra)) {
    cli::cli_abort("Internal error: pedigree core and source columns have different row counts.")
  }
  out <- cbind(core, extra)
  source_class <- intersect(class(source), names(.pedigree_source_classes))
  if (length(source_class) != 1L) {
    cli::cli_abort("Internal error: the pedigree source class is not uniquely defined.")
  }
  attr(out, "schema_version") <- .sibswift_schema_version
  attr(out, "package_version") <- .pkg_version()
  attr(out, "source_result_class") <- source_class
  attr(out, "source_schema_version") <- if (is.null(source$schema_version)) {
    NA_integer_
  } else {
    source$schema_version
  }
  attr(out, "source_package_version") <- if (is.null(source$package_version)) {
    NA_character_
  } else {
    source$package_version
  }
  if (!is.null(prefix)) {
    attr(out, "anonymous_prefix") <- prefix
  }
  if (!is.null(family_source)) {
    attr(out, "family_source") <- family_source
  }
  class(out) <- c("sibswift_pedigree", "data.frame")
  rownames(out) <- NULL
  validate_result_object(out)
  out
}

.pedigree_na_if_empty <- function(x) {
  out <- as.character(x)
  out[!is.na(out) & !nzchar(out)] <- NA_character_
  out
}

.pedigree_typed_roles <- function(parent_id, role) {
  out <- rep(NA_character_, length(parent_id))
  out[!is.na(parent_id)] <- role
  out
}

.validate_parent_prefix <- function(prefix) {
  checkmate::assert_string(prefix, min.chars = 1L, max.chars = 9L)
  if (!grepl("^[A-Za-z0-9_]+$", prefix)) {
    cli::cli_abort(c(
      "`prefix` must contain only ASCII letters, digits and underscores.",
      "i" = "Use 1-9 characters so every anonymous parent ID stays within 15 characters."
    ))
  }
  invisible(prefix)
}

.anonymous_parent_ids <- function(prefix, index) {
  paste0(prefix, sprintf("%06d", index))
}

.check_anonymous_parent_ids <- function(parent_ids, visible_ids) {
  parent_ids <- unique(parent_ids[!is.na(parent_ids)])
  collision <- intersect(parent_ids, visible_ids[!is.na(visible_ids)])
  if (length(collision)) {
    cli::cli_abort(c(
      "Anonymous parent IDs collide with existing analysis identifiers.",
      "x" = "Change `prefix` before exporting the pedigree.",
      "x" = "Collisions: {.val {utils::head(collision, 5L)}}."
    ))
  }
  invisible(TRUE)
}

.validate_ref_ped_maps <- function(ref_map, parent_map) {
  ref_columns <- c("individual_id", "family_id", "weight")
  parent_columns <- c("family_id", "sire_id", "dam_id")
  if (!all(ref_columns %in% names(ref_map)) || !all(parent_columns %in% names(parent_map))) {
    cli::cli_abort("The frozen original pedigree maps do not have the required columns.")
  }
  .validate_ref_map_keys(ref_map)
  .validate_parent_map_keys(parent_map)
  invisible(TRUE)
}

.validate_ref_map_keys <- function(ref_map) {
  ids <- as.character(ref_map$individual_id)
  families <- as.character(ref_map$family_id)
  invalid_ids <- anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)
  invalid_families <- anyNA(families) || any(!nzchar(families))
  if (invalid_ids || invalid_families) {
    cli::cli_abort("The original reference-sibling map contains missing or duplicate keys.")
  }
  invisible(TRUE)
}

.validate_parent_map_keys <- function(parent_map) {
  families <- parent_map$family_id
  if (anyNA(families) || any(!nzchar(families)) || anyDuplicated(families)) {
    cli::cli_abort("The original parent map contains missing or duplicate family keys.")
  }
  invisible(TRUE)
}

.reference_pedigree_audit <- function(x, ref_map, permutation_applied) {
  n <- nrow(ref_map)
  if (permutation_applied) {
    return(list(
      ref_sib_status = rep(NA_character_, n),
      parent_record_status = rep(NA_character_, n),
      family_check_status = rep(NA_character_, n),
      assignment_ready = rep(NA, n)
    ))
  }
  required <- c("ref_sibs", "parents", "families")
  if (!all(required %in% names(x)) ||
      !is.data.frame(x$ref_sibs) || !is.data.frame(x$parents) ||
      !is.data.frame(x$families)) {
    cli::cli_abort("The reference check does not contain its original audit tables.")
  }
  ref_index <- match(ref_map$individual_id, x$ref_sibs$individual_id)
  parent_index <- match(ref_map$family_id, x$parents$family_id)
  family_index <- match(ref_map$family_id, x$families$family_id)
  valid_ref <- !is.na(ref_index)
  valid_ref[valid_ref] <- x$ref_sibs$recorded_family[ref_index[valid_ref]] ==
    ref_map$family_id[valid_ref]
  if (any(!valid_ref) || anyNA(parent_index) || anyNA(family_index)) {
    cli::cli_abort(c(
      "The original reference records and audit tables do not align.",
      "i" = "Audit conclusions cannot be attached to a different family map."
    ))
  }
  list(
    ref_sib_status = as.character(x$ref_sibs$status[ref_index]),
    parent_record_status = as.character(x$parents$status[parent_index]),
    family_check_status = as.character(x$families$status[family_index]),
    assignment_ready = as.logical(x$families$assignment_ready[family_index])
  )
}

.validate_pedigree_result <- function(x) {
  .validate_pedigree_shape(x)
  source_class <- .validate_pedigree_source(x)
  .validate_pedigree_status(x)
  .validate_pedigree_parents(x)
  if (identical(source_class, "sibswift_fs_reconstruction")) {
    .validate_recon_pedigree(x)
  } else if (identical(source_class, "sibswift_parent_pair_discovery")) {
    .validate_discovery_pedigree(x)
  } else {
    .validate_reference_pedigree(x)
  }
  invisible(x)
}

.validate_pedigree_shape <- function(x) {
  if (!is.data.frame(x)) {
    .validate_result_abort("pedigree", "Expected a data frame.")
  }
  .validate_result_versions(list(
    schema_version = attr(x, "schema_version"),
    package_version = attr(x, "package_version")
  ))
  if (anyDuplicated(names(x)) || length(names(x)) < length(.pedigree_core_columns) ||
      !identical(names(x)[seq_along(.pedigree_core_columns)], .pedigree_core_columns)) {
    .validate_result_abort(
      "pedigree",
      "The first eight columns must be the unique documented pedigree columns in order."
    )
  }
  list_columns <- names(x)[vapply(x, is.list, logical(1))]
  if (length(list_columns)) {
    .validate_result_abort("pedigree", "Pedigree columns must be flat, not list columns.")
  }
  character_columns <- setdiff(names(x), "assignment_ready")
  wrong_type <- character_columns[!vapply(x[character_columns], is.character, logical(1))]
  if (length(wrong_type)) {
    .validate_result_abort(
      "pedigree",
      paste("Expected character columns:", paste(wrong_type, collapse = ", "), ".")
    )
  }
  invisible(TRUE)
}

.validate_pedigree_source <- function(x) {
  source_class <- attr(x, "source_result_class")
  if (!is.character(source_class) || length(source_class) != 1L ||
      is.na(source_class) || !source_class %in% names(.pedigree_source_classes)) {
    .validate_result_abort("source_result_class", "The pedigree source class is invalid.")
  }
  expected_source <- unname(.pedigree_source_classes[[source_class]])
  if (any(is.na(x$pedigree_source)) || any(x$pedigree_source != expected_source)) {
    .validate_result_abort("pedigree_source", "Every row must match the source result class.")
  }
  source_class
}

.validate_pedigree_status <- function(x) {
  ids <- x$individual_id
  if (anyNA(ids) || anyDuplicated(ids) || any(.pedigree_reserved_ids(ids))) {
    .validate_result_abort(
      "individual_id",
      "Individual IDs must be unique, non-missing and distinct from missing-parent encodings."
    )
  }
  if (anyNA(x$evidence_status) || any(!nzchar(x$evidence_status))) {
    .validate_result_abort("evidence_status", "Evidence status must be non-missing and nonblank.")
  }
  if (any(!is.na(x$source_group_id) & !nzchar(x$source_group_id))) {
    .validate_result_abort("source_group_id", "Present source group IDs must be nonblank.")
  }
  invisible(TRUE)
}

.pedigree_reserved_ids <- function(ids) {
  !is.na(ids) & trimws(ids) %in% c("", "0", "*", "NA")
}

.validate_pedigree_parents <- function(x) {
  for (slot in 1:2) {
    parent <- x[[paste0("parent", slot, "_id")]]
    role <- x[[paste0("parent", slot, "_role")]]
    missing <- is.na(parent)
    if (any(missing & !is.na(role)) ||
        any(!missing & (is.na(role) | !role %in% c("SIRE", "DAM", "UNKNOWN"))) ||
        any(.pedigree_reserved_ids(parent))) {
      .validate_result_abort(
        paste0("parent", slot),
        "Parent IDs and roles must be present or missing together and avoid reserved missing encodings."
      )
    }
    if (any(!missing & parent == x$individual_id)) {
      .validate_result_abort(paste0("parent", slot), "An individual cannot be its own parent.")
    }
  }
  both <- !is.na(x$parent1_id) & !is.na(x$parent2_id)
  if (any(both & x$parent1_id == x$parent2_id)) {
    .validate_result_abort("parents", "The two parent slots must not repeat the same individual.")
  }
  invisible(TRUE)
}

.validate_typed_pedigree_roles <- function(x) {
  if (any(!is.na(x$parent1_id) & x$parent1_role != "SIRE") ||
      any(!is.na(x$parent2_id) & x$parent2_role != "DAM")) {
    .validate_result_abort(
      "parent_roles",
      "Typed parent1 must be SIRE and typed parent2 must be DAM."
    )
  }
  invisible(TRUE)
}

.validate_recon_prefix <- function(x) {
  prefix <- attr(x, "anonymous_prefix")
  if (!is.character(prefix) || length(prefix) != 1L || is.na(prefix) ||
      nchar(prefix) > 9L || !grepl("^[A-Za-z0-9_]+$", prefix)) {
    .validate_result_abort(
      "anonymous_prefix",
      "A valid prefix of 1-9 ASCII letters, digits or underscores is required."
    )
  }
  invisible(TRUE)
}

.validate_recon_ped_fs <- function(x) {
  if (!identical(x$evidence_status, x$fs_status)) {
    .validate_result_abort("reconstruction_status", "The reconstruction status columns are inconsistent.")
  }
  is_fs <- x$fs_status == "FS"
  if (any(is_fs & (is.na(x$source_group_id) | is.na(x$parent1_id) |
                   is.na(x$parent2_id) | x$parent1_role != "UNKNOWN" |
                   x$parent2_role != "UNKNOWN")) ||
      any(!is_fs & (!is.na(x$parent1_id) | !is.na(x$parent2_id) |
                    !is.na(x$source_group_id)))) {
    .validate_result_abort(
      "reconstruction_parents",
      "Only accepted FS rows have a source FS group and two anonymous parents."
    )
  }
  invisible(TRUE)
}

.validate_recon_ped_units <- function(x, u_rows) {
  u_groups <- split(u_rows, x$source_group_id[u_rows])
  unit_parents <- lapply(u_groups, function(rows) {
    if (length(unique(x$evidence_status[rows])) != 1L ||
        length(unique(x$fs_status[rows])) != 1L) {
      .validate_result_abort("evidence_status", "Each source_group_id must carry one consistent status.")
    }
    p1 <- x$parent1_id[rows]
    p2 <- x$parent2_id[rows]
    r1 <- x$parent1_role[rows]
    r2 <- x$parent2_role[rows]
    if (any(is.na(p1) | is.na(p2) | r1 != "UNKNOWN" | r2 != "UNKNOWN")) {
      .validate_result_abort("reconstruction_parents", "Family units must have two UNKNOWN-role parents.")
    }
    if (length(unique(p1)) != 1L || length(unique(p2)) != 1L) {
      .validate_result_abort("reconstruction_parents", "Family unit members must share the same parent pair.")
    }
    st <- x$evidence_status[rows][1L]
    if (st %in% c("singleton_in_block", "singleton_unplaced") && length(rows) != 1L) {
      .validate_result_abort("reconstruction_parents", "Singleton family units must have one row.")
    }
    if (identical(st, "model_accepted_FS") && length(rows) < 2L) {
      .validate_result_abort("reconstruction_parents", "Model-accepted FS units must have at least two rows.")
    }
    c(p1[1L], p2[1L])
  })
  all_unit_parents <- unlist(unit_parents, use.names = FALSE)
  if (length(all_unit_parents) && anyDuplicated(all_unit_parents)) {
    .validate_result_abort(
      "reconstruction_parents", "Different family units must not share anonymous parent IDs."
    )
  }
  invisible(TRUE)
}

.validate_recon_ped_part <- function(x) {
  levels <- c("model_accepted_FS", "singleton_in_block", "singleton_unplaced", "unresolved")
  if (any(!x$evidence_status %in% levels)) {
    .validate_result_abort(
      "evidence_status", "Partition evidence status must be one of the four family levels."
    )
  }
  if (any((x$evidence_status == "model_accepted_FS") != (x$fs_status == "FS")) ||
      any((x$evidence_status == "unresolved") != (x$fs_status == "UNRESOLVED"))) {
    .validate_result_abort(
      "reconstruction_status", "Partition evidence status is inconsistent with fs_status."
    )
  }
  has_unit <- !is.na(x$source_group_id)
  if (any(has_unit != (x$evidence_status != "unresolved"))) {
    .validate_result_abort(
      "reconstruction_parents", "Only rows with a family unit may have anonymous parents."
    )
  }
  if (any(!has_unit & (!is.na(x$parent1_id) | !is.na(x$parent2_id) |
                       !is.na(x$parent1_role) | !is.na(x$parent2_role)))) {
    .validate_result_abort(
      "reconstruction_parents", "Unresolved rows must have missing parents and missing roles."
    )
  }
  .validate_recon_ped_units(x, which(has_unit))
  invisible(TRUE)
}

.validate_recon_pedigree <- function(x) {
  .validate_pedigree_extras(x, .pedigree_recon_columns)
  .validate_recon_prefix(x)
  if (any(!x$fs_status %in% c("FS", "NOT_ASSERTED", "UNRESOLVED")) ||
      any(!x$hs_status %in% c("HS", "NOT_ASSERTED", "UNRESOLVED"))) {
    .validate_result_abort("reconstruction_status", "The reconstruction status columns are inconsistent.")
  }
  is_hs <- x$hs_status == "HS"
  if (any(is_hs & is.na(x$source_hs_group_id)) || any(!is_hs & !is.na(x$source_hs_group_id))) {
    .validate_result_abort(
      "source_hs_group_id",
      "An HS source group must be present exactly for HS rows; HS is not expanded into parents."
    )
  }
  mode <- attr(x, "family_source")
  if (is.null(mode)) mode <- "fs_status"
  if (!is.character(mode) || length(mode) != 1L || is.na(mode) ||
      !mode %in% c("fs_status", "family_partition")) {
    .validate_result_abort(
      "family_source", "The family_source attribute must be 'fs_status' or 'family_partition'."
    )
  }
  if (identical(mode, "fs_status")) {
    .validate_recon_ped_fs(x)
  } else {
    .validate_recon_ped_part(x)
  }
  invisible(TRUE)
}

.validate_discovery_pedigree <- function(x) {
  .validate_typed_pedigree_roles(x)
  if (any(!x$evidence_status %in% c("CANDIDATE", "UNCERTAIN"))) {
    .validate_result_abort("evidence_status", "Discovery status must be CANDIDATE or UNCERTAIN.")
  }
  uncertain <- x$evidence_status == "UNCERTAIN"
  if (any(uncertain & (!is.na(x$parent1_id) | !is.na(x$parent2_id))) ||
      any(x$evidence_status == "CANDIDATE" & is.na(x$source_group_id))) {
    .validate_result_abort(
      "candidate_parents",
      "UNCERTAIN rows must have missing parents; CANDIDATE rows need their candidate source key."
    )
  }
  invisible(TRUE)
}

.validate_reference_pedigree <- function(x) {
  .validate_pedigree_extras(x, .pedigree_reference_columns)
  .validate_typed_pedigree_roles(x)
  if (any(x$evidence_status != "ORIGINAL_RECORD") || anyNA(x$source_group_id) ||
      !is.logical(x$assignment_ready)) {
    .validate_result_abort("registered_pedigree", "The registered pedigree columns are inconsistent.")
  }
  if (length(unique(x$audit_scope)) > 1L ||
      any(!x$audit_scope %in% c("ORIGINAL_AUDIT", "ORIGINAL_RELATIONSHIPS_ONLY"))) {
    .validate_result_abort("audit_scope", "The reference audit scope is invalid or mixed.")
  }
  if (identical(unique(x$audit_scope), "ORIGINAL_RELATIONSHIPS_ONLY")) {
    status <- x[c("ref_sib_status", "parent_record_status", "family_check_status")]
    if (!all(vapply(status, function(column) all(is.na(column)), logical(1))) ||
        !all(is.na(x$assignment_ready))) {
      .validate_result_abort(
        "audit_scope",
        "Effective-map audit conclusions must be missing in the original-relationships-only view."
      )
    }
  }
  invisible(TRUE)
}

.validate_pedigree_extras <- function(x, required) {
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "pedigree",
      paste("Missing source-specific columns:", paste(missing, collapse = ", "), ".")
    )
  }
  character_columns <- setdiff(required, "assignment_ready")
  wrong_type <- character_columns[!vapply(x[character_columns], is.character, logical(1))]
  if (length(wrong_type)) {
    .validate_result_abort(
      "pedigree",
      paste("Source-specific columns must be character:", paste(wrong_type, collapse = ", "), ".")
    )
  }
  invisible(TRUE)
}

.pedigree_export_tables <- function(x) {
  out <- data.frame(as.list(x), stringsAsFactors = FALSE, check.names = FALSE)
  for (column in c("parent1_id", "parent2_id")) {
    missing <- is.na(out[[column]])
    out[[column]][missing] <- "0"
  }
  list(individual_pedigree = out)
}
