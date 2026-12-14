# ============================================================================
# assign_input.R — Assignment input preparation and reference resolution
# ============================================================================
#
# Owns control-independent input validation, reference resolution, candidate
# overlap/argument guards, diagnostic matrices and node-matrix slimming.
# Public entry, control, decisions, bounded layout, cluster tiers, priors and
# result assembly remain in assign.R.

# Record the caller's input shape from the rate's length, never from its
# values: `rep(0.01, n_marker)` is still a marker vector even when every value
# agrees, and value variation cannot tell the two input shapes apart.
.error_rate_shape <- function(error_rate) {
  if (length(error_rate) == 1L) "scalar" else "marker_vector"
}


# Candidate parents and test individuals must not overlap. Both routes are
# checked once, and both reject **before any scoring**:
#   * `candidate_parents` supplied directly: it enters the pre-assignment
#     reference check (`.extend_role_pool`'s parent search pool), so
#     including test individuals would make the reference check depend on the test
#     batch composition; this must fail closed;
#   * a frozen `reference_check`: the same guard applies to the supplied-ref_check
#     route. `contract` is read only from objects that inherit from
#     `sibswift_reference_check` (`NULL` does not inherit, so no separate null
#     check is needed); other types are left to
#     `.validate_reference_check()` for an explicit must-inherit error,
#     rather than a low-level `$` operator error (old objects without IDs are
#     likewise failed closed by that validator).
# The order of the two checks and the error text match the earlier inline
# implementation.
.check_candidate_overlap <- function(test_ids, candidate_parents,
                                               reference_check) {
  if (!is.null(candidate_parents)) {
    candidate_test_overlap <- intersect(test_ids, candidate_parents$parent_id)
    if (length(candidate_test_overlap) > 0L) {
      cli::cli_abort(c(
        "`candidate_parents` must not contain test individuals.",
        "x" = sprintf(
          "Overlapping IDs: %s",
          paste(utils::head(candidate_test_overlap, 5L), collapse = ", ")
        ),
        "i" = "Candidate parents enter the pre-assignment reference check; test individuals would leak into it."
      ))
    }
  }
  if (inherits(reference_check, "sibswift_reference_check")) {
    frozen_ids <- reference_check$contract$candidate_parent_ids
    if (is.null(frozen_ids)) frozen_ids <- character(0)
    frozen_overlap <- intersect(test_ids, frozen_ids)
    if (length(frozen_overlap) > 0L) {
      cli::cli_abort(c(
        "Frozen `reference_check` candidate parents must not contain test individuals.",
        "x" = sprintf(
          "Overlapping IDs: %s",
          paste(utils::head(frozen_overlap, 5L), collapse = ", ")
        ),
        "i" = paste0(
          "Re-run the reference check without test individuals in `candidate_parents`,",
          " or drop them from `test_ids`."
        )
      ))
    }
  }
  invisible(TRUE)
}

# `reference_policy = "none"` and supplying `reference_check` are mutually
# exclusive: the none route does not run the reference check, so supplying one
# means the caller has mixed the two semantics. The error text matches the
# earlier inline implementation.
.check_reference_args <- function(reference_policy, reference_check) {
  if (reference_policy == "none" && !is.null(reference_check)) {
    cli::cli_abort("`reference_check` cannot be supplied when `reference_policy = \"none\"`.")
  }
  invisible(TRUE)
}

# Reference resolution may return a **zero-row** reference-sibling table; downstream it
# means exactly the same as no reference siblings at all, so it is normalized to `NULL`
# instead of making every consumer test for it (`nrow(NULL)` is NULL, and
# null checks are easy to get wrong).
.drop_empty_ref_sibs <- function(ref_sibs) {
  if (!is.null(ref_sibs) && nrow(ref_sibs) == 0L) {
    return(NULL)
  }
  ref_sibs
}

# Default storage policy (store_full_matrices = FALSE): X/L node columns are
# dropped from every stored test-by-node matrix once decisions are final.
# Decision-relevant X/L values stay available in `topk`, `assignment`,
# `new_mating_candidates`, and `latent_parent_nodes`; registered-family
# columns are untouched. This also removes the duplicated X conflict block
# that full storage appends after the placeholder columns.
.slim_node_matrices <- function(result, cross_competition,
                                     latent_competition, store_full_matrices) {
  if (isTRUE(store_full_matrices)) {
    return(result)
  }
  drop_ids <- c(
    if (is.null(cross_competition)) character(0) else cross_competition$x_ids,
    if (is.null(latent_competition)) {
      character(0)
    } else {
      latent_competition$latent_ids
    }
  )
  if (length(drop_ids) == 0L) {
    return(result)
  }
  matrix_fields <- c(
    "conflict_matrix",
    "conflict_effective_marker_count",
    "ibs_matrix",
    "predictive_loglik_matrix",
    "paternal_half_sib_loglik_matrix",
    "maternal_half_sib_loglik_matrix",
    "relation_gap_matrix",
    "relationship_alternative_loglik",
    "top_alternative_relationship",
    "top_alternative_family",
    "shared_parent_annotation",
    "effective_marker_count",
    "effective_block_count",
    "relationship_effective_marker_count",
    "conditional_score_matrix",
    "reliability_matrix",
    "score_matrix"
  )
  for (field in matrix_fields) {
    mat <- result[[field]]
    if (is.null(mat) || !is.matrix(mat)) {
      next
    }
    result[[field]] <- mat[, !(colnames(mat) %in% drop_ids), drop = FALSE]
  }
  result
}

.prepare_assign_input <- function(genotype, parents, ref_sibs, test_ids,
                                       run_preflight = TRUE,
                                       candidate_parents = NULL,
                                       max_parent_pairs = NULL,
                                       min_effective_markers = NULL) {
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  .validate_ref_sib_families(parent_entries, ref_sib_table)
  # Design section 6.2: the guard needs the reference-sibling table as well as the parent
  # records, because the reference check also builds zero-parent families from
  # reference siblings
  # and searches them over the registered pools. The marker floor decides each
  # one-parent family's completion search, so it has to be the reference check's value.
  if (!is.null(max_parent_pairs)) {
    .check_parent_pair_grid(
      parent_entries,
      candidate_parents = candidate_parents,
      max_parent_pairs = max_parent_pairs,
      ref_sib_table = ref_sib_table,
      genotype = genotype,
      min_effective_markers = min_effective_markers
    )
  }
  parent_ids <- .parent_ids(parent_entries)
  if (is.null(test_ids)) {
    reference_ids <- union(parent_ids, ref_sib_table$individual_id)
    if (!is.null(candidate_parents)) {
      reference_ids <- union(reference_ids, candidate_parents$parent_id)
    }
    test_ids <- setdiff(rownames(genotype), reference_ids)
  }
  if (length(test_ids) == 0L) {
    cli::cli_abort("No test individuals found.")
  }
  if (anyDuplicated(test_ids)) {
    cli::cli_abort("`test_ids` must contain unique individual IDs.")
  }
  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0L) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }
  overlap <- intersect(
    test_ids,
    union(parent_ids, ref_sib_table$individual_id)
  )
  if (length(overlap) > 0L) {
    cli::cli_abort(c(
      "Test individuals must not also be parents or reference siblings in `assign_families()`.",
      "x" = sprintf(
        "Overlapping IDs: %s",
        paste(utils::head(overlap, 5L), collapse = ", ")
      ),
      "i" = "Use the dedicated leave-one-out diagnostic for reference checking."
    ))
  }
  preflight <- if (run_preflight) {
    .preflight_normalized(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      parent_entries = parent_entries,
      ref_sib_table = ref_sib_table,
      test_ids = test_ids
    )
  } else {
    NULL
  }
  if (!is.null(preflight)) {
    .abort_failed_preflight(preflight)
  }
  list(
    parent_entries = parent_entries,
    ref_sib_table = ref_sib_table,
    test_ids = test_ids,
    preflight = preflight
  )
}

.resolve_references <- function(genotype, parents, ref_sibs,
                                     parent_entries, ref_sib_table, test_ids,
                                     reference_check, reference_policy,
                                     population_af, error_rate,
                                     error_rate_supplied, ref_sib_contamination,
                                     contamination_supplied,
                                     min_effective_markers, allow_no_ready,
                                     candidate_parents = NULL, n_cores = 1L) {
  if (reference_policy == "strict") {
    return(.strict_references(
      genotype, parents, ref_sibs, reference_check, population_af,
      error_rate, error_rate_supplied, ref_sib_contamination,
      contamination_supplied, min_effective_markers, allow_no_ready,
      candidate_parents = candidate_parents, n_cores = n_cores
    ))
  }
  .unchecked_references(
    genotype, parents, ref_sibs, parent_entries, ref_sib_table, test_ids,
    population_af, error_rate, ref_sib_contamination
  )
}

.strict_references <- function(genotype, parents, ref_sibs,
                                    reference_check, population_af, error_rate,
                                    error_rate_supplied, ref_sib_contamination,
                                    contamination_supplied,
                                    min_effective_markers, allow_no_ready,
                                    candidate_parents = NULL, n_cores = 1L) {
  cli::cli_alert_info("Step 1/5: Freezing the parent and reference-sibling reference check...")
  if (is.null(reference_check)) {
    # The ref_check is its own stage with its own run record; the caller's request
    # is passed through as received (design 10.5.5, item 1).
    reference_check <- check_reference_records(
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      error_rate = error_rate,
      population_af = population_af,
      ref_sib_contamination = ref_sib_contamination,
      min_effective_markers = min_effective_markers,
      candidate_parents = candidate_parents,
      n_cores = n_cores
    )
  } else if (is.null(candidate_parents)) {
    .validate_reference_check(reference_check, genotype, parents, ref_sibs)
    # An ref_check built with a catalog cannot be reused without it: that would
    # turn the X candidate competition off (design section 6.3.2).
    .require_reused_catalog(reference_check)
    .validate_frozen_params(
      reference_check = reference_check,
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      error_rate_supplied = error_rate_supplied,
      ref_sib_contamination = ref_sib_contamination,
      contamination_supplied = contamination_supplied
    )
  } else {
    # Design section 3.4 / 4.6: a frozen ref_check may be reused together with the
    # catalog it checked, but only after every material of this call has been
    # checked against the reference check's versioned source record. This runs before
    # the general structural check and before any scoring, so a mismatch is
    # reported with the field, individual and marker it came from.
    .validate_reuse_contract(
      reference_check = reference_check,
      genotype = genotype,
      parents = parents,
      ref_sibs = ref_sibs,
      candidate_parents = candidate_parents,
      population_af = population_af,
      error_rate = error_rate,
      error_rate_supplied = error_rate_supplied,
      ref_sib_contamination = ref_sib_contamination,
      contamination_supplied = contamination_supplied
    )
    .validate_reference_check(reference_check, genotype, parents, ref_sibs)
  }
  if (!allow_no_ready && !any(reference_check$families$assignment_ready)) {
    cli::cli_abort("No candidate family passed the frozen reference check.")
  }
  scoring_ref_sibs <- reference_check$checked_ref_sibs
  if (nrow(scoring_ref_sibs) == 0L) {
    scoring_ref_sibs <- NULL
  }
  list(
    ref_check = reference_check,
    parents = reference_check$checked_parents,
    ref_sibs = scoring_ref_sibs,
    families = reference_check$families,
    background = list(
      population_af = reference_check$population_af,
      frequency_source = reference_check$background_metadata$frequency_source,
      sample_ids = reference_check$background_metadata$sample_ids
    ),
    error_rate = reference_check$error_rate,
    ref_sib_contamination = reference_check$params$ref_sib_contamination
  )
}

.unchecked_references <- function(genotype, parents, ref_sibs,
                                       parent_entries, ref_sib_table, test_ids,
                                       population_af, error_rate,
                                       ref_sib_contamination) {
  if (length(parent_entries) == 0L &&
      (is.null(ref_sib_table) || nrow(ref_sib_table) == 0L)) {
    cli::cli_abort(c(
      "At least one parent family or reference-sibling family is required for assignment.",
      "i" = "Use `reconstruct_sibships()` for offspring-only sibship reconstruction."
    ))
  }
  list( # nolint: object_usage_linter. # The genotype argument is used by a cross-file helper.
    ref_check = NULL,
    parents = parent_entries,
    ref_sibs = ref_sibs,
    families = .unchecked_family_table(
      parent_entries,
      ref_sib_table,
      genotype = genotype
    ),
    background = .prepare_background(genotype, test_ids, population_af),
    error_rate = .normalize_marker_vector(
      error_rate,
      ncol(genotype),
      "error_rate",
      lower = 0,
      upper = 1,
      marker_ids = colnames(genotype)
    ),
    ref_sib_contamination = ref_sib_contamination
  )
}

.assignment_diagnostics <- function(genotype, parents, ref_sibs, test_ids,
                                         family_ids, backend) {
  conflict <- .conflict_diagnostics(
    genotype,
    parents,
    test_ids,
    family_ids,
    backend
  )
  list(
    conflict = conflict$rate,
    conflict_effective = conflict$effective,
    ibs = .ibs_diagnostics(
      genotype,
      ref_sibs,
      test_ids,
      family_ids,
      backend
    )
  )
}

.conflict_diagnostics <- function(genotype, parents, test_ids,
                                       family_ids, backend) {
  rate <- matrix(
    NA_real_,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  effective <- matrix(
    0L,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  parent_entries <- .normalize_parents(parents, genotype)
  trio_ids <- names(parent_entries)[
    vapply(parent_entries, .parent_mode, character(1)) == "trio"
  ]
  trio_ids <- intersect(trio_ids, family_ids)
  if (length(trio_ids) == 0L) {
    return(list(rate = rate, effective = effective))
  }
  trio_parents <- parent_entries[trio_ids]
  class(trio_parents) <- "sibswift_parents"
  trio_conflict <- mendelian_conflict(
    genotype,
    trio_parents,
    test_ids,
    backend = backend
  )
  rate[, trio_ids] <- trio_conflict[test_ids, trio_ids, drop = FALSE]
  trio_effective <- attr(trio_conflict, "effective_marker_count")
  effective[, trio_ids] <- trio_effective[test_ids, trio_ids, drop = FALSE]
  list(rate = rate, effective = effective)
}

.ibs_diagnostics <- function(genotype, ref_sibs, test_ids, family_ids,
                                      backend) {
  out <- matrix(
    NA_real_,
    nrow = length(test_ids),
    ncol = length(family_ids),
    dimnames = list(test_ids, family_ids)
  )
  ref_sib_object <- .prepare_ref_sibs(ref_sibs, genotype)
  if (nrow(ref_sib_object) == 0L) {
    return(out)
  }
  raw <- ref_sib_ibs(
    genotype,
    ref_sib_object,
    test_ids,
    backend = backend
  )
  # A family with no typed parents and no usable siblings can still appear
  # in the raw reference table after exclusion from predictive scoring.
  scored <- intersect(family_ids, colnames(raw))
  out[, scored] <- raw[test_ids, scored, drop = FALSE]
  out
}
