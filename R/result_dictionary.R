#' Data dictionary for sibswift result tables
#'
#' Describe every column written by [write_result_tables()] and every column
#' of the public result tables. The dictionary uses breeding and quantitative
#' genetics language; it is a reference for column meaning, not a second
#' statistical model.
#'
#' @return A data frame with columns `result_class`, `table`, `column`, `type`,
#'   `description` and `na_meaning`.
#' @details The dictionary covers assignment (`sibswift_result`),
#'   offspring-only reconstruction (`sibswift_fs_reconstruction`), candidate
#'   parent-pair discovery (`sibswift_parent_pair_discovery`) and individual
#'   pedigree (`sibswift_pedigree`) tables. It does
#'   not list columns removed from the public contract, such as the duplicate
#'   conditional log Bayes-factor columns. Log Bayes factors, ranking scores,
#'   log prior odds and log likelihoods are in natural-log units (nats);
#'   `*_margin_bits` columns are in log2 description-length bits. Neither scale
#'   is a probability, confidence or error rate. Posterior fields are `NA` when
#'   the prior-dependent posterior is not defined for that individual; the
#'   legacy `reliability` diagnostic is also documented there. The public result
#'   tables remain data frames; this dictionary and the typed summary objects
#'   document their contract but are not a comprehensive typed accessor API for
#'   every field. The discovery candidate table stores supporting test IDs as a
#'   list column in the result object; CSV export flattens that column to a
#'   semicolon-separated character column so every exported table is flat.
#' @family result-contract
#' @examples
#' dict <- result_dictionary()
#' subset(dict, table == "assignments", select = c(column, description))
#' @export
result_dictionary <- function() {
  rows <- list(
    .dictionary_rows(
      "sibswift_result", "assignments", .assignment_dictionary_columns(),
      .assign_dict_text()
    ),
    .dictionary_rows(
      "sibswift_result", "top_candidates", .topk_dictionary_columns(),
      .topk_dictionary_descriptions()
    ),
    .dictionary_rows(
      "sibswift_result", "reference_families", .reference_dictionary_columns(),
      .ref_dict_text()
    ),
    .dictionary_rows(
      "sibswift_result", "rejection_reasons", c("individual_id", "reason"),
      c(
        individual_id = "Test individual carrying the non-assignment reason.",
        reason = paste0(
          "One reason for status REJECT; a not-assigned individual can have ",
          "several rows. REJECT means evidence insufficient to assign, not ",
          "unrelated, excluded or an error."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_result", "run_summary",
      c(
        "schema_version", "package_version", "model", "n_individuals",
        "n_assigned", "n_rejected", "n_scored_families", "frequency_source",
        "backend", "n_cores_requested", "n_cores"
      ),
      .run_summary_descriptions()
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "membership",
      c("individual_id", "fs_group_id", "fs_status", "reason", "hs_group_id", "hs_status"),
      c(
        individual_id = "Individual identifier in the input order.",
        fs_group_id = paste0(
          "Model-accepted full-sib group ID; empty when the individual is not ",
          "a member. Acceptance is by the fitted model and description-length ",
          "criterion, not pedigree confirmation. Empty is non-membership, ",
          "not a group."
        ),
        fs_status = paste0(
          "Full-sib membership status: FS (member of a model-accepted full-sib ",
          "group), NOT_ASSERTED or UNRESOLVED. FS does not mean ",
          "pedigree-confirmed."
        ),
        reason = paste0(
          "Reason for the full-sib status. CONFIRMED_FS is the historical code ",
          "for membership in a model-accepted full-sib group; it does not mean ",
          "pedigree confirmation."
        ),
        hs_group_id = paste0(
          "Block-inferred shared-parent group ID; empty when the individual ",
          "is not in an accepted HS block. Empty is non-membership, not a group."
        ),
        hs_status = paste0(
          "Shared-parent membership status: HS (block-inferred), NOT_ASSERTED ",
          "or UNRESOLVED. HS is inferred for a block, not for every pair."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "full_sib_groups",
      c("fs_group_id", "n_members", "block_margin_bits", "family_margin_bits"),
      c(
        fs_group_id = paste0(
          "Model-accepted full-sib group ID; not a registered or ",
          "pedigree-confirmed family ID."
        ),
        n_members = "Number of individuals in the model-accepted group.",
        block_margin_bits = paste0(
          "Description-length margin of the accepted block, in log2 bits; ",
          "a decision margin, not a probability or error rate."
        ),
        family_margin_bits = paste0(
          "Description-length margin of the family within its block, in log2 ",
          "bits; a decision margin, not a probability or error rate."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "shared_parent_groups",
      c("hs_group_id", "n_members"),
      c(
        hs_group_id = paste0(
          "Block-inferred shared-parent group ID; labels are computational ",
          "and not registered family IDs."
        ),
        n_members = "Number of individuals in the block-inferred shared-parent group."
      )
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "family_partition",
      c(
        "individual_id", "inferred_family_id", "family_sample_size",
        "evidence_status", "internal_block_id"
      ),
      c(
        individual_id = "Individual identifier matching membership row order.",
        inferred_family_id = paste0(
          "Run-local anonymous inferred family unit ID (`FAM-000001` style) from the model partition, ",
          "including singleton family units; not a registered family ID, observed parent pair or ",
          "pedigree confirmation. Shared by members of one unit and unique to that unit within one run."
        ),
        family_sample_size = paste0(
          "Number of sampled individuals in this inferred family unit (1 for singleton families); ",
          "not total family size in the population."
        ),
        evidence_status = paste0(
          "Family assignment evidence level: model_accepted_FS (public model-accepted FS group), ",
          "singleton_in_block (singleton unit inside an accepted internal block), singleton_unplaced ",
          "(singleton unit not assigned to a non-abstained block) or unresolved (no family unit assigned). ",
          "Inferred units do not confirm parent identities or prove global unrelatedness across blocks."
        ),
        internal_block_id = paste0(
          "Run-local anonymous internal block ID (`BLK-000001` style) for non-abstained blocks, including ",
          "lone-FS blocks whose public hs_group_id is empty. Identifies shared internal block structure."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "pairs",
      c("id1", "id2", "relation_status"),
      c(
        id1 = "First individual of the unordered pair in canonical ID order.",
        id2 = "Second individual of the unordered pair in canonical ID order.",
        relation_status = paste0(
          "Pair status: FS, HS, NOT_ASSERTED or UNRESOLVED. An FS row means ",
          "both individuals belong to the same model-accepted full-sib group; ",
          "it is a group-membership row, not an independent pair-level test. ",
          "An HS row is block-inferred and likewise not a pair-level test. FS ",
          "takes precedence over HS for pairs within an accepted FS group."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_fs_reconstruction", "run_summary",
      c(
        "schema_version", "package_version", "n_individuals", "n_fs_groups",
        "n_hs_groups", "frequency_source", "reduction_backend",
        "n_cores_requested", "n_cores"
      ),
      .run_summary_descriptions()
    ),
    .dictionary_rows(
      "sibswift_parent_pair_discovery", "discovery",
      c(
        "individual_id", "candidate_id", "sire_id", "dam_id",
        "discovery_status", "clean_new_mating_candidate",
        "candidate_reference_class", "cross_vs_unknown_log_bf",
        "pair_gap_log_bf", "pair_gap_corrected_log_bf", "relation_gap_log_bf",
        "top_alternative_relationship", "conflict_rate",
        "conflict_expected", "conflict_tail_p", "conflict_flag", "review_reason",
        "effective_marker_count", "relationship_effective_marker_count",
        "n_candidate_support", "cohort_supported", "reject_reason",
        "search_status"
      ),
      .discovery_descriptions()
    ),
    .dictionary_rows(
      "sibswift_parent_pair_discovery", "top_candidates",
      c(
        "individual_id", "rank", "candidate_id", "sire_id", "dam_id",
        "log_bf", "conflict_rate", "effective_marker_count",
        "relation_gap_log_bf", "relationship_effective_marker_count",
        "top_alternative_relationship"
      ),
      .discovery_topk_descriptions()
    ),
    .dictionary_rows(
      "sibswift_parent_pair_discovery", "candidate_pairs",
      c(
        "candidate_id", "sire_id", "dam_id", "candidate_reference_class",
        "n_candidate_support", "cohort_supported", "supporting_individual_ids"
      ),
      .discovery_pair_descriptions()
    ),
    .dictionary_rows(
      "sibswift_parent_pair_discovery", "rejection_reasons",
      c("individual_id", "reason"),
      c(
        individual_id = "Test individual with an UNCERTAIN or flagged CANDIDATE row.",
        reason = paste0(
          "One rejection or conflict-review token; an individual can have several ",
          "rows. UNCERTAIN means evidence insufficient for a clean candidate; ",
          "CONFLICT_EXCESS marks a CANDIDATE for review. Neither proves that ",
          "the pair is absent or unrelated."
        )
      )
    ),
    .dictionary_rows(
      "sibswift_parent_pair_discovery", "run_summary",
      c(
        "schema_version", "package_version", "model", "parent_role",
        "n_individuals", "n_candidate", "n_flagged_candidate", "n_uncertain", "n_examined",
        "n_pool_sire", "n_pool_dam", "n_markers", "frequency_source",
        "backend", "n_cores_requested", "n_cores"
      ),
      .discovery_run_descriptions()
    ),
    .dictionary_rows(
      "sibswift_pedigree", "individual_pedigree",
      c(
        .pedigree_core_columns, # nolint: object_usage_linter. # Shared pedigree contract.
        .pedigree_recon_columns, # nolint: object_usage_linter. # Shared pedigree contract.
        .pedigree_reference_columns # nolint: object_usage_linter. # Shared pedigree contract.
      ),
      .pedigree_dict_text()
    )
  )
  do.call(rbind, rows)
}

.pedigree_dict_text <- function() {
  c(
    individual_id = "Individual identifier in source-result order; unique within the pedigree object.",
    parent1_id = paste0(
      "First parent ID. For typed parents this is the sire; for reconstruction it is a role-neutral ",
      "anonymous slot. NA means no supported parent, not an unobserved parent inferred by the model."
    ),
    parent2_id = paste0(
      "Second parent ID. For typed parents this is the dam; for reconstruction it is a role-neutral ",
      "anonymous slot. NA means no supported parent, not an unobserved parent inferred by the model."
    ),
    parent1_role = "Role of parent1: SIRE, DAM or UNKNOWN; NA exactly when parent1_id is missing.",
    parent2_role = "Role of parent2: SIRE, DAM or UNKNOWN; NA exactly when parent2_id is missing.",
    source_group_id = paste0(
      "Source-native group key: an FS group (include_singleton_families = FALSE), run-local inferred family unit ID ",
      "(include_singleton_families = TRUE reconstruction), candidate-pair key or registered family ID according to ",
      "pedigree_source. It is not a universal registered family ID."
    ),
    pedigree_source = paste0(
      "Relationship source: RECONSTRUCTED for anonymous reconstruction parents (model-accepted FS groups ",
      "or inferred family units), CANDIDATE for explicitly exported discovery candidates, or REGISTERED ",
      "for original reference records."
    ),
    evidence_status = paste0(
      "Source-native evidence category: FS/NOT_ASSERTED/UNRESOLVED for include_singleton_families = FALSE ",
      "(family_source attribute 'fs_status'), model_accepted_FS/singleton_in_block/singleton_unplaced/ ",
      "unresolved for partition-mode reconstruction ('family_partition'; CSV values identify mode), ",
      "CANDIDATE/UNCERTAIN for discovery, or ORIGINAL_RECORD for registered relationships."
    ),
    fs_status = "Original model-accepted full-sib membership status; FS is not pedigree confirmation.",
    hs_status = "Original block-inferred shared-parent status; HS is not expanded into pedigree parent links.",
    source_hs_group_id = paste0(
      "Original block-inferred shared-parent group ID. This preserves HS provenance without claiming a ",
      "unique shared-parent pedigree."
    ),
    audit_scope = paste0(
      "ORIGINAL_AUDIT when audit fields describe the original map; ORIGINAL_RELATIONSHIPS_ONLY after ",
      "permutation, when effective-map conclusions are withheld."
    ),
    ref_sib_status = paste0(
      "Reference-sibling audit status for the original individual and family; NA when the effective-map ",
      "audit cannot describe the original relationship."
    ),
    parent_record_status = paste0(
      "Registered-parent audit status for the original family; NA when the effective-map audit cannot ",
      "describe the original relationship. It is not proof of parentage or non-parentage."
    ),
    family_check_status = paste0(
      "Registered-family check status for the original family; NA when the effective-map audit cannot ",
      "describe the original relationship."
    ),
    assignment_ready = paste0(
      "Original-map eligibility to carry an assignment label, not genetic confirmation; NA after ",
      "permutation because the effective-map verdict is not attached to original relationships."
    )
  )
}

.pedigree_dictionary_na <- function(column) {
  if (column %in% c("parent1_id", "parent2_id")) {
    return(paste0(
      "NA in the R object and 0 in the parent columns of individual_pedigree.csv. It means no supported ",
      "parent link, not an inferred unobserved parent or proof of a founder."
    ))
  }
  if (column %in% c("parent1_role", "parent2_role")) {
    return("NA exactly when the corresponding parent ID is missing; UNKNOWN is used for an anonymous parent slot.")
  }
  if (column %in% c("source_group_id", "source_hs_group_id")) {
    return("NA when the individual has no source group of this kind; an empty string is not a group identifier.")
  }
  if (column %in% c(
    "ref_sib_status", "parent_record_status", "family_check_status", "assignment_ready"
  )) {
    return(paste0(
      "NA when no original-map audit conclusion is available, including the original-relationships-only ",
      "view after permutation."
    ))
  }
  NULL
}

.dictionary_rows <- function(result_class, table, columns, descriptions) {
  descriptions <- descriptions[columns]
  missing <- columns[is.na(descriptions)]
  if (length(missing)) {
    stop("missing dictionary description for: ", paste(missing, collapse = ", "), call. = FALSE)
  }
  data.frame(
    result_class = rep(result_class, length(columns)),
    table = rep(table, length(columns)),
    column = columns,
    type = vapply(columns, .dictionary_type, character(1)),
    description = unname(descriptions),
    na_meaning = vapply(columns, .dictionary_na, character(1)),
    stringsAsFactors = FALSE
  )
}

.discovery_descriptions <- function() {
  c(
    individual_id = "Test individual identifier.",
    candidate_id = paste0(
      "Computational candidate key: `VIRTUAL:<sire_id>x<dam_id>` for a pair, ",
      "`DAM:<dam_id>` or `SIRE:<sire_id>` in single-parent discovery; not a ",
      "registered family ID. NA when no supported pair was retained."
    ),
    sire_id = "Candidate sire ID for the leading pair; NA when no pair was retained.",
    dam_id = "Candidate dam ID for the leading pair; NA when no pair was retained.",
    discovery_status = paste0(
      "CANDIDATE when the candidate passes the discovery checks, including candidates flagged for review. ",
      "UNCERTAIN when a required check fails. ",
      "Neither status is an assignment, pedigree registration or independent ",
      "confirmation."
    ),
    clean_new_mating_candidate = paste0(
      "TRUE for a CANDIDATE without a conflict review flag. Only clean candidates contribute support."
    ),
    candidate_reference_class = paste0(
      "Reference class of the candidate pair from the candidate-parent roster; ",
      "NA when no supported pair was retained."
    ),
    cross_vs_unknown_log_bf = paste0(
      "Log Bayes factor of the leading candidate pair against the unsampled ",
      "background; natural-log units (nats), not a probability."
    ),
    pair_gap_log_bf = paste0(
      "Gap between the leading and second candidate pairs; natural-log units ",
      "(nats). It can be `Inf` when only one pair can be scored; this is not ",
      "infinite identity certainty."
    ),
    pair_gap_corrected_log_bf = paste0(
      "Pair gap after the search-size multiplicity correction; natural-log ",
      "units (nats). It can be `Inf` when no second pair exists."
    ),
    relation_gap_log_bf = paste0(
      "Log Bayes-factor gap between the full-sib candidate pair and the ",
      "strongest relationship alternative; natural-log units (nats). In ",
      "single-parent discovery the candidate model is parent-offspring with ",
      "the other parent unsampled."
    ),
    top_alternative_relationship = paste0(
      "Strongest alternative relationship for the leading pair. Single-parent ",
      "discovery reports `<ROLE>_RELATIVE_PO_FS`, ",
      "`<ROLE>_RELATIVE_SECOND_DEGREE` or `<ROLE>_FULL_SIB_OF_OFFSPRING`."
    ),
    conflict_rate = paste0(
      "Mendelian conflict proportion for the leading pair; NA when no ",
      "informative marker supports a proportion. It is not a genotyping error ",
      "rate."
    ),
    conflict_expected = "Expected trio conflict count or upper bound for a parent-offspring duo.",
    conflict_tail_p = "Upper-tail diagnostic for the observed conflict count.",
    conflict_flag = "Whether the conflict tail is below the role-specific review threshold.",
    review_reason = "CONFLICT_EXCESS when the conflict check flags the leading candidate.",
    effective_marker_count = "Number of markers contributing informative evidence to the leading pair.",
    relationship_effective_marker_count = "Number of markers contributing to the relationship contrast.",
    n_candidate_support = paste0(
      "Number of test individuals for which this pair is a clean candidate; ",
      "NA when no pair was retained."
    ),
    cohort_supported = paste0(
      "Whether clean support reaches `min_cohort_support`; NA when no pair ",
      "was retained."
    ),
    reject_reason = paste0(
      "Semicolon-separated evidence tokens. For a CANDIDATE row this can ",
      "contain `new_mating_candidate`, which is not a failure. For an ",
      "UNCERTAIN row it reports failed checks and is not proof that the pair ",
      "is absent or unrelated."
    ),
    search_status = paste0(
      "Candidate-search status for the row; COMPLETE means the full examined ",
      "candidate-pair set was scored."
    )
  )
}

.discovery_topk_descriptions <- function() {
  c(
    individual_id = "Test individual whose candidate list this row belongs to.",
    rank = "Rank of the candidate pair within the individual's top-k list.",
    candidate_id = paste0(
      "Computational candidate-pair key; not a registered family ID."
    ),
    sire_id = "Candidate sire ID.",
    dam_id = "Candidate dam ID.",
    log_bf = paste0(
      "Conditional log Bayes factor of the candidate pair against the ",
      "unsampled background; natural-log units (nats), not a probability."
    ),
    conflict_rate = paste0(
      "Mendelian conflict proportion for the candidate pair; not a genotyping ",
      "error rate."
    ),
    effective_marker_count = "Number of markers contributing informative evidence to the candidate pair.",
    relation_gap_log_bf = paste0(
      "Full-sib versus strongest relationship-alternative gap for the ",
      "candidate pair; natural-log units (nats)."
    ),
    relationship_effective_marker_count = "Number of markers contributing to the relationship contrast.",
    top_alternative_relationship = "Strongest alternative relationship for the candidate pair."
  )
}

.discovery_pair_descriptions <- function() {
  c(
    candidate_id = paste0(
      "Computational candidate key: `VIRTUAL:<sire_id>x<dam_id>` for a pair, ",
      "`DAM:<dam_id>` or `SIRE:<sire_id>` in single-parent discovery; not a ",
      "registered family ID."
    ),
    sire_id = "Candidate sire ID.",
    dam_id = "Candidate dam ID.",
    candidate_reference_class = "Reference class of the candidate pair from the candidate-parent roster.",
    n_candidate_support = "Number of test individuals for which this pair is a clean candidate.",
    cohort_supported = "Whether clean support reaches the minimum cohort support.",
    supporting_individual_ids = paste0(
      "Semicolon-separated test individual IDs with a clean CANDIDATE call ",
      "for this pair; empty when none. This is the flat CSV form of the result ",
      "object's list column."
    )
  )
}

.discovery_run_descriptions <- function() {
  c(
    schema_version = "Output structure version.",
    package_version = "Package version that produced the result.",
    model = paste0(
      "Candidate discovery model identifier: `parent_pair_discovery_x_v1` ",
      "for pairs, `single_parent_discovery_x_v1` for single parents."
    ),
    parent_role = paste0(
      "Searched candidate unit: `pair`, or `dam`/`sire` for single-parent ",
      "discovery, where the other parent is treated as unsampled."
    ),
    n_individuals = "Number of test individuals in the discovery result.",
    n_candidate = paste0(
      "Number of clean CANDIDATE individuals without a conflict review flag; ",
      "not an assignment count or independent confirmation."
    ),
    n_flagged_candidate = paste0(
      "Number of CANDIDATE individuals retained with a conflict review flag."
    ),
    n_uncertain = paste0(
      "Number of individuals with discovery_status UNCERTAIN; not an error ",
      "count or proof that the pair is absent."
    ),
    n_examined = paste0(
      "Number of candidates examined: role-compatible parent pairs, or ",
      "single parents of the searched role."
    ),
    n_pool_sire = "Number of candidate sires in the searched pool; 0 when only dams are searched.",
    n_pool_dam = "Number of candidate dams in the searched pool; 0 when only sires are searched.",
    n_markers = "Number of markers scored.",
    frequency_source = "Source of the population allele frequencies.",
    backend = "Scoring backend used for candidate discovery.",
    n_cores_requested = "Number of compute lanes requested by the caller.",
    n_cores = "Number of compute lanes actually used."
  )
}

.dictionary_type <- function(column) {
  types <- c(
    schema_version = "integer", package_version = "character",
    individual_id = "character", assigned_family = "character",
    status = "character", reject_reason = "character", reason = "character",
    best_mode = "character", top1_family = "character", top1_log_bf = "numeric",
    top1_score = "numeric", top1_record_log_bf = "numeric",
    top1_family_log_prior_odds = "numeric", top1_posterior = "numeric",
    unknown_posterior = "numeric", top2_family = "character",
    top2_log_bf = "numeric", top2_score = "numeric",
    top2_record_log_bf = "numeric", family_gap_log_score = "numeric",
    reliability = "numeric", effective_marker_count = "integer",
    effective_block_count = "integer", parent_evidence_count = "integer",
    ref_sib_evidence_count = "integer", possible_parent_error = "logical",
    possible_ref_sib_mislabel = "logical", reference_family_status = "character",
    candidate_family_set = "character", family_identifiable = "logical",
    joint_family_status = "character", joint_support_n = "integer",
    joint_activated = "logical", relation_gap_log_bf = "numeric",
    top_alternative_relationship = "character", top_alternative_family = "character",
    full_sib_loglik = "numeric", alternative_relationship_loglik = "numeric",
    relationship_effective_marker_count = "integer",
    relation_gate_threshold = "numeric", assigned_node_type = "character",
    relation_gate_scope = "character", shared_parent_annotation = "character",
    resolution_gap_log_bf = "numeric", cross_sire_id = "character",
    cross_dam_id = "character", cross_reference_class = "character",
    cross_vs_unknown_log_bf = "numeric", registered_gap_log_bf = "numeric",
    pair_gap_log_bf = "numeric", pair_gap_corrected_log_bf = "numeric",
    n_candidate_support = "integer", cohort_supported = "logical",
    label_evidence_scope = "character", no_indirect_parentage_evidence = "logical",
    background_model_id = "character", calibration_id = "character",
    route_used = "character", route_fallback = "logical",
    candidate_id = "character", sire_id = "character", dam_id = "character",
    parent1_id = "character", parent2_id = "character",
    parent1_role = "character", parent2_role = "character",
    source_group_id = "character", source_hs_group_id = "character",
    pedigree_source = "character", evidence_status = "character",
    audit_scope = "character", ref_sib_status = "character",
    parent_record_status = "character", family_check_status = "character",
    candidate_reference_class = "character",
    discovery_status = "character", clean_new_mating_candidate = "logical",
    search_status = "character", conflict_rate = "numeric",
    conflict_expected = "numeric", conflict_tail_p = "numeric", conflict_flag = "logical",
    review_reason = "character",
    supporting_individual_ids = "character",
    rank = "integer", family_id = "character", score = "numeric",
    log_bf = "numeric", record_log_bf = "numeric",
    family_log_prior_odds = "numeric", conflict = "numeric",
    x_topk_proven = "logical", model = "character", parent_role = "character",
    n_individuals = "integer", n_assigned = "integer", n_rejected = "integer",
    n_candidate = "integer", n_flagged_candidate = "integer",
    n_uncertain = "integer", n_examined = "integer",
    n_pool_sire = "integer", n_pool_dam = "integer", n_markers = "integer",
    n_scored_families = "integer", frequency_source = "character",
    backend = "character", n_cores_requested = "integer", n_cores = "integer",
    fs_group_id = "character", fs_status = "character", hs_group_id = "character",
    hs_status = "character", n_members = "integer",
    block_margin_bits = "numeric", family_margin_bits = "numeric",
    id1 = "character", id2 = "character", relation_status = "character",
    n_fs_groups = "integer", n_hs_groups = "integer",
    reduction_backend = "character", assignment_ready = "logical",
    external_authorised = "logical", parent_status = "character",
    bundle_status = "character", reference_composition = "character",
    relationship_status = "character", best_relationship = "character",
    pairwise_relationship_warning = "logical",
    relationship_gap_log_bf = "numeric",
    split_posterior = "numeric", suggested_split = "character",
    suggested_outlier = "character", genetic_status = "character",
    label_status = "character", cohort_check_status = "character",
    n_usable_parents = "integer", n_confirmed_ref_sibs = "integer",
    n_flagged_ref_sibs = "integer",
    n_parent_conditioned_misassigned_ref_sibs = "integer",
    isolated_sire = "logical", isolated_dam = "logical",
    downgraded_from = "character", provisional_parents = "logical",
    closest_confusing_family = "character",
    parent_conditioned_ref_sib_target = "character",
    ref_sib_conditioned_parent_target = "character",
    cross_family_component_ambiguity = "logical",
    component_ambiguity_id = "character", component_ambiguity_set = "character",
    component_repair_options = "character", equivalence_id = "character",
    equivalence_set = "character", family_identifiable = "logical",
    validation_source = "character", parent_bundle_posterior = "numeric",
    parent_bundle_gap_log_bf = "numeric", sibling_bundle_posterior = "numeric",
    sibling_bundle_gap_log_bf = "numeric", qualification_tier = "character",
    exclusion_reason = "character", exclusion_basis = "character",
    reference_assignment_ready = "logical", joint_seed_eligible = "logical",
    joint_seed_source = "character", joint_status = "character",
    joint_support_weight = "numeric",
    x_scope = "character", x_scope_rule_version = "character",
    x_search_scanned = "logical", x_search_certified = "logical",
    x_search_top1_proven = "logical", x_search_exact = "logical",
    x_search_incomplete = "logical", x_search_pair_gap_incomplete = "logical",
    x_search_stop_reason = "character", x_search_blocked = "logical",
    x_search_pool_blocked = "logical", x_legal_universe = "integer",
    x_scored_pairs = "integer", x_retained_sire = "integer",
    x_retained_dam = "integer", x_screen_marker_rule = "character",
    x_screen_markers = "integer", x_screen_top = "integer",
    x_screen_slack = "numeric", x_omitted_upper_log_bf = "numeric",
    x_pair_gap_lower_log_bf = "numeric",
    x_pair_gap_corrected_lower_log_bf = "numeric",
    x_pair_gap_status = "character", x_incomplete_reason = "character",
    inferred_family_id = "character", family_sample_size = "integer",
    internal_block_id = "character"
  )
  if (!column %in% names(types)) {
    stop("missing dictionary type for: ", column, call. = FALSE)
  }
  unname(types[[column]])
}

.fp_default_na <- function(column) {
  texts <- c(
    inferred_family_id = paste0(
      "NA only when evidence_status is unresolved; an inferred unit ID is not pedigree confirmation."
    ),
    family_sample_size = "NA exactly when inferred_family_id is NA (unresolved evidence).",
    internal_block_id = "NA for unresolved rows or singleton_unplaced units outside accepted internal blocks."
  )
  if (column %in% names(texts)) return(unname(texts[[column]]))
  "NA when not applicable."
}

.dictionary_na <- function(column) {
  pedigree_na <- .pedigree_dictionary_na(column)
  if (!is.null(pedigree_na)) {
    return(pedigree_na)
  }
  discovery_na <- .discovery_dictionary_na(column)
  if (!is.null(discovery_na)) {
    return(discovery_na)
  }
  if (column %in% c(
    "top1_posterior", "unknown_posterior", "split_posterior",
    "parent_bundle_posterior", "sibling_bundle_posterior"
  )) {
    return(paste0(
      "NA when the prior-dependent posterior is not defined for that ",
      "individual or family; a posterior weight is not a confidence interval ",
      "or an error rate."
    ))
  }
  if (identical(column, "reliability")) {
    return(paste0(
      "NA when the legacy reliability diagnostic is not defined; it does not ",
      "enter assignment and is not a probability, confidence or error rate."
    ))
  }
  if (identical(column, "family_log_prior_odds")) {
    return("NA when no prior odds were supplied; log prior odds are in nats.")
  }
  if (identical(column, "conflict")) {
    return(paste0(
      "NA when no informative marker supports a Mendelian conflict ",
      "proportion; this is not a genotyping error rate."
    ))
  }
  if (identical(column, "top_alternative_family")) {
    return(paste0(
      "NA when no related alternative exists; equality with the candidate ",
      "family can occur for a within-family alternative."
    ))
  }
  if (column %in% c("hs_group_id", "fs_group_id")) {
    return(paste0(
      "Empty when the individual is not a member; empty is non-membership, ",
      "not a group."
    ))
  }
  if (identical(column, "assigned_family")) {
    return(paste0(
      "REJECT is a sentinel, not an NA or a family ID; an empty or NA label ",
      "means no assignment label was recorded."
    ))
  }
  if (identical(column, "reference_composition")) {
    return(paste0(
      "NA when composition was not recorded; parent-only is ambiguous, so ",
      "read this field."
    ))
  }
  if (column %in% c(
    "family_gap_log_score", "top1_log_bf", "top1_score", "top2_log_bf",
    "top2_score", "relation_gap_log_bf", "resolution_gap_log_bf",
    "cross_vs_unknown_log_bf", "registered_gap_log_bf", "pair_gap_log_bf",
    "pair_gap_corrected_log_bf", "score", "log_bf",
    "record_log_bf", "parent_bundle_gap_log_bf",
    "sibling_bundle_gap_log_bf", "full_sib_loglik",
    "alternative_relationship_loglik", "relation_gate_threshold",
    "block_margin_bits", "family_margin_bits", "joint_support_weight"
  )) {
    return("NA when the evidence or candidate is not defined for that individual.")
  }
  if (identical(column, "reject_reason")) {
    return(paste0(
      "Empty when not applicable. For assignment, a non-empty value explains ",
      "a REJECT row. For discovery, CANDIDATE can carry ",
      "`new_mating_candidate` and UNCERTAIN carries failed-check reasons."
    ))
  }
  .fp_default_na(column)
}

.discovery_dictionary_na <- function(column) {
  if (column %in% c("conflict_expected", "conflict_tail_p", "conflict_flag")) {
    return("NA when the marker-specific conflict check was not evaluated.")
  }
  if (identical(column, "review_reason")) {
    return("NA when there is no conflict review flag.")
  }
  if (identical(column, "conflict_rate")) {
    return(paste0(
      "NA when no informative marker supports a Mendelian conflict ",
      "proportion; this is not a genotyping error rate."
    ))
  }
  if (identical(column, "candidate_id")) {
    return(paste0(
      "NA when no supported candidate pair was retained for that individual; ",
      "a candidate ID is not a registered family ID."
    ))
  }
  if (column %in% c("sire_id", "dam_id")) {
    return(paste0(
      "NA when no supported candidate pair was retained for that individual. ",
      "In single-parent discovery the unsearched parent's ID is always NA."
    ))
  }
  if (identical(column, "supporting_individual_ids")) {
    return("Empty when no clean CANDIDATE call supports that candidate pair.")
  }
  NULL
}

.assignment_dictionary_columns <- function() {
  c(
    "individual_id", "assigned_family", "status", "reject_reason", "top1_family",
    "top1_log_bf", "top1_score", "top1_record_log_bf",
    "top1_family_log_prior_odds", "top1_posterior", "unknown_posterior",
    "best_mode", "top2_family", "top2_log_bf", "top2_score",
    "top2_record_log_bf", "family_gap_log_score", "reliability",
    "effective_marker_count", "effective_block_count", "parent_evidence_count",
    "ref_sib_evidence_count", "possible_parent_error",
    "possible_ref_sib_mislabel", "reference_family_status",
    "candidate_family_set", "family_identifiable", "joint_family_status",
    "joint_support_n", "joint_activated", "relation_gap_log_bf",
    "top_alternative_relationship", "top_alternative_family", "full_sib_loglik",
    "alternative_relationship_loglik", "relationship_effective_marker_count",
    "relation_gate_threshold", "assigned_node_type", "relation_gate_scope",
    "shared_parent_annotation", "resolution_gap_log_bf", "cross_sire_id",
    "cross_dam_id", "cross_reference_class", "cross_vs_unknown_log_bf",
    "registered_gap_log_bf", "pair_gap_log_bf", "pair_gap_corrected_log_bf",
    "n_candidate_support", "cohort_supported", "label_evidence_scope",
    "conflict_expected", "conflict_tail_p", "conflict_flag", "review_reason",
    "no_indirect_parentage_evidence", "background_model_id", "calibration_id",
    "route_used", "route_fallback",
    "x_scope", "x_scope_rule_version", "x_search_scanned",
    "x_search_certified", "x_search_top1_proven", "x_search_exact",
    "x_search_incomplete", "x_search_pair_gap_incomplete",
    "x_search_stop_reason", "x_search_blocked", "x_search_pool_blocked",
    "x_legal_universe", "x_scored_pairs", "x_retained_sire", "x_retained_dam",
    "x_screen_marker_rule", "x_screen_markers", "x_screen_top", "x_screen_slack",
    "x_omitted_upper_log_bf", "x_pair_gap_lower_log_bf",
    "x_pair_gap_corrected_lower_log_bf", "x_pair_gap_status",
    "x_incomplete_reason"
  )
}

.assign_dict_text <- function() {
  c(
    individual_id = "Test individual identifier.",
    assigned_family = paste0(
      "Assigned label: a registered family ID, an unregistered candidate ",
      "cross label (`VIRTUAL:<sire_id>x<dam_id>`), a latent-parent node label ",
      "(`LATENT:<family_id>`), or the sentinel `REJECT`. `REJECT` is not a ",
      "family ID. Read together with `assigned_node_type`. `VIRTUAL:` and ",
      "`LATENT:` labels are computational candidate labels, not registered ",
      "records."
    ),
    status = paste0(
      "Assignment outcome: ASSIGNED when one family passes every applicable ",
      "rule, REJECT when none does. REJECT means evidence insufficient to ",
      "assign; UNKNOWN controls and evidence-insufficient records are ",
      "included. It is not an error rate, an exclusion count or proof of ",
      "unrelatedness."
    ),
    reject_reason = paste0(
      "Semicolon-separated reasons for non-assignment; empty when ASSIGNED. ",
      "single_parent_without_offspring_evidence means the leading family has ",
      "one genotyped parent and zero effective reference siblings (including ",
      "all-missing, zero-weight, or check-excluded reference siblings), so it ",
      "may be scored without a label. Supply the missing parent or at least one ",
      "effective reference sibling. shared_parent_unresolved means ",
      "mating_system allows reuse of the leading single-parent candidate's ",
      "known parent and resolution_gap_log_bf could not separate that family ",
      "from an alternative sharing that parent. This does not confirm parentage."
    ),
    conflict_expected = "Expected conflict count for the reported trio or an upper bound for a duo.",
    conflict_tail_p = "Upper-tail diagnostic for the observed conflict count.",
    conflict_flag = "Whether the conflict count exceeds the marker-specific review threshold.",
    review_reason = "CONFLICT_EXCESS when the assigned family or leading candidate is flagged for review.",
    top1_family = "Leading candidate family.",
    top1_log_bf = paste0(
      "Conditional log Bayes factor of the leading family against the ",
      "unsampled-family background, without sampling priors; natural-log ",
      "units (nats), not a probability."
    ),
    top1_score = paste0(
      "Ranking score of the leading family: conditional evidence plus its ",
      "log prior odds when family priors are supplied; natural-log units ",
      "(nats), not a probability or confidence."
    ),
    top1_record_log_bf = paste0(
      "Family-record log Bayes factor of the leading family, a reference-check ",
      "diagnostic in natural-log units (nats)."
    ),
    top1_family_log_prior_odds = paste0(
      "Log prior odds of the leading family used in the ranking score; ",
      "natural-log units (nats)."
    ),
    top1_posterior = paste0(
      "Posterior weight of the leading family under the supplied or default ",
      "family priors; NA when not defined. A posterior weight is not a ",
      "confidence interval or an error rate."
    ),
    unknown_posterior = paste0(
      "Posterior weight of the unsampled-family hypothesis; NA when not ",
      "defined. A posterior weight is not a confidence interval or an error rate."
    ),
    best_mode = paste0(
      "Parental evidence mode used for the leading family. `parent-only` is ",
      "ambiguous: read `reference_composition`. P = genotyped parent; ",
      "O = genotyped offspring reference sibling. 2P+0O = both parents typed, ",
      "no offspring reference sibling; 1P+0O = one parent typed, no offspring ",
      "reference sibling. 1P+0O can be scored but is never assignment-ready ",
      "because its full-sib and half-sib models are the same by construction. ",
      "Tokens are unchanged."
    ),
    top2_family = "Second candidate family after the leading family.",
    top2_log_bf = "Conditional log Bayes factor of the second candidate; natural-log units (nats).",
    top2_score = "Ranking score of the second candidate; natural-log units (nats).",
    top2_record_log_bf = "Family-record log Bayes factor of the second candidate; natural-log units (nats).",
    family_gap_log_score = paste0(
      "Difference between the leading and second ranking scores; a separation ",
      "score in natural-log units (nats), not a probability or confidence level."
    ),
    reliability = paste0(
      "Legacy reliability diagnostic; it does not enter the assignment ",
      "decision and is not a probability, confidence or error rate. NA when ",
      "the diagnostic is not defined."
    ),
    effective_marker_count = "Number of markers contributing informative family evidence for the individual.",
    effective_block_count = paste0(
      "Number of marker blocks contributing informative family evidence; ",
      "NA when no block map was supplied."
    ),
    parent_evidence_count = "Number of usable parent records for the leading family.",
    ref_sib_evidence_count = "Number of reference siblings used for the leading family.",
    possible_parent_error = "Diagnostic flag for a parent record that may be inconsistent with the offspring evidence.",
    possible_ref_sib_mislabel = "Diagnostic flag for a reference sibling that may carry the wrong family label.",
    reference_family_status = paste0(
      "Reference-check status of the leading family. NOT_CHECKED means the ",
      "family was not examined under this run's strategy, not that the check ",
      "failed."
    ),
    candidate_family_set = "Candidate family set that contains the leading family.",
    family_identifiable = "Whether the registered family label is identifiable from the available reference evidence.",
    joint_family_status = "Status recorded by the joint diagnostic; NOT_RUN in this release.",
    joint_support_n = "Number of individuals supporting the joint diagnostic; zero when not run.",
    joint_activated = "Whether the joint diagnostic changed the decision; FALSE in this release.",
    relation_gap_log_bf = paste0(
      "Log Bayes-factor gap between the leading family and the strongest ",
      "related alternative; natural-log units (nats)."
    ),
    top_alternative_relationship = paste0(
      "Relationship type of the strongest alternative: PHS, MHS, U, FS or ",
      "a one-parent alternative."
    ),
    top_alternative_family = paste0(
      "Family ID of the strongest alternative. It may equal the candidate or ",
      "leading family when the strongest alternative is a within-family ",
      "PHS/MHS/FS contrast; equality does not imply a second family."
    ),
    full_sib_loglik = paste0(
      "Full-sib log likelihood of the leading family under the predictive ",
      "model; natural-log units (nats), not a probability."
    ),
    alternative_relationship_loglik = paste0(
      "Log likelihood of the strongest alternative relationship; ",
      "natural-log units (nats)."
    ),
    relationship_effective_marker_count = "Number of markers contributing to the relationship contrast.",
    relation_gate_threshold = paste0(
      "Threshold applied to the relationship gap for the leading family; ",
      "natural-log units (nats)."
    ),
    assigned_node_type = paste0(
      "Node type for `assigned_family`: `registered_cross` (registered family), ",
      "`new_mating_candidate` (`VIRTUAL:` candidate cross), or `latent_parent` ",
      "(`LATENT:` node). Read together with `assigned_family`. Only ",
      "`registered_cross` denotes a registered family; `REJECT` is not a node ",
      "or family."
    ),
    relation_gate_scope = paste0(
      "Scope of the primary relationship contrast: STANDARD for two-parent and ",
      "zero-parent candidates, or SINGLE_PARENT_DEGENERATE_EXEMPT for ",
      "single-parent candidates. The primary contrast omits the family's ",
      "own same-side half-sib model under both settings. The predictions ",
      "coincide with zero effective reference siblings. With effective ",
      "siblings and reuse enabled, eligible candidates are also checked ",
      "using resolution_gap_log_bf."
    ),
    shared_parent_annotation = paste0(
      "Annotation of a shared-parent relationship when the assigned family ",
      "shares a parent with another candidate."
    ),
    resolution_gap_log_bf = paste0(
      "Log Bayes-factor gap comparing a single-parent candidate against ",
      "same-parent alternatives (including its own HWE-mate half-sib model) ",
      "when mating_system enables reuse of that parent role, in natural-log ",
      "units (nats)."
    ),
    cross_sire_id = "Candidate sire ID for a candidate-cross assignment.",
    cross_dam_id = "Candidate dam ID for a candidate-cross assignment.",
    cross_reference_class = "Reference class of the candidate cross.",
    cross_vs_unknown_log_bf = paste0(
      "Log Bayes factor of the candidate cross against the unsampled-family ",
      "background; natural-log units (nats)."
    ),
    registered_gap_log_bf = "Gap between the candidate cross and the best registered family; natural-log units (nats).",
    pair_gap_log_bf = "Gap between the candidate pair and its best alternative pair; natural-log units (nats).",
    pair_gap_corrected_log_bf = "Pair gap after the multiplicity correction; natural-log units (nats).",
    n_candidate_support = "Number of reference individuals supporting the candidate cross.",
    cohort_supported = "Whether cohort-level evidence supports the candidate cross.",
    label_evidence_scope = "Evidence scope of the assigned family label.",
    no_indirect_parentage_evidence = "Flag recording that no indirect parentage evidence was available.",
    background_model_id = "Identifier of the background-frequency model.",
    calibration_id = "Identifier of a frozen calibration, or NA when none was supplied.",
    route_used = "Decision route used for the result; STATIC in this release.",
    route_fallback = "Whether a fallback route was used.",
    x_scope = paste0(
      "Scope of the candidate-parent scan: `full` scores every legal pair; ",
      "`screened` scores a ranked subset and records its coverage."
    ),
    x_scope_rule_version = "Version tag of the screened X-scan coverage rule.",
    x_search_scanned = "Whether the individual entered the screened candidate-parent scan.",
    x_search_certified = "Whether the screen's coverage proof certifies the candidate ranking for this individual.",
    x_search_top1_proven = "Whether the scan proves the top candidate-parent rank.",
    x_search_exact = "Whether every legal candidate pair was scored.",
    x_search_incomplete = paste0(
      "Whether the legal candidate-pair universe was not covered; a partial ",
      "ranking cannot support a binding."
    ),
    x_search_pair_gap_incomplete = paste0(
      "Whether the pair-gap comparison rests on an incomplete scan; FALSE ",
      "when the scan is complete."
    ),
    x_search_stop_reason = "Why the screened scan stopped: exact, budget_exhausted, blocked or not_computed.",
    x_search_blocked = "Whether a search gate blocked scoring for this individual.",
    x_search_pool_blocked = "Whether the candidate pool itself was blocked before scoring.",
    x_legal_universe = "Number of legal candidate parent pairs for this individual (C0).",
    x_scored_pairs = "Number of candidate pairs actually scored.",
    x_retained_sire = "Number of sire candidates retained by the screen.",
    x_retained_dam = "Number of dam candidates retained by the screen.",
    x_screen_marker_rule = "Marker rule used by the screen; complete_marker_set when every marker contributes.",
    x_screen_markers = "Number of markers used by the screen.",
    x_screen_top = "Per-side candidate count kept by the screen before expansion.",
    x_screen_slack = "Slack added to the screen's ranking envelope.",
    x_omitted_upper_log_bf = paste0(
      "Upper bound on the log Bayes factor omitted by the unscored pairs; ",
      "natural-log units (nats)."
    ),
    x_pair_gap_lower_log_bf = paste0(
      "Lower bound on the pair-gap log score under the omitted candidates; ",
      "natural-log units (nats)."
    ),
    x_pair_gap_corrected_lower_log_bf = paste0(
      "Multiplicity-corrected lower bound on the pair-gap log score; ",
      "natural-log units (nats)."
    ),
    x_pair_gap_status = "Proof status of the pair-gap comparison: exact, bounds, no_legal_universe or not_computed.",
    x_incomplete_reason = "Reason the candidate-parent scan is incomplete, when recorded by the discovery path."
  )
}

.topk_dictionary_columns <- function() {
  c(
    "individual_id", "rank", "family_id", "score", "log_bf", "record_log_bf",
    "family_log_prior_odds", "conflict", "effective_marker_count",
    "effective_block_count", "reference_family_status", "candidate_family_set",
    "joint_family_status", "joint_support_n", "joint_activated", "best_mode",
    "relation_gap_log_bf", "relationship_effective_marker_count",
    "top_alternative_relationship", "top_alternative_family", "x_topk_proven",
    "x_search_incomplete"
  )
}

.topk_dictionary_descriptions <- function() {
  c(
    individual_id = "Test individual whose candidate list this row belongs to.",
    rank = "Rank of the candidate within the individual's top-k list.",
    family_id = "Candidate family ID.",
    score = "Ranking score of the candidate; natural-log units (nats).",
    log_bf = paste0(
      "Conditional log Bayes factor of the candidate against the ",
      "unsampled-family background; natural-log units (nats)."
    ),
    record_log_bf = "Family-record log Bayes factor of the candidate; natural-log units (nats).",
    family_log_prior_odds = "Log prior odds used in the candidate ranking score; natural-log units (nats).",
    conflict = paste0(
      "Mendelian conflict proportion over informative markers between the ",
      "individual and the candidate family; not a genotyping error rate or ",
      "probability."
    ),
    effective_marker_count = "Informative markers for the candidate comparison.",
    effective_block_count = "Informative marker blocks for the candidate; NA when no block map was supplied.",
    reference_family_status = "Reference-check status of the candidate family.",
    candidate_family_set = "Candidate family set containing the candidate.",
    joint_family_status = "Status recorded by the joint diagnostic; NOT_RUN in this release.",
    joint_support_n = "Joint diagnostic support count; zero when not run.",
    joint_activated = "Whether the joint diagnostic changed the decision; FALSE in this release.",
    best_mode = paste0(
      "Parental evidence mode for the candidate. `parent-only` is ambiguous; ",
      "read `reference_composition` in the reference-family table."
    ),
    relation_gap_log_bf = "Relationship gap for the candidate.",
    relationship_effective_marker_count = "Markers contributing to the relationship contrast.",
    top_alternative_relationship = "Strongest alternative relationship for the candidate.",
    top_alternative_family = paste0(
      "Family ID of the strongest alternative for the candidate; it may equal ",
      "the candidate family for a within-family PHS/MHS/FS alternative."
    ),
    x_topk_proven = "Whether the candidate-cross top-k entry was proven by the scoped scan.",
    x_search_incomplete = paste0(
      "Whether this candidate list comes from an incomplete screened scan; ",
      "TRUE marks a partial ranking."
    )
  )
}

.reference_dictionary_columns <- function() {
  c(
    "family_id", "status", "assignment_ready", "external_authorised",
    "parent_status", "bundle_status", "reference_composition",
    "relationship_status", "best_relationship", "pairwise_relationship_warning",
    "relationship_gap_log_bf", "split_posterior", "suggested_split",
    "suggested_outlier", "genetic_status", "label_status", "label_evidence_scope",
    "cohort_check_status", "n_usable_parents", "n_confirmed_ref_sibs",
    "n_flagged_ref_sibs", "n_parent_conditioned_misassigned_ref_sibs",
    "isolated_sire", "isolated_dam", "downgraded_from", "provisional_parents",
    "closest_confusing_family", "parent_conditioned_ref_sib_target",
    "ref_sib_conditioned_parent_target", "cross_family_component_ambiguity",
    "component_ambiguity_id", "component_ambiguity_set",
    "component_repair_options", "equivalence_id", "equivalence_set",
    "family_identifiable", "validation_source", "parent_bundle_posterior",
    "parent_bundle_gap_log_bf", "sibling_bundle_posterior",
    "sibling_bundle_gap_log_bf", "qualification_tier", "exclusion_reason",
    "exclusion_basis", "reference_assignment_ready", "joint_seed_eligible",
    "joint_seed_source", "joint_status", "joint_support_n",
    "joint_support_weight", "joint_activated"
  )
}

.ref_dict_text <- function() {
  c(
    family_id = "Registered family ID.",
    status = paste0(
      "Overall reference-check status. NOT_CHECKED means the family was not ",
      "examined under this run's strategy, not that the check failed."
    ),
    assignment_ready = paste0(
      "Structural eligibility to carry an assigned family label after the ",
      "reference check; not genetic validation and not a probability. A ",
      "1P+0O family is never structurally assignment-ready."
    ),
    external_authorised = paste0(
      "Caller-selected external trust for a parent record under ",
      "allow_unverified_parents = TRUE; not approval by an external authority ",
      "and not genetic validation."
    ),
    parent_status = "Parent-record status; NOT_CHECKED means not examined in this run, not a failed check.",
    bundle_status = "Reference-bundle status.",
    reference_composition = paste0(
      "Reference composition. P = genotyped parent; O = genotyped offspring ",
      "reference sibling. 2P+0O = both parents typed, no offspring reference ",
      "sibling; 1P+0O = one parent typed, no offspring reference sibling; ",
      "0P+kO = no typed parent and k offspring reference siblings. 1P+0O is ",
      "never assignment-ready. parent-only is ambiguous; read this column."
    ),
    relationship_status = "Relationship-check status.",
    best_relationship = "Best supported relationship among reference records.",
    pairwise_relationship_warning = "Whether a pairwise relationship warning was raised.",
    relationship_gap_log_bf = "Log Bayes-factor gap for the reference relationship; natural-log units (nats).",
    split_posterior = paste0(
      "Posterior weight of a suggested reference split; not a confidence ",
      "interval or an error rate."
    ),
    suggested_split = "Suggested split of inconsistent reference records.",
    suggested_outlier = "Suggested outlying reference record.",
    genetic_status = "Genetic consistency status of the family records.",
    label_status = "Status of the registered family label.",
    label_evidence_scope = "Evidence scope of the registered label.",
    cohort_check_status = "Cohort-level reference-check status.",
    n_usable_parents = "Number of usable parents.",
    n_confirmed_ref_sibs = "Number of reference siblings confirmed by the reference check; not pedigree confirmation.",
    n_flagged_ref_sibs = "Number of flagged reference siblings.",
    n_parent_conditioned_misassigned_ref_sibs = paste0(
      "Number of reference siblings misassigned after conditioning on ",
      "parent records."
    ),
    isolated_sire = "Whether the sire is isolated from the reference bundle.",
    isolated_dam = "Whether the dam is isolated from the reference bundle.",
    downgraded_from = "Previous status before a downgrade.",
    provisional_parents = "Whether provisional parents were used.",
    closest_confusing_family = "Closest family that could be confused with this one.",
    parent_conditioned_ref_sib_target = "Reference-sibling target after conditioning on parent records.",
    ref_sib_conditioned_parent_target = "Parent target after conditioning on reference siblings.",
    cross_family_component_ambiguity = "Whether a cross-family component ambiguity was found.",
    component_ambiguity_id = "Identifier of the component ambiguity.",
    component_ambiguity_set = "Set of families in the component ambiguity.",
    component_repair_options = "Available repair options for the component ambiguity.",
    equivalence_id = "Identifier of the family equivalence class.",
    equivalence_set = "Families in the equivalence class.",
    family_identifiable = "Whether the family label is identifiable.",
    validation_source = "Source of the validation decision.",
    parent_bundle_posterior = "Posterior weight of the parent bundle; not a confidence interval or an error rate.",
    parent_bundle_gap_log_bf = "Log Bayes-factor gap for the parent bundle; natural-log units (nats).",
    sibling_bundle_posterior = "Posterior weight of the sibling bundle; not a confidence interval or an error rate.",
    sibling_bundle_gap_log_bf = "Log Bayes-factor gap for the sibling bundle; natural-log units (nats).",
    qualification_tier = paste0(
      "Qualification tier of the family: FORMAL, RESEARCH_CANDIDATE, ",
      "PARENT_OFFSPRING_EVIDENCE or EXCLUDED. EXCLUDED is a qualification ",
      "tier for this run, not proof of non-parentage."
    ),
    exclusion_reason = "Reason the family was placed in the EXCLUDED qualification tier; not proof of non-parentage.",
    exclusion_basis = "Evidence basis for the EXCLUDED qualification tier; not proof of non-parentage.",
    reference_assignment_ready = paste0(
      "Whether the frozen reference is structurally ready for assignment; ",
      "not genetic validation."
    ),
    joint_seed_eligible = "Whether the family is eligible as a joint-refinement seed.",
    joint_seed_source = "Source of the joint seed.",
    joint_status = "Joint-refinement status; NOT_RUN in this release.",
    joint_support_n = "Joint diagnostic support count.",
    joint_support_weight = "Joint diagnostic support weight.",
    joint_activated = "Whether the joint diagnostic was activated; FALSE in this release."
  )
}

.run_summary_descriptions <- function() {
  c(
    schema_version = "Output structure version.",
    package_version = "Package version that produced the result.",
    model = "Assignment model identifier.",
    n_individuals = "Number of individuals in the result.",
    n_assigned = "Number of individuals assigned to a family label.",
    n_rejected = paste0(
      "Number of test individuals not assigned (status REJECT); includes ",
      "UNKNOWN controls and records whose evidence did not meet the ",
      "assignment criteria. This is not an error rate, an exclusion count or ",
      "proof of unrelatedness."
    ),
    n_scored_families = paste0(
      "Number of candidate family columns in score_matrix; includes ",
      "registered families, VIRTUAL: candidate crosses and LATENT: nodes. ",
      "It is not a registered-family count."
    ),
    frequency_source = "Source of the population allele frequencies.",
    backend = "Scoring backend used for the assignment.",
    n_cores_requested = "Number of compute lanes requested by the caller.",
    n_cores = "Number of compute lanes actually used.",
    n_fs_groups = "Number of model-accepted full-sib groups; not a count of pedigree-confirmed families.",
    n_hs_groups = "Number of block-inferred shared-parent groups.",
    reduction_backend = "Reduction backend used for the reconstruction."
  )
}
