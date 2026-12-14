# ============================================================================
# Static scoring-reference preparation and empty-reference contracts
# ============================================================================

.prepare_scoring_refs <- function(genotype, parent_entries,
                                       ref_sib_table, references,
                                       reference_policy,
                                       allow_provisional_families,
                                       allow_empty = FALSE,
                                       research_candidates = c("include", "exclude")) {
  family_table <- references$families
  reference_ready <- .reference_authorised(family_table)
  family_table$reference_assignment_ready <- reference_ready
  family_table$joint_seed_eligible <- reference_ready
  family_table$joint_seed_source <- ifelse(
    reference_ready,
    "frozen_reference",
    "none"
  )
  family_table$joint_status <- "NOT_RUN"
  scoring_parents <- references$parents
  research <- .research_candidates(family_table, scoring_parents,
                                        research_candidates)
  layer_added <- .layer_added_mask(family_table, scoring_parents)
  layer_drop <- rep(FALSE, nrow(family_table))
  if (identical(research_candidates, "exclude")) {
    layer_drop <- layer_added
    family_table$joint_seed_eligible[layer_drop] <- FALSE
    scoring_parents <- .drop_parent_records(
      scoring_parents,
      family_table$family_id[layer_drop]
    )
  }

  if (reference_policy == "none" || !allow_provisional_families) {
    return(.frozen_scoring_refs(
      references, family_table, scoring_parents, allow_empty,
      drop_ids = family_table$family_id[layer_drop],
      genotype = genotype
    ))
  }

  ref_check <- references$ref_check
  weak_family <- family_table$status == "INSUFFICIENT_INFORMATION"
  raw_ref_sibs <- .raw_ref_sib_object(ref_sib_table, genotype)
  ref_sib_status <- stats::setNames(ref_check$ref_sibs$status, ref_check$ref_sibs$individual_id)
  safe_ref_sib <- raw_ref_sibs$individual_id %in% names(ref_sib_status) &
    ref_sib_status[raw_ref_sibs$individual_id] %in%
      c("CONFIRMED", "AMBIGUOUS", "INSUFFICIENT_INFORMATION") &
    .effective_ref_sib_mask(raw_ref_sibs, genotype) # nolint: object_usage_linter. # Cross-file helper.
  safe_ref_sib_n <- tabulate(
    match(raw_ref_sibs$family_id[safe_ref_sib], family_table$family_id),
    nbins = nrow(family_table)
  )
  known_parent_n <- vapply(
    family_table$family_id,
    function(family_id) .known_parent_count(references$parents[[family_id]]),
    integer(1)
  )
  # Design section 6.3: 0P+1O/2O stays REGISTERED_ONLY; only 0P+kO with
  # k >= 3 safe reference siblings may enter provisional scoring.
  min_safe_ref_sib <- ifelse(known_parent_n > 0L, 1L, 3L)
  weak_ref_sib <- weak_family & safe_ref_sib_n >= min_safe_ref_sib
  provisional <- weak_ref_sib & !layer_drop
  added_candidate <- research & !family_table$reference_assignment_ready
  family_table$joint_seed_eligible[research] <- TRUE
  family_table$joint_seed_source[added_candidate] <- "research_candidate"
  family_table$joint_seed_eligible[provisional] <- TRUE
  family_table$joint_seed_source[provisional] <- "provisional_ref_sib"

  seed_ids <- family_table$family_id[family_table$joint_seed_eligible]
  if (length(seed_ids) == 0L) {
    return(.no_scoring_refs(references, family_table, allow_empty))
  }

  prepared_parents <- .complete_parent_entries(references$parents, seed_ids)
  safe_sib_carrier <- provisional |
    (family_table$reference_assignment_ready &
      family_table$status == "PASS_UNVERIFIED" &
      safe_ref_sib_n >= min_safe_ref_sib)
  scoring_ref_sibs <- .provisional_ref_sibs(
    genotype = genotype,
    raw_ref_sibs = raw_ref_sibs,
    frozen_ref_sibs = references$ref_sibs,
    ref_check = ref_check,
    provisional_family_ids = family_table$family_id[safe_sib_carrier],
    safe_ref_sib = safe_ref_sib,
    seed_ids = seed_ids
  )
  entered_provisional <- family_table$joint_seed_eligible &
    !family_table$reference_assignment_ready
  scoring_1p0o <- .scoring_is_1p0o(
    family_table$family_id,
    scoring_parents,
    scoring_ref_sibs,
    genotype = genotype
  )
  non_binding <- .non_binding_families(family_table) | scoring_1p0o
  bindable <- family_table$joint_seed_eligible & !non_binding
  family_table$assignment_ready <- FALSE
  family_table$assignment_ready[bindable] <- TRUE
  family_table$joint_status[family_table$reference_assignment_ready] <- "NOT_RUN"
  family_table$joint_status[
    entered_provisional & !non_binding
  ] <- "STATIC_PROVISIONAL"

  scored <- match(seed_ids, family_table$family_id)
  list(
    ref_check = ref_check,
    parents = prepared_parents,
    ref_sibs = scoring_ref_sibs,
    families = .scoring_family_table(
      family_table[scored, , drop = FALSE],
      parents = scoring_parents,
      scoring_1p0o = scoring_1p0o[scored]
    ),
    background = references$background,
    error_rate = references$error_rate,
    ref_sib_contamination = references$ref_sib_contamination
  )
}

.scoring_is_1p0o <- function(family_ids, scoring_parents,
                             scoring_ref_sibs,
                             genotype = NULL) {
  parent_n <- .scoring_parent_counts(scoring_parents, family_ids)
  eff_ref <- .effective_ref_sib_mask(scoring_ref_sibs, genotype) # nolint: object_usage_linter. # Cross-file helper.
  ref_n <- if (length(eff_ref) > 0L) {
    tabulate(
      match(scoring_ref_sibs$family_id[eff_ref], family_ids),
      nbins = length(family_ids)
    )
  } else {
    integer(length(family_ids))
  }
  parent_n == 1L & ref_n == 0L
}

.scoring_family_table <- function(family_table, parents, scoring_1p0o = NULL) {
  scoring_parent_n <- .scoring_parent_counts(
    parents,
    family_table$family_id
  )
  research <- .research_candidate_mask(
    family_table,
    scoring_parent_n = scoring_parent_n,
    candidates = TRUE
  )
  qualification <- .qualification(
    family_table,
    formal = family_table$assignment_ready,
    research = research,
    scoring_parent_n = scoring_parent_n
  )
  if (!is.null(scoring_1p0o) && any(scoring_1p0o)) {
    qualification$tier[scoring_1p0o] <- "PARENT_OFFSPRING_EVIDENCE"
    qualification$reason[scoring_1p0o] <- ""
    qualification$basis[scoring_1p0o] <- ""
  }
  family_table$qualification_tier <- qualification$tier
  family_table$exclusion_reason <- qualification$reason
  family_table$exclusion_basis <- qualification$basis
  family_table
}

.scoring_parent_counts <- function(parents, family_ids) {
  vapply(
    family_ids,
    function(family_id) .known_parent_count(parents[[family_id]]),
    integer(1)
  )
}

.research_candidates <- function(family_table, scoring_parents,
                                      research_candidates = c("include", "exclude")) {
  research_candidates <- match.arg(research_candidates)
  if (identical(research_candidates, "exclude")) {
    return(rep(FALSE, nrow(family_table)))
  }
  .zero_ref_sib_candidates(family_table, scoring_parents)
}

.layer_added_mask <- function(family_table, scoring_parents) {
  reference_ready <- .reference_authorised(family_table)
  family_table$reference_assignment_ready <- reference_ready
  .research_candidates(family_table, scoring_parents, "include") &
    !reference_ready
}

.zero_ref_sib_candidates <- function(family_table, scoring_parents) {
  .research_candidate_mask(
    family_table,
    scoring_parent_n = .scoring_parent_counts(
      scoring_parents,
      family_table$family_id
    ),
    candidates = TRUE
  )
}

.drop_parent_records <- function(parents, drop_ids) {
  if (length(drop_ids) == 0L) {
    return(parents)
  }
  if (is.data.frame(parents)) {
    if (!"family_id" %in% names(parents)) {
      return(parents)
    }
    return(parents[!parents$family_id %in% drop_ids, , drop = FALSE])
  }
  if (is.null(names(parents))) {
    return(parents)
  }
  parents[setdiff(names(parents), drop_ids)]
}

.frozen_scoring_refs <- function(references, family_table,
                                 scoring_parents, allow_empty,
                                 drop_ids = character(0),
                                 genotype = NULL) {
  selected <- family_table$joint_seed_eligible
  if (!any(selected)) {
    return(.no_scoring_refs(references, family_table, allow_empty))
  }
  scoring_1p0o <- .scoring_is_1p0o(
    family_table$family_id,
    scoring_parents,
    references$ref_sibs,
    genotype = genotype
  )
  bindable <- selected & !.non_binding_families(family_table) & !scoring_1p0o
  family_table$assignment_ready <- FALSE
  family_table$assignment_ready[bindable] <- TRUE
  family_table$joint_status[selected] <- "NOT_RUN"
  list(
    ref_check = references$ref_check,
    parents = .drop_parent_records(references$parents, drop_ids),
    ref_sibs = references$ref_sibs,
    families = .scoring_family_table(
      family_table[selected, , drop = FALSE],
      parents = scoring_parents,
      scoring_1p0o = scoring_1p0o[selected]
    ),
    background = references$background,
    error_rate = references$error_rate,
    ref_sib_contamination = references$ref_sib_contamination
  )
}

.no_scoring_refs <- function(references, family_table, allow_empty) {
  if (allow_empty) {
    return(.empty_scoring_refs(references, family_table))
  }
  cli::cli_abort("No candidate family passed checked or safe provisional screening.")
}

.raw_ref_sib_object <- function(ref_sib_table, genotype) {
  if (nrow(ref_sib_table) > 0L) {
    return(.prepare_ref_sibs(ref_sib_table, genotype))
  }
  .empty_ref_sib_object(genotype)
}

.empty_scoring_refs <- function(references, family_table) {
  list(
    ref_check = references$ref_check,
    parents = NULL,
    ref_sibs = NULL,
    families = family_table[FALSE, , drop = FALSE],
    background = references$background,
    error_rate = references$error_rate,
    ref_sib_contamination = references$ref_sib_contamination
  )
}

# Zero scoring families are an information condition, not an input error. The
# N x 0 object keeps the ordinary result assembly contract unchanged.
.empty_predictive_scores <- function(genotype, test_ids, population_af,
                                          error_rate,
                                          ref_sib_contamination = 0.01) {
  n_test <- length(test_ids)
  n_marker <- ncol(genotype)
  marker_ids <- colnames(genotype)
  no_family <- character(0)
  sample_columns <- list(test_ids, no_family)
  numeric_matrix <- matrix(
    0,
    nrow = n_test,
    ncol = 0L,
    dimnames = sample_columns
  )
  integer_matrix <- matrix(
    0L,
    nrow = n_test,
    ncol = 0L,
    dimnames = sample_columns
  )
  informative <- matrix(
    FALSE,
    nrow = 0L,
    ncol = n_marker,
    dimnames = list(no_family, marker_ids)
  )
  conflict_probability <- matrix(
    0,
    nrow = 0L,
    ncol = n_marker,
    dimnames = list(no_family, marker_ids)
  )
  background_obs <- matrix(
    NA_real_,
    nrow = n_marker,
    ncol = 3L,
    dimnames = list(marker_ids, c("0", "1", "2"))
  )
  for (marker in seq_len(n_marker)) {
    background_obs[marker, ] <- as.numeric(
      .hwe_probs(population_af[[marker]]) %*%
        .genotype_emission(error_rate[[marker]])
    )
  }
  background_loglik <- stats::setNames(rep(NA_real_, n_test), test_ids)
  for (individual in seq_len(n_test)) {
    observed <- genotype[test_ids[[individual]], ]
    observed_markers <- which(!is.na(observed))
    if (length(observed_markers) == 0L) {
      next
    }
    background_loglik[[individual]] <- sum(log(background_obs[
      cbind(observed_markers, observed[observed_markers] + 1L)
    ]))
  }
  alternative <- .relationship_alternative(
    full_sib_loglik = numeric_matrix,
    paternal_half_sib_loglik = numeric_matrix,
    maternal_half_sib_loglik = numeric_matrix,
    unknown_loglik = background_loglik
  )
  mode_table <- structure(
    data.frame(
      family_id = no_family,
      has_sire = logical(0),
      has_dam = logical(0),
      n_known_parents = integer(0),
      n_ref_sibs = integer(0),
      mode = character(0),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_mode_table", "data.frame")
  )
  list(
    log_bf_matrix = numeric_matrix,
    predictive_loglik_matrix = numeric_matrix,
    paternal_half_sib_loglik_matrix = numeric_matrix,
    maternal_half_sib_loglik_matrix = numeric_matrix,
    relation_gap_matrix = alternative$relation_gap,
    relationship_alternative_loglik = alternative$alternative_loglik,
    top_alternative_relationship = alternative$relationship,
    top_alternative_family = alternative$family_id,
    background_loglik = background_loglik,
    effective_marker_count = integer_matrix,
    relationship_effective_marker_count = integer_matrix,
    informative_marker = informative,
    relationship_informative_marker = informative,
    conflict_probability = conflict_probability,
    mode_table = mode_table,
    parent_support = stats::setNames(integer(0), no_family),
    ref_sib_support = stats::setNames(integer(0), no_family),
    record_log_bf = stats::setNames(numeric(0), no_family),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    background_metadata = list(
      frequency_source = "empty_reference",
      sample_ids = character(0),
      marker_ids = marker_ids
    ),
    backend_used = "empty_reference"
  )
}

.empty_ref_placeholders <- c(
  "no_supported_evidence;",
  "reference_family_not_ready;"
)

# Normalise the empty-reference contract after X/L, SPC, and CSO. Rows that
# those stages assigned keep their decision columns untouched.
.apply_empty_ref_contract <- function(result,
                                           eligible_family_count = 0L,
                                           empty_scoring_set = TRUE) {
  assignment <- result$assignment
  unbound <- !(assignment$status %in% "ASSIGNED")
  unbound[is.na(unbound)] <- TRUE
  reason <- as.character(assignment$reject_reason)
  reason[is.na(reason)] <- ""
  if (empty_scoring_set) {
    for (placeholder in .empty_ref_placeholders) {
      reason <- gsub(placeholder, "", reason, fixed = TRUE)
    }
  }
  reason <- paste0("no_eligible_reference;", reason)
  assignment$reject_reason[unbound] <- reason[unbound]
  assignment$assigned_family[unbound] <- "REJECT"
  assignment$status[unbound] <- "REJECT"
  result$assignment <- assignment
  result$params$no_eligible_reference <- TRUE
  result$params$eligible_family_count <- eligible_family_count
  result
}

.zero_family_diagnostics <- function(test_ids) {
  data.frame(
    individual_id = test_ids,
    top1_family = rep(NA_character_, length(test_ids)),
    top1_score = rep(NA_real_, length(test_ids)),
    top2_family = rep(NA_character_, length(test_ids)),
    top2_score = rep(NA_real_, length(test_ids)),
    score_gap = rep(NA_real_, length(test_ids)),
    background_score = rep(NA_real_, length(test_ids)),
    known_vs_unknown_llr = rep(NA_real_, length(test_ids)),
    stringsAsFactors = FALSE
  )
}

.provisional_ref_sibs <- function(genotype, raw_ref_sibs,
                                      frozen_ref_sibs, ref_check,
                                      provisional_family_ids,
                                      safe_ref_sib, seed_ids) {
  frozen_ref_sib_ids <- if (is.null(frozen_ref_sibs)) {
    character(0)
  } else {
    frozen_ref_sibs$individual_id
  }
  weak_ref_sib_rows <- safe_ref_sib &
    !raw_ref_sibs$individual_id %in% frozen_ref_sib_ids &
    raw_ref_sibs$family_id %in% provisional_family_ids
  check_index <- match(raw_ref_sibs$individual_id[weak_ref_sib_rows], ref_check$ref_sibs$individual_id)
  trust <- ref_check$ref_sibs$responsibility[check_index]
  no_loo_family_evidence <- ref_check$ref_sibs$effective_marker_count[check_index] == 0L
  trust[no_loo_family_evidence] <- 1 - ref_check$params$ref_sib_mislabel_prior
  if (any(!is.finite(trust))) {
    cli::cli_abort("Provisional reference siblings require finite ref_check trust weights.")
  }
  raw_ref_sibs$weight[weak_ref_sib_rows] <- raw_ref_sibs$weight[weak_ref_sib_rows] * trust

  joint_ref_sib_ids <- unique(c(frozen_ref_sib_ids, raw_ref_sibs$individual_id[weak_ref_sib_rows]))
  joint_ref_sibs <- .subset_ref_sibs(raw_ref_sibs, joint_ref_sib_ids, genotype)
  if (isTRUE(ref_check$permutation_applied) && length(frozen_ref_sib_ids) > 0L) {
    checked_index <- match(joint_ref_sibs$individual_id, frozen_ref_sib_ids)
    relabelled <- !is.na(checked_index)
    joint_ref_sibs$family_id[relabelled] <-
      frozen_ref_sibs$family_id[checked_index[relabelled]]
  }
  joint_ref_sibs <- joint_ref_sibs[joint_ref_sibs$family_id %in% seed_ids, , drop = FALSE]
  if (nrow(joint_ref_sibs) == 0L) {
    return(.empty_ref_sib_object(genotype))
  }
  attr(joint_ref_sibs, "geno") <- genotype[
    joint_ref_sibs$individual_id,
    colnames(genotype),
    drop = FALSE
  ]
  class(joint_ref_sibs) <- c("sibswift_ref_sibs", "data.frame")
  joint_ref_sibs
}

.subset_ref_sibs <- function(ref_sibs, individual_ids, genotype) {
  if (length(individual_ids) == 0L || nrow(ref_sibs) == 0L) {
    return(.empty_ref_sib_object(genotype))
  }
  index <- match(individual_ids, ref_sibs$individual_id)
  index <- index[!is.na(index)]
  out <- ref_sibs[index, , drop = FALSE]
  attr(out, "geno") <- attr(ref_sibs, "geno")[index, , drop = FALSE]
  class(out) <- c("sibswift_ref_sibs", "data.frame")
  out
}
