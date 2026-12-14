# ============================================================================
# reference_freeze_decisions.R — Reference freeze and family decisions
# ============================================================================
#
# Owns conditional reference records, ambiguity and cycle resolution,
# permutation planning, record actions, freeze assembly, family readiness and
# equivalence, qualification and reference-check validation. Public entry,
# round iteration and final object assembly remain in reference_check.R.

.add_conditioned_ref_sib <- function(ref_sib_check,
                                         parent_conditioned) {
  index <- match(ref_sib_check$individual_id, parent_conditioned$individual_id)
  ref_sib_check$parent_conditioned_status <- parent_conditioned$status[index]
  ref_sib_check$parent_conditioned_suggested_family <-
    parent_conditioned$suggested_family[index]
  ref_sib_check$parent_conditioned_best_hypothesis <-
    parent_conditioned$best_hypothesis[index]
  ref_sib_check$parent_conditioned_recorded_family_posterior <-
    parent_conditioned$recorded_family_posterior[index]
  ref_sib_check
}

.component_ambiguity <- function(
  conditioned_ref_sib_check, parent_check, family_ids) {
  ref_sib_target <- stats::setNames(vapply(
    family_ids,
    .ref_sib_cycle_target,
    character(1),
    ref_sib_check = conditioned_ref_sib_check
  ), family_ids)
  parent_target <- stats::setNames(vapply(
    family_ids,
    .parent_cycle_target,
    character(1),
    parent_check = parent_check
  ), family_ids)
  mapping <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  agrees <- !is.na(ref_sib_target) & !is.na(parent_target) &
    ref_sib_target == parent_target
  mapping[agrees] <- ref_sib_target[agrees]
  cycles <- .mapping_cycles(mapping)
  out <- data.frame(
    family_id = family_ids,
    parent_conditioned_ref_sib_target = unname(ref_sib_target),
    ref_sib_conditioned_parent_target = unname(parent_target),
    cross_family_component_ambiguity = FALSE,
    component_ambiguity_id = NA_character_,
    component_ambiguity_set = NA_character_,
    component_repair_options = NA_character_,
    stringsAsFactors = FALSE
  )
  ambiguous_members <- character(0)
  for (cycle in seq_along(cycles)) {
    members <- sort(cycles[[cycle]])
    ambiguous_members <- union(ambiguous_members, members)
    selected <- out$family_id %in% members
    out$cross_family_component_ambiguity[selected] <- TRUE
    out$component_ambiguity_id[selected] <- sprintf("CFP%03d", cycle)
    out$component_ambiguity_set[selected] <- paste(members, collapse = "|")
    out$component_repair_options[selected] <-
      "REF_SIB_LABEL_PERMUTATION|PARENT_RECORD_PERMUTATION"
  }
  ref_sib_cycles <- .mapping_cycles(ref_sib_target)
  ref_sib_cycle_index <- 0L
  for (cycle in ref_sib_cycles) {
    if (any(cycle %in% ambiguous_members)) {
      next
    }
    ref_sib_cycle_index <- ref_sib_cycle_index + 1L
    members <- sort(cycle)
    selected <- out$family_id %in% members
    out$component_ambiguity_id[selected] <- sprintf("CFA%03d", ref_sib_cycle_index)
    out$component_ambiguity_set[selected] <- paste(members, collapse = "|")
    out$component_repair_options[selected] <- "REF_SIB_LABEL_PERMUTATION"
  }
  out
}

.ref_sib_cycle_target <- function(family_id, ref_sib_check) {
  selected <- ref_sib_check$recorded_family == family_id
  if (!any(selected) || !all(ref_sib_check$status[selected] == "MISASSIGNED")) {
    return(NA_character_)
  }
  target <- unique(ref_sib_check$suggested_family[selected])
  target <- target[!is.na(target) & nzchar(target) & target != family_id]
  if (length(target) == 1L) target else NA_character_
}

.parent_cycle_target <- function(family_id, parent_check) {
  index <- match(family_id, parent_check$family_id)
  if (
    is.na(index) || parent_check$status[[index]] != "POSSIBLE_ERROR" ||
      parent_check$best_alternative_type[[index]] != "alternative"
  ) {
    return(NA_character_)
  }
  source <- parent_check$best_alternative_pair_families[[index]]
  if (is.na(source) || !nzchar(source)) {
    return(NA_character_)
  }
  source <- setdiff(strsplit(source, "|", fixed = TRUE)[[1L]], family_id)
  if (length(source) == 1L) source else NA_character_
}

.mapping_cycles <- function(mapping) {
  cycles <- list()
  visited <- stats::setNames(rep(FALSE, length(mapping)), names(mapping))
  for (start in names(mapping)) {
    if (visited[[start]]) {
      next
    }
    path <- character(0)
    current <- start
    while (
      !is.na(current) && current %in% names(mapping) &&
        !current %in% path && !visited[[current]]
    ) {
      path <- c(path, current)
      current <- mapping[[current]]
    }
    if (!is.na(current) && current %in% path) {
      cycle <- path[seq.int(match(current, path), length(path))]
      if (length(cycle) >= 2L) {
        cycles[[length(cycles) + 1L]] <- cycle
      }
    }
    visited[path] <- TRUE
  }
  cycles
}

.ref_sib_permutation_plan <- function(component_ambiguity,
                                          conditioned_ref_sib_check) {
  eligible <- !is.na(component_ambiguity$component_repair_options) &
    component_ambiguity$component_repair_options == "REF_SIB_LABEL_PERMUTATION" &
    !component_ambiguity$cross_family_component_ambiguity
  if (!any(eligible) || nrow(conditioned_ref_sib_check) == 0L) {
    return(NULL)
  }
  sets <- unique(component_ambiguity$component_ambiguity_set[eligible])
  maps <- lapply(sets, function(set) {
    members <- strsplit(set, "|", fixed = TRUE)[[1L]]
    if (length(members) != 2L) {
      return(NULL)
    }
    left <- members[[1L]]
    right <- members[[2L]]
    involved <- conditioned_ref_sib_check[
      conditioned_ref_sib_check$recorded_family %in% members, ,
      drop = FALSE
    ]
    complete <- nrow(involved) > 0L &&
      all(involved$status == "MISASSIGNED") &&
      all(involved$suggested_family %in% members) &&
      all(involved$suggested_family[involved$recorded_family == left] == right) &&
      all(involved$suggested_family[involved$recorded_family == right] == left)
    if (!isTRUE(complete)) {
      return(NULL)
    }
    data.frame(
      individual_id = involved$individual_id,
      from_family = involved$recorded_family,
      to_family = involved$suggested_family,
      recorded_family_log_bf = involved$recorded_family_log_bf,
      suggested_family_log_bf = involved$best_log_bf,
      recorded_family_posterior = involved$recorded_family_posterior,
      effective_marker_count = involved$effective_marker_count,
      stringsAsFactors = FALSE
    )
  })
  maps <- maps[!vapply(maps, is.null, logical(1))]
  if (length(maps) == 0L) {
    return(NULL)
  }
  do.call(rbind, maps)
}

.parent_record_actions <- function(parent_check, allow_unverified_parents) {
  status <- parent_check$status
  best_type <- parent_check$best_alternative_type
  best_type[is.na(best_type)] <- ""
  action <- rep("keep", length(status))
  action[status %in% c(
    "POSSIBLE_ERROR",
    "RELATIONSHIP_CONFLICT",
    "AMBIGUOUS",
    "INSUFFICIENT_INFORMATION"
  )] <- "clear"
  # For 1P records the `completion` alternative **fixes the registered side's
  # parent by construction** and only fills the missing side from registered
  # parents in the pool; it therefore proves "the missing side is
  # identifiable", not "the registered side is wrong". Sending this class of
  # `POSSIBLE_ERROR` to `clear` as well would systematically discard the
  # **correctly registered** side's parent under "1P alternating registration ×
  # shared parent pool" data conditions: calibration batch C08/B1 measured
  # 50/50 paternal-side registration records driven to zero (zero noise,
  # delta_loglik 448–546, deterministic and reproducible), the family-level
  # pattern rewritten from `duo_ref_sib` to `ref_sib_only`, leaving the nominal
  # `registered_parent_mode = "1P"` / `registered_fraction = 0.5` inconsistent
  # with the conditions actually in force. Here the `POSSIBLE_ERROR` state is
  # kept for review, but the action becomes `keep`: the registered side's
  # parent stays in place. Resolution of the missing side is handled separately
  # by the shared-parent resolution check.
  completion_driven <- status == "POSSIBLE_ERROR" & best_type == "completion"
  action[completion_driven] <- "keep"
  provisional <- status %in% c("AMBIGUOUS", "INSUFFICIENT_INFORMATION")
  action[provisional] <- "preserve"
  trusted <- status == "INSUFFICIENT_INFORMATION" & allow_unverified_parents
  action[trusted] <- "keep"
  contradicted <- status == "CONTRADICTED"
  action[contradicted] <- "clear"
  action[contradicted & best_type == "half_sib_missing_sire"] <- "isolate_sire"
  action[contradicted & best_type == "half_sib_missing_dam"] <- "isolate_dam"
  action[contradicted & best_type == "unsampled"] <- "isolate_both"
  data.frame(
    family_id = parent_check$family_id,
    action = action,
    isolated_sire = action %in% c("isolate_sire", "isolate_both"),
    isolated_dam = action %in% c("isolate_dam", "isolate_both"),
    stringsAsFactors = FALSE
  )
}

.apply_record_actions <- function(parent_entries, actions,
                                       provisional = c("preserve", "clear")) {
  provisional <- match.arg(provisional)
  out <- parent_entries
  for (index in seq_len(nrow(actions))) {
    family_id <- actions$family_id[[index]]
    if (!family_id %in% names(out)) {
      next
    }
    action <- actions$action[[index]]
    if (action == "preserve") {
      action <- if (provisional == "preserve") "keep" else "clear"
    }
    if (action == "keep") {
      next
    }
    entry <- out[[family_id]]
    if (action %in% c("clear", "isolate_both")) {
      entry$sire_id <- NA_character_
      entry$sire_geno <- NULL
      entry$dam_id <- NA_character_
      entry$dam_geno <- NULL
    } else if (action == "isolate_sire") {
      entry$sire_id <- NA_character_
      entry$sire_geno <- NULL
    } else if (action == "isolate_dam") {
      entry$dam_id <- NA_character_
      entry$dam_geno <- NULL
    }
    out[[family_id]] <- entry
  }
  out
}

.freeze_reference_check <- function(genotype, parent_entries, ref_sibs,
                                         ref_sib_check, parent_check,
                                         bundle_check, component_ambiguity,
                                         family_ids, min_ref_sib_peers,
                                         allow_unverified_parents,
                                         record_actions) {
  ambiguity_family <- component_ambiguity$family_id[
    component_ambiguity$cross_family_component_ambiguity
  ]
  confirmed_ref_sib <- ref_sib_check$status == "CONFIRMED" &
    !ref_sib_check$recorded_family %in% ambiguity_family
  confirmed_ref_sib[is.na(confirmed_ref_sib)] <- FALSE
  checked_ref_sib_table <- ref_sibs[confirmed_ref_sib, , drop = FALSE]
  if (nrow(checked_ref_sib_table) > 0L) {
    attr(checked_ref_sib_table, "geno") <-
      attr(ref_sibs, "geno")[confirmed_ref_sib, , drop = FALSE]
    class(checked_ref_sib_table) <- c("sibswift_ref_sibs", "data.frame")
  } else {
    checked_ref_sib_table <- .empty_ref_sib_object(genotype)
  }

  actions <- record_actions
  actions$action[actions$family_id %in% ambiguity_family] <- "clear"
  checked_parent_entries <- .apply_record_actions(
    parent_entries,
    actions,
    provisional = "preserve"
  )
  family_action <- actions$action[
    match(family_ids, actions$family_id)
  ]
  family_action[is.na(family_action)] <- "keep"

  families <- data.frame(
    family_id = family_ids,
    status = NA_character_,
    assignment_ready = FALSE,
    external_authorised = FALSE,
    parent_status = parent_check$status[match(family_ids, parent_check$family_id)],
    bundle_status = bundle_check$status[match(family_ids, bundle_check$family_id)],
    reference_composition = bundle_check$reference_composition[
      match(family_ids, bundle_check$family_id)
    ],
    relationship_status = bundle_check$relationship_status[
      match(family_ids, bundle_check$family_id)
    ],
    best_relationship = bundle_check$sibling_best_relationship[
      match(family_ids, bundle_check$family_id)
    ],
    pairwise_relationship_warning = bundle_check$pairwise_relationship_warning[
      match(family_ids, bundle_check$family_id)
    ],
    relationship_gap_log_bf = bundle_check$relationship_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    split_posterior = bundle_check$split_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    suggested_split = bundle_check$best_split[
      match(family_ids, bundle_check$family_id)
    ],
    suggested_outlier = bundle_check$suggested_outlier[
      match(family_ids, bundle_check$family_id)
    ],
    genetic_status = NA_character_,
    label_status = NA_character_,
    label_evidence_scope = NA_character_,
    cohort_check_status = "NOT_USED",
    n_usable_parents = integer(length(family_ids)),
    n_confirmed_ref_sibs = integer(length(family_ids)),
    n_flagged_ref_sibs = integer(length(family_ids)),
    n_parent_conditioned_misassigned_ref_sibs = integer(length(family_ids)),
    isolated_sire = actions$isolated_sire[
      match(family_ids, actions$family_id)
    ],
    isolated_dam = actions$isolated_dam[
      match(family_ids, actions$family_id)
    ],
    downgraded_from = NA_character_,
    provisional_parents = family_action == "preserve",
    closest_confusing_family = NA_character_,
    parent_conditioned_ref_sib_target = component_ambiguity$parent_conditioned_ref_sib_target[
      match(family_ids, component_ambiguity$family_id)
    ],
    ref_sib_conditioned_parent_target = component_ambiguity$ref_sib_conditioned_parent_target[
      match(family_ids, component_ambiguity$family_id)
    ],
    cross_family_component_ambiguity = component_ambiguity$cross_family_component_ambiguity[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_ambiguity_id = component_ambiguity$component_ambiguity_id[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_ambiguity_set = component_ambiguity$component_ambiguity_set[
      match(family_ids, component_ambiguity$family_id)
    ],
    component_repair_options = component_ambiguity$component_repair_options[
      match(family_ids, component_ambiguity$family_id)
    ],
    equivalence_id = NA_character_,
    equivalence_set = NA_character_,
    family_identifiable = TRUE,
    validation_source = NA_character_,
    parent_bundle_posterior = bundle_check$parent_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    parent_bundle_gap_log_bf = bundle_check$parent_bundle_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    sibling_bundle_posterior = bundle_check$sibling_posterior[
      match(family_ids, bundle_check$family_id)
    ],
    sibling_bundle_gap_log_bf = bundle_check$sibling_bundle_gap_log_bf[
      match(family_ids, bundle_check$family_id)
    ],
    stringsAsFactors = FALSE
  )

  safe_ref_sib <- ref_sib_check$status %in%
      c("CONFIRMED", "AMBIGUOUS", "INSUFFICIENT_INFORMATION") &
    !ref_sib_check$recorded_family %in% ambiguity_family &
    .effective_ref_sib_mask(ref_sibs, genotype = genotype) # nolint: object_usage_linter. # Cross-file helper.
  safe_ref_sib[is.na(safe_ref_sib)] <- FALSE
  safe_sib_n <- tabulate(
    match(ref_sibs$family_id[safe_ref_sib], family_ids),
    nbins = length(family_ids)
  )

  for (ff in seq_along(family_ids)) {
    family_id <- family_ids[[ff]]
    family_ref_sib <- ref_sib_check$recorded_family == family_id
    record_action <- family_action[[ff]]
    families$n_usable_parents[[ff]] <- if (record_action == "keep") {
      .known_parent_count(checked_parent_entries[[family_id]])
    } else if (record_action %in% c("isolate_sire", "isolate_dam")) {
      1L
    } else {
      0L
    }
    if (record_action %in% c("isolate_sire", "isolate_dam", "isolate_both")) {
      families$downgraded_from[[ff]] <- families$reference_composition[[ff]]
      n_retained <- if (record_action == "isolate_both") 0L else 1L
      families$reference_composition[[ff]] <- paste0(
        n_retained,
        "P+",
        sum(family_ref_sib),
        "O"
      )
    }
    families$n_confirmed_ref_sibs[[ff]] <- sum(
      family_ref_sib & ref_sib_check$status == "CONFIRMED",
      na.rm = TRUE
    )
    families$n_flagged_ref_sibs[[ff]] <- sum(
      family_ref_sib & ref_sib_check$status %in% c("MISASSIGNED", "OUTLIER"),
      na.rm = TRUE
    )
    families$n_parent_conditioned_misassigned_ref_sibs[[ff]] <- sum(
      family_ref_sib &
        ref_sib_check$parent_conditioned_status == "MISASSIGNED",
      na.rm = TRUE
    )
    family_alternatives <- ref_sib_check$best_alternative[family_ref_sib]
    alternative_type <- ref_sib_check$best_alternative_type[family_ref_sib]
    family_alternatives <- family_alternatives[
      !is.na(family_alternatives) & alternative_type == "family"
    ]
    if (length(family_alternatives) > 0L) {
      families$closest_confusing_family[[ff]] <- names(sort(
        table(family_alternatives),
        decreasing = TRUE
      ))[[1L]]
    }
    decision <- .family_check_decision(
      parent_status = families$parent_status[[ff]],
      sibling_status = bundle_check$sibling_status[
        match(family_id, bundle_check$family_id)
      ],
      n_usable_parents = families$n_usable_parents[[ff]],
      n_confirmed_ref_sibs = families$n_confirmed_ref_sibs[[ff]],
      min_ref_sib_peers = min_ref_sib_peers,
      reference_composition = families$reference_composition[[ff]],
      n_recorded_ref_sibs = sum(family_ref_sib),
      downgraded_parent = record_action %in% c("isolate_sire", "isolate_dam")
    )
    # Design 3.3.1, adjudication of 2026-10-08 (Q1): `assignment_ready` says
    # both that the reference authorised this record and that the record can
    # structurally carry a label. A `1P+0O` record never can -- with one parent
    # and no offspring evidence of its own, its full-sib model and the
    # corresponding half-sib model are the same by construction (4.6 / 4.9),
    # and no authorisation lifts a structural identity. What the authorisation
    # was is kept: `external_authorised` records that the readiness rested on
    # the caller's explicit external trust rather than on sibswift's own genetic
    # verification.
    families$external_authorised[[ff]] <- decision$external_authorised
    frozen_1p0o <- families$n_usable_parents[[ff]] == 1L &&
      safe_sib_n[[ff]] == 0L
    families$assignment_ready[[ff]] <- decision$assignment_ready &&
      !identical(families$reference_composition[[ff]], "1P+0O") &&
      !frozen_1p0o
    families$validation_source[[ff]] <- decision$validation_source
    families$status[[ff]] <- decision$status
    families$genetic_status[[ff]] <- decision$genetic_status
    families$label_status[[ff]] <- decision$label_status
    families$label_evidence_scope[[ff]] <- decision$label_evidence_scope
    if (isTRUE(decision$downgraded_provisional)) {
      families$provisional_parents[[ff]] <- TRUE
    }
    if (families$cross_family_component_ambiguity[[ff]]) {
      families$assignment_ready[[ff]] <- FALSE
      families$external_authorised[[ff]] <- FALSE
      families$validation_source[[ff]] <- "none"
      families$status[[ff]] <- "AMBIGUOUS"
      families$genetic_status[[ff]] <- "AMBIGUOUS"
      families$label_status[[ff]] <- "UNRESOLVED"
      families$label_evidence_scope[[ff]] <- "NONE"
      partner <- setdiff(
        strsplit(families$component_ambiguity_set[[ff]], "|", fixed = TRUE)[[1L]],
        family_id
      )
      families$closest_confusing_family[[ff]] <- paste(partner, collapse = "|")
    }
  }

  equivalence <- .parent_equivalence(
    parent_entries = checked_parent_entries,
    family_ids = family_ids
  )
  families$equivalence_id <- equivalence$equivalence_id
  families$equivalence_set <- equivalence$equivalence_set
  families$family_identifiable <- equivalence$family_identifiable
  families$family_identifiable[
    families$cross_family_component_ambiguity
  ] <- FALSE

  # Design section 6.3.1: every registered family carries its own ref_check
  # conclusion, its qualification tier (3.3.1) and, when it is excluded, the
  # reason and the field that decided it. The scored-parent count reads the
  # frozen entries, so a recorded parent the reference check stripped does not count as
  # scoring evidence.
  frozen_parent_n <- vapply(
    family_ids,
    function(family_id) {
      .known_parent_count(checked_parent_entries[[family_id]])
    },
    integer(1)
  )
  frozen_research <- .research_candidate_mask(
    families,
    scoring_parent_n = frozen_parent_n
  )
  qualification <- .qualification(
    families,
    formal = families$assignment_ready,
    research = frozen_research,
    scoring_parent_n = frozen_parent_n
  )
  authorised_frozen_1p0o <- .reference_authorised(families) &
    !.family_contradicted(families) &
    frozen_parent_n == 1L &
    safe_sib_n == 0L
  qualification$tier[authorised_frozen_1p0o] <- "PARENT_OFFSPRING_EVIDENCE"
  qualification$reason[authorised_frozen_1p0o] <- ""
  qualification$basis[authorised_frozen_1p0o] <- ""
  families$qualification_tier <- qualification$tier
  families$exclusion_reason <- qualification$reason
  families$exclusion_basis <- qualification$basis

  # The frozen scoring set is keyed on the authorisation reading, not on the
  # label-writing one: design 3.3.1 keeps the zero-reference-sibling layer scored and
  # diagnosed, so a `1P+0O` record the reference trusted stays in the set even
  # though it can never carry a `family_id`. Only the label goes through
  # `.non_binding_families()`.
  ready_family_ids <- families$family_id[
    .reference_authorised(families)
  ]
  retained_family_ids <- union(
    ready_family_ids,
    families$family_id[families$provisional_parents]
  )
  checked_parent_entries <- checked_parent_entries[retained_family_ids]
  checked_ref_sib_table <- checked_ref_sib_table[
    checked_ref_sib_table$family_id %in% ready_family_ids, ,
    drop = FALSE
  ]
  if (nrow(checked_ref_sib_table) > 0L) {
    ref_sib_index <- match(checked_ref_sib_table$individual_id, ref_sibs$individual_id)
    attr(checked_ref_sib_table, "geno") <-
      attr(ref_sibs, "geno")[ref_sib_index, , drop = FALSE]
    class(checked_ref_sib_table) <- c("sibswift_ref_sibs", "data.frame")
  } else {
    checked_ref_sib_table <- .empty_ref_sib_object(genotype)
  }

  list(
    parents = checked_parent_entries,
    ref_sibs = checked_ref_sib_table,
    families = families
  )
}

.family_check_decision <- function(parent_status, sibling_status,
                                        n_usable_parents,
                                        n_confirmed_ref_sibs,
                                        min_ref_sib_peers,
                                        reference_composition,
                                        n_recorded_ref_sibs,
                                        downgraded_parent = FALSE) {
  readiness <- .family_readiness(
    sibling_status = sibling_status,
    n_usable_parents = n_usable_parents,
    n_confirmed_ref_sibs = n_confirmed_ref_sibs,
    min_ref_sib_peers = min_ref_sib_peers,
    reference_composition = reference_composition,
    downgraded_parent = downgraded_parent
  )
  ref_sib_only_pair <- readiness$ref_sib_only_pair
  ref_sib_ready <- readiness$ref_sib_ready
  parent_ready <- readiness$parent_ready
  assignment_ready <- parent_ready || ref_sib_ready
  # A CONTRADICTED side isolation landing on 1P+1O keeps the isolation as a
  # hard conclusion; the residual configuration is evidence-limited (§6.3).
  downgraded_provisional <- isTRUE(downgraded_parent) &&
    n_usable_parents == 1L && n_confirmed_ref_sibs < 2L &&
    n_recorded_ref_sibs >= 1L && !assignment_ready
  validated_parent <- identical(parent_status, "SUPPORTED") && parent_ready
  unverified_parent <- identical(
    parent_status,
    "INSUFFICIENT_INFORMATION"
  ) && parent_ready
  ref_sib_only_cluster <- isTRUE(startsWith(reference_composition, "0P+")) &&
    n_recorded_ref_sibs >= 3L
  validation_source <- .reference_source(
    validated_parent,
    ref_sib_ready,
    unverified_parent
  )
  status <- .reference_family_status(
    parent_status = parent_status,
    sibling_status = sibling_status,
    assignment_ready = assignment_ready,
    validated_parent = validated_parent,
    unverified_parent = unverified_parent,
    ref_sib_ready = ref_sib_ready,
    ref_sib_only_pair = ref_sib_only_pair,
    ref_sib_only_cluster = ref_sib_only_cluster,
    downgraded_provisional = downgraded_provisional
  )
  list(
    assignment_ready = assignment_ready,
    # `unverified_parent` is this reference check's name for design 6.3.1's explicit
    # external-trust channel: the record is cleared because the caller said to
    # trust it, not because sibswift's own genetics cleared it. Published as its own
    # column so a record the structural condition then holds back still carries
    # why the reference was willing to clear it.
    external_authorised = unverified_parent,
    validation_source = validation_source,
    status = status,
    downgraded_provisional = downgraded_provisional,
    genetic_status = .reference_genetic_status(
      status,
      assignment_ready
    ),
    label_status = .reference_label_status(
      validated_parent,
      ref_sib_ready,
      unverified_parent,
      n_recorded_ref_sibs > 0L && startsWith(reference_composition, "0P+")
    ),
    label_evidence_scope = .reference_label_scope(
      validated_parent,
      ref_sib_ready,
      unverified_parent,
      n_recorded_ref_sibs > 0L && startsWith(reference_composition, "0P+")
    )
  )
}

.family_readiness <- function(sibling_status, n_usable_parents,
                                   n_confirmed_ref_sibs, min_ref_sib_peers,
                                   reference_composition, downgraded_parent) {
  ref_sib_only_pair <- identical(reference_composition, "0P+2O")
  ref_sib_ready <- identical(sibling_status, "SUPPORTED") &&
    n_confirmed_ref_sibs >= min_ref_sib_peers + 1L &&
    !ref_sib_only_pair
  parent_ready <- n_usable_parents > 0L
  if (
    isTRUE(downgraded_parent) && n_usable_parents == 1L &&
      n_confirmed_ref_sibs < 2L
  ) {
    parent_ready <- FALSE
  }
  list(
    ref_sib_ready = ref_sib_ready,
    parent_ready = parent_ready,
    ref_sib_only_pair = ref_sib_only_pair
  )
}

.reference_source <- function(validated_parent, ref_sib_ready,
                                   unverified_parent) {
  source <- c(
    if (validated_parent) "validated_parent",
    if (ref_sib_ready) "confirmed_ref_sib",
    if (unverified_parent) "unverified_parent"
  )
  if (length(source) == 0L) "none" else paste(source, collapse = "+")
}

.reference_family_status <- function(parent_status, sibling_status,
                                          assignment_ready,
                                          validated_parent,
                                          unverified_parent, ref_sib_ready,
                                          ref_sib_only_pair,
                                          ref_sib_only_cluster = FALSE,
                                          downgraded_provisional = FALSE) {
  if (ref_sib_only_pair) {
    return("INSUFFICIENT_INFORMATION")
  }
  if (unverified_parent && !validated_parent && !ref_sib_ready) {
    return("PASS_UNVERIFIED")
  }
  if (assignment_ready) {
    return("PASS")
  }
  if (downgraded_provisional) {
    return("INSUFFICIENT_INFORMATION")
  }
  parent_conflict <- parent_status %in% c(
    "POSSIBLE_ERROR",
    "RELATIONSHIP_CONFLICT",
    "CONTRADICTED"
  )
  if (parent_conflict || identical(sibling_status, "RELATIONSHIP_CONFLICT")) {
    return("FAIL")
  }
  ambiguous <- identical(parent_status, "AMBIGUOUS") ||
    (identical(sibling_status, "AMBIGUOUS") && !ref_sib_only_cluster)
  if (ambiguous) {
    return("AMBIGUOUS")
  }
  "INSUFFICIENT_INFORMATION"
}

.reference_genetic_status <- function(status, assignment_ready) {
  if (identical(status, "PASS_UNVERIFIED")) {
    return("EXTERNAL_ONLY")
  }
  if (assignment_ready) {
    return("SUPPORTED")
  }
  switch(status,
    FAIL = "CONFLICT",
    AMBIGUOUS = "AMBIGUOUS",
    "INSUFFICIENT_INFORMATION"
  )
}

.reference_label_status <- function(validated_parent, ref_sib_ready,
                                         unverified_parent,
                                         registered_ref_sib_label) {
  if (validated_parent) {
    return("REGISTERED_SUPPORTED")
  }
  if (ref_sib_ready || registered_ref_sib_label) {
    return("REGISTERED_ONLY")
  }
  if (unverified_parent) "EXTERNAL_ONLY" else "UNRESOLVED"
}

.reference_label_scope <- function(validated_parent, ref_sib_ready,
                                        unverified_parent,
                                        registered_ref_sib_label) {
  if (validated_parent || ref_sib_ready) {
    return("WITHIN_REFERENCE_BUNDLE")
  }
  if (unverified_parent) {
    return("EXTERNAL_PARENT_TRUST")
  }
  if (registered_ref_sib_label) "REGISTERED_RECORD_ONLY" else "NONE"
}

# Design section 4.6.3: a zero-reference-sibling family joins family ranking and the
# alternative sets only when the reference check has not concluded it is wrong and the
# frozen parents still carry scoring evidence. A family whose recorded parents
# were contradicted and stripped is excluded: it carries no genetic explanation
# to compete with.
#
# The mask marks the zero-reference-sibling *evidence class*, and it reads the composition
# alone (design 3.3.1, adjudication of 2026-10-08): whether a record may carry a
# label is a separate question, answered by `.non_binding_families()`. So a
# `2P+0O` record the reference was told to trust is still a research candidate
# here -- the tier records what sibswift has, not what the caller authorised.
#
# `candidates = FALSE` removes only the zero-reference-sibling layer, so callers can
# attribute every change by re-running otherwise identical input without it.
# The mask is the single switch, so the control differs from the full run in
# this one reading and nothing else -- in particular the *frozen ref_check* keeps
# calling this with the default, because the qualification tier records what
# the reference holds (3.3.1), not which experiment is being run.
.research_candidate_mask <- function(families, scoring_parent_n,
                                          candidates = TRUE) {
  if (!isTRUE(candidates)) {
    return(rep(FALSE, nrow(families)))
  }
  composition <- .reference_composition(families)
  composition %in% c("2P+0O", "1P+0O") &
    !.family_contradicted(families) &
    scoring_parent_n > 0L
}

# The composition spelling every route publishes: parents known vs reference siblings
# recorded. A table that carries neither column reads as unknown, which the
# mask treats as "not a zero-reference-sibling candidate".
.reference_composition <- function(families) {
  if ("reference_composition" %in% names(families)) {
    families$reference_composition
  } else {
    rep(NA_character_, nrow(families))
  }
}

# The authorisation reading of design 3.3.1: whether the reference was willing
# to clear this record, whatever the structural condition then did with it. An
# ref_check table keeps the two clauses apart -- genetic or ref_check clearances in
# `assignment_ready`, the caller's explicit external trust in
# `external_authorised` -- because a `1P+0O` record is held back even when the
# caller vouches for it (adjudication of 2026-10-08, Q1). The scored set reads
# this union so that the zero-reference-sibling layer stays scored (3.3.1); the label
# still reads `.non_binding_families()`.
.reference_authorised <- function(family_table) {
  # A table that already carries the frozen reading keeps it; the reference check table
  # carries the two clauses apart instead.
  if ("reference_assignment_ready" %in% names(family_table)) {
    return(family_table$reference_assignment_ready)
  }
  authorised <- family_table$assignment_ready
  if ("external_authorised" %in% names(family_table)) {
    authorised <- authorised | family_table$external_authorised
  }
  authorised
}

# Design section 3.3.1 / 4.6.3: which registered families may not carry a
# `family_id` in this run.
#
# A `1P+0O` record never binds, whatever the reference was told to trust: with
# one parent and no offspring evidence of its own, its full-sib model and the
# corresponding half-sib model are the same by construction (4.6 / 4.9), and
# external trust cannot lift a structural identity.
#
# A `2P+0O` record binds only where the reference already authorised it: the
# reference check's own verdict, the unchecked route's blanket trust, or
# `allow_unverified_parents = TRUE` (6.3.1, EXTERNAL_TRUST_ONLY /
# PASS_UNVERIFIED). That authorisation is the caller's explicit external trust,
# not sibswift's own genetic verification -- which is why such a family is still
# published as a research candidate while the run is allowed to write its
# label. Cohort membership on its own (a joint activation) is not an
# authorisation: it never restores the published `assignment_ready`.
#
# The composition clause covers `1P+0O` either way, so the label is the same
# whichever of the two readings the table was built under.
#
# `include_cohort` answers a different question, asked at the one gate that
# writes the joint route's *own* decision rather than the published one. That
# decision is a diagnostic -- design section 2.5 keeps the retained Static
# decision as the published one, so what the gate writes is what the cohort
# evidence alone would say. There a `2P+0O` record the cohort's own membership
# activated is reported with the label that membership would give it; only a
# `1P+0O` record is held back either way.
.non_binding_families <- function(family_table, include_cohort = FALSE) {
  composition <- .reference_composition(family_table)
  authorised <- composition == "2P+0O" &
    .reference_authorised(family_table)
  if (include_cohort && "joint_activated" %in% names(family_table)) {
    authorised <- authorised |
      (composition == "2P+0O" & family_table$joint_activated)
  }
  composition == "1P+0O" | (composition == "2P+0O" & !authorised)
}

# A family is "concluded wrong" when the reference check contradicted a recorded parent
# or isolated one side on that evidence (design 6.3).
.family_contradicted <- function(families) {
  n <- nrow(families)
  isolated <- rep(FALSE, n)
  for (field in c("isolated_sire", "isolated_dam")) {
    if (!field %in% names(families)) {
      next
    }
    value <- families[[field]]
    value[is.na(value)] <- FALSE
    isolated <- isolated | value
  }
  parent_status <- if ("parent_status" %in% names(families)) {
    families$parent_status
  } else {
    rep(NA_character_, n)
  }
  isolated | (!is.na(parent_status) & parent_status == "CONTRADICTED")
}

# Qualification tier (design 3.3.1) plus, for families that enter no scored
# set, the reason and the deciding field (design 6.3.1). `formal` marks the
# families this table's side may bind a `family_id` for; `research` marks the
# zero-reference-sibling families, which are scored and diagnosed whether or not they may
# bind. The tier is decided by composition and therefore overrides `formal`: a
# `2P+0O` record the caller authorised still reads as a research candidate,
# because the tier records what the genotype evidence says. Read
# `assignment_ready` for what the run was allowed to do, not this column.
.qualification <- function(families, formal, research, scoring_parent_n) {
  n <- nrow(families)
  composition <- .reference_composition(families)
  status <- if ("status" %in% names(families)) {
    families$status
  } else {
    rep(NA_character_, n)
  }
  tier <- rep("EXCLUDED", n)
  tier[formal] <- "FORMAL"
  tier[research & composition == "2P+0O"] <- "RESEARCH_CANDIDATE"
  tier[research & composition == "1P+0O"] <- "PARENT_OFFSPRING_EVIDENCE"

  reason <- rep("", n)
  basis <- rep("", n)
  excluded <- tier == "EXCLUDED"
  contradicted <- .family_contradicted(families)
  resolved <- rep(FALSE, n)
  for (entry in list(
    list(flag = excluded & contradicted, reason = "contradicted_reference_record", basis = "parent_status"),
    list(flag = excluded & !contradicted & status == "FAIL", reason = "check_fail", basis = "status"),
    list(flag = excluded & !contradicted & status == "AMBIGUOUS", reason = "check_ambiguous", basis = "status"),
    list(
      flag = excluded & !contradicted & !status %in% c("FAIL", "AMBIGUOUS") & scoring_parent_n == 0L,
      reason = "no_parent_evidence",
      basis = "reference_composition"
    )
  )) {
    selected <- entry$flag & !resolved
    reason[selected] <- entry$reason
    basis[selected] <- entry$basis
    resolved <- resolved | entry$flag
  }
  remaining <- excluded & !resolved
  reason[remaining] <- "insufficient_information"
  basis[remaining] <- "status"
  list(tier = tier, reason = reason, basis = basis)
}

.parent_equivalence_id_key <- function(value) {
  paste(as.character(serialize(value, NULL, version = 2L)), collapse = "")
}

# Length, missing count and two fixed weighted sums keep this key fixed-size.
# Missing values and signed zero follow `.same_genotype()` equality semantics.
.parent_equivalence_geno_key <- function(genotype, weights = NULL) {
  if (is.null(genotype)) {
    return(NA_character_)
  }
  value <- as.numeric(genotype)
  missing <- is.na(value)
  if (is.null(weights) || length(weights[[1L]]) != length(value)) {
    marker <- seq_along(value)
    weights <- list(sqrt(marker), log1p(marker))
  }
  value[missing] <- 0
  value[value == 0] <- 0
  paste(
    length(value), sum(missing),
    sprintf("%a", sum(value * weights[[1L]])),
    sprintf("%a", sum(value * weights[[2L]])),
    sep = ":"
  )
}

.parent_equivalence_root <- function(parent, index) {
  while (parent[[index]] != index) {
    parent[[index]] <- parent[[parent[[index]]]]
    index <- parent[[index]]
  }
  index
}

.parent_equivalence_union <- function(parent, left, right) {
  left_root <- .parent_equivalence_root(parent, left)
  right_root <- .parent_equivalence_root(parent, right)
  if (left_root == right_root) {
    return(parent)
  }
  if (left_root < right_root) {
    parent[[right_root]] <- left_root
  } else {
    parent[[left_root]] <- right_root
  }
  parent
}

.parent_equivalence_link_keys <- function(parent, keys) {
  valid <- !is.na(keys)
  groups <- split(seq_along(keys)[valid], keys[valid])
  for (indices in groups) {
    if (length(indices) > 1L) {
      for (index in indices[-1L]) {
        parent <- .parent_equivalence_union(parent, indices[[1L]], index)
      }
    }
  }
  parent
}

.same_parent_genotype_pair <- function(left, right) {
  direct <- .same_genotype(left$sire_geno, right$sire_geno) &&
    .same_genotype(left$dam_geno, right$dam_geno)
  swapped <- .same_genotype(left$sire_geno, right$dam_geno) &&
    .same_genotype(left$dam_geno, right$sire_geno)
  direct || swapped
}

.parent_equivalence_link_geno <- function(parent, keys, entries) {
  valid <- !is.na(keys)
  groups <- split(seq_along(keys)[valid], keys[valid])
  for (indices in groups) {
    if (length(indices) < 2L) {
      next
    }
    # ID links are already connected. Only genotype equality may add a link
    # here; using IDs again would lose ID-then-genotype chains. Keep one
    # representative per exact parent pair so repeated families do not form a
    # quadratic number of comparisons.
    representatives <- indices[[1L]]
    for (index in indices[-1L]) {
      matched <- FALSE
      for (representative in representatives) {
        if (.same_parent_genotype_pair(entries[[representative]], entries[[index]])) {
          parent <- .parent_equivalence_union(parent, representative, index)
          matched <- TRUE
          break
        }
      }
      if (!matched) {
        representatives <- c(representatives, index)
      }
    }
  }
  parent
}

.parent_equivalence_pair_keys <- function(sire, dam) {
  keys <- c(sire, dam)
  sire_code <- match(sire, keys)
  dam_code <- match(dam, keys)
  swap <- sire_code > dam_code
  first <- ifelse(swap, dam_code, sire_code)
  second <- ifelse(swap, sire_code, dam_code)
  paste(first, second, sep = ":")
}

.parent_equivalence <- function(parent_entries, family_ids) {
  n_family <- length(family_ids)
  entries <- parent_entries[family_ids]
  eligible <- vapply(entries, .known_parent_count, integer(1)) >= 2L
  id_keys <- rep(NA_character_, n_family)
  genotype_keys <- rep(NA_character_, n_family)
  if (any(eligible)) {
    selected <- entries[eligible]
    sire_ids <- vapply(selected, function(parent) {
      .parent_equivalence_id_key(parent$sire_id)
    }, character(1))
    dam_ids <- vapply(selected, function(parent) {
      .parent_equivalence_id_key(parent$dam_id)
    }, character(1))
    id_keys[eligible] <- .parent_equivalence_pair_keys(sire_ids, dam_ids)

    marker <- seq_along(selected[[1L]]$sire_geno)
    genotype_weights <- list(sqrt(marker), log1p(marker))
    sire_keys <- vapply(selected, function(parent) {
      .parent_equivalence_geno_key(parent$sire_geno, genotype_weights)
    }, character(1))
    dam_keys <- vapply(selected, function(parent) {
      .parent_equivalence_geno_key(parent$dam_geno, genotype_weights)
    }, character(1))
    genotype_keys[eligible] <- .parent_equivalence_pair_keys(sire_keys, dam_keys)
  }

  group <- seq_len(n_family)
  group <- .parent_equivalence_link_keys(group, id_keys)
  group <- .parent_equivalence_link_geno(group, genotype_keys, entries)
  group <- vapply(seq_len(n_family), function(index) {
    .parent_equivalence_root(group, index)
  }, integer(1))

  unique_group <- unique(group)
  group_id <- stats::setNames(
    paste0("EQ", sprintf("%03d", seq_along(unique_group))),
    unique_group
  )
  equivalence_id <- unname(group_id[as.character(group)])
  group_index <- match(group, unique_group)
  equivalence_set <- vapply(unique_group, function(value) {
    paste(sort(family_ids[group == value]), collapse = "|")
  }, character(1))[group_index]
  group_size <- vapply(unique_group, function(value) {
    sum(group == value)
  }, integer(1))[group_index]
  data.frame(
    family_id = family_ids,
    equivalence_id = equivalence_id,
    equivalence_set = equivalence_set,
    family_identifiable = group_size == 1L,
    stringsAsFactors = FALSE
  )
}

.same_parent_pair <- function(left, right) {
  if (.known_parent_count(left) < 2L || .known_parent_count(right) < 2L) {
    return(FALSE)
  }
  same_ids <- (
    identical(left$sire_id, right$sire_id) &&
      identical(left$dam_id, right$dam_id)
  ) || (
    identical(left$sire_id, right$dam_id) &&
      identical(left$dam_id, right$sire_id)
  )
  if (same_ids) {
    return(TRUE)
  }
  .same_parent_genotype_pair(left, right)
}

.same_genotype <- function(left, right) {
  if (is.null(left) || is.null(right) || length(left) != length(right)) {
    return(FALSE)
  }
  identical(as.numeric(left), as.numeric(right))
}

.validate_reference_check <- function(reference_check, genotype,
                                           parents, ref_sibs) {
  if (!inherits(reference_check, "sibswift_reference_check")) {
    cli::cli_abort("`reference_check` must inherit from `sibswift_reference_check`.")
  }
  required <- c(
    "families", "bundles", "checked_ref_sibs", "checked_parents", "population_af",
    "error_rate", "background_metadata", "contract", "params"
  )
  valid_metadata <- all(
    c("frequency_source", "sample_ids") %in%
      names(reference_check$background_metadata)
  )
  valid_contract <- all(c(
    "marker_ids", "family_ids", "parent_ids", "ref_sib_ids",
    "parent_map", "ref_sib_map", "reference_genotype"
  ) %in% names(reference_check$contract))
  valid_params <- all(c(
    "ref_sib_contamination",
    "tau_bundle_bf",
    "max_bundle_states"
  ) %in% names(reference_check$params)) &&
    reference_check$params$model %in% c(
      "reference_bundle_check_v2",
      "reference_bundle_check_v3"
    )
  valid_structure <- all(required %in% names(reference_check)) &&
    valid_metadata && valid_contract && valid_params
  if (!valid_structure) {
    cli::cli_abort("`reference_check` does not satisfy the current frozen ref_check contract.")
  }
  # Frozen contract (2026-09-24): an old object that declares candidate parents
  # but does not record their IDs cannot run the test intersection guard; on
  # error, fail conservatively and require the reference check to be rerun, never let it
  # through unnoticed.
  if (isTRUE(reference_check$params$candidate_parents_used) &&
    is.null(reference_check$contract$candidate_parent_ids)) {
    cli::cli_abort(c(
      "`reference_check` declares candidate parents but does not record their IDs.",
      "i" = "Re-run `check_reference_records()` with the current version to freeze candidate parent IDs."
    ))
  }
  if (!identical(reference_check$contract$marker_ids, colnames(genotype))) {
    cli::cli_abort("`reference_check` marker IDs do not match `genotype` exactly.")
  }
  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  if (!identical(reference_check$contract$family_ids, family_ids)) {
    cli::cli_abort("`reference_check` family IDs do not match the supplied reference records.")
  }
  valid_marker_params <- length(reference_check$population_af) == ncol(genotype) &&
    length(reference_check$error_rate) == ncol(genotype)
  if (!valid_marker_params) {
    cli::cli_abort("`reference_check` marker-level parameters have invalid lengths.")
  }
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  if (!identical(reference_check$contract$parent_ids, .parent_ids(parent_entries))) {
    cli::cli_abort("`reference_check` parent IDs do not match the supplied parent records.")
  }
  if (!identical(reference_check$contract$ref_sib_ids, ref_sib_table$individual_id)) {
    cli::cli_abort("`reference_check` reference-sibling IDs do not match the supplied reference-sibling records.")
  }
  if (!identical(reference_check$contract$parent_map, .parent_map(parent_entries))) {
    cli::cli_abort("`reference_check` parent-family mapping does not match the supplied parent records.")
  }
  current_ref_sib_map <- as.data.frame(
    ref_sib_table[, c("individual_id", "family_id", "weight"), drop = FALSE],
    stringsAsFactors = FALSE
  )
  if (!identical(reference_check$contract$ref_sib_map, current_ref_sib_map)) {
    cli::cli_abort(paste(
      "`reference_check` reference-sibling-family mapping does not match",
      "the supplied reference-sibling records."
    ))
  }
  reference_ids <- rownames(reference_check$contract$reference_genotype)
  if (!identical(
    reference_check$contract$reference_genotype,
    genotype[reference_ids, , drop = FALSE]
  )) {
    cli::cli_abort("`reference_check` reference genotypes do not match `genotype`.")
  }
  invisible(TRUE)
}
