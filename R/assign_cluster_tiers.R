# ============================================================================
# assign_cluster_tiers.R — Post-Static CSO and SPC cluster tiers
# ============================================================================
#
# Owns CLUSTER_SELF_ONLY and single-parent cluster verification, cluster
# formation/evidence helpers, label-scope checks and canonical assignment/top-k
# column assembly. Public entry, ordinary/bounded decisions and final result
# assembly remain in their files.

# ============================================================================
# CLUSTER_SELF_ONLY tier (design Section 6.4, 2026-08-01)
# ============================================================================
#
# Conservative post-Static increment for single-reference-sibling (`0P+1O`) families. When
# the family's ref_check-safe reference sibling forms a complete-link full-sib cluster with at
# least `cluster_min_tests` REJECT tests, no ready/provisional registered family claims any
# cluster member under the formal per-cell gates, and the indirect parentage
# check passes (or is explicitly marked unavailable), the cluster tests are
# assigned to the family with `label_evidence_scope = "CLUSTER_SELF_ONLY"`.
# The tier is a pure increment: it only converts some REJECT rows and never
# alters any other individual's decision.

.cso_min_tests_default <- 3L
.cso_tau_pair <- log(100)
.safe_ref_sib_status <- c("CONFIRMED", "AMBIGUOUS", "INSUFFICIENT_INFORMATION")

# Disabled or skipped runs keep the legacy pipeline untouched: no new columns,
# no result component, no parameter record.
.cso_tier_or_null <- function(enabled, assignment, ..., skip = FALSE) {
  if (!isTRUE(enabled) || isTRUE(skip)) {
    return(list(assignment = assignment, diagnostics = NULL))
  }
  .cluster_self_only_stage(assignment = assignment, ...)
}

.cso_attach <- function(result, diagnostics) {
  if (is.null(diagnostics)) {
    return(result)
  }
  result$cluster_self_only <- diagnostics
  result$params$cluster_self_only <- TRUE
  result
}

# ============================================================================
# Single-parent cluster verification (design Section 6.4, 2026-08-02)
# ============================================================================
#
# Post-Static verification for provisional single-parent single-reference-sibling
# (`1P+1O`, `INSUFFICIENT_INFORMATION`) families. Although one informative
# reference sibling can separate the full-sib and same-side half-sib
# predictive distributions across polymorphic markers, a sole reference sibling
# has zero sibling peers under leave-one-out checking (so a mislabeled or
# half-sib reference sibling cannot self-verify), and under the default
# closed-mating setting (`allow_*_reuse = FALSE`) same-side self-HS is not
# checked per individual. Assigned tests must therefore co-cluster with the
# family's ref_check-safe reference sibling under the same cluster machinery as
# the CLUSTER_SELF_ONLY tier (`.cso_form_cluster`, `cluster_min_tests`).
# Assigned tests that do not co-cluster are demoted to REJECT with
# `reject_reason = "single_parent_cluster_below_threshold;"`. Disabled runs
# keep the legacy pipeline untouched: no result component, no parameter record.

.spc_frame <- function() {
  data.frame(
    family_id = character(0),
    outcome = character(0),
    n_pool = integer(0),
    n_kept = integer(0),
    n_demoted = integer(0),
    cluster_gap_log_bf = numeric(0),
    min_member_cavity_log_bf = numeric(0),
    stringsAsFactors = FALSE
  )
}

.spc_tier_or_null <- function(enabled, assignment, genotype, ref_sib_table,
                                   reference_check, population_af, error_rate,
                                   ref_sib_contamination, min_effective_markers,
                                   min_tests, skip = FALSE) {
  if (!isTRUE(enabled) || isTRUE(skip) || is.null(reference_check)) {
    return(list(assignment = assignment, diagnostics = NULL))
  }
  .spc_cluster_check(
    assignment = assignment,
    genotype = genotype,
    ref_sib_table = ref_sib_table,
    reference_check = reference_check,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    min_effective_markers = min_effective_markers,
    min_tests = min_tests
  )
}

.spc_attach <- function(result, diagnostics) {
  if (is.null(diagnostics)) {
    return(result)
  }
  result$single_parent_cluster <- diagnostics
  result$params$single_parent_cluster_check <- TRUE
  result
}

.spc_cluster_check <- function(assignment, genotype, ref_sib_table,
                                              reference_check, population_af,
                                              error_rate, ref_sib_contamination,
                                              min_effective_markers, min_tests) {
  diagnostics <- list(
    enabled = TRUE,
    min_cluster_tests = min_tests,
    n_target_families = 0L,
    n_demoted = 0L,
    families = .spc_frame()
  )
  families <- reference_check$families
  target_ids <- families$family_id[
    families$reference_composition == "1P+1O" &
      families$status == "INSUFFICIENT_INFORMATION" &
      !families$assignment_ready
  ]
  diagnostics$n_target_families <- length(target_ids)
  if (length(target_ids) == 0L) {
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  checked_ref_sibs <- as.data.frame(reference_check$ref_sibs)
  check_params <- reference_check$params
  sibling_static <- .sibling_static_thunk(
    n_marker = ncol(genotype),
    marker_id = colnames(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  family_rows <- vector("list", length(target_ids))
  for (target_index in seq_along(target_ids)) {
    family_id <- target_ids[[target_index]]
    pool <- assignment$individual_id[
      assignment$status == "ASSIGNED" & assignment$assigned_family == family_id
    ]
    if (length(pool) == 0L) {
      next
    }
    ref_sib_ids <- ref_sib_table$individual_id[ref_sib_table$family_id == family_id]
    ref_sib_status <- checked_ref_sibs$status[
      match(ref_sib_ids, checked_ref_sibs$individual_id)
    ]
    safe_ref_sib <- ref_sib_ids[ref_sib_status %in% .safe_ref_sib_status]
    outcome <- NULL
    keep <- character(0)
    cluster_gap <- NA_real_
    min_cavity <- NA_real_
    if (length(safe_ref_sib) == 0L) {
      outcome <- "NO_SAFE_REF_SIB"
    } else {
      cluster <- .cso_form_cluster(
        genotype = genotype,
        ref_sib_id = safe_ref_sib[[1L]],
        pool = pool,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
        max_bundle_states = check_params$max_bundle_states,
        static = sibling_static,
        min_effective_markers = min_effective_markers,
        min_tests = min_tests
      )
      cluster_gap <- cluster$cluster_gap_log_bf
      min_cavity <- cluster$min_member_cavity_log_bf
      outcome <- if (is.null(cluster$outcome)) "VERIFIED" else cluster$outcome
      keep <- cluster$members
    }
    demote <- setdiff(pool, keep)
    if (length(demote) > 0L) {
      rows <- match(demote, assignment$individual_id)
      assignment$status[rows] <- "REJECT"
      assignment$assigned_family[rows] <- "REJECT"
      assignment$reject_reason[rows] <- "single_parent_cluster_below_threshold;"
      if ("label_evidence_scope" %in% names(assignment)) {
        assignment$label_evidence_scope[rows] <- NA_character_
      }
      diagnostics$n_demoted <- diagnostics$n_demoted + length(demote)
    }
    family_rows[[target_index]] <- data.frame(
      family_id = family_id,
      outcome = outcome,
      n_pool = length(pool),
      n_kept = length(keep),
      n_demoted = length(demote),
      cluster_gap_log_bf = cluster_gap,
      min_member_cavity_log_bf = min_cavity,
      stringsAsFactors = FALSE
    )
  }
  diagnostics$families <- do.call(rbind, family_rows)
  list(assignment = assignment, diagnostics = diagnostics)
}


# Keep one canonical public assignment column layout. Besides normalizing
# aliases, keep the conflict block next to the other final-binding diagnostics
# regardless of which search route created it first.
.canonical_assign_cols <- function(assignment) {
  if (!"family_gap_log_score" %in% names(assignment)) {
    source_name <- intersect(c("confidence", "family_gap_log_bf"), names(assignment))
    if (length(source_name)) {
      names(assignment)[names(assignment) == source_name[[1L]]] <- "family_gap_log_score"
    } else {
      assignment$family_gap_log_score <- rep(NA_real_, nrow(assignment))
    }
  }
  # The published assignment table keeps one evidence name per quantity and
  # drops the duplicated aliases. Route-specific fields follow the published
  # dictionary; additional diagnostics retain their relative order afterward.
  dropped <- c(
    "top1_conditional_log_bf", "top2_conditional_log_bf",
    "score", "evidence_score", "confidence", "family_gap_log_bf",
    "known_vs_unknown_llr", "unknown_margin", "parent_support",
    "ref_sib_support", "known_vs_unknown_log_bf"
  )
  assignment <- assignment[, setdiff(names(assignment), dropped), drop = FALSE]
  published <- .assignment_dictionary_columns()
  assignment[, c(
    intersect(published, names(assignment)),
    setdiff(names(assignment), published)
  ), drop = FALSE]
}

.canonical_topk_cols <- function(topk) {
  if (is.null(topk)) {
    return(NULL)
  }
  topk[, setdiff(names(topk), "conditional_log_bf"), drop = FALSE]
}


.cluster_self_only_stage <- function(assignment, genotype, parent_entries,
                                          ref_sib_table, reference_check,
                                          predictive, conditional_score_mat,
                                          conflict_mat, conflict_effective_mat,
                                          effective_mat, reference_family_table,
                                          error_rate, population_af,
                                          ref_sib_contamination,
                                          tau_known_bf, tau_relation_bf,
                                          min_effective_markers, max_conflict,
                                          min_tests = .cso_min_tests_default) {
  assignment$label_evidence_scope <- .check_label_scope(
    assignment$assigned_family,
    reference_check
  )
  assignment$no_indirect_parentage_evidence <- NA
  diagnostics <- list(
    enabled = TRUE,
    min_cluster_tests = min_tests,
    tau_pair_log_bf = .cso_tau_pair,
    n_target_families = 0L,
    n_assigned = 0L,
    families = .cso_family_frame(),
    members = .cso_member_frame()
  )
  if (is.null(reference_check)) {
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  targets <- .cluster_tier_targets(
    reference_check = reference_check,
    ref_sib_table = ref_sib_table,
    scored_family_ids = colnames(conditional_score_mat)
  )
  reject_pool <- assignment$individual_id[assignment$status == "REJECT"]
  if (length(targets) == 0L || length(reject_pool) == 0L) {
    diagnostics$n_target_families <- length(targets)
    return(list(assignment = assignment, diagnostics = diagnostics))
  }
  check_params <- reference_check$params
  sibling_static <- .sibling_static_thunk(
    n_marker = ncol(genotype),
    marker_id = colnames(genotype),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination
  )
  competitor_ids <- .cso_competitor_ids(
    colnames(conditional_score_mat),
    predictive$node_type
  )
  claimed <- character(0)
  family_rows <- vector("list", length(targets))
  member_rows <- list()
  # Every target competes for the same reject pool. Forming all clusters first
  # keeps the tier independent of the reference check table's row order: a test that two
  # single-reference-sibling families can both claim is genuine ambiguity, so neither
  # family may absorb it (the same rule insurance 2 already applies to
  # registered competitors).
  clusters <- lapply(targets, function(target) {
    .cso_form_cluster(
      genotype = genotype,
      ref_sib_id = target$ref_sib_id,
      pool = reject_pool,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
      max_bundle_states = check_params$max_bundle_states,
      min_effective_markers = min_effective_markers,
      min_tests = min_tests,
      static = sibling_static
    )
  })
  contested <- .cso_contested_members(clusters)
  for (target_index in seq_along(targets)) {
    target <- targets[[target_index]]
    cluster <- clusters[[target_index]]
    outcome <- cluster$outcome
    members <- cluster$members
    competitors <- NA_character_
    indirect_status <- "NOT_EVALUATED"
    indirect_detail <- NA_character_
    if (is.null(outcome) && any(members %in% contested)) {
      outcome <- "COMPETING_CLUSTER_TARGET"
      competitors <- .cso_rival_targets(
        targets, clusters, target_index, members
      )
    }
    if (is.null(outcome)) {
      hit <- .cso_competitor_check(
        member_ids = members,
        competitor_ids = competitor_ids,
        predictive = predictive,
        conditional_score_mat = conditional_score_mat,
        conflict_mat = conflict_mat,
        conflict_effective_mat = conflict_effective_mat,
        effective_mat = effective_mat,
        reference_family_table = reference_family_table,
        tau_known_bf = tau_known_bf,
        tau_relation_bf = tau_relation_bf,
        min_effective_markers = min_effective_markers,
        max_conflict = max_conflict
      )
      if (length(hit) > 0L) {
        outcome <- "COMPETING_FAMILY"
        competitors <- paste(hit, collapse = "|")
      }
    }
    if (is.null(outcome)) {
      indirect <- .cso_indirect_parentage(
        family_id = target$family_id,
        cluster_ids = c(target$ref_sib_id, members),
        parent_entries = parent_entries,
        reference_check = reference_check,
        genotype = genotype,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = check_params$ref_sib_mislabel_prior,
        max_bundle_states = check_params$max_bundle_states,
        static = sibling_static,
        tau_relation_bf = tau_relation_bf,
        min_effective_markers = min_effective_markers
      )
      indirect_status <- indirect$status
      indirect_detail <- indirect$detail
      if (identical(indirect$status, "CONTRADICTED")) {
        outcome <- "INDIRECT_PARENTAGE_CONTRADICTED"
      }
    }
    if (is.null(outcome)) {
      outcome <- "ASSIGNED"
      rows <- match(members, assignment$individual_id)
      member_rows[[target$family_id]] <- data.frame(
        individual_id = members,
        family_id = target$family_id,
        original_reject_reason = assignment$reject_reason[rows],
        stringsAsFactors = FALSE
      )
      assignment$status[rows] <- "ASSIGNED"
      assignment$assigned_family[rows] <- target$family_id
      assignment$reject_reason[rows] <- ""
      assignment$label_evidence_scope[rows] <- "CLUSTER_SELF_ONLY"
      assignment$no_indirect_parentage_evidence[rows] <-
        identical(indirect_status, "NOT_AVAILABLE")
      claimed <- c(claimed, members)
    }
    family_rows[[target_index]] <- data.frame(
      family_id = target$family_id,
      ref_sib_id = target$ref_sib_id,
      ref_sib_status = target$ref_sib_status,
      n_reject_pool = length(reject_pool),
      n_ref_sib_consistent = cluster$n_ref_sib_consistent,
      n_cluster_tests = length(members),
      cluster_gap_log_bf = cluster$cluster_gap_log_bf,
      min_member_cavity_log_bf = cluster$min_member_cavity_log_bf,
      min_member_cavity_fs_vs_hs_log_bf =
        cluster$min_member_cavity_fs_vs_hs_log_bf,
      competing_families = competitors,
      indirect_parentage = indirect_status,
      indirect_detail = indirect_detail,
      outcome = outcome,
      stringsAsFactors = FALSE
    )
  }
  diagnostics$n_target_families <- length(targets)
  diagnostics$n_assigned <- length(claimed)
  diagnostics$families <- do.call(rbind, family_rows)
  if (length(member_rows) > 0L) {
    diagnostics$members <- do.call(rbind, member_rows)
  }
  if (length(claimed) > 0L) {
    cli::cli_alert_info(sprintf(
      "CLUSTER_SELF_ONLY tier: %d test(s) assigned to %d single-reference-sibling family(ies) (%s).",
      length(claimed),
      length(targets),
      "label evidence not genetically verified"
    ))
  }
  list(assignment = assignment, diagnostics = diagnostics)
}

# Ordinary assignments inherit the frozen reference check's family-level label scope;
# REJECT rows and families without a reference check scope stay `NA`.
.check_label_scope <- function(assigned_family, reference_check) {
  out <- rep(NA_character_, length(assigned_family))
  if (is.null(reference_check)) {
    return(out)
  }
  families <- reference_check$families
  if (!"label_evidence_scope" %in% names(families)) {
    return(out)
  }
  scope <- stats::setNames(families$label_evidence_scope, families$family_id)
  matched <- unname(scope[assigned_family])
  replace <- !is.na(matched)
  out[replace] <- matched[replace]
  out
}

# Tier targets: frozen `0P+1O` families with insufficient checked information,
# no usable parents, no assignment readiness, an identifiable family set, no
# scored column, and exactly one recorded reference sibling that is ref_check-safe.
.cluster_tier_targets <- function(reference_check, ref_sib_table,
                                       scored_family_ids) {
  families <- reference_check$families
  ref_sib_status <- stats::setNames(
    reference_check$ref_sibs$status,
    reference_check$ref_sibs$individual_id
  )
  targets <- vector("list", nrow(families))
  for (index in seq_len(nrow(families))) {
    row <- families[index, ]
    if (!.cso_target_eligible(row, scored_family_ids)) {
      next
    }
    ref_sib_id <- ref_sib_table$individual_id[ref_sib_table$family_id == row$family_id]
    if (length(ref_sib_id) != 1L) {
      next
    }
    status <- unname(ref_sib_status[ref_sib_id])
    if (length(status) == 0L || is.na(status) ||
          !status %in% .safe_ref_sib_status) {
      next
    }
    targets[[index]] <- list(
      family_id = row$family_id,
      ref_sib_id = ref_sib_id,
      ref_sib_status = status
    )
  }
  Filter(Negate(is.null), targets)
}

.cso_target_eligible <- function(row, scored_family_ids) {
  composition <- row$reference_composition
  if (is.na(composition) || composition != "0P+1O") {
    return(FALSE)
  }
  if (is.na(row$status) || row$status != "INSUFFICIENT_INFORMATION") {
    return(FALSE)
  }
  if (isTRUE(row$assignment_ready) || !isTRUE(row$n_usable_parents == 0L)) {
    return(FALSE)
  }
  isTRUE(row$family_identifiable) && !row$family_id %in% scored_family_ids
}

# Registered-family competitors only: X nodes are unregistered crosses by
# design, and a winning L node already removes the member from the REJECT pool.
.cso_competitor_ids <- function(scored_family_ids, node_type) {
  if (length(scored_family_ids) == 0L) {
    return(character(0))
  }
  resolved <- rep("registered_cross", length(scored_family_ids))
  if (!is.null(node_type)) {
    type <- unname(node_type[scored_family_ids])
    type[is.na(type)] <- "registered_cross"
    resolved <- type
  }
  scored_family_ids[resolved == "registered_cross"]
}

# Tests that more than one 0P+1O target would absorb. Only clusters that pass
# their own formation checks can stake a claim, so a rejected cluster never
# blocks a healthy one.
.cso_contested_members <- function(clusters) {
  claims <- lapply(clusters, function(cluster) {
    if (!is.null(cluster$outcome)) {
      return(character(0))
    }
    cluster$members
  })
  claims <- unlist(claims, use.names = FALSE)
  if (length(claims) == 0L) {
    return(character(0))
  }
  counts <- table(claims)
  names(counts)[counts > 1L]
}

# Family identifiers of the other targets claiming any of `members`.
.cso_rival_targets <- function(targets, clusters, target_index, members) {
  rivals <- vapply(seq_along(targets), function(index) {
    if (index == target_index || !is.null(clusters[[index]]$outcome)) {
      return(NA_character_)
    }
    if (!any(clusters[[index]]$members %in% members)) {
      return(NA_character_)
    }
    targets[[index]]$family_id
  }, character(1))
  rivals <- sort(unique(rivals[!is.na(rivals)]))
  if (length(rivals) == 0L) {
    return(NA_character_)
  }
  paste(rivals, collapse = "|")
}

# Insurance 1 reference-sibling screen: 0P+1O family predictive evidence of every REJECT
# test against the family reference sibling (full-sib versus unrelated log Bayes factor),
# scored by the reference check's formal relationship oracle. The half-sib alternative is
# deliberately left to the cluster-level leave-one-out check below: pairwise
# full-sib-versus-half-sib gaps have a thick left tail on real panels (4 of 23
# J055-reference-sibling pairs fall below log(100) despite overwhelming cluster evidence),
# while full-sib-versus-unrelated separates cleanly.
.cluster_ref_sib_screen <- function(genotype, ref_sib_id, pool, population_af,
                                        error_rate, ref_sib_contamination,
                                        ref_sib_mislabel_prior, max_bundle_states,
                                        min_effective_markers, static = NULL) {
  pass <- rep(FALSE, length(pool))
  gap <- stats::setNames(rep(NA_real_, length(pool)), pool)
  for (index in seq_along(pool)) {
    relation <- .cluster_pair_relation(
      genotype = genotype,
      left_id = ref_sib_id,
      right_id = pool[[index]],
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_bundle_states = max_bundle_states,
      static = static
    )
    if (!isTRUE(relation$exceeded)) {
      gap[[index]] <- relation$full_sib$loglik - relation$score[["unrelated"]]
      pass[[index]] <- is.finite(gap[[index]]) &&
        gap[[index]] >= .cso_tau_pair &&
        relation$full_sib$effective >= min_effective_markers
    }
  }
  list(pass = pass, gap = gap)
}

# Cluster formation: reference-sibling-consistent candidates plus iterative cluster-level
# quality control. Every retained member (reference sibling included) must carry
# leave-one-out full-sib evidence against the rest of the cluster, both versus
# the unrelated background and versus the shared-single-parent alternative.
.cso_form_cluster <- function(genotype, ref_sib_id, pool, population_af,
                                   error_rate, ref_sib_contamination,
                                   ref_sib_mislabel_prior, max_bundle_states,
                                   min_effective_markers,
                                   min_tests = .cso_min_tests_default,
                                   static = NULL) {
  screened <- .cluster_ref_sib_screen(
    genotype = genotype,
    ref_sib_id = ref_sib_id,
    pool = pool,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    min_effective_markers = min_effective_markers,
    static = static
  )
  candidates <- sort(pool[screened$pass])
  out <- list(
    outcome = NULL,
    members = character(0),
    n_ref_sib_consistent = length(candidates),
    cluster_gap_log_bf = NA_real_,
    min_member_cavity_log_bf = NA_real_,
    min_member_cavity_fs_vs_hs_log_bf = NA_real_
  )
  if (length(candidates) < min_tests) {
    out$outcome <- "CLUSTER_TOO_SMALL"
    return(out)
  }
  evidence <- .cso_cluster_evidence(
    genotype = genotype,
    ref_sib_id = ref_sib_id,
    candidate_ids = candidates,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    min_effective_markers = min_effective_markers,
    min_tests = min_tests,
    static = static
  )
  out$members <- evidence$members
  out$cluster_gap_log_bf <- evidence$cluster_gap_log_bf
  out$min_member_cavity_log_bf <- evidence$min_member_cavity_log_bf
  out$min_member_cavity_fs_vs_hs_log_bf <-
    evidence$min_member_cavity_fs_vs_hs_log_bf
  if (!evidence$pass) {
    out$members <- character(0)
    out$outcome <- "CLUSTER_EVIDENCE_BELOW_THRESHOLD"
  }
  out
}

# Iterative cluster quality control: recompute the joint full-sib/half-sib/
# unrelated evidence after dropping the weakest leave-one-out test (the reference sibling
# is never dropped). Passes only when the cluster gap and every member's
# leave-one-out Bayes factors all clear the frozen Stage S eligibility scale.
.cso_cluster_evidence <- function(genotype, ref_sib_id, candidate_ids,
                                       population_af, error_rate,
                                       ref_sib_contamination,
                                       min_effective_markers,
                                       min_tests = .cso_min_tests_default,
                                       static = NULL) {
  members <- c(ref_sib_id, candidate_ids)
  repeat {
    scores <- .cso_cluster_scores(
      genotype, members, population_af, error_rate, ref_sib_contamination,
      cavity = TRUE, static = static
    )
    cavity <- .cso_member_cavity(
      genotype, members, scores, population_af, error_rate, ref_sib_contamination
    )
    gap_pass <- is.finite(scores$cluster_gap_log_bf) &&
      scores$cluster_gap_log_bf >= .cso_tau_pair &&
      scores$effective_marker_count >= min_effective_markers
    cavity_pass <- is.finite(cavity$fs_vs_u) & cavity$fs_vs_u >= .cso_tau_pair &
      is.finite(cavity$fs_vs_hs) & cavity$fs_vs_hs >= .cso_tau_pair
    if (gap_pass && all(cavity_pass)) {
      return(list(
        pass = length(members) - 1L >= min_tests,
        members = setdiff(members, ref_sib_id),
        cluster_gap_log_bf = scores$cluster_gap_log_bf,
        min_member_cavity_log_bf = min(cavity$fs_vs_u),
        min_member_cavity_fs_vs_hs_log_bf = min(cavity$fs_vs_hs)
      ))
    }
    failed <- !cavity_pass
    if (!gap_pass || isTRUE(failed[[ref_sib_id]]) ||
          length(members) - 2L < min_tests) {
      return(list(
        pass = FALSE,
        members = character(0),
        cluster_gap_log_bf = scores$cluster_gap_log_bf,
        min_member_cavity_log_bf = min(cavity$fs_vs_u),
        min_member_cavity_fs_vs_hs_log_bf = min(cavity$fs_vs_hs)
      ))
    }
    drop <- .cso_weakest_member(names(cavity$fs_vs_u)[failed], cavity)
    members <- setdiff(members, drop)
  }
}

# Weakest failing member: lowest full-sib-versus-half-sib leave-one-out Bayes
# factor, then lowest full-sib-versus-unrelated, then ID order.
.cso_weakest_member <- function(failed_ids, cavity) {
  scored <- order(
    cavity$fs_vs_hs[failed_ids],
    cavity$fs_vs_u[failed_ids],
    failed_ids
  )
  failed_ids[scored[[1L]]]
}

# Joint cluster log-likelihoods under one latent parental pair (full sib), one
# latent shared parent (half sib), and the unrelated background, reusing the
# reference check's formal shared-offspring kernels.
.cso_cluster_scores <- function(genotype, member_ids, population_af,
                                     error_rate, ref_sib_contamination,
                                     cavity = FALSE, static = NULL) {
  weight <- rep(1, length(member_ids))
  full <- .shared_offspring_loglik(
    genotype = genotype,
    child_ids = member_ids,
    child_weight = weight,
    sire_geno = NULL,
    dam_geno = NULL,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    cavity = cavity,
    static = static
  )
  half <- .shared_parent_loglik(
    genotype = genotype,
    child_ids = member_ids,
    child_weight = weight,
    shared_parent_geno = NULL,
    shared_role = "sire",
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    cavity = cavity,
    static = static
  )
  unrelated <- sum(vapply(member_ids, function(individual_id) {
    .background_loglik(
      genotype[individual_id, ],
      population_af,
      error_rate
    )
  }, numeric(1)))
  list(
    full_sib_loglik = full$loglik,
    half_sib_loglik = half$loglik,
    unrelated_loglik = unrelated,
    cluster_gap_log_bf = full$loglik - max(half$loglik, unrelated),
    effective_marker_count = full$effective,
    full_sib_cavity_loglik = full$cavity_loglik,
    half_sib_cavity_loglik = half$cavity_loglik
  )
}

# Per-member leave-one-out Bayes factors: the member's marginal full-sib
# contribution against the unrelated background and against the shared
# single-parent alternative. The leave-one-out logliks come from the kernels'
# additive joint log state, so no cluster score is recomputed per member.
.cso_member_cavity <- function(genotype, member_ids, scores, population_af,
                                    error_rate, ref_sib_contamination) {
  fs_contrib <- scores$full_sib_loglik - scores$full_sib_cavity_loglik
  hs_contrib <- scores$half_sib_loglik - scores$half_sib_cavity_loglik
  background <- vapply(member_ids, function(individual_id) {
    .background_loglik(
      genotype[individual_id, ],
      population_af,
      error_rate
    )
  }, numeric(1))
  list(
    fs_vs_u = stats::setNames(fs_contrib - background, member_ids),
    fs_vs_hs = stats::setNames(fs_contrib - hs_contrib, member_ids)
  )
}

# Insurance 2 wrapper: registered families whose per-cell formal gates pass
# for at least one cluster member.
.cso_competitor_check <- function(member_ids, competitor_ids, predictive,
                                       conditional_score_mat, conflict_mat,
                                       conflict_effective_mat, effective_mat,
                                       reference_family_table, tau_known_bf,
                                       tau_relation_bf, min_effective_markers,
                                       max_conflict) {
  if (length(competitor_ids) == 0L) {
    return(character(0))
  }
  claim <- .registered_claim_matrix(
    member_ids = member_ids,
    competitor_ids = competitor_ids,
    predictive = predictive,
    conditional_score_mat = conditional_score_mat,
    conflict_mat = conflict_mat,
    conflict_effective_mat = conflict_effective_mat,
    effective_mat = effective_mat,
    reference_family_table = reference_family_table,
    tau_known_bf = tau_known_bf,
    tau_relation_bf = tau_relation_bf,
    min_effective_markers = min_effective_markers,
    max_conflict = max_conflict
  )
  colnames(claim)[colSums(claim) > 0L]
}

# Insurance 2: per-cell formal gates for every cluster member against every
# registered competitor family. The family gap is a between-candidate decision
# quantity and is deliberately excluded (consistent with the `G0` envelope);
# non-identifiable families still count as competitors when the genetic gates
# pass, because an ambiguous registered duplicate is a real claimant.
.registered_claim_matrix <- function(member_ids, competitor_ids, predictive,
                                          conditional_score_mat, conflict_mat,
                                          conflict_effective_mat, effective_mat,
                                          reference_family_table, tau_known_bf,
                                          tau_relation_bf, min_effective_markers,
                                          max_conflict) {
  table_index <- match(competitor_ids, reference_family_table$family_id)
  ready <- reference_family_table$assignment_ready[table_index]
  ready[is.na(ready)] <- FALSE
  conditional <- conditional_score_mat[member_ids, competitor_ids, drop = FALSE]
  effective <- effective_mat[member_ids, competitor_ids, drop = FALSE]
  relation_gap <- predictive$relation_gap_matrix[member_ids, competitor_ids, drop = FALSE]
  relationship_effective <- predictive$relationship_effective_marker_count[
    member_ids,
    competitor_ids,
    drop = FALSE
  ]
  conflict <- conflict_mat[member_ids, competitor_ids, drop = FALSE]
  conflict_effective <- conflict_effective_mat[member_ids, competitor_ids, drop = FALSE]
  tolerance <- .relationship_tolerance(
    predictive$predictive_loglik_matrix[member_ids, competitor_ids, drop = FALSE],
    predictive$relationship_alternative_loglik[member_ids]
  )
  known_pass <- !is.na(conditional) & conditional >= tau_known_bf
  effective_pass <- !is.na(effective) & effective >= min_effective_markers
  relation_pass <- !is.na(relation_gap) & is.finite(relation_gap) &
    !is.na(relationship_effective) & relationship_effective >= min_effective_markers &
    abs(relation_gap) > tolerance & relation_gap >= tau_relation_bf
  conflict_block <- .conflict_over_limit( # nolint: object_usage_linter. # Defined in scoring.R.
    conflict,
    conflict_effective,
    min_effective_markers,
    max_conflict
  )
  claim <- known_pass & effective_pass & relation_pass & !conflict_block
  sweep(claim, 2L, ready, `&`)
}

# Insurance 3: recorded sire/dam IDs (possibly `NA`) of the target family with
# ref_check-safe reference-sibling offspring in other registered families (same-role sharing)
# must be pairwise full-sib-or-half-sib consistent with every cluster member.
.cso_indirect_parentage <- function(family_id, cluster_ids,
                                             parent_entries, reference_check,
                                             genotype, population_af, error_rate,
                                             ref_sib_contamination,
                                             ref_sib_mislabel_prior,
                                             max_bundle_states, tau_relation_bf,
                                             min_effective_markers, static = NULL) {
  entry <- parent_entries[[family_id]]
  recorded <- c(
    if (!is.null(entry) && .has_id(entry$sire_id)) c(sire = entry$sire_id),
    if (!is.null(entry) && .has_id(entry$dam_id)) c(dam = entry$dam_id)
  )
  not_available <- list(
    status = "NOT_AVAILABLE",
    detail = NA_character_,
    offspring_families = NA_character_
  )
  if (length(recorded) == 0L) {
    return(not_available)
  }
  any_offspring <- FALSE
  checked_families <- character(0)
  for (role in names(recorded)) {
    check <- .cso_role_offspring_check(
      family_id = family_id,
      role = role,
      parent_id = recorded[[role]],
      cluster_ids = cluster_ids,
      parent_entries = parent_entries,
      reference_check = reference_check,
      genotype = genotype,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_bundle_states = max_bundle_states,
      tau_relation_bf = tau_relation_bf,
      min_effective_markers = min_effective_markers,
      static = static
    )
    if (identical(check$status, "CONTRADICTED")) {
      return(list(
        status = "CONTRADICTED",
        detail = check$detail,
        offspring_families = paste(
          unique(c(checked_families, check$families)),
          collapse = "|"
        )
      ))
    }
    if (identical(check$status, "CONSISTENT")) {
      any_offspring <- TRUE
      checked_families <- c(checked_families, check$families)
    }
  }
  if (!any_offspring) {
    return(not_available)
  }
  list(
    status = "CONSISTENT",
    detail = NA_character_,
    offspring_families = paste(unique(checked_families), collapse = "|")
  )
}

# One recorded parent's ref_check-safe reference-sibling offspring in other registered
# families (same role), checked pairwise against every cluster member.
.cso_role_offspring_check <- function(family_id, role, parent_id,
                                           cluster_ids, parent_entries,
                                           reference_check, genotype,
                                           population_af, error_rate,
                                           ref_sib_contamination,
                                           ref_sib_mislabel_prior,
                                           max_bundle_states, tau_relation_bf,
                                           min_effective_markers, static = NULL) {
  id_field <- paste0(role, "_id")
  sharing <- names(parent_entries)[vapply(parent_entries, function(candidate) {
    .has_id(candidate[[id_field]]) &&
      identical(candidate[[id_field]], parent_id)
  }, logical(1))]
  sharing <- setdiff(sharing, family_id)
  no_offspring <- list(
    status = "NO_OFFSPRING",
    families = character(0),
    detail = NA_character_
  )
  if (length(sharing) == 0L) {
    return(no_offspring)
  }
  ref_sib_check <- reference_check$ref_sibs
  offspring <- ref_sib_check$individual_id[
    ref_sib_check$recorded_family %in% sharing &
      ref_sib_check$status %in% .safe_ref_sib_status
  ]
  if (length(offspring) == 0L) {
    return(no_offspring)
  }
  for (offspring_id in offspring) {
    for (member_id in cluster_ids) {
      relation <- .cluster_pair_relation(
        genotype = genotype,
        left_id = offspring_id,
        right_id = member_id,
        population_af = population_af,
        error_rate = error_rate,
        ref_sib_contamination = ref_sib_contamination,
        ref_sib_mislabel_prior = ref_sib_mislabel_prior,
        max_bundle_states = max_bundle_states,
        static = static
      )
      if (!.pair_half_sib_pass(
        relation,
        tau_relation_bf,
        min_effective_markers
      )) {
        return(list(
          status = "CONTRADICTED",
          families = sharing,
          detail = paste0(
            role, "=", parent_id,
            ";offspring=", offspring_id,
            ";member=", member_id,
            ";offspring_families=", paste(sharing, collapse = "|")
          )
        ))
      }
    }
  }
  list(status = "CONSISTENT", families = sharing, detail = NA_character_)
}

# Pairwise relationship scoring reuses the reference check's formal relationship oracle
# (full_sib/half_sib/split/unrelated posterior-predictive comparison); no new
# empirical score is introduced for the tier.
.cluster_pair_relation <- function(genotype, left_id, right_id,
                                        population_af, error_rate,
                                        ref_sib_contamination,
                                        ref_sib_mislabel_prior,
                                        max_bundle_states, static = NULL) {
  .bundle_relation_oracle(
    genotype = genotype,
    child_ids = c(left_id, right_id),
    child_weight = c(1, 1),
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    static = static
  )
}

.pair_half_sib_pass <- function(relation, tau_relation_bf,
                                     min_effective_markers) {
  !isTRUE(relation$exceeded) &&
    relation$best_relationship %in% c("full_sib", "half_sib") &&
    is.finite(relation$relationship_gap) &&
    relation$relationship_gap >= tau_relation_bf &&
    relation$effective >= min_effective_markers
}

.cso_family_frame <- function() {
  data.frame(
    family_id = character(0),
    ref_sib_id = character(0),
    ref_sib_status = character(0),
    n_reject_pool = integer(0),
    n_ref_sib_consistent = integer(0),
    n_cluster_tests = integer(0),
    cluster_gap_log_bf = numeric(0),
    min_member_cavity_log_bf = numeric(0),
    min_member_cavity_fs_vs_hs_log_bf = numeric(0),
    competing_families = character(0),
    indirect_parentage = character(0),
    indirect_detail = character(0),
    outcome = character(0),
    stringsAsFactors = FALSE
  )
}

.cso_member_frame <- function() {
  data.frame(
    individual_id = character(0),
    family_id = character(0),
    original_reject_reason = character(0),
    stringsAsFactors = FALSE
  )
}
