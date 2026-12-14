# ============================================================================
# latent_parent_nodes.R — Latent-parent node competition
# ============================================================================
#
# Owns L-node construction, family input and reference-sibling slices, latent
# alternatives, reference rows, finalize and attach. Public workflow remains
# in assign.R.

# ============================================================================
# Latent-parent (L) node competition inside `assign_families()` (design §4.6.2)
# ============================================================================
# L_*,d / L_s,* nodes are built from the frozen reference check's
# `PROVISIONAL_PARENT_PAIR` rows for 0P families: exactly one typed parent
# (corrected BF > 0), the other side marginalised by the frozen population
# prior, and the 0P family's scoring reference siblings as the sibling cluster. Each
# node is numerically a 1P+kO family model scored with the same
# posterior-predictive/BF kernel as registered families; it joins top-k and
# the gap denominator but can only surface a provisional assignment bound to
# its 0P family (`assigned_node_type = "latent_parent"`), never a new
# business label. L nodes are single-parent nodes: their own half-sib
# alternative is structurally degenerate
# (`relation_gate_scope = "SINGLE_PARENT_DEGENERATE_EXEMPT"`), they enter the
# shared-parent resolution set on both sides, and — as provisional edges —
# they never supply topology exemptions. The sibling cluster does not depend
# on the source family's scoring eligibility: when the source 0P family stays
# out of scoring (R3f: 0P+1O/2O), its safe reference siblings are read from the raw
# reference-sibling records with the same ref_check trust weights.

.assign_latent_setup <- function(candidate_parents, genotype,
                                      reference_check, parent_entries,
                                      scoring_ref_sibs,
                                      raw_ref_sibs = NULL,
                                      predictive, mode_table,
                                      reference_family_table, prior,
                                      test_ids, error_rate, population_af,
                                      ref_sib_contamination, backend,
                                      mating_system, n_cores = 1L,
                                      x_state = NULL) {
  if (is.null(candidate_parents) || is.null(reference_check)) {
    return(NULL)
  }
  nodes <- .latent_node_table(reference_check$provisional_parent_pairs)
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  # In the bounded layout the X columns are absent from `predictive`, but an
  # L node ID must not collide with one: both would end up in the same
  # decision row. `node_type` carries every X ID in both layouts.
  existing_ids <- unique(c(
    colnames(predictive$log_bf_matrix),
    names(predictive$node_type)
  ))
  collision <- intersect(nodes$node_id, existing_ids)
  if (length(collision) > 0L) {
    cli::cli_abort(c(
      "Latent-parent node IDs collide with existing candidate IDs.",
      "x" = "Colliding: {.val {collision}}"
    ))
  }
  built <- .latent_family_input(
    nodes = nodes,
    genotype = genotype,
    candidate_parents = candidate_parents,
    scoring_ref_sibs = scoring_ref_sibs,
    raw_ref_sibs = raw_ref_sibs,
    reference_check = reference_check
  )
  nodes <- built$nodes
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  scored <- tryCatch(
    .family_predictive_scores(
      genotype = genotype,
      parents = built$parents,
      ref_sibs = built$ref_sibs,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      ref_sib_contamination = ref_sib_contamination,
      backend = backend,
      n_cores = n_cores
    ),
    error = function(e) {
      if (grepl(
        "family-specific marker evidence",
        conditionMessage(e),
        fixed = TRUE
      )) {
        return(NULL)
      }
      stop(e)
    }
  )
  if (is.null(scored)) {
    return(NULL)
  }
  supported <- colnames(scored$log_bf_matrix)
  nodes <- nodes[nodes$node_id %in% supported, , drop = FALSE]
  if (nrow(nodes) == 0L) {
    return(NULL)
  }
  latent_ids <- nodes$node_id
  n_l <- length(latent_ids)
  latent_mode_rows <- mode_table[rep.int(1L, n_l), , drop = FALSE]
  latent_mode_rows$family_id <- latent_ids
  latent_mode_rows$has_sire <- nodes$known_role == "sire"
  latent_mode_rows$has_dam <- nodes$known_role == "dam"
  latent_mode_rows$n_known_parents <- 1L
  latent_mode_rows$n_ref_sibs <- nodes$n_ref_sibs
  latent_mode_rows$mode <- "duo_ref_sib"
  latent_reference_rows <- .latent_reference_rows(
    reference_family_table,
    nodes
  )
  all_ids <- c(
    colnames(predictive$predictive_loglik_matrix),
    if (is.null(x_state)) character(0) else x_state$x_ids,
    latent_ids
  )
  topology <- .relationship_topology(
    family_ids = all_ids,
    mode_table = rbind(mode_table, latent_mode_rows),
    parent_entries = parent_entries,
    mating_system = mating_system
  )
  alternative <- .latent_alternative(
    predictive = predictive,
    latent_scores = scored,
    latent_nodes = nodes,
    include_named_fs = isTRUE(mating_system$allow_sire_reuse) ||
      isTRUE(mating_system$allow_dam_reuse),
    x_state = x_state,
    topology = topology,
    family_ids = all_ids,
    reference_family_table = rbind(reference_family_table, latent_reference_rows)
  )
  tile <- function(values) {
    matrix(
      values,
      nrow = length(test_ids),
      ncol = n_l,
      dimnames = list(test_ids, latent_ids)
    )
  }

  predictive$log_bf_matrix <- cbind(
    predictive$log_bf_matrix,
    scored$log_bf_matrix[, latent_ids, drop = FALSE]
  )
  predictive$predictive_loglik_matrix <- cbind(
    predictive$predictive_loglik_matrix,
    scored$predictive_loglik_matrix[, latent_ids, drop = FALSE]
  )
  predictive$paternal_half_sib_loglik_matrix <- cbind(
    predictive$paternal_half_sib_loglik_matrix,
    scored$paternal_half_sib_loglik_matrix[, latent_ids, drop = FALSE]
  )
  predictive$maternal_half_sib_loglik_matrix <- cbind(
    predictive$maternal_half_sib_loglik_matrix,
    scored$maternal_half_sib_loglik_matrix[, latent_ids, drop = FALSE]
  )
  target_ids <- colnames(alternative$relation_gap)
  predictive$relation_gap_matrix <- cbind(
    predictive$relation_gap_matrix,
    alternative$relation_gap[, latent_ids, drop = FALSE]
  )
  predictive$relationship_alternative_loglik <- cbind(
    predictive$relationship_alternative_loglik,
    alternative$alternative_loglik[, latent_ids, drop = FALSE]
  )
  predictive$top_alternative_relationship <- cbind(
    predictive$top_alternative_relationship,
    alternative$relationship[, latent_ids, drop = FALSE]
  )
  predictive$top_alternative_family <- cbind(
    predictive$top_alternative_family,
    alternative$family_id[, latent_ids, drop = FALSE]
  )
  predictive$relation_gap_matrix[, target_ids] <- alternative$relation_gap
  predictive$relationship_alternative_loglik[, target_ids] <-
    alternative$alternative_loglik
  predictive$top_alternative_relationship[, target_ids] <- alternative$relationship
  predictive$top_alternative_family[, target_ids] <- alternative$family_id
  predictive$shared_parent_annotation <- cbind(
    predictive$shared_parent_annotation,
    tile(NA_character_)
  )
  predictive$effective_marker_count <- cbind(
    predictive$effective_marker_count,
    scored$effective_marker_count[, latent_ids, drop = FALSE]
  )
  predictive$relationship_effective_marker_count <- cbind(
    predictive$relationship_effective_marker_count,
    scored$relationship_effective_marker_count[, latent_ids, drop = FALSE]
  )
  predictive$relation_gate_scope <- c(
    predictive$relation_gate_scope,
    stats::setNames(
      rep.int("SINGLE_PARENT_DEGENERATE_EXEMPT", n_l),
      latent_ids
    )
  )
  node_type <- predictive$node_type
  if (is.null(node_type)) {
    node_type <- stats::setNames(
      rep.int("registered_cross", length(existing_ids)),
      existing_ids
    )
  }
  predictive$node_type <- c(
    node_type,
    stats::setNames(rep.int("latent_parent", n_l), latent_ids)
  )
  predictive$record_log_bf <- c(
    predictive$record_log_bf,
    stats::setNames(rep.int(NA_real_, n_l), latent_ids)
  )
  predictive$parent_support <- c(
    predictive$parent_support,
    stats::setNames(rep.int(1L, n_l), latent_ids)
  )
  predictive$ref_sib_support <- c(
    predictive$ref_sib_support,
    stats::setNames(nodes$n_ref_sibs, latent_ids)
  )
  reuse <- list(
    sire = isTRUE(mating_system$allow_sire_reuse),
    dam = isTRUE(mating_system$allow_dam_reuse)
  )
  resolution_parent <- ifelse(
    vapply(nodes$known_role, function(role) reuse[[role]], logical(1)),
    nodes$known_parent_id,
    NA_character_
  )
  predictive$resolution_parent_id <- c(
    predictive$resolution_parent_id,
    stats::setNames(resolution_parent, latent_ids)
  )
  predictive$resolution_role <- c(
    predictive$resolution_role,
    stats::setNames(
      ifelse(is.na(resolution_parent), NA_character_, nodes$known_role),
      latent_ids
    )
  )

  mode_class <- class(mode_table)
  mode_table <- rbind(mode_table, latent_mode_rows)
  class(mode_table) <- mode_class
  rownames(mode_table) <- NULL

  reference_class <- class(reference_family_table)
  reference_family_table <- rbind(reference_family_table, latent_reference_rows)
  class(reference_family_table) <- reference_class
  rownames(reference_family_table) <- NULL

  prior$family_log_odds <- c(
    prior$family_log_odds,
    stats::setNames(numeric(n_l), latent_ids)
  )

  list(
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    nodes = nodes,
    latent_ids = latent_ids
  )
}

.apply_latent_competition <- function(latent_competition, predictive,
                                           mode_table, reference_family_table,
                                           prior) {
  if (is.null(latent_competition)) {
    return(list(
      predictive = predictive,
      mode_table = mode_table,
      reference_family_table = reference_family_table,
      prior = prior
    ))
  }
  latent_competition[c(
    "predictive",
    "mode_table",
    "reference_family_table",
    "prior"
  )]
}

# Static v1 construction boundary: one L node per 0P family, only from a
# PROVISIONAL_PARENT_PAIR with corrected BF > 0 and exactly one typed parent.
.latent_node_table <- function(pairs) {
  empty <- data.frame(
    node_id = character(0),
    family_id = character(0),
    known_role = character(0),
    known_parent_id = character(0),
    corrected_log_bf = numeric(0),
    conflict_rate = numeric(0),
    n_examined = integer(0),
    n_ref_sibs = integer(0),
    stringsAsFactors = FALSE
  )
  if (is.null(pairs) || nrow(pairs) == 0L) {
    return(empty)
  }
  has_sire <- vapply(pairs$sire_id, .has_id, logical(1))
  has_dam <- vapply(pairs$dam_id, .has_id, logical(1))
  eligible <- pairs$status == "PROVISIONAL_PARENT_PAIR" &
    !is.na(pairs$corrected_log_bf) &
    is.finite(pairs$corrected_log_bf) &
    pairs$corrected_log_bf > 0 &
    (has_sire != has_dam)
  eligible[is.na(eligible)] <- FALSE
  pairs <- pairs[eligible, , drop = FALSE]
  if (nrow(pairs) == 0L) {
    return(empty)
  }
  pairs <- pairs[!duplicated(pairs$family_id), , drop = FALSE]
  known_role <- unname(ifelse(
    vapply(pairs$sire_id, .has_id, logical(1)),
    "sire",
    "dam"
  ))
  data.frame(
    node_id = paste0("LATENT:", unname(pairs$family_id)),
    family_id = unname(pairs$family_id),
    known_role = known_role,
    known_parent_id = unname(ifelse(
      known_role == "sire",
      pairs$sire_id,
      pairs$dam_id
    )),
    corrected_log_bf = unname(pairs$corrected_log_bf),
    conflict_rate = unname(pairs$conflict_rate),
    n_examined = as.integer(unname(pairs$n_examined)),
    n_ref_sibs = NA_integer_,
    stringsAsFactors = FALSE
  )
}

# Reference siblings for an L node's source family when the source family
# itself did not enter scoring (R3f: 0P+1O/2O stays registered-only). Mirrors
# the provisional reference-sibling weighting in `.provisional_ref_sibs`: safe
# ref_check statuses only, record weight scaled by the reference check trust
# responsibility.
.latent_ref_sib_slice <- function(family_id, raw_ref_sibs,
                                             reference_check) {
  empty <- raw_ref_sibs[FALSE, , drop = FALSE]
  if (is.null(raw_ref_sibs) || is.null(reference_check)) {
    return(empty)
  }
  rows <- raw_ref_sibs[raw_ref_sibs$family_id == family_id, , drop = FALSE]
  if (nrow(rows) == 0L) {
    return(empty)
  }
  check_ref_sibs <- reference_check$ref_sibs
  check_index <- match(rows$individual_id, check_ref_sibs$individual_id)
  status <- check_ref_sibs$status[check_index]
  safe <- !is.na(status) &
    status %in% c("CONFIRMED", "AMBIGUOUS", "INSUFFICIENT_INFORMATION")
  rows <- rows[safe, , drop = FALSE]
  if (nrow(rows) == 0L) {
    return(rows)
  }
  trust <- check_ref_sibs$responsibility[check_index[safe]]
  no_loo_family_evidence <- check_ref_sibs$effective_marker_count[
    check_index[safe]
  ] == 0L
  trust[no_loo_family_evidence] <- 1 - reference_check$params$ref_sib_mislabel_prior
  rows$weight <- rows$weight * trust
  rows[!is.na(rows$weight) & rows$weight > 0, , drop = FALSE]
}

# Build the synthetic 1P+kO family input for every L node: the known parent
# genotype (from `genotype`, falling back to the candidate catalog genotypes
# exactly like the reference check's search pools) and the 0P family's reference
# siblings with positive weight — from the scoring reference siblings when the
# source family entered scoring, otherwise from the raw records via
# `.latent_ref_sib_slice`.
# Nodes without a usable sibling cluster are dropped: a single-parent node
# without offspring evidence is `duo_no_ref_sib`, which
# §3.3 excludes from assignment.
.latent_family_input <- function(nodes, genotype, candidate_parents,
                                      scoring_ref_sibs, raw_ref_sibs = NULL,
                                      reference_check = NULL) {
  n_nodes <- nrow(nodes)
  keep <- rep(TRUE, n_nodes)
  ref_sib_slices <- vector("list", n_nodes)
  for (index in seq_len(n_nodes)) {
    source_in_scoring <- !is.null(scoring_ref_sibs) &&
      nodes$family_id[[index]] %in% scoring_ref_sibs$family_id
    if (source_in_scoring) {
      eff <- .effective_ref_sib_mask(scoring_ref_sibs, genotype) # nolint: object_usage_linter. # Cross-file helper.
      slice <- scoring_ref_sibs[
        scoring_ref_sibs$family_id == nodes$family_id[[index]] & eff,
        ,
        drop = FALSE
      ]
    } else {
      # The source 0P family may legitimately stay out of scoring (R3f); the
      # L node still reads its safe reference siblings with ref_check trust weights.
      slice <- .latent_ref_sib_slice(
        nodes$family_id[[index]],
        raw_ref_sibs,
        reference_check
      )
      if (!is.null(slice) && nrow(slice) > 0L) {
        slice <- slice[
          .effective_ref_sib_mask(slice, genotype), # nolint: object_usage_linter. # Cross-file helper.
          ,
          drop = FALSE
        ]
      }
    }
    if (is.null(slice) || nrow(slice) == 0L) {
      keep[[index]] <- FALSE
      next
    }
    slice$family_id <- nodes$node_id[[index]]
    ref_sib_slices[[index]] <- as.data.frame(slice, stringsAsFactors = FALSE)
    nodes$n_ref_sibs[[index]] <- nrow(slice)
  }
  candidate_geno <- attr(candidate_parents, "geno")
  parent_geno <- function(parent_id) {
    if (parent_id %in% rownames(genotype)) {
      return(.genotype_row(genotype, parent_id))
    }
    if (!parent_id %in% rownames(candidate_geno)) {
      cli::cli_abort(c(
        "Latent-parent node requires the known parent's genotype.",
        "x" = "Parent {.val {parent_id}} is in neither `genotype` nor the candidate catalog."
      ))
    }
    .genotype_row(candidate_geno, parent_id)
  }
  parents <- vector("list", n_nodes)
  for (index in seq_len(n_nodes)) {
    sire_id <- NA_character_
    dam_id <- NA_character_
    sire_geno <- NULL
    dam_geno <- NULL
    if (keep[[index]]) {
      if (nodes$known_role[[index]] == "sire") {
        sire_id <- nodes$known_parent_id[[index]]
        sire_geno <- parent_geno(sire_id)
      } else {
        dam_id <- nodes$known_parent_id[[index]]
        dam_geno <- parent_geno(dam_id)
      }
      if (
        !.has_genetic_evidence(sire_geno) && # nolint: object_usage_linter.
          !.has_genetic_evidence(dam_geno)
      ) {
        keep[[index]] <- FALSE
      }
    }
    parents[[index]] <- list(
      family_id = nodes$node_id[[index]],
      sire_id = sire_id,
      dam_id = dam_id,
      sire_geno = sire_geno,
      dam_geno = dam_geno
    )
  }
  names(parents) <- nodes$node_id
  ref_sibs <- do.call(rbind, ref_sib_slices[keep])
  list(
    parents = parents[keep],
    ref_sibs = ref_sibs,
    nodes = nodes[keep, , drop = FALSE]
  )
}

# The L node neither receives nor supplies registered-parent topology
# exemptions. Its own half-sib alternative and its source equivalence set's FS
# hypotheses stay excluded; other R, X and L hypotheses compete in original
# column order.
.latent_fs_excluded <- function(family_ids, latent_ids,
                                     reference_family_table) {
  excluded <- matrix(
    FALSE,
    nrow = length(family_ids),
    ncol = length(family_ids),
    dimnames = list(family_ids, family_ids)
  )
  equivalence <- stats::setNames(
    as.character(reference_family_table$equivalence_id),
    reference_family_table$family_id
  )
  target_equivalence <- equivalence[family_ids]
  latent_equivalence <- equivalence[latent_ids]
  for (target in seq_along(family_ids)) {
    same_latent <- !is.na(latent_equivalence) &
      !is.na(target_equivalence[[target]]) &
      latent_equivalence == target_equivalence[[target]]
    excluded[latent_ids[same_latent], target] <- TRUE
    if (family_ids[[target]] %in% latent_ids) {
      same_source <- !is.na(target_equivalence) &
        target_equivalence == target_equivalence[[target]]
      excluded[same_source, target] <- TRUE
    }
  }
  diag(excluded) <- TRUE
  excluded
}

.latent_alternative <- function(predictive, latent_scores, latent_nodes,
                                     include_named_fs, x_state = NULL,
                                     topology, family_ids,
                                     reference_family_table) {
  latent_ids <- colnames(latent_scores$predictive_loglik_matrix)
  topology$include_named_fs <- isTRUE(include_named_fs)
  topology$fs_excluded <- .latent_fs_excluded(
    family_ids = family_ids,
    latent_ids = latent_ids,
    reference_family_table = reference_family_table
  )
  if (!is.null(x_state)) {
    return(.latent_alt_bounded(
      predictive = predictive,
      latent_scores = latent_scores,
      include_named_fs = include_named_fs,
      x_state = x_state,
      topology = topology,
      family_ids = family_ids
    ))
  }
  full_sib <- cbind(
    predictive$predictive_loglik_matrix,
    latent_scores$predictive_loglik_matrix
  )[, family_ids, drop = FALSE]
  paternal <- cbind(
    predictive$paternal_half_sib_loglik_matrix,
    latent_scores$paternal_half_sib_loglik_matrix
  )[, family_ids, drop = FALSE]
  maternal <- cbind(
    predictive$maternal_half_sib_loglik_matrix,
    latent_scores$maternal_half_sib_loglik_matrix
  )[, family_ids, drop = FALSE]
  alternative <- .topology_alternative(
    full_sib_loglik = full_sib,
    paternal_half_sib_loglik = paternal,
    maternal_half_sib_loglik = maternal,
    unknown_loglik = predictive$background_loglik,
    topology = topology
  )
  existing_ids <- colnames(predictive$predictive_loglik_matrix)
  is_x <- !is.null(predictive$node_type) &
    predictive$node_type[existing_ids] == "new_mating_candidate"
  target_ids <- c(existing_ids[!is_x], latent_ids)
  list(
    relation_gap = alternative$relation_gap[, target_ids, drop = FALSE],
    alternative_loglik = alternative$alternative_loglik[, target_ids, drop = FALSE],
    relationship = alternative$relationship[, target_ids, drop = FALSE],
    family_id = alternative$family_id[, target_ids, drop = FALSE]
  )
}

# Non-NA maximum, second maximum and first index over the original column
# order. NA is -Inf for the maximum and removed for the second, mirroring
# `.matrix_top()` / `.matrix_second()`. `index` is the first column
# even when every value is NA, because ties on -Inf take the earliest column
# and the winner's family ID comes from that column.
.matrix_top_two <- function(mat) {
  n <- nrow(mat)
  count <- rowSums(!is.na(mat))
  if (ncol(mat) == 0L) {
    return(list(
      value = rep(-Inf, n),
      index = rep(NA_integer_, n),
      second = rep(-Inf, n),
      second_index = rep(NA_integer_, n),
      count = count
    ))
  }
  filled <- mat
  filled[is.na(filled)] <- -Inf
  index <- max.col(filled, ties.method = "first")
  value <- filled[cbind(seq_len(n), index)]
  second <- rep(-Inf, n)
  second_index <- rep(NA_integer_, n)
  if (ncol(filled) >= 2L) {
    rest <- filled
    rest[cbind(seq_len(n), index)] <- -Inf
    second_index <- max.col(rest, ties.method = "first")
    # When every other column is -Inf, `max.col` still returns the winner's
    # own column; the second column of the original order is the earliest
    # remaining candidate, and it is the one `max.col` would pick after the
    # winner is removed.
    wrong <- second_index == index
    if (any(wrong)) {
      second_index[wrong] <- ifelse(index[wrong] == 1L, 2L, 1L)
    }
    second <- rest[cbind(seq_len(n), second_index)]
    second[count < 2L] <- -Inf
  }
  list(
    value = value,
    index = index,
    second = second,
    second_index = second_index,
    count = count
  )
}

# First block attaining the global maximum; exact ties keep the earlier
# block. A block with no columns does not participate.
.latent_block_winner <- function(blocks) {
  n <- length(blocks[[1L]]$value)
  value <- rep(-Inf, n)
  family <- rep(NA_character_, n)
  type <- rep(NA_character_, n)
  taken <- rep(FALSE, n)
  for (block in blocks) {
    if (block$n_columns == 0L) {
      next
    }
    take <- !taken | block$value > value
    value[take] <- block$value[take]
    family[take] <- block$family[take]
    type[take] <- block$type
    taken[take] <- TRUE
  }
  list(value = value, family = family, type = type)
}

# Bounded-layout alternative over the same R/X/L hypotheses as the full path.
# No X column is excluded for an R or L target, so its exact block maximum is
# sufficient; complete R and L matrices supply all target-specific exclusions.
.latent_alt_bounded <- function(predictive, latent_scores,
                                     include_named_fs, x_state,
                                     topology, family_ids) {
  latent_ids <- colnames(latent_scores$predictive_loglik_matrix)
  registered_ids <- colnames(predictive$predictive_loglik_matrix)
  target_ids <- c(registered_ids, latent_ids)
  rl_ids <- c(registered_ids, latent_ids)
  test_ids <- rownames(predictive$predictive_loglik_matrix)
  n_test <- length(test_ids)
  x_ids <- x_state$x_ids
  full_sib <- cbind(
    predictive$predictive_loglik_matrix,
    latent_scores$predictive_loglik_matrix
  )[, rl_ids, drop = FALSE]
  paternal <- cbind(
    predictive$paternal_half_sib_loglik_matrix,
    latent_scores$paternal_half_sib_loglik_matrix
  )[, rl_ids, drop = FALSE]
  maternal <- cbind(
    predictive$maternal_half_sib_loglik_matrix,
    latent_scores$maternal_half_sib_loglik_matrix
  )[, rl_ids, drop = FALSE]
  background <- predictive$background_loglik[test_ids]
  background_value <- background
  background_value[is.na(background_value)] <- -Inf

  matrix_block <- function(mat, keep, type) {
    top <- .matrix_top_two(mat[, keep, drop = FALSE])
    list(
      value = top$value,
      family = colnames(mat)[keep][top$index],
      type = type,
      n_columns = sum(keep),
      count = top$count
    )
  }
  x_block <- function(value, candidate, type, count) {
    list(
      value = value,
      family = ifelse(is.na(candidate), NA_character_, x_ids[candidate]),
      type = type,
      n_columns = length(x_ids),
      count = count
    )
  }
  alternative_loglik <- matrix(
    NA_real_,
    nrow = n_test,
    ncol = length(target_ids),
    dimnames = list(test_ids, target_ids)
  )
  relationship <- matrix(
    NA_character_,
    nrow = n_test,
    ncol = length(target_ids),
    dimnames = list(test_ids, target_ids)
  )
  alternative_family <- relationship

  for (target in seq_along(target_ids)) {
    target_id <- target_ids[[target]]
    blocks <- list(
      matrix_block(
        paternal[, registered_ids, drop = FALSE],
        !topology$phs_excluded[registered_ids, target_id],
        "PHS"
      ),
      x_block(
        x_state$phs_max,
        x_state$phs_candidate,
        "PHS",
        x_state$phs_count
      ),
      matrix_block(
        paternal[, latent_ids, drop = FALSE],
        !topology$phs_excluded[latent_ids, target_id],
        "PHS"
      ),
      matrix_block(
        maternal[, registered_ids, drop = FALSE],
        !topology$mhs_excluded[registered_ids, target_id],
        "MHS"
      ),
      x_block(
        x_state$mhs_max,
        x_state$mhs_candidate,
        "MHS",
        x_state$mhs_count
      ),
      matrix_block(
        maternal[, latent_ids, drop = FALSE],
        !topology$mhs_excluded[latent_ids, target_id],
        "MHS"
      ),
      list(
        value = background_value,
        family = rep(NA_character_, n_test),
        type = "U",
        n_columns = 1L,
        count = as.integer(!is.na(background))
      )
    )
    if (include_named_fs) {
      blocks <- c(
        blocks,
        list(
          matrix_block(
            full_sib[, registered_ids, drop = FALSE],
            !topology$fs_excluded[registered_ids, target_id],
            "FS"
          ),
          x_block(
            x_state$fs_max,
            x_state$fs_candidate,
            "FS",
            x_state$fs_count
          ),
          matrix_block(
            full_sib[, latent_ids, drop = FALSE],
            !topology$fs_excluded[latent_ids, target_id],
            "FS"
          )
        )
      )
    }
    winner <- .latent_block_winner(blocks)
    counts <- Reduce("+", lapply(blocks, function(block) block$count))
    all_missing <- counts == 0L
    value <- winner$value
    value[all_missing] <- NA_real_
    relationship_winner <- winner$type
    family_winner <- winner$family
    relationship_winner[all_missing] <- NA_character_
    family_winner[all_missing] <- NA_character_
    alternative_loglik[, target] <- value
    relationship[, target] <- relationship_winner
    alternative_family[, target] <- family_winner
  }

  list(
    relation_gap = full_sib[, target_ids, drop = FALSE] - alternative_loglik,
    alternative_loglik = alternative_loglik,
    relationship = relationship,
    family_id = alternative_family
  )
}

.latent_reference_rows <- function(reference_family_table, nodes) {
  rows <- .reference_row_template(
    reference_family_table,
    nrow(nodes)
  )
  rows$family_id <- nodes$node_id
  rows$status <- "LATENT_PARENT_NODE"
  rows$parent_status <- "PROVISIONAL_PARENT_PAIR"
  rows$n_usable_parents <- 1L
  rows$n_confirmed_ref_sibs <- nodes$n_ref_sibs
  # The L node refines its source 0P sibling cluster with one known parent:
  # the two are the same equivalence class for gap and named-FS purposes
  # (design §4.6 `C_named` excludes a node's own equivalence set).
  source_index <- match(nodes$family_id, reference_family_table$family_id)
  rows$equivalence_id <- ifelse(
    is.na(source_index),
    nodes$node_id,
    reference_family_table$equivalence_id[source_index]
  )
  rows$equivalence_set <- ifelse(
    is.na(source_index),
    nodes$node_id,
    reference_family_table$equivalence_set[source_index]
  )
  rows$validation_source <- "latent_parent_node"
  if ("label_status" %in% names(rows)) {
    rows$label_status <- "REGISTERED_ONLY"
  }
  rows
}

# Re-label tests whose top-1 node is an L node. A clean win (all
# Static-convention gates passed; the structural `reference_family_not_ready`
# token is the only rejection) surfaces as a provisional assignment bound to
# the node's 0P family; any other gate failure keeps the REJECT untouched.
.finalize_latent_decision <- function(decisions, latent_competition) {
  if (is.null(latent_competition)) {
    return(decisions)
  }
  assignment <- decisions$assignment
  nodes <- latent_competition$nodes
  is_l_top1 <- assignment$top1_family %in% latent_competition$latent_ids
  if (!any(is_l_top1)) {
    decisions$assignment <- assignment
    return(decisions)
  }
  for (index in which(is_l_top1)) {
    node <- nodes[
      match(assignment$top1_family[[index]], nodes$node_id),
      ,
      drop = FALSE
    ]
    tokens <- strsplit(
      assignment$reject_reason[[index]],
      ";",
      fixed = TRUE
    )[[1L]]
    tokens <- tokens[nzchar(tokens)]
    tokens <- tokens[tokens != "reference_family_not_ready"]
    segment <- paste0(
      "latent_parent:",
      node$known_role,
      "=",
      node$known_parent_id,
      "(best_vs_second_corrected=",
      sprintf("%.3f", node$corrected_log_bf),
      ");provisional_level=PROVISIONAL_PARENT_PAIR"
    )
    existing <- assignment$shared_parent_annotation[[index]]
    assignment$shared_parent_annotation[[index]] <- if (is.na(existing)) {
      segment
    } else {
      paste0(existing, ";", segment)
    }
    if (length(tokens) == 0L) {
      assignment$reject_reason[[index]] <- ""
      assignment$status[[index]] <- "ASSIGNED"
      assignment$assigned_family[[index]] <- node$family_id
      assignment$assigned_node_type[[index]] <- "latent_parent"
    } else {
      assignment$reject_reason[[index]] <- paste0(
        paste(tokens, collapse = ";"),
        ";"
      )
    }
  }
  decisions$assignment <- assignment
  decisions
}

.attach_latent_results <- function(result, latent_competition,
                                        candidate_parents) {
  if (is.null(latent_competition)) {
    if (!is.null(candidate_parents)) {
      result$latent_parent_nodes <- NULL
      result$params$n_latent_parent_nodes <- 0L
    }
    return(result)
  }
  result$latent_parent_nodes <- latent_competition$nodes
  result$params$n_latent_parent_nodes <- length(
    latent_competition$latent_ids
  )
  result
}
