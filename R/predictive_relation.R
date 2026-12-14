# ============================================================================
# predictive_relation.R — Relationship alternatives and shared-parent resolution
# ============================================================================
#
# Owns relationship alternatives/topology, topology gating, relative-pair
# likelihood helpers, resolution context/gap and relationship tolerance.

# Conditional genotype transitions for IBD0, IBD1 and IBD2, respectively.
.relative_transition <- function(population_af, ibd) {
  prior <- .hwe_probs(population_af)
  shared <- vapply(0:2, function(genotype) {
    gamete <- genotype / 2
    c(
      (1 - gamete) * (1 - population_af),
      gamete * (1 - population_af) + (1 - gamete) * population_af,
      gamete * population_af
    )
  }, numeric(3))
  ibd[[1L]] * matrix(prior, 3L, 3L, byrow = TRUE) +
    ibd[[2L]] * t(shared) + ibd[[3L]] * diag(3L)
}

.relative_parent_model <- function(population_af, error_rate) {
  n_marker <- length(population_af)
  error_rate <- rep(error_rate, length.out = n_marker)
  gamete <- matrix(0, 4L, n_marker)
  relative_gamete <- array(0, c(4L, n_marker, 2L))
  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    posterior <- sweep(emission, 1L, prior, "*")
    posterior <- sweep(posterior, 2L, colSums(posterior), "/")
    gamete[1:3, marker] <- as.numeric(c(0, 0.5, 1) %*% posterior)
    gamete[4L, marker] <- population_af[[marker]]
    for (relationship in 1:2) {
      ibd <- if (relationship == 1L) c(0, 1, 0) else c(0.5, 0.5, 0)
      transition <- .relative_transition(population_af[[marker]], ibd)
      relative_gamete[1:3, marker, relationship] <-
        as.numeric(c(0, 0.5, 1) %*% t(transition) %*% posterior)
      relative_gamete[4L, marker, relationship] <- population_af[[marker]]
    }
  }
  list(
    gamete = gamete,
    relative_gamete = relative_gamete,
    population_af = population_af,
    error_rate = error_rate
  )
}

.relative_pair_loglik <- function(sire, dam, test_genotype, model) {
  if (.score_backend("relative_pair_loglik_cpp") == "cpp") {
    return(.relative_pair_loglik_cpp(sire, dam, test_genotype, model))
  }
  .relative_pair_loglik_r(sire, dam, test_genotype, model)
}

.relative_pair_loglik_r <- function(sire, dam, test_genotype, model) {
  marker <- seq_len(ncol(test_genotype))
  sire_index <- ifelse(is.na(sire), 4L, sire + 1L)
  dam_index <- ifelse(is.na(dam), 4L, dam + 1L)
  sire_gamete <- model$gamete[cbind(sire_index, marker)]
  dam_gamete <- model$gamete[cbind(dam_index, marker)]
  # For one offspring, transmission depends only on the parental mean gamete:
  # PO and FS both give r = k2 + k1/2 = 1/2; avuncular/GP give r = 1/4.
  relationships <- c(
    DAM_ONLY = 0L, SIRE_RELATIVE_PO_FS = 1L, SIRE_RELATIVE_SECOND_DEGREE = 2L,
    SIRE_ONLY = 0L, DAM_RELATIVE_PO_FS = 1L, DAM_RELATIVE_SECOND_DEGREE = 2L
  )
  out <- matrix(
    NA_real_, nrow(test_genotype), length(relationships),
    dimnames = list(rownames(test_genotype), names(relationships))
  )
  n_test <- nrow(test_genotype)
  n_marker <- length(marker)
  observed <- !is.na(test_genotype)
  observed_count <- rowSums(observed)
  genotype_index <- test_genotype + 1L
  genotype_index[!observed] <- 1L
  index <- cbind(
    rep(marker, each = n_test),
    as.vector(genotype_index)
  )
  for (alternative in seq_along(relationships)) {
    type <- relationships[[alternative]]
    relative_gamete <- if (type == 0L) {
      NULL
    } else {
      matrix(model$relative_gamete[, , type], 4L, length(marker))
    }
    sire_probability <- if (alternative == 1L) {
      model$population_af
    } else if (alternative <= 3L) {
      relative_gamete[cbind(sire_index, marker)]
    } else {
      sire_gamete
    }
    dam_probability <- if (alternative == 4L) {
      model$population_af
    } else if (alternative > 4L) {
      relative_gamete[cbind(dam_index, marker)]
    } else {
      dam_gamete
    }
    probability <- cbind(
      (1 - sire_probability) * (1 - dam_probability),
      sire_probability * (1 - dam_probability) + (1 - sire_probability) * dam_probability,
      sire_probability * dam_probability
    )
    probability <- model$error_rate / 2 + (1 - 1.5 * model$error_rate) * probability
    log_values <- log(probability)[index]
    dim(log_values) <- c(n_test, n_marker)
    log_values[!observed] <- 0
    out[, alternative] <- rowSums(log_values)
    out[observed_count == 0L, alternative] <- NA_real_
  }
  out
}

# Predictive genotype table of a relative of the test individual, given the
# candidate's observed genotype. Slice `[, , m]` has rows 0/1/2/missing of the
# candidate call and columns 0/1/2 of the test individual's true genotype. The
# default IBD is that of a full sib (design §4.6.8); IBD (0, 1, 0) reproduces
# the one-parent column of `.relative_pair_loglik()`.
.relative_offspring_table <- function(population_af, error_rate,
                                      ibd = c(0.25, 0.5, 0.25)) {
  n_marker <- length(population_af)
  error_rate <- rep(error_rate, length.out = n_marker)
  table <- array(0, c(4L, 3L, n_marker))
  for (marker in seq_len(n_marker)) {
    prior <- .hwe_probs(population_af[[marker]])
    emission <- .genotype_emission(error_rate[[marker]])
    posterior <- sweep(emission, 1L, prior, "*")
    posterior <- sweep(posterior, 2L, colSums(posterior), "/")
    transition <- .relative_transition(population_af[[marker]], ibd)
    table[1:3, , marker] <- crossprod(posterior, transition)
    table[4L, , marker] <- prior
  }
  table
}

# Log-likelihood of each test individual under "the candidate is this kind of
# relative of the test individual", one column, NA for a test without calls.
.relative_offspring_loglik <- function(candidate, test_genotype, table,
                                       error_rate) {
  marker <- seq_len(ncol(test_genotype))
  n_marker <- length(marker)
  n_test <- nrow(test_genotype)
  error_rate <- rep(error_rate, length.out = n_marker)
  candidate_index <- ifelse(is.na(candidate), 4L, candidate + 1L)
  probability <- vapply(1:3, function(genotype) {
    table[cbind(candidate_index, genotype, marker)]
  }, numeric(n_marker))
  probability <- matrix(probability, n_marker, 3L)
  probability <- error_rate / 2 + (1 - 1.5 * error_rate) * probability
  observed <- !is.na(test_genotype)
  genotype_index <- test_genotype + 1L
  genotype_index[!observed] <- 1L
  log_values <- log(probability)[cbind(
    rep(marker, each = n_test),
    as.vector(genotype_index)
  )]
  dim(log_values) <- c(n_test, n_marker)
  log_values[!observed] <- 0
  out <- rowSums(log_values)
  out[rowSums(observed) == 0L] <- NA_real_
  matrix(out, n_test, 1L, dimnames = list(rownames(test_genotype), NULL))
}

.relationship_alternative <- function(full_sib_loglik,
                                           paternal_half_sib_loglik,
                                           maternal_half_sib_loglik,
                                           unknown_loglik) {
  test_ids <- rownames(full_sib_loglik)
  family_ids <- colnames(full_sib_loglik)
  n_test <- nrow(full_sib_loglik)
  alternative_loglik <- stats::setNames(rep(NA_real_, n_test), test_ids)
  relationship <- stats::setNames(rep(NA_character_, n_test), test_ids)
  family_id <- stats::setNames(rep(NA_character_, n_test), test_ids)

  for (individual in seq_len(n_test)) {
    candidate <- c(
      paternal_half_sib_loglik[individual, ],
      maternal_half_sib_loglik[individual, ],
      unknown_loglik[[individual]]
    )
    if (all(is.na(candidate))) {
      next
    }
    candidate[is.na(candidate)] <- -Inf
    maximum <- max(candidate)
    winner <- if (is.finite(maximum)) {
      tolerance <- 128 * .Machine$double.eps * max(1, abs(maximum))
      which(candidate >= maximum - tolerance)[[1L]]
    } else {
      which(candidate == maximum)[[1L]]
    }
    alternative_loglik[[individual]] <- candidate[[winner]]
    if (winner <= length(family_ids)) {
      relationship[[individual]] <- "PHS"
      family_id[[individual]] <- family_ids[[winner]]
    } else if (winner <= 2L * length(family_ids)) {
      relationship[[individual]] <- "MHS"
      family_id[[individual]] <- family_ids[[winner - length(family_ids)]]
    } else {
      relationship[[individual]] <- "U"
    }
  }

  list(
    relation_gap = sweep(full_sib_loglik, 1L, alternative_loglik, "-"),
    alternative_loglik = alternative_loglik,
    relationship = relationship,
    family_id = family_id
  )
}

.relationship_topology <- function(family_ids, mode_table, parent_entries,
                                        mating_system) {
  sire_id <- vapply(family_ids, function(family_id) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry) || !.has_id(entry$sire_id)) {
      return(NA_character_)
    }
    entry$sire_id
  }, character(1))
  dam_id <- vapply(family_ids, function(family_id) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry) || !.has_id(entry$dam_id)) {
      return(NA_character_)
    }
    entry$dam_id
  }, character(1))
  share_sire <- outer(
    sire_id, sire_id,
    FUN = function(left, right) !is.na(left) & !is.na(right) & left == right
  )
  share_dam <- outer(
    dam_id, dam_id,
    FUN = function(left, right) !is.na(left) & !is.na(right) & left == right
  )
  diag(share_sire) <- FALSE
  diag(share_dam) <- FALSE
  dimnames(share_sire) <- list(family_ids, family_ids)
  dimnames(share_dam) <- list(family_ids, family_ids)

  mode_row <- mode_table[match(family_ids, mode_table$family_id), , drop = FALSE]
  # Two distinct cases share the historical `SINGLE_PARENT_DEGENERATE_EXEMPT`
  # primary-gate scope (design 4.6 / 4.6.3 / 4.9):
  # (1) Zero effective reference siblings (`n_ref_sibs == 0L`, `1P+0O`): the
  #     full-sib likelihood equals the same-side half-sib likelihood by
  #     construction across every marker, and the family can never bind a label.
  # (2) Reference siblings can change the mate's transmission probability,
  #     but informative observations can also leave its mean at the population
  #     frequency. The primary contrast always omits the diagonal on the typed
  #     side. With reuse enabled, eligible families test that alternative
  #     and other candidates sharing the parent in resolution_gap_log_bf.
  degenerate_sire <- mode_row$has_sire & !mode_row$has_dam
  degenerate_dam <- !mode_row$has_sire & mode_row$has_dam
  single_sire <- degenerate_sire & mode_row$n_ref_sibs >= 1L
  single_dam <- degenerate_dam & mode_row$n_ref_sibs >= 1L
  degenerate_sire[is.na(degenerate_sire)] <- FALSE
  degenerate_dam[is.na(degenerate_dam)] <- FALSE
  single_sire[is.na(single_sire)] <- FALSE
  single_dam[is.na(single_dam)] <- FALSE
  gate_scope <- ifelse(
    degenerate_sire | degenerate_dam,
    "SINGLE_PARENT_DEGENERATE_EXEMPT",
    "STANDARD"
  )
  gate_scope <- stats::setNames(gate_scope, family_ids)

  allow_sire_reuse <- isTRUE(mating_system$allow_sire_reuse)
  allow_dam_reuse <- isTRUE(mating_system$allow_dam_reuse)
  resolution_parent_id <- rep(NA_character_, length(family_ids))
  resolution_role <- rep(NA_character_, length(family_ids))
  resolvable_sire <- single_sire & allow_sire_reuse & !is.na(sire_id)
  resolvable_dam <- single_dam & allow_dam_reuse & !is.na(dam_id)
  resolution_parent_id[resolvable_sire] <- sire_id[resolvable_sire]
  resolution_role[resolvable_sire] <- "sire"
  resolution_parent_id[resolvable_dam] <- dam_id[resolvable_dam]
  resolution_role[resolvable_dam] <- "dam"
  resolution_parent_id <- stats::setNames(resolution_parent_id, family_ids)
  resolution_role <- stats::setNames(resolution_role, family_ids)
  phs_topo_exempt <- share_sire & allow_sire_reuse
  mhs_topo_exempt <- share_dam & allow_dam_reuse
  phs_excluded <- phs_topo_exempt
  mhs_excluded <- mhs_topo_exempt
  if (any(degenerate_sire)) {
    index <- which(degenerate_sire)
    phs_excluded[cbind(index, index)] <- TRUE
  }
  if (any(degenerate_dam)) {
    index <- which(degenerate_dam)
    mhs_excluded[cbind(index, index)] <- TRUE
  }

  shared_sire_id <- matrix(
    ifelse(share_sire, sire_id[row(share_sire)], NA_character_),
    nrow = length(family_ids),
    dimnames = list(family_ids, family_ids)
  )
  shared_dam_id <- matrix(
    ifelse(share_dam, dam_id[row(share_dam)], NA_character_),
    nrow = length(family_ids),
    dimnames = list(family_ids, family_ids)
  )
  # Transitional convention: other named families' FS likelihoods join the
  # alternative set only when a reuse flag is enabled; under the default
  # FALSE/FALSE they are excluded so the gate keeps the legacy global-max
  # behaviour on cross-family half-sib and unknown alternatives.
  list(
    phs_excluded = phs_excluded,
    mhs_excluded = mhs_excluded,
    phs_topo_exempt = phs_topo_exempt,
    mhs_topo_exempt = mhs_topo_exempt,
    shared_sire_id = shared_sire_id,
    shared_dam_id = shared_dam_id,
    gate_scope = gate_scope,
    resolution_parent_id = resolution_parent_id,
    resolution_role = resolution_role,
    include_named_fs = allow_sire_reuse || allow_dam_reuse
  )
}

.topology_alternative <- function(full_sib_loglik,
                                       paternal_half_sib_loglik,
                                       maternal_half_sib_loglik,
                                       unknown_loglik,
                                       topology) {
  test_ids <- rownames(full_sib_loglik)
  family_ids <- colnames(full_sib_loglik)
  n_test <- nrow(full_sib_loglik)
  n_family <- ncol(full_sib_loglik)
  alternative_loglik <- matrix(
    NA_real_,
    nrow = n_test,
    ncol = n_family,
    dimnames = dimnames(full_sib_loglik)
  )
  relationship <- matrix(
    NA_character_,
    nrow = n_test,
    ncol = n_family,
    dimnames = dimnames(full_sib_loglik)
  )
  alternative_family <- relationship
  shared_parent_annotation <- relationship

  legacy_path <- !topology$include_named_fs &&
    !any(topology$phs_excluded) &&
    !any(topology$mhs_excluded)
  if (legacy_path) {
    legacy <- .relationship_alternative(
      full_sib_loglik = full_sib_loglik,
      paternal_half_sib_loglik = paternal_half_sib_loglik,
      maternal_half_sib_loglik = maternal_half_sib_loglik,
      unknown_loglik = unknown_loglik
    )
    alternative_loglik[] <- rep(
      legacy$alternative_loglik[test_ids],
      times = n_family
    )
    relationship[] <- rep(legacy$relationship[test_ids], times = n_family)
    alternative_family[] <- rep(legacy$family_id[test_ids], times = n_family)
    return(list(
      relation_gap = legacy$relation_gap,
      alternative_loglik = alternative_loglik,
      relationship = relationship,
      family_id = alternative_family,
      shared_parent_annotation = shared_parent_annotation
    ))
  }

  for (family in seq_len(n_family)) {
    phs_keep <- !topology$phs_excluded[, family]
    mhs_keep <- !topology$mhs_excluded[, family]
    candidate <- cbind(
      paternal_half_sib_loglik[, phs_keep, drop = FALSE],
      maternal_half_sib_loglik[, mhs_keep, drop = FALSE],
      unknown_loglik
    )
    candidate_type <- c(
      rep.int("PHS", sum(phs_keep)),
      rep.int("MHS", sum(mhs_keep)),
      "U"
    )
    candidate_family <- c(
      family_ids[phs_keep],
      family_ids[mhs_keep],
      NA_character_
    )
    if (topology$include_named_fs) {
      fs_keep <- rep.int(TRUE, n_family)
      if (!is.null(topology$fs_excluded)) {
        fs_keep <- !topology$fs_excluded[, family]
      }
      fs_keep[[family]] <- FALSE
      candidate <- cbind(
        candidate,
        full_sib_loglik[, fs_keep, drop = FALSE]
      )
      candidate_type <- c(candidate_type, rep.int("FS", sum(fs_keep)))
      candidate_family <- c(candidate_family, family_ids[fs_keep])
    }
    all_missing <- rowSums(!is.na(candidate)) == 0L
    candidate[is.na(candidate)] <- -Inf
    winner <- max.col(candidate, ties.method = "first")
    value <- candidate[cbind(seq_len(n_test), winner)]
    value[all_missing] <- NA_real_
    alternative_loglik[, family] <- value
    relationship[, family] <- candidate_type[winner]
    alternative_family[, family] <- candidate_family[winner]
    relationship[all_missing, family] <- NA_character_
    alternative_family[all_missing, family] <- NA_character_

    phs_exempt <- topology$phs_topo_exempt[, family]
    mhs_exempt <- topology$mhs_topo_exempt[, family]
    if (!any(phs_exempt) && !any(mhs_exempt)) {
      next
    }
    exempt <- cbind(
      paternal_half_sib_loglik[, phs_exempt, drop = FALSE],
      maternal_half_sib_loglik[, mhs_exempt, drop = FALSE]
    )
    exempt_type <- c(
      rep.int("PHS", sum(phs_exempt)),
      rep.int("MHS", sum(mhs_exempt))
    )
    exempt_family <- c(family_ids[phs_exempt], family_ids[mhs_exempt])
    exempt_parent <- c(
      topology$shared_sire_id[phs_exempt, family],
      topology$shared_dam_id[mhs_exempt, family]
    )
    exempt[is.na(exempt)] <- -Inf
    exempt_winner <- max.col(exempt, ties.method = "first")
    exempt_value <- exempt[cbind(seq_len(n_test), exempt_winner)]
    annotate <- !all_missing & exempt_value > value
    if (any(annotate)) {
      shared_role <- ifelse(
        exempt_type[exempt_winner[annotate]] == "PHS",
        "shared_sire",
        "shared_dam"
      )
      shared_parent_annotation[annotate, family] <- paste0(
        exempt_type[exempt_winner[annotate]],
        "@",
        exempt_family[exempt_winner[annotate]],
        ":",
        shared_role,
        "=",
        exempt_parent[exempt_winner[annotate]]
      )
    }
  }

  list(
    relation_gap = full_sib_loglik - alternative_loglik,
    alternative_loglik = alternative_loglik,
    relationship = relationship,
    family_id = alternative_family,
    shared_parent_annotation = shared_parent_annotation
  )
}

.apply_topology_gate <- function(predictive, parents,
                                      mating_system) {
  family_ids <- colnames(predictive$predictive_loglik_matrix)
  parent_entries <- .normalize_parents(parents)
  topology <- .relationship_topology(
    family_ids = family_ids,
    mode_table = predictive$mode_table,
    parent_entries = parent_entries,
    mating_system = mating_system
  )
  alternative <- .topology_alternative(
    full_sib_loglik = predictive$predictive_loglik_matrix,
    paternal_half_sib_loglik = predictive$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = predictive$maternal_half_sib_loglik_matrix,
    unknown_loglik = predictive$background_loglik,
    topology = topology
  )
  predictive$relation_gap_matrix <- alternative$relation_gap
  predictive$relationship_alternative_loglik <- alternative$alternative_loglik
  predictive$top_alternative_relationship <- alternative$relationship
  predictive$top_alternative_family <- alternative$family_id
  predictive$shared_parent_annotation <- alternative$shared_parent_annotation
  predictive$relation_gate_scope <- topology$gate_scope[family_ids]
  predictive$resolution_parent_id <- topology$resolution_parent_id[family_ids]
  predictive$resolution_role <- topology$resolution_role[family_ids]
  predictive
}

.resolution_context <- function(family_ids, parent_entries,
                                     resolution_parent_id, resolution_role,
                                     cross_candidates = NULL,
                                     latent_nodes = NULL,
                                     reference_family_table = NULL,
                                     node_type = NULL) {
  if (is.null(resolution_parent_id) || is.null(resolution_role)) {
    return(NULL)
  }
  sire_id <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  dam_id <- stats::setNames(rep(NA_character_, length(family_ids)), family_ids)
  for (family_id in family_ids) {
    entry <- parent_entries[[family_id]]
    if (is.null(entry)) {
      next
    }
    if (.has_id(entry$sire_id)) {
      sire_id[[family_id]] <- entry$sire_id
    }
    if (.has_id(entry$dam_id)) {
      dam_id[[family_id]] <- entry$dam_id
    }
  }
  if (!is.null(cross_candidates) && nrow(cross_candidates) > 0L) {
    keep <- cross_candidates$proposed_family_id %in% family_ids
    candidates <- cross_candidates[keep, , drop = FALSE]
    sire_id[candidates$proposed_family_id] <- candidates$sire_id
    dam_id[candidates$proposed_family_id] <- candidates$dam_id
  }
  # Latent-parent nodes join the resolution set as competing combinations
  # (design §4.6); as provisional edges they never enter the topology
  # exemption matrices, which are built without them.
  if (!is.null(latent_nodes) && nrow(latent_nodes) > 0L) {
    keep <- latent_nodes$node_id %in% family_ids
    nodes <- latent_nodes[keep, , drop = FALSE]
    is_sire <- nodes$known_role == "sire"
    sire_id[nodes$node_id[is_sire]] <- nodes$known_parent_id[is_sire]
    dam_id[nodes$node_id[!is_sire]] <- nodes$known_parent_id[!is_sire]
  }
  level <- stats::setNames(rep("provisional", length(family_ids)), family_ids)
  if (!is.null(reference_family_table) &&
    "reference_assignment_ready" %in% names(reference_family_table)) {
    ready <- reference_family_table$reference_assignment_ready[
      match(family_ids, reference_family_table$family_id)
    ]
    level[ready %in% TRUE] <- "confirmed"
  }
  if (!is.null(node_type)) {
    resolved_type <- unname(node_type[family_ids])
    level[!is.na(resolved_type) & resolved_type == "new_mating_candidate"] <-
      "candidate"
  }
  list(
    parent_id = resolution_parent_id[family_ids],
    role = resolution_role[family_ids],
    sire_id = sire_id,
    dam_id = dam_id,
    level = level
  )
}

.resolution_gap <- function(f1, rows, predictive, context) {
  parent_id <- unname(context$parent_id[[f1]])
  role <- unname(context$role[[f1]])
  is_sire <- identical(role, "sire")
  hs_label <- if (is_sire) "PHS" else "MHS"
  parent_ids <- if (is_sire) context$sire_id else context$dam_id
  shared <- names(parent_ids)[!is.na(parent_ids) & parent_ids == parent_id]
  others <- setdiff(shared, f1)

  full_sib <- predictive$predictive_loglik_matrix[rows, f1]
  # Design §4.6: ResolutionSet(f1) always contains f1 itself. f1's competing
  # evidence takes only the half-sib columns that pass through P — the FS side
  # is the `full_sib` being tested, and counting it again would use the
  # baseline as a competitor.
  # Self must appear in **every** branch: adding self only when the shared set
  # is empty would, when other shared-parent families exist but are all less
  # similar than self's half sibs, compute the gap from weaker competitors and
  # let through individuals that should have been rejected.
  #
  # The competitor matrix column order is fixed as FS(others) | HS(others) |
  # HS(f1), and both paths share one construction: when `others` is empty the
  # first two blocks have zero columns, the matrix reduces to the single column
  # HS(f1), and `max.col` with `ties.method = "first"` then gives a result
  # identical field by field to the explicit empty-set branch, so no duplicate
  # implementation needs maintaining. HS(f1) takes its column directly from
  # `c(others, f1)` in `hs_part` below, without a separate pre-fetched copy.
  fs_part <- if (length(others)) {
    predictive$predictive_loglik_matrix[rows, others, drop = FALSE]
  } else {
    matrix(numeric(0), nrow = length(rows), ncol = 0L)
  }
  hs_part <- if (is_sire) {
    predictive$paternal_half_sib_loglik_matrix[rows, c(others, f1), drop = FALSE]
  } else {
    predictive$maternal_half_sib_loglik_matrix[rows, c(others, f1), drop = FALSE]
  }
  competitor <- cbind(fs_part, hs_part)
  competitor[is.na(competitor)] <- -Inf

  winner <- max.col(competitor, ties.method = "first")
  best <- competitor[cbind(seq_along(rows), winner)]
  n_other <- length(others)
  # `max(n_other, 1L)` only avoids `%% 0L`; when `others` is empty `is_self` is
  # always true and that index is never used.
  member_index <- (winner - 1L) %% max(n_other, 1L) + 1L
  is_self <- winner > 2L * n_other
  list(
    gap = full_sib - best,
    argmax_member = ifelse(is_self, f1, others[member_index]),
    argmax_hypothesis = ifelse(
      is_self,
      hs_label,
      ifelse(winner <= n_other, "FS", hs_label)
    ),
    members = if (n_other == 0L) f1 else others,
    parent_id = parent_id,
    role = role
  )
}

.relationship_tolerance <- function(full_sib_loglik,
                                         alternative_loglik) {
  alternative_matrix <- matrix(
    alternative_loglik,
    nrow = nrow(full_sib_loglik),
    ncol = ncol(full_sib_loglik),
    dimnames = dimnames(full_sib_loglik)
  )
  tolerance <- 128 * .Machine$double.eps * pmax(
    1,
    abs(full_sib_loglik),
    abs(alternative_matrix),
    na.rm = TRUE
  )
  dim(tolerance) <- dim(full_sib_loglik)
  dimnames(tolerance) <- dimnames(full_sib_loglik)
  tolerance
}
