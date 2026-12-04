# ============================================================================
# cross_competition.R — Formal X/L cross-node competition
# ============================================================================
#
# Owns cross candidate pool setup, calibration, relation/gate scores, X-node
# attachment, finalize/attach and cross conflict augmentation. Provisional,
# latent, bounded state and public workflow remain in their files.

# ============================================================================
# Formal cross-node competition inside `assign_families()` (design §4.6.2)
# ============================================================================
# X_s,d nodes (unregistered crosses of genotyped, role-compatible candidate
# parents) join the formal candidate set only when `candidate_parents` is
# supplied. They are scored with the same posterior-predictive/BF kernel as
# registered crosses, enter top-k and the family-gap denominator, but can
# never be `ASSIGNED`: a winning X node surfaces as `REJECT` with stable
# `reject_reason = "new_mating_candidate"` plus structured diagnostics.

.cross_candidate_pool <- function(genotype, parent_entries,
                                       candidate_parents, parent_check = NULL) {
  catalog <- .reg_parent_records(
    parent_entries = parent_entries,
    parent_check = parent_check,
    policy = "exclude_flagged"
  )
  records <- catalog$records
  # Novelty is judged against the full registered key set, including parents
  # excluded by the reference check policy or dropped as CONTRADICTED: an checked
  # parent must never re-enter the pool through the catalog as UNVERIFIED
  # (design §4.6.1).
  registered_key <- paste(
    c(records$role, catalog$excluded$role),
    c(records$parent_id, catalog$excluded$parent_id),
    sep = "\r"
  )
  contradicted <- grepl("CONTRADICTED", records$source_statuses, fixed = TRUE)
  records <- records[!contradicted, , drop = FALSE]
  if (is.null(candidate_parents)) {
    return(records)
  }
  missing_ids <- setdiff(candidate_parents$parent_id, rownames(genotype))
  if (length(missing_ids) > 0L) {
    cli::cli_abort(c(
      "Cross competition requires candidate parent genotypes in `genotype`.",
      "x" = "Missing: {.val {utils::head(missing_ids, 5)}}"
    ))
  }
  catalog_role <- tolower(candidate_parents$role)
  novel <- !(paste(catalog_role, candidate_parents$parent_id, sep = "\r") %in%
    registered_key)
  if (any(novel)) {
    novel_index <- which(novel)
    novel_geno <- genotype[
      candidate_parents$parent_id[novel_index],
      ,
      drop = FALSE
    ]
    novel_index <- novel_index[rowSums(!is.na(novel_geno)) > 0L]
    if (length(novel_index) > 0L) {
      records <- rbind(
        records,
        data.frame(
          parent_id = candidate_parents$parent_id[novel_index],
          role = catalog_role[novel_index],
          source_family_ids = NA_character_,
          source_statuses = "NOT_CHECKED",
          reference_class = "UNVERIFIED",
          stringsAsFactors = FALSE
        )
      )
    }
  }
  records <- records[order(records$role, records$parent_id), , drop = FALSE]
  rownames(records) <- NULL
  records
}

.setup_cross_competition <- function(genotype, parent_entries,
                                          candidate_parents, reference_check,
                                          predictive, mode_table,
                                          reference_family_table, prior,
                                          test_ids, error_rate,
                                          population_af, backend,
                                          multiplicity_correction,
                                          cross_block_bytes = NULL,
                                          bounded = FALSE,
                                          top_k = 5L,
                                          mating_system = NULL,
                                          n_cores = 1L,
                                          x_scope = "full",
                                          tau_pair_gap = NULL,
                                          parent_role = "pair") {
  # Single-parent discovery (design §4.6.8) scans one role's parents in full;
  # the screened pair universe has no single-parent form.
  single <- !identical(parent_role, "pair")
  if (single && identical(x_scope, "screened")) {
    cli::cli_abort("Single-parent discovery supports only the full X scope.")
  }
  pool <- .cross_candidate_pool(
    genotype = genotype,
    parent_entries = parent_entries,
    candidate_parents = candidate_parents,
    parent_check = if (is.null(reference_check)) {
      NULL
    } else {
      reference_check$parents
    }
  )
  if (identical(x_scope, "screened")) {
    return(.screened_competition(
      genotype = genotype,
      parent_entries = parent_entries,
      reference_check = reference_check,
      pool = pool,
      predictive = predictive,
      mode_table = mode_table,
      reference_family_table = reference_family_table,
      prior = prior,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      top_k = top_k,
      mating_system = mating_system,
      n_cores = n_cores,
      tau_pair_gap = if (is.null(tau_pair_gap)) log(10) else tau_pair_gap,
      multiplicity_correction = multiplicity_correction
    ))
  }
  candidates <- if (single) {
    .reg_single_parent_candidates(
      pool[pool$role == parent_role, , drop = FALSE],
      parent_role
    )
  } else {
    .reg_cross_candidates(
      pool[pool$role == "sire", , drop = FALSE],
      pool[pool$role == "dam", , drop = FALSE],
      parent_entries
    )
  }
  if (nrow(candidates) == 0L) {
    return(NULL)
  }
  registered_family_ids <- colnames(predictive$log_bf_matrix)
  collision <- intersect(candidates$proposed_family_id, registered_family_ids)
  if (length(collision) > 0L) {
    cli::cli_abort(c(
      "Cross-candidate node IDs collide with registered family IDs.",
      "x" = "Colliding: {.val {collision}}"
    ))
  }
  x_ids <- candidates$proposed_family_id
  n_x <- length(x_ids)

  # X-node relationship gate: registered half-sib and unknown alternatives
  # only (design §4.6.1); cross-vs-cross separation is the pair gap.
  # Alternatives are computed over the registered FS/PHS/MHS matrices so the
  # per-individual labels and family IDs always refer to registered
  # families; the X-node relation gap sweeps that per-individual
  # alternative onto the X columns.
  alternative <- .relationship_alternative(
    full_sib_loglik = predictive$predictive_loglik_matrix,
    paternal_half_sib_loglik = predictive$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = predictive$maternal_half_sib_loglik_matrix,
    unknown_loglik = predictive$background_loglik
  )
  if (isTRUE(bounded)) {
    # The bounded layout keeps only exact per-test summary state: no
    # `N_t x C` matrix is allocated, and the X columns never enter
    # `predictive`. The state keeps conflict and effective-marker counts
    # for the candidates that can appear in the public top-k.
    # `max(top_k, 2)` because the global second distinct equivalence class is
    # needed even when `top_k = 1` (design §4.6.4.4).
    groups <- .cross_resolution_groups(
      predictive = predictive,
      candidates = candidates,
      reference_check = reference_check,
      mating_system = mating_system
    )
    state <- .cross_state_new(
      test_ids, x_ids, top_k, groups = groups
    )
    n_groups <- length(groups)
    state_bytes <- .cross_state_bytes(
      length(test_ids), top_k, n_x, n_groups = n_groups
    )
    state_peak_bytes <- .cross_state_peak_bytes(
      length(test_ids), top_k, n_x, n_groups = n_groups
    )
    # Single-parent discovery needs conflicts for the retained ranking.
    # Pair scans also defer conflicts on the serial R first pass.
    defer_first_conflict <- single ||
      (identical(backend, "R") && identical(as.integer(n_cores), 1L))
    # A prior enables the second posterior pass, whose accumulators and
    # per-column working set stay live beside a block's scored matrices. The
    # first pass freezes one plan that includes them and the second pass reuses
    # that plan verbatim (design §4.6.4.4).
    posterior_enabled <- isTRUE(prior$enabled)
    cross <- .run_cross_blocks(
      genotype = genotype,
      candidates = candidates,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      layout = "bounded",
      state_bytes = state_bytes,
      posterior = posterior_enabled,
      skip_conflict = defer_first_conflict,
      n_cores = n_cores,
      callback = function(block, index, family_ids, scored, conflict,
                          conflict_effective) {
        scored$conflict <- conflict
        scored$conflict_effective <- conflict_effective
        state <<- .cross_state_absorb(state, index, family_ids, scored)
      }
    )
    state <- .cross_state_finish(state)
    if (defer_first_conflict) {
      # The original top-k is now fixed. Fill all occupied slots before the
      # calibration guard stores `state_raw`; non-occupied candidates need no
      # conflict statistic.
      state <- .cross_fill_slot_conflicts(
        state = state,
        candidates = candidates,
        genotype = genotype,
        test_ids = test_ids,
        backend = cross$backend_used
      )
    }
    cross$layout <- "bounded"
    cross$state <- state
    cross$state_bytes <- state_bytes
    cross$state_peak_bytes <- state_peak_bytes
    cross$posterior_enabled <- posterior_enabled
    cross$posterior_bytes <- if (posterior_enabled) {
      .posterior_fixed_bytes(length(test_ids)) +
        .posterior_column_bytes(length(test_ids)) *
          cross$blocks$n_columns[[1L]]
    } else {
      0
    }
    cross$relation <- alternative
  } else {
    cross <- .score_registered_crosses(
      genotype = genotype,
      candidates = candidates,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      n_cores = n_cores
    )
    x_relation_gap <- sweep(
      cross$loglik,
      1L,
      alternative$alternative_loglik,
      "-"
    )
    tile <- function(values) {
      matrix(
        values,
        nrow = length(test_ids),
        ncol = n_x,
        dimnames = list(test_ids, x_ids)
      )
    }

    predictive$log_bf_matrix <- cbind(predictive$log_bf_matrix, cross$log_bf)
    predictive$predictive_loglik_matrix <- cbind(
      predictive$predictive_loglik_matrix,
      cross$loglik
    )
    predictive$paternal_half_sib_loglik_matrix <- cbind(
      predictive$paternal_half_sib_loglik_matrix,
      cross$paternal_half_sib_loglik
    )
    predictive$maternal_half_sib_loglik_matrix <- cbind(
      predictive$maternal_half_sib_loglik_matrix,
      cross$maternal_half_sib_loglik
    )
    predictive$relation_gap_matrix <- cbind(
      predictive$relation_gap_matrix,
      x_relation_gap
    )
    predictive$relationship_alternative_loglik <- cbind(
      predictive$relationship_alternative_loglik,
      tile(alternative$alternative_loglik)
    )
    predictive$top_alternative_relationship <- cbind(
      predictive$top_alternative_relationship,
      tile(alternative$relationship)
    )
    predictive$top_alternative_family <- cbind(
      predictive$top_alternative_family,
      tile(alternative$family_id)
    )
    predictive$shared_parent_annotation <- cbind(
      predictive$shared_parent_annotation,
      tile(NA_character_)
    )
    predictive$effective_marker_count <- cbind(
      predictive$effective_marker_count,
      cross$effective
    )
    predictive$relationship_effective_marker_count <- cbind(
      predictive$relationship_effective_marker_count,
      cross$relationship_effective
    )
    cross$layout <- "full"
  }
  n_parents <- if (single) 1L else 2L
  predictive <- .cross_attach_nodes(
    predictive, x_ids, registered_family_ids, n_parents = n_parents
  )
  tables <- .cross_extend_tables(
    mode_table, reference_family_table, prior, candidates,
    parent_role = parent_role
  )
  mode_table <- tables$mode_table
  reference_family_table <- tables$reference_family_table
  prior <- tables$prior
  # A single-parent scan searches one role; the other role's pool is not
  # examined and is reported as zero.
  pool_count <- function(role) {
    if (parent_role %in% c("pair", role)) sum(pool$role == role) else 0L
  }

  list(
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    candidates = candidates,
    cross = cross,
    x_ids = x_ids,
    registered_family_ids = registered_family_ids,
    n_examined = nrow(candidates),
    n_pool_sire = pool_count("sire"),
    n_pool_dam = pool_count("dam"),
    multiplicity_correction = multiplicity_correction,
    parent_role = parent_role
  )
}

.conflict_calibration <- function(error_rate, best_conflict,
                                             effective, max_conflict = NULL) {
  if (!is.null(max_conflict)) {
    return(list(max_conflict = max_conflict, method = "user_supplied"))
  }
  error_bound <- mean(1 - (1 - error_rate)^3)
  observed <- is.finite(best_conflict) & effective > 0L
  threshold <- error_bound
  if (sum(observed) >= 4L) {
    rates <- best_conflict[observed]
    empirical <- stats::median(rates) + stats::qnorm(0.99) * stats::mad(rates)
    n_marker <- max(1L, as.integer(stats::median(effective[observed])))
    ceiling <- stats::qbinom(0.99, n_marker, error_bound) / n_marker
    threshold <- min(ceiling, max(error_bound, empirical))
  }
  list(
    max_conflict = threshold,
    method = "trio_error_mixture_robust_quantile",
    trio_error_bound = error_bound,
    n_calibration = sum(observed)
  )
}

# Relative and one-parent alternatives of one X candidate. A pair keeps the six
# `.relative_pair_loglik()` columns. Once the other parent is missing, four of
# them coincide with the candidate model or with the unsampled background, so
# a single-parent candidate keeps only its role's two relative columns and
# adds the full sib of the test individual (design §4.6.8).
.cross_alternative_loglik <- function(sire_id, dam_id, genotype, test_genotype,
                                      model) {
  role <- model$parent_role
  if (is.null(role) || identical(role, "pair")) {
    return(.relative_pair_loglik(
      genotype[sire_id, ],
      genotype[dam_id, ],
      test_genotype, model
    ))
  }
  is_sire <- identical(role, "sire")
  parent <- genotype[if (is_sire) sire_id else dam_id, ]
  unsampled <- rep(NA_real_, ncol(genotype))
  computed <- if (is_sire) {
    .relative_pair_loglik(parent, unsampled, test_genotype, model)
  } else {
    .relative_pair_loglik(unsampled, parent, test_genotype, model)
  }
  prefix <- toupper(role)
  out <- cbind(
    computed[, paste0(prefix, c("_RELATIVE_PO_FS", "_RELATIVE_SECOND_DEGREE")), drop = FALSE],
    .relative_offspring_loglik( # nolint: object_usage_linter.
      parent, test_genotype, model$offspring_full_sib, model$error_rate
    )
  )
  colnames(out)[[3L]] <- paste0(prefix, "_FULL_SIB_OF_OFFSPRING")
  out
}

.cross_pair_alternative <- function(candidates, genotype, test_ids, model, base,
                                         evaluate = NULL) {
  alternative <- matrix(base$alternative_loglik, length(test_ids), nrow(candidates))
  relationship <- matrix(base$relationship, length(test_ids), nrow(candidates))
  family <- matrix(base$family_id, length(test_ids), nrow(candidates))
  active <- if (is.null(evaluate)) {
    seq_len(nrow(candidates))
  } else {
    which(colSums(evaluate) > 0L)
  }
  for (column in active) {
    # Evaluate the relative and one-parent alternatives even when one parent
    # has very few calls. Skipping them would leave the pair compared only
    # with the unsampled background and would let sparse parental coverage
    # produce a clean pair. With sparse calls the relative alternatives
    # naturally score close to the pair, so the relationship gate fails and
    # the pair stays uncertain, which is the honest result.
    rows <- if (is.null(evaluate)) {
      seq_along(test_ids)
    } else {
      which(evaluate[, column])
    }
    if (length(rows) == 0L) {
      next
    }
    computed <- .cross_alternative_loglik(
      candidates$sire_id[[column]],
      candidates$dam_id[[column]],
      genotype,
      genotype[test_ids[rows], , drop = FALSE], model
    )
    for (i in seq_along(rows)) {
      row <- rows[[i]]
      values <- c(base$alternative_loglik[[row]], computed[i, ])
      values[is.na(values)] <- -Inf
      best <- which.max(values)
      if (best != 1L) {
        alternative[row, column] <- values[[best]]
        relationship[row, column] <- colnames(computed)[[best - 1L]]
        family[row, column] <- NA_character_
      }
    }
  }
  list(loglik = alternative, relationship = relationship, family = family)
}

# Score all relationship alternatives for every publicly retained single parent.
# Group rows by their candidate so each chunk can share the predictive table.
.cross_add_single_alternatives <- function(competition, topk, genotype,
                                          population_af, error_rate) {
  candidate <- lapply(topk, function(current) current$family_id)
  candidate_index <- match(unlist(candidate, use.names = FALSE), competition$x_ids)
  if (!length(candidate_index)) {
    return(competition)
  }
  row_groups <- split(rep.int(seq_along(topk), lengths(candidate)), candidate_index)
  bounded <- identical(competition$cross$layout, "bounded")
  state <- if (bounded) .cross_calibrate_init_payload(competition$cross$state) else NULL
  predictive <- competition$predictive
  base <- list(
    alternative_loglik = predictive$background_loglik,
    relationship = rep.int("U", length(topk)),
    family_id = rep.int(NA_character_, length(topk))
  )
  model <- .relative_parent_model(population_af, error_rate)
  model$parent_role <- competition$parent_role
  model$offspring_full_sib <- .relative_offspring_table(population_af, error_rate)
  chunk_rows <- max(1L, as.integer(2^20 / ncol(genotype)))

  for (group in names(row_groups)) {
    index <- as.integer(group)
    candidate_id <- competition$x_ids[[index]]
    group_rows <- row_groups[[group]]
    for (first in seq.int(1L, length(group_rows), by = chunk_rows)) {
      rows <- group_rows[first:min(length(group_rows), first + chunk_rows - 1L)]
      alternative <- .cross_pair_alternative(
        competition$candidates[index, , drop = FALSE], genotype, names(topk)[rows], model,
        lapply(base, function(values) values[rows])
      )
      if (bounded) {
        slots <- vapply(rows, function(row) .cross_state_slot(state, row, index), integer(1))
        cells <- cbind(rows, slots)
        state$slot_alternative_loglik[cells] <- alternative$loglik[, 1L]
        state$slot_alternative_relationship[cells] <- alternative$relationship[, 1L]
      } else {
        predictive$relationship_alternative_loglik[rows, candidate_id] <- alternative$loglik[, 1L]
        predictive$top_alternative_relationship[rows, candidate_id] <- alternative$relationship[, 1L]
        predictive$relation_gap_matrix[rows, candidate_id] <-
          predictive$predictive_loglik_matrix[rows, candidate_id] - alternative$loglik[, 1L]
      }
    }
  }
  if (bounded) {
    competition$cross$state <- state
  } else {
    competition$predictive <- predictive
  }
  competition
}

# The ranked leader's automatic conflict check uses its own comparable markers
# and the conflict proportion already calculated for its top-k row.
.apply_duo_conflict_decision <- function(decisions, competition, genotype,
                                         error_rate, min_effective_markers, tail_probability) {
  assignment <- decisions$assignment
  leading <- match(assignment$top1_family, competition$x_ids)
  parent_ids <- competition$candidates[[paste0(competition$parent_role, "_id")]]
  error_bound <- error_rate * (2 - error_rate)
  for (row in which(!is.na(leading))) {
    conflict <- decisions$topk[[row]]$conflict[[1L]]
    if (!is.finite(conflict) || conflict == 0) {
      next
    }
    comparable <- !is.na(genotype[assignment$individual_id[[row]], ]) &
      !is.na(genotype[parent_ids[[leading[[row]]]], ])
    n_comparable <- sum(comparable)
    if (n_comparable < min_effective_markers) {
      next
    }
    count <- round(conflict * n_comparable)
    if (.duo_conflict_tail(count, error_bound[comparable]) < tail_probability) {
      assignment$reject_reason[[row]] <- paste0(assignment$reject_reason[[row]], "conflict_too_high;")
      assignment$assigned_family[[row]] <- "REJECT"
      assignment$status[[row]] <- "REJECT"
    }
  }
  decisions$assignment <- assignment
  decisions
}

.cross_gate_absorb <- function(state, index, ids, scored, alternative) {
  previous <- state
  state <- .cross_state_absorb(state, index, ids, scored)
  for (field in c("loglik", "relationship", "family")) {
    key <- paste0("slot_alternative_", field)
    payload <- previous[[key]]
    for (row in seq_along(state$test_ids)) {
      selected <- state$slot_candidate[row, ]
      local <- match(selected, index)
      old <- match(selected, previous$slot_candidate[row, ])
      present <- which(!is.na(selected))
      payload[row, ] <- NA
      from_old <- present[is.na(local[present])]
      from_block <- present[!is.na(local[present])]
      payload[row, from_old] <- previous[[key]][cbind(row, old[from_old])]
      payload[row, from_block] <- alternative[[field]][cbind(row, local[from_block])]
    }
    state[[key]] <- payload
  }
  state
}

# The entry checks of `.calibrate_cross()`: NULL competition, the bounded
# layout's ungated diagnostic state, and the empty-matrix early return. The
# returned `early` flag lets the caller keep the control flow at one level.
.cross_calibrate_guard <- function(competition) {
  if (is.null(competition)) {
    return(list(
      early = TRUE, competition = NULL, cross = NULL,
      bounded = NULL, state = NULL
    ))
  }
  cross <- competition$cross
  bounded <- identical(cross$layout, "bounded")
  state <- if (bounded) cross$state else NULL
  if (bounded) {
    # Keep the ungated state for read-only diagnostics such as
    # known-vs-unknown; only decisions use the gated slots.
    cross$state_raw <- state
    if (is.null(state$slot_conflict) || ncol(state$slot_conflict) == 0L) {
      competition$cross <- cross
      return(list(
        early = TRUE, competition = competition, cross = cross,
        bounded = bounded, state = state
      ))
    }
  } else if (is.null(cross$log_bf) || ncol(cross$log_bf) == 0L) {
    return(list(
      early = TRUE, competition = competition, cross = cross,
      bounded = bounded, state = state
    ))
  }
  list(
    early = FALSE, competition = competition, cross = cross,
    bounded = bounded, state = state
  )
}

# The leading candidate's conflict count and effective marker count. The
# registered-family top is the baseline an X candidate has to beat; a
# candidate that does not is left without a conflict statistic.
.cross_calibrate_best <- function(competition, cross, bounded, state, test_ids) {
  best <- if (bounded) {
    list(
      conflict = state$slot_conflict[, 1L],
      effective = state$slot_conflict_effective[, 1L]
    )
  } else {
    index <- cbind(
      seq_along(test_ids),
      match(.matrix_top(cross$log_bf)$name, colnames(cross$log_bf))
    )
    list(
      conflict = cross$conflict[index],
      effective = cross$conflict_effective[index]
    )
  }
  registered_top <- .matrix_top(
    competition$predictive$log_bf_matrix[
      , competition$registered_family_ids, drop = FALSE
    ]
  )$value
  x_top <- if (bounded) state$top_value else .matrix_top(cross$log_bf)$value
  best$conflict[which(is.finite(registered_top) & x_top <= registered_top)] <-
    NA_real_
  best
}

# Calibration may use only markers that can contribute to a best-pair conflict
# statistic. A conflict count requires an observed genotype in the test
# individual and in both parents of that test's leading pair. A marker
# observed only in parents, or only in tests, contributes to no conflict and
# its error rate must not move the calibrated threshold.
.cross_calibrate_error_rate <- function(error_rate, genotype, competition,
                                        cross, bounded, state, best, test_ids) {
  if (length(error_rate) == 1L) {
    return(error_rate)
  }
  best_index <- if (bounded) {
    state$slot_candidate[, 1L]
  } else {
    match(
      .matrix_top(cross$log_bf)$name,
      competition$candidates$proposed_family_id
    )
  }
  marker_observed <- rep(FALSE, ncol(genotype))
  calibration_rows <- which(is.finite(best$conflict) & best$effective > 0L)
  for (row in calibration_rows) {
    index <- best_index[[row]]
    if (is.na(index)) {
      next
    }
    valid <- !is.na(genotype[test_ids[[row]], ]) &
      !is.na(genotype[competition$candidates$sire_id[[index]], ]) &
      !is.na(genotype[competition$candidates$dam_id[[index]], ])
    marker_observed <- marker_observed | valid
  }
  if (any(marker_observed)) error_rate[marker_observed] else error_rate
}

# Registered-family relation alternatives: the bounded layout stores them on
# the cross state; the full layout derives them from the predictive matrices.
.cross_calibrate_base <- function(competition, cross, bounded, state,
                                  population_af, error_rate) {
  if (bounded) {
    cross$relation
  } else {
    .relationship_alternative(
      competition$predictive$predictive_loglik_matrix[
        , competition$registered_family_ids, drop = FALSE
      ],
      competition$predictive$paternal_half_sib_loglik_matrix[
        , competition$registered_family_ids, drop = FALSE
      ],
      competition$predictive$maternal_half_sib_loglik_matrix[
        , competition$registered_family_ids, drop = FALSE
      ],
      competition$predictive$background_loglik
    )
  }
}

.cross_calibrate_init_payload <- function(target) {
  target$slot_alternative_loglik <- matrix(
    NA_real_, nrow(target$slot_candidate), ncol(target$slot_candidate)
  )
  target$slot_alternative_relationship <- matrix(
    NA_character_, nrow(target$slot_candidate), ncol(target$slot_candidate)
  )
  target$slot_alternative_family <- target$slot_alternative_relationship
  target
}

# Relative and one-parent alternatives are evaluated for every active
# candidate, including candidates whose parents have sparse calls. A sparse
# parent cannot support a clean pair by suppressing the alternatives it
# cannot separate from the pair.
.cross_calibrate_screened <- function(competition, cross, state, genotype,
                                      test_ids, model, base, calibration) {
  for (candidate in unique(as.vector(state$slot_candidate))) {
    if (is.na(candidate)) {
      next
    }
    alternative <- .cross_pair_alternative(
      competition$candidates[candidate, , drop = FALSE], genotype, test_ids,
      model, base
    )
    for (slot in seq_len(ncol(state$slot_candidate))) {
      rows <- which(state$slot_candidate[, slot] == candidate)
      for (field in c("loglik", "relationship", "family")) {
        state[[paste0("slot_alternative_", field)]][rows, slot] <-
          alternative[[field]][rows, 1L]
      }
    }
  }
  cross$state <- state
  cross$absolute_gate <- c(
    calibration, list(top = state$top_value, second = state$second_value)
  )
  competition$cross <- cross
  competition
}

# One block's cheap absolute gates, relative alternative, pair gap and
# pass mask. The caller writes these into whichever state layout it owns.
.cross_calibrate_consume_gate <- function(block, index, family_ids, scored,
                                          conflict, conflict_effective,
                                          competition, genotype, test_ids,
                                          model, base, evaluate_all,
                                          tau_known_bf, tau_relation_bf,
                                          min_effective_markers,
                                          calibration) {
  cheap_pass <- is.finite(scored$log_bf) & scored$log_bf >= tau_known_bf &
    scored$effective >= min_effective_markers &
    !(conflict_effective >= min_effective_markers &
        is.finite(conflict) & conflict > calibration$max_conflict) &
    scored$relationship_effective >= min_effective_markers
  cheap_pass[is.na(cheap_pass)] <- FALSE
  evaluate <- if (evaluate_all) NULL else cheap_pass
  alternative <- .cross_pair_alternative(
    competition$candidates[index, , drop = FALSE], genotype, test_ids, model,
    base, evaluate = evaluate
  )
  gap <- scored$loglik - alternative$loglik
  tolerance <- 128 * .Machine$double.eps * pmax(
    1, abs(scored$loglik), abs(alternative$loglik)
  )
  pass <- cheap_pass & is.finite(gap) & gap > tolerance & gap >= tau_relation_bf
  pass[is.na(pass)] <- FALSE
  scored$conflict <- conflict
  scored$conflict_effective <- conflict_effective
  scored$ranking_score <- scored$log_bf
  scored$ranking_score[!pass & !is.na(scored$ranking_score)] <- -Inf
  list(
    alternative = alternative,
    gap = gap,
    pass = pass,
    scored = scored
  )
}

# The bounded state updates one block's alternative slots. The free layout
# writes its matrices directly in the consume callback.
.cross_consume_bounded_slots <- function(state, index, alternative) {
  for (slot in seq_len(ncol(state$slot_candidate))) {
    local <- match(state$slot_candidate[, slot], index)
    rows <- which(!is.na(local))
    for (field in c("loglik", "relationship", "family")) {
      key <- paste0("slot_alternative_", field)
      state[[key]][rows, slot] <- alternative[[field]][
        cbind(rows, local[rows])
      ]
    }
  }
  state
}

.calibrate_cross <- function(competition, genotype, test_ids,
                                              error_rate, population_af, backend,
                                              tau_known_bf, tau_relation_bf,
                                              min_effective_markers,
                                              max_conflict = NULL, n_cores = 1L) {
  guard <- .cross_calibrate_guard(competition)
  if (guard$early) {
    return(guard$competition)
  }
  cross <- guard$cross
  bounded <- guard$bounded
  state <- guard$state
  best <- .cross_calibrate_best(
    competition, cross, bounded, state, test_ids
  )
  calibration_error_rate <- .cross_calibrate_error_rate(
    error_rate, genotype, competition, cross, bounded, state, best, test_ids
  )
  calibration <- .conflict_calibration(
    calibration_error_rate, best$conflict, best$effective, max_conflict
  )
  model <- .relative_parent_model(population_af, error_rate)
  base <- .cross_calibrate_base(
    competition, cross, bounded, state, population_af, error_rate
  )
  gated <- .cross_state_new(
    test_ids, competition$x_ids, if (bounded) state$top_k else 2L
  )
  gated <- .cross_calibrate_init_payload(gated)
  if (bounded) {
    state <- .cross_calibrate_init_payload(state)
  }
  if (isTRUE(cross$screened)) {
    return(.cross_calibrate_screened(
      competition, cross, state, genotype, test_ids, model, base, calibration
    ))
  }
  posterior_gate <- bounded && isTRUE(competition$prior$enabled)
  eligible <- if (bounded) {
    NULL
  } else {
    matrix(FALSE, length(test_ids), length(competition$x_ids))
  }
  eligible_max <- if (posterior_gate) rep(-Inf, length(test_ids)) else NULL
  any_pass <- rep(FALSE, length(test_ids))
  gate_chunk <- function(block, index, family_ids, scored, conflict,
                         conflict_effective) {
    .cross_calibrate_consume_gate(
      block, index, family_ids, scored, conflict, conflict_effective,
      competition, genotype, test_ids, model, base, evaluate_all,
      tau_known_bf, tau_relation_bf, min_effective_markers, calibration
    )
  }
  # For small candidate sets the relative likelihood is cheap and evaluating
  # every cell keeps the public matrices complete. For large scans, evaluate
  # it only where the cheap absolute gates already passed; a pair that fails
  # them cannot become the selected pair.
  evaluate_all <- length(test_ids) * length(competition$x_ids) <= 10000L
  if (bounded) {
    consume <- function(block, index, family_ids, scored, conflict,
                        conflict_effective) {
      gate <- gate_chunk(block, index, family_ids, scored, conflict,
                         conflict_effective)
      any_pass <<- any_pass | rowSums(gate$pass) > 0L
      if (!is.null(eligible_max)) {
        passed <- gate$scored$log_bf
        passed[!gate$pass] <- -Inf
        block_max <- .finite_row_max(passed) + state$score_offset
        eligible_max <<- pmax(eligible_max, block_max)
      }
      gated <<- .cross_gate_absorb(
        gated, index, family_ids, gate$scored, gate$alternative
      )
      state <<- .cross_consume_bounded_slots(
        state, index, gate$alternative
      )
    }
  } else {
    consume <- function(block, index, family_ids, scored, conflict,
                        conflict_effective) {
      gate <- gate_chunk(block, index, family_ids, scored, conflict,
                         conflict_effective)
      any_pass <<- any_pass | rowSums(gate$pass) > 0L
      gated <<- .cross_gate_absorb(
        gated, index, family_ids, gate$scored, gate$alternative
      )
      eligible[, index] <<- gate$pass
      competition$predictive$relation_gap_matrix[, family_ids] <<- gate$gap
      competition$predictive$relationship_alternative_loglik[, family_ids] <<-
        gate$alternative$loglik
      competition$predictive$top_alternative_relationship[, family_ids] <<-
        gate$alternative$relationship
      competition$predictive$top_alternative_family[, family_ids] <<-
        gate$alternative$family
    }
  }
  if (bounded) {
    .run_cross_blocks(
      genotype, competition$candidates, test_ids, error_rate, population_af,
      backend, cross_block_bytes = cross$cross_block_bytes,
      layout = "bounded", blocks = cross$blocks, callback = consume,
      n_cores = n_cores
    )
    for (key in names(gated)[startsWith(names(gated), "slot_")]) {
      state[[key]][any_pass, ] <- gated[[key]][any_pass, , drop = FALSE]
    }
    if (!is.null(eligible_max)) {
      # With no passing X candidate the full decision matrix leaves the raw X
      # scores in place; only rows with a passing candidate are gated. The
      # score offset is part of the X decision score, so the bound carries it.
      raw_finite_max <- state$finite_max + state$score_offset
      state$finite_max <- ifelse(any_pass, eligible_max, raw_finite_max)
    }
    cross$posterior_gate <- if (posterior_gate) gate_chunk else NULL
    cross$state <- state
  } else {
    consume(1L, seq_along(competition$x_ids), competition$x_ids, list(
      log_bf = cross$log_bf, loglik = cross$loglik, effective = cross$effective,
      relationship_effective = cross$relationship_effective,
      paternal_half_sib_loglik = cross$paternal_half_sib_loglik,
      maternal_half_sib_loglik = cross$maternal_half_sib_loglik
    ), cross$conflict, cross$conflict_effective)
  }
  raw_top <- if (bounded) state$top_value else .matrix_top(cross$log_bf)$value
  raw_second <- if (bounded) state$second_value else .matrix_second(cross$log_bf)
  replaces_leader <- any_pass & gated$slot_log_bf[, 1L] < raw_top
  passing_second <- if (ncol(gated$slot_score) > 1L) {
    gated$slot_score[, 2L]
  } else {
    -Inf
  }
  # Retain the original conservative pair gap unless absolute gates replace
  # the raw leader; a replacement is compared with the next passing pair.
  cross$absolute_gate <- c(calibration, list(
    eligible = eligible, any_pass = any_pass,
    top = ifelse(replaces_leader, gated$slot_score[, 1L], raw_top),
    second = ifelse(replaces_leader, passing_second, raw_second)
  ))
  competition$cross <- cross
  competition
}

.cross_gate_scores <- function(score, competition) {
  gate <- competition$cross$absolute_gate
  if (!is.null(gate$eligible)) {
    current <- score[, competition$x_ids, drop = FALSE]
    current[gate$any_pass & !gate$eligible & !is.na(current)] <- -Inf
    score[, competition$x_ids] <- current
  }
  score
}

.cross_attach_nodes <- function(predictive, x_ids, registered_family_ids,
                                n_parents = 2L) {
  n_x <- length(x_ids)
  predictive$relation_gate_scope <- c(
    predictive$relation_gate_scope,
    stats::setNames(rep.int("STANDARD", n_x), x_ids)
  )
  predictive$node_type <- c(
    stats::setNames(
      rep.int("registered_cross", length(registered_family_ids)),
      registered_family_ids
    ),
    stats::setNames(rep.int("new_mating_candidate", n_x), x_ids)
  )
  predictive$record_log_bf <- c(
    predictive$record_log_bf,
    stats::setNames(rep.int(NA_real_, n_x), x_ids)
  )
  predictive$parent_support <- c(
    predictive$parent_support,
    stats::setNames(rep.int(as.integer(n_parents), n_x), x_ids)
  )
  predictive$ref_sib_support <- c(
    predictive$ref_sib_support,
    stats::setNames(rep.int(0L, n_x), x_ids)
  )
  predictive
}

# The family-level tables get one row per X node, whatever set of X nodes the
# run decided to keep.
.cross_extend_tables <- function(mode_table, reference_family_table,
                                      prior, candidates, parent_role = "pair") {
  x_ids <- candidates$proposed_family_id
  n_x <- nrow(candidates)
  if (n_x == 0L) {
    # A legal universe can retain no pair at all when the screen keeps parents
    # but the expansion budget is zero. The X tables then gain no rows; the
    # search record still carries C0 and the incomplete certificate, so the
    # caller must not read this as "no legal universe". Assigning a scalar
    # into the zero-row template below used to abort the whole run here.
    return(list(
      mode_table = mode_table,
      reference_family_table = reference_family_table,
      prior = prior
    ))
  }
  mode_class <- class(mode_table)
  mode_rows <- mode_table[rep.int(1L, n_x), , drop = FALSE]
  mode_rows$family_id <- x_ids
  if (identical(parent_role, "pair")) {
    mode_rows$has_sire <- TRUE
    mode_rows$has_dam <- TRUE
    mode_rows$n_known_parents <- 2L
    mode_rows$n_ref_sibs <- 0L
    mode_rows$mode <- "trio_no_ref_sib"
  } else {
    mode_rows$has_sire <- identical(parent_role, "sire")
    mode_rows$has_dam <- identical(parent_role, "dam")
    mode_rows$n_known_parents <- 1L
    mode_rows$n_ref_sibs <- 0L
    mode_rows$mode <- "duo_no_ref_sib"
  }
  mode_table <- rbind(mode_table, mode_rows)
  class(mode_table) <- mode_class
  rownames(mode_table) <- NULL

  reference_class <- class(reference_family_table)
  reference_rows <- .cross_reference_rows(
    reference_family_table,
    candidates,
    n_parents = if (identical(parent_role, "pair")) 2L else 1L
  )
  reference_family_table <- rbind(reference_family_table, reference_rows)
  class(reference_family_table) <- reference_class
  rownames(reference_family_table) <- NULL

  prior$family_log_odds <- c(
    prior$family_log_odds,
    stats::setNames(numeric(n_x), x_ids)
  )
  list(
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior
  )
}

.reference_row_template <- function(reference_family_table, n) {
  rows <- reference_family_table[rep.int(1L, n), , drop = FALSE]
  for (column in names(rows)) {
    values <- rows[[column]]
    rows[[column]] <- if (is.logical(values)) {
      rep.int(FALSE, n)
    } else if (is.integer(values)) {
      rep.int(0L, n)
    } else if (is.numeric(values)) {
      rep.int(NA_real_, n)
    } else {
      rep.int(NA_character_, n)
    }
  }
  rows$assignment_ready <- FALSE
  rows$n_flagged_ref_sibs <- 0L
  rows$family_identifiable <- TRUE
  if ("reference_assignment_ready" %in% names(rows)) {
    rows$reference_assignment_ready <- FALSE
  }
  if ("joint_seed_eligible" %in% names(rows)) {
    rows$joint_seed_eligible <- FALSE
  }
  if ("joint_seed_source" %in% names(rows)) {
    rows$joint_seed_source <- "none"
  }
  if ("joint_support_n" %in% names(rows)) {
    rows$joint_support_n <- 0L
  }
  if ("joint_support_weight" %in% names(rows)) {
    rows$joint_support_weight <- 0
  }
  if ("joint_activated" %in% names(rows)) {
    rows$joint_activated <- FALSE
  }
  if ("joint_status" %in% names(rows)) {
    rows$joint_status <- "NOT_RUN"
  }
  rownames(rows) <- NULL
  rows
}

.cross_reference_rows <- function(reference_family_table, candidates,
                                  n_parents = 2L) {
  rows <- .reference_row_template(
    reference_family_table,
    nrow(candidates)
  )
  rows$family_id <- candidates$proposed_family_id
  rows$status <- "UNREGISTERED_CROSS"
  rows$parent_status <- candidates$candidate_reference_class
  rows$n_usable_parents <- as.integer(n_parents)
  rows$n_confirmed_ref_sibs <- 0L
  rows$equivalence_id <- candidates$proposed_family_id
  rows$equivalence_set <- candidates$proposed_family_id
  rows$validation_source <- "cross_discovery"
  rows
}

# Re-label tests whose top-1 node is an X node. X nodes can never be
# `ASSIGNED`; a clean win (all Static-convention gates plus the
# multiplicity-corrected pair gap) is reported as
# `REJECT` + `new_mating_candidate`.
# One X top-1 row under `screened` (design section 4.6.5.5). The scored
# second place equals the global one only when every legal pair was scored, so
# an unproven run publishes no gap at all. The reject token follows the
# certified bounds, which are inequalities about the full legal universe
# rather than about the retained pairs.
.x_screened_verdict <- function(certificate, index, top, second, penalty,
                                     tokens) {
  proven_top <- certificate$top1_proven[[index]] %in% TRUE
  certified <- certificate$certified[[index]] %in% TRUE
  pair_gap <- NA_real_
  corrected <- NA_real_
  clean <- FALSE
  if (certificate$exact[[index]] %in% TRUE && is.finite(top)) {
    pair_gap <- top - second
    corrected <- pair_gap - penalty
  }
  if (certified && certificate$fail_proven[[index]] %in% TRUE) {
    tokens <- c(tokens, "parent_pair_gap_below_threshold")
  }
  if (length(tokens) == 0L && certified &&
    certificate$pass_proven[[index]] %in% TRUE) {
    tokens <- "new_mating_candidate"
    clean <- TRUE
  }
  if (length(tokens) == 0L && !certified) {
    # Never publish a bare ";". A rejected X row that no gate token explains
    # must say which proof is missing: the top-1 itself, or the gap around it.
    tokens <- if (proven_top) {
      "parent_pair_gap_unproven"
    } else {
      "x_search_incomplete"
    }
  }
  list(
    tokens = tokens,
    pair_gap = pair_gap,
    corrected_pair_gap = corrected,
    clean = clean,
    proven_top = proven_top
  )
}

.finalize_cross_decisions <- function(decisions, cross_competition,
                                           score_mat, tau_gap_bf,
                                           min_cohort_support = 2L) {
  if (is.null(cross_competition)) {
    return(list(
      decisions = decisions,
      clean_x_top1 = rep(FALSE, nrow(decisions$assignment))
    ))
  }
  assignment <- decisions$assignment
  x_ids <- cross_competition$x_ids
  candidates <- cross_competition$candidates
  penalty <- if (identical(cross_competition$multiplicity_correction, "log_n")) {
    log(cross_competition$n_examined)
  } else {
    0
  }
  is_x_top1 <- assignment$top1_family %in% x_ids

  assignment$cross_sire_id <- NA_character_
  assignment$cross_dam_id <- NA_character_
  assignment$cross_reference_class <- NA_character_
  assignment$cross_vs_unknown_log_bf <- NA_real_
  assignment$registered_gap_log_bf <- NA_real_
  assignment$pair_gap_log_bf <- NA_real_
  assignment$pair_gap_corrected_log_bf <- NA_real_
  assignment$n_candidate_support <- NA_integer_
  assignment$cohort_supported <- NA

  clean_x_top1 <- rep(FALSE, nrow(assignment))
  if (any(is_x_top1)) {
    bounded <- identical(cross_competition$cross$layout, "bounded")
    screened <- isTRUE(cross_competition$cross$screened)
    if (bounded) {
      state <- cross_competition$cross$state
      state_row <- match(assignment$individual_id, state$test_ids)
      x_top_value <- state$top_value[state_row]
      x_second_value <- state$second_value[state_row]
    } else {
      x_scores <- score_mat[, x_ids, drop = FALSE]
      x_top_value <- .matrix_top(x_scores)$value
      x_second_value <- .matrix_second(x_scores)
    }
    gate <- cross_competition$cross$absolute_gate
    if (!is.null(gate)) {
      x_top_value <- gate$top
      x_second_value <- gate$second
    }
    certificate <- NULL
    if (screened) {
      certificate <- .x_scope_certificate(
        cross_competition, assignment$individual_id
      )
    }
    registered_top <- .matrix_top(
      score_mat[, cross_competition$registered_family_ids, drop = FALSE]
    )
    for (index in which(is_x_top1)) {
      node <- assignment$top1_family[[index]]
      candidate <- candidates[
        match(node, candidates$proposed_family_id),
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
      if (!is.null(gate)) {
        conflict <- if (bounded) {
          slot <- .cross_state_slot(
            state, index, match(node, state$x_ids)
          )
          state$slot_conflict[index, slot]
        } else {
          cross_competition$cross$conflict[index, node]
        }
        tokens <- tokens[tokens != "conflict_too_high"]
        if (is.finite(conflict) && conflict > gate$max_conflict) {
          tokens <- unique(c(tokens, "conflict_too_high"))
        }
        if (!is.null(gate$any_pass) && !gate$any_pass[[index]]) {
          tokens <- unique(c(tokens, "no_parent_pair_passes_absolute_gates"))
        }
      }
      pair_gap <- NA_real_
      corrected_pair_gap <- NA_real_
      proven_top <- !screened
      if (screened) {
        verdict <- .x_screened_verdict(
          certificate, index, x_top_value[[index]], x_second_value[[index]],
          penalty, tokens
        )
        tokens <- verdict$tokens
        pair_gap <- verdict$pair_gap
        corrected_pair_gap <- verdict$corrected_pair_gap
        clean_x_top1[[index]] <- verdict$clean
        proven_top <- verdict$proven_top
      } else {
        if (is.finite(x_top_value[[index]])) {
          pair_gap <- x_top_value[[index]] - x_second_value[[index]]
        }
        corrected_pair_gap <- pair_gap - penalty
        if (!is.na(corrected_pair_gap) && corrected_pair_gap < tau_gap_bf) {
          tokens <- c(tokens, "parent_pair_gap_below_threshold")
        }
        if (length(tokens) == 0L) {
          tokens <- "new_mating_candidate"
          clean_x_top1[[index]] <- TRUE
        }
      }
      assignment$reject_reason[[index]] <- paste0(
        paste(tokens, collapse = ";"),
        ";"
      )
      assignment$status[[index]] <- "REJECT"
      assignment$assigned_family[[index]] <- "REJECT"
      assignment$assigned_node_type[[index]] <- "new_mating_candidate"
      assignment$cross_sire_id[[index]] <- candidate$sire_id
      assignment$cross_dam_id[[index]] <- candidate$dam_id
      assignment$cross_reference_class[[index]] <-
        candidate$candidate_reference_class
      assignment$cross_vs_unknown_log_bf[[index]] <-
        assignment$top1_log_bf[[index]]
      assignment$registered_gap_log_bf[[index]] <- if (proven_top) {
        x_top_value[[index]] - registered_top$value[[index]]
      } else {
        NA_real_
      }
      assignment$pair_gap_log_bf[[index]] <- pair_gap
      assignment$pair_gap_corrected_log_bf[[index]] <- corrected_pair_gap
    }
    support <- table(factor(
      assignment$top1_family[clean_x_top1],
      levels = x_ids
    ))
    support_n <- as.integer(support[assignment$top1_family[is_x_top1]])
    support_n[is.na(support_n)] <- 0L
    support_n[!clean_x_top1[is_x_top1]] <- 0L
    assignment$n_candidate_support[is_x_top1] <- support_n
    assignment$cohort_supported[is_x_top1] <- support_n >= min_cohort_support
  }
  decisions$assignment <- assignment
  list(decisions = decisions, clean_x_top1 = clean_x_top1)
}

.cross_result_summary <- function(cross_competition, assignment,
                                       clean_x_top1, min_cohort_support) {
  candidates <- cross_competition$candidates
  is_x_top1 <- assignment$top1_family %in% cross_competition$x_ids
  individual <- assignment[is_x_top1, c(
    "individual_id",
    "top1_family",
    "cross_sire_id",
    "cross_dam_id",
    "cross_reference_class",
    "cross_vs_unknown_log_bf",
    "registered_gap_log_bf",
    "pair_gap_log_bf",
    "pair_gap_corrected_log_bf",
    "relation_gap_log_bf",
    "n_candidate_support",
    "cohort_supported"
  ), drop = FALSE]
  names(individual)[names(individual) == "top1_family"] <- "proposed_family_id"
  individual$clean_new_mating_candidate <- clean_x_top1[is_x_top1]
  if (identical(cross_competition$cross$layout, "bounded")) {
    state <- cross_competition$cross$state
    row <- match(individual$individual_id, state$test_ids)
    candidate <- match(individual$proposed_family_id, state$x_ids)
    slot <- vapply(seq_len(nrow(individual)), function(position) {
      .cross_state_slot(state, row[[position]], candidate[[position]])
    }, integer(1))
    filled <- !is.na(slot)
    conflict_rate <- rep(NA_real_, nrow(individual))
    effective_count <- rep(NA_integer_, nrow(individual))
    if (any(filled)) {
      conflict_rate[filled] <- state$slot_conflict[
        cbind(row[filled], slot[filled])
      ]
      effective_count[filled] <- state$slot_effective[
        cbind(row[filled], slot[filled])
      ]
    }
    individual$conflict_rate <- conflict_rate
    individual$effective_marker_count <- effective_count
  } else {
    conflict <- cross_competition$cross$conflict
    individual$conflict_rate <- .matrix_lookup(
      conflict,
      individual$individual_id,
      individual$proposed_family_id
    )
    individual$effective_marker_count <- as.integer(.matrix_lookup(
      cross_competition$cross$effective,
      individual$individual_id,
      individual$proposed_family_id
    ))
  }
  if (isTRUE(cross_competition$cross$screened)) {
    # A screened row's gap and ordering carry a proof label; the full layout
    # needs none because every pair was scored.
    certificate <- .x_scope_certificate(
      cross_competition, individual$individual_id
    )
    coverage <- cross_competition$cross$coverage
    cover <- match(individual$individual_id, coverage$test_id)
    individual$x_legal_universe <- certificate$n_legal_universe
    individual$x_scored_pairs <- coverage$n_scored[cover]
    individual$x_search_certified <- certificate$certified %in% TRUE
    individual$x_search_exact <- certificate$exact %in% TRUE
    individual$x_search_top1_proven <- certificate$top1_proven %in% TRUE
    covered <- .x_top1_covered(certificate)
    individual$x_search_incomplete <- !covered
    individual$x_search_pair_gap_incomplete <-
      covered & !(certificate$certified %in% TRUE)
    individual$x_incomplete_reason <- certificate$incomplete_reason
    individual$x_pair_gap_status <- ifelse(
      is.na(certificate$n_legal_universe), "not_computed",
      ifelse(
        certificate$n_legal_universe == 0, "no_legal_universe",
        ifelse(
          certificate$exact %in% TRUE, "exact",
          ifelse(
            is.finite(certificate$pair_gap_lower), "bounds", "not_computed"
          )
        )
      )
    )
  }
  rownames(individual) <- NULL

  clean_ids <- assignment$individual_id[clean_x_top1]
  clean_nodes <- assignment$top1_family[clean_x_top1]
  candidates$n_candidate_support <- vapply(
    candidates$proposed_family_id,
    function(node) sum(clean_nodes == node),
    integer(1)
  )
  candidates$cohort_supported <-
    candidates$n_candidate_support >= min_cohort_support
  candidates$supporting_individual_ids <- I(lapply(
    candidates$proposed_family_id,
    function(node) clean_ids[clean_nodes == node]
  ))
  list(
    individual = individual,
    candidates = candidates,
    n_examined = cross_competition$n_examined,
    multiplicity_correction = cross_competition$multiplicity_correction,
    min_cohort_support = min_cohort_support
  )
}

.check_cross_args <- function(candidate_parents, reference_check,
                                   reference_policy, n_markers,
                                   marker_ids = NULL) {
  if (is.null(candidate_parents)) {
    return(invisible(TRUE))
  }
  if (reference_policy == "none") {
    cli::cli_abort("`candidate_parents` requires the checked reference path (`reference_policy = \"strict\"`).")
  }
  # A supplied ref_check with a catalog is accepted: the reference check's frozen source
  # record is checked against these materials before any scoring
  # (`.validate_reuse_contract()`). The axis check here runs first so a
  # reordered or renamed marker axis is named before the deeper comparison.
  .validate_candidate_parents(
    candidate_parents,
    n_markers = n_markers,
    marker_ids = marker_ids
  )
  invisible(TRUE)
}

.assign_cross_setup <- function(candidate_parents, genotype,
                                     parent_entries, reference_check,
                                     predictive, mode_table,
                                     reference_family_table, prior, test_ids,
                                     error_rate, population_af, backend,
                                     multiplicity_correction,
                                     cross_block_bytes = NULL,
                                     bounded = FALSE,
                                     top_k = 5L,
                                     mating_system = NULL,
                                     n_cores = 1L,
                                     x_scope = "full",
                                     tau_pair_gap = NULL) {
  if (is.null(candidate_parents)) {
    return(NULL)
  }
  .setup_cross_competition(
    genotype = genotype,
    parent_entries = parent_entries,
    candidate_parents = candidate_parents,
    reference_check = reference_check,
    predictive = predictive,
    mode_table = mode_table,
    reference_family_table = reference_family_table,
    prior = prior,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    multiplicity_correction = multiplicity_correction,
    cross_block_bytes = cross_block_bytes,
    bounded = bounded,
    top_k = top_k,
    mating_system = mating_system,
    n_cores = n_cores,
    x_scope = x_scope,
    tau_pair_gap = tau_pair_gap
  )
}

.cross_conflict_augment <- function(conflict_mat, conflict_effective_mat,
                                         cross_competition) {
  if (is.null(cross_competition)) {
    return(list(
      conflict = conflict_mat,
      conflict_effective = conflict_effective_mat
    ))
  }
  if (identical(cross_competition$cross$layout, "bounded")) {
    # The bounded state already carries each retained X candidate's conflict
    # and effective counts; no `N_t x C` matrix exists to fill by name. The
    # per-X values are read from the state where they are published (top-k
    # rows and the candidate summary).
    return(list(
      conflict = conflict_mat,
      conflict_effective = conflict_effective_mat
    ))
  }
  fill_columns <- function(target, values) {
    # `.assignment_diagnostics()` already allocates placeholder columns
    # for every X node ID, so fill by name; appending would duplicate column
    # names and make name-based lookups hit the placeholder instead.
    shared <- intersect(colnames(values), colnames(target))
    target[, shared] <- values[, shared, drop = FALSE]
    extra <- setdiff(colnames(values), colnames(target))
    if (length(extra) > 0L) {
      # Defensive: only reached if the diagnostics allocation is missing an
      # X node ID, which the current pipeline never does.
      target <- cbind(target, values[, extra, drop = FALSE])
    }
    target
  }
  list(
    conflict = fill_columns(conflict_mat, cross_competition$cross$conflict),
    conflict_effective = fill_columns(
      conflict_effective_mat,
      cross_competition$cross$conflict_effective
    )
  )
}

.attach_cross_results <- function(result, cross_competition, cross_clean,
                                       candidate_parents, genotype, mode_table,
                                       scoring_ref_sibs, reference_check,
                                       error_rate, population_af, backend,
                                       multiplicity_correction,
                                       n_cores = 1L) {
  if (is.null(cross_competition)) {
    if (!is.null(candidate_parents)) {
      result$new_mating_candidates <- NULL
      result$provisional_parent_pairs <- NULL
      result$params$cross_multiplicity_correction <- multiplicity_correction
      result$params$n_mating_candidates_examined <- 0L
    }
    return(result)
  }
  result$new_mating_candidates <- .cross_result_summary(
    cross_competition = cross_competition,
    assignment = result$assignment,
    clean_x_top1 = cross_clean,
    min_cohort_support = 2L
  )
  screened <- isTRUE(cross_competition$cross$screened)
  provisional <- .provisional_parent_pairs(
    genotype = genotype,
    mode_table = mode_table,
    scoring_ref_sibs = scoring_ref_sibs,
    reference_check = reference_check,
    # The screener scored one pair set per test individual, not a pool-wide
    # candidate table, so the 0P+1O rescan has no candidate axis to scan in
    # this scope. The reference check's own provisional pairs still publish, and every
    # family whose rescan was skipped is listed in the unscanned ledger
    # (design section 4.6.5.8, item 8).
    candidates = if (screened) {
      .empty_cross_candidates()
    } else {
      cross_competition$candidates
    },
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    multiplicity_correction = multiplicity_correction,
    # The scan runs under the same budget as the competition it feeds, so a
    # single call records one budget rather than two independently read ones.
    cross_block_bytes = cross_competition$cross$cross_block_bytes,
    bounded = identical(cross_competition$cross$layout, "bounded"),
    n_cores = n_cores,
    scope = if (screened) "screened" else "full"
  )
  result$provisional_parent_pairs <- provisional$pairs
  if (screened) {
    result$provisional_rescan_unscanned <- provisional$unscanned
    result$params$x_provisional_rescan_unscanned <-
      nrow(provisional$unscanned)
  }
  result$params$cross_multiplicity_correction <- multiplicity_correction
  result$params$n_mating_candidates_examined <- cross_competition$n_examined
  result$params$cross_min_cohort_support <- 2L
  gate <- cross_competition$cross$absolute_gate
  if (!is.null(gate)) {
    result$params$cross_max_conflict <- gate$max_conflict
    result$params$cross_conflict_calibration <- gate[
      intersect(c("method", "trio_error_bound", "n_calibration"), names(gate))
    ]
  }
  result$params$cross_pool_sire_count <- cross_competition$n_pool_sire
  result$params$cross_pool_dam_count <- cross_competition$n_pool_dam
  result$params$cross_block_bytes <-
    cross_competition$cross$cross_block_bytes
  result$params$cross_blocks <- cross_competition$cross$blocks
  if (identical(cross_competition$cross$layout, "bounded")) {
    # The bounded plan's fixed terms: the surviving first-pass state, the
    # transient copy that `.cross_state_absorb()` makes while it builds
    # the next state, and the posterior replay's widest block reservation.
    # All are recorded so a reader can redo the block arithmetic from the
    # published run record.
    result$params$cross_state_bytes <-
      cross_competition$cross$state_bytes
    result$params$cross_state_peak_bytes <-
      cross_competition$cross$state_peak_bytes
    result$params$cross_posterior_bytes <-
      cross_competition$cross$posterior_bytes
    result$params$cross_posterior_enabled <-
      cross_competition$cross$posterior_enabled
  }
  if (!is.null(provisional$blocks)) {
    result$params$cross_scan_blocks <- provisional$blocks
  }
  if (screened) {
    scan <- cross_competition$cross
    coverage <- scan$coverage
    verification <- scan$verification
    covered <- verification$n_legal_universe == 0 |
      (verification$exact %in% TRUE)
    certified <- verification$certified %in% TRUE
    result$params$cross_scope <- "screened"
    result$params$cross_scope_rule_version <-
      cross_competition$cross$x_rule_version
    result$params$x_legal_universe <- cross_competition$n_examined
    result$params$x_pairs_scored <- nrow(scan$scored$results)
    result$params$x_tests_certified <- sum(certified)
    # The three counts partition the tests. Exact-only certification makes the
    # middle state unreachable: a search that did not score every legal pair is
    # not covered, and a completed scan is certified. The count stays in the
    # run record at zero rather than disappearing from the schema.
    result$params$x_tests_incomplete <- sum(!covered)
    result$params$x_tests_pair_gap_incomplete <-
      sum(covered & !certified)
    result$params$x_pairs_expanded <- scan$params$pairs_expanded
    result$params$x_expansion_rounds <- scan$params$rounds_used
    result$params$x_screen_top <- scan$screen$params$screen_top
    result$params$x_screen_slack <- scan$screen$params$screen_slack
    result$params$x_screen_batch <- scan$screen$params$screen_batch
    result$params$x_screen_markers <- scan$screen$params$n_markers
    result$params$x_pool_sire <- cross_competition$n_pool_sire
    result$params$x_pool_dam <- cross_competition$n_pool_dam
    result$params$x_scored_pairs_max <-
      if (nrow(coverage) == 0L) 0L else max(coverage$n_scored)
  }
  result
}
