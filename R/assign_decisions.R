# ============================================================================
# assign_decisions.R — Ordinary assignment decisions and rejection rules
# ============================================================================
#
# Owns Static assignment decisions, ranked and parallel piece construction,
# relation/resolution gates, rejection reasons, priors, posterior normalization
# and family-table status fields. Bounded-layout state and decisions, CSO/SPC
# and result assembly remain in assign.R.

.resolution_gate_context <- function(predictive, parents,
                                              cross_competition,
                                              latent_competition = NULL,
                                              reference_family_table) {
  # `node_type` carries every decision node in both layouts: the bounded
  # layout does not append X columns to the matrices, but X candidates still
  # join the shared-parent sets as `candidate` level entries.
  resolution_ids <- names(predictive$node_type)
  if (is.null(resolution_ids)) {
    resolution_ids <- colnames(predictive$predictive_loglik_matrix)
  }
  .resolution_context(
    family_ids = resolution_ids,
    parent_entries = .normalize_parents(parents),
    resolution_parent_id = predictive$resolution_parent_id,
    resolution_role = predictive$resolution_role,
    cross_candidates = if (is.null(cross_competition)) {
      NULL
    } else {
      cross_competition$candidates
    },
    latent_nodes = if (is.null(latent_competition)) {
      NULL
    } else {
      latent_competition$nodes
    },
    reference_family_table = reference_family_table,
    node_type = predictive$node_type
  )
}

.apply_relation_decision <- function(decisions, predictive,
                                          tau_relation_bf,
                                          min_effective_markers,
                                          tau_resolution_bf = NULL,
                                          resolution_context = NULL,
                                          cross_competition = NULL) {
  assignment <- decisions$assignment
  test_index <- match(
    assignment$individual_id,
    rownames(predictive$relation_gap_matrix)
  )
  family_index <- match(
    assignment$top1_family,
    colnames(predictive$relation_gap_matrix)
  )
  matrix_index <- cbind(test_index, family_index)
  relation_gap <- predictive$relation_gap_matrix[matrix_index]
  relationship_effective <- predictive$relationship_effective_marker_count[
    matrix_index
  ]
  full_sib_loglik <- predictive$predictive_loglik_matrix[matrix_index]
  alternative_loglik <- unname(
    predictive$relationship_alternative_loglik[matrix_index]
  )
  alternative_relationship <- unname(
    predictive$top_alternative_relationship[matrix_index]
  )
  alternative_family <- unname(
    predictive$top_alternative_family[matrix_index]
  )
  tolerance <- .relationship_tolerance(
    predictive$predictive_loglik_matrix,
    predictive$relationship_alternative_loglik
  )[matrix_index]

  bounded <- !is.null(cross_competition) &&
    identical(cross_competition$cross$layout, "bounded")
  if (bounded) {
    state <- cross_competition$cross$state
    relation <- cross_competition$cross$relation
    state_row <- match(assignment$individual_id, state$test_ids)
    is_x <- !is.na(assignment$top1_family) &
      assignment$top1_family %in% state$x_ids
    if (any(is_x)) {
      x_slot <- vapply(which(is_x), function(index) {
        .cross_state_slot(
          state,
          state_row[[index]],
          match(assignment$top1_family[[index]], state$x_ids)
        )
      }, integer(1))
      x_index <- cbind(state_row[is_x], x_slot)
      x_full_sib <- state$slot_loglik[x_index]
      x_alternative <- relation$alternative_loglik[state_row[is_x]]
      relation_gap[is_x] <- x_full_sib - x_alternative
      relationship_effective[is_x] <-
        state$slot_relationship_effective[x_index]
      full_sib_loglik[is_x] <- x_full_sib
      alternative_loglik[is_x] <- x_alternative
      alternative_relationship[is_x] <- relation$relationship[state_row[is_x]]
      alternative_family[is_x] <- relation$family_id[state_row[is_x]]
      if (!is.null(state$slot_alternative_loglik)) {
        x_alternative <- state$slot_alternative_loglik[x_index]
        relation_gap[is_x] <- x_full_sib - x_alternative
        alternative_loglik[is_x] <- x_alternative
        alternative_relationship[is_x] <- state$slot_alternative_relationship[x_index]
        alternative_family[is_x] <- state$slot_alternative_family[x_index]
      }
      tolerance[is_x] <- 128 * .Machine$double.eps * pmax(
        1,
        abs(x_full_sib),
        abs(x_alternative),
        na.rm = TRUE
      )
    }
  }

  assignment$relation_gap_log_bf <- relation_gap
  assignment$top_alternative_relationship <- alternative_relationship
  assignment$top_alternative_family <- alternative_family
  assignment$full_sib_loglik <- full_sib_loglik
  assignment$alternative_relationship_loglik <- alternative_loglik
  assignment$relationship_effective_marker_count <- as.integer(
    relationship_effective
  )
  assignment$relation_gate_threshold <- tau_relation_bf
  if (!is.null(cross_competition$cross$absolute_gate)) {
    x_second <- assignment$top2_family %in% cross_competition$x_ids
    assignment$top2_score[x_second] <- assignment$top2_conditional_log_bf[x_second]
  }
  node_type <- predictive$node_type
  if (is.null(node_type)) {
    assignment$assigned_node_type <- "registered_cross"
  } else {
    resolved_node_type <- unname(node_type[assignment$top1_family])
    resolved_node_type[is.na(resolved_node_type)] <- "registered_cross"
    assignment$assigned_node_type <- resolved_node_type
  }
  gate_scope <- predictive$relation_gate_scope
  assignment$relation_gate_scope <- unname(gate_scope[assignment$top1_family])
  assignment$shared_parent_annotation <- unname(
    predictive$shared_parent_annotation[matrix_index]
  )

  has_candidate <- !is.na(assignment$top1_family)
  insufficient <- has_candidate & (
    is.na(relation_gap) |
      !is.finite(relation_gap) |
      relationship_effective < min_effective_markers |
      abs(relation_gap) <= tolerance
  )
  threshold <- if (isTRUE(cross_competition$parent_role %in% c("dam", "sire"))) {
    max(0, tau_relation_bf)
  } else {
    tau_relation_bf
  }
  below_threshold <- has_candidate & !insufficient & relation_gap < threshold
  failed <- insufficient | below_threshold
  reason <- rep(NA_character_, nrow(assignment))
  reason[insufficient] <- "insufficient_relationship_information"
  half_sib <- below_threshold & alternative_relationship %in% c("PHS", "MHS")
  reason[half_sib] <- "half_sib_like"
  reason[below_threshold & alternative_relationship == "U"] <-
    "relationship_unknown_like"
  reason[below_threshold & alternative_relationship == "FS"] <-
    "other_family_like"
  reason[below_threshold & alternative_relationship %in% c("SIRE_ONLY", "DAM_ONLY")] <-
    "one_parent_unsampled_like"
  relative <- below_threshold & grepl("_RELATIVE_", alternative_relationship, fixed = TRUE)
  reason[relative] <- "relative_parent_like"
  # Single-parent discovery (design §4.6.8): the candidate parent looks like a
  # full sib of the test individual rather than its parent.
  offspring_sib <- below_threshold &
    grepl("_FULL_SIB_OF_OFFSPRING", alternative_relationship, fixed = TRUE)
  reason[offspring_sib] <- "offspring_full_sib_like"
  for (index in which(failed)) {
    token <- paste0(reason[[index]], ";")
    if (!grepl(token, assignment$reject_reason[[index]], fixed = TRUE)) {
      assignment$reject_reason[[index]] <- paste0(
        assignment$reject_reason[[index]],
        token
      )
    }
  }
  assignment$assigned_family[failed] <- "REJECT"
  assignment$status[failed] <- "REJECT"

  assignment <- .apply_resolution_decision(
    assignment, test_index, predictive, cross_competition, bounded,
    tau_resolution_bf, tau_relation_bf, resolution_context
  )
  decisions$assignment <- assignment
  decisions$topk <- .add_relationship_topk(
    decisions$topk,
    predictive,
    cross_competition = cross_competition
  )
  decisions
}

.apply_resolution_decision <- function(assignment, test_index, predictive,
                                       cross_competition, bounded,
                                       tau_resolution_bf, tau_relation_bf,
                                       resolution_context) {
  assignment$resolution_gap_log_bf <- NA_real_
  if (is.null(resolution_context)) {
    return(assignment)
  }
  if (is.null(tau_resolution_bf)) {
    tau_resolution_bf <- tau_relation_bf
  }
  top1_resolution_parent <- unname(
    resolution_context$parent_id[assignment$top1_family]
  )
  resolvable <- !is.na(assignment$top1_family) & !is.na(top1_resolution_parent)
  if (!any(resolvable)) {
    return(assignment)
  }
  unresolved <- rep(FALSE, nrow(assignment))
  annotation <- rep(NA_character_, nrow(assignment))
  for (f1 in unique(assignment$top1_family[resolvable])) {
    rows <- which(resolvable & assignment$top1_family == f1)
    resolved <- if (bounded) {
      .resolution_gap_bounded(
        f1,
        test_index[rows],
        predictive,
        resolution_context,
        cross_competition$cross$state
      )
    } else {
      .resolution_gap(
        f1, test_index[rows], predictive, resolution_context
      )
    }
    if (is.null(resolved)) {
      next
    }
    assignment$resolution_gap_log_bf[rows] <- resolved$gap
    selected <- !is.na(resolved$gap) & resolved$gap < tau_resolution_bf
    hit <- rows[selected]
    if (length(hit) == 0L) {
      next
    }
    unresolved[hit] <- TRUE
    hit_argmax <- resolved$argmax_member[selected]
    set_label <- paste0(
      resolved$members,
      "[",
      resolution_context$level[resolved$members],
      "]",
      collapse = "+"
    )
    annotation[hit] <- paste0(
      "shared_parent_unresolved:shared_",
      resolved$role,
      "=",
      resolved$parent_id,
      ":f1=",
      f1,
      "[",
      resolution_context$level[[f1]],
      "]",
      ":argmax=",
      hit_argmax,
      "[",
      resolution_context$level[hit_argmax],
      "]",
      ":set=",
      set_label
    )
  }
  if (!any(unresolved)) {
    return(assignment)
  }
  for (index in which(unresolved)) {
    token <- "shared_parent_unresolved;"
    if (!grepl(token, assignment$reject_reason[[index]], fixed = TRUE)) {
      assignment$reject_reason[[index]] <- paste0(
        assignment$reject_reason[[index]],
        token
      )
    }
  }
  assignment$assigned_family[unresolved] <- "REJECT"
  assignment$status[unresolved] <- "REJECT"
  assignment$shared_parent_annotation[unresolved] <- annotation[unresolved]
  assignment
}

# Read-only annotation: a relation-gate rejection against a 0P top-1 family
# carries the frozen reference check's provisional parent pair (never a topology edge).
.provisional_annotation <- function(assignment, reference_check) {
  pairs <- if (is.null(reference_check)) {
    NULL
  } else {
    reference_check$provisional_parent_pairs
  }
  if (is.null(pairs) || nrow(pairs) == 0L) {
    return(assignment)
  }
  rejected <- assignment$status == "REJECT" & (
    grepl("half_sib_like;", assignment$reject_reason, fixed = TRUE) |
      grepl(
        "insufficient_relationship_information;",
        assignment$reject_reason,
        fixed = TRUE
      )
  )
  rejected[is.na(rejected)] <- FALSE
  if (!any(rejected)) {
    return(assignment)
  }
  pair_index <- match(assignment$top1_family, pairs$family_id)
  for (index in which(rejected)) {
    row_n <- pair_index[[index]]
    if (is.na(row_n)) {
      next
    }
    pair_row <- pairs[row_n, , drop = FALSE]
    provisional_pair <- identical(pair_row$status, "PROVISIONAL_PARENT_PAIR") &&
      (.has_id(pair_row$sire_id) || .has_id(pair_row$dam_id))
    if (!provisional_pair) {
      next
    }
    segment <- .provisional_pair_segment(pair_row)
    existing <- assignment$shared_parent_annotation[[index]]
    assignment$shared_parent_annotation[[index]] <- if (is.na(existing)) {
      segment
    } else {
      paste0(existing, ";", segment)
    }
  }
  assignment
}

.provisional_pair_segment <- function(pair_row) {
  corrected <- sprintf("%.3f", pair_row$corrected_log_bf)
  segments <- character(0)
  if (.has_id(pair_row$sire_id)) {
    segments <- c(segments, paste0(
      "provisional_parent:sire=",
      pair_row$sire_id,
      "(best_vs_second_corrected=",
      corrected,
      ")"
    ))
  }
  if (.has_id(pair_row$dam_id)) {
    segments <- c(segments, paste0(
      "provisional_parent:dam=",
      pair_row$dam_id,
      "(best_vs_second_corrected=",
      corrected,
      ")"
    ))
  }
  paste(segments, collapse = ";")
}

.add_relationship_topk <- function(topk, predictive,
                                        cross_competition = NULL) {
  bounded <- !is.null(cross_competition) &&
    identical(cross_competition$cross$layout, "bounded")
  # Under `screened` the X portion of `topk` holds only scored pairs. A partial
  # scan therefore publishes a local ranking, not a complete top-k. The
  # per-individual coverage marker travels with every top-k row so a reader
  # cannot mistake it for the full scan's ranking (design section 4.6.5.5).
  screened <- bounded && isTRUE(cross_competition$cross$screened)
  state <- if (bounded) cross_competition$cross$state else NULL
  relation <- if (bounded) cross_competition$cross$relation else NULL
  # One certificate read for the whole list; the per-individual match in the
  # loop would make this quadratic in the number of test individuals.
  coverage <- if (screened) {
    certificate <- .x_scope_certificate(cross_competition, names(topk))
    list(
      incomplete = stats::setNames(
        !(.x_top1_covered(certificate) %in% TRUE),
        names(topk)
      ),
      # `top1_proven` says only that the first place cannot be overturned.
      # An exact scan fixes the whole ordering of the scored pairs, so every
      # X row in the published top-k is proven; a partial scan proves none of
      # them, including its first row. An individual with no top score has no
      # ranking to prove.
      proven = stats::setNames(
        (certificate$exact %in% TRUE) & !is.na(certificate$top_log_bf),
        names(topk)
      )
    )
  } else {
    NULL
  }
  for (individual_id in names(topk)) {
    current <- topk[[individual_id]]
    if (nrow(current) == 0L) {
      next
    }
    if (screened) {
      current$x_search_incomplete <- rep.int(
        coverage$incomplete[[individual_id]],
        nrow(current)
      )
      current$x_topk_proven <- rep.int(
        coverage$proven[[individual_id]],
        nrow(current)
      )
    }
    is_x <- if (bounded) {
      current$family_id %in% state$x_ids
    } else {
      rep(FALSE, nrow(current))
    }
    if (screened) {
      # Business rows inherit the individual's search state above; the proof
      # marker is about the X ranking, so it stays NA on them.
      current$x_topk_proven[!is_x] <- NA
    }
    current$relation_gap_log_bf <- rep(NA_real_, nrow(current))
    current$relationship_effective_marker_count <- rep(NA_integer_, nrow(current))
    current$top_alternative_relationship <- rep(NA_character_, nrow(current))
    current$top_alternative_family <- rep(NA_character_, nrow(current))
    if (any(!is_x)) {
      base_ids <- current$family_id[!is_x]
      current$relation_gap_log_bf[!is_x] <- predictive$relation_gap_matrix[
        individual_id,
        base_ids
      ]
      current$relationship_effective_marker_count[!is_x] <-
        predictive$relationship_effective_marker_count[
          individual_id,
          base_ids
        ]
      current$top_alternative_relationship[!is_x] <- unname(
        predictive$top_alternative_relationship[
          individual_id,
          base_ids
        ]
      )
      current$top_alternative_family[!is_x] <- unname(
        predictive$top_alternative_family[
          individual_id,
          base_ids
        ]
      )
    }
    if (bounded && any(is_x)) {
      row <- match(individual_id, state$test_ids)
      x_slot <- vapply(which(is_x), function(position) {
        .cross_state_slot(
          state,
          row,
          match(current$family_id[[position]], state$x_ids)
        )
      }, integer(1))
      index <- cbind(row, x_slot)
      current$relation_gap_log_bf[is_x] <-
        state$slot_loglik[index] - relation$alternative_loglik[[row]]
      current$relationship_effective_marker_count[is_x] <-
        state$slot_relationship_effective[index]
      current$top_alternative_relationship[is_x] <-
        relation$relationship[[row]]
      current$top_alternative_family[is_x] <-
        relation$family_id[[row]]
      if (!is.null(state$slot_alternative_loglik)) {
        current$relation_gap_log_bf[is_x] <-
          state$slot_loglik[index] - state$slot_alternative_loglik[index]
        current$top_alternative_relationship[is_x] <- state$slot_alternative_relationship[index]
        current$top_alternative_family[is_x] <- state$slot_alternative_family[index]
      }
    }
    if (!is.null(cross_competition$cross$absolute_gate)) {
      x_rows <- current$family_id %in% cross_competition$x_ids
      current$score[x_rows] <- current$conditional_log_bf[x_rows] +
        current$family_log_prior_odds[x_rows]
    }
    topk[[individual_id]] <- current
  }
  topk
}

.decide_assignments <- function(test_ids, family_ids, top_k, score_mat,
                                     conditional_score_mat, effective_mat,
                                     reliability_mat, conflict_mat,
                                     conflict_effective_mat, mode_table,
                                     reference_family_table, record_log_bf,
                                     prior,
                                     min_effective_markers, tau_known_bf,
                                     tau_gap_bf, max_conflict, backend,
                                     n_cores = 1L, x_state = NULL,
                                     posterior = NULL) {
  if (!is.null(x_state)) {
    return(.decide_bounded(
      test_ids = test_ids,
      family_ids = family_ids,
      top_k = top_k,
      score_mat = score_mat,
      conditional_score_mat = conditional_score_mat,
      effective_mat = effective_mat,
      reliability_mat = reliability_mat,
      conflict_mat = conflict_mat,
      conflict_effective_mat = conflict_effective_mat,
      mode_table = mode_table,
      reference_family_table = reference_family_table,
      record_log_bf = record_log_bf,
      prior = prior,
      min_effective_markers = min_effective_markers,
      tau_known_bf = tau_known_bf,
      tau_gap_bf = tau_gap_bf,
      max_conflict = max_conflict,
      backend = backend,
      n_cores = n_cores,
      x_state = x_state,
      posterior = posterior
    ))
  }
  context <- list(
    family_ids = family_ids,
    top_k = min(top_k, length(family_ids)),
    conditional = conditional_score_mat,
    effective = effective_mat,
    reliability = reliability_mat,
    conflict = conflict_mat,
    conflict_effective = conflict_effective_mat,
    modes = mode_table,
    references = reference_family_table,
    record = record_log_bf,
    prior = prior,
    min_effective = min_effective_markers,
    tau_known = tau_known_bf,
    tau_gap = tau_gap_bf,
    max_conflict = max_conflict
  )
  # The compiled top-k kernel requires at least one scored family; the pure-R
  # branch below already covers the zero-family degenerate case by emitting an
  # empty assignment row and an empty top-k frame per test individual.
  use_cpp <- length(family_ids) > 0L && backend != "R" &&
    .native_kernel_available("topk_cpp", backend, "top-k ranking")
  ranked <- if (use_cpp) {
    .topk_indices_cpp(score_mat, family_ids, length(family_ids))
  } else {
    NULL
  }
  n_test <- length(test_ids)
  if (use_cpp) {
    return(.decide_ranked(
      test_ids = test_ids,
      score_mat = score_mat,
      ranked = ranked,
      context = context,
      n_cores = n_cores
    ))
  }
  # Terminal decision stage (design §10.5.4): the task axis is the number of
  # test individuals. The serial path runs the **exact same** piece of code as
  # the blocked path, `.decide_assignments_piece()`, only with `rows`
  # covering the full set; numerically there is no second path to diverge.
  piece <- function(rows) {
    .decide_assignments_piece(
      rows = rows,
      test_ids = test_ids,
      family_ids = family_ids,
      score_mat = score_mat,
      context = context
    )
  }
  blocks <- .decide_blocks(n_test, n_cores)
  merged <- if (is.null(blocks)) {
    piece(seq_len(n_test))
  } else {
    .merge_decision_pieces(
      pieces = .parallel_map_blocks(blocks, piece, n_cores),
      test_ids = test_ids
    )
  }
  assignment_rows <- merged$assignment_rows
  topk <- merged$topk
  # Root cause (measured 2026-09-19): `.empty_assignment_row` omitted the
  # parent_evidence_count / ref_sib_evidence_count columns of `.decide_one`,
  # so an empty row (37 columns) was two columns narrower than a scored row
  # (39 columns). The special case described above is "zero families => every
  # test individual takes the empty row", where all rows have the same width;
  # but when **only some** individuals have all-NA score rows (for example,
  # their genotype row is entirely missing, so `.rank_family_indices` returns
  # zero length), the two row shapes are mixed and the rbind below fails with
  # "numbers of columns of arguments do not match".
  # That drift has been fixed inside `.empty_assignment_row` (which also
  # aligned the NA convention for effective_block_count); the two constructors
  # now produce the same column set in the same order.
  #
  # The code below only checks invariants; it never adds, drops, or reorders
  # columns. The former `.align_assignment_rows` padded columns using the
  # widest row as a template, which could **silently corrupt results** when
  # column names drifted (see the note on `.check_assignment_rows`).
  # Such inconsistencies must produce an explicit error, never a fallback that
  # hides the drift.
  # Column order is unified by `.canonical_assign_cols` at the single
  # exit of `assign_families()`; it is not redefined here.
  .check_assignment_rows(assignment_rows)
  assignment <- do.call(rbind, assignment_rows)
  rownames(assignment) <- NULL
  list(assignment = assignment, topk = topk)
}

# Whether and how to block the terminal decision stage: the task axis is the
# **number of test individuals** (design §10.5.5 rule 2). Blocks are
# contiguous position ranges, `k = min(n_cores, N)`; when more lanes are
# requested than there are tasks, dispatch by task count. With one lane, or a
# single individual, nothing is dispatched (returns NULL and the caller runs
# the same single call on the full set); zero test individuals likewise
# dispatch nothing, leaving current behavior unchanged.
.decide_blocks <- function(n_test, n_cores) {
  if (n_cores <= 1L || n_test <= 1L) {
    return(NULL)
  }
  blocks <- parallel::splitIndices(n_test, min(as.integer(n_cores), n_test))
  if (length(blocks) <= 1L) NULL else blocks
}

# Pure-R decision for one piece (a contiguous run of test individuals). The
# serial path calls the same function with `rows` covering the full set; both
# paths share one implementation, so there is no second path for numbers to
# diverge. Per-individual calculation order is identical to the original loop:
# top-k rows first, then decision rows.
.decide_assignments_piece <- function(rows, test_ids, family_ids, score_mat,
                                           context) {
  assignment_rows <- vector("list", length(rows))
  topk <- vector("list", length(rows))
  for (position in seq_along(rows)) {
    index <- rows[[position]]
    individual_id <- test_ids[[index]]
    scores <- stats::setNames(
      as.numeric(score_mat[individual_id, , drop = TRUE]),
      family_ids
    )
    order_index <- .rank_family_indices(scores, family_ids)
    if (length(order_index) == 0L) {
      assignment_rows[[position]] <- .empty_assignment_row(individual_id)
      topk[[position]] <- .empty_topk()
      next
    }
    topk[[position]] <- .topk_row(
      individual_id,
      scores,
      order_index,
      context
    )
    assignment_rows[[position]] <- .decide_one(
      individual_id,
      scores,
      order_index,
      context
    )
  }
  names(topk) <- test_ids[rows]
  list(rows = rows, assignment_rows = assignment_rows, topk = topk)
}

# Position and payload-shape checks for one piece: positions must continue
# **directly after the previous piece** (no duplicates, no gaps), list names
# must match `test_ids[span]` exactly, and the number of decision rows must
# equal the number of individuals in the piece. Any failure is an error: no
# padding, no reordering, no dropping pieces (design §10.5.5 rule 2).
.decision_piece_span <- function(piece, position, n_pieces, at, n_test,
                                      test_ids) {
  rows <- piece$rows
  n_rows <- length(rows)
  if (!is.integer(rows) || n_rows < 1L || at + n_rows > n_test) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries {n_rows} test",
        "individual{?s} at position {at + 1L}, past the {n_test} test",
        "individual{?s}."
      ),
      "x" = paste(
        "Blocks are merged by original position, so the total must be exactly",
        "the individuals this call decides."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  span <- at + seq_len(n_rows)
  if (!identical(rows, span) || !identical(names(piece$topk), test_ids[span])) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} does not line up on the",
        "original positions."
      ),
      "x" = paste(
        "Its rows must be test individuals {at + 1L}-{at + n_rows}, in that",
        "order, and its top-k entries must carry those same names."
      ),
      "i" = "The call aborts rather than returning mislabelled rows."
    ))
  }
  span
}

# Checks for the decision-row reassembly path: the compiled path's piece
# carries posterior weights and top-k rows, not decision rows. Four checks;
# failing any one makes reassembly invalid (design §10.5.5 rule 2):
#
#   1. the number of rows equals the number of individuals in the piece;
#   2. each row is a one-row data.frame;
#   3. within the piece, every row has exactly the column names and column
#      types of the first row;
#   4. the `individual_id` in row k is exactly `test_ids[span[k]]` — this is
#      the most important check: merging is positional, so if rows within a
#      piece swap places the first three checks still pass, and the swapped
#      rows would be written back as the individuals at those positions
#      without any error.
.decision_rows_check <- function(piece, span, position, n_pieces, test_ids) {
  rows <- piece$assignment_rows
  if (length(rows) != length(span)) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries",
        "{length(rows)} assignment row{?s} for {length(span)}",
        "test individual{?s}."
      ),
      "x" = "One row per individual is what the serial path builds.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  reference <- rows[[1L]]
  if (!is.data.frame(reference) || nrow(reference) != 1L) {
    cli::cli_abort(c(
      paste(
        "Decision block {position} of {n_pieces} carries an assignment row",
        "that is not a one-row data frame."
      ),
      "x" = "Every row the serial path builds is a one-row data frame.",
      "i" = "The call aborts rather than returning malformed rows."
    ))
  }
  reference_names <- names(reference)
  reference_types <- vapply(reference, typeof, character(1))
  for (k in seq_along(rows)) {
    row <- rows[[k]]
    if (!is.data.frame(row) || nrow(row) != 1L ||
      !identical(names(row), reference_names) ||
      !identical(vapply(row, typeof, character(1)), reference_types)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} carries assignment rows of",
          "different shape at row {k}."
        ),
        "x" = paste(
          "Column names, column order and column types must match the first row",
          "of the same block: {.val {reference_names}}."
        ),
        "i" = "The call aborts rather than returning rows built by two different constructors."
      ))
    }
    row_id <- row[["individual_id"]]
    expected_id <- test_ids[[span[[k]]]]
    if (!identical(row_id, expected_id)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} carries a row for another",
          "individual at position {span[[k]]}."
        ),
        "x" = paste(
          "That position is {.val {expected_id}}; the row there carries",
          "{.val {(.parallel_show(row_id))}}."
        ),
        "i" = paste(
          "Rows are merged by position, so this row would be returned as another",
          "individual's result."
        )
      ))
    }
  }
  invisible(piece)
}

# Decision-row reassembly: the merge key is **position**, not piece number;
# the number of pieces equals the number of dispatch lanes, and the reassembled
# order is the original `test_ids` order (design §10.5.5 rule 2).
.merge_decision_pieces <- function(pieces, test_ids) {
  n_test <- length(test_ids)
  n_pieces <- length(pieces)
  assignment_rows <- vector("list", n_test)
  topk <- vector("list", n_test)
  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    span <- .decision_piece_span(
      piece, position, n_pieces, at, n_test, test_ids
    )
    .decision_rows_check(piece, span, position, n_pieces, test_ids)
    assignment_rows[span] <- unname(piece$assignment_rows)
    topk[span] <- unname(piece$topk)
    at <- at + length(span)
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The decision blocks cover {at} of {n_test} test individual{?s}.",
      "x" = paste(
        "A gap means some individuals were never decided; a duplicate means",
        "some were decided twice."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  names(topk) <- test_ids
  list(assignment_rows = assignment_rows, topk = topk)
}

# Reassembly path for the compiled route: the same position checks, with the
# payload replaced by the two posterior-weight vectors and the top-k rows.
.merge_ranked_pieces <- function(pieces, test_ids) {
  n_test <- length(test_ids)
  n_pieces <- length(pieces)
  posterior_family <- rep(NA_real_, n_test)
  posterior_unknown <- rep(NA_real_, n_test)
  topk <- vector("list", n_test)
  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    span <- .decision_piece_span(
      piece, position, n_pieces, at, n_test, test_ids
    )
    if (!is.double(piece$posterior_family) ||
      !is.double(piece$posterior_unknown) ||
      length(piece$posterior_family) != length(span) ||
      length(piece$posterior_unknown) != length(span)) {
      cli::cli_abort(c(
        paste(
          "Decision block {position} of {n_pieces} does not line up on the",
          "posterior weights."
        ),
        "x" = "One double per individual, as in the serial path.",
        "i" = "The call aborts rather than returning mislabelled rows."
      ))
    }
    posterior_family[span] <- piece$posterior_family
    posterior_unknown[span] <- piece$posterior_unknown
    topk[span] <- unname(piece$topk)
    at <- at + length(span)
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The decision blocks cover {at} of {n_test} test individual{?s}.",
      "x" = paste(
        "A gap means some individuals were never decided; a duplicate means",
        "some were decided twice."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  names(topk) <- test_ids
  list(
    posterior_family = posterior_family,
    posterior_unknown = posterior_unknown,
    topk = topk
  )
}

# Check that a set of decision rows agrees exactly on column set, column
# order, and column type; raise an explicit error otherwise.
#
# Column type is part of the same check: when names match but types do not,
# `rbind` widens the whole column to the widest type (an integer column with
# one fractional row becomes a double column), and **the immediate numbers do
# not reveal the difference**; it only shows up when a downstream step reads
# them as integers. Different types mean the two constructors have drifted, so
# this errors for the same reason as above instead of letting `rbind` unify
# them.
#
# Why automatic padding is not an option: padding from the widest row as a
# template can **silently corrupt results** in two situations (measured
# 2026-09-20; both were triggered by the old
# `.align_assignment_rows`):
#   * same width, different names: when two rows have the same ncol but no
#     common column names, the missing-column set equals all template column
#     names, and the all-NA columns produced by `cbind` are then selected by
#     `row[, columns]`; the original row data is lost entirely, returning an
#     all-NA row without error;
#   * extra columns: a column unique to one row is silently dropped by
#     `row[, columns]`, and a same-named column falls back to NA.
# Both are cases of "object inconsistency being hidden", so this now errors
# before merging.
#
# The error reports the index of the first inconsistent row (always compared
# with row 1), the column names it has in excess and is missing relative to
# row 1, the available individual_id, and, when the column set matches but
# order differs, both orders — so it is obvious which row constructor drifted:
# `.empty_assignment_row`, `.decide_one`, or `.decide_ranked`.
.check_assignment_rows <- function(rows) {
  if (length(rows) <= 1L) {
    return(invisible(NULL))
  }
  reference <- names(rows[[1L]])
  reference_types <- vapply(rows[[1L]], typeof, character(1))
  for (index in seq_along(rows)[-1L]) {
    current <- names(rows[[index]])
    if (identical(current, reference)) {
      current_types <- vapply(rows[[index]], typeof, character(1))
      if (identical(current_types, reference_types)) {
        next
      }
      drift <- which(current_types != reference_types)
      stop(
        "Assignment rows have inconsistent column types: row ", index,
        " has the column set of row 1 but ",
        paste0(
          reference[drift], " is ", current_types[drift],
          " where row 1 is ", reference_types[drift],
          collapse = "; "
        ),
        ". All rows must come from the same row constructor; fix the drift at ",
        "the constructor (`.empty_assignment_row`, `.decide_one`, ",
        "`.decide_ranked`) rather than patching the columns here.",
        call. = FALSE
      )
    }
    extra <- setdiff(current, reference)
    absent <- setdiff(reference, current)
    if (length(extra) == 0L && length(absent) == 0L) {
      detail <- paste0(
        "row ", index, " has the same column set but a different column order; ",
        "row 1 order: ", paste(reference, collapse = ", "),
        "; row ", index, " order: ", paste(current, collapse = ", ")
      )
    } else {
      detail <- paste0(
        "row ", index, " is missing ", length(absent), " column(s) present in row 1",
        if (length(absent) > 0L) paste0(" (", paste(absent, collapse = ", "), ")"),
        " and carries ", length(extra), " column(s) absent from row 1",
        if (length(extra) > 0L) paste0(" (", paste(extra, collapse = ", "), ")")
      )
    }
    individual <- ""
    if ("individual_id" %in% names(rows[[index]])) {
      id_value <- as.character(rows[[index]]$individual_id)
      if (length(id_value) >= 1L) {
        individual <- paste0(" (individual_id = ", id_value[[1L]], ")")
      }
    }
    stop(
      "Assignment rows have inconsistent columns: ", detail, individual, ". ",
      "All rows must come from the same row constructor; fix the drift at the ",
      "constructor (`.empty_assignment_row`, `.decide_one`, ",
      "`.decide_ranked`) rather than patching the columns here.",
      call. = FALSE
    )
  }
  invisible(NULL)
}

.decide_ranked <- function(test_ids, score_mat, ranked, context,
                                n_cores = 1L) {
  n_test <- length(test_ids)
  n_family <- length(context$family_ids)
  # Terminal decision stage (design §10.5.4): on the compiled path the two
  # per-individual calculations — posterior weights and top-k rows — are
  # **dispatched once**; both are computed in `.ranked_piece()`. The
  # whole-table vectorized part (top-k indices, assembly of the `assignment`
  # data frame, and the remaining columns derived from whole-table matrix
  # indices) stays in the main process.
  piece <- function(rows) {
    .ranked_piece(
      rows = rows,
      test_ids = test_ids,
      score_mat = score_mat,
      ranked = ranked,
      context = context
    )
  }
  blocks <- .decide_blocks(n_test, n_cores)
  merged <- if (is.null(blocks)) {
    piece(seq_len(n_test))
  } else {
    .merge_ranked_pieces(
      pieces = .parallel_map_blocks(blocks, piece, n_cores),
      test_ids = test_ids
    )
  }
  row_index <- seq_len(n_test)
  has_best <- !is.na(ranked$score[, 1L])
  best_index <- ranked$family_index[, 1L]
  safe_best_index <- best_index
  safe_best_index[!has_best] <- 1L
  best_family <- rep(NA_character_, n_test)
  best_family[has_best] <- context$family_ids[best_index[has_best]]
  best_score <- ranked$score[, 1L]
  best_score[!has_best] <- NA_real_

  reference_index <- match(context$family_ids, context$references$family_id)
  references <- context$references[reference_index, , drop = FALSE]
  mode_index <- match(context$family_ids, context$modes$family_id)
  modes <- context$modes[mode_index, , drop = FALSE]
  mode_label <- vapply(modes$mode, .result_mode_label, character(1))
  equivalence <- references$equivalence_id
  best_equivalence <- equivalence[safe_best_index]
  best_equivalence[!has_best] <- NA

  second_index <- rep(NA_integer_, n_test)
  if (n_family >= 2L) {
    for (rank in 2:n_family) {
      unresolved <- has_best & is.na(second_index) & !is.na(ranked$score[, rank])
      if (!any(unresolved)) {
        break
      }
      candidate_index <- ranked$family_index[, rank]
      candidate_equivalence <- equivalence[candidate_index]
      distinct <- is.na(best_equivalence) | is.na(candidate_equivalence) |
        candidate_equivalence != best_equivalence
      selected <- unresolved & distinct
      second_index[selected] <- candidate_index[selected]
    }
  }
  has_second <- !is.na(second_index)
  safe_second_index <- second_index
  safe_second_index[!has_second] <- 1L
  second_family <- rep(NA_character_, n_test)
  second_family[has_second] <- context$family_ids[second_index[has_second]]
  second_score <- rep(NA_real_, n_test)
  second_score[has_second] <- score_mat[cbind(
    row_index[has_second],
    second_index[has_second]
  )]

  best_matrix_index <- cbind(row_index, safe_best_index)
  second_matrix_index <- cbind(row_index, safe_second_index)
  conditional_score <- context$conditional[best_matrix_index]
  conditional_score[!has_best] <- NA_real_
  second_conditional <- context$conditional[second_matrix_index]
  second_conditional[!has_second] <- NA_real_
  best_effective <- context$effective[best_matrix_index]
  best_effective[!has_best] <- 0L
  best_conflict <- context$conflict[best_matrix_index]
  best_conflict[!has_best] <- NA_real_
  conflict_effective <- context$conflict_effective[best_matrix_index]
  conflict_effective[!has_best] <- 0L
  reliability <- context$reliability[best_matrix_index]
  reliability[!has_best] <- NA_real_

  score_gap <- rep(NA_real_, n_test)
  score_gap[has_best & !has_second] <- Inf
  paired <- has_best & has_second
  score_gap[paired] <- best_score[paired] - second_score[paired]
  same_infinite <- paired & is.infinite(best_score) &
    best_score == second_score
  score_gap[same_infinite] <- 0

  posterior <- list(
    family = merged$posterior_family,
    unknown = merged$posterior_unknown
  )
  single_parent_no_offspring <- if (nrow(references) > 0L) {
    .is_single_parent_no_offspring(references, safe_best_index)
  } else {
    rep(FALSE, n_test)
  }
  reason <- .reject_reasons(
    conditional_score,
    best_effective,
    references$assignment_ready[safe_best_index],
    references$family_identifiable[safe_best_index],
    score_gap,
    best_conflict,
    conflict_effective,
    context,
    has_best,
    error_on_na = FALSE,
    single_parent_no_offspring = single_parent_no_offspring
  )
  rejected <- nzchar(reason)
  if (isTRUE(context$prior$enabled)) {
    unusable <- has_best & !rejected &
      !.posterior_assignment_usable(
        posterior$family, posterior$unknown
      )
    reason[unusable] <- paste0(reason[unusable], "posterior_not_representable;")
    rejected <- nzchar(reason)
  }

  best_record <- unname(context$record[context$family_ids])[safe_best_index]
  best_record[!has_best] <- NA_real_
  second_record <- unname(context$record[context$family_ids])[safe_second_index]
  second_record[!has_second] <- NA_real_
  family_log_prior_odds <- unname(
    context$prior$family_log_odds[context$family_ids]
  )[safe_best_index]
  family_log_prior_odds[!has_best] <- NA_real_
  best_mode <- mode_label[safe_best_index]
  best_mode[!has_best] <- NA_character_
  parent_support <- modes$n_known_parents[safe_best_index]
  parent_support[!has_best] <- 0L
  ref_sib_support <- modes$n_ref_sibs[safe_best_index]
  ref_sib_support[!has_best] <- 0L
  possible_parent_error <- references$parent_status[safe_best_index] == "POSSIBLE_ERROR"
  possible_parent_error[!has_best] <- NA
  possible_ref_sib_mislabel <- references$n_flagged_ref_sibs[safe_best_index] > 0L
  possible_ref_sib_mislabel[!has_best] <- NA
  reference_family_status <- references$status[safe_best_index]
  reference_family_status[!has_best] <- NA_character_
  candidate_family_set <- references$equivalence_set[safe_best_index]
  candidate_family_set[!has_best] <- NA_character_
  family_identifiable <- references$family_identifiable[safe_best_index]
  family_identifiable[!has_best] <- NA
  joint_family_status <- references$joint_status[safe_best_index]
  joint_family_status[!has_best] <- NA_character_
  joint_support_n <- references$joint_support_n[safe_best_index]
  joint_support_n[!has_best] <- NA_integer_
  joint_activated <- references$joint_activated[safe_best_index]
  joint_activated[!has_best] <- FALSE

  assignment <- data.frame(
    individual_id = test_ids,
    assigned_family = ifelse(rejected, "REJECT", best_family),
    status = ifelse(rejected, "REJECT", "ASSIGNED"),
    reject_reason = reason,
    best_mode = best_mode,
    top1_family = best_family,
    top1_score = best_score,
    top1_log_bf = conditional_score,
    top1_conditional_log_bf = conditional_score,
    top1_record_log_bf = best_record,
    top1_family_log_prior_odds = family_log_prior_odds,
    top1_posterior = posterior$family,
    unknown_posterior = posterior$unknown,
    top2_family = second_family,
    top2_score = second_score,
    top2_log_bf = second_conditional,
    top2_conditional_log_bf = second_conditional,
    top2_record_log_bf = second_record,
    score = best_score,
    evidence_score = best_score,
    reliability = reliability,
    confidence = score_gap,
    family_gap_log_bf = score_gap,
    known_vs_unknown_llr = conditional_score,
    unknown_margin = conditional_score,
    effective_marker_count = best_effective,
    effective_block_count = NA_integer_,
    parent_evidence_count = parent_support,
    ref_sib_evidence_count = ref_sib_support,
    parent_support = parent_support,
    ref_sib_support = ref_sib_support,
    possible_parent_error = possible_parent_error,
    possible_ref_sib_mislabel = possible_ref_sib_mislabel,
    reference_family_status = reference_family_status,
    candidate_family_set = candidate_family_set,
    family_identifiable = family_identifiable,
    joint_family_status = joint_family_status,
    joint_support_n = joint_support_n,
    joint_activated = joint_activated,
    stringsAsFactors = FALSE
  )
  list(
    assignment = assignment,
    topk = merged$topk
  )
}

# Posterior weights for one test individual: softmax over the whole score row,
# including the fixed 0 at the end (the unknown class). This copies the body of
# the original loop verbatim; only the row index is supplied by the caller.
.ranked_posterior_row <- function(score_row, best_index) {
  log_weight <- c(score_row, 0)
  finite <- is.finite(log_weight)
  if (!any(finite)) {
    return(list(family = 0, unknown = 0))
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  posterior <- numeric(length(log_weight))
  # `sum()` is a long-double reduction on x86 but a plain double reduction on
  # aarch64 macOS. With one winner and a long tail of tiny weights the two
  # disagree by about 1.1e-10, just over the design's bound against the
  # bounded layout. The blockwise sum keeps that difference near 1e-13 and
  # stays well inside the bound.
  posterior[finite] <- weight / .blockwise_sum(weight)
  list(
    family = posterior[[best_index]],
    unknown = posterior[[length(log_weight)]]
  )
}

# Per-individual assembly for one compiled-path piece: posterior weights and
# top-k rows are computed in the **same dispatch** (design §10.5.4: these two
# loops must not be dispatched separately, each paying the dispatch cost
# again). Row indices are always **global positions**: they index matrices
# built over all test individuals below, and mixing piece-local with global
# indices would read the wrong rows (design §10.5.5 rule 2).
.ranked_piece <- function(rows, test_ids, score_mat, ranked, context) {
  n_rows <- length(rows)
  posterior_family <- rep(NA_real_, n_rows)
  posterior_unknown <- rep(NA_real_, n_rows)
  topk <- vector("list", n_rows)
  enabled <- context$prior$enabled
  for (position in seq_along(rows)) {
    index <- rows[[position]]
    if (enabled && !is.na(ranked$score[index, 1L])) {
      posterior <- .ranked_posterior_row(
        score_mat[index, ],
        ranked$family_index[index, 1L]
      )
      posterior_family[[position]] <- posterior$family
      posterior_unknown[[position]] <- posterior$unknown
    }
    topk[[position]] <- .ranked_topk_row(index, ranked, context)
  }
  names(topk) <- test_ids[rows]
  list(
    rows = rows,
    posterior_family = posterior_family,
    posterior_unknown = posterior_unknown,
    topk = topk
  )
}

# Top-k row for one test individual on the compiled path. `index` is the
# **global row number**: it is used below to build `matrix_index` for indexing
# `context$conditional`, `context$conflict`, and `context$effective`, all
# built over all test individuals (design §10.5.5 rule 2, "original position").
.ranked_topk_row <- function(index, ranked, context) {
  valid_count <- sum(!is.na(ranked$score[index, ]))
  current_k <- min(context$top_k, valid_count)
  if (current_k == 0L) {
    return(.empty_topk())
  }
  rank <- seq_len(current_k)
  family_index <- ranked$family_index[index, rank]
  family_id <- context$family_ids[family_index]
  reference_index <- match(family_id, context$references$family_id)
  mode_index <- match(family_id, context$modes$family_id)
  matrix_index <- cbind(rep.int(index, current_k), family_index)
  structure(
    list(
      rank = rank,
      family_id = family_id,
      score = as.numeric(ranked$score[index, rank]),
      log_bf = as.numeric(context$conditional[matrix_index]),
      conditional_log_bf = as.numeric(context$conditional[matrix_index]),
      record_log_bf = unname(context$record[family_id]),
      family_log_prior_odds = unname(context$prior$family_log_odds[family_id]),
      conflict = as.numeric(context$conflict[matrix_index]),
      effective_marker_count = as.integer(context$effective[matrix_index]),
      effective_block_count = rep.int(NA_integer_, current_k),
      reference_family_status = context$references$status[reference_index],
      candidate_family_set = context$references$equivalence_set[reference_index],
      joint_family_status = context$references$joint_status[reference_index],
      joint_support_n = context$references$joint_support_n[reference_index],
      joint_activated = context$references$joint_activated[reference_index],
      best_mode = vapply(
        context$modes$mode[mode_index],
        .result_mode_label,
        character(1)
      )
    ),
    class = "data.frame",
    row.names = .set_row_names(current_k)
  )
}

.topk_row <- function(individual_id, scores, order_index, context) {
  current_k <- min(context$top_k, length(order_index))
  top_index <- order_index[seq_len(current_k)]
  top_family <- context$family_ids[top_index]
  reference_index <- match(top_family, context$references$family_id)
  mode_index <- match(top_family, context$modes$family_id)
  data.frame(
    rank = seq_len(current_k),
    family_id = top_family,
    score = scores[top_index],
    log_bf = context$conditional[individual_id, top_family],
    conditional_log_bf = context$conditional[individual_id, top_family],
    record_log_bf = unname(context$record[top_family]),
    family_log_prior_odds = unname(context$prior$family_log_odds[top_family]),
    conflict = context$conflict[individual_id, top_family],
    effective_marker_count = context$effective[individual_id, top_family],
    effective_block_count = NA_integer_,
    reference_family_status = context$references$status[reference_index],
    candidate_family_set = context$references$equivalence_set[reference_index],
    joint_family_status = context$references$joint_status[reference_index],
    joint_support_n = context$references$joint_support_n[reference_index],
    joint_activated = context$references$joint_activated[reference_index],
    best_mode = vapply(
      context$modes$mode[mode_index],
      .result_mode_label,
      character(1)
    ),
    stringsAsFactors = FALSE
  )
}

.decide_one <- function(individual_id, scores, order_index, context) {
  best_index <- order_index[[1L]]
  best_family <- context$family_ids[[best_index]]
  best_score <- scores[[best_index]]
  conditional_score <- context$conditional[individual_id, best_family]
  reference <- context$references[
    match(best_family, context$references$family_id),
    ,
    drop = FALSE
  ]
  second_index <- .second_distinct_index(
    order_index,
    context$family_ids,
    context$references,
    best_family
  )
  second_family <- if (is.na(second_index)) {
    NA_character_
  } else {
    context$family_ids[[second_index]]
  }
  second_score <- if (is.na(second_index)) NA_real_ else scores[[second_index]]
  second_conditional <- if (is.na(second_family)) {
    NA_real_
  } else {
    context$conditional[individual_id, second_family]
  }
  second_record <- if (is.na(second_family)) {
    NA_real_
  } else {
    context$record[[second_family]]
  }
  score_gap <- .score_gap(best_score, second_score, second_family)
  best_effective <- context$effective[individual_id, best_family]
  best_conflict <- context$conflict[individual_id, best_family]
  conflict_effective <- context$conflict_effective[individual_id, best_family]
  mode <- context$modes[match(best_family, context$modes$family_id), ]
  posterior <- .assignment_posterior(scores, context$prior$enabled)
  reason <- .reject_reasons(
    conditional_score,
    best_effective,
    reference$assignment_ready[[1L]],
    reference$family_identifiable[[1L]],
    score_gap,
    best_conflict,
    conflict_effective,
    context,
    single_parent_no_offspring =
      isTRUE(.is_single_parent_no_offspring(reference, 1L))
  )
  rejected <- nzchar(reason)
  posterior_check <- .posterior_assignment_check(
    context$prior$enabled, TRUE,
    posterior$family[[best_family]], posterior$unknown,
    reason, rejected
  )
  reason <- posterior_check$reason
  rejected <- posterior_check$rejected
  data.frame(
    individual_id = individual_id,
    assigned_family = if (rejected) "REJECT" else best_family,
    status = if (rejected) "REJECT" else "ASSIGNED",
    reject_reason = reason,
    best_mode = .result_mode_label(mode$mode),
    top1_family = best_family,
    top1_score = best_score,
    top1_log_bf = conditional_score,
    top1_conditional_log_bf = conditional_score,
    top1_record_log_bf = context$record[[best_family]],
    top1_family_log_prior_odds = context$prior$family_log_odds[[best_family]],
    top1_posterior = posterior$family[[best_family]],
    unknown_posterior = posterior$unknown,
    top2_family = second_family,
    top2_score = second_score,
    top2_log_bf = second_conditional,
    top2_conditional_log_bf = second_conditional,
    top2_record_log_bf = second_record,
    score = best_score,
    evidence_score = best_score,
    reliability = context$reliability[individual_id, best_family],
    confidence = score_gap,
    family_gap_log_bf = score_gap,
    known_vs_unknown_llr = conditional_score,
    unknown_margin = conditional_score,
    effective_marker_count = best_effective,
    effective_block_count = NA_integer_,
    parent_evidence_count = mode$n_known_parents,
    ref_sib_evidence_count = mode$n_ref_sibs,
    parent_support = mode$n_known_parents,
    ref_sib_support = mode$n_ref_sibs,
    possible_parent_error = reference$parent_status[[1L]] == "POSSIBLE_ERROR",
    possible_ref_sib_mislabel = reference$n_flagged_ref_sibs[[1L]] > 0L,
    reference_family_status = reference$status[[1L]],
    candidate_family_set = reference$equivalence_set[[1L]],
    family_identifiable = reference$family_identifiable[[1L]],
    joint_family_status = reference$joint_status[[1L]],
    joint_support_n = reference$joint_support_n[[1L]],
    joint_activated = reference$joint_activated[[1L]],
    stringsAsFactors = FALSE
  )
}

.posterior_assignment_usable <- function(family_posterior, unknown_posterior) {
  is.finite(family_posterior) & family_posterior > 0 &
    is.finite(unknown_posterior) &
    unknown_posterior >= 0 & unknown_posterior <= 1
}

.posterior_assignment_check <- function(enabled, present, family_posterior,
                                        unknown_posterior, reason, rejected) {
  if (!isTRUE(enabled) || !isTRUE(present) || rejected ||
      .posterior_assignment_usable(family_posterior, unknown_posterior)) {
    return(list(reason = reason, rejected = rejected))
  }
  list(
    reason = paste0(reason, "posterior_not_representable;"),
    rejected = TRUE
  )
}

.score_gap <- function(best_score, second_score, second_family) {
  if (is.na(second_family)) {
    return(Inf)
  }
  if (is.infinite(best_score) && identical(best_score, second_score)) {
    return(0)
  }
  best_score - second_score
}

.reject_reasons <- function(conditional_score, effective,
                                 assignment_ready, family_identifiable,
                                 score_gap, conflict,
                                 conflict_effective, context,
                                 has_best = NULL, error_on_na = TRUE,
                                 single_parent_no_offspring = NULL) {
  if (error_on_na) {
    raise_missing_value <- function() {
      if (NA) {
        NULL
      }
    }
    if (anyNA(effective) || anyNA(assignment_ready) ||
        anyNA(family_identifiable)) {
      raise_missing_value()
    }
    if (anyNA(conflict_effective) &&
        any(is.na(conflict_effective) & is.finite(conflict) &
              conflict > context$max_conflict)) {
      raise_missing_value()
    }
  }
  if (is.null(has_best)) {
    has_best <- rep(TRUE, length(conditional_score))
  }
  if (is.null(single_parent_no_offspring)) {
    single_parent_no_offspring <- rep(FALSE, length(conditional_score))
  } else {
    single_parent_no_offspring <- rep_len(
      single_parent_no_offspring, length(conditional_score)
    )
  }
  single_parent_no_offspring[is.na(single_parent_no_offspring)] <- FALSE
  reason <- rep("", length(conditional_score))
  reason[!has_best] <- "no_supported_evidence;"
  add_reason <- function(reason, flag, label) {
    selected <- which(has_best & flag %in% TRUE)
    reason[selected] <- paste0(reason[selected], label, ";")
    reason
  }
  reason <- add_reason(reason, is.na(conditional_score), "no_supported_evidence")
  reason <- add_reason(
    reason,
    effective < context$min_effective,
    "insufficient_effective_markers"
  )
  reason <- add_reason(
    reason,
    !is.na(conditional_score) & conditional_score < context$tau_known,
    "known_vs_unknown_below_threshold"
  )
  reason <- add_reason(
    reason,
    !assignment_ready & !single_parent_no_offspring,
    "reference_family_not_ready"
  )
  reason <- add_reason(
    reason,
    !assignment_ready & single_parent_no_offspring,
    "single_parent_without_offspring_evidence"
  )
  reason <- add_reason(
    reason,
    !family_identifiable,
    "non_identifiable_family_set"
  )
  reason <- add_reason(
    reason,
    is.finite(score_gap) & score_gap < context$tau_gap,
    "insufficient_gap"
  )
  reason <- add_reason(
    reason,
    .conflict_over_limit( # nolint: object_usage_linter. # Defined in scoring.R.
      conflict,
      conflict_effective,
      context$min_effective,
      context$max_conflict
    ),
    "conflict_too_high"
  )
  reason
}

.validate_frozen_params <- function(reference_check, genotype,
                                         population_af, error_rate,
                                         error_rate_supplied,
                                         ref_sib_contamination,
                                         contamination_supplied) {
  if (!is.null(population_af)) {
    supplied_af <- .population_af(genotype, population_af)
    if (!isTRUE(all.equal(
      as.numeric(supplied_af),
      as.numeric(reference_check$population_af),
      tolerance = sqrt(.Machine$double.eps)
    ))) {
      cli::cli_abort(
        "`population_af` does not match the frequencies frozen in `reference_check`."
      )
    }
  }
  if (error_rate_supplied) {
    supplied_error <- .normalize_marker_vector(
      error_rate,
      ncol(genotype),
      "error_rate",
      lower = 0,
      upper = 1,
      marker_ids = colnames(genotype)
    )
    if (!isTRUE(all.equal(
      as.numeric(supplied_error),
      as.numeric(reference_check$error_rate),
      tolerance = sqrt(.Machine$double.eps)
    ))) {
      cli::cli_abort(
        "`error_rate` does not match the values frozen in `reference_check`."
      )
    }
  }
  if (contamination_supplied && !isTRUE(all.equal(
    ref_sib_contamination,
    reference_check$params$ref_sib_contamination,
    tolerance = sqrt(.Machine$double.eps)
  ))) {
    cli::cli_abort(
      "`ref_sib_contamination` does not match the value frozen in `reference_check`."
    )
  }
  invisible(TRUE)
}

# Names this run may legitimately not score even though the caller's prior
# carries them. The design 4.6.3 control run re-runs the same input with the
# layer's own addition out of the competition, while the prior was written for
# the full reference and so still names those records; the exact-name check
# below would otherwise abort with "Not scored" on the very families the control
# removed. Only the records this run was allowed to drop are excused, so any
# name outside that set still reports `Not scored`. `"include"` -- the ordinary
# run -- drops nothing.
#
# The exempt set is the drop mask itself, read off the frozen reference check's own family
# table exactly as `.prepare_scoring_refs()` reads it: the increment the
# zero-reference-sibling layer adds on top of the reference it was handed. Composition
# alone is not that set. A `2P+0O` record the reference check concluded wrong, one whose
# parents carry no scoring evidence, and one an authorisation door already made
# bindable are all zero-reference-sibling by composition, yet the control removes none of
# them -- so a prior naming one of those has to come back as `Not scored`
# instead of being quietly dropped here. The unchecked route
# (`reference_policy = "none"`) drops nothing: its blanket trust makes its
# registered records bindable before section 4.6.3 exists, so there is no
# addition for the control to take out and no name it may excuse (ruling of
# 2026-10-10).
.control_drop_priors <- function(research_candidates, family_prior,
                                      family_ids, resolved_references,
                                      parent_entries) {
  if (!identical(research_candidates, "exclude") ||
      length(names(family_prior)) == 0L) {
    return(character(0))
  }
  extras <- setdiff(names(family_prior), family_ids)
  if (length(extras) == 0L) {
    return(character(0))
  }
  families <- resolved_references$ref_check$families
  if (is.null(families) || nrow(families) == 0L) {
    return(character(0))
  }
  scoring_parents <- resolved_references$parents
  layer_added <- .layer_added_mask(families, scoring_parents)
  intersect(extras, families$family_id[layer_added])
}

# `droppable_ids` names the families this run may legitimately not score even
# though the caller's vector carries them: the design 4.6.3 control run takes
# the zero-reference-sibling candidates out of the competition while the prior was written
# for the full reference. Those names are dropped from use without being
# reported, and the total below is still taken over the vector the caller wrote
# -- so the caller's distribution is checked as written and the surviving
# families keep their supplied values exactly.
.check_prior_names <- function(family_prior, family_ids, droppable_ids) {
  supplied_ids <- names(family_prior)
  if (is.null(supplied_ids)) {
    supplied_ids <- character(0)
  }
  if (is.null(names(family_prior)) || anyNA(supplied_ids) ||
      any(!nzchar(supplied_ids)) || anyDuplicated(supplied_ids)) {
    cli::cli_abort(
      "`family_prior` names must be unique, non-missing and nonblank."
    )
  }
  missing_ids <- setdiff(family_ids, supplied_ids)
  unexpected_ids <- setdiff(setdiff(supplied_ids, family_ids), droppable_ids)
  if (length(missing_ids) == 0L && length(unexpected_ids) == 0L) {
    return(invisible(NULL))
  }
  # Name both sides: the strict rule stands, but a caller who wrote a prior
  # for the families of an earlier run has to be told which IDs the scored set
  # gained or lost (0-reference-sibling candidates are the ones that appear now
  # without appearing in the records).
  bullets <- character(0)
  if (length(missing_ids) > 0L) {
    bullets <- c(
      bullets,
      "x" = sprintf("Missing: %s", paste(missing_ids, collapse = ", "))
    )
  }
  if (length(unexpected_ids) > 0L) {
    bullets <- c(
      bullets,
      "x" = sprintf("Not scored: %s", paste(unexpected_ids, collapse = ", "))
    )
  }
  cli::cli_abort(c(
    "Named `family_prior` values must cover the scored family IDs exactly.",
    bullets
  ))
}

.check_prior_distribution <- function(family_prior, unknown_prior) {
  # Both checks read the vector as the caller wrote it, before the dropped names
  # come out: a name this run legitimately removes is still part of the
  # distribution the caller supplied, so a control run checks the same values
  # and the same total the full run does. Reading the values after the
  # subsetting would let an impossible probability ride on a dropped candidate
  # -- accepted by the control, refused by the ordinary run, on one and the same
  # vector.
  supplied_total <- sum(family_prior) + unknown_prior
  if (any(!is.finite(family_prior)) || any(family_prior <= 0) ||
      unknown_prior <= 0) {
    cli::cli_abort(
      "All family and unknown prior probabilities must be finite and strictly positive."
    )
  }
  if (abs(supplied_total - 1) > 1e-8) {
    cli::cli_abort("`family_prior` and `unknown_prior` must sum to one.")
  }
  invisible(NULL)
}

.prior_log_odds <- function(family_prior, unknown_prior) {
  family_log_odds <- log(family_prior / unknown_prior)
  unstable <- !is.finite(family_log_odds)
  if (any(unstable)) {
    # The ratio can overflow or underflow before its logarithm even though both
    # probabilities are finite and positive. Recompute only those entries from
    # separate logarithms; ordinary priors keep the original expression bit for
    # bit.
    family_log_odds[unstable] <-
      log(family_prior[unstable]) - log(unknown_prior)
  }
  if (any(!is.finite(family_log_odds))) {
    cli::cli_abort(
      "`family_prior` and `unknown_prior` must produce finite log prior odds."
    )
  }
  family_log_odds
}

.prepare_priors <- function(family_ids, family_prior, unknown_prior,
                                 droppable_ids = character(0)) {
  if (is.null(family_prior) && is.null(unknown_prior)) {
    return(list(
      enabled = FALSE,
      family_prior = NULL,
      unknown_prior = NULL,
      family_log_odds = stats::setNames(numeric(length(family_ids)), family_ids)
    ))
  }
  if (is.null(family_prior) || is.null(unknown_prior)) {
    cli::cli_abort("`family_prior` and `unknown_prior` must be supplied together.")
  }
  checkmate::assert_numeric(family_prior, any.missing = FALSE, min.len = 1)
  checkmate::assert_number(unknown_prior, lower = 0, upper = 1, finite = TRUE)
  .check_prior_names(family_prior, family_ids, droppable_ids)
  .check_prior_distribution(family_prior, unknown_prior)
  family_prior <- family_prior[family_ids]
  list(
    enabled = TRUE,
    family_prior = family_prior,
    unknown_prior = unknown_prior,
    family_log_odds = .prior_log_odds(family_prior, unknown_prior)
  )
}

.decision_score <- function(conditional_score, family_log_prior_odds) {
  family_ids <- colnames(conditional_score)
  sweep(conditional_score, 2L, family_log_prior_odds[family_ids], "+")
}

# Assignment-only normalizer. The ref_check normalizer keeps the original `sum()`
# reduction because it feeds reference-sibling classifications, parent posteriors and
# responsibility updates. This copy uses the blockwise sum so the full-column
# assignment posterior stays inside the design's 1e-10 bound against the
# bounded layout without moving the reference check path.
.norm_assign_log_weights <- function(log_weight) {
  finite <- is.finite(log_weight)
  out <- stats::setNames(numeric(length(log_weight)), names(log_weight))
  if (!any(finite)) {
    return(out)
  }
  maximum <- max(log_weight[finite])
  weight <- exp(log_weight[finite] - maximum)
  out[finite] <- weight / .blockwise_sum(weight)
  out
}

.assignment_posterior <- function(score, enabled) {
  if (!enabled) {
    return(list(
      family = stats::setNames(rep(NA_real_, length(score)), names(score)),
      unknown = NA_real_
    ))
  }
  posterior <- .norm_assign_log_weights(c(score, UNKNOWN = 0))
  list(
    family = posterior[seq_along(score)],
    unknown = posterior[[length(posterior)]]
  )
}

# A scored candidate is structurally 1P+0O when its recorded composition is
# `1P+0O` or its qualification tier was set to `PARENT_OFFSPRING_EVIDENCE`
# because zero effective reference siblings entered scoring.
.is_single_parent_no_offspring <- function(references, index = NULL) {
  if (is.null(references) || nrow(references) == 0L) {
    return(logical(0))
  }
  comp <- if ("reference_composition" %in% names(references)) {
    references$reference_composition %in% "1P+0O"
  } else {
    rep(FALSE, nrow(references))
  }
  tier <- if ("qualification_tier" %in% names(references)) {
    references$qualification_tier %in% "PARENT_OFFSPRING_EVIDENCE"
  } else {
    rep(FALSE, nrow(references))
  }
  out <- comp | tier
  if (is.null(index)) out else out[index]
}

.unchecked_family_table <- function(parent_entries, ref_sib_table,
                                    genotype = NULL) {
  family_ids <- union(names(parent_entries), unique(ref_sib_table$family_id))
  complete_parents <- .complete_parent_entries(parent_entries, family_ids)
  equivalence <- .parent_equivalence(complete_parents, family_ids)
  n_usable_parents <- vapply(complete_parents, .known_parent_count, integer(1))
  effective_ref <- .effective_ref_sib_mask( # nolint: object_usage_linter. # Cross-file helper.
    ref_sib_table,
    genotype
  )
  n_confirmed_ref_sibs <- as.integer(table(factor(
    ref_sib_table$family_id[effective_ref],
    levels = family_ids
  )))
  composition <- paste0(n_usable_parents, "P+", n_confirmed_ref_sibs, "O")
  data.frame(
    family_id = family_ids,
    status = "NOT_CHECKED",
    # Adjudication of 2026-10-08 (Q1): this column says the reference
    # authorised the record *and* that it can structurally carry a label. On
    # this route nothing was verified at all -- every record rests on the
    # caller's blanket trust, recorded as `external_authorised` -- but even
    # that trust cannot separate a `1P+0O` record's full-sib model from the
    # corresponding half-sib model (design 4.6 / 4.9), so such a record is
    # never assignment-ready. It is still scored and diagnosed.
    assignment_ready = !(n_usable_parents == 1L & n_confirmed_ref_sibs == 0L),
    external_authorised = TRUE,
    parent_status = "NOT_CHECKED",
    n_usable_parents = n_usable_parents,
    n_confirmed_ref_sibs = n_confirmed_ref_sibs,
    # Same composition spelling the checked table carries (reference_check.R),
    # built from the counts this side has: parents known vs reference siblings recorded.
    # Without it the unchecked route cannot tell a `1P+0O` record from any
    # other, and design 3.3 / 4.6 requires that such a record -- a single
    # parent with no offspring evidence of its own -- be scored and diagnosed
    # but never carry a business label, on this route as much as on any other.
    reference_composition = composition,
    n_flagged_ref_sibs = 0L,
    closest_confusing_family = NA_character_,
    equivalence_id = equivalence$equivalence_id,
    equivalence_set = equivalence$equivalence_set,
    family_identifiable = equivalence$family_identifiable,
    validation_source = "not_checked",
    stringsAsFactors = FALSE
  )
}

.joint_family_fields <- function(family_table) {
  if (!"reference_assignment_ready" %in% names(family_table)) {
    family_table$reference_assignment_ready <-
      .reference_authorised(family_table)
  }
  if (!"joint_seed_eligible" %in% names(family_table)) {
    family_table$joint_seed_eligible <- family_table$assignment_ready
  }
  if (!"joint_seed_source" %in% names(family_table)) {
    family_table$joint_seed_source <- ifelse(
      family_table$assignment_ready,
      "frozen_reference",
      "none"
    )
  }
  # Length-aware defaults: the zero-eligible-reference result (design 2.5)
  # carries an checked family table with zero rows, which scalar recycling
  # cannot fill.
  if (!"joint_support_n" %in% names(family_table)) {
    family_table$joint_support_n <- rep(0L, nrow(family_table))
  }
  if (!"joint_support_weight" %in% names(family_table)) {
    family_table$joint_support_weight <- rep(0, nrow(family_table))
  }
  if (!"joint_activated" %in% names(family_table)) {
    family_table$joint_activated <- rep(FALSE, nrow(family_table))
  }
  if (!"joint_status" %in% names(family_table)) {
    family_table$joint_status <- rep("NOT_RUN", nrow(family_table))
  }
  family_table
}

.second_distinct_index <- function(order_index, family_ids,
                                        reference_family_table,
                                        best_family) {
  if (length(order_index) < 2L) {
    return(NA_integer_)
  }
  equivalence <- stats::setNames(
    reference_family_table$equivalence_id,
    reference_family_table$family_id
  )
  best_equivalence <- equivalence[[best_family]]
  for (index in order_index[-1L]) {
    family_id <- family_ids[[index]]
    if (is.na(best_equivalence) || is.na(equivalence[[family_id]]) ||
          equivalence[[family_id]] != best_equivalence) {
      return(as.integer(index))
    }
  }
  NA_integer_
}

.ensure_conflict_diagnostics <- function(assignment) {
  diagnostic_names <- names(.empty_conflict_diagnostics(1L)) # nolint: object_usage_linter. # scoring.R
  missing <- setdiff(diagnostic_names, names(assignment))
  if (length(missing)) {
    defaults <- .empty_conflict_diagnostics(nrow(assignment)) # nolint: object_usage_linter. # scoring.R
    assignment[missing] <- defaults[missing]
  }
  assignment
}

.write_conflict_diagnostics <- function(assignment, diagnostics, rows) {
  assignment <- .ensure_conflict_diagnostics(assignment)
  for (field in names(diagnostics)) {
    assignment[[field]][rows] <- diagnostics[[field]]
  }
  assignment
}

.merge_reject_reason <- function(reason, add, remove = character()) {
  vapply(reason, function(current) {
    if (is.na(current)) {
      current <- ""
    }
    tokens <- strsplit(current, ";", fixed = TRUE)[[1L]]
    tokens <- tokens[nzchar(tokens) & !tokens %in% c(remove, add)]
    paste0(paste(c(tokens, add), collapse = ";"), ";")
  }, character(1L), USE.NAMES = FALSE)
}

.registered_conflict_review <- function(assignment, genotype, parents, population_af,
                                        error_rate, min_effective_markers, action,
                                        latent_competition = NULL, max_conflict = NULL,
                                        conflict_mat = NULL, conflict_effective_mat = NULL) {
  assignment <- .ensure_conflict_diagnostics(assignment)
  assigned <- assignment$status == "ASSIGNED"
  family <- ifelse(assigned, assignment$assigned_family, assignment$top1_family)
  parent_ids <- function(field) {
    ids <- vapply(parents, function(parent) {
      value <- parent[[field]]
      if (is.null(value)) NA_character_ else as.character(value)[[1L]]
    }, character(1L))
    unname(ids[match(family, names(parents))])
  }
  sire <- parent_ids("sire_id")
  dam <- parent_ids("dam_id")
  latent <- rep(FALSE, nrow(assignment))
  if (!is.null(latent_competition)) {
    nodes <- latent_competition$nodes
    node_index <- match(assignment$top1_family, nodes$node_id)
    latent <- !is.na(node_index)
    known_sire <- nodes$known_role[node_index[latent]] == "sire"
    known_id <- nodes$known_parent_id[node_index[latent]]
    sire[latent] <- ifelse(known_sire, known_id, NA_character_)
    dam[latent] <- ifelse(known_sire, NA_character_, known_id)
  }
  registered <- !latent & family %in% names(parents)
  reviewed <- registered | latent
  observed <- effective <- rep(NA_real_, nrow(assignment))
  if (!is.null(conflict_mat) && !is.null(conflict_effective_mat) && any(registered)) {
    row <- match(assignment$individual_id, rownames(conflict_mat))
    column <- match(family, colnames(conflict_mat))
    available <- registered & !is.na(row) & !is.na(column)
    index <- cbind(row[available], column[available])
    rate <- conflict_mat[index]
    count <- conflict_effective_mat[index]
    reusable <- is.finite(rate) & !is.na(count)
    selected <- which(available)[reusable]
    observed[selected] <- round(rate[reusable] * count[reusable])
    effective[selected] <- count[reusable]
  }
  fit <- .conflict_fit( # nolint: object_usage_linter. # Defined in scoring.R.
    genotype, assignment$individual_id, sire, dam, population_af, error_rate,
    min_effective_markers, assigned, max_conflict = max_conflict,
    observed = observed, effective = effective
  )
  assignment <- .write_conflict_diagnostics(
    assignment,
    fit$diagnostics[reviewed, , drop = FALSE],
    which(reviewed)
  )
  clear <- which(assigned & !reviewed)
  if (length(clear)) {
    empty <- .empty_conflict_diagnostics(length(clear)) # nolint: object_usage_linter. # scoring.R
    assignment <- .write_conflict_diagnostics(assignment, empty, clear)
  }
  refused <- which(action == "reject" & assigned & fit$diagnostics$conflict_flag %in% TRUE)
  assignment$status[refused] <- "REJECT"
  assignment$assigned_family[refused] <- "REJECT"
  assignment$reject_reason[refused] <- .merge_reject_reason(
    assignment$reject_reason[refused],
    "conflict_too_high"
  )
  if ("label_evidence_scope" %in% names(assignment)) {
    assignment$label_evidence_scope[refused] <- NA_character_
  }
  list(
    assignment = assignment,
    calibration = .record_conflict_fit(fit, "registered families"), # nolint: object_usage_linter. # cross_competition.R
    refused_ids = assignment$individual_id[refused],
    refused_family = family[refused]
  )
}
