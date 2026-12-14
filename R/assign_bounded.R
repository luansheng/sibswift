# ============================================================================
# assign_bounded.R — Bounded assignment layout and decisions
# ============================================================================
#
# Owns the bounded layout switch, X-state extraction and public record order,
# bounded posterior/diagnostics, and bounded piece/decision assembly. Ordinary
# decisions, CSO/SPC, public workflow and result assembly remain in their files.

# ============================================================================
# Bounded-layout setup (design §4.6.4.4, path b2)
# ============================================================================
# These helpers keep `assign_families()`'s own branch count at the repository lint
# limit; each one owns a single layout decision so the reasons stay in one
# place.

# The bounded layout is the default result layout. `store_full_matrices = TRUE`
# keeps the b1 full matrices.
.use_bounded_layout <- function(store_full_matrices, candidate_parents) {
  !isTRUE(store_full_matrices) && !is.null(candidate_parents)
}

# The block state travels inside the cross-competition record; the full layout
# carries no state.
.cross_state_of <- function(cross_competition) {
  if (is.null(cross_competition)) {
    return(NULL)
  }
  if (identical(cross_competition$cross$layout, "bounded")) {
    return(cross_competition$cross$state)
  }
  NULL
}

.x_layout <- function(candidate_parents, cross_competition, bounded_x) {
  if (is.null(candidate_parents) || is.null(cross_competition)) {
    return("none")
  }
  if (bounded_x) "bounded" else "full"
}

# In the bounded layout the X IDs are not matrix columns, but their records
# still carry `record_log_bf` (= NA, as in the full layout); keep them so the X
# top-k rows publish the same value. The public order stays the full layout's
# registered, X, latent order, so both layouts return the same named vector.
.public_record_ids <- function(family_ids, x_state, registered_ids) {
  if (is.null(x_state)) {
    return(family_ids)
  }
  c(
    registered_ids,
    x_state$x_ids,
    family_ids[!family_ids %in% registered_ids]
  )
}

# The bounded layout keeps no X matrix, so a second pass replays the original
# column order (registered, X blocks, latent nodes, unknown) and accumulates
# with compensation per test. Without a prior the two posterior columns stay
# NA and no second pass runs.
.bounded_posterior <- function(x_state, prior, cross_competition,
                                    family_ids, score_mat, genotype, test_ids,
                                    error_rate, population_af, backend,
                                    n_cores = 1L) {
  if (is.null(x_state) || !isTRUE(prior$enabled)) {
    return(NULL)
  }
  # A screened run scored a per-test subset, not the candidate universe. A
  # posterior normalized over that subset would carry a local quantity under
  # a global name, so it is not formed (design section 4.6.5.3).
  if (isTRUE(cross_competition$cross$screened)) {
    return(NULL)
  }
  registered_ids <- cross_competition$registered_family_ids
  if (!identical(
    family_ids[seq_along(registered_ids)],
    registered_ids
  )) {
    cli::cli_abort(c(
      "The bounded posterior pass needs registered families first.",
      "x" = "The decision column order does not start with {.val {registered_ids}}."
    ))
  }
  trailing <- setdiff(seq_along(family_ids), seq_along(registered_ids))
  trailing_ids <- family_ids[trailing]
  maximum <- pmax(
    0,
    .finite_row_max(score_mat),
    x_state$finite_max
  )
  scan <- .cross_posterior_scan( # nolint: object_usage_linter. # Forwarded to the block worker.
    genotype = genotype,
    candidates = cross_competition$candidates,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_competition$cross$cross_block_bytes,
    blocks = cross_competition$cross$blocks,
    score_mat = score_mat,
    registered_ids = registered_ids,
    trailing_ids = trailing_ids,
    maximum = maximum,
    score_offset = x_state$score_offset,
    gate_chunk = cross_competition$cross$posterior_gate,
    gate_any_pass = cross_competition$cross$absolute_gate$any_pass,
    n_cores = n_cores
  )
  list(maximum = maximum, total = scan$number)
}

# The bounded layout ranks the base columns together with the retained X
# slots; no X candidate beyond the retained top two can enter the first two
# of the combined ranking.
.unknown_diagnostics <- function(no_scoring_reference, x_state,
                                      conditional_score_mat, test_ids) {
  if (no_scoring_reference) {
    return(.zero_family_diagnostics(test_ids))
  }
  if (!is.null(x_state)) {
    return(.unknown_ratio_bounded(
      conditional_score_mat, x_state
    ))
  }
  assignment_diagnostics(conditional_score_mat, background = 0)
}

# ============================================================================
# Bounded-layout decisions (design §4.6.4.4, path b2)
# ============================================================================
# The X columns are not part of `score_mat` in the bounded layout. Each row
# combines the base families with the retained X records, applies the same
# `.rank_family_indices()` ordering (score descending, then family ID
# byte order), and reads every X field from the block state. The 39-column
# assignment row and the base 16-column top-k row are assembled field by field
# from `.decide_one()` / `.topk_row()`; no field is approximated.
# A screened run appends its coverage marker to each top-k row afterwards.
# One piece of the bounded decision: a contiguous set of test rows, decided
# exactly as the serial loop decides them. The serial route calls this with
# every row, the dispatch calls it once per block, so there is no second
# implementation to drift. Every input the decision reads comes through
# `context`; nothing here depends on how the rows were split.
.decide_bounded_piece <- function(rows, test_ids, context) {
  family_ids <- context$family_ids
  top_k <- context$top_k
  score_mat <- context$score_mat
  conditional_score_mat <- context$conditional_score_mat
  effective_mat <- context$effective_mat
  reliability_mat <- context$reliability_mat
  conflict_mat <- context$conflict_mat
  conflict_effective_mat <- context$conflict_effective_mat
  mode_table <- context$mode_table
  reference_family_table <- context$reference_family_table
  record_log_bf <- context$record_log_bf
  prior <- context$prior
  posterior <- context$posterior
  use_cpp <- context$use_cpp
  reject_context <- context$reject_context
  x_state <- context$x_state
  x_ids <- x_state$x_ids
  # X reliability follows the same formula as every other row: the X mode
  # row carries two known parents and no reference siblings.
  x_reliability <- function(effective) {
    ifelse(
      effective > 0L,
      1 - exp(-(0.08 * log1p(effective) + 0.35 * 2)),
      0
    )
  }
  assignment_rows <- vector("list", length(rows))
  topk <- vector("list", length(rows))

  for (position in seq_along(rows)) {
    row <- rows[[position]]
    individual_id <- test_ids[[row]]
    n_filled <- x_state$n_filled[[row]]
    if (n_filled > 0L) {
      slot <- seq_len(n_filled)
      x_family <- x_ids[x_state$slot_candidate[row, slot]]
      x_score <- x_state$slot_score[row, slot]
      x_conditional <- x_state$slot_log_bf[row, slot]
      x_effective <- x_state$slot_effective[row, slot]
      x_conflict <- x_state$slot_conflict[row, slot]
      x_conflict_effective <- x_state$slot_conflict_effective[row, slot]
      candidate_family <- c(family_ids, x_family)
      candidate_score <- c(
        as.numeric(score_mat[individual_id, , drop = TRUE]),
        x_score
      )
      candidate_conditional <- c(
        as.numeric(conditional_score_mat[individual_id, , drop = TRUE]),
        x_conditional
      )
      candidate_effective <- c(
        as.integer(effective_mat[individual_id, , drop = TRUE]),
        as.integer(x_effective)
      )
      candidate_reliability <- c(
        as.numeric(reliability_mat[individual_id, , drop = TRUE]),
        x_reliability(x_effective)
      )
      candidate_conflict <- c(
        as.numeric(conflict_mat[individual_id, , drop = TRUE]),
        x_conflict
      )
      candidate_conflict_effective <- c(
        as.integer(conflict_effective_mat[individual_id, , drop = TRUE]),
        as.integer(x_conflict_effective)
      )
    } else {
      candidate_family <- family_ids
      candidate_score <- as.numeric(score_mat[individual_id, , drop = TRUE])
      candidate_conditional <- as.numeric(
        conditional_score_mat[individual_id, , drop = TRUE]
      )
      candidate_effective <- as.integer(
        effective_mat[individual_id, , drop = TRUE]
      )
      candidate_reliability <- as.numeric(
        reliability_mat[individual_id, , drop = TRUE]
      )
      candidate_conflict <- as.numeric(
        conflict_mat[individual_id, , drop = TRUE]
      )
      candidate_conflict_effective <- as.integer(
        conflict_effective_mat[individual_id, , drop = TRUE]
      )
    }

    order_index <- .rank_family_indices(candidate_score, candidate_family)
    if (length(order_index) == 0L) {
      assignment_rows[[position]] <- .empty_assignment_row(individual_id)
      topk[[position]] <- .empty_topk()
      next
    }

    current_k <- min(top_k, length(order_index))
    top_position <- order_index[seq_len(current_k)]
    top_family <- candidate_family[top_position]
    reference_index <- match(top_family, reference_family_table$family_id)
    mode_index <- match(top_family, mode_table$family_id)
    # Same fields as `.ranked_topk_row()` / `.topk_row()`; the two
    # constructors only differ in row names and in the names kept on `score`
    # and `best_mode`, and the full layout publishes whichever one its backend
    # chose. On the pure-R path `score` is named with the family IDs exactly as
    # `scores[top_index]` is there, so `data.frame()` derives the same row
    # names; the compiled path explicitly drops the names.
    topk_fields <- list(
      rank = seq_len(current_k),
      family_id = top_family,
      score = if (use_cpp) {
        as.numeric(candidate_score[top_position])
      } else {
        stats::setNames(candidate_score[top_position], top_family)
      },
      log_bf = candidate_conditional[top_position],
      conditional_log_bf = candidate_conditional[top_position],
      record_log_bf = unname(record_log_bf[top_family]),
      family_log_prior_odds = unname(prior$family_log_odds[top_family]),
      conflict = candidate_conflict[top_position],
      effective_marker_count = candidate_effective[top_position],
      effective_block_count = rep.int(NA_integer_, current_k),
      reference_family_status =
        reference_family_table$status[reference_index],
      candidate_family_set =
        reference_family_table$equivalence_set[reference_index],
      joint_family_status =
        reference_family_table$joint_status[reference_index],
      joint_support_n =
        reference_family_table$joint_support_n[reference_index],
      joint_activated =
        reference_family_table$joint_activated[reference_index],
      best_mode = vapply(
        mode_table$mode[mode_index],
        .result_mode_label,
        character(1)
      )
    )
    topk[[position]] <- if (use_cpp) {
      structure(
        topk_fields,
        class = "data.frame",
        row.names = .set_row_names(current_k)
      )
    } else {
      do.call(data.frame, topk_fields)
    }

    best_position <- order_index[[1L]]
    best_family <- candidate_family[[best_position]]
    best_score <- candidate_score[[best_position]]
    best_conditional <- candidate_conditional[[best_position]]
    reference <- reference_family_table[
      match(best_family, reference_family_table$family_id),
      ,
      drop = FALSE
    ]
    mode <- mode_table[
      match(best_family, mode_table$family_id),
      ,
      drop = FALSE
    ]
    second_index <- .second_distinct_index(
      order_index,
      candidate_family,
      reference_family_table,
      best_family
    )
    second_family <- if (is.na(second_index)) {
      NA_character_
    } else {
      candidate_family[[second_index]]
    }
    second_score <- if (is.na(second_index)) {
      NA_real_
    } else {
      candidate_score[[second_index]]
    }
    second_conditional <- if (is.na(second_index)) {
      NA_real_
    } else {
      candidate_conditional[[second_index]]
    }
    second_record <- if (is.na(second_family)) {
      NA_real_
    } else {
      unname(record_log_bf[[second_family]])
    }
    score_gap <- .score_gap(best_score, second_score, second_family)
    reason <- .reject_reasons(
      best_conditional,
      candidate_effective[[best_position]],
      reference$assignment_ready[[1L]],
      reference$family_identifiable[[1L]],
      score_gap,
      candidate_conflict[[best_position]],
      candidate_conflict_effective[[best_position]],
      reject_context,
      single_parent_no_offspring =
        isTRUE(
          .is_single_parent_no_offspring(reference, 1L) # nolint: object_usage_linter. # Cross-file helper.
        )
    )
    rejected <- nzchar(reason)

    if (isTRUE(prior$enabled) && !is.null(posterior)) {
      maximum <- posterior$maximum[[row]]
      total <- posterior$total[[row]]
      top1_posterior <- if (is.finite(best_score)) {
        exp(best_score - maximum) / total
      } else {
        0
      }
      unknown_posterior <- exp(0 - maximum) / total
    } else {
      top1_posterior <- NA_real_
      unknown_posterior <- NA_real_
    }
    posterior_check <- .posterior_assignment_check(
      prior$enabled, !is.null(posterior),
      top1_posterior, unknown_posterior, reason, rejected
    )
    reason <- posterior_check$reason
    rejected <- posterior_check$rejected

    assignment_rows[[position]] <- data.frame(
      individual_id = individual_id,
      assigned_family = if (rejected) "REJECT" else best_family,
      status = if (rejected) "REJECT" else "ASSIGNED",
      reject_reason = reason,
      best_mode = .result_mode_label(mode$mode[[1L]]),
      top1_family = best_family,
      top1_score = best_score,
      top1_log_bf = best_conditional,
      top1_conditional_log_bf = best_conditional,
      top1_record_log_bf = unname(record_log_bf[[best_family]]),
      top1_family_log_prior_odds = unname(prior$family_log_odds[[best_family]]),
      top1_posterior = top1_posterior,
      unknown_posterior = unknown_posterior,
      top2_family = second_family,
      top2_score = second_score,
      top2_log_bf = second_conditional,
      top2_conditional_log_bf = second_conditional,
      top2_record_log_bf = second_record,
      score = best_score,
      evidence_score = best_score,
      reliability = candidate_reliability[[best_position]],
      confidence = score_gap,
      family_gap_log_bf = score_gap,
      known_vs_unknown_llr = best_conditional,
      unknown_margin = best_conditional,
      effective_marker_count = candidate_effective[[best_position]],
      effective_block_count = NA_integer_,
      parent_evidence_count = mode$n_known_parents[[1L]],
      ref_sib_evidence_count = mode$n_ref_sibs[[1L]],
      parent_support = mode$n_known_parents[[1L]],
      ref_sib_support = mode$n_ref_sibs[[1L]],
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
  names(topk) <- test_ids[rows]
  list(rows = rows, assignment_rows = assignment_rows, topk = topk)
}

# The bounded decision, one lane or several. The block loop and the merge are
# the ones the full layout's pure-R route already uses: contiguous blocks of
# test individuals in original order, merged by position with the identity of
# every row checked. A block is decided by `.decide_bounded_piece()`, and
# the serial route calls that same function with every row -- there is no
# second loop that could drift from the dispatched one. The X state and the
# posterior weights are read by absolute row, so a block's value cannot depend
# on where the cut fell.
.decide_bounded <- function(test_ids, family_ids, top_k, score_mat,
                                 conditional_score_mat, effective_mat,
                                 reliability_mat, conflict_mat,
                                 conflict_effective_mat, mode_table,
                                 reference_family_table, record_log_bf,
                                 prior, min_effective_markers, tau_known_bf,
                                 tau_gap_bf, max_conflict, backend, x_state,
                                 n_cores = 1L, posterior = NULL) {
  n_test <- length(test_ids)
  # The full layout decides top-k rows with one of two constructors: the
  # compiled path uses `.ranked_topk_row()` (numeric row names, named
  # `best_mode`), the pure-R path uses `.topk_row()` (`data.frame()` takes
  # the row names from the named `score` vector and strips every column's
  # names). The predicate below is the one `.decide_assignments()` uses,
  # with the X columns counted as families because the full layout scores them
  # as columns.
  use_cpp <- length(family_ids) + length(x_state$x_ids) > 0L && backend != "R" &&
    .native_kernel_available("topk_cpp", backend, "top-k ranking")
  context <- list(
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
    posterior = posterior,
    use_cpp = use_cpp,
    reject_context = list(
      min_effective = min_effective_markers,
      tau_known = tau_known_bf,
      tau_gap = tau_gap_bf,
      max_conflict = max_conflict
    ),
    x_state = x_state
  )
  piece <- function(rows) {
    .decide_bounded_piece(rows, test_ids, context)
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
  .check_assignment_rows(assignment_rows)
  assignment <- do.call(rbind, assignment_rows)
  rownames(assignment) <- NULL
  list(assignment = assignment, topk = merged$topk)
}
