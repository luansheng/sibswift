# ============================================================================
# cross_state.R — Bounded X state, absorption and posterior scan
# ============================================================================
#
# Owns bounded-layout state slots/bytes, top-two and NA/tie rules, state
# absorption/finish, resolution groups and gaps, posterior scan helpers,
# compensated accumulation and matrix lookup helpers. Block scoring,
# competition, provisional, latent and public workflow remain in their files.

# ============================================================================
# Bounded X aggregation (design §4.6.4.4, path b2)
# ============================================================================
# The bounded layout never materialises the `N_t x C` X matrices. Each block
# is absorbed into one exact per-test state and then dropped. The state keeps
# three different kinds of quantity, each with its own tie rule:
#
#   1. The best `min(top_k, 2)` X records per test under the decision ranking
#      (score descending, family ID byte order) for the public `topk` and the
#      X-set second place (`pair_gap_log_bf`).
#   2. The non-NA maximum and second non-NA maximum under the original column
#      order, for `.matrix_top()` / `.matrix_second()` semantics
#      (X pair gap and provisional rescan input).
#   3. The PHS/MHS/FS maxima over all X candidates with their first tie, for
#      the L alternative; and the finite maximum for the posterior's first
#      pass.
#
# None of these can be reconstructed from another: the top-k ordering and the
# original-column maximum disagree on ties and on NA handling, and the
# resolution set needs a second, targeted scan (design §4.6.4.4 explicitly
# allows it). The state is O(N_t * top_k + N_t) and does not grow with C.

.cross_state_slots <- function(top_k, n_candidates) {
  min(max(as.integer(top_k), 2L), as.integer(n_candidates))
}

# The bounded layout's state is added to the block plan's fixed cost so a
# block is sized against memory that is live while it runs. This is the
# resident size; the plan charges `state_peak_bytes` instead, because the
# state absorber holds the old and the new state at once. Slots carry four
# doubles and four integers; summary vectors are twelve doubles and eight
# integers per test; each shared-parent group carries four value/index pairs
# per test. The ID copies and list overhead are rounded up.
.cross_state_bytes <- function(n_test, top_k, n_candidates,
                                    n_groups = 0L) {
  slots <- .cross_state_slots(top_k, n_candidates)
  (48 * slots + 128 + 64 * as.integer(n_groups)) * n_test +
    64 * n_test + 64 * as.integer(n_groups)
}

# Peak charge for the bounded state. `.cross_state_absorb()` returns the
# next state while the caller's binding still holds the previous one, so the
# resident state and the copy-on-write duplicate of every component the block
# rewrites are live together during the call. The block plan charges this peak
# (see `.cross_block_columns()`); the run record keeps the resident size
# and the peak apart so the arithmetic can be redone from the published file.
.cross_state_peak_bytes <- function(n_test, top_k, n_candidates,
                                         n_groups = 0L) {
  2 * .cross_state_bytes(
    n_test, top_k, n_candidates, n_groups = n_groups
  )
}

.cross_state_new <- function(test_ids, x_ids, top_k, groups = NULL,
                                  score_offset = 0) {
  n_test <- length(test_ids)
  slots <- .cross_state_slots(top_k, length(x_ids))
  init_num <- function() matrix(NA_real_, nrow = n_test, ncol = slots)
  init_int <- function() matrix(NA_integer_, nrow = n_test, ncol = slots)
  group_state <- lapply(if (is.null(groups)) list() else groups, function(group) {
    list(
      role = group$role,
      parent_id = group$parent_id,
      x_index = as.integer(group$x_index),
      fs1 = rep(-Inf, n_test),
      fs1_index = rep(NA_integer_, n_test),
      fs2 = rep(-Inf, n_test),
      fs2_index = rep(NA_integer_, n_test),
      hs1 = rep(-Inf, n_test),
      hs1_index = rep(NA_integer_, n_test),
      hs2 = rep(-Inf, n_test),
      hs2_index = rep(NA_integer_, n_test)
    )
  })
  list(
    test_ids = as.character(test_ids),
    x_ids = as.character(x_ids),
    top_k = slots,
    # X candidates carry `numeric(n_x)` prior odds, so their decision score
    # is `log_bf + 0`. Keeping the offset explicit makes the signed-zero rule
    # visible: `-0 + 0` is `+0`, exactly as the assembled full row computes it.
    score_offset = as.numeric(score_offset),
    slot_candidate = init_int(),
    slot_score = init_num(),
    slot_log_bf = init_num(),
    slot_loglik = init_num(),
    slot_conflict = init_num(),
    slot_effective = init_int(),
    slot_relationship_effective = init_int(),
    slot_conflict_effective = init_int(),
    n_filled = integer(n_test),
    n_valid = integer(n_test),
    first = rep(-Inf, n_test),
    first_candidate = rep(NA_integer_, n_test),
    second = rep(-Inf, n_test),
    second_candidate = rep(NA_integer_, n_test),
    finite_max = rep(-Inf, n_test),
    phs_max = rep(-Inf, n_test),
    phs_candidate = rep(NA_integer_, n_test),
    phs_count = integer(n_test),
    mhs_max = rep(-Inf, n_test),
    mhs_candidate = rep(NA_integer_, n_test),
    mhs_count = integer(n_test),
    fs_max = rep(-Inf, n_test),
    fs_candidate = rep(NA_integer_, n_test),
    fs_second = rep(-Inf, n_test),
    fs_second_candidate = rep(NA_integer_, n_test),
    fs_count = integer(n_test),
    # Posterior pass two accumulates into these; the maximum is filled in
    # after the L columns exist (design §4.6.4.4).
    posterior_sum = numeric(n_test),
    posterior_comp = numeric(n_test),
    groups = group_state
  )
}

# Top two over one block, merged with the previous blocks' top two. Columns
# are compared in original order and exact ties keep the earlier column, the
# same rule as `max.col(ties.method = "first")` on the assembled matrix. NA
# is -Inf for the maximum and absent for the second. `global_index` maps a
# block column to its position in the whole candidate order.
.cross_top_two <- function(values, global_index, previous) {
  n <- nrow(values)
  if (ncol(values) == 0L) {
    return(previous)
  }
  filled <- values
  filled[is.na(filled)] <- -Inf
  block_first_index <- max.col(filled, ties.method = "first")
  block_first <- filled[cbind(seq_len(n), block_first_index)]
  block_second <- rep(-Inf, n)
  block_second_index <- rep(NA_integer_, n)
  if (ncol(filled) >= 2L) {
    rest <- filled
    rest[cbind(seq_len(n), block_first_index)] <- -Inf
    block_second_index <- max.col(rest, ties.method = "first")
    # When every other column is -Inf, `max.col` still returns a column; it
    # may be the winner's own column, which is not a second place. The second
    # column of the original block is the earliest remaining candidate.
    wrong <- block_second_index == block_first_index
    if (any(wrong)) {
      block_second_index[wrong] <- ifelse(
        block_first_index[wrong] == 1L,
        2L,
        1L
      )
    }
    block_second <- rest[cbind(seq_len(n), block_second_index)]
  }

  previous_first <- previous$first
  previous_first_index <- previous$first_index
  previous_second <- previous$second
  previous_second_index <- previous$second_index
  has_previous <- !is.na(previous_first_index)
  take_block <- !has_previous | block_first > previous_first

  first <- ifelse(take_block, block_first, previous_first)
  first_index <- ifelse(
    take_block,
    global_index[block_first_index],
    previous_first_index
  )

  # Second-place candidates in original order. When the block wins, the old
  # first column comes before the old second; when the old first wins, the old
  # second comes before the new block. Ties keep the earlier candidate.
  c1 <- ifelse(take_block, previous_first, previous_second)
  c1_index <- ifelse(
    take_block,
    previous_first_index,
    previous_second_index
  )
  c2 <- ifelse(take_block, previous_second, block_first)
  c2_index <- ifelse(
    take_block,
    previous_second_index,
    global_index[block_first_index]
  )
  c3 <- block_second
  c3_index <- global_index[block_second_index]

  second <- c1
  second_index <- c1_index
  replace <- is.na(second_index) | (!is.na(c2_index) & c2 > second)
  second[replace] <- c2[replace]
  second_index[replace] <- c2_index[replace]
  replace <- is.na(second_index) | (!is.na(c3_index) & c3 > second)
  second[replace] <- c3[replace]
  second_index[replace] <- c3_index[replace]

  list(
    first = first,
    first_index = first_index,
    second = second,
    second_index = second_index
  )
}

# Shared-parent resolution groups touched by X candidates. The member list is
# a superset of the full layout's ResolutionSet: registered families carry
# `resolution_parent_id`, and prospective L nodes are read from the frozen
# ref_check exactly as `.assign_latent_setup()` will read them later. A group
# with no X member is not kept, so no array is allocated for it.
.cross_resolution_groups <- function(predictive, candidates,
                                          reference_check, mating_system) {
  roles <- character(0)
  parents <- character(0)
  resolution_parent <- predictive$resolution_parent_id
  resolution_role <- predictive$resolution_role
  if (!is.null(resolution_parent) && !is.null(resolution_role)) {
    valid <- !is.na(resolution_parent) & !is.na(resolution_role)
    roles <- c(roles, as.character(resolution_role[valid]))
    parents <- c(parents, as.character(resolution_parent[valid]))
  }
  if (!is.null(reference_check)) {
    nodes <- .latent_node_table(reference_check$provisional_parent_pairs)
    if (nrow(nodes) > 0L) {
      reuse <- (
        nodes$known_role == "sire" & isTRUE(mating_system$allow_sire_reuse)
      ) | (
        nodes$known_role == "dam" & isTRUE(mating_system$allow_dam_reuse)
      )
      roles <- c(roles, as.character(nodes$known_role[reuse]))
      parents <- c(parents, as.character(nodes$known_parent_id[reuse]))
    }
  }
  valid <- !is.na(roles) & !is.na(parents) & nzchar(roles) & nzchar(parents)
  roles <- roles[valid]
  parents <- parents[valid]
  if (length(roles) == 0L) {
    return(list())
  }
  key <- paste(roles, parents, sep = "\r")
  keep <- !duplicated(key)
  roles <- roles[keep]
  parents <- parents[keep]
  out <- list()
  for (position in seq_along(roles)) {
    member <- if (identical(roles[[position]], "sire")) {
      candidates$sire_id
    } else {
      candidates$dam_id
    }
    index <- which(as.character(member) == parents[[position]])
    if (length(index) == 0L) {
      next
    }
    out[[length(out) + 1L]] <- list(
      role = roles[[position]],
      parent_id = parents[[position]],
      x_index = as.integer(index)
    )
  }
  out
}

.cross_group_position <- function(state, role, parent_id) {
  for (position in seq_along(state$groups)) {
    group <- state$groups[[position]]
    if (identical(group$role, role) &&
          identical(as.character(group$parent_id), as.character(parent_id))) {
      return(as.integer(position))
    }
  }
  NA_integer_
}

# `.resolution_gap()` for the bounded layout. Base and latent members are
# read from the matrices; the X members enter through their shared-parent
# group's first value, which is all a maximum and its earliest tie need. The
# competitor block order stays FS(others) | HS(others) | HS(f1) and, inside a
# block, original column order (registered, X, latent).
.resolution_gap_bounded <- function(f1, rows, predictive, context, state) {
  parent_id <- unname(context$parent_id[[f1]])
  role <- unname(context$role[[f1]])
  is_sire <- identical(role, "sire")
  hs_label <- if (is_sire) "PHS" else "MHS"
  parent_ids <- if (is_sire) context$sire_id else context$dam_id
  shared <- names(parent_ids)[!is.na(parent_ids) & parent_ids == parent_id]
  others <- setdiff(shared, f1)
  full_sib <- predictive$predictive_loglik_matrix[rows, f1]
  hs_self <- if (is_sire) {
    predictive$paternal_half_sib_loglik_matrix[rows, f1]
  } else {
    predictive$maternal_half_sib_loglik_matrix[rows, f1]
  }
  n_other <- length(others)
  if (n_other == 0L) {
    return(list(
      gap = full_sib - hs_self,
      argmax_member = rep(f1, length(rows)),
      argmax_hypothesis = rep(hs_label, length(rows)),
      members = f1,
      parent_id = parent_id,
      role = role
    ))
  }
  x_ids <- state$x_ids
  group_position <- .cross_group_position(state, role, parent_id)
  group <- if (is.na(group_position)) {
    NULL
  } else {
    state$groups[[group_position]]
  }
  # The shared-parent X candidates are contiguous in `x_ids` order, so the
  # group's best column stands where its earliest member stands and the
  # earliest-tie rule of `max.col` is preserved against both the registered
  # members before the block and the latent members after it.
  # The group's first value and first index are per test row (`n_test` long);
  # `rows` is a subset, so both are taken at `rows`. The member behind the
  # collapsed column also varies by row, so it is resolved after the winner is
  # known instead of being a static column label. A row whose group scan saw no
  # finite value reports `NA`; the full layout would then let the earliest
  # member of the group win the all-`-Inf` tie, so that member is the fallback.
  group_member <- function(index) {
    member <- x_ids[index]
    member[is.na(index)] <- x_ids[[group$x_index[[1L]]]]
    member
  }
  fs_columns <- list()
  fs_member <- character(0)
  fs_group_column <- NA_integer_
  hs_columns <- list()
  hs_member <- character(0)
  hs_group_column <- NA_integer_
  x_inserted <- FALSE
  for (other in others) {
    if (other %in% x_ids) {
      if (is.null(group)) {
        cli::cli_abort(c(
          "A shared-parent X candidate has no bounded resolution group.",
          "x" = "Parent {.val {parent_id}} ({role}) has an X member but no group state.",
          "i" = "The call aborts rather than returning a partial competitor set."
        ))
      }
      if (!x_inserted) {
        fs_columns[[length(fs_columns) + 1L]] <- group$fs1[rows]
        fs_member <- c(fs_member, NA_character_)
        fs_group_column <- length(fs_columns)
        hs_columns[[length(hs_columns) + 1L]] <- group$hs1[rows]
        hs_member <- c(hs_member, NA_character_)
        hs_group_column <- length(hs_columns)
        x_inserted <- TRUE
      }
      next
    }
    fs_columns[[length(fs_columns) + 1L]] <-
      predictive$predictive_loglik_matrix[rows, other]
    fs_member <- c(fs_member, other)
    hs_columns[[length(hs_columns) + 1L]] <- if (is_sire) {
      predictive$paternal_half_sib_loglik_matrix[rows, other]
    } else {
      predictive$maternal_half_sib_loglik_matrix[rows, other]
    }
    hs_member <- c(hs_member, other)
  }
  competitor <- cbind(
    do.call(cbind, fs_columns),
    do.call(cbind, hs_columns),
    hs_self
  )
  competitor[is.na(competitor)] <- -Inf
  winner <- max.col(competitor, ties.method = "first")
  best <- competitor[cbind(seq_along(rows), winner)]
  n_fs <- length(fs_columns)
  n_hs <- length(hs_columns)
  is_fs <- winner <= n_fs
  is_hs_other <- winner > n_fs & winner <= n_fs + n_hs
  is_self <- winner > n_fs + n_hs
  hit <- rep(NA_character_, length(rows))
  hit[is_fs] <- fs_member[winner[is_fs]]
  hit[is_hs_other] <- hs_member[winner[is_hs_other] - n_fs]
  if (!is.na(fs_group_column)) {
    at_group <- which(winner == fs_group_column)
    if (length(at_group) > 0L) {
      hit[at_group] <- group_member(group$fs1_index[rows[at_group]])
    }
  }
  if (!is.na(hs_group_column)) {
    at_group <- which(winner == n_fs + hs_group_column)
    if (length(at_group) > 0L) {
      hit[at_group] <- group_member(group$hs1_index[rows[at_group]])
    }
  }
  list(
    gap = full_sib - best,
    argmax_member = ifelse(is_self, f1, hit),
    argmax_hypothesis = ifelse(
      is_self,
      hs_label,
      ifelse(is_fs, "FS", hs_label)
    ),
    members = others,
    parent_id = parent_id,
    role = role
  )
}

# Non-NA maximum and second maximum, original column order, first tie. NA is
# -Inf for the maximum but is removed for the second, exactly like
# `.matrix_top()` and `.matrix_second()`. The second is -Inf when
# fewer than two non-NA values exist.
.column_top_second <- function(values) {
  valid <- !is.na(values)
  n_valid <- sum(valid)
  if (n_valid == 0L) {
    return(list(first = -Inf, second = -Inf, n_valid = 0L,
                first_index = NA_integer_))
  }
  filled <- values
  filled[!valid] <- -Inf
  first_index <- which.max(filled)
  first <- filled[[first_index]]
  second <- -Inf
  if (n_valid >= 2L) {
    rest <- filled
    rest[[first_index]] <- -Inf
    rest[!valid] <- -Inf
    second <- max(rest)
  }
  list(
    first = first,
    second = second,
    n_valid = n_valid,
    first_index = first_index
  )
}

# Per-row block-wise max over the original column order. `candidate` is the
# first column index reaching that row's block maximum (NA treated as -Inf),
# and `count` is the row's number of non-NA values. Cross-block ties keep the
# earlier block.
.cross_state_extreme <- function(values, previous_max, previous_candidate,
                                      previous_count, offset) {
  n_test <- length(previous_max)
  if (ncol(values) == 0L) {
    return(list(
      max = previous_max,
      candidate = previous_candidate,
      count = previous_count
    ))
  }
  filled <- values
  filled[is.na(filled)] <- -Inf
  block_index <- max.col(filled, ties.method = "first")
  block_max <- filled[cbind(seq_len(n_test), block_index)]
  take <- is.na(previous_candidate) | block_max > previous_max
  list(
    max = ifelse(take, block_max, previous_max),
    candidate = ifelse(take, offset + block_index, previous_candidate),
    count = previous_count + rowSums(!is.na(values))
  )
}

# Merge the previous slots and one block without calling R's sort once per
# test individual. The score comparison and the integer ID rank are kept
# separate, so equal scores retain the scalar radix tie-break and equal ID
# ranks retain the original column order.
.cross_state_absorb_slots <- function(state, index, block_ids, scored) {
  if (state$top_k > 0L && .score_backend("topk_cpp") == "cpp") {
    return(.cross_state_absorb_slots_cpp(state, index, block_ids, scored))
  }
  .cross_state_absorb_slots_r(state, index, block_ids, scored)
}

.cross_state_absorb_slots_cpp <- function(state, index, block_ids, scored) {
  n_test <- length(state$test_ids)
  if (n_test == 0L) {
    return(state)
  }
  slots <- state$top_k
  n_block <- length(index)
  log_bf <- scored$log_bf
  ranking_score <- if (is.null(scored$ranking_score)) log_bf else scored$ranking_score
  id_levels <- sort(unique(c(state$x_ids, block_ids)), method = "radix")
  previous_ranks <- match(state$x_ids, id_levels)[state$slot_candidate]
  dim(previous_ranks) <- dim(state$slot_candidate)
  block_ranks <- match(block_ids, id_levels)
  id_ranks <- cbind(
    previous_ranks,
    matrix(block_ranks, n_test, n_block, byrow = TRUE)
  )
  previous_scores <- state$slot_score
  previous_valid <- !is.na(state$slot_candidate) &
    !is.na(state$x_ids[state$slot_candidate])
  previous_scores[!previous_valid] <- NA_real_
  if (anyNA(block_ids)) {
    ranking_score[, is.na(block_ids)] <- NA_real_
  }
  scores <- cbind(previous_scores, ranking_score)
  valid <- !is.na(scores)
  keep_n <- pmin(slots, rowSums(valid))
  selected <- .topk_indices_cpp(scores, id_ranks, slots)$family_index
  selected[keep_n < col(selected)] <- NA_integer_

  valid_position <- !is.na(selected)
  rows <- row(selected)
  select_values <- function(previous, current, missing, template, offset = NULL) {
    out <- matrix(missing, n_test, slots, dimnames = dimnames(template))
    from_previous <- valid_position & selected <= slots
    from_current <- valid_position & selected > slots
    out[from_previous] <- previous[cbind(
      rows[from_previous], selected[from_previous]
    )]
    if (is.null(current)) {
      return(out)
    }
    current_values <- if (is.null(dim(current))) {
      current[selected[from_current] - slots]
    } else {
      current[cbind(
        rows[from_current], selected[from_current] - slots
      )]
    }
    if (!is.null(offset)) {
      current_values <- current_values + offset[selected[from_current] - slots]
    }
    out[from_current] <- current_values
    out
  }
  score_offset <- rep(state$score_offset, length.out = n_block)
  state$slot_candidate <- select_values(
    state$slot_candidate, index, NA_integer_, state$slot_candidate
  )
  state$slot_score <- select_values(
    state$slot_score, ranking_score, NA_real_, state$slot_score,
    offset = score_offset
  )
  state$slot_log_bf <- select_values(
    state$slot_log_bf, log_bf, NA_real_, state$slot_log_bf
  )
  state$slot_loglik <- select_values(
    state$slot_loglik, scored$loglik, NA_real_, state$slot_loglik
  )
  state$slot_conflict <- select_values(
    state$slot_conflict, scored$conflict, NA_real_, state$slot_conflict
  )
  state$slot_effective <- select_values(
    state$slot_effective, scored$effective, NA_integer_, state$slot_effective
  )
  state$slot_relationship_effective <- select_values(
    state$slot_relationship_effective, scored$relationship_effective,
    NA_integer_, state$slot_relationship_effective
  )
  state$slot_conflict_effective <- select_values(
    state$slot_conflict_effective, scored$conflict_effective,
    NA_integer_, state$slot_conflict_effective
  )
  state$n_filled[] <- as.integer(keep_n)
  state$n_valid <- state$n_valid + as.integer(rowSums(!is.na(log_bf)))
  if (ncol(log_bf) > 0L) {
    .score_backend("finite_row_max_cpp")
    block_max <- .Call("finite_row_max_cpp", log_bf, PACKAGE = .pkg_name())
    state$finite_max <- pmax(state$finite_max, block_max)
  }
  state
}

.cross_state_absorb_slots_r <- function(state, index, block_ids, scored) {
  n_test <- length(state$test_ids)
  slots <- state$top_k
  x_ids <- state$x_ids
  log_bf <- scored$log_bf
  ranking_score <- if (is.null(scored$ranking_score)) log_bf else scored$ranking_score
  loglik <- scored$loglik
  effective <- scored$effective
  relationship_effective <- scored$relationship_effective
  conflict <- scored$conflict
  conflict_effective <- scored$conflict_effective
  slot_candidate <- state$slot_candidate
  slot_score <- state$slot_score
  slot_log_bf <- state$slot_log_bf
  slot_loglik <- state$slot_loglik
  slot_conflict <- state$slot_conflict
  slot_effective <- state$slot_effective
  slot_relationship_effective <- state$slot_relationship_effective
  slot_conflict_effective <- state$slot_conflict_effective
  n_filled <- state$n_filled

  for (row in seq_len(n_test)) {
    keep <- which(!is.na(slot_candidate[row, ]))
    scores <- c(slot_score[row, keep], ranking_score[row, ])
    ids <- c(x_ids[slot_candidate[row, keep]], block_ids)
    order_index <- .rank_family_indices(scores, ids)
    keep_n <- min(slots, length(order_index))
    position <- order_index[seq_len(keep_n)]
    candidates <- c(slot_candidate[row, keep], index)
    candidate_index <- candidates[position]
    candidate_score <- c(
      slot_score[row, keep], ranking_score[row, ] + state$score_offset
    )[position]
    candidate_log_bf <- c(slot_log_bf[row, keep], log_bf[row, ])[position]
    candidate_loglik <- c(slot_loglik[row, keep], loglik[row, ])[position]
    block_conflict <- if (is.null(conflict)) {
      rep(NA_real_, length(index))
    } else {
      conflict[row, ]
    }
    block_conflict_effective <- if (is.null(conflict_effective)) {
      rep(NA_integer_, length(index))
    } else {
      conflict_effective[row, ]
    }
    candidate_conflict <- c(slot_conflict[row, keep], block_conflict)[position]
    candidate_effective <- c(slot_effective[row, keep], effective[row, ])[position]
    candidate_rel_effective <- c(
      slot_relationship_effective[row, keep], relationship_effective[row, ]
    )[position]
    candidate_conflict_effective <- c(
      slot_conflict_effective[row, keep], block_conflict_effective
    )[position]

    empty <- seq_len(slots)
    slot_candidate[row, empty] <- NA_integer_
    slot_score[row, empty] <- NA_real_
    slot_log_bf[row, empty] <- NA_real_
    slot_loglik[row, empty] <- NA_real_
    slot_conflict[row, empty] <- NA_real_
    slot_effective[row, empty] <- NA_integer_
    slot_relationship_effective[row, empty] <- NA_integer_
    slot_conflict_effective[row, empty] <- NA_integer_
    if (keep_n > 0L) {
      filled <- seq_len(keep_n)
      slot_candidate[row, filled] <- candidate_index
      slot_score[row, filled] <- candidate_score
      slot_log_bf[row, filled] <- candidate_log_bf
      slot_loglik[row, filled] <- candidate_loglik
      slot_conflict[row, filled] <- candidate_conflict
      slot_effective[row, filled] <- candidate_effective
      slot_relationship_effective[row, filled] <- candidate_rel_effective
      slot_conflict_effective[row, filled] <- candidate_conflict_effective
    }
    n_filled[[row]] <- keep_n
    summary <- .column_top_second(log_bf[row, ])
    state$n_valid[[row]] <- state$n_valid[[row]] + summary$n_valid
    finite <- log_bf[row, ]
    finite <- finite[is.finite(finite)]
    if (length(finite) > 0L) {
      state$finite_max[[row]] <- max(state$finite_max[[row]], finite)
    }
  }

  state$slot_candidate <- slot_candidate
  state$slot_score <- slot_score
  state$slot_log_bf <- slot_log_bf
  state$slot_loglik <- slot_loglik
  state$slot_conflict <- slot_conflict
  state$slot_effective <- slot_effective
  state$slot_relationship_effective <- slot_relationship_effective
  state$slot_conflict_effective <- slot_conflict_effective
  state$n_filled <- n_filled
  state
}

# Absorb one block. The returned state replaces the previous one; only the
# state object is copied, never a full X matrix. Ranking uses the raw
# `log_bf` because `+ 0` does not change the order; the stored `slot_score`
# applies the X prior odds (exactly `+0`) on the retained entries, and the
# final `first` / `second` values apply it once at finish.
.cross_state_absorb <- function(state, index, block_ids, scored) {
  log_bf <- scored$log_bf
  loglik <- scored$loglik
  state <- .cross_state_absorb_slots(state, index, block_ids, scored)

  block_top <- .cross_top_two(
    log_bf,
    index,
    list(
      first = state$first,
      first_index = state$first_candidate,
      second = state$second,
      second_index = state$second_candidate
    )
  )
  state$first <- block_top$first
  state$first_candidate <- block_top$first_index
  state$second <- block_top$second
  state$second_candidate <- block_top$second_index

  phs <- .cross_state_extreme(
    scored$paternal_half_sib_loglik,
    state$phs_max,
    state$phs_candidate,
    state$phs_count,
    index[[1L]] - 1L
  )
  state$phs_max <- phs$max
  state$phs_candidate <- phs$candidate
  state$phs_count <- phs$count
  mhs <- .cross_state_extreme(
    scored$maternal_half_sib_loglik,
    state$mhs_max,
    state$mhs_candidate,
    state$mhs_count,
    index[[1L]] - 1L
  )
  state$mhs_max <- mhs$max
  state$mhs_candidate <- mhs$candidate
  state$mhs_count <- mhs$count
  fs <- .cross_top_two(
    loglik,
    index,
    list(
      first = state$fs_max,
      first_index = state$fs_candidate,
      second = state$fs_second,
      second_index = state$fs_second_candidate
    )
  )
  state$fs_max <- fs$first
  state$fs_candidate <- fs$first_index
  state$fs_second <- fs$second
  state$fs_second_candidate <- fs$second_index
  # Per test, not per block: `fs_count` is the row's number of non-NA FS
  # values, and the block-wide total would put the same count on every row of
  # the block. The all-NA row would then look like it had support and would
  # reach the L alternative's `all_missing` test with a positive count.
  state$fs_count <- state$fs_count + rowSums(!is.na(loglik))

  for (position in seq_along(state$groups)) {
    group <- state$groups[[position]]
    local <- match(group$x_index, index, nomatch = 0L)
    present <- which(local > 0L)
    if (length(present) == 0L) {
      next
    }
    # `local` maps a group member to its position inside this block; the
    # `present` values are positions in `group$x_index`, not column numbers.
    # The group's members are ascending in both, so `local[present]` is the
    # block column order the merge expects.
    columns <- local[present]
    global <- index[columns]
    fs_group <- .cross_top_two(
      loglik[, columns, drop = FALSE],
      global,
      list(
        first = group$fs1,
        first_index = group$fs1_index,
        second = group$fs2,
        second_index = group$fs2_index
      )
    )
    hs_values <- if (identical(group$role, "sire")) {
      scored$paternal_half_sib_loglik[, columns, drop = FALSE]
    } else {
      scored$maternal_half_sib_loglik[, columns, drop = FALSE]
    }
    hs_group <- .cross_top_two(
      hs_values,
      global,
      list(
        first = group$hs1,
        first_index = group$hs1_index,
        second = group$hs2,
        second_index = group$hs2_index
      )
    )
    group$fs1 <- fs_group$first
    group$fs1_index <- fs_group$first_index
    group$fs2 <- fs_group$second
    group$fs2_index <- fs_group$second_index
    group$hs1 <- hs_group$first
    group$hs1_index <- hs_group$first_index
    group$hs2 <- hs_group$second
    group$hs2_index <- hs_group$second_index
    state$groups[[position]] <- group
  }

  state
}

# Scale of the block scan's first pass. `state$second` already excludes NA;
# the public second place is -Inf when fewer than two non-NA values exist.
.cross_state_finish <- function(state) {
  # `first` / `second` hold raw `log_bf`; the decision score is `log_bf + 0`
  # for X candidates (their prior odds are exactly zero), so apply the
  # offset once here, exactly as the full layout does when it scores a block.
  state$top_value <- ifelse(
    state$n_valid > 0L,
    state$first + state$score_offset,
    NA_real_
  )
  state$second_value <- ifelse(
    state$n_valid >= 2L,
    state$second + state$score_offset,
    -Inf
  )
  state
}

# Fill the conflict fields of every occupied slot after the original first
# pass has fixed the slots. Validation, axis checks and per-candidate
# filling are separate helpers so each stays within the lint limits.
.cross_fill_state_axes <- function(state, candidates, test_ids) {
  n_test <- length(test_ids)
  n_candidates <- nrow(candidates)
  if (!is.matrix(state$slot_candidate) ||
      !identical(dim(state$slot_candidate), c(n_test, state$top_k))) {
    cli::cli_abort(
      "The bounded state's slot-candidate matrix has the wrong shape."
    )
  }
  if (!identical(as.character(state$x_ids),
                 as.character(candidates$proposed_family_id))) {
    cli::cli_abort(
      "The bounded state's X IDs do not match the candidate order."
    )
  }
  occupied <- which(!is.na(state$slot_candidate), arr.ind = TRUE)
  if (nrow(occupied) == 0L) {
    return(list(occupied = occupied, candidate_index = integer(0)))
  }
  candidate_index <- state$slot_candidate[occupied]
  if (any(is.na(candidate_index)) ||
      any(candidate_index < 1L) ||
      any(candidate_index > n_candidates)) {
    cli::cli_abort(
      "An occupied slot does not name a candidate in the frozen candidate order."
    )
  }
  if (anyDuplicated(as.character(candidates$proposed_family_id)) > 0L) {
    cli::cli_abort("The candidate IDs are duplicated; refusing to align slots.")
  }
  list(occupied = occupied, candidate_index = candidate_index)
}

.cross_fill_axis_names_ok <- function(values, rows, test_ids, expected_id) {
  !is.null(rownames(values)) &&
    identical(rownames(values), test_ids[rows]) &&
    !is.null(colnames(values)) &&
    length(colnames(values)) == 1L &&
    identical(colnames(values), expected_id)
}

.cross_fill_conflict_axes <- function(conflict, rows, test_ids, expected_id) {
  if (!is.matrix(conflict) ||
      !identical(dim(conflict), c(length(rows), 1L)) ||
      !.cross_fill_axis_names_ok(conflict, rows, test_ids, expected_id)) {
    cli::cli_abort(
      "A deferred conflict result has an unexpected test or candidate axis."
    )
  }
  invisible(NULL)
}

.cross_fill_effective_axes <- function(effective, rows, test_ids, expected_id) {
  if (is.null(effective)) {
    return(invisible(NULL))
  }
  if (!is.matrix(effective) ||
      !identical(dim(effective), c(length(rows), 1L)) ||
      !.cross_fill_axis_names_ok(effective, rows, test_ids, expected_id)) {
    cli::cli_abort(
      "A deferred conflict result has an unexpected effective-marker axis."
    )
  }
  invisible(NULL)
}

.cross_fill_candidate_cells <- function(state, cells, test_ids, conflict,
                                        effective, expected_id) {
  for (cell in seq_len(nrow(cells))) {
    row <- as.integer(cells[cell, 1L])
    slot <- as.integer(cells[cell, 2L])
    state$slot_conflict[row, slot] <-
      conflict[as.character(test_ids[[row]]), expected_id]
    state$slot_conflict_effective[row, slot] <- if (is.null(effective)) {
      state$slot_effective[row, slot]
    } else {
      effective[as.character(test_ids[[row]]), expected_id]
    }
  }
  state
}

.cross_fill_slot_conflicts <- function(state, candidates, genotype,
                                       test_ids, backend) {
  axes <- .cross_fill_state_axes(state, candidates, test_ids)
  occupied <- axes$occupied
  candidate_index <- axes$candidate_index
  if (nrow(occupied) == 0L) {
    return(state)
  }
  for (candidate in sort(unique(as.integer(candidate_index)))) {
    cells <- occupied[candidate_index == candidate, , drop = FALSE]
    rows <- sort(unique(as.integer(cells[, 1L])))
    parent <- .cross_parents(
      candidates[candidate, , drop = FALSE],
      genotype
    )
    conflict <- .cross_conflict( # nolint: object_usage_linter. # Defined in scoring.R.
      genotype = genotype,
      parents = parent,
      test_ids = test_ids[rows],
      backend = backend
    )
    effective <- attr(conflict, "effective_marker_count")
    expected_id <- as.character(candidates$proposed_family_id[[candidate]])
    .cross_fill_conflict_axes(conflict, rows, test_ids, expected_id)
    .cross_fill_effective_axes(effective, rows, test_ids, expected_id)
    state <- .cross_fill_candidate_cells(
      state, cells, test_ids, conflict, effective, expected_id
    )
  }
  missing_effective <- is.na(state$slot_conflict_effective[occupied])
  if (any(missing_effective)) {
    cli::cli_abort(
      "A deferred conflict fill left an occupied slot without an effective count."
    )
  }
  state
}

# Compensated (Neumaier) accumulation. Design §4.6.4.4 allows the two
# posterior columns to differ from the full layout by at most 1e-10, so the
# bounded reduction keeps the original column order and a running compensation
# term instead of a plain running sum.
.neumaier_add <- function(total, compensation, value) {
  next_total <- total + value
  compensation <- ifelse(
    abs(total) >= abs(value),
    compensation + ((total - next_total) + value),
    compensation + ((value - next_total) + total)
  )
  list(total = next_total, compensation = compensation)
}

# Adds one column of log weights, in the original column order, to the running
# compensated sum. `value` is an `N_test x 1` slice of the decision scores and
# `maximum` the row-wise finite maximum from the first pass; non-finite
# entries count as weight zero, exactly like the full-column normalizer. This
# is the single accumulation routine the bounded posterior scan uses, kept
# separate so the numeric stress fixture (design §4.6.4.7 A) exercises the
# same loop.
.ordered_weight_add <- function(total, compensation, value, maximum,
                                     offset = 0) {
  current <- as.numeric(value)
  # The X columns carry a `numeric(n_x)` prior-odds offset that is exactly
  # zero, but the full layout still evaluates `log_bf + 0` element by element;
  # applying the offset here reproduces those values (including `-0 + 0 = +0`)
  # without materialising a whole block's offset copy first.
  if (!identical(offset, 0)) {
    current <- current + offset
  }
  weight <- exp(current - maximum)
  weight[!is.finite(current)] <- 0
  next_total <- total + weight
  if (length(weight) == 1L) {
    # Scalar fast path: the stress fixture calls this once per candidate, and
    # `ifelse()` allocates for every one of a million steps.
    compensation <- if (abs(total) >= abs(weight)) {
      compensation + ((total - next_total) + weight)
    } else {
      compensation + ((weight - next_total) + total)
    }
  } else {
    compensation <- ifelse(
      abs(total) >= abs(weight),
      compensation + ((total - next_total) + weight),
      compensation + ((weight - next_total) + total)
    )
  }
  list(total = next_total, compensation = compensation)
}

# Row-wise maximum over finite values, `-Inf` when none. Used for the
# posterior's first pass; the unknown score 0 is folded in by the caller.
.finite_row_max <- function(values) {
  out <- rep(-Inf, nrow(values))
  if (ncol(values) == 0L) {
    return(out)
  }
  for (row in seq_len(nrow(values))) {
    finite <- values[row, ]
    finite <- finite[is.finite(finite)]
    if (length(finite) > 0L) {
      out[[row]] <- max(finite)
    }
  }
  out
}

# Second posterior pass. The full layout normalizes `c(score_row, UNKNOWN=0)`
# in original column order: registered, X blocks in `x_ids` order, latent
# nodes, then unknown. This scan replays that order against the first pass's
# frozen block plan and accumulates exp(score - maximum) with compensation per
# test. The three callers below (`blocks`, the per-block column order and the
# accumulator) are the actual production path; the two one-line helpers
# `.cross_posterior_blocks()` and `.cross_posterior_order()` exist so
# the negative controls in `test-x-scan-bounded.R` can inject a merged block or
# a dropped, duplicated or reordered column into this real loop. Production
# returns its input unchanged, and the scan rejects a changed plan or a column
# order other than 1..n before it accumulates: the second pass may only read
# the plan the first pass measured, every block once and every column once.
.cross_posterior_blocks <- function(blocks) {
  blocks
}

.cross_posterior_order <- function(n_columns) {
  seq_len(n_columns)
}

.cross_posterior_scan <- function(genotype, candidates, test_ids,
                                       error_rate, population_af, backend,
                                       cross_block_bytes, blocks, score_mat,
                                       registered_ids, trailing_ids, maximum,
                                       score_offset = 0, gate_chunk = NULL,
                                       gate_any_pass = NULL, n_cores = 1L) {
  n_test <- length(test_ids)
  total <- numeric(n_test)
  compensation <- numeric(n_test)
  # Test observation point (design §4.6.4.7 A): the design requires the
  # original column order and the per-column coverage to be checked
  # independently of the numeric result, because a wrong block order can
  # still land on the same last bits. When the option holds an environment,
  # each accumulated column appends its kind, its ID and, for an X column, the
  # block the frozen plan assigned it to. The event is written immediately
  # before the accumulation call, so a replacement that sums a whole block in
  # one step cannot produce the per-column sequence.
  trace <- getOption(.pkg_opt("cross_posterior_trace"))
  if (!is.environment(trace)) {
    trace <- NULL
  }
  add_column <- function(value, id, kind, block = NA_integer_, offset = 0) {
    if (!is.null(trace)) {
      trace$columns[[length(trace$columns) + 1L]] <- list(
        kind = kind,
        id = as.character(id),
        block = as.integer(block)
      )
    }
    updated <- .ordered_weight_add(
      total,
      compensation,
      value,
      maximum,
      offset = offset
    )
    total <<- updated$total
    compensation <<- updated$compensation
    invisible(NULL)
  }
  reused <- .cross_posterior_blocks(blocks)
  if (!identical(reused, blocks)) {
    cli::cli_abort(c(
      "The second posterior pass must reuse the first pass's block plan.",
      "x" = "The block plan handed to this pass differs from the frozen plan.",
      "i" = "Refusing to accumulate over blocks the first pass did not measure."
    ))
  }
  for (column in seq_along(registered_ids)) {
    add_column(
      score_mat[, registered_ids[[column]]],
      registered_ids[[column]],
      "registered"
    )
  }
  .run_cross_blocks(
    genotype = genotype,
    candidates = candidates,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_block_bytes,
    layout = "bounded",
    blocks = reused,
    # The posterior gate reuses the calibration rule, which reads the
    # candidate-test conflict. Recompute it when a gate is present; without a
    # gate the second pass only needs the scores.
    skip_conflict = is.null(gate_chunk),
    n_cores = n_cores,
    callback = function(block, index, family_ids, scored, conflict, # nolint
                        conflict_effective) {
      x_scores <- scored$log_bf
      gate <- if (!is.null(gate_chunk)) {
        gate_chunk(block, index, family_ids, scored, conflict,
                   conflict_effective)
      } else {
        NULL
      }
      column_order <- .cross_posterior_order(ncol(x_scores))
      if (!identical(column_order, seq_len(ncol(x_scores)))) {
        cli::cli_abort(c(
          "The second posterior pass must read each block's columns once, in order.",
          "x" = "The supplied column order is not the block's 1..n sequence.",
          "i" = "Refusing to accumulate a column twice or leave one unread."
        ))
      }
      for (column in column_order) {
        value <- x_scores[, column]
        if (!is.null(gate) && !is.null(gate_any_pass)) {
          value[gate_any_pass & !gate$pass[, column] & !is.na(value)] <- -Inf
        }
        add_column(
          value,
          family_ids[[column]],
          "x",
          block = block,
          offset = score_offset
        )
      }
    }
  )
  for (column in seq_along(trailing_ids)) {
    add_column(
      score_mat[, trailing_ids[[column]]],
      trailing_ids[[column]],
      "trailing"
    )
  }
  unknown <- rep(0, n_test)
  add_column(unknown, NA_character_, "unknown")
  list(number = total + compensation)
}

# `assignment_diagnostics()` over the bounded layout. The full call
# ranks every column (raw `log_bf`, no prior odds) and keeps the first two, so
# the base columns plus the retained X slots reproduce it exactly: no X
# candidate outside the top two can enter the first two of the combined
# ranking. The output columns, types and NA rules are those of the exported
# function.
.unknown_ratio_bounded <- function(base_mat, state) {
  n_test <- length(state$test_ids)
  out <- data.frame(
    individual_id = state$test_ids,
    top1_family = rep(NA_character_, n_test),
    top1_score = rep(NA_real_, n_test),
    top2_family = rep(NA_character_, n_test),
    top2_score = rep(NA_real_, n_test),
    score_gap = rep(NA_real_, n_test),
    background_score = rep(NA_real_, n_test),
    known_vs_unknown_llr = rep(NA_real_, n_test),
    stringsAsFactors = FALSE
  )
  base_ids <- colnames(base_mat)
  x_ids <- state$x_ids
  for (row in seq_len(n_test)) {
    scores <- c(
      as.numeric(base_mat[row, , drop = TRUE]),
      state$slot_log_bf[row, seq_len(state$n_filled[[row]])]
    )
    ids <- c(
      base_ids,
      x_ids[state$slot_candidate[row, seq_len(state$n_filled[[row]])]]
    )
    order_index <- .rank_family_indices(scores, ids)
    if (length(order_index) == 0L) {
      next
    }
    first <- order_index[[1L]]
    out$top1_family[[row]] <- ids[[first]]
    out$top1_score[[row]] <- scores[[first]]
    out$background_score[[row]] <- 0
    out$known_vs_unknown_llr[[row]] <- scores[[first]]
    if (length(order_index) >= 2L) {
      second <- order_index[[2L]]
      out$top2_family[[row]] <- ids[[second]]
      out$top2_score[[row]] <- scores[[second]]
      same_infinite <- is.infinite(scores[[first]]) &&
        scores[[first]] == scores[[second]]
      out$score_gap[[row]] <- if (same_infinite) {
        0
      } else {
        scores[[first]] - scores[[second]]
      }
    } else {
      out$score_gap[[row]] <- Inf
    }
  }
  out
}

# Row and slot of a given candidate for one test. The decision loop calls this
# with the row it already knows; the public diagnostics call it by ID.
.cross_state_slot <- function(state, row, candidate) {
  if (length(candidate) != 1L || is.na(candidate)) {
    return(NA_integer_)
  }
  match(as.integer(candidate), state$slot_candidate[row, ])
}

.matrix_top <- function(x) {
  if (ncol(x) == 0L) {
    return(list(
      value = rep(NA_real_, nrow(x)),
      name = rep(NA_character_, nrow(x))
    ))
  }
  value <- rep(NA_real_, nrow(x))
  name <- rep(NA_character_, nrow(x))
  for (index in seq_len(nrow(x))) {
    current <- x[index, ]
    if (all(is.na(current))) {
      next
    }
    current[is.na(current)] <- -Inf
    winner <- which.max(current)
    value[[index]] <- current[[winner]]
    name[[index]] <- colnames(x)[[winner]]
  }
  list(value = value, name = name)
}

.matrix_second <- function(x) {
  if (ncol(x) < 2L) {
    return(rep(-Inf, nrow(x)))
  }
  vapply(seq_len(nrow(x)), function(index) {
    current <- x[index, ]
    current <- current[!is.na(current)]
    if (length(current) < 2L) {
      return(-Inf)
    }
    sort(current, decreasing = TRUE)[[2L]]
  }, numeric(1))
}

.matrix_lookup <- function(x, row_id, col_id) {
  out <- rep(NA_real_, length(row_id))
  valid <- !is.na(col_id)
  if (any(valid)) {
    out[valid] <- x[cbind(
      match(row_id[valid], rownames(x)),
      match(col_id[valid], colnames(x))
    )]
  }
  out
}
