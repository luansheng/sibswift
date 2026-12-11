# ============================================================================
# reference_candidate_grid.R — Reference candidate grids and 0P search
# ============================================================================
#
# Owns role pools, typed sire-by-dam grids, candidate plans and rows, pair
# budgets/demand/truncation, and the 0P provisional parent search. Public
# workflow, bundle checks/models, freeze decisions and shared helpers remain
# in their existing files.

.role_parent_pool <- function(parent_entries, role = c("sire", "dam")) {
  role <- match.arg(role)
  id_field <- paste0(role, "_id")
  geno_field <- paste0(role, "_geno")
  pool <- list()
  for (parent in parent_entries) {
    parent_id <- parent[[id_field]]
    parent_geno <- parent[[geno_field]]
    if (.has_id(parent_id) && .has_genetic_evidence(parent_geno)) { # nolint: object_usage_linter.
      pool[[parent_id]] <- parent_geno
    }
  }
  pool[sort(names(pool))]
}

.extend_role_pool <- function(pool, candidate_parents, role, other_pool) {
  candidate_ids <- candidate_parents$parent_id[
    candidate_parents$role == toupper(role)
  ]
  if (length(candidate_ids) == 0L) {
    return(pool)
  }
  role_conflict <- intersect(candidate_ids, names(other_pool))
  if (length(role_conflict) > 0L) {
    cli::cli_abort(c(
      "`candidate_parents` roles conflict with registered parent records.",
      "x" = "{.val {role_conflict}} appear{?s/} as {.val {toupper(role)}} in the catalog",
      "x" = "but under the other role in the registered records."
    ))
  }
  candidate_geno <- attr(candidate_parents, "geno")
  for (parent_id in candidate_ids) {
    geno <- candidate_geno[parent_id, , drop = TRUE]
    if (!.has_genetic_evidence(geno)) { # nolint: object_usage_linter.
      next
    }
    existing <- pool[[parent_id]]
    if (
      !is.null(existing) &&
        !identical(as.numeric(existing), as.numeric(geno))
    ) {
      cli::cli_abort(c(
        "`candidate_parents` genotype for {.val {parent_id}} conflicts with the registered parent record."
      ))
    }
    pool[[parent_id]] <- geno
  }
  pool[sort(names(pool))]
}

# The typed sire x dam grid: every role-compatible pair with same-ID rows
# dropped. Both the recorded-family builder and the zero-parent search start
# from this table, so the guard's counter and the two builders agree by
# construction on what a typed pair is. The recorded-family builder collapses
# a pair that appears in both orientations later, by pair key; the zero-parent
# grid keeps both orientations, which is why its demand counts them.
.typed_pair_grid <- function(sire_ids, dam_ids) {
  grid <- expand.grid(
    sire_id = sire_ids,
    dam_id = dam_ids,
    stringsAsFactors = FALSE
  )
  grid[
    is.na(grid$sire_id) | is.na(grid$dam_id) | grid$sire_id != grid$dam_id, ,
    drop = FALSE
  ]
}

# Rows of `.typed_pair_grid()` without expanding it. This is the one
# quantity the guard cannot read off a built table: the zero-parent grid is
# what can exceed `max_parent_pairs` by orders of magnitude. The count is the
# rectangle less the same-ID rows, read by string equality the way the grid's
# own filter reads them; it says nothing about which rows a pair key merges,
# because this grid keeps both orientations. The package tests compare this
# count with the expanded grid across the shapes.
.typed_pair_rows <- function(sire_ids, dam_ids) {
  if (length(sire_ids) == 0L || length(dam_ids) == 0L) {
    return(0)
  }
  shared <- if (anyNA(sire_ids) || anyNA(dam_ids)) {
    0L
  } else {
    length(intersect(sire_ids, dam_ids))
  }
  as.double(length(sire_ids)) * as.double(length(dam_ids)) - shared
}

# Which rows a family compares, decided once for both the builder and the
# guard's counter. The builder materialises `sources`; the counter reads the
# same sources. Neither re-derives which pool feeds which role, whether the
# completion rows apply, or which same-ID row `setdiff()` removed.
#
# Each source is a rectangle of (sire_id, dam_id) rows before the shared
# filters. `excluded_same_id` records a same-ID row the source itself drops:
# completion rows exclude the recorded ID from the opposite pool, and the
# pair message reports that exclusion.
.parent_candidate_plan <- function(parent, sire_pool, dam_pool,
                                        completion_search = TRUE) {
  recorded_has_sire <- .entry_has_parent(parent, "sire")
  recorded_has_dam <- .entry_has_parent(parent, "dam")
  completion <- isTRUE(completion_search) &&
    xor(recorded_has_sire, recorded_has_dam)
  sources <- list(list(
    kind = "alternative",
    sire_ids = if (recorded_has_sire) names(sire_pool) else NA_character_,
    dam_ids = if (recorded_has_dam) names(dam_pool) else NA_character_,
    excluded_same_id = 0L
  ))
  if (completion) {
    sources[[length(sources) + 1L]] <- if (recorded_has_dam) {
      list(
        kind = "completion",
        sire_ids = setdiff(names(sire_pool), parent$dam_id),
        dam_ids = parent$dam_id,
        excluded_same_id = as.integer(
          .has_id(parent$dam_id) &&
            as.character(parent$dam_id) %in% names(sire_pool)
        )
      )
    } else {
      list(
        kind = "completion",
        sire_ids = parent$sire_id,
        dam_ids = setdiff(names(dam_pool), parent$sire_id),
        excluded_same_id = as.integer(
          .has_id(parent$sire_id) &&
            as.character(parent$sire_id) %in% names(dam_pool)
        )
      )
    }
  }
  list(
    sources = sources,
    recorded_sire_id = parent$sire_id,
    recorded_dam_id = parent$dam_id,
    recorded_key = .parent_pair_key(parent$sire_id, parent$dam_id),
    recorded_side = if (recorded_has_sire) {
      "sire"
    } else if (recorded_has_dam) {
      "dam"
    } else {
      NA_character_
    },
    completion = completion
  )
}

# Materialise the rows a plan describes: every source expanded, same-ID rows
# dropped, the recorded row prepended, and repeated pair keys collapsed. This
# is the only place that builds the table; the guard's counter walks the same
# plan instead of repeating these rules.
.build_parent_candidates <- function(plan) {
  pieces <- lapply(plan$sources, function(source) {
    piece <- .typed_pair_grid(source$sire_ids, source$dam_ids)
    piece$completion <- rep(
      identical(source$kind, "completion"), nrow(piece)
    )
    piece
  })
  grid <- do.call(rbind, pieces)
  grid$pair_key <- if (nrow(grid) == 0L) {
    character(0)
  } else {
    .parent_pair_keys(grid$sire_id, grid$dam_id)
  }
  recorded_row <- data.frame(
    sire_id = plan$recorded_sire_id,
    dam_id = plan$recorded_dam_id,
    completion = FALSE,
    pair_key = plan$recorded_key,
    stringsAsFactors = FALSE
  )
  grid <- rbind(
    recorded_row,
    grid[grid$pair_key != plan$recorded_key, , drop = FALSE]
  )
  grid[!duplicated(grid$pair_key), , drop = FALSE]
}

.parent_candidates <- function(parent, sire_pool, dam_pool,
                                    max_parent_pairs,
                                    completion_search = TRUE) {
  plan <- .parent_candidate_plan(
    parent, sire_pool, dam_pool, completion_search
  )
  grid <- .build_parent_candidates(plan)
  truncated <- nrow(grid) > max_parent_pairs
  if (truncated) {
    grid <- grid[seq_len(max_parent_pairs), , drop = FALSE]
  }
  grid$candidate_type <- c("recorded", rep("alternative", nrow(grid) - 1L))
  grid$candidate_type[grid$completion] <- "completion"
  grid <- grid[, c("candidate_type", "sire_id", "dam_id", "pair_key"), drop = FALSE]

  sire_genotypes <- lapply(grid$sire_id, function(parent_id) {
    if (.has_id(parent_id)) sire_pool[[parent_id]] else NULL
  })
  dam_genotypes <- lapply(grid$dam_id, function(parent_id) {
    if (.has_id(parent_id)) dam_pool[[parent_id]] else NULL
  })
  list(
    table = grid,
    sire_genotypes = sire_genotypes,
    dam_genotypes = dam_genotypes,
    truncated = truncated
  )
}

.parent_search_pools <- function(parent_entries, candidate_parents = NULL) {
  sire_pool <- .role_parent_pool(parent_entries, "sire")
  dam_pool <- .role_parent_pool(parent_entries, "dam")
  if (!is.null(candidate_parents)) {
    sire_pool <- .extend_role_pool(
      sire_pool, candidate_parents, "sire", dam_pool
    )
    dam_pool <- .extend_role_pool(
      dam_pool, candidate_parents, "dam", sire_pool
    )
  }
  list(sire = sire_pool, dam = dam_pool)
}

# A zero-parent family is searched only when it has at least two usable
# observed reference siblings and at least one role pool to search -- the same gate
# `.search_0p_family()` applies. A candidate catalog extends the pools; it
# is not required, because the registered records supply them too.
.zero_p_family_searched <- function(family_id, ref_sib_table, genotype,
                                     sire_n, dam_n) {
  if ((sire_n + dam_n) == 0L || is.null(ref_sib_table)) {
    return(FALSE)
  }
  index <- which(ref_sib_table$family_id == family_id)
  if (length(index) == 0L) {
    return(FALSE)
  }
  weight <- ref_sib_table$weight[index]
  usable <- is.finite(weight) & weight > .Machine$double.eps
  child_ids <- ref_sib_table$individual_id[index][usable]
  if (length(child_ids) < 2L) {
    return(FALSE)
  }
  observed <- if (is.null(genotype)) {
    rep(TRUE, length(child_ids))
  } else {
    vapply(child_ids, function(child_id) {
      any(!is.na(genotype[child_id, ]))
    }, logical(1))
  }
  sum(observed) >= 2L
}

# The marker floor an internally built ref_check applies when the guard is called
# without one. Read from the reference check's own formals so the two cannot drift, the
# same way `.internal_pair_limit()` reads the pair limit.
.check_marker_floor <- function() {
  eval(
    formals(check_reference_records)$min_effective_markers,
    envir = environment(check_reference_records)
  )
}

# Effective reference siblings of one family, counted the way `.check_parent_family()`
# counts them before it opens the completion search: a finite positive weight,
# and at least `min_effective_markers` markers observed in both the reference sibling and
# the recorded parent. `.offspring_loglik()` counts a marker when the
# child is observed and at least one recorded parent is observed; a one-parent
# family has one recorded side, so the count is the overlap of the two observed
# vectors. A `NULL` genotype row counts no markers, which matches a floor of
# zero still treating every usable reference sibling as effective. The reference check's early
# return at zero effective reference siblings builds no grid at all; this count keeps the
# recorded-side rows instead, which is never smaller and is already the
# direction the guard takes elsewhere.
.effective_ref_sib_count <- function(family_id, parent, ref_sib_table,
                                         genotype, min_effective_markers) {
  index <- which(ref_sib_table$family_id == family_id)
  if (length(index) == 0L) {
    return(0L)
  }
  weight <- ref_sib_table$weight[index]
  usable <- is.finite(weight) & weight > .Machine$double.eps
  child_ids <- ref_sib_table$individual_id[index][usable]
  if (length(child_ids) == 0L) {
    return(0L)
  }
  parent_geno <- if (.entry_has_parent(parent, "sire")) {
    parent$sire_geno
  } else {
    parent$dam_geno
  }
  observed <- if (is.null(parent_geno)) {
    rep(FALSE, ncol(genotype))
  } else {
    !is.na(parent_geno)
  }
  marker_count <- vapply(child_ids, function(child_id) {
    sum(!is.na(genotype[child_id, ]) & observed)
  }, integer(1))
  sum(marker_count >= min_effective_markers)
}

# How many rows one plan source contributes, without expanding anything. The
# plan already decided the shape:
#   * "grid": both roles carry real ids, so the builder expands the typed
#     rectangle and drops same-ID rows;
#   * "line": one role is the missing-ID sentinel, so every row carries an NA
#     on that side. The same-ID filter never fires;
#   * "empty": a role has no ids at all.
#
# `expanded` is the rectangle the builder creates before the same-ID filter.
# It contains every row the source can contribute, so it is a safe upper
# bound; nothing here predicts which rows the pair key will merge. A source's
# `excluded_same_id` is not part of `expanded`: `setdiff()` removed that row
# before the rectangle existed.
.parent_source_footprint <- function(source) {
  sire <- source$sire_ids
  dam <- source$dam_ids
  if (length(sire) == 0L || length(dam) == 0L) {
    return(list(kind = "empty", expanded = 0, same_id = 0L))
  }
  sire_missing <- anyNA(sire)
  dam_missing <- anyNA(dam)
  if (sire_missing || dam_missing) {
    # `.parent_candidate_plan()` writes the sentinel as the unrecorded
    # role, never a mix of NA and ids. A mix would let the same-ID filter fire
    # on the real part, which this count does not model.
    mixed <- (sire_missing && !all(is.na(sire))) ||
      (dam_missing && !all(is.na(dam)))
    if (mixed) {
      stop("internal error: a candidate source mixes the missing-ID sentinel with ids")
    }
    return(list(
      kind = "line",
      expanded = as.double(length(sire)) * as.double(length(dam)),
      same_id = 0L,
      missing_role = if (sire_missing) "sire" else "dam",
      ids = if (sire_missing) dam else sire
    ))
  }
  list(
    kind = "grid",
    expanded = as.double(length(sire)) * as.double(length(dam)),
    same_id = as.integer(length(intersect(sire, dam))),
    sire_ids = sire,
    dam_ids = dam
  )
}

# Pair keys are built from the two id strings: the sorted ids are joined with
# ":", and a missing id becomes "?". The encoding is not one-to-one, and no
# arithmetic over the id sets can say which rows it merges:
#   * an id may contain ":" (`A x B:C` and `A:B x C` both key to `A:B:C`);
#     an empty string or NA reads as missing, while a literal "?" remains a
#     distinct ID after encoding;
#   * `.parent_pair_key()` sorts the two encoded IDs with radix ordering, so
#     vectorized generation must preserve byte ordering and exact ties.
# The counter therefore has one mechanism: key every row the builder would
# materialise with the builder's key definition, dedupe, and count. Identity
# has one definition and the count has one route.
#
# Keys of concrete rows, with same-ID rows dropped the way the typed grid
# drops them.
.row_keys <- function(sire_id, dam_id) {
  keep <- is.na(sire_id) | is.na(dam_id) | sire_id != dam_id
  if (!any(keep)) {
    return(character(0))
  }
  .parent_pair_keys(sire_id[keep], dam_id[keep])
}

# Pair-key work while counting. The guard only needs to know whether a
# family's table reaches the limit, so enumeration walks a rectangle in chunks
# and stops once the accumulated keys pass the budget. A rectangle can be far
# larger than the budget -- a roster of ten thousand sires and ten thousand
# dams is a hundred million rows -- so the index vectors are built per chunk
# and never materialised whole.
.pair_key_chunk <- 65536L
.pair_key_slack <- 50000

# Walk `sire_ids x dam_ids` chunk by chunk, adding each chunk's keys to
# `state$keys` and clearing `state$complete` once the budget is passed. The
# row-to-pair mapping is arithmetic, so no `rep()` of the pools is ever made.
.walk_pair_rectangle <- function(sire_ids, dam_ids, state, key_budget,
                                      chunk = .pair_key_chunk) {
  n_dam <- length(dam_ids)
  total <- as.double(length(sire_ids)) * as.double(n_dam)
  start <- 1
  while (start <= total) {
    stop_at <- min(start + chunk - 1, total)
    index <- start:stop_at
    sire_pick <- (index - 1) %/% n_dam + 1
    dam_pick <- (index - 1) %% n_dam + 1
    state$keys <- unique(c(state$keys, .row_keys(
      sire_ids[sire_pick], dam_ids[dam_pick]
    )))
    if (length(state$keys) > key_budget) {
      state$complete <- FALSE
      return(invisible(FALSE))
    }
    start <- stop_at + 1
  }
  invisible(TRUE)
}

# Keys of every row a footprint contributes. A grid contributes its whole
# `sire_ids x dam_ids` rectangle and a line its `NA x ids` or `ids x NA`
# rectangle; each rectangle is walked in chunks, so no pool is expanded whole.
.source_keys <- function(footprint, state, key_budget = Inf) {
  if (identical(footprint$kind, "empty")) {
    return(invisible(NULL))
  }
  if (identical(footprint$kind, "line")) {
    ids <- footprint$ids
    missing <- NA_character_
    if (identical(footprint$missing_role, "sire")) {
      .walk_pair_rectangle(missing, ids, state, key_budget)
    } else {
      .walk_pair_rectangle(ids, missing, state, key_budget)
    }
    return(invisible(NULL))
  }
  .walk_pair_rectangle(
    footprint$sire_ids, footprint$dam_ids, state, key_budget
  )
  invisible(NULL)
}

# The row set `.build_parent_candidates()` would create from a plan,
# before the recorded row is prepended: distinct pair keys over every source
# row, same-ID rows dropped the way the typed grid drops them. Every row is
# keyed with the builder's own key function; nothing is counted
# arithmetically, so a key collision or a locale-dependent sort tie is read
# exactly as the builder meets it.
#
# `upper` bounds the table without computing a key: every source row once,
# plus the recorded row. No membership test subtracts the recorded row, in
# either orientation: whether the builder folds that row into the source rows
# is decided by the pair key alone, and the reverse orientation need not share
# a key (the locale may tie two distinct ids). Deduplication can only make the
# table smaller, so the raw row count is a safe bound; same-ID rows are inside
# `expanded` too, which only raises it.
#
# `key_budget` bounds the enumeration. Reaching it means the family has
# already exceeded the limit the budget was sized for, so `exact` becomes
# FALSE and `distinct` is a lower bound rather than the count. `admit` is the
# opposite shortcut: a plan whose upper bound is at most `admit` cannot exceed
# it, so no key is computed and `bounded` is TRUE. `skip_above` drops a family
# whose upper bound cannot raise its shape's count already measured; it is
# skipped without keys and carries no count. Both shortcuts read the same
# bound, so both are safe for the same reason.
.parent_candidate_rowset <- function(plan, key_budget = Inf, admit = Inf,
                                          skip_above = -Inf) {
  footprints <- lapply(plan$sources, .parent_source_footprint)
  kinds <- vapply(footprints, `[[`, character(1), "kind")
  if (sum(kinds == "grid") > 1L) {
    stop("internal error: more than one typed candidate source")
  }
  if (sum(kinds == "line") > 1L) {
    stop("internal error: more than one line candidate source")
  }
  same_id <- sum(vapply(footprints, `[[`, integer(1), "same_id")) +
    sum(vapply(plan$sources, `[[`, integer(1), "excluded_same_id"))
  expanded <- sum(vapply(footprints, `[[`, numeric(1), "expanded"))
  typed <- sum(vapply(footprints, function(footprint) {
    footprint$expanded - footprint$same_id
  }, numeric(1)))
  upper <- expanded + 1
  rowset <- list(
    distinct = NA_real_,
    recorded_inside = NA,
    expanded = expanded,
    same_id = same_id,
    typed = typed,
    merged = NA_real_,
    exact = FALSE,
    bounded = FALSE,
    skipped = FALSE,
    upper = upper
  )
  if (upper <= skip_above) {
    rowset$skipped <- TRUE
    return(rowset)
  }
  if (is.finite(admit) && upper <= admit) {
    rowset$bounded <- TRUE
    return(rowset)
  }
  state <- new.env(parent = emptyenv())
  state$keys <- character(0)
  state$complete <- TRUE
  for (footprint in footprints) {
    .source_keys(footprint, state, key_budget = key_budget)
    if (!state$complete) {
      break
    }
  }
  rowset$distinct <- length(state$keys)
  rowset$exact <- state$complete
  # The recorded row may sit among the keys the walk did not reach. Counting
  # it as inside leaves `distinct` itself the lower bound.
  rowset$recorded_inside <- if (state$complete) {
    plan$recorded_key %in% state$keys
  } else {
    TRUE
  }
  rowset$merged <- if (state$complete) {
    typed - length(state$keys)
  } else {
    NA_real_
  }
  rowset
}

# `bound` says what `size` is: "exact" the table's row count, "upper" the
# family's upper bound (the limit has already admitted it), "lower" the keys
# counted before the walk stopped, or "skipped" no count at all because the
# family cannot raise the batch maximum. Only "lower" can appear when the
# guard refuses, because a bounded count is at most the limit by construction.
.parent_candidate_count <- function(plan, key_budget = Inf, admit = Inf,
                                         skip_above = -Inf) {
  rowset <- .parent_candidate_rowset(
    plan, key_budget = key_budget, admit = admit, skip_above = skip_above
  )
  bound <- if (rowset$skipped) {
    "skipped"
  } else if (rowset$bounded) {
    "upper"
  } else if (rowset$exact) {
    "exact"
  } else {
    "lower"
  }
  list(
    size = switch(bound,
      exact = 1 + rowset$distinct - as.double(rowset$recorded_inside),
      upper = rowset$upper,
      lower = rowset$distinct,
      NA_real_
    ),
    same_id = rowset$same_id,
    merged = rowset$merged,
    recorded_outside = if (identical(bound, "exact")) {
      !rowset$recorded_inside
    } else {
      NA
    },
    completion = plan$completion,
    side = plan$recorded_side,
    bound = bound,
    upper = rowset$upper
  )
}

# Demand of the parent-pair comparison grid (design section 6.2). A call that
# builds its own reference check would otherwise truncate a grid larger than
# the reference check's default without the caller having asked for it. The demand is
# the largest grid any one family compares, because truncation is applied per
# family, not to the batch sum. Families are the reference check's own set: the declared
# parent families plus families declared only by reference siblings, completed as
# zero-parent records the same way the reference check completes them.
#
# Per-family counts are read from the same plan the builder walks
# (`.parent_candidate_plan()`): the plan, not this function, decides
# which pool feeds which role, whether the completion rows apply, and which
# same-ID row `setdiff()` removed. `.parent_candidate_count()` then
# counts the plan's rows: a table small enough to build is counted by building
# it with the real generator; a larger one is read from the same plan without
# expanding anything.
#
# What the counts cover:
#   * two recorded parents compare the typed sire x dam grid (S * D pairs less
#     the same-ID pairs the typed grid drops) plus the recorded pair row, less
#     the source rows the builder folds into that row. Which rows fold is read
#     from the pair key during enumeration; no direction or set arithmetic is
#     assumed. A registered parent whose genotype is entirely missing
#     normalises to `NULL` and drops out of the search pool, so its recorded
#     pair is a new row, not a replacement;
#   * zero recorded parents compare `.zero_p_candidate_grid()`, for every
#     zero-parent family the reference check actually searches (see above), with or
#     without a candidate catalog. That grid keeps both orientations of a
#     pair, so its demand is the typed row count without the reversed fold;
#   * one recorded parent compares the recorded-side ledger plus the completion
#     rows (S + D rows), less one when the recorded parent also appears in the
#     opposite pool (that pair is the same-ID row the completion source drops).
#     The recorded row replaces a ledger row only when the recorded parent is
#     in its own role's pool; when its genotype is entirely missing it adds a
#     row instead. The ref_check switches completion search on only at two or more
#     effective reference siblings, so the plan carries each family's own switch: below
#     it the table is the recorded side alone (S or D rows, no same-ID row to
#     drop, plus the recorded row when it is outside its own pool). When no
#     reference-sibling table is supplied (internal callers only), the reference-sibling count
#     cannot be taken and the completion form is measured, which is never
#     smaller.
# The binding demand is the maximum over the family shapes present. It is not
# their sum, and it is not always the typed product: S + D exceeds S * D when
# one pool holds a single parent.
#
# The package tests compare this count with `.parent_candidates()` row
# counts across the shapes, including the missing-genotype case, and check it
# row for row against `.build_parent_candidates()`.
# The precheck does not repeat the reference check's state-space cap, so a family the
# ref_check would skip as too large is still counted here. Both omissions can only
# make the measurement larger, never smaller.
# A batch with no two-parent family, no searchable zero-parent family and no
# one-parent family has no grid, so the guard does not apply to it.
#
# `limit` makes the measurement cheap for the batch it will admit. Without it
# every family is counted by real keys. With it, a family whose upper bound
# (its source rows plus the recorded row, with no membership deduction) is at
# most the limit is admitted without computing a key and reports that upper
# bound; a family that could reach the limit has its keys
# enumerated in chunks, with a budget just above the limit, stopping as soon
# as the count passes it. Two families never compute a key: one admitted by
# that bound, and one whose upper bound cannot beat the largest count already
# measured. `demand_exact` is TRUE only when the whole batch was compared --
# the binding count is exact and no family stopped at its floor. A refusal
# reports an exact count or a floor, never an upper bound, because an admitted
# family is under the limit by construction.
# Completion flags for one-parent families. Kept out of the demand function so
# the reference-sibling-floor branching does not count against its own complexity.
.pair_completion_flags <- function(entries, known, ref_sib_table, genotype,
                                        min_effective_markers = NULL) {
  completion <- rep(TRUE, length(entries))
  if (is.null(ref_sib_table) || is.null(genotype)) {
    return(completion)
  }
  one <- which(known == 1L)
  if (length(one) == 0L) {
    return(completion)
  }
  if (is.null(min_effective_markers)) {
    min_effective_markers <- .check_marker_floor()
  }
  completion[one] <- vapply(entries[one], function(parent) {
    .effective_ref_sib_count(
      parent$family_id, parent, ref_sib_table, genotype,
      min_effective_markers
    ) >= 2L
  }, logical(1))
  completion
}

# The key budget and the admission shortcut that go with a `limit`. Without a
# limit both are infinite, which also turns the shortcut off.
.pair_key_limits <- function(limit = NULL) {
  if (is.null(limit)) {
    return(list(budget = Inf, admit = Inf))
  }
  list(budget = limit + .pair_key_slack, admit = limit)
}

# Count each family's plan, stopping once a family is known to be over the
# limit: the refusal is settled then, and the remaining families are not read.
# `complete` is FALSE when a family stopped at its floor, because the
# remaining families were never compared with it. A family whose upper bound
# cannot beat the largest count already measured *for its own shape* is
# skipped without keys -- its true size is at most its upper bound, so it
# cannot become that shape's maximum, and the two shapes are compared with
# each other later. The per-shape bests keep each shape's reported count the
# true maximum of the families actually compared.
.pair_family_counts <- function(plans, known, budget, admit) {
  counts <- vector("list", length(plans))
  best <- list(`1` = -Inf, `2` = -Inf)
  complete <- TRUE
  for (index in seq_along(plans)) {
    if (is.null(plans[[index]])) {
      next
    }
    shape <- as.character(known[[index]])
    counts[[index]] <- .parent_candidate_count(
      plans[[index]], key_budget = budget, admit = admit,
      skip_above = best[[shape]]
    )
    if (identical(counts[[index]]$bound, "lower")) {
      complete <- FALSE
      break
    }
    if (!identical(counts[[index]]$bound, "skipped")) {
      best[[shape]] <- max(best[[shape]], counts[[index]]$size)
    }
  }
  list(counts = counts, complete = complete)
}

# The family with the largest measured row count, ignoring skipped families
# (their upper bound cannot raise the maximum). `NULL` when none was counted.
.largest_family_count <- function(counts, known, kind) {
  candidates <- counts[known == kind]
  candidates <- Filter(function(count) {
    !is.null(count) && !is.na(count$size)
  }, candidates)
  if (length(candidates) == 0L) {
    return(NULL)
  }
  candidates[[which.max(vapply(candidates, `[[`, numeric(1), "size"))]]
}

.parent_pair_grid_demand <- function(parent_entries, candidate_parents = NULL,
                                          ref_sib_table = NULL, genotype = NULL,
                                          min_effective_markers = NULL,
                                          limit = NULL) {
  family_ids <- sort(union(names(parent_entries), unique(ref_sib_table$family_id)))
  entries <- .complete_parent_entries(parent_entries, family_ids)
  pools <- .parent_search_pools(entries, candidate_parents)
  sire_ids <- names(pools$sire)
  dam_ids <- names(pools$dam)
  sire_n <- length(sire_ids)
  dam_n <- length(dam_ids)
  overlap <- length(intersect(sire_ids, dam_ids))
  known <- vapply(entries, .known_parent_count, integer(1))
  # Follow each one-parent family's own `completion_search` value. Without an
  # reference-sibling table (internal callers only) the reference-sibling count cannot be taken, so
  # the completion form is measured, as before.
  completion <- .pair_completion_flags(
    entries, known, ref_sib_table, genotype, min_effective_markers
  )
  n_two <- sum(known == 2L)
  n_one <- sum(known == 1L)
  n_zero <- sum(known == 0L)
  n_zero_search <- if (n_zero == 0L) {
    0L
  } else {
    sum(vapply(entries[known == 0L], function(parent) {
      .zero_p_family_searched(
        parent$family_id, ref_sib_table, genotype, sire_n, dam_n
      )
    }, logical(1)))
  }
  pair_grid <- n_two > 0L || n_zero_search > 0L
  single_grid <- n_one > 0L
  if (!pair_grid && !single_grid) {
    return(list(
      applicable = FALSE,
      shape = "none",
      pair_source = "none",
      demand = 0,
      demand_exact = TRUE,
      pair_demand = 0,
      single_demand = 0,
      single_same_id = 0L,
      single_recorded_outside = FALSE,
      single_completion = NA,
      single_side = NA_character_,
      pair_same_id = 0L,
      pair_merged = 0,
      pair_recorded_outside = FALSE,
      sire_pool = sire_n,
      dam_pool = dam_n,
      overlap = overlap,
      n_two = n_two,
      n_one = n_one,
      n_zero = n_zero,
      n_zero_search = n_zero_search
    ))
  }
  plans <- lapply(seq_along(entries), function(index) {
    if (known[[index]] == 0L) {
      # A zero-parent family is measured by its own search grid below, which
      # appends single-side rows after truncation and never reaches the
      # recorded-family builder.
      return(NULL)
    }
    .parent_candidate_plan(
      entries[[index]], pools$sire, pools$dam,
      completion_search = completion[[index]]
    )
  })
  # A family whose upper bound already fits under the limit is admitted
  # without computing a key; one that could reach the limit is enumerated in
  # chunks with a budget just above it, because the guard needs to know
  # whether the limit was passed, not the exact count; and one whose upper
  # bound cannot beat the largest count so far is skipped. Once a family stops
  # at its floor the refusal is settled, so the remaining families are not
  # read -- but the batch count they would have contributed to is then only a
  # floor, and it stays marked as one below.
  key_limits <- .pair_key_limits(limit)
  measured <- .pair_family_counts(
    plans, known, key_limits$budget, key_limits$admit
  )
  counts <- measured$counts
  counts_complete <- measured$complete
  pair_demand <- 0
  pair_bound <- "exact"
  pair_source <- "none"
  pair_same_id <- 0L
  pair_merged <- 0
  pair_recorded_outside <- FALSE
  two_best <- .largest_family_count(counts, known, 2L)
  if (!is.null(two_best)) {
    pair_demand <- two_best$size
    pair_bound <- two_best$bound
    pair_source <- "two"
    pair_same_id <- two_best$same_id
    pair_merged <- two_best$merged
    pair_recorded_outside <- two_best$recorded_outside
  }
  if (n_zero_search > 0L) {
    zero_size <- .typed_pair_rows(sire_ids, dam_ids)
    if (zero_size > pair_demand) {
      # The zero-parent grid is exact by construction, but a family that
      # stopped at its floor was never compared with it, so the batch is still
      # a floor. It may raise the number; it may not clear the mark.
      pair_demand <- zero_size
      pair_bound <- if (counts_complete) "exact" else "lower"
      pair_source <- "zero"
      pair_same_id <- as.integer(overlap)
      pair_merged <- 0
      pair_recorded_outside <- FALSE
    }
  }
  single_demand <- 0
  single_bound <- "exact"
  single_same_id <- 0L
  single_recorded_outside <- FALSE
  single_completion <- NA
  single_side <- NA_character_
  single_best <- .largest_family_count(counts, known, 1L)
  if (!is.null(single_best)) {
    single_demand <- single_best$size
    single_bound <- single_best$bound
    single_same_id <- single_best$same_id
    single_recorded_outside <- single_best$recorded_outside
    single_completion <- single_best$completion
    single_side <- single_best$side
  }
  pair_binds <- pair_grid && (!single_grid || pair_demand >= single_demand)
  demand_bound <- if (pair_binds) pair_bound else single_bound
  list(
    applicable = TRUE,
    shape = if (pair_binds) "pair" else "single",
    pair_source = pair_source,
    demand = if (pair_binds) pair_demand else single_demand,
    # An exact count from the binding family is not an exact batch figure
    # while another family was left at its floor.
    demand_exact = identical(demand_bound, "exact") && counts_complete,
    pair_demand = pair_demand,
    single_demand = single_demand,
    single_same_id = single_same_id,
    single_recorded_outside = single_recorded_outside,
    single_completion = single_completion,
    single_side = single_side,
    pair_same_id = pair_same_id,
    pair_merged = pair_merged,
    pair_recorded_outside = pair_recorded_outside,
    sire_pool = sire_n,
    dam_pool = dam_n,
    overlap = overlap,
    n_two = n_two,
    n_one = n_one,
    n_zero = n_zero,
    n_zero_search = n_zero_search
  )
}

# Preflight refusal for an over-limit grid. The equal-to-limit case passes:
# the boundary itself is not a truncation.
.check_parent_pair_grid <- function(parent_entries, candidate_parents = NULL,
                                         max_parent_pairs,
                                         ref_sib_table = NULL, genotype = NULL,
                                         min_effective_markers = NULL) {
  demand <- .parent_pair_grid_demand(
    parent_entries, candidate_parents, ref_sib_table, genotype,
    min_effective_markers = min_effective_markers,
    limit = max_parent_pairs
  )
  if (!demand$applicable || demand$demand <= max_parent_pairs) {
    return(invisible(demand))
  }
  # The display text and the code argument are different strings: a floor is
  # "at least N" in prose, but `max_parent_pairs` takes a number, and a floor
  # is not a limit known to be sufficient anyway, so it never enters the code.
  needed_number <- format(demand$demand, scientific = FALSE, trim = TRUE)
  needed <- if (isTRUE(demand$demand_exact)) {
    needed_number
  } else {
    paste0("at least ", needed_number)
  }
  limit <- format(max_parent_pairs, scientific = FALSE, trim = TRUE)
  composition <- paste0(
    "Families in this ref_check: ", demand$n_two,
    " with two recorded parents, ", demand$n_one, " with one, ",
    demand$n_zero, " with none"
  )
  if (demand$n_zero > 0L) {
    composition <- paste0(
      composition, " (", demand$n_zero_search,
      " searched for a parent pair)"
    )
  }
  detail <- if (identical(demand$shape, "pair")) {
    family_kind <- if (identical(demand$pair_source, "zero")) {
      "A zero-parent family search compares "
    } else {
      "A two-parent family compares "
    }
    same_id <- if (isTRUE(demand$pair_same_id > 0L)) {
      paste0(" less ", demand$pair_same_id, " same-ID pairs")
    } else {
      ""
    }
    # One measured correction: every pair the key encoding merges, whether the
    # same pair appears under both roles or two ids share a key.
    merged <- if (isTRUE(demand$pair_merged > 0)) {
      paste0(
        " less ",
        format(demand$pair_merged, scientific = FALSE, trim = TRUE),
        " pairs that share a pair key"
      )
    } else {
      ""
    }
    extra <- if (isTRUE(demand$pair_recorded_outside)) {
      " plus 1 recorded pair outside the pools"
    } else {
      ""
    }
    paste0(
      family_kind, needed, " role-compatible pairs: sire pool ",
      demand$sire_pool, " x dam pool ", demand$dam_pool, same_id, merged,
      extra, "; the current limit is ", limit, "."
    )
  } else {
    extra <- if (isTRUE(demand$single_recorded_outside)) {
      " plus 1 recorded row outside the pool"
    } else {
      ""
    }
    if (isTRUE(demand$single_completion)) {
      same_id <- if (isTRUE(demand$single_same_id > 0L)) {
        " less 1 same-ID row"
      } else {
        ""
      }
      paste0(
        "A one-parent family compares ", needed, " rows: sire pool ",
        demand$sire_pool, " + dam pool ", demand$dam_pool, same_id, extra,
        "; the current limit is ", limit, "."
      )
    } else {
      side_n <- if (identical(demand$single_side, "sire")) {
        demand$sire_pool
      } else {
        demand$dam_pool
      }
      paste0(
        "A one-parent family compares ", needed, " rows: ",
        demand$single_side, " pool ", side_n,
        " only (the family has fewer than two effective reference siblings, so the ",
        "completion search stays closed)", extra,
        "; the current limit is ", limit, "."
      )
    }
  }
  # Recovery differs by route. Either way the caller can build a larger ref_check;
  # with a catalog it must be passed together with that same catalog (the frozen
  # source record is checked before scoring). Dropping the catalog would turn
  # off candidate (X) competition and is not the same analysis.
  recovery <- if (is.null(candidate_parents)) {
    if (isTRUE(demand$demand_exact)) {
      paste0(
        "To run it, build the reference check with a larger limit and pass it as ",
        "`reference_check`: `ref_check <- check_reference_records(..., ",
        "max_parent_pairs = ", needed_number, ")`; ",
        "`assign_families(..., reference_check = ref_check)`."
      )
    } else {
      c(
        paste0(
          "The number above is a floor, not a sufficient limit: the count ",
          "stopped once it passed the current limit, so it does not state ",
          "how many rows the largest family compares."
        ),
        "i" = paste0(
          "To run it, build the reference check with a `max_parent_pairs` you have ",
          "shown to be large enough, or with a provable upper bound, and ",
          "pass it as `reference_check`. The ref_check reports truncation per ",
          "family; check that `candidate_truncated` is FALSE for every ",
          "family before relying on the result."
        )
      )
    }
  } else {
    if (isTRUE(demand$demand_exact)) {
      paste0(
        "To run it, build the reference check with a larger limit together with the ",
        "same catalog, then pass both: `ref_check <- check_reference_records(..., ",
        "candidate_parents = catalog, max_parent_pairs = ", needed_number,
        ")`; `assign_families(..., candidate_parents = catalog, ",
        "reference_check = ref_check)`. The reference check's frozen source record is ",
        "checked against the catalog before any scoring."
      )
    } else {
      c(
        paste0(
          "The number above is a floor, not a sufficient limit: the count ",
          "stopped once it passed the current limit, so it does not state ",
          "how many rows the largest family compares."
        ),
        "i" = paste0(
          "To run it, build the reference check with a `max_parent_pairs` you have ",
          "shown to be large enough, or with a provable upper bound, ",
          "together with the same catalog, and pass both to `assign_families()`; ",
          "check that `candidate_truncated` is FALSE for every family before ",
          "relying on the result."
        )
      )
    }
  }
  cli::cli_abort(
    c(
      "The parent-pair comparison grid exceeds `max_parent_pairs`.",
      "x" = detail,
      "i" = paste0(composition, "."),
      "i" = "No comparison was run: a truncated grid cannot support a frozen parent record.",
      recovery
    ),
    class = "sibswift_parent_pairs_exceeded"
  )
}

# Families whose comparison grid the reference check truncated. The flag lives on two
# tables: `parents` for registered parent records and
# `provisional_parent_pairs` for zero-parent searches. Checks written before
# the flag existed contribute nothing rather than erroring.
.truncated_grid_families <- function(reference_check) {
  if (is.null(reference_check)) {
    return(list(registered = character(0), provisional = character(0)))
  }
  collect <- function(table) {
    if (!is.data.frame(table) ||
          !all(c("family_id", "candidate_truncated") %in% names(table))) {
      return(character(0))
    }
    flag <- table$candidate_truncated
    if (length(flag) == 0L) {
      return(character(0))
    }
    keep <- !is.na(flag) & flag & !is.na(table$family_id)
    sort(unique(as.character(table$family_id[keep])))
  }
  list(
    registered = collect(reference_check$parents),
    provisional = collect(reference_check$provisional_parent_pairs)
  )
}

# One warning per call, after the result is complete. A truncated grid is a
# comparison the caller did not get; it must not pass as a finished ref_check.
.warn_truncated_grid <- function(reference_check) {
  truncated <- .truncated_grid_families(reference_check)
  family_ids <- sort(unique(c(truncated$registered, truncated$provisional)))
  if (length(family_ids) == 0L) {
    return(invisible(FALSE))
  }
  limit <- reference_check$params$max_parent_pairs
  limit_text <- if (length(limit) == 1L && !is.na(limit)) {
    format(limit, scientific = FALSE, trim = TRUE)
  } else {
    "its recorded limit"
  }
  shown <- utils::head(family_ids, 9L)
  more <- length(family_ids) - length(shown)
  family_text <- paste(shown, collapse = ", ")
  if (more > 0L) {
    family_text <- paste0(family_text, ", and ", more, " more")
  }
  consequences <- character(0)
  if (length(truncated$registered) > 0L) {
    consequences <- c(
      consequences,
      paste0(
        "A registered family with a truncated grid is held at AMBIGUOUS ",
        "unless a strong alternative was already found, and cannot reach ",
        "SUPPORTED."
      )
    )
  }
  if (length(truncated$provisional) > 0L) {
    consequences <- c(
      consequences,
      paste0(
        "A zero-parent pair search with a truncated grid stays provisional ",
        "and cannot be treated as a complete comparison."
      )
    )
  }
  # The ref_check records whether it was built with a candidate catalog. With one,
  # the larger ref_check must be paired with that same catalog in `assign_families()`;
  # the frozen source record is checked before scoring. Dropping the catalog
  # would turn off candidate (X) competition and is not the same analysis.
  used_catalog <- isTRUE(reference_check$params$candidate_parents_used)
  recovery <- if (!used_catalog) {
    paste0(
      "To compare them, build the reference check with a larger limit ",
      "(`check_reference_records(..., max_parent_pairs = <larger>)`) and pass ",
      "it as `reference_check`."
    )
  } else {
    paste0(
      "To compare them, build the reference check with a larger limit together with the ",
      "same catalog (`check_reference_records(..., candidate_parents = catalog, ",
      "max_parent_pairs = <larger>)`) and pass both to `assign_families()`; the ",
      "reference check's frozen source record is checked against the catalog before ",
      "scoring."
    )
  }
  # Family IDs travel as data through cli interpolation. Pasting them into the
  # template would evaluate a legal ID such as `F{valid1}` as a cli
  # expression and turn a completed call into an error.
  cli::cli_warn(
    c(
      paste0(
        "The parent-pair comparison was truncated for ", length(family_ids),
        " family/families: the candidate pair combinations exceed ",
        "`max_parent_pairs` (", limit_text, ")."
      ),
      "i" = "Affected families: {family_text}.",
      "i" = consequences,
      recovery
    ),
    class = "sibswift_parent_pairs_truncated"
  )
  invisible(TRUE)
}

.parent_id_key <- function(id) {
  if (!.has_id(id)) {
    return("?")
  }
  id <- gsub("%", "%25", as.character(id), fixed = TRUE)
  utils::URLencode(id, reserved = TRUE)
}

.parent_pair_key <- function(sire_id, dam_id) {
  pair <- c(.parent_id_key(sire_id), .parent_id_key(dam_id))
  paste(sort(pair, method = "radix"), collapse = ":")
}

# Vector form of repeated `.parent_pair_key()` calls. Comparing positions in
# the radix-sorted encoding table preserves scalar ordering without using the
# process locale, and each distinct ID is encoded only once per call.
.parent_pair_keys <- function(sire_id, dam_id) {
  ids <- unique(c(sire_id, dam_id))
  encoded <- vapply(ids, .parent_id_key, character(1), USE.NAMES = FALSE)
  rank <- match(encoded, sort(encoded, method = "radix"))
  sire <- match(sire_id, ids)
  dam <- match(dam_id, ids)
  swap <- rank[dam] < rank[sire]
  first <- ifelse(swap, encoded[dam], encoded[sire])
  second <- ifelse(swap, encoded[sire], encoded[dam])
  paste(first, second, sep = ":")
}

# 0P+kO provisional parent search (design Section 6.2): families without
# registered parents are searched for a shared parent pair over the same
# role-compatible pool as the 2P path (typed sire x dam grid, single-side
# unsampled candidates, and the double-unsampled candidate). The result is a
# read-only PROVISIONAL_PARENT_PAIR diagnostic: it never rewrites `parents`,
# never changes family status, and never feeds the mating topology.
.search_0p_parents <- function(genotype, parent_entries, ref_sibs,
                                    population_af, error_rate,
                                    ref_sib_contamination,
                                    ref_sib_mislabel_prior,
                                    max_parent_pairs,
                                    max_bundle_states,
                                    candidate_parents = NULL,
                                    n_cores = 1L) {
  zero_p_ids <- names(parent_entries)[vapply(parent_entries, function(parent) {
    .known_parent_count(parent) == 0L
  }, logical(1))]
  if (length(zero_p_ids) == 0L) {
    return(.empty_0p_pairs())
  }
  pools <- .parent_search_pools(parent_entries, candidate_parents)
  # The whole batch shares one family-independent precomputation (built only on
  # first real use, see `.precompute_thunk()`).
  precompute <- .precompute_thunk(
    genotype = genotype,
    population_af = population_af,
    error_rate = error_rate
  )
  # One task per family without registered parents (design 10.5.2b names
  # `.search_0p_family()` as cuttable by family). As in the two loops
  # above: the complete pools travel with every task, and `precompute` goes in
  # unbuilt so each worker builds its own copy on first real use.
  one_family <- function(family_id) {
    .search_0p_family(
      family_id = family_id,
      genotype = genotype,
      ref_sibs = ref_sibs,
      sire_pool = pools$sire,
      dam_pool = pools$dam,
      population_af = population_af,
      error_rate = error_rate,
      ref_sib_contamination = ref_sib_contamination,
      ref_sib_mislabel_prior = ref_sib_mislabel_prior,
      max_parent_pairs = max_parent_pairs,
      max_bundle_states = max_bundle_states,
      precompute = precompute
    )
  }
  rows <- if (n_cores > 1L) {
    .parallel_map(zero_p_ids, one_family, n_cores)
  } else {
    lapply(zero_p_ids, one_family)
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

.search_0p_family <- function(family_id, genotype, ref_sibs,
                                   sire_pool, dam_pool,
                                   population_af, error_rate,
                                   ref_sib_contamination,
                                   ref_sib_mislabel_prior,
                                   max_parent_pairs,
                                   max_bundle_states,
                                   precompute = NULL) {
  ref_sib_index <- which(ref_sibs$family_id == family_id)
  child_ids <- ref_sibs$individual_id[ref_sib_index]
  child_weight <- ref_sibs$weight[ref_sib_index]
  usable <- is.finite(child_weight) & child_weight > .Machine$double.eps
  child_ids <- child_ids[usable]
  child_weight <- child_weight[usable]
  observed <- vapply(child_ids, function(child_id) {
    any(!is.na(genotype[child_id, ]))
  }, logical(1))
  child_ids <- child_ids[observed]
  child_weight <- child_weight[observed]
  if (
    length(child_ids) < 2L ||
      (length(sire_pool) == 0L && length(dam_pool) == 0L)
  ) {
    return(.zero_p_pair_row(family_id, "INSUFFICIENT_INFORMATION"))
  }
  spec <- .bundle_state_spec(
    genotype = genotype,
    child_ids = child_ids,
    child_weight = child_weight,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    max_bundle_states = max_bundle_states,
    enumerate_states = TRUE
  )
  if (isTRUE(spec$exceeded)) {
    return(.zero_p_pair_row(family_id, "INSUFFICIENT_INFORMATION"))
  }
  grid <- .zero_p_candidate_grid(sire_pool, dam_pool, max_parent_pairs)
  sire_codes <- .parent_candidate_codes(
    grid$table$sire_id, sire_pool, ncol(genotype)
  )
  dam_codes <- .parent_candidate_codes(
    grid$table$dam_id, dam_pool, ncol(genotype)
  )
  parent_index_usage <- .parent_pair_usage( # nolint: object_usage_linter. # Optional codes validated by the callee.
    grid$sire_genotypes,
    grid$dam_genotypes,
    ncol(genotype),
    sire_codes = sire_codes,
    dam_codes = dam_codes
  )
  cache <- .bundle_candidate_cache(
    genotype = genotype,
    spec = spec,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = ref_sib_contamination,
    precompute = precompute,
    parent_index_usage = parent_index_usage
  )
  # The state background depends only on `spec$state` and
  # `spec$weighted_background`, and both are fixed for the whole grid of this
  # family, so it is computed once here instead of once per candidate. The
  # expression is the one `.candidate_from_cache()` runs when it is not
  # given the vector.
  n_state <- nrow(spec$state)
  state_background <- vapply(seq_len(n_state), function(state_index) {
    sum(spec$weighted_background[!spec$state[state_index, ]])
  }, numeric(1))
  # Reduction runs block by block: each block builds only its own index
  # vectors and discards them once the batch reduction finishes. Candidate
  # order is preserved jointly by the segment order of `segments` and the order
  # within each segment, and `scores` are still stored by grid row number.
  # `n_examined` is still the number of grid rows, not any deduplicated count.
  n_marker <- dim(cache$contribution)[[1L]]
  segments <- .cand_batch_plan(nrow(grid$table), n_marker, n_state)
  scores <- numeric(nrow(grid$table))
  for (segment in segments) {
    parent_indices <- lapply(segment, function(index) {
      sire_codes[[index]] + 4L * (dam_codes[[index]] - 1L)
    })
    reduced <- .cand_reduce_batch(
      contribution = cache$contribution,
      effective = cache$effective,
      parents = parent_indices,
      n_state = n_state
    )
    for (position in seq_along(segment)) {
      index <- segment[[position]]
      scores[[index]] <- .candidate_from_cache(
        cache = cache,
        spec = spec,
        sire_geno = grid$sire_genotypes[[index]],
        dam_geno = grid$dam_genotypes[[index]],
        state_background = state_background,
        parent_index = parent_indices[[position]],
        reduced = if (is.null(reduced)) {
          NULL
        } else {
          list(
            loglik = reduced$loglik[position, , drop = TRUE],
            effective = reduced$effective[position, , drop = TRUE]
          )
        }
      )$loglik
    }
  }
  ranked <- scores
  ranked[is.na(ranked)] <- -Inf
  ordering <- order(-ranked, grid$table$pair_key)
  best <- ordering[[1L]]
  best_vs_second <- unname(scores[[best]] - scores[[ordering[[2L]]]])
  n_examined <- nrow(grid$table)
  penalty <- log(n_examined)
  .zero_p_pair_row(
    family_id = family_id,
    status = "PROVISIONAL_PARENT_PAIR",
    sire_id = grid$table$sire_id[[best]],
    dam_id = grid$table$dam_id[[best]],
    best_vs_second_log_bf = best_vs_second,
    multiplicity_penalty_log_bf = penalty,
    corrected_log_bf = best_vs_second - penalty,
    conflict_rate = .zero_p_conflict_rate(
      genotype = genotype,
      child_ids = child_ids,
      sire_geno = grid$sire_genotypes[[best]],
      dam_geno = grid$dam_genotypes[[best]]
    ),
    n_examined = n_examined,
    candidate_truncated = grid$truncated
  )
}

.zero_p_candidate_grid <- function(sire_pool, dam_pool, max_parent_pairs) {
  typed <- .typed_pair_grid(names(sire_pool), names(dam_pool))
  truncated <- nrow(typed) > max_parent_pairs
  if (truncated) {
    typed <- typed[seq_len(max_parent_pairs), , drop = FALSE]
  }
  grid <- rbind(
    typed,
    data.frame(
      sire_id = names(sire_pool),
      dam_id = rep(NA_character_, length(sire_pool)),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sire_id = rep(NA_character_, length(dam_pool)),
      dam_id = names(dam_pool),
      stringsAsFactors = FALSE
    ),
    data.frame(
      sire_id = NA_character_,
      dam_id = NA_character_,
      stringsAsFactors = FALSE
    )
  )
  grid$pair_key <- .parent_pair_keys(grid$sire_id, grid$dam_id)
  sire_genotypes <- lapply(grid$sire_id, function(parent_id) {
    if (.has_id(parent_id)) sire_pool[[parent_id]] else NULL
  })
  dam_genotypes <- lapply(grid$dam_id, function(parent_id) {
    if (.has_id(parent_id)) dam_pool[[parent_id]] else NULL
  })
  list(
    table = grid,
    sire_genotypes = sire_genotypes,
    dam_genotypes = dam_genotypes,
    truncated = truncated
  )
}

.zero_p_conflict_rate <- function(genotype, child_ids, sire_geno, dam_geno) {
  rates <- vapply(child_ids, function(child_id) {
    .zero_p_child_conflict(genotype[child_id, ], sire_geno, dam_geno)
  }, numeric(1))
  if (all(is.na(rates))) NA_real_ else mean(rates, na.rm = TRUE)
}

.zero_p_child_conflict <- function(child_geno, sire_geno, dam_geno) {
  has_sire <- !is.null(sire_geno)
  has_dam <- !is.null(dam_geno)
  if (!has_sire && !has_dam) {
    return(NA_real_)
  }
  if (has_sire && has_dam) {
    valid <- !is.na(child_geno) & !is.na(sire_geno) & !is.na(dam_geno)
    if (!any(valid)) {
      return(NA_real_)
    }
    allowed <- .compute_allowed_genotypes(sire_geno, dam_geno)
    compatible <- .is_compatible(
      child_geno[valid],
      allowed[valid, , drop = FALSE]
    )
    return(mean(!compatible))
  }
  parent_geno <- if (has_sire) sire_geno else dam_geno
  valid <- !is.na(child_geno) & !is.na(parent_geno)
  if (!any(valid)) {
    return(NA_real_)
  }
  conflict <- (parent_geno[valid] == 0 & child_geno[valid] == 2) |
    (parent_geno[valid] == 2 & child_geno[valid] == 0)
  mean(conflict)
}

.empty_0p_pairs <- function() {
  data.frame(
    family_id = character(0),
    status = character(0),
    sire_id = character(0),
    dam_id = character(0),
    best_vs_second_log_bf = numeric(0),
    multiplicity_penalty_log_bf = numeric(0),
    corrected_log_bf = numeric(0),
    conflict_rate = numeric(0),
    n_examined = integer(0),
    candidate_truncated = logical(0),
    stringsAsFactors = FALSE
  )
}

.zero_p_pair_row <- function(family_id, status,
                              sire_id = NA_character_,
                              dam_id = NA_character_,
                              best_vs_second_log_bf = NA_real_,
                              multiplicity_penalty_log_bf = NA_real_,
                              corrected_log_bf = NA_real_,
                              conflict_rate = NA_real_,
                              n_examined = 0L,
                              candidate_truncated = FALSE) {
  data.frame(
    family_id = family_id,
    status = status,
    sire_id = sire_id,
    dam_id = dam_id,
    best_vs_second_log_bf = best_vs_second_log_bf,
    multiplicity_penalty_log_bf = multiplicity_penalty_log_bf,
    corrected_log_bf = corrected_log_bf,
    conflict_rate = conflict_rate,
    n_examined = as.integer(n_examined),
    candidate_truncated = candidate_truncated,
    stringsAsFactors = FALSE
  )
}
