# ============================================================================
# registered_cross_discovery.R — Registered-parent cross candidates and the
# formal cross-node competition inside `sibswift_assign()`
# ============================================================================

.reg_parent_records <- function(
  parent_entries, parent_check = NULL, policy = "annotate") {
  checkmate::assert_choice(
    policy,
    c("exclude_flagged", "supported_only", "annotate")
  )
  records <- do.call(rbind, lapply(names(parent_entries), function(family_id) {
    parent <- parent_entries[[family_id]]
    source_status <- if (is.null(parent_check)) {
      "NOT_CHECKED"
    } else {
      parent_check$status[match(family_id, parent_check$family_id)]
    }
    if (length(source_status) == 0L || is.na(source_status)) {
      source_status <- "NOT_CHECKED"
    }
    fields <- lapply(c("sire", "dam"), function(role) {
      parent_id <- parent[[paste0(role, "_id")]]
      parent_geno <- parent[[paste0(role, "_geno")]]
      if (!.has_id(parent_id) || !.has_genetic_evidence(parent_geno)) { # nolint: object_usage_linter.
        return(NULL)
      }
      data.frame(
        parent_id = as.character(parent_id),
        role = role,
        source_family_id = family_id,
        source_status = source_status,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, fields)
  }))
  if (is.null(records)) {
    empty <- .empty_parent_records()
    return(list(records = empty, excluded = empty))
  }
  key <- paste(records$role, records$parent_id, sep = "\r")
  grouped <- split(seq_len(nrow(records)), key)
  records <- do.call(rbind, lapply(grouped, function(index) {
    status <- sort(unique(records$source_status[index]))
    flagged <- any(status %in% .flagged_parent_statuses())
    reference_class <- if (flagged) {
      "FLAGGED"
    } else if (any(status == "SUPPORTED")) {
      "SUPPORTED"
    } else if (all(status == "NOT_CHECKED")) {
      "NOT_CHECKED"
    } else {
      "UNVERIFIED"
    }
    data.frame(
      parent_id = records$parent_id[index[[1L]]],
      role = records$role[index[[1L]]],
      source_family_ids = paste(
        sort(unique(records$source_family_id[index])),
        collapse = ";"
      ),
      source_statuses = paste(status, collapse = ";"),
      reference_class = reference_class,
      stringsAsFactors = FALSE
    )
  }))
  rownames(records) <- NULL
  keep <- switch(
    policy,
    exclude_flagged = records$reference_class != "FLAGGED",
    supported_only = records$reference_class == "SUPPORTED",
    annotate = rep(TRUE, nrow(records))
  )
  excluded <- records[!keep, , drop = FALSE]
  records <- records[keep, , drop = FALSE]
  records <- records[order(records$role, records$parent_id), , drop = FALSE]
  list(records = records, excluded = excluded)
}

.empty_parent_records <- function() {
  data.frame(
    parent_id = character(0),
    role = character(0),
    source_family_ids = character(0),
    source_statuses = character(0),
    reference_class = character(0),
    stringsAsFactors = FALSE
  )
}

.flagged_parent_statuses <- function() {
  c("POSSIBLE_ERROR", "RELATIONSHIP_CONFLICT", "AMBIGUOUS")
}

.empty_cross_candidates <- function() {
  data.frame(
    proposed_family_id = character(0),
    sire_id = character(0),
    dam_id = character(0),
    sire_source_family_ids = character(0),
    dam_source_family_ids = character(0),
    sire_source_statuses = character(0),
    dam_source_statuses = character(0),
    sire_reference_class = character(0),
    dam_reference_class = character(0),
    candidate_reference_class = character(0),
    stringsAsFactors = FALSE
  )
}

# Upper bound on the number of candidate columns the X scan can dispatch,
# computed at an entry before the reference check runs: the cross product of the sire and
# dam records the scan can draw from. Every candidate column is at least one
# block, so the scan's block axis never exceeds this product. An entry counts
# it in its `axis_bound` so an early, narrow stage cannot size the one
# persistent socket cluster too small for the scan that follows.
.cross_scan_axis <- function(candidate_parents, parent_entries) {
  # A `NULL` catalog is what turns the X scan off entirely
  # (`.assign_cross_setup()` returns `NULL`), so there is no axis to
  # bound. A zero-row catalog still runs the scan, which then pairs the
  # registered parents alone; those records have to be counted here.
  if (is.null(candidate_parents)) {
    return(0L)
  }
  role_ids <- function(role) {
    registered <- unique(unlist(lapply(parent_entries, function(parent) {
      id <- parent[[paste0(role, "_id")]]
      geno <- parent[[paste0(role, "_geno")]]
      if (!.has_id(id) || !.has_genetic_evidence(geno)) { # nolint: object_usage_linter.
        return(NULL)
      }
      as.character(id)
    }), use.names = FALSE))
    catalog <- as.character(candidate_parents$parent_id[
      tolower(as.character(candidate_parents$role)) == role
    ])
    candidate_geno <- attr(candidate_parents, "geno")
    catalog <- catalog[vapply(catalog, function(parent_id) {
      .has_genetic_evidence(candidate_geno[parent_id, , drop = TRUE]) # nolint: object_usage_linter.
    }, logical(1))]
    length(unique(c(registered, catalog)))
  }
  # The product is computed in double precision and capped: a large catalog
  # can multiply past the integer range, and an NA bound would read as
  # unbounded instead of "as wide as the request".
  bound <- as.numeric(role_ids("sire")) * as.numeric(role_ids("dam"))
  as.integer(min(bound, .Machine$integer.max))
}

.reg_cross_candidates <- function(sires, dams, parent_entries) {
  sires <- .complete_parent_fields(sires)
  dams <- .complete_parent_fields(dams)
  if (nrow(sires) == 0L || nrow(dams) == 0L) {
    return(.empty_cross_candidates())
  }
  sire_fields <- sires[, c(
    "parent_id", "source_family_ids", "source_statuses", "reference_class"
  ), drop = FALSE]
  names(sire_fields) <- c(
    "sire_id", "sire_source_family_ids", "sire_source_statuses",
    "sire_reference_class"
  )
  dam_fields <- dams[, c(
    "parent_id", "source_family_ids", "source_statuses", "reference_class"
  ), drop = FALSE]
  names(dam_fields) <- c(
    "dam_id", "dam_source_family_ids", "dam_source_statuses",
    "dam_reference_class"
  )
  candidates <- merge(sire_fields, dam_fields, by = NULL, sort = TRUE)
  candidates <- candidates[candidates$sire_id != candidates$dam_id, , drop = FALSE]
  registered_pairs <- vapply(parent_entries, function(parent) {
    if (!.has_id(parent$sire_id) || !.has_id(parent$dam_id)) {
      return(NA_character_)
    }
    .reg_parent_pair_key(parent$sire_id, parent$dam_id)
  }, character(1))
  candidate_pair <- .reg_parent_pair_key(
    candidates$sire_id,
    candidates$dam_id
  )
  candidates <- candidates[!candidate_pair %in% registered_pairs, , drop = FALSE]
  rownames(candidates) <- NULL
  candidates$proposed_family_id <- if (nrow(candidates) == 0L) {
    character()
  } else {
    paste0(
      "VIRTUAL:",
      .reg_parent_pair_key(
        candidates$sire_id,
        candidates$dam_id
      )
    )
  }
  candidates$candidate_reference_class <- .cross_candidate_class(
    candidates$sire_reference_class,
    candidates$dam_reference_class
  )
  candidates <- candidates[
    ,
    c(
      "proposed_family_id", "sire_id", "dam_id",
      "sire_source_family_ids", "dam_source_family_ids",
      "sire_source_statuses", "dam_source_statuses",
      "sire_reference_class", "dam_reference_class",
      "candidate_reference_class"
    ),
    drop = FALSE
  ]
  candidates
}

# A combination's reference class is the weaker of its two sides: one flagged
# parent taints the pair, and only two supported parents make it supported. The
# screened assembly builds the same column from the same rule.
.cross_candidate_class <- function(sire_class, dam_class) {
  ifelse(
    sire_class == "FLAGGED" | dam_class == "FLAGGED",
    "FLAGGED",
    ifelse(
      sire_class == "SUPPORTED" & dam_class == "SUPPORTED",
      "SUPPORTED",
      ifelse(
        sire_class == "NOT_CHECKED" & dam_class == "NOT_CHECKED",
        "NOT_CHECKED",
        "UNVERIFIED"
      )
    )
  )
}

.complete_parent_fields <- function(records) {
  defaults <- list(
    source_family_ids = NA_character_,
    source_statuses = "NOT_CHECKED",
    reference_class = "NOT_CHECKED"
  )
  for (field in names(defaults)) {
    if (!field %in% names(records)) {
      records[[field]] <- rep(defaults[[field]], nrow(records))
    }
  }
  records
}

# Escape "%" and the "x" sire-dam separator used in virtual family IDs.
.escape_virtual_parent_id <- function(parent_id) {
  parent_id <- gsub("%", "%25", parent_id, fixed = TRUE)
  gsub("x", "%78", parent_id, fixed = TRUE)
}

.reg_parent_pair_key <- function(sire_id, dam_id) {
  if (length(sire_id) == 0L || length(dam_id) == 0L) {
    return(character(0))
  }
  paste0(
    .escape_virtual_parent_id(sire_id),
    "x",
    .escape_virtual_parent_id(dam_id)
  )
}

# ---------------------------------------------------------------------------
# Candidate-column block budget (design 4.6.4.4)
# ---------------------------------------------------------------------------
# One block is the granularity at which the scoring kernel materialises its
# temporary arrays. `cross_block_bytes` is the target size of that block; it
# is taken from the argument when supplied and from
# `options(sibswift.cross_block_bytes = )` otherwise. `Inf` keeps the single
# whole-column call that the equivalence fixtures compare against.
#
# Budget per block (design 4.6.4.4, constants and backend terms from the
# PR #77 review):
#   104 * N_t * C_b  output matrices and the previous block still bound while
#                   the next kernel call allocates: two copies of loglik,
#                   log_bf, paternal/maternal half-sib and conflict rate
#                   (8 x 8 bytes) plus two copies of the three integer counts
#                   (6 x 4 bytes) = 104 bytes per test per candidate.
#   128 * M * C_b   coexisting arrays per candidate: kernel scratch
#                   (3 x 3 x 8 + 2 x 4 = 80), `cross_parents` genotype
#                   vectors (2 x 8), sire/dam double matrices built by the
#                   compiled wrapper (2 x 8), the two R logical evidence
#                   masks built by the family model (2 x 4), and the two
#                   logical SEXP matrices the compiled kernel returns, which
#                   are allocated on top of the two integer vectors above
#                   (2 x 4).
#   1024 * C_b      per-candidate R list and string overhead of
#                   `cross_parents`.
#   fixed           R-side baseline objects plus the per-marker background
#                   arrays (2 x 3 x 8 = 48 bytes per marker) plus the
#                   transients that scale with N_t x M:
#                   - compiled route: the `genotype[test_ids, ]` double copy
#                     (8 bytes per cell) and the kernel's one-byte `test_code`
#                     encoding = 9 bytes per test-marker;
#                   - pure R route: the same double copy plus the three
#                     per-individual vectors of `.score_tests()`
#                     (markers 4, genotype 8, background log-probability 8 =
#                     20 bytes per observed cell) = 28 bytes per test-marker,
#                     and a 128 MiB base for the family-block log tables and
#                     evidence masks built inside the R route.
#                   The bounded layout adds two copies of its resident state:
#                   `.cross_state_absorb()` builds the next state while
#                   the caller's binding still holds the previous one, so R's
#                   copy-on-write duplicates every component the block
#                   rewrites. A prior adds the posterior replay's resident
#                   vectors and per-column working set.
#   safety          the remaining 25% is held back as margin.
# The largest whole number of columns whose worst case fits is used. A
# budget that cannot hold a single column is an error rather than an
# implicit one-column overflow (design 4.6.4.4).
#
# This number bounds one block's working set, not the whole call: the full
# `N_t x C` output matrices and the original inputs stay resident from the
# first allocation to the return and are accounted for by the process peak,
# not by this budget.
.cross_budget_default <- function() {
  512 * 1024^2
}

.cross_block_safety <- function() {
  0.25
}

.cross_block_fixed_bytes <- function(n_test, n_marker,
                                          backend = c("cpp", "R"),
                                          state_bytes = 0) {
  backend <- match.arg(backend)
  base <- if (backend == "cpp") 16 * 1024^2 else 128 * 1024^2
  per_test_marker <- if (backend == "cpp") 9 else 28
  # `state_bytes` carries the bounded layout's per-test summary state into the
  # same subtraction, so a block is sized against the memory that is actually
  # live while it runs (design §4.6.4.4).
  base + 48 * n_marker + per_test_marker * n_test * n_marker + state_bytes
}

.cross_block_column_bytes <- function(n_test, n_marker) {
  104 * n_test + 128 * n_marker + 1024
}

# Design §4.6.4.4: the bounded layout keeps one block's outputs (52 bytes per
# test per column: five doubles plus three integers) and the kernel's
# co-resident per-candidate arrays (120 bytes per marker per column: kernel 80,
# `cross_parents` genotype vectors 16, sire/dam double matrices 16 and two R
# logical evidence masks 8). The full-matrix layout doubles the output term
# because it also holds the N_t x C result; the bounded layout holds none.
# State updates run while the block outputs are live: `.cross_top_two()`
# copies the block matrix once (`filled`) and again (`rest`) when it has two
# or more columns, and `.cross_state_extreme()` copies it once more for
# the PHS and MHS maxima. At most two of those copies coexist (inside one
# `.cross_top_two()` call), and each is a full N_t x block double
# matrix, so 16 bytes per test per column is held back for that pair.
.bounded_column_bytes <- function(n_test, n_marker) {
  68 * n_test + 120 * n_marker + 1024
}

# The posterior replay (design §4.6.4.4) runs a second pass over the same
# columns, and its live objects coexist with a block's scored matrices. Four
# `N_test` vectors stay resident for the whole pass (the running total, the
# compensation term, the row maximum and the unknown column), and each column
# is read through a working set of fourteen `N_test` vectors inside
# `.ordered_weight_add()`: the column slice, the prior-offset copy, the
# weight, the next total, two absolute values and their indicator vector, four
# branch numerators, the `ifelse()` result and the two compensation adds. The
# first pass freezes one plan for both passes, so these terms enter the same
# subtraction as the state; sizing the second pass without them would buy
# wider blocks than the memory holds.
.posterior_fixed_bytes <- function(n_test) {
  32 * as.integer(n_test)
}

.posterior_column_bytes <- function(n_test) {
  112 * as.integer(n_test)
}

.cross_block_budget <- function(cross_block_bytes = NULL) {
  value <- if (is.null(cross_block_bytes)) {
    getOption(.pkg_opt("cross_block_bytes"), .cross_budget_default())
  } else {
    cross_block_bytes
  }
  if (!is.numeric(value) || length(value) != 1L || is.na(value) || value <= 0) {
    cli::cli_abort(c(
      paste0("{.code options(", .pkg_opt("cross_block_bytes"), " = )} must be one positive number."),
      "x" = "It is {.val {(.parallel_show(value))}}."
    ))
  }
  as.numeric(value)
}

.cross_block_columns <- function(n_candidates, n_test, n_marker,
                                      cross_block_bytes = NULL,
                                      backend = c("cpp", "R"),
                                      layout = c("full", "bounded"),
                                      state_bytes = 0,
                                      posterior = FALSE) {
  backend <- match.arg(backend)
  layout <- match.arg(layout)
  budget <- .cross_block_budget(cross_block_bytes)
  if (!is.finite(budget)) {
    return(list(
      block_bytes = budget,
      block_columns = as.integer(n_candidates)
    ))
  }
  if (layout == "bounded") {
    # `.cross_state_absorb()` builds the next state while the caller's
    # binding still holds the previous one. The returned list shares the
    # components the absorbed block does not rewrite, but every component it
    # does rewrite is copied by R's copy-on-write while the old one is still
    # reachable. The two states are therefore live together for the duration
    # of the call, so the plan holds back two copies of the resident state.
    state_bytes <- 2 * state_bytes
  }
  if (isTRUE(posterior)) {
    state_bytes <- state_bytes + .posterior_fixed_bytes(n_test)
  }
  fixed <- .cross_block_fixed_bytes(
    n_test,
    n_marker,
    backend,
    state_bytes = state_bytes
  )
  available <- (budget - fixed) * (1 - .cross_block_safety())
  per_column <- if (layout == "bounded") {
    .bounded_column_bytes(n_test, n_marker) +
      if (isTRUE(posterior)) .posterior_column_bytes(n_test) else 0
  } else {
    .cross_block_column_bytes(n_test, n_marker)
  }
  columns <- floor(available / per_column)
  if (columns < 1) {
    sizes <- paste0(
      "Budget ", format(budget, scientific = FALSE), " bytes; fixed ",
      format(fixed, scientific = FALSE), " bytes for the ", backend,
      " route; ", format(per_column, scientific = FALSE),
      " bytes per column."
    )
    cli::cli_abort(c(
      "The candidate block budget cannot hold one candidate column.",
      "x" = sizes,
      "i" = paste0(
        "Raise options(", .pkg_opt("cross_block_bytes"),
        " = ) or reduce the number of ",
        "markers or tests; a block is never widened past the budget."
      )
    ))
  }
  list(
    block_bytes = budget,
    block_columns = as.integer(min(columns, n_candidates))
  )
}

# Block boundaries are contiguous slices of the existing candidate order;
# candidates are never reordered. The table is the run record: block number,
# the first and last candidate-table column, the block width, the family IDs
# at both ends, and the column-order rule that applies inside every block.
.cross_block_table <- function(candidate_ids, block_columns) {
  n_candidates <- length(candidate_ids)
  if (n_candidates == 0L) {
    return(data.frame(
      block = integer(0),
      first_column = integer(0),
      last_column = integer(0),
      n_columns = integer(0),
      first_family_id = character(0),
      last_family_id = character(0),
      column_order = character(0),
      stringsAsFactors = FALSE
    ))
  }
  first <- seq.int(1L, n_candidates, by = block_columns)
  last <- pmin(first + block_columns - 1L, n_candidates)
  data.frame(
    block = seq_along(first),
    first_column = first,
    last_column = last,
    n_columns = last - first + 1L,
    first_family_id = candidate_ids[first],
    last_family_id = candidate_ids[last],
    column_order = rep.int("candidate_order", length(first)),
    stringsAsFactors = FALSE
  )
}

# A frozen plan is the first pass's record of where every block boundary sits.
# The second pass reuses it verbatim, so a plan that no longer covers the
# candidate order exactly once (a dropped, duplicated, reordered or relabelled
# row) would either read a column twice or leave one unread. Validate the
# table against the current candidate order before the block loop reads it.
.assert_cross_block_plan <- function(blocks, family_ids) {
  required <- c(
    "block", "first_column", "last_column", "n_columns",
    "first_family_id", "last_family_id", "column_order"
  )
  n_candidates <- length(family_ids)
  detail <- if (!is.data.frame(blocks)) {
    "The frozen block plan is not a data frame."
  } else if (!all(required %in% names(blocks))) {
    paste0(
      "The frozen block plan lacks: ",
      paste(setdiff(required, names(blocks)), collapse = ", "),
      "."
    )
  } else if (n_candidates == 0L) {
    if (nrow(blocks) == 0L) NULL else "The plan has blocks but there are no candidates."
  } else if (nrow(blocks) == 0L) {
    "The plan has no blocks."
  } else if (!identical(blocks$block, seq_len(nrow(blocks)))) {
    "The block numbers are not the sequence 1..n."
  } else if (blocks$first_column[[1L]] != 1L ||
             blocks$last_column[[nrow(blocks)]] != n_candidates) {
    "The plan does not start at column 1 or end at the last candidate."
  } else if (nrow(blocks) > 1L &&
             any(blocks$first_column[-1L] != blocks$last_column[-nrow(blocks)] + 1L)) {
    "The block boundaries are not contiguous."
  } else if (any(blocks$n_columns != blocks$last_column - blocks$first_column + 1L)) {
    "A block width does not match its first and last column."
  } else if (!identical(blocks$first_family_id, family_ids[blocks$first_column]) ||
             !identical(blocks$last_family_id, family_ids[blocks$last_column])) {
    "The block family IDs do not match the candidate order."
  } else if (!all(blocks$column_order == "candidate_order")) {
    "The plan uses a column order other than the frozen candidate order."
  } else {
    NULL
  }
  if (!is.null(detail)) {
    cli::cli_abort(c(
      "The frozen candidate block plan does not cover the candidate order.",
      "x" = detail,
      "i" = "Refusing to reuse a plan that could drop or duplicate a column."
    ))
  }
  invisible(TRUE)
}

.cross_parents <- function(candidates, genotype) {
  cross_parents <- lapply(seq_len(nrow(candidates)), function(index) {
    sire_id <- candidates$sire_id[[index]]
    dam_id <- candidates$dam_id[[index]]
    list(
      family_id = candidates$proposed_family_id[[index]],
      sire_id = sire_id,
      dam_id = dam_id,
      sire_geno = genotype[sire_id, ],
      dam_geno = genotype[dam_id, ]
    )
  })
  names(cross_parents) <- candidates$proposed_family_id
  class(cross_parents) <- "sibswift_parents"
  cross_parents
}

# A block that returns the wrong shape, the wrong type or the wrong axis
# would leave a hole in the assembled matrices or silently relabel a value,
# so it stops the whole call before any value is copied. Every matrix is
# checked against the requested test axis, the candidate block axis and the
# frozen type of that output; no matrix stands in for another's axis. This is
# the "no partial result" rule of design 4.6.4.2.
.assert_cross_block <- function(block, test_ids, family_ids,
                                     scored, conflict,
                                     conflict_effective) {
  matrices <- list(
    loglik = scored$loglik,
    log_bf = scored$log_bf,
    effective = scored$effective,
    relationship_effective = scored$relationship_effective,
    paternal_half_sib_loglik = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik = scored$maternal_half_sib_loglik,
    conflict = conflict,
    conflict_effective = conflict_effective
  )
  expected_type <- c(
    loglik = "double",
    log_bf = "double",
    effective = "integer",
    relationship_effective = "integer",
    paternal_half_sib_loglik = "double",
    maternal_half_sib_loglik = "double",
    conflict = "double",
    conflict_effective = "integer"
  )
  # A rescan that only needs the scores may skip the conflict kernel; the two
  # conflict matrices are then absent by construction, not misaligned.
  if (is.null(conflict)) {
    matrices <- matrices[c(
      "loglik",
      "log_bf",
      "effective",
      "relationship_effective",
      "paternal_half_sib_loglik",
      "maternal_half_sib_loglik"
    )]
  }
  expected_rows <- length(test_ids)
  expected_columns <- length(family_ids)
  for (name in names(matrices)) {
    value <- matrices[[name]]
    detail <- if (!is.matrix(value)) {
      paste0("`", name, "` is ", paste(class(value), collapse = "/"),
             ", not a matrix.")
    } else if (!identical(typeof(value), expected_type[[name]])) {
      paste0("`", name, "` has type `", typeof(value), "`; expected `",
             expected_type[[name]], "`.")
    } else if (!identical(dim(value), c(expected_rows, expected_columns))) {
      paste0("`", name, "` is ", nrow(value), " x ", ncol(value),
             "; expected ", expected_rows, " x ", expected_columns, ".")
    } else if (!identical(rownames(value), test_ids)) {
      paste0("`", name, "` row names do not match the requested test IDs.")
    } else if (!identical(colnames(value), family_ids)) {
      paste0("`", name, "` column names do not match the candidate block.")
    } else {
      NULL
    }
    if (!is.null(detail)) {
      cli::cli_abort(c(
        "Candidate block {block} did not return the expected matrix layout.",
        "x" = detail,
        "i" = "Refusing to return a partial or misaligned result."
      ))
    }
  }
  invisible(TRUE)
}

# The inputs one worker needs to score any block of the scan (design 4.6.4.5):
# the test rows, the marker axis (it rides with the matrix's column names) and
# the scoring parameters. Every block's own candidate rows and its candidate
# parents' genotype rows travel with that block's task instead; the full
# candidate table, the full candidate-parent catalog and the genotype rows of
# reference siblings and registered parents -- which no cross-block kernel
# reads -- are not sent. The forked and the socket backends are handed the same
# objects, so the two cannot disagree on an input.
.cross_worker_context <- function(genotype, test_ids,
                                       error_rate, population_af,
                                       backend_used, skip_conflict) {
  list(
    genotype = genotype[as.character(test_ids), , drop = FALSE],
    test_ids = as.character(test_ids),
    error_rate = error_rate,
    population_af = population_af,
    backend_used = backend_used,
    skip_conflict = isTRUE(skip_conflict)
  )
}

# One block's task. Only the columns `.cross_parents()` reads are carried,
# so a task cannot stand in for the full candidate table; and only the parent
# rows this block's candidate columns name travel with it, so a worker never
# holds the genotype rows of parents that belong to other blocks.
.cross_block_task <- function(block, index, family_ids, candidates,
                                   genotype) {
  parent_ids <- as.character(unique(c(
    candidates$sire_id[index],
    candidates$dam_id[index]
  )))
  parent_ids <- parent_ids[!is.na(parent_ids)]
  list(
    block = block,
    index = index,
    family_ids = family_ids,
    candidates = data.frame(
      proposed_family_id = family_ids,
      sire_id = candidates$sire_id[index],
      dam_id = candidates$dam_id[index],
      stringsAsFactors = FALSE
    ),
    parent_genotype = genotype[parent_ids, , drop = FALSE]
  )
}

# One block, scored in a worker. It returns a plain record -- no messages are
# built here (design 4.6.4.5): warnings and errors are carried by the dispatch
# envelope, and the master raises them with their block identity.
.cross_block_piece <- function(task, context) {
  cross_parents <- .cross_parents(
    task$candidates,
    task$parent_genotype
  )
  # The kernels read the test rows by ID and the candidate parents from the
  # `parents` object, but the R route cross-checks a supplied parent genotype
  # against the same ID in the matrix it is given. Handing both routes one
  # matrix -- test rows shared in the context, this block's parent rows from
  # the task -- keeps them on the same input without keeping any other block's
  # parents in the worker.
  extra <- setdiff(rownames(task$parent_genotype), rownames(context$genotype))
  block_genotype <- if (length(extra) == 0L) {
    context$genotype
  } else {
    rbind(context$genotype, task$parent_genotype[extra, , drop = FALSE])
  }
  scored <- if (identical(context$backend_used, "cpp")) {
    .cross_scores_cpp(
      genotype = block_genotype,
      parents = cross_parents,
      test_ids = context$test_ids,
      error_rate = context$error_rate,
      population_af = context$population_af
    )
  } else {
    .cross_scores_r(
      genotype = block_genotype,
      parents = cross_parents,
      test_ids = context$test_ids,
      error_rate = context$error_rate,
      population_af = context$population_af
    )
  }
  conflict_block <- NULL
  conflict_effective_block <- NULL
  if (!isTRUE(context$skip_conflict)) {
    conflict_block <- .conflict_prepared(
      genotype = block_genotype,
      parents = cross_parents,
      test_ids = context$test_ids,
      backend = context$backend_used
    )
    conflict_effective_block <- attr(
      conflict_block,
      "effective_marker_count"
    )
    if (is.null(conflict_effective_block)) {
      conflict_effective_block <- scored$effective
    }
  }
  list(
    block = task$block,
    index = task$index,
    family_ids = task$family_ids,
    scored = scored,
    conflict = conflict_block,
    conflict_effective = conflict_effective_block
  )
}

# Built once per block-loop call and reused across every batch, so the socket
# transport recognises the same closure and exports its context once (see
# `.psock_export_context()`).
#
# The context is forced, and the closure is built in a fresh environment that
# holds that value and nothing else, with the package namespace as its parent.
# A closure written directly in this frame would keep `context` as a promise:
# serialising the closure then serialises the promise's environment, which is
# this factory's caller -- the whole block-loop frame, with the full candidate
# table and the genotype matrix in it. The socket transport sends the function
# object itself, so that frame would travel to every worker. The fresh
# environment is the one thing the transport sees; the namespace is serialised
# by name, and the two inputs a block actually needs stay reachable.
.cross_piece_fun <- function(context) {
  context <- force(context)
  env <- new.env(parent = .pkg_ns())
  env$context <- context
  eval(
    quote(function(task) {
      # The dispatch envelope carries warnings and errors to the master, but it
      # only knows a task's position within one batch, and that position starts
      # over at 1 with every batch: the warning from block 3, the first task of
      # the second batch, would arrive tagged task 1 and point at block 1. The
      # task itself still knows its block number, so the block identity is put
      # on the condition here and travels with it through the envelope.
      warnings <- list()
      capture_warning <- function(w) {
        w <- .cross_tag_condition(w, task)
        warnings[[length(warnings) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
      value <- tryCatch(
        withCallingHandlers(
          .cross_block_piece(task, context),
          warning = capture_warning
        ),
        error = function(e) {
          e <- .cross_tag_condition(e, task)
          # Re-signal the tagged condition: the envelope records it as this
          # task's failure, and the master reads the block tag when it reports
          # which block failed. The message and class are carried unchanged.
          stop(e)
        }
      )
      # Re-signal in the worker, after the block has returned: the envelope
      # captures warnings there and keeps the block tag beside its own
      # batch-local task position.
      for (w in warnings) {
        warning(w)
      }
      value
    }),
    envir = env
  )
}

# Puts the block number and the candidate-column range a condition came from
# onto the condition and returns it. A condition is a list, so the attribute is
# set on this function's own copy: the caller has to keep the returned object.
# A batch-local task position cannot name a block across batches, so the
# identity is carried by the condition itself.
.cross_tag_condition <- function(condition, task) {
  attr(condition, "sibswift_block") <- as.integer(task$block)
  index <- task$index
  if (length(index) > 0L) {
    attr(condition, "sibswift_block_first_column") <- as.integer(index[[1L]])
    attr(condition, "sibswift_block_last_column") <- as.integer(index[[length(index)]])
  }
  condition
}

# A block's own record has to agree with the task it was given before its
# matrices are placed. This is the second lock behind the positional merge: a
# dispatch that misplaced a result would otherwise put another block's values
# into the state under this block's name.
.assert_cross_piece <- function(piece, block, index, family_ids) {
  detail <- if (!is.list(piece)) {
    "The worker did not return a record."
  } else if (!identical(piece$block, as.integer(block))) {
    "The record's block number is not the task's."
  } else if (!identical(piece$index, index)) {
    "The record's candidate columns are not the task's."
  } else if (!identical(piece$family_ids, family_ids)) {
    "The record's family IDs are not the task's."
  } else {
    NULL
  }
  if (!is.null(detail)) {
    cli::cli_abort(c(
      "Candidate block {block} came back with the wrong identity.",
      "x" = detail,
      "i" = "Refusing to place a block whose own record is not its task."
    ))
  }
  invisible(TRUE)
}

# One block loop shared by the full-matrix layout (b1) and the bounded layout
# (b2). The layout only changes the budget arithmetic and what the caller does
# with each block; the kernel call, the block order and the no-partial-result
# checks are the same code. `callback` receives the block's scored matrices and
# must not retain them (the next iteration reuses those arrays).
#
# `n_cores > 1` hands blocks to worker processes in batches of at most
# `n_cores`; each batch is collected, consumed in block order and released
# before the next one is dispatched, so the master holds at most one block per
# lane at a time (design 4.6.4.5). The block boundaries come from
# `cross_block_bytes` alone and do not move with `n_cores`.
.run_cross_blocks <- function(genotype, candidates, test_ids, error_rate,
                                   population_af, backend,
                                   cross_block_bytes = NULL,
                                   layout = c("full", "bounded"),
                                   state_bytes = 0,
                                   posterior = FALSE,
                                   blocks = NULL,
                                   skip_conflict = FALSE,
                                   callback = NULL,
                                   n_cores = 1L,
                                   genotype_checked = FALSE) {
  backend <- match.arg(backend, c("auto", "R", "cpp"))
  layout <- match.arg(layout)
  # The request is checked before any input is read: inside a worker a second
  # round of processes is refused even when the scan would turn out to have a
  # single block, so the rule is the same on every input (design 4.6.4.5).
  .parallel_guard(n_cores, ".run_cross_blocks()")
  .native_fp_admit(backend, "registered-cross scoring")
  # Validate once, here, for the whole block loop. Every matrix a block scores
  # is either this object or this object with rows copied from it (the block
  # piece's parent rows, the serial loop's parent rows), so each value a block
  # reads has passed this scan in the same call. The block loop therefore calls
  # the prepared Mendelian entry instead of re-validating the same matrix for
  # every block. Callers that hand the runner an unvalidated matrix still get
  # the full check; only the repetition moved.
  #
  # `genotype_checked = TRUE` is for a caller that has already run this same
  # check on this same matrix earlier in its own call, and has not modified it
  # since. There is exactly one such caller: `.x_score_tasks()` validates
  # at its entry and then calls the runner once per test individual, so the
  # scan would otherwise repeat on every test. Any other value -- including a
  # caller that simply forgets -- keeps the check here, which is why the
  # default is FALSE.
  if (!isTRUE(genotype_checked)) {
    .validate_genotype_matrix(genotype)
  }
  family_ids <- as.character(candidates$proposed_family_id)
  n_candidates <- nrow(candidates)
  compiled_available <- .native_kernel_available(
    "family_predictive_scores_cpp", backend, "registered-cross scoring"
  )
  if (backend == "cpp" && !compiled_available) {
    cli::cli_abort(
      "The compiled registered-cross backend is not available in this installation."
    )
  }
  use_cpp <- backend == "cpp" || (backend == "auto" && compiled_available)
  backend_used <- if (use_cpp) {
    "cpp"
  } else {
    "R"
  }
  block_table <- if (is.null(blocks)) {
    block_plan <- .cross_block_columns(
      n_candidates = n_candidates,
      n_test = length(test_ids),
      n_marker = ncol(genotype),
      cross_block_bytes = cross_block_bytes,
      backend = backend_used,
      layout = layout,
      state_bytes = state_bytes,
      posterior = posterior
    )
    .cross_block_table(family_ids, block_plan$block_columns)
  } else {
    # A frozen plan already carries the first pass's budget arithmetic; the
    # second pass must not plan again, or it would size its blocks against a
    # live set that no longer matches the one the first pass measured.
    .assert_cross_block_plan(blocks, family_ids)
    blocks
  }
  filled <- logical(n_candidates)
  n_blocks <- nrow(block_table)
  # The one place a block's values are placed: validate its axes and types,
  # run the callback in the master, mark its columns filled. The serial loop
  # and the dispatcher both come through here, so the two routes cannot drift
  # apart in what they accept or in the order the caller sees.
  consume_block <- function(block, index, family_ids, scored, conflict,
                            conflict_effective) {
    if (any(filled[index])) {
      cli::cli_abort(
        "Candidate block columns were filled twice; refusing to return a mixed result."
      )
    }
    .assert_cross_block(
      block = block,
      test_ids = test_ids,
      family_ids = family_ids,
      scored = scored,
      conflict = conflict,
      conflict_effective = conflict_effective
    )
    if (!is.null(callback)) {
      callback(
        block = block,
        index = index,
        family_ids = family_ids,
        scored = scored,
        conflict = conflict,
        conflict_effective = conflict_effective
      )
    }
    filled[index] <<- TRUE
    invisible(NULL)
  }
  lanes <- min(as.integer(n_cores), n_blocks)
  if (lanes <= 1L) {
    for (block in seq_len(n_blocks)) {
      index <- block_table$first_column[[block]]:block_table$last_column[[block]]
      cross_parents <- .cross_parents(
        candidates[index, , drop = FALSE],
        genotype
      )
      scored <- if (backend_used == "cpp") {
        .cross_scores_cpp(
          genotype = genotype,
          parents = cross_parents,
          test_ids = test_ids,
          error_rate = error_rate,
          population_af = population_af
        )
      } else {
        .cross_scores_r(
          genotype = genotype,
          parents = cross_parents,
          test_ids = test_ids,
          error_rate = error_rate,
          population_af = population_af
        )
      }
      conflict_block <- NULL
      conflict_effective_block <- NULL
      if (!isTRUE(skip_conflict)) {
        conflict_block <- .conflict_prepared(
          genotype = genotype,
          parents = cross_parents,
          test_ids = test_ids,
          backend = backend_used
        )
        conflict_effective_block <- attr(
          conflict_block,
          "effective_marker_count"
        )
        if (is.null(conflict_effective_block)) {
          conflict_effective_block <- scored$effective
        }
      }
      consume_block(
        block = block,
        index = index,
        family_ids = family_ids[index],
        scored = scored,
        conflict = conflict_block,
        conflict_effective = conflict_effective_block
      )
      # Drop the block's returned objects before the next iteration allocates
      # its own. The budget still reserves room for one previous block (see
      # `.cross_block_column_bytes()`), so this only lowers the realised
      # peak; it never changes a value.
      scored <- NULL
      conflict_block <- NULL
      conflict_effective_block <- NULL
      cross_parents <- NULL
    }
  } else {
    # Bounded collection: at most `lanes` blocks are in flight, they come back
    # in block order, and each is consumed and released before the next batch
    # is dispatched. Nothing accumulates across batches in the master, and the
    # callback still sees blocks in ascending block order -- the order the
    # posterior reduction and the top-two merge depend on.
    context <- .cross_worker_context(
      genotype = genotype,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend_used = backend_used,
      skip_conflict = skip_conflict
    )
    piece <- .cross_piece_fun(context)
    first <- 1L
    while (first <= n_blocks) {
      last <- min(first + lanes - 1L, n_blocks)
      batch <- first:last
      tasks <- lapply(batch, function(block) {
        index <- block_table$first_column[[block]]:
          block_table$last_column[[block]]
        .cross_block_task(
          block = block,
          index = index,
          family_ids = family_ids[index],
          candidates = candidates,
          genotype = genotype
        )
      })
      pieces <- .parallel_map(tasks, piece, lanes)
      for (position in seq_along(batch)) {
        block <- batch[[position]]
        index <- tasks[[position]]$index
        result <- pieces[[position]]
        .assert_cross_piece(
          result,
          block = block,
          index = index,
          family_ids = family_ids[index]
        )
        consume_block(
          block = block,
          index = index,
          family_ids = family_ids[index],
          scored = result$scored,
          conflict = result$conflict,
          conflict_effective = result$conflict_effective
        )
      }
      # Release the batch before the next dispatch allocates its own. `result`
      # and `tasks` are named here as well as `pieces`: `result` still refers to
      # the last block consumed, and `tasks` to the whole batch's task records,
      # so clearing only `pieces` would leave the previous batch reachable while
      # the next dispatch builds its own.
      result <- NULL
      tasks <- NULL
      pieces <- NULL
      first <- last + 1L
    }
  }
  if (!all(filled)) {
    cli::cli_abort(
      "Candidate block columns were not all filled; refusing to return a partial result."
    )
  }
  list(
    backend_used = backend_used,
    blocks = block_table,
    cross_block_bytes = .cross_block_budget(cross_block_bytes)
  )
}

.score_registered_crosses <- function(genotype, candidates, test_ids,
                                           error_rate, population_af,
                                           backend = c("auto", "R", "cpp"),
                                           cross_block_bytes = NULL,
                                           n_cores = 1L) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "registered-cross scoring")
  family_ids <- as.character(candidates$proposed_family_id)
  n_candidates <- nrow(candidates)
  empty <- matrix(
    numeric(0),
    nrow = length(test_ids),
    ncol = 0L,
    dimnames = list(test_ids, character(0))
  )
  budget <- .cross_block_budget(cross_block_bytes)
  if (n_candidates == 0L) {
    # Nothing to allocate: the budget only has to be a valid value. Refusing
    # an empty call because the budget could not hold a column it never
    # needed would turn a harmless setting into an error.
    return(list(
      loglik = empty,
      log_bf = empty,
      effective = empty,
      relationship_effective = empty,
      paternal_half_sib_loglik = empty,
      maternal_half_sib_loglik = empty,
      conflict = empty,
      conflict_effective = empty,
      backend_used = if (backend == "cpp") "cpp" else "R",
      blocks = .cross_block_table(family_ids, 0L),
      cross_block_bytes = budget
    ))
  }
  # Each output matrix is allocated once at full width and filled a block at
  # a time. Sharing one template would copy the whole matrix on the first
  # block, so every matrix starts from its own allocation.
  loglik <- matrix(
    0,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  log_bf <- matrix(
    0,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  paternal_half_sib_loglik <- matrix(
    0,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  maternal_half_sib_loglik <- matrix(
    0,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  effective <- matrix(
    0L,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  relationship_effective <- matrix(
    0L,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  conflict <- matrix(
    0,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  conflict_effective <- matrix(
    0L,
    nrow = length(test_ids),
    ncol = n_candidates,
    dimnames = list(test_ids, family_ids)
  )
  scan <- .run_cross_blocks(
    genotype = genotype,
    candidates = candidates,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_block_bytes,
    layout = "full",
    n_cores = n_cores,
    callback = function(block, index, family_ids, scored, conflict, # nolint
                        conflict_effective) {
      loglik[, index] <<- scored$loglik
      log_bf[, index] <<- scored$log_bf
      paternal_half_sib_loglik[, index] <<- scored$paternal_half_sib_loglik
      maternal_half_sib_loglik[, index] <<- scored$maternal_half_sib_loglik
      effective[, index] <<- scored$effective
      relationship_effective[, index] <<- scored$relationship_effective
      conflict[, index] <<- conflict
      conflict_effective[, index] <<- conflict_effective
    }
  )
  attr(conflict, "effective_marker_count") <- conflict_effective
  list(
    loglik = loglik,
    log_bf = log_bf,
    effective = effective,
    relationship_effective = relationship_effective,
    paternal_half_sib_loglik = paternal_half_sib_loglik,
    maternal_half_sib_loglik = maternal_half_sib_loglik,
    conflict = conflict,
    conflict_effective = conflict_effective,
    backend_used = scan$backend_used,
    blocks = scan$blocks,
    cross_block_bytes = scan$cross_block_bytes
  )
}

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

# Absorb one block. The returned state replaces the previous one; only the
# state object is copied, never a full X matrix. Ranking uses the raw
# `log_bf` because `+ 0` does not change the order; the stored `slot_score`
# applies the X prior odds (exactly `+0`) on the retained entries, and the
# final `first` / `second` values apply it once at finish.
.cross_state_absorb <- function(state, index, block_ids, scored) {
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
      slot_score[row, keep],
      ranking_score[row, ] + state$score_offset
    )[position]
    candidate_log_bf <- c(slot_log_bf[row, keep], log_bf[row, ])[position]
    candidate_loglik <- c(slot_loglik[row, keep], loglik[row, ])[position]
    # A deferred first pass deliberately carries no block-wide conflict
    # matrix. Keep the selected slots' conflict fields missing until
    # `.cross_fill_slot_conflicts()` fills exactly the occupied
    # cells after the original top-k has been fixed. The score and effective
    # fields still come from this block.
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
    candidate_effective <-
      c(slot_effective[row, keep], effective[row, ])[position]
    candidate_rel_effective <-
      c(slot_relationship_effective[row, keep], relationship_effective[row, ])[
        position
      ]
    candidate_conflict_effective <-
      c(slot_conflict_effective[row, keep], block_conflict_effective)[position]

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
      slot_relationship_effective[row, filled] <-
        candidate_rel_effective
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
    conflict <- .conflict_prepared(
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
                                       score_offset = 0, n_cores = 1L) {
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
    skip_conflict = TRUE,
    n_cores = n_cores,
    callback = function(block, index, family_ids, scored, conflict, # nolint
                        conflict_effective) {
      x_scores <- scored$log_bf
      column_order <- .cross_posterior_order(ncol(x_scores))
      if (!identical(column_order, seq_len(ncol(x_scores)))) {
        cli::cli_abort(c(
          "The second posterior pass must read each block's columns once, in order.",
          "x" = "The supplied column order is not the block's 1..n sequence.",
          "i" = "Refusing to accumulate a column twice or leave one unread."
        ))
      }
      for (column in column_order) {
        add_column(
          x_scores[, column],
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

# `sibswift_unknown_likelihood_ratio()` over the bounded layout. The full call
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

.cross_scores_r <- function(genotype, parents, test_ids,
                                 error_rate, population_af) {
  family_ids <- names(parents)
  parent_entries <- .normalize_parents(parents, genotype)
  model <- .build_family_models(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sib_table = .normalize_ref_sibs(NULL, genotype),
    family_ids = family_ids,
    population_af = population_af,
    error_rate = error_rate,
    ref_sib_contamination = 0,
    return_log_state = FALSE
  )
  scored <- .score_tests(
    test_genotype = genotype[test_ids, , drop = FALSE],
    predictive_obs = model$predictive_obs,
    paternal_half_sib_obs = model$paternal_half_sib_obs,
    maternal_half_sib_obs = model$maternal_half_sib_obs,
    background_obs = model$background_obs,
    informative = model$informative,
    relationship_informative = model$relationship_informative
  )
  list(
    loglik = scored$predictive_loglik,
    log_bf = scored$log_bf,
    effective = scored$effective,
    relationship_effective = scored$relationship_effective,
    paternal_half_sib_loglik = scored$paternal_half_sib_loglik,
    maternal_half_sib_loglik = scored$maternal_half_sib_loglik
  )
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

# ============================================================================
# Formal cross-node competition inside `sibswift_assign()` (design §4.6.2)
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
                                          tau_pair_gap = NULL) {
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
  candidates <- .reg_cross_candidates(
    pool[pool$role == "sire", , drop = FALSE],
    pool[pool$role == "dam", , drop = FALSE],
    parent_entries
  )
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
    # `predictive`. The first scan also carries conflict and effective
    # counts, which the public top-k rows need per retained candidate.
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
    # The first prototype is explicitly serial R: only that combination
    # defers its first-pass conflicts. Full layout, screened X, CPP and every
    # parallel dispatch keep the original first pass unchanged.
    defer_first_conflict <- identical(backend, "R") &&
      identical(as.integer(n_cores), 1L)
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
  predictive <- .cross_attach_nodes(
    predictive, x_ids, registered_family_ids
  )
  tables <- .cross_extend_tables(
    mode_table, reference_family_table, prior, candidates
  )
  mode_table <- tables$mode_table
  reference_family_table <- tables$reference_family_table
  prior <- tables$prior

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
    n_pool_sire = sum(pool$role == "sire"),
    n_pool_dam = sum(pool$role == "dam"),
    multiplicity_correction = multiplicity_correction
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
    computed <- .relative_pair_loglik(
      genotype[candidates$sire_id[[column]], ],
      genotype[candidates$dam_id[[column]], ],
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
  eligible <- if (bounded) {
    NULL
  } else {
    matrix(FALSE, length(test_ids), length(competition$x_ids))
  }
  any_pass <- rep(FALSE, length(test_ids))
  # For small candidate sets the relative likelihood is cheap and evaluating
  # every cell keeps the public matrices complete. For large scans, evaluate
  # it only where the cheap absolute gates already passed; a pair that fails
  # them cannot become the selected pair.
  evaluate_all <- length(test_ids) * length(competition$x_ids) <= 10000L
  if (bounded) {
    consume <- function(block, index, family_ids, scored, conflict,
                        conflict_effective) {
      gate <- .cross_calibrate_consume_gate(
        block, index, family_ids, scored, conflict, conflict_effective,
        competition, genotype, test_ids, model, base, evaluate_all,
        tau_known_bf, tau_relation_bf, min_effective_markers, calibration
      )
      any_pass <<- any_pass | rowSums(gate$pass) > 0L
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
      gate <- .cross_calibrate_consume_gate(
        block, index, family_ids, scored, conflict, conflict_effective,
        competition, genotype, test_ids, model, base, evaluate_all,
        tau_known_bf, tau_relation_bf, min_effective_markers, calibration
      )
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

.cross_attach_nodes <- function(predictive, x_ids, registered_family_ids) {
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
    stats::setNames(rep.int(2L, n_x), x_ids)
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
                                      prior, candidates) {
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
  mode_rows$has_sire <- TRUE
  mode_rows$has_dam <- TRUE
  mode_rows$n_known_parents <- 2L
  mode_rows$n_ref_sibs <- 0L
  mode_rows$mode <- "trio_no_ref_sib"
  mode_table <- rbind(mode_table, mode_rows)
  class(mode_table) <- mode_class
  rownames(mode_table) <- NULL

  reference_class <- class(reference_family_table)
  reference_rows <- .cross_reference_rows(
    reference_family_table,
    candidates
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

.cross_reference_rows <- function(reference_family_table, candidates) {
  rows <- .reference_row_template(
    reference_family_table,
    nrow(candidates)
  )
  rows$family_id <- candidates$proposed_family_id
  rows$status <- "UNREGISTERED_CROSS"
  rows$parent_status <- candidates$candidate_reference_class
  rows$n_usable_parents <- 2L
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

# Single-reference-sibling families (2P+1O/1P+1O/0P+1O): parent pairs found by the
# frozen reference check's parent search or by the cross scan are reported as
# provisional diagnostics only; they never freeze a business family label.
# A 0P family whose ref_check has no pair needs the candidate-axis rescan. When
# that axis is empty the family is not scanned, and the `unscanned` table says
# so per family instead of leaving the absence to mean "no parent pair".
.unscanned_ledger_empty <- function() {
  data.frame(
    family_id = character(0),
    ref_sib_id = character(0),
    reason = character(0),
    scope = character(0),
    n_candidates = integer(0),
    n_examined = integer(0),
    stringsAsFactors = FALSE
  )
}

# Rescan targets that are defined by the frozen ref_check rather than by the
# scoring axis. A `0P+1O` family has no predictive column, so it never reaches
# `mode_table`; reading the target set from that axis alone would drop the very
# family the ledger is for. The ref_check still records the family composition
# and the reference-sibling table still holds its single registered reference
# sibling. This is a screened-only account: `full` keeps its historical scan
# set unchanged, and a family with a reference check parent pair is skipped by
# the caller.
.provisional_meta_targets <- function(mode_table, reference_check,
                                           candidates, scope) {
  if (!identical(scope, "screened") ||
    nrow(candidates) > 0L || is.null(reference_check)) {
    return(NULL)
  }
  families <- reference_check$families
  ref_sibs <- reference_check$ref_sibs
  if (is.null(families) || nrow(families) == 0L ||
    is.null(ref_sibs) || nrow(ref_sibs) == 0L) {
    return(NULL)
  }
  ids <- as.character(families$family_id)
  composition <- if ("reference_composition" %in% names(families)) {
    as.character(families$reference_composition)
  } else {
    rep(NA_character_, length(ids))
  }
  usable <- if ("n_usable_parents" %in% names(families)) {
    as.integer(families$n_usable_parents)
  } else {
    rep(NA_integer_, length(ids))
  }
  # The scoring axis only carries reference siblings that survived the
  # reference check as confirmed. A `0P+1O` family's single reference sibling is
  # often not in that table at all: the reference check may grade it
  # `INSUFFICIENT_INFORMATION` (reasonable for a family with a single reference
  # sibling) or `MISASSIGNED`. The ledger records that the family's rescan
  # target was not executed; it does not vouch for the reference sibling, so it
  # is taken from the reference check's full reference-sibling table whatever
  # its grade. Dropping a graded reference sibling here would hide exactly the
  # family the ledger is for, which is the failure this branch exists to fix.
  registered <- as.character(ref_sibs$individual_id)
  registered_family <- as.character(ref_sibs$recorded_family)
  ref_sib_count <- vapply(ids, function(id) sum(registered_family == id), integer(1))
  keep <- !(ids %in% as.character(mode_table$family_id)) &
    composition %in% "0P+1O" &
    (is.na(usable) | usable == 0L) &
    ref_sib_count == 1L
  keep[is.na(keep)] <- FALSE
  if (!any(keep)) {
    return(NULL)
  }
  data.frame(
    family_id = ids[keep],
    n_ref_sibs = rep.int(1L, sum(keep)),
    n_known_parents = rep.int(0L, sum(keep)),
    ref_sib_id = vapply(ids[keep], function(id) {
      registered[registered_family == id][[1L]]
    }, character(1)),
    stringsAsFactors = FALSE
  )
}

.provisional_parent_pairs <- function(genotype, mode_table,
                                           scoring_ref_sibs, reference_check,
                                           candidates, error_rate,
                                           population_af, backend,
                                           multiplicity_correction,
                                           cross_block_bytes = NULL,
                                           bounded = FALSE,
                                           n_cores = 1L,
                                           scope = c("full", "screened")) {
  scope <- match.arg(scope)
  single_ref_sib <- mode_table[
    !is.na(mode_table$n_ref_sibs) & mode_table$n_ref_sibs == 1L,
    ,
    drop = FALSE
  ]
  targets <- data.frame(
    family_id = as.character(single_ref_sib$family_id),
    n_ref_sibs = as.integer(single_ref_sib$n_ref_sibs),
    n_known_parents = as.integer(single_ref_sib$n_known_parents),
    ref_sib_id = rep(NA_character_, nrow(single_ref_sib)),
    stringsAsFactors = FALSE
  )
  meta <- .provisional_meta_targets(
    mode_table = mode_table,
    reference_check = reference_check,
    candidates = candidates,
    scope = scope
  )
  if (!is.null(meta)) {
    targets <- rbind(targets, meta)
  }
  if (nrow(targets) == 0L) {
    return(list(
      pairs = .empty_provisional_pairs(),
      blocks = NULL,
      unscanned = .unscanned_ledger_empty()
    ))
  }
  parent_check <- if (is.null(reference_check)) {
    NULL
  } else {
    reference_check$parents
  }
  ref_sib_ids <- if (is.null(scoring_ref_sibs)) {
    character(0)
  } else {
    as.character(scoring_ref_sibs$individual_id)
  }
  ref_sib_family <- if (is.null(scoring_ref_sibs)) {
    character(0)
  } else {
    as.character(scoring_ref_sibs$family_id)
  }

  rows <- vector("list", nrow(targets))
  scan_requests <- vector("list", nrow(targets))
  unscanned <- vector("list", nrow(targets))
  for (index in seq_len(nrow(targets))) {
    family_id <- targets$family_id[[index]]
    # Targets read from the scoring axis carry no reference sibling of their
    # own; theirs comes from the reference check-derived scoring
    # reference-sibling table. Targets added from the reference check carry the
    # one safe reference sibling that defines them, because it may not have
    # reached the scoring axis.
    ref_sib_id <- if (!is.na(targets$ref_sib_id[[index]])) {
      targets$ref_sib_id[[index]]
    } else {
      ref_sib_ids[ref_sib_family == family_id]
    }
    if (length(ref_sib_id) == 0L) {
      next
    }
    check_row <- if (is.null(parent_check)) {
      NULL
    } else {
      parent_check[parent_check$family_id == family_id, , drop = FALSE]
    }
    check_pair <- .provisional_check_pair(check_row, ref_sib_id[[1L]])
    if (!is.null(check_pair)) {
      rows[[index]] <- c(list(family_id = family_id), check_pair)
    } else if (targets$n_known_parents[[index]] == 0L) {
      if (nrow(candidates) > 0L) {
        scan_requests[[index]] <- list(
          family_id = family_id,
          ref_sib_id = ref_sib_id[[1L]]
        )
      } else {
        unscanned[[index]] <- data.frame(
          family_id = family_id,
          ref_sib_id = ref_sib_id[[1L]],
          reason = if (identical(scope, "screened")) {
            "scope_screened_without_candidate_axis"
          } else {
            "no_candidate_axis"
          },
          scope = scope,
          n_candidates = 0L,
          n_examined = NA_integer_,
          stringsAsFactors = FALSE
        )
      }
    }
  }

  scan_index <- which(!vapply(scan_requests, is.null, logical(1)))
  scan_blocks <- NULL
  if (length(scan_index) > 0L) {
    scanned <- .provisional_scan_pairs(
      genotype = genotype,
      candidates = candidates,
      scan_requests = scan_requests[scan_index],
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      bounded = bounded,
      n_cores = n_cores
    )
    rows[scan_index] <- scanned$pairs
    scan_blocks <- scanned$blocks
  }

  keep <- !vapply(rows, is.null, logical(1))
  kept_unscanned <- !vapply(unscanned, is.null, logical(1))
  ledger <- if (any(kept_unscanned)) {
    do.call(rbind, unscanned[kept_unscanned])
  } else {
    .unscanned_ledger_empty()
  }
  rownames(ledger) <- NULL
  if (!any(keep)) {
    return(list(
      pairs = .empty_provisional_pairs(),
      blocks = scan_blocks,
      unscanned = ledger
    ))
  }
  out <- do.call(rbind, lapply(rows[keep], function(row) {
    .provisional_pair_frame(
      row,
      genotype = genotype,
      backend = backend,
      multiplicity_correction = multiplicity_correction
    )
  }))
  rownames(out) <- NULL
  list(pairs = out, blocks = scan_blocks, unscanned = ledger)
}

.empty_provisional_pairs <- function() {
  data.frame(
    family_id = character(0),
    sire_id = character(0),
    dam_id = character(0),
    source = character(0),
    best_vs_second_log_bf = numeric(0),
    multiplicity_penalty_log_bf = numeric(0),
    best_vs_second_corrected_log_bf = numeric(0),
    conflict_rate = numeric(0),
    n_examined = integer(0),
    stringsAsFactors = FALSE
  )
}

.provisional_check_pair <- function(check_row, ref_sib_id) {
  has_search <- !is.null(check_row) && nrow(check_row) == 1L && (
    is.finite(check_row$recorded_loglik) ||
      is.finite(check_row$best_alternative_loglik)
  )
  if (!has_search) {
    return(NULL)
  }
  use_alternative <- is.finite(check_row$delta_loglik) &&
    check_row$delta_loglik > 0
  list(
    sire_id = if (use_alternative) {
      check_row$best_alternative_sire
    } else {
      check_row$recorded_sire_id
    },
    dam_id = if (use_alternative) {
      check_row$best_alternative_dam
    } else {
      check_row$recorded_dam_id
    },
    source = "check_parent_search",
    best_vs_second_log_bf = abs(check_row$delta_loglik),
    n_examined = as.integer(check_row$candidate_count),
    ref_sib_id = ref_sib_id
  )
}

# Bounded counterpart of `.matrix_top()` + `.matrix_second()` on the
# reference-sibling axis. The reference siblings are scanned one candidate block
# at a time and only the running first and second values per reference sibling
# are kept, so no `n_ref_sib x n_candidate` matrix is materialised.
# `.cross_top_two()` treats `NA` as `-Inf` and keeps the earliest column, which
# reproduces `which.max()` on the full matrix; the second value is the second
# largest non-`NA` value there, the same value the block merge keeps.
.provisional_scan_bounded <- function(genotype, candidates, test_ids,
                                           error_rate, population_af, backend,
                                           cross_block_bytes = NULL,
                                           n_cores = 1L) {
  n_test <- length(test_ids)
  first <- rep(-Inf, n_test)
  first_index <- rep(NA_integer_, n_test)
  second <- rep(-Inf, n_test)
  second_index <- rep(NA_integer_, n_test)
  n_valid <- integer(n_test)
  run <- .run_cross_blocks(
    genotype = genotype,
    candidates = candidates,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_block_bytes,
    layout = "bounded",
    skip_conflict = TRUE,
    n_cores = n_cores,
    callback = function(block, index, family_ids, scored, conflict, # nolint
                        conflict_effective) {
      top <- .cross_top_two(
        scored$loglik,
        index,
        list(
          first = first,
          first_index = first_index,
          second = second,
          second_index = second_index
        )
      )
      first <<- top$first
      first_index <<- top$first_index
      second <<- top$second
      second_index <<- top$second_index
      n_valid <<- n_valid + as.integer(rowSums(!is.na(scored$loglik)))
    }
  )
  has_value <- n_valid > 0L
  value <- ifelse(has_value, first, NA_real_)
  name <- rep(NA_character_, n_test)
  name[has_value] <- candidates$proposed_family_id[first_index[has_value]]
  list(
    value = value,
    name = name,
    second = ifelse(n_valid >= 2L, second, -Inf),
    blocks = run$blocks
  )
}

.provisional_scan_pairs <- function(genotype, candidates,
                                              scan_requests, error_rate,
                                              population_af, backend,
                                              cross_block_bytes = NULL,
                                              bounded = FALSE,
                                              n_cores = 1L) {
  scan_ref_sibs <- vapply(scan_requests, `[[`, character(1), "ref_sib_id")
  if (bounded) {
    scanned <- .provisional_scan_bounded(
      genotype = genotype,
      candidates = candidates,
      test_ids = scan_ref_sibs,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      n_cores = n_cores
    )
    scan_top <- list(value = scanned$value, name = scanned$name)
    scan_second <- scanned$second
  } else {
    scanned <- .score_registered_crosses(
      genotype = genotype,
      candidates = candidates,
      test_ids = scan_ref_sibs,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      n_cores = n_cores
    )
    scan_top <- .matrix_top(scanned$loglik)
    scan_second <- .matrix_second(scanned$loglik)
  }
  pairs <- lapply(seq_along(scan_requests), function(position) {
    node <- scan_top$name[[position]]
    if (is.na(node)) {
      return(NULL)
    }
    candidate <- candidates[
      match(node, candidates$proposed_family_id),
      ,
      drop = FALSE
    ]
    list(
      family_id = scan_requests[[position]]$family_id,
      sire_id = candidate$sire_id,
      dam_id = candidate$dam_id,
      source = "cross_scan",
      best_vs_second_log_bf = scan_top$value[[position]] -
        scan_second[[position]],
      n_examined = nrow(candidates),
      ref_sib_id = scan_requests[[position]]$ref_sib_id
    )
  })
  list(pairs = pairs, blocks = scanned$blocks)
}

.provisional_pair_frame <- function(row, genotype, backend,
                                         multiplicity_correction) {
  penalty <- if (identical(multiplicity_correction, "log_n")) {
    log(row$n_examined)
  } else {
    0
  }
  data.frame(
    family_id = row$family_id,
    sire_id = as.character(row$sire_id),
    dam_id = as.character(row$dam_id),
    source = row$source,
    best_vs_second_log_bf = row$best_vs_second_log_bf,
    multiplicity_penalty_log_bf = penalty,
    best_vs_second_corrected_log_bf = row$best_vs_second_log_bf - penalty,
    conflict_rate = .pair_conflict_rate(
      genotype = genotype,
      sire_id = row$sire_id,
      dam_id = row$dam_id,
      test_id = row$ref_sib_id,
      backend = backend
    ),
    n_examined = row$n_examined,
    stringsAsFactors = FALSE
  )
}

.pair_conflict_rate <- function(genotype, sire_id, dam_id, test_id,
                                     backend) {
  if (
    !.has_id(sire_id) || !.has_id(dam_id) ||
      !sire_id %in% rownames(genotype) || !dam_id %in% rownames(genotype)
  ) {
    return(NA_real_)
  }
  pair_parents <- list(list(
    family_id = "PROVISIONAL_PAIR",
    sire_id = sire_id,
    dam_id = dam_id,
    sire_geno = genotype[sire_id, ],
    dam_geno = genotype[dam_id, ]
  ))
  names(pair_parents) <- "PROVISIONAL_PAIR"
  class(pair_parents) <- "sibswift_parents"
  # Only the three rows below are read: the two parents and the reference
  # sibling being scored. `mendelian_conflict()` validates the matrix it is
  # given, so passing the whole cohort re-scanned every row once per examined
  # pair (~11.5 s over a run) to score three of them. The subset carries the
  # same markers and the same values, so the public entry still validates
  # everything this call can read. A missing `test_id` stays in the subset
  # request only when it exists; otherwise the public entry raises its usual
  # "not found" error.
  subset_rows <- unique(c(sire_id, dam_id, test_id))
  if (!test_id %in% rownames(genotype)) {
    subset_rows <- unique(c(sire_id, dam_id))
  }
  unname(mendelian_conflict(
    genotype = genotype[subset_rows, , drop = FALSE],
    parents = pair_parents,
    test_ids = test_id,
    backend = backend
  )[test_id, "PROVISIONAL_PAIR"])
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


# ============================================================================
# Latent-parent (L) node competition inside `sibswift_assign()` (design §4.6.2)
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
      slice <- scoring_ref_sibs[
        scoring_ref_sibs$family_id == nodes$family_id[[index]] &
          !is.na(scoring_ref_sibs$weight) & scoring_ref_sibs$weight > 0,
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
      return(genotype[parent_id, ])
    }
    if (!parent_id %in% rownames(candidate_geno)) {
      cli::cli_abort(c(
        "Latent-parent node requires the known parent's genotype.",
        "x" = "Parent {.val {parent_id}} is in neither `genotype` nor the candidate catalog."
      ))
    }
    candidate_geno[parent_id, ]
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
