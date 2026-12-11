# ============================================================================
# cross_block_scoring.R — Cross candidate block planning and scoring
# ============================================================================
#
# Owns candidate block budget/planning, worker context/task/piece, serial and
# parallel block execution, and registered-cross scoring. Candidate records,
# bounded X state, competition, provisional, latent and public workflow remain
# in their files.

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
# Native slot absorption has three principal full N_t x (slots + block)
# matrices: double scores (8 bytes), integer ID ranks (4 bytes) and logical
# validity (4 bytes). Short-lived NA masks and a copy when a block ID is
# missing can add transient storage; the budget's 25% safety margin covers
# these. They are released before `.cross_top_two()`, so the two working sets
# do not add together. A full-GC regression checks resident memory at native
# top-k entry; it is not a transient-allocation peak measurement.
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
    conflict_block <- .cross_conflict( # nolint: object_usage_linter. # Defined in scoring.R.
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
  backend <- match.arg(backend, c("cpp", "R"))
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
  .native_kernel_available(
    "family_predictive_scores_cpp", backend, "registered-cross scoring"
  )
  backend_used <- if (backend == "cpp") {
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
        conflict_block <- .cross_conflict( # nolint: object_usage_linter. # Defined in scoring.R.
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
                                           backend = c("cpp", "R"),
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
