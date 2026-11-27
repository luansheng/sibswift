# ============================================================================
# x_scope.R — screened X candidate-scope convergence (design section 4.6.5)
# ============================================================================
#
# This file is the first layer of the `screened` scope: the internal switch,
# the full-marker single-parent PO ordering, and the loose first-round
# retention rule. The retained set is a starting point only. A parent outside
# it is unverified, never genetically excluded; the runtime omission check
# (design section 4.6.5.1, sixth layer) is what decides whether an omitted
# combination may still change the published decision.
#
# `full` stays the default and keeps every existing result. `screened` is
# requested explicitly through `getOption(.pkg_opt("x_scope"))`; no exported
# function gains an argument for it (design section 4.6.5.2).

.x_scope_choices <- c("full", "screened")

# Resolve the scope request once per call. An explicit value wins over the
# option so tests and internal callers can pin it without touching global
# state; the option is the only way an external caller turns screening on.
.x_scope <- function(x_scope = NULL) {
  if (is.null(x_scope)) {
    x_scope <- getOption(.pkg_opt("x_scope"), "full")
  }
  if (!is.character(x_scope) || length(x_scope) != 1L || is.na(x_scope) ||
        !x_scope %in% .x_scope_choices) {
    cli::cli_abort("`sibswift.x_scope` must be one of {.val full}, {.val screened}.")
  }
  x_scope
}

# `screened` only exists on the bounded layout, whose per-test block state is
# what a sparse pair set needs. Asking for it where the full candidate
# rectangle would be assembled is refused rather than quietly ignored.
.x_scope_layout <- function(x_scope, bounded) {
  if (identical(x_scope, "screened") && !isTRUE(bounded)) {
    cli::cli_abort(c(
      "The screened X scope needs the bounded cross layout.",
      "x" = "It was requested with `store_full_matrices = TRUE` or no `candidate_parents`.",
      "i" = "Run with the default layout and a `candidate_parents` catalog, or unset `sibswift.x_scope`."
    ))
  }
  invisible(x_scope)
}

# Candidate values, not frozen thresholds (design section 4.6.5.1, second
# layer). `top` is the starting point; `slack` is the critical band that
# extends it past near-ties; `batch` bounds the test-by-parent score matrix
# one call has to hold.
.x_screen_defaults <- list(top = 10L, slack = 1, batch = 512L)

.x_screen_settings <- function(top = NULL, slack = NULL, batch = NULL) {
  if (is.null(top)) {
    top <- getOption(.pkg_opt("x_screen_top"), .x_screen_defaults$top)
  }
  if (is.null(slack)) {
    slack <- getOption(.pkg_opt("x_screen_slack"), .x_screen_defaults$slack)
  }
  if (is.null(batch)) {
    batch <- getOption(.pkg_opt("x_screen_batch"), .x_screen_defaults$batch)
  }
  checkmate::assert_count(top, positive = TRUE)
  checkmate::assert_number(slack, lower = 0, finite = TRUE)
  checkmate::assert_count(batch, positive = TRUE)
  list(
    top = as.integer(top),
    slack = as.numeric(slack),
    batch = as.integer(batch)
  )
}

# Pseudo family IDs have to be unique inside the one scoring call and must not
# shadow a registered family ID. The prefix is lengthened until it misses the
# reserved set, so a pathological family name cannot collide with it.
.x_pseudo_family_ids <- function(sire_ids, dam_ids, reserved = character()) {
  prefix <- ".x_screen_"
  repeat {
    ids <- c(
      paste0(prefix, "sire:", sire_ids),
      paste0(prefix, "dam:", dam_ids)
    )
    if (!any(ids %in% reserved)) {
      return(ids)
    }
    prefix <- paste0(prefix, "x")
  }
}

# One-parent records use the package's duo mode: the missing spouse is
# integrated under the frozen prior, and the returned paternal/maternal
# half-sib log-likelihood is exactly the design's single-parent PO score once
# the background is subtracted (design section 4.6.5.4). Parents with no
# observed marker at all are left out of the call: their PO contribution is
# zero, and `.po_retention()` keeps every parent whose score is not
# finite.
.x_rankable_parents <- function(genotype, parent_ids) {
  vapply(seq_along(parent_ids), function(index) {
    row <- genotype[parent_ids[[index]], ]
    any(!is.na(row))
  }, logical(1))
}

.parent_po_matrix <- function(genotype, sire_ids, dam_ids, test_ids,
                                   error_rate, population_af,
                                   backend = c("auto", "R", "cpp"),
                                   n_cores = 1L,
                                   reserved = character()) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "registered-cross scan")
  .validate_genotype_matrix(genotype)
  sire_ids <- as.character(sire_ids)
  dam_ids <- as.character(dam_ids)
  test_ids <- as.character(test_ids)
  checkmate::assert_character(sire_ids, any.missing = FALSE, min.len = 0, unique = TRUE)
  checkmate::assert_character(dam_ids, any.missing = FALSE, min.len = 0, unique = TRUE)
  checkmate::assert_character(test_ids, min.len = 1, any.missing = FALSE, unique = TRUE)

  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0L) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }
  missing_parent <- setdiff(c(sire_ids, dam_ids), rownames(genotype))
  if (length(missing_parent) > 0L) {
    cli::cli_abort(c(
      "Candidate parents not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_parent, 5)}}"
    ))
  }

  out <- list(
    sire = matrix(
      NA_real_,
      nrow = length(test_ids), ncol = length(sire_ids),
      dimnames = list(test_ids, sire_ids)
    ),
    dam = matrix(
      NA_real_,
      nrow = length(test_ids), ncol = length(dam_ids),
      dimnames = list(test_ids, dam_ids)
    )
  )
  if (length(sire_ids) + length(dam_ids) == 0L) {
    return(out)
  }

  family_ids <- .x_pseudo_family_ids(sire_ids, dam_ids, reserved)
  sire_family <- family_ids[seq_along(sire_ids)]
  dam_family <- family_ids[length(sire_ids) + seq_along(dam_ids)]
  parents <- data.frame(
    family_id = family_ids,
    sire_id = c(sire_ids, rep(NA_character_, length(dam_ids))),
    dam_id = c(rep(NA_character_, length(sire_ids)), dam_ids),
    stringsAsFactors = FALSE
  )

  sire_rankable <- .x_rankable_parents(genotype, sire_ids)
  dam_rankable <- .x_rankable_parents(genotype, dam_ids)
  keep <- c(sire_rankable, dam_rankable)
  if (!any(keep)) {
    return(out)
  }

  # A monomorphic marker whose observed parent matches the degenerate prior
  # gives predictive == background, so a rankable parent can still produce no
  # informative marker at all. If every pseudo family is in that state the
  # scorer refuses the call; the PO carries no evidence either way, and every
  # parent stays unrankable (kept) instead of the scan failing.
  scored <- tryCatch(
    .family_predictive_scores(
      genotype = genotype,
      parents = parents[keep, , drop = FALSE],
      ref_sibs = NULL,
      test_ids = test_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      n_cores = n_cores
    ),
    error = function(condition) {
      if (grepl(
        "At least one family must have family-specific marker evidence",
        conditionMessage(condition),
        fixed = TRUE
      )) {
        return(NULL)
      }
      stop(condition)
    }
  )
  if (is.null(scored)) {
    return(out)
  }

  background <- scored$background_loglik
  returned <- colnames(scored$paternal_half_sib_loglik_matrix)
  sire_present <- sire_family[sire_rankable] %in% returned
  if (any(sire_present)) {
    columns <- sire_family[sire_rankable][sire_present]
    out$sire[, sire_ids[sire_rankable][sire_present]] <- sweep(
      scored$paternal_half_sib_loglik_matrix[, columns, drop = FALSE],
      1L, background, "-"
    )
  }
  dam_present <- dam_family[dam_rankable] %in% returned
  if (any(dam_present)) {
    columns <- dam_family[dam_rankable][dam_present]
    out$dam[, dam_ids[dam_rankable][dam_present]] <- sweep(
      scored$maternal_half_sib_loglik_matrix[, columns, drop = FALSE],
      1L, background, "-"
    )
  }
  out
}

# Loose first-round retention (design section 4.6.5.1, second layer). The
# starting point is the best `top` finite scores; the critical band keeps every
# parent within `slack` of that boundary, and exact ties at the boundary are
# inside the band by construction. A fixed top-K never cuts the set on its own.
# Parents with a non-finite score cannot be excluded on unclear evidence, so
# they are kept with `reason = "unrankable"`.
.po_retention <- function(score, role, settings, test_ids = rownames(score)) {
  parent_ids <- colnames(score)
  empty <- data.frame(
    test_id = character(0),
    role = character(0),
    parent_id = character(0),
    score = numeric(0),
    rank = integer(0),
    reason = character(0),
    stringsAsFactors = FALSE
  )
  if (nrow(score) == 0L || ncol(score) == 0L) {
    return(list(rows = empty, summary = .po_summary_empty()))
  }

  rows <- vector("list", nrow(score))
  summary_rows <- vector("list", nrow(score))
  for (ii in seq_len(nrow(score))) {
    values <- score[ii, ]
    unrankable <- !is.finite(values)
    finite <- which(!unrankable)
    kept <- unrankable
    ranks <- rep(NA_integer_, length(values))
    reason <- rep("unrankable", length(values))
    cutoff_value <- NA_real_
    if (length(finite) > 0L) {
      ordered <- finite[order(-values[finite], parent_ids[finite], method = "radix")]
      sorted <- values[ordered]
      ranks[ordered] <- as.integer(rank(-sorted, ties.method = "min"))
      start <- min(settings$top, length(ordered))
      cutoff_value <- sorted[[start]]
      band <- sorted >= cutoff_value - settings$slack
      kept[ordered[band]] <- TRUE
      reason[ordered[band]] <- "first_round"
      reason[ordered[!band]] <- "below_first_round_band"
    }
    index <- which(kept)
    rows[[ii]] <- data.frame(
      test_id = rep(test_ids[[ii]], length(index)),
      role = rep(role, length(index)),
      parent_id = parent_ids[index],
      score = unname(values[index]),
      rank = unname(ranks[index]),
      reason = unname(reason[index]),
      stringsAsFactors = FALSE
    )
    finite_kept <- kept & !unrankable
    omitted <- which(!kept & !unrankable)
    summary_rows[[ii]] <- data.frame(
      test_id = test_ids[[ii]],
      role = role,
      n_pool = length(values),
      n_finite = length(finite),
      n_unrankable = sum(unrankable),
      n_kept = sum(kept),
      n_retained_finite = sum(finite_kept),
      n_expanded = max(0L, sum(finite_kept) - min(settings$top, length(finite))),
      cutoff = cutoff_value,
      best_omitted = if (length(omitted) == 0L) NA_real_ else max(values[omitted]),
      stringsAsFactors = FALSE
    )
  }
  list(
    rows = do.call(rbind, rows),
    summary = do.call(rbind, summary_rows)
  )
}

.po_summary_empty <- function() {
  data.frame(
    test_id = character(0),
    role = character(0),
    n_pool = integer(0),
    n_finite = integer(0),
    n_unrankable = integer(0),
    n_kept = integer(0),
    n_retained_finite = integer(0),
    n_expanded = integer(0),
    cutoff = numeric(0),
    best_omitted = numeric(0),
    stringsAsFactors = FALSE
  )
}

# Score the pool in test-individual batches and keep only the retained rows.
# The full test-by-parent matrix never has to exist for the whole call, and the
# background is supplied by the caller so every batch shares one frequency
# source (the same one the formal kernel uses).
.x_screen <- function(genotype, sire_ids, dam_ids, test_ids,
                           error_rate, population_af,
                           backend = c("auto", "R", "cpp"),
                           n_cores = 1L,
                           settings = .x_screen_settings(),
                           reserved = character()) {
  test_ids <- as.character(test_ids)
  checkmate::assert_character(test_ids, min.len = 1, any.missing = FALSE, unique = TRUE)
  # An empty registration axis is `character(0)`, never NULL: a layout with a
  # legal X universe but no scorable registered family is valid, and the
  # reserved-name check must accept it like any other empty axis.
  if (is.null(reserved)) {
    reserved <- character(0)
  }
  checkmate::assert_character(reserved, any.missing = FALSE)
  checkmate::assert_list(settings, names = "unique")
  checkmate::assert_names(names(settings), must.include = c("top", "slack", "batch"))
  checkmate::assert_count(settings$top, positive = TRUE)
  checkmate::assert_number(settings$slack, lower = 0, finite = TRUE)
  checkmate::assert_count(settings$batch, positive = TRUE)
  settings <- list(
    top = as.integer(settings$top),
    slack = as.numeric(settings$slack),
    batch = as.integer(settings$batch)
  )
  starts <- seq.int(1L, length(test_ids), by = settings$batch)
  retained <- vector("list", length(starts))
  summary <- vector("list", length(starts))
  for (index in seq_along(starts)) {
    start <- starts[[index]]
    stop <- min(start + settings$batch - 1L, length(test_ids))
    batch_ids <- test_ids[seq.int(start, stop)]
    po <- .parent_po_matrix(
      genotype = genotype,
      sire_ids = sire_ids,
      dam_ids = dam_ids,
      test_ids = batch_ids,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      n_cores = n_cores,
      reserved = reserved
    )
    sire <- .po_retention(po$sire, "sire", settings)
    dam <- .po_retention(po$dam, "dam", settings)
    retained[[index]] <- rbind(sire$rows, dam$rows)
    summary[[index]] <- rbind(sire$summary, dam$summary)
  }
  retained <- do.call(rbind, retained)
  summary <- do.call(rbind, summary)
  # Batch size is a resource choice, not a decision input: the rows come back
  # in the same order whatever `settings$batch` was (test order, then role,
  # then parent ID).
  test_order <- match(retained$test_id, test_ids)
  retained <- retained[order(test_order, retained$role, retained$parent_id, method = "radix"), ]
  rownames(retained) <- NULL
  summary_order <- order(match(summary$test_id, test_ids), summary$role, method = "radix")
  summary <- summary[summary_order, ]
  rownames(summary) <- NULL
  list(
    scope = "screened",
    retained = retained,
    summary = summary,
    params = list(
      screen_top = settings$top,
      screen_slack = settings$slack,
      screen_batch = settings$batch,
      n_markers = ncol(genotype),
      n_sire = length(sire_ids),
      n_dam = length(dam_ids),
      n_test = length(test_ids)
    )
  )
}

# ============================================================================
# Sparse (test, mating) tasks (design section 4.6.5.1, fourth layer)
# ============================================================================
#
# A screened scan scores a different candidate set for each test individual,
# so the unit of work is one (test, sire, dam) task rather than one column of a
# test-by-candidate rectangle. The union of every individual's pairs is never
# formed: that union is the full candidate space the screened scope exists to
# avoid. Tasks are grouped by test individual and handed to the same block
# skeleton the bounded layout uses (`.run_cross_blocks()` with
# `layout = "bounded"`), so the block budget, the kernel call and the
# no-partial-result checks stay one implementation.

.x_task_columns <- c(
  "test_id", "sire_id", "dam_id", "proposed_family_id"
)

.x_task_empty <- function() {
  data.frame(
    test_id = character(0),
    sire_id = character(0),
    dam_id = character(0),
    proposed_family_id = character(0),
    stringsAsFactors = FALSE
  )
}

.x_coverage_empty <- function() {
  data.frame(
    test_id = character(0),
    n_pool_sire = integer(0),
    n_pool_dam = integer(0),
    n_legal_universe = numeric(0),
    n_retained_sire = integer(0),
    n_retained_dam = integer(0),
    n_pair_retained = integer(0),
    n_same_id = integer(0),
    n_registered = integer(0),
    n_scored = integer(0),
    stringsAsFactors = FALSE
  )
}

# Only a record that names both sides is a pair; a record with one side
# missing cannot have been generated as a candidate and is skipped. Keys are
# made unique so a pair registered twice is subtracted once from the universe.
.x_registered_table <- function(registered = NULL) {
  if (is.null(registered)) {
    return(data.frame(
      sire_id = character(0),
      dam_id = character(0),
      key = character(0),
      stringsAsFactors = FALSE
    ))
  }
  checkmate::assert_data_frame(registered)
  checkmate::assert_names(
    names(registered),
    must.include = c("sire_id", "dam_id")
  )
  keep <- !is.na(registered$sire_id) & !is.na(registered$dam_id)
  table <- data.frame(
    sire_id = as.character(registered$sire_id[keep]),
    dam_id = as.character(registered$dam_id[keep]),
    stringsAsFactors = FALSE
  )
  table$key <- .reg_parent_pair_key(table$sire_id, table$dam_id)
  table <- table[!duplicated(table$key), , drop = FALSE]
  rownames(table) <- NULL
  table
}

# Every role-compatible pair in the frozen pools that the full scan would
# examine (design section 4.6.5.3): the pool product minus same-individual
# pairs and registered pairs. One definition, used both for the per-test
# denominator and for the run-level examined count.
.x_universe <- function(sire_ids, dam_ids, registered = NULL) {
  registered <- .x_registered_table(registered)
  same_id <- sum(sire_ids %in% dam_ids)
  in_pool <- registered$sire_id %in% sire_ids &
    registered$dam_id %in% dam_ids &
    registered$sire_id != registered$dam_id
  list(
    n = as.numeric(length(sire_ids)) * as.numeric(length(dam_ids)) -
      as.numeric(same_id) -
      as.numeric(sum(in_pool)),
    registered_key = registered$key[in_pool]
  )
}

# The legal universe C0_i and the sparse task set Gamma_i are counted
# separately (design section 4.6.5.3). `n_legal_universe` is every role-
# compatible pair in the frozen pools that the full scan would examine;
# `n_scored` is what this test's retained parents actually produce. The two
# must not be conflated when the multiplicity penalty is formed.
.x_pair_tasks <- function(retained, test_ids, sire_ids, dam_ids,
                               registered = NULL) {
  checkmate::assert_data_frame(retained)
  checkmate::assert_names(
    names(retained),
    must.include = c("test_id", "role", "parent_id")
  )
  checkmate::assert_character(
    test_ids,
    min.len = 1L, any.missing = FALSE, unique = TRUE
  )
  checkmate::assert_character(sire_ids, any.missing = FALSE, unique = TRUE)
  checkmate::assert_character(dam_ids, any.missing = FALSE, unique = TRUE)
  retained$test_id <- as.character(retained$test_id)
  retained$parent_id <- as.character(retained$parent_id)
  unknown_row <- setdiff(unique(retained$test_id), test_ids)
  if (length(unknown_row) > 0L) {
    cli::cli_abort(c(
      "The retained rows name test individuals outside the requested set.",
      "x" = "Unknown: {.val {utils::head(unknown_row, 5)}}"
    ))
  }
  bad_role <- setdiff(unique(as.character(retained$role)), c("sire", "dam"))
  if (length(bad_role) > 0L) {
    cli::cli_abort(c(
      "The retained rows must carry role `sire` or `dam`.",
      "x" = "Unknown: {.val {utils::head(bad_role, 5)}}"
    ))
  }
  universe <- .x_universe(sire_ids, dam_ids, registered)
  n_legal_universe <- universe$n
  registered_key <- universe$registered_key

  by_test <- split(retained, factor(retained$test_id, levels = test_ids))
  tasks <- vector("list", length(test_ids))
  coverage <- vector("list", length(test_ids))
  for (position in seq_along(test_ids)) {
    test_id <- test_ids[[position]]
    rows <- by_test[[position]]
    if (is.null(rows) || nrow(rows) == 0L) {
      sire_ret <- character(0)
      dam_ret <- character(0)
    } else {
      sire_ret <- sire_ids[sire_ids %in% rows$parent_id[rows$role == "sire"]]
      dam_ret <- dam_ids[dam_ids %in% rows$parent_id[rows$role == "dam"]]
    }
    pairs <- expand.grid(
      sire_id = sire_ret,
      dam_id = dam_ret,
      stringsAsFactors = FALSE
    )
    pair_key <- .reg_parent_pair_key(pairs$sire_id, pairs$dam_id)
    same <- pairs$sire_id == pairs$dam_id
    registered_pair <- !same & pair_key %in% registered_key
    keep <- !same & !registered_pair
    task_rows <- data.frame(
      test_id = rep(test_id, sum(keep)),
      sire_id = pairs$sire_id[keep],
      dam_id = pairs$dam_id[keep],
      proposed_family_id = paste0("VIRTUAL:", pair_key)[keep],
      stringsAsFactors = FALSE
    )
    tasks[[position]] <- task_rows
    coverage[[position]] <- data.frame(
      test_id = test_id,
      n_pool_sire = length(sire_ids),
      n_pool_dam = length(dam_ids),
      n_legal_universe = n_legal_universe,
      n_retained_sire = length(sire_ret),
      n_retained_dam = length(dam_ret),
      n_pair_retained = nrow(pairs),
      n_same_id = sum(same),
      n_registered = sum(registered_pair),
      n_scored = nrow(task_rows),
      stringsAsFactors = FALSE
    )
  }
  tasks <- do.call(rbind, tasks)
  coverage <- do.call(rbind, coverage)
  rownames(tasks) <- NULL
  rownames(coverage) <- NULL
  list(tasks = tasks, coverage = coverage)
}

.x_result_empty <- function() {
  data.frame(
    test_id = character(0),
    sire_id = character(0),
    dam_id = character(0),
    proposed_family_id = character(0),
    log_bf = numeric(0),
    loglik = numeric(0),
    paternal_half_sib_loglik = numeric(0),
    maternal_half_sib_loglik = numeric(0),
    effective = integer(0),
    relationship_effective = integer(0),
    conflict = numeric(0),
    conflict_effective = integer(0),
    stringsAsFactors = FALSE
  )
}

.x_block_empty <- function() {
  data.frame(
    test_id = character(0),
    block = integer(0),
    first_column = integer(0),
    last_column = integer(0),
    n_columns = integer(0),
    first_family_id = character(0),
    last_family_id = character(0),
    column_order = character(0),
    stringsAsFactors = FALSE
  )
}

.x_scan_backend <- function(backend = c("auto", "R", "cpp")) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "registered-cross scan")
  available <- .native_kernel_available(
    "family_predictive_scores_cpp", backend, "registered-cross scan"
  )
  if (backend == "cpp" && !available) {
    cli::cli_abort(
      "The compiled registered-cross backend is not available in this installation."
    )
  }
  if (backend == "cpp" || (backend == "auto" && available)) "cpp" else "R"
}

# Score every task with the frozen formal kernel. Each test individual is
# scored alone, against the pairs it retained; the block skeleton then splits
# that test's own pair list by the block budget. No cell outside the task table
# is computed, so the cost is sum_i |Gamma_i| rather than N_t x |union Gamma_i|.
.x_score_tasks <- function(genotype, tasks, error_rate, population_af,
                                backend = c("auto", "R", "cpp"),
                                cross_block_bytes = NULL,
                                skip_conflict = FALSE,
                                n_cores = 1L) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "registered-cross scan")
  .validate_genotype_matrix(genotype)
  checkmate::assert_data_frame(tasks)
  checkmate::assert_names(
    names(tasks),
    must.include = .x_task_columns
  )
  checkmate::assert_flag(skip_conflict)
  tasks <- tasks[, .x_task_columns, drop = FALSE]
  for (column in c("test_id", "sire_id", "dam_id", "proposed_family_id")) {
    checkmate::assert_character(tasks[[column]], any.missing = FALSE)
  }
  if (nrow(tasks) == 0L) {
    return(list(
      results = .x_result_empty(),
      blocks = .x_block_empty(),
      backend_used = .x_scan_backend(backend),
      cross_block_bytes = .cross_block_budget(cross_block_bytes),
      n_tasks = 0L,
      n_block_calls = 0L
    ))
  }
  # The scoring kernel takes one value per marker; the screen, the omission
  # check and the direct callers may hand in a single number instead.
  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  population_af <- .population_af(genotype, population_af)
  unknown_id <- setdiff(
    unique(c(tasks$test_id, tasks$sire_id, tasks$dam_id)),
    rownames(genotype)
  )
  if (length(unknown_id) > 0L) {
    cli::cli_abort(c(
      "Task individuals not found in the genotype matrix.",
      "x" = "Missing: {.val {utils::head(unknown_id, 5)}}"
    ))
  }
  duplicated_task <- duplicated(tasks[, c("test_id", "sire_id", "dam_id")])
  if (any(duplicated_task)) {
    cli::cli_abort(
      "The task table repeats a (test, sire, dam) combination."
    )
  }
  # A repeated proposed ID inside one test would give two columns the same
  # name, and a block's matrices could no longer be placed by name.
  ids_per_test <- split(tasks$proposed_family_id, tasks$test_id)
  repeated_id <- vapply(
    ids_per_test,
    function(ids) anyDuplicated(ids) > 0L,
    logical(1)
  )
  if (any(repeated_id)) {
    cli::cli_abort(
      "The task table repeats a proposed family ID within one test individual."
    )
  }

  test_ids <- unique(tasks$test_id)
  groups <- split(seq_len(nrow(tasks)), factor(tasks$test_id, levels = test_ids))
  results <- vector("list", length(groups))
  blocks <- vector("list", length(groups))
  backend_used <- NULL
  budget <- NULL
  n_block_calls <- 0L
  for (position in seq_along(groups)) {
    rows <- groups[[position]]
    test_id <- test_ids[[position]]
    candidates <- data.frame(
      proposed_family_id = tasks$proposed_family_id[rows],
      sire_id = tasks$sire_id[rows],
      dam_id = tasks$dam_id[rows],
      stringsAsFactors = FALSE
    )
    n <- length(rows)
    values <- list(
      loglik = numeric(n),
      log_bf = numeric(n),
      paternal_half_sib_loglik = numeric(n),
      maternal_half_sib_loglik = numeric(n),
      effective = integer(n),
      relationship_effective = integer(n),
      conflict = rep(NA_real_, n),
      conflict_effective = rep(NA_integer_, n)
    )
    absorb <- function(block, index, family_ids, scored, conflict,
                       conflict_effective) {
      values$loglik[index] <<- scored$loglik[1L, ]
      values$log_bf[index] <<- scored$log_bf[1L, ]
      values$paternal_half_sib_loglik[index] <<-
        scored$paternal_half_sib_loglik[1L, ]
      values$maternal_half_sib_loglik[index] <<-
        scored$maternal_half_sib_loglik[1L, ]
      values$effective[index] <<- scored$effective[1L, ]
      values$relationship_effective[index] <<-
        scored$relationship_effective[1L, ]
      if (!is.null(conflict)) {
        values$conflict[index] <<- conflict[1L, ]
        values$conflict_effective[index] <<- conflict_effective[1L, ]
      }
      invisible(NULL)
    }
    scan <- .run_cross_blocks(
      genotype = genotype,
      candidates = candidates,
      test_ids = test_id,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      layout = "bounded",
      skip_conflict = skip_conflict,
      callback = absorb,
      n_cores = n_cores,
      # Validated at this function's entry (`.validate_genotype_matrix()` just
      # below the signature) and not touched since; the loop below calls the
      # runner once per test individual.
      genotype_checked = TRUE
    )
    if (is.null(backend_used)) {
      backend_used <- scan$backend_used
      budget <- scan$cross_block_bytes
    } else if (!identical(backend_used, scan$backend_used)) {
      cli::cli_abort("The scored tasks used two different kernels.")
    }
    # One test is one runner call but may span several blocks; the published
    # count must be the blocks the kernel actually ran.
    n_block_calls <- n_block_calls + nrow(scan$blocks)
    results[[position]] <- data.frame(
      test_id = rep(test_id, n),
      sire_id = candidates$sire_id,
      dam_id = candidates$dam_id,
      proposed_family_id = candidates$proposed_family_id,
      log_bf = values$log_bf,
      loglik = values$loglik,
      paternal_half_sib_loglik = values$paternal_half_sib_loglik,
      maternal_half_sib_loglik = values$maternal_half_sib_loglik,
      effective = values$effective,
      relationship_effective = values$relationship_effective,
      conflict = values$conflict,
      conflict_effective = values$conflict_effective,
      stringsAsFactors = FALSE
    )
    blocks[[position]] <- data.frame(
      test_id = rep(test_id, nrow(scan$blocks)),
      scan$blocks,
      stringsAsFactors = FALSE
    )
  }
  results <- do.call(rbind, results)
  blocks <- do.call(rbind, blocks)
  rownames(results) <- NULL
  rownames(blocks) <- NULL
  list(
    results = results,
    blocks = blocks,
    backend_used = backend_used,
    cross_block_bytes = budget,
    n_tasks = nrow(tasks),
    n_block_calls = as.integer(n_block_calls)
  )
}

# ============================================================================
# Runtime omission verification (design section 4.6.5.1, sixth layer)
# ============================================================================
#
# A parent the first round left out is unverified, never genetically excluded.
# Before a screened verdict can be published, every legal pair that was not
# fully scored needs an upper bound on its formal BF score. The bound follows
# the design's per-marker envelope. With the observed parent's posterior
# `q_p,m` and the observed child genotype `o`:
#
#   v_p,m(b;o) = sum_a q_p,m(a) L_m(o|a,b)
#   u_p,m(o)   = max_b v_p,m(b;o)
#
# The other parent's posterior `q_d` is non-negative with unit sum, so every
# pairing has `p_pd,m(o) <= u_p,m(o)`. The kernel adds a marker's contribution
# only when that family marker is informative, hence
# `max(0, log[u_p,m(o)/b_m(o)])` is a safe contribution bound for every
# pairing. When the parent is observed at the marker and `u` is provably below
# the background by the kernel's own informative tolerance, the marker is
# informative for every pairing, so the unclipped negative log ratio is a
# valid and tighter bound. The transmission array is symmetric in sire and
# dam, so one bound serves both roles for the same parent.
#
# The bound is a finite-precision calculation, not an interval proof. Each
# marker carries an outward allowance of `64 eps (1 + |value|)`; background
# zero or a non-finite bound is never treated as exclusion. Because no error
# envelope covers the parent posterior, the matrix products, the background,
# the logarithms and the marker-sequence accumulation, the bound is used only
# to order expansion work. A formal certificate still requires every legal
# pair to be scored: `.x_verify_one()` keeps `certified` false while
# `n_unscored > 0`, whatever the bound says.

.x_bound_kappa <- 64 * .Machine$double.eps

.x_bound_margin <- function(value) {
  64 * .Machine$double.eps * (1 + abs(value))
}

.x_parent_posterior <- function(prior, emission) {
  posterior <- sweep(emission, 1L, prior, "*")
  sweep(posterior, 2L, colSums(posterior), "/")
}

# One marker's contribution bound for every parent and every child genotype.
# `q` is the parent's posterior matrix (parents x 3), `observed` says which
# parents have their own genotype observed at this marker, and `background` is
# the formal background probability vector (one value per child genotype).
.x_bound_marker <- function(q, emission, transmission, background,
                                 observed) {
  n_parent <- nrow(q)
  out <- matrix(NA_real_, nrow = n_parent, ncol = 3L)
  for (o in 0:2) {
    likelihood <- .offspring_obs_prob(transmission, emission, o)
    pairing <- q %*% likelihood
    best <- pairing[
      cbind(seq_len(n_parent), max.col(pairing, ties.method = "first"))
    ]
    log_ratio <- log(best) - log(background[[o + 1L]])
    value <- pmax(0, log_ratio)
    tight <- observed & is.finite(best) & best > 0 &
      is.finite(background[[o + 1L]]) &
      background[[o + 1L]] > 0 &
      best < background[[o + 1L]] - .x_bound_kappa
    value[tight] <- log_ratio[tight]
    invalid <- !is.finite(best) | best <= 0
    value[invalid] <- NA_real_
    out[, o + 1L] <- value + .x_bound_margin(value)
  }
  out
}

# The bound matrix for one batch of test individuals (tests x parents). The
# accumulator starts at zero and each observed marker adds its bound; a parent
# whose marker-level bound cannot be proven keeps NA from that marker onward.
.x_bound_block <- function(genotype, parent_ids, test_ids, error_rate,
                                population_af) {
  n_test <- length(test_ids)
  n_parent <- length(parent_ids)
  bound <- matrix(
    0,
    nrow = n_test, ncol = n_parent,
    dimnames = list(test_ids, parent_ids)
  )
  if (n_test == 0L || n_parent == 0L) {
    return(bound)
  }
  parent_genotype <- genotype[parent_ids, , drop = FALSE]
  test_genotype <- genotype[test_ids, , drop = FALSE]
  transmission <- .transmission_array()
  for (marker in seq_len(ncol(genotype))) {
    emission <- .genotype_emission(error_rate[[marker]])
    prior <- .hwe_probs(population_af[[marker]])
    background <- as.numeric(prior %*% emission)
    child <- test_genotype[, marker]
    observed_child <- !is.na(child)
    if (!any(observed_child)) {
      next
    }
    if (any(!is.finite(background)) || any(background <= 0)) {
      bound[observed_child, ] <- NA_real_
      next
    }
    posterior <- .x_parent_posterior(prior, emission)
    parent_obs <- parent_genotype[, marker]
    observed <- !is.na(parent_obs)
    q <- matrix(prior, nrow = n_parent, ncol = 3L, byrow = TRUE)
    if (any(observed)) {
      q[observed, ] <- t(posterior[, parent_obs[observed] + 1L, drop = FALSE])
    }
    contribution <- .x_bound_marker(
      q, emission, transmission, background, observed
    )
    for (o in 0:2) {
      index <- which(observed_child & child == o)
      if (length(index) == 0L) {
        next
      }
      bound[index, ] <- bound[index, , drop = FALSE] +
        rep(contribution[, o + 1L], each = length(index))
    }
  }
  bound
}

# Full-matrix wrapper for tests and direct callers. The production path bounds
# one batch at a time and never holds the whole tests-by-parents rectangle.
.x_parent_bounds <- function(genotype, parent_ids, test_ids, error_rate,
                                  population_af) {
  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  population_af <- .population_af(genotype, population_af)
  .x_bound_block(
    genotype,
    parent_ids,
    test_ids,
    error_rate,
    population_af
  )
}

# How many role-compatible partners each pool member still has after the
# same-individual and registered pairs are removed. A parent with zero legal
# partners never enters an omitted combination and must not keep a test from
# being certified.
.x_legal_partners <- function(sire_ids, dam_ids, registered = NULL) {
  registered <- .x_registered_table(registered)
  in_pools <- registered$sire_id %in% sire_ids &
    registered$dam_id %in% dam_ids &
    registered$sire_id != registered$dam_id
  pairs <- registered[in_pools, , drop = FALSE]
  n_dam <- vapply(sire_ids, function(id) {
    length(dam_ids) - as.integer(id %in% dam_ids) - sum(pairs$sire_id == id)
  }, integer(1))
  n_sire <- vapply(dam_ids, function(id) {
    length(sire_ids) - as.integer(id %in% sire_ids) - sum(pairs$dam_id == id)
  }, integer(1))
  list(
    dam = stats::setNames(n_dam, sire_ids),
    sire = stats::setNames(n_sire, dam_ids)
  )
}

# The expansion order is frozen: an omitted parent that cannot be bounded
# ranks first, then the highest bound, with pool order breaking ties. These
# are workload and ordering rules, registered in the call record.
.x_verify_defaults <- list(expand = 4L, max_rounds = 4L, max_pairs = 100000)

.x_verify_settings <- function(expand = NULL, max_rounds = NULL,
                                    max_pairs = NULL) {
  if (is.null(expand)) {
    expand <- getOption(.pkg_opt("x_expand"), .x_verify_defaults$expand)
  }
  if (is.null(max_rounds)) {
    max_rounds <- getOption(
      .pkg_opt("x_expand_rounds"),
      .x_verify_defaults$max_rounds
    )
  }
  if (is.null(max_pairs)) {
    max_pairs <- getOption(
      .pkg_opt("x_expand_pairs"),
      .x_verify_defaults$max_pairs
    )
  }
  checkmate::assert_count(expand)
  checkmate::assert_count(max_rounds)
  checkmate::assert_number(max_pairs, lower = 0)
  list(
    expand = as.integer(expand),
    max_rounds = as.integer(max_rounds),
    max_pairs = as.numeric(max_pairs)
  )
}

.x_verify_empty <- function() {
  data.frame(
    test_id = character(0),
    n_legal_universe = numeric(0),
    n_scored = integer(0),
    n_unscored = numeric(0),
    n_open_sire = integer(0),
    n_open_dam = integer(0),
    n_unboundable_open = integer(0),
    n_observed_markers = integer(0),
    top_sire_id = character(0),
    top_dam_id = character(0),
    top_log_bf = numeric(0),
    second_log_bf = numeric(0),
    omitted_upper_log_bf = numeric(0),
    pair_gap_exact_log_bf = numeric(0),
    pair_gap_lower_log_bf = numeric(0),
    multiplicity_denominator = numeric(0),
    multiplicity_penalty = numeric(0),
    corrected_lower_log_bf = numeric(0),
    corrected_upper_log_bf = numeric(0),
    exact = logical(0),
    top1_proven = logical(0),
    pass_proven = logical(0),
    fail_proven = logical(0),
    certified = logical(0),
    needs_expansion = logical(0),
    terminal_reason = character(0),
    posterior_top1 = numeric(0),
    posterior_unknown = numeric(0),
    posterior_status = character(0),
    stringsAsFactors = FALSE
  )
}

# The penalty the chosen correction puts on a pair gap. The denominator is
# always the legal universe C0; `"none"` keeps C0 in the record but enters no
# penalty into the bound, exactly as the decision layer does.
.x_multiplicity_penalty <- function(c0, multiplicity_correction) {
  if (!identical(multiplicity_correction, "log_n")) {
    return(0)
  }
  if (is.finite(c0) && c0 > 0) log(c0) else NA_real_
}

# `bound_open_sire` / `bound_open_dam` are the omission bounds of the parents
# that still have at least one unscored legal pair, not the parents that never
# appeared in a scored row. After a budget truncation a parent can have scored
# rows and still leave partners unscored; every unscored pair has an open
# parent on at least one side, so the maximum over the open parents covers
# every missing combination (design section 4.6.5.1, sixth layer).
.x_verify_one <- function(values, sire_id, dam_id, bound_open_sire,
                               bound_open_dam, c0, n_observed, tau_pair_gap,
                               multiplicity_correction = "log_n") {
  present <- !is.na(values)
  if (any(present)) {
    winner <- which.max(ifelse(present, values, -Inf))
    top_value <- values[[winner]]
    top_sire <- sire_id[[winner]]
    top_dam <- dam_id[[winner]]
    ordered <- sort(values[present], decreasing = TRUE)
    second_value <- if (length(ordered) >= 2L) ordered[[2L]] else -Inf
  } else {
    top_value <- NA_real_
    top_sire <- NA_character_
    top_dam <- NA_character_
    second_value <- -Inf
  }
  n_open_sire <- length(bound_open_sire)
  n_open_dam <- length(bound_open_dam)
  n_unboundable <- sum(is.na(bound_open_sire)) + sum(is.na(bound_open_dam))
  all_bounds <- c(bound_open_sire, bound_open_dam)
  omitted_upper <- if (length(all_bounds) == 0L) {
    -Inf
  } else if (anyNA(all_bounds)) {
    Inf
  } else {
    max(all_bounds)
  }
  n_scored <- length(values)
  n_unscored <- c0 - n_scored
  # The published pair gap and this table's corrected bound must use one
  # penalty; see `.x_multiplicity_penalty()`.
  penalty <- .x_multiplicity_penalty(c0, multiplicity_correction)
  no_universe <- isTRUE(c0 == 0)
  # A formal certificate needs an exact scan. The omission bound ranks the
  # expansion work; it does not carry the error envelope the frozen design
  # requires, so it cannot stand in for a scored pair (design section
  # 4.6.5.4, "important limitation").
  exact <- n_unscored == 0 && (no_universe || is.finite(penalty))
  top1_proven <- exact && !is.na(top_value)
  gap_exact <- if (is.na(top_value)) NA_real_ else top_value - second_value
  gap_lower <- if (is.na(top_value)) {
    NA_real_
  } else {
    top_value - max(second_value, omitted_upper)
  }
  corrected_lower <- gap_lower - penalty
  corrected_upper <- gap_exact - penalty
  pass_proven <- exact && !no_universe && !is.na(corrected_upper) &&
    corrected_upper >= tau_pair_gap
  fail_proven <- exact && !no_universe && !pass_proven
  certified <- exact
  terminal_reason <- ""
  if (n_observed == 0L) {
    terminal_reason <- "no_observed_markers"
  } else if (n_scored == 0L && n_unscored > 0) {
    # The screen can retain no pair while the legal universe is non-empty
    # (for example a top-1 retention with the expansion budget at zero). No
    # score exists to test, so this is an empty search, not a non-finite one.
    terminal_reason <- "no_retained_pair"
  } else if (!any(present)) {
    terminal_reason <- "score_not_finite"
  }
  data.frame(
    test_id = NA_character_,
    n_legal_universe = as.numeric(c0),
    n_scored = as.integer(n_scored),
    n_unscored = as.numeric(n_unscored),
    n_open_sire = as.integer(n_open_sire),
    n_open_dam = as.integer(n_open_dam),
    n_unboundable_open = as.integer(n_unboundable),
    n_observed_markers = as.integer(n_observed),
    top_sire_id = top_sire,
    top_dam_id = top_dam,
    top_log_bf = top_value,
    second_log_bf = second_value,
    omitted_upper_log_bf = omitted_upper,
    pair_gap_exact_log_bf = gap_exact,
    pair_gap_lower_log_bf = gap_lower,
    multiplicity_denominator = as.numeric(c0),
    multiplicity_penalty = penalty,
    corrected_lower_log_bf = corrected_lower,
    corrected_upper_log_bf = corrected_upper,
    exact = exact,
    top1_proven = top1_proven,
    pass_proven = pass_proven,
    fail_proven = fail_proven,
    certified = certified,
    needs_expansion = !certified && !nzchar(terminal_reason),
    terminal_reason = terminal_reason,
    # The full-universe posterior needs every legal pair; a screened call
    # cannot form it, so the field stays uncomputed instead of being
    # renormalized over the retained pairs.
    posterior_top1 = NA_real_,
    posterior_unknown = NA_real_,
    posterior_status = "not_computed_scope_screened",
    stringsAsFactors = FALSE
  )
}

.x_rank_omitted <- function(ids, values, parent_ids, expand) {
  if (length(ids) == 0L) {
    return(data.frame(
      parent_id = character(0),
      bound = numeric(0),
      stringsAsFactors = FALSE
    ))
  }
  key <- ifelse(is.na(values), Inf, values)
  ordering <- order(-key, match(ids, parent_ids), method = "radix")
  take <- ordering[seq_len(min(expand, length(ordering)))]
  data.frame(
    parent_id = ids[take],
    bound = unname(values[take]),
    stringsAsFactors = FALSE
  )
}

# One batch of the omission check. `results` holds the scored rows for this
# batch only; `coverage` is the matching slice of the legal-universe table.
# A parent is open when it still has an unscored legal partner. Comparing the
# number of scored rows with the legal-partner count catches the case the
# earlier "never appeared" test missed: a parent can appear in some scored
# pairs while other pairs of that same parent were cut by the pair budget.
.x_verify_block <- function(bound, results, coverage, sire_ids, dam_ids,
                                 legal, tau_pair_gap, observed_markers, expand,
                                 parent_ids,
                                 multiplicity_correction = "log_n") {
  test_ids <- coverage$test_id
  rows_by_test <- split(
    seq_len(nrow(results)),
    factor(results$test_id, levels = test_ids)
  )
  n_sire <- length(sire_ids)
  n_dam <- length(dam_ids)
  tables <- vector("list", length(test_ids))
  ranked_sire <- vector("list", length(test_ids))
  ranked_dam <- vector("list", length(test_ids))
  for (position in seq_along(test_ids)) {
    rows <- rows_by_test[[position]]
    scored_sire <- tabulate(
      as.integer(factor(results$sire_id[rows], levels = sire_ids)),
      nbins = n_sire
    )
    scored_dam <- tabulate(
      as.integer(factor(results$dam_id[rows], levels = dam_ids)),
      nbins = n_dam
    )
    open_sire <- sire_ids[legal$dam[sire_ids] > scored_sire]
    open_dam <- dam_ids[legal$sire[dam_ids] > scored_dam]
    bound_sire <- bound[position, open_sire]
    bound_dam <- bound[position, open_dam]
    table <- .x_verify_one(
      values = results$log_bf[rows],
      sire_id = results$sire_id[rows],
      dam_id = results$dam_id[rows],
      bound_open_sire = bound_sire,
      bound_open_dam = bound_dam,
      c0 = coverage$n_legal_universe[[position]],
      n_observed = observed_markers[[position]],
      tau_pair_gap = tau_pair_gap,
      multiplicity_correction = multiplicity_correction
    )
    table$test_id <- test_ids[[position]]
    tables[[position]] <- table
    ranked_sire[[position]] <- .x_rank_omitted(
      open_sire, bound_sire, parent_ids, expand
    )
    ranked_dam[[position]] <- .x_rank_omitted(
      open_dam, bound_dam, parent_ids, expand
    )
  }
  list(
    table = do.call(rbind, tables),
    ranked_sire = ranked_sire,
    ranked_dam = ranked_dam
  )
}

# The omission check over every test, one bound batch at a time. Returns the
# per-test record plus the frozen expansion ranking for the next round.
.x_verify_omissions <- function(genotype, parent_ids, scored, coverage,
                                     sire_ids, dam_ids, error_rate,
                                     population_af, registered = NULL,
                                     tau_pair_gap = log(10),
                                     observed_markers = NULL, expand = 4L,
                                     batch = 512L,
                                     multiplicity_correction = "log_n") {
  test_ids <- coverage$test_id
  checkmate::assert_count(batch, positive = TRUE)
  if (nrow(coverage) == 0L) {
    return(list(
      table = .x_verify_empty(),
      ranked_sire = list(),
      ranked_dam = list()
    ))
  }
  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  population_af <- .population_af(genotype, population_af)
  legal <- .x_legal_partners(sire_ids, dam_ids, registered)
  if (is.null(observed_markers)) {
    observed_markers <- unname(rowSums(!is.na(
      genotype[test_ids, , drop = FALSE]
    )))
  }
  starts <- seq.int(1L, length(test_ids), by = batch)
  tables <- vector("list", length(starts))
  ranked_sire <- vector("list", length(test_ids))
  ranked_dam <- vector("list", length(test_ids))
  for (part in seq_along(starts)) {
    index <- seq.int(
      starts[[part]],
      min(starts[[part]] + batch - 1L, length(test_ids))
    )
    bound <- .x_bound_block(
      genotype,
      parent_ids,
      test_ids[index],
      error_rate,
      population_af
    )
    inside <- scored$results$test_id %in% test_ids[index]
    piece <- .x_verify_block(
      bound = bound,
      results = scored$results[inside, , drop = FALSE],
      coverage = coverage[index, , drop = FALSE],
      sire_ids = sire_ids,
      dam_ids = dam_ids,
      legal = legal,
      tau_pair_gap = tau_pair_gap,
      observed_markers = observed_markers[index],
      expand = expand,
      parent_ids = parent_ids,
      multiplicity_correction = multiplicity_correction
    )
    tables[[part]] <- piece$table
    ranked_sire[index] <- piece$ranked_sire
    ranked_dam[index] <- piece$ranked_dam
  }
  list(
    table = do.call(rbind, tables),
    ranked_sire = ranked_sire,
    ranked_dam = ranked_dam
  )
}

# Build the next expansion round. Each test that still needs verification
# promotes the highest-bound omitted parents on each side, then plans every
# pair those parents can form that has not been scored yet. The union of all
# individuals' candidates is never formed: tasks stay per test individual.
.x_expand_plan <- function(verification, retained_sire, retained_dam,
                                test_ids, sire_ids, dam_ids, registered,
                                results, expand) {
  registered_key <- .x_registered_table(registered)$key
  if (expand == 0L) {
    return(list(
      tasks = .x_task_empty(),
      additions = data.frame(
        test_id = character(0),
        role = character(0),
        parent_id = character(0),
        bound = numeric(0),
        round = integer(0),
        stringsAsFactors = FALSE
      ),
      retained_sire = retained_sire,
      retained_dam = retained_dam
    ))
  }
  needs <- which(verification$table$needs_expansion)
  rows_by_test <- split(
    seq_len(nrow(results)),
    factor(results$test_id, levels = test_ids)
  )
  task_rows <- vector("list", length(needs))
  addition_rows <- vector("list", length(needs) * 2L)
  for (position in seq_along(needs)) {
    test_position <- needs[[position]]
    test_id <- test_ids[[test_position]]
    add_sire <- verification$ranked_sire[[test_position]]
    add_dam <- verification$ranked_dam[[test_position]]
    new_sire <- sire_ids[
      sire_ids %in% c(retained_sire[[test_position]], add_sire$parent_id)
    ]
    new_dam <- dam_ids[
      dam_ids %in% c(retained_dam[[test_position]], add_dam$parent_id)
    ]
    retained_sire[[test_position]] <- new_sire
    retained_dam[[test_position]] <- new_dam
    pairs <- expand.grid(
      sire_id = new_sire,
      dam_id = new_dam,
      stringsAsFactors = FALSE
    )
    key <- .reg_parent_pair_key(pairs$sire_id, pairs$dam_id)
    same <- pairs$sire_id == pairs$dam_id
    registered_pair <- !same & key %in% registered_key
    current <- results[rows_by_test[[test_position]], , drop = FALSE]
    current_key <- .reg_parent_pair_key(current$sire_id, current$dam_id)
    keep <- !same & !registered_pair & !(key %in% current_key)
    task_rows[[position]] <- data.frame(
      test_id = rep(test_id, sum(keep)),
      sire_id = pairs$sire_id[keep],
      dam_id = pairs$dam_id[keep],
      proposed_family_id = paste0("VIRTUAL:", key)[keep],
      stringsAsFactors = FALSE
    )
    addition_rows[[2L * position - 1L]] <- data.frame(
      test_id = rep(test_id, nrow(add_sire)),
      role = rep("sire", nrow(add_sire)),
      parent_id = add_sire$parent_id,
      bound = add_sire$bound,
      stringsAsFactors = FALSE
    )
    addition_rows[[2L * position]] <- data.frame(
      test_id = rep(test_id, nrow(add_dam)),
      role = rep("dam", nrow(add_dam)),
      parent_id = add_dam$parent_id,
      bound = add_dam$bound,
      stringsAsFactors = FALSE
    )
  }
  list(
    tasks = do.call(rbind, task_rows),
    additions = do.call(rbind, addition_rows),
    retained_sire = retained_sire,
    retained_dam = retained_dam
  )
}

.x_merge_scored <- function(scored, extra) {
  if (extra$n_tasks == 0L) {
    return(scored)
  }
  if (!identical(scored$backend_used, extra$backend_used)) {
    cli::cli_abort("The expansion round used a different kernel.")
  }
  scored$results <- rbind(scored$results, extra$results)
  scored$blocks <- rbind(scored$blocks, extra$blocks)
  rownames(scored$results) <- NULL
  rownames(scored$blocks) <- NULL
  scored$n_tasks <- nrow(scored$results)
  scored$n_block_calls <- scored$n_block_calls + extra$n_block_calls
  scored
}

# The retained sets come from the screen, not from the scored tasks: a
# retained parent whose every pair is registered or same-ID has no scored row
# but still belongs to its test's retained set.
.x_initial_retained <- function(retained, test_ids, pool, role) {
  rows <- retained[retained$role == role, , drop = FALSE]
  lapply(test_ids, function(test_id) {
    ids <- rows$parent_id[rows$test_id == test_id]
    pool[pool %in% ids]
  })
}

# The two layers together: rank the parent pools on the full marker set, keep
# the loose first-round band, form one sparse task set per individual, score
# exactly those tasks, then verify the omitted combinations against the
# formal bound. A test whose omitted combinations can still change the verdict
# is expanded along the frozen order; when the registered workload limit is
# used up the test is marked `x_pair_gap_incomplete` instead of being
# certified.
.x_sparse_scan <- function(genotype, sire_ids, dam_ids, test_ids,
                                error_rate, population_af,
                                backend = c("auto", "R", "cpp"),
                                n_cores = 1L,
                                settings = .x_screen_settings(),
                                verify_settings = .x_verify_settings(),
                                tau_pair_gap = log(10),
                                registered = NULL,
                                reserved = character(),
                                cross_block_bytes = NULL,
                                skip_conflict = FALSE,
                                multiplicity_correction = "log_n") {
  backend <- match.arg(backend)
  checkmate::assert_number(tau_pair_gap, finite = FALSE)
  test_ids <- as.character(test_ids)
  sire_ids <- as.character(sire_ids)
  dam_ids <- as.character(dam_ids)
  screen <- .x_screen(
    genotype = genotype,
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    n_cores = n_cores,
    settings = settings,
    reserved = reserved
  )
  plan <- .x_pair_tasks(
    retained = screen$retained,
    test_ids = test_ids,
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    registered = registered
  )
  scored <- .x_score_tasks(
    genotype = genotype,
    tasks = plan$tasks,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    cross_block_bytes = cross_block_bytes,
    skip_conflict = skip_conflict,
    n_cores = n_cores
  )
  parent_ids <- unique(c(sire_ids, dam_ids))
  observed_markers <- unname(rowSums(!is.na(
    genotype[test_ids, , drop = FALSE]
  )))
  verification <- .x_verify_omissions(
    genotype = genotype,
    parent_ids = parent_ids,
    scored = scored,
    coverage = plan$coverage,
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    error_rate = error_rate,
    population_af = population_af,
    registered = registered,
    tau_pair_gap = tau_pair_gap,
    observed_markers = observed_markers,
    expand = verify_settings$expand,
    multiplicity_correction = multiplicity_correction
  )
  retained_sire <- .x_initial_retained(
    screen$retained,
    test_ids,
    sire_ids,
    "sire"
  )
  retained_dam <- .x_initial_retained(
    screen$retained,
    test_ids,
    dam_ids,
    "dam"
  )
  tasks <- plan$tasks
  expanded <- list()
  used_pairs <- 0
  rounds <- 0L
  while (rounds < verify_settings$max_rounds &&
    used_pairs < verify_settings$max_pairs &&
    any(verification$table$needs_expansion)) {
    expansion <- .x_expand_plan(
      verification = verification,
      retained_sire = retained_sire,
      retained_dam = retained_dam,
      test_ids = test_ids,
      sire_ids = sire_ids,
      dam_ids = dam_ids,
      registered = registered,
      results = scored$results,
      expand = verify_settings$expand
    )
    if (nrow(expansion$tasks) == 0L) {
      break
    }
    retained_sire <- expansion$retained_sire
    retained_dam <- expansion$retained_dam
    remaining <- verify_settings$max_pairs - used_pairs
    new_tasks <- expansion$tasks
    if (nrow(new_tasks) > remaining) {
      new_tasks <- new_tasks[seq_len(remaining), , drop = FALSE]
    }
    extra <- .x_score_tasks(
      genotype = genotype,
      tasks = new_tasks,
      error_rate = error_rate,
      population_af = population_af,
      backend = backend,
      cross_block_bytes = cross_block_bytes,
      skip_conflict = skip_conflict,
      n_cores = n_cores
    )
    scored <- .x_merge_scored(scored, extra)
    tasks <- rbind(tasks, new_tasks)
    rownames(tasks) <- NULL
    used_pairs <- used_pairs + nrow(new_tasks)
    rounds <- rounds + 1L
    expansion$additions$round <- rounds
    expanded[[length(expanded) + 1L]] <- expansion$additions
    verification <- .x_verify_omissions(
      genotype = genotype,
      parent_ids = parent_ids,
      scored = scored,
      coverage = plan$coverage,
      sire_ids = sire_ids,
      dam_ids = dam_ids,
      error_rate = error_rate,
      population_af = population_af,
      registered = registered,
      tau_pair_gap = tau_pair_gap,
      observed_markers = observed_markers,
      expand = verify_settings$expand,
      multiplicity_correction = multiplicity_correction
    )
  }
  counts <- table(factor(
    scored$results$test_id,
    levels = plan$coverage$test_id
  ))
  plan$coverage$n_scored <- as.integer(counts)
  table <- verification$table
  remaining <- verify_settings$max_pairs - used_pairs
  # The certificate is about the pair gap, not about top-1 coverage: a row can
  # be covered (top-1 proven) while the gap stays uncertified. The published
  # `x_search_incomplete` is the coverage quantity, so the internal column
  # carries its own name to keep the two from being read as one.
  table$x_pair_gap_incomplete <- !table$certified
  table$incomplete_reason <- "certified"
  terminal <- !table$certified & !table$needs_expansion
  table$incomplete_reason[terminal] <- table$terminal_reason[terminal]
  open <- !table$certified & table$needs_expansion
  table$incomplete_reason[open & remaining <= 0] <- "budget_exhausted"
  table$incomplete_reason[
    open & remaining > 0 & verify_settings$expand == 0L
  ] <- "expansion_disabled"
  table$incomplete_reason[
    open & remaining > 0 & verify_settings$expand > 0L &
      rounds >= verify_settings$max_rounds
  ] <- "round_limit"
  table$incomplete_reason[
    open & remaining > 0 & verify_settings$expand > 0L &
      rounds < verify_settings$max_rounds
  ] <- "no_omitted_parent"
  list(
    screen = screen,
    tasks = tasks,
    coverage = plan$coverage,
    scored = scored,
    verification = table,
    expanded = if (length(expanded) == 0L) {
      data.frame(
        test_id = character(0),
        role = character(0),
        parent_id = character(0),
        bound = numeric(0),
        round = integer(0),
        stringsAsFactors = FALSE
      )
    } else {
      do.call(rbind, expanded)
    },
    params = list(
      tau_pair_gap = tau_pair_gap,
      multiplicity_correction = multiplicity_correction,
      expand = verify_settings$expand,
      max_rounds = verify_settings$max_rounds,
      max_pairs = verify_settings$max_pairs,
      rounds_used = rounds,
      pairs_expanded = used_pairs,
      posterior_status = "not_computed_scope_screened"
    )
  )
}

# ============================================================================
# Assembly into the cross-competition object (design section 4.6.5.5)
# ============================================================================
#
# The scan leaves a sparse (test, pair) table. Everything downstream of the
# cross setup reads the same object contract the bounded layout uses: a
# candidate table with one row per X node, a per-test state holding the top
# slots, and the registered-family alternative. The screened object adds the
# verification table and marks itself, so a reader can tell a limited-range
# result from a full one without consulting the option.

# Published with every screened result. It names the frozen legal-universe
# rule, not the implementation: bump it when the definition of the legal
# universe or the screen changes, never when only the code changes.
.x_scope_rule_version <- "4.6.5.1-v1"

# Role-compatible registered pairs. A record with one side missing cannot have
# produced a candidate and is skipped.
.x_registered_pairs <- function(parent_entries) {
  empty <- data.frame(
    sire_id = character(0),
    dam_id = character(0),
    stringsAsFactors = FALSE
  )
  if (is.null(parent_entries) || length(parent_entries) == 0L) {
    return(empty)
  }
  field <- function(parent, name) {
    value <- parent[[name]]
    if (length(value) == 1L && !is.na(value) &&
      nzchar(as.character(value))) {
      as.character(value)
    } else {
      NA_character_
    }
  }
  sire_id <- vapply(parent_entries, field, character(1), name = "sire_id")
  dam_id <- vapply(parent_entries, field, character(1), name = "dam_id")
  keep <- !is.na(sire_id) & !is.na(dam_id)
  data.frame(
    sire_id = sire_id[keep],
    dam_id = dam_id[keep],
    stringsAsFactors = FALSE
  )
}

# Pool members that still have at least one legal partner. A parent whose every
# role-compatible partner is itself or registered never enters an X
# combination, so a family sharing that parent cannot be moved by the scan.
.x_legal_parent_sets <- function(sire_ids, dam_ids, registered) {
  partners <- .x_legal_partners(sire_ids, dam_ids, registered)
  list(
    sire = names(partners$dam)[partners$dam > 0L],
    dam = names(partners$sire)[partners$sire > 0L]
  )
}

# The screened candidate table names exactly the pairs scored for at least one
# test, in the full layout's dam-major order (the order its unfiltered cross
# join produces): dam pool order first, sire pool order inside each dam. The
# column names and order are those of `.reg_cross_candidates()`.
.x_screened_candidates <- function(pool, scored) {
  empty <- .empty_cross_candidates()
  if (nrow(scored) == 0L) {
    return(empty)
  }
  sires <- .complete_parent_fields(
    pool[pool$role == "sire", , drop = FALSE]
  )
  dams <- .complete_parent_fields(
    pool[pool$role == "dam", , drop = FALSE]
  )
  pairs <- scored[!duplicated(scored$proposed_family_id), , drop = FALSE]
  sire_index <- match(pairs$sire_id, sires$parent_id)
  dam_index <- match(pairs$dam_id, dams$parent_id)
  keep <- !is.na(sire_index) & !is.na(dam_index)
  pairs <- pairs[keep, , drop = FALSE]
  sire_index <- sire_index[keep]
  dam_index <- dam_index[keep]
  ordering <- order(dam_index, sire_index, method = "radix")
  sire_index <- sire_index[ordering]
  dam_index <- dam_index[ordering]
  data.frame(
    proposed_family_id = pairs$proposed_family_id[ordering],
    sire_id = pairs$sire_id[ordering],
    dam_id = pairs$dam_id[ordering],
    sire_source_family_ids = sires$source_family_ids[sire_index],
    dam_source_family_ids = dams$source_family_ids[dam_index],
    sire_source_statuses = sires$source_statuses[sire_index],
    dam_source_statuses = dams$source_statuses[dam_index],
    sire_reference_class = sires$reference_class[sire_index],
    dam_reference_class = dams$reference_class[dam_index],
    candidate_reference_class = .cross_candidate_class(
      sires$reference_class[sire_index],
      dams$reference_class[dam_index]
    ),
    stringsAsFactors = FALSE
  )
}

# One row's extreme: the winning pair's own global index is recorded, because
# the pair list is not a contiguous slice of a shared candidate order.
.x_extreme_row <- function(values, index, previous_max,
                                previous_candidate) {
  present <- !is.na(values)
  filled <- values
  filled[!present] <- -Inf
  winner <- which.max(filled)
  value <- if (any(present)) filled[[winner]] else -Inf
  take <- is.na(previous_candidate) || value > previous_max
  list(
    max = if (take) value else previous_max,
    candidate = if (take) index[[winner]] else previous_candidate
  )
}

# One test's scored pairs folded into its state row. This is
# `.cross_state_absorb()` for a individual whose pair list is not a
# contiguous slice of a shared candidate order: the pairs arrive in ascending
# global index, so every tie rule of the block absorber (earliest candidate
# wins) is reproduced exactly, but each extremum records its own index instead
# of an offset.
.x_state_absorb_rows <- function(state, row, index, log_bf, loglik,
                                      phs, mhs, effective,
                                      relationship_effective, conflict,
                                      conflict_effective) {
  slots <- state$top_k
  old_candidate <- state$slot_candidate[row, ]
  old_score <- state$slot_score[row, ]
  old_log_bf <- state$slot_log_bf[row, ]
  old_loglik <- state$slot_loglik[row, ]
  old_conflict <- state$slot_conflict[row, ]
  old_effective <- state$slot_effective[row, ]
  old_rel_effective <- state$slot_relationship_effective[row, ]
  old_conf_effective <- state$slot_conflict_effective[row, ]
  keep <- which(!is.na(old_candidate))
  # Ranking uses the raw `log_bf`; the stored slot score applies the X prior
  # odds, exactly as the block absorber does.
  scores <- c(old_score[keep], log_bf)
  ids <- c(state$x_ids[old_candidate[keep]], state$x_ids[index])
  order_index <- .rank_family_indices(scores, ids)
  keep_n <- min(slots, length(order_index))
  position <- order_index[seq_len(keep_n)]
  candidates <- c(old_candidate[keep], index)
  empty <- seq_len(slots)
  state$slot_candidate[row, empty] <- NA
  state$slot_score[row, empty] <- NA
  state$slot_log_bf[row, empty] <- NA
  state$slot_loglik[row, empty] <- NA
  state$slot_conflict[row, empty] <- NA
  state$slot_effective[row, empty] <- NA
  state$slot_relationship_effective[row, empty] <- NA
  state$slot_conflict_effective[row, empty] <- NA
  if (keep_n > 0L) {
    filled <- seq_len(keep_n)
    state$slot_candidate[row, filled] <- candidates[position]
    state$slot_score[row, filled] <- scores[position]
    state$slot_log_bf[row, filled] <-
      c(old_log_bf[keep], log_bf)[position]
    state$slot_loglik[row, filled] <-
      c(old_loglik[keep], loglik)[position]
    state$slot_conflict[row, filled] <-
      c(old_conflict[keep], conflict)[position]
    state$slot_effective[row, filled] <-
      c(old_effective[keep], effective)[position]
    state$slot_relationship_effective[row, filled] <-
      c(old_rel_effective[keep], relationship_effective)[position]
    state$slot_conflict_effective[row, filled] <-
      c(old_conf_effective[keep], conflict_effective)[position]
  }
  state$n_filled[[row]] <- keep_n

  summary <- .column_top_second(log_bf)
  state$n_valid[[row]] <- state$n_valid[[row]] + summary$n_valid
  finite <- log_bf[is.finite(log_bf)]
  if (length(finite) > 0L) {
    state$finite_max[[row]] <- max(state$finite_max[[row]], finite)
  }
  top <- .cross_top_two(
    matrix(log_bf, nrow = 1L),
    index,
    list(
      first = state$first[[row]],
      first_index = state$first_candidate[[row]],
      second = state$second[[row]],
      second_index = state$second_candidate[[row]]
    )
  )
  state$first[[row]] <- top$first
  state$first_candidate[[row]] <- top$first_index
  state$second[[row]] <- top$second
  state$second_candidate[[row]] <- top$second_index

  phs_piece <- .x_extreme_row(
    phs, index, state$phs_max[[row]], state$phs_candidate[[row]]
  )
  state$phs_max[[row]] <- phs_piece$max
  state$phs_candidate[[row]] <- phs_piece$candidate
  # Counts are integer-valued doubles, matching the block absorber's
  # `rowSums()` type so the assembled state stays identical field for field.
  state$phs_count[[row]] <-
    state$phs_count[[row]] + as.double(sum(!is.na(phs)))
  mhs_piece <- .x_extreme_row(
    mhs, index, state$mhs_max[[row]], state$mhs_candidate[[row]]
  )
  state$mhs_max[[row]] <- mhs_piece$max
  state$mhs_candidate[[row]] <- mhs_piece$candidate
  state$mhs_count[[row]] <-
    state$mhs_count[[row]] + as.double(sum(!is.na(mhs)))
  fs <- .cross_top_two(
    matrix(loglik, nrow = 1L),
    index,
    list(
      first = state$fs_max[[row]],
      first_index = state$fs_candidate[[row]],
      second = state$fs_second[[row]],
      second_index = state$fs_second_candidate[[row]]
    )
  )
  state$fs_max[[row]] <- fs$first
  state$fs_candidate[[row]] <- fs$first_index
  state$fs_second[[row]] <- fs$second
  state$fs_second_candidate[[row]] <- fs$second_index
  state$fs_count[[row]] <-
    state$fs_count[[row]] + as.double(sum(!is.na(loglik)))

  for (position_group in seq_along(state$groups)) {
    group <- state$groups[[position_group]]
    local <- match(group$x_index, index, nomatch = 0L)
    present <- which(local > 0L)
    if (length(present) == 0L) {
      next
    }
    columns <- local[present]
    global <- index[columns]
    fs_group <- .cross_top_two(
      matrix(loglik[columns], nrow = 1L),
      global,
      list(
        first = group$fs1[[row]],
        first_index = group$fs1_index[[row]],
        second = group$fs2[[row]],
        second_index = group$fs2_index[[row]]
      )
    )
    hs_values <- if (identical(group$role, "sire")) {
      phs[columns]
    } else {
      mhs[columns]
    }
    hs_group <- .cross_top_two(
      matrix(hs_values, nrow = 1L),
      global,
      list(
        first = group$hs1[[row]],
        first_index = group$hs1_index[[row]],
        second = group$hs2[[row]],
        second_index = group$hs2_index[[row]]
      )
    )
    group$fs1[[row]] <- fs_group$first
    group$fs1_index[[row]] <- fs_group$first_index
    group$fs2[[row]] <- fs_group$second
    group$fs2_index[[row]] <- fs_group$second_index
    group$hs1[[row]] <- hs_group$first
    group$hs1_index[[row]] <- hs_group$first_index
    group$hs2[[row]] <- hs_group$second
    group$hs2_index[[row]] <- hs_group$second_index
    state$groups[[position_group]] <- group
  }
  state
}

# Fold every test's scored pairs into one state. Pairs are visited in ascending
# candidate index within a test so the block absorber's tie rules (earliest
# candidate wins) hold without having to carry a block order.
.x_state_from_scored <- function(test_ids, x_ids, top_k, scored,
                                      groups = NULL) {
  state <- .cross_state_new(test_ids, x_ids, top_k, groups = groups)
  if (nrow(scored) == 0L) {
    return(.cross_state_finish(state))
  }
  destination <- match(scored$test_id, state$test_ids)
  if (anyNA(destination)) {
    cli::cli_abort(
      "A scored pair names a test individual outside the decision set."
    )
  }
  index <- match(scored$proposed_family_id, state$x_ids)
  if (anyNA(index)) {
    cli::cli_abort(
      "A scored pair names a candidate outside the screened candidate set."
    )
  }
  ordering <- order(destination, index, method = "radix")
  destination <- destination[ordering]
  index <- index[ordering]
  log_bf <- scored$log_bf[ordering]
  loglik <- scored$loglik[ordering]
  phs <- scored$paternal_half_sib_loglik[ordering]
  mhs <- scored$maternal_half_sib_loglik[ordering]
  effective <- scored$effective[ordering]
  relationship_effective <- scored$relationship_effective[ordering]
  conflict <- scored$conflict[ordering]
  conflict_effective <- scored$conflict_effective[ordering]
  bounds <- c(which(diff(destination) != 0L), length(destination))
  start <- 1L
  for (bound in bounds) {
    inside <- seq.int(start, bound)
    state <- .x_state_absorb_rows(
      state = state,
      row = destination[[start]],
      index = index[inside],
      log_bf = log_bf[inside],
      loglik = loglik[inside],
      phs = phs[inside],
      mhs = mhs[inside],
      effective = effective[inside],
      relationship_effective = relationship_effective[inside],
      conflict = conflict[inside],
      conflict_effective = conflict_effective[inside]
    )
    start <- bound + 1L
  }
  .cross_state_finish(state)
}

# The per-test certificate, matched onto whatever individual IDs the caller
# holds. `row` is NA for an individual the verification table never saw.
.x_scope_certificate <- function(cross_competition, individual_ids) {
  verification <- cross_competition$cross$verification
  row <- match(individual_ids, verification$test_id)
  pick <- function(field) verification[[field]][row]
  list(
    row = row,
    n_legal_universe = pick("n_legal_universe"),
    certified = pick("certified"),
    exact = pick("exact"),
    top1_proven = pick("top1_proven"),
    pass_proven = pick("pass_proven"),
    fail_proven = pick("fail_proven"),
    multiplicity_penalty = pick("multiplicity_penalty"),
    top_log_bf = pick("top_log_bf"),
    second_log_bf = pick("second_log_bf"),
    pair_gap_exact = pick("pair_gap_exact_log_bf"),
    pair_gap_lower = pick("pair_gap_lower_log_bf"),
    corrected_lower = pick("corrected_lower_log_bf"),
    corrected_upper = pick("corrected_upper_log_bf"),
    omitted_upper = pick("omitted_upper_log_bf"),
    incomplete_reason = pick("incomplete_reason"),
    top_sire_id = pick("top_sire_id"),
    top_dam_id = pick("top_dam_id")
  )
}

# Append one reject token without disturbing an existing reason list. A token
# already present is left alone: the entry and publish checks can both reach
# the same row across the S3 stages.
.x_add_reason <- function(reason, token) {
  reason <- as.character(reason)
  reason[is.na(reason)] <- ""
  present <- vapply(
    strsplit(reason, ";", fixed = TRUE),
    function(parts) token %in% parts,
    logical(1)
  )
  prefix <- ifelse(nzchar(reason), sub(";?$", ";", reason), "")
  out <- paste0(prefix, token, ";")
  out[present] <- reason[present]
  out
}

# Top-1 competition is settled when every legal pair was scored (design
# section 4.6.5.6). An exact scan settles it by construction, including the
# all-non-finite row where there is no top value to compare. The omission
# bound is not part of coverage any more: it orders expansion but carries no
# error envelope, so only `exact` can certify the search.
.x_top1_covered <- function(certificate) {
  empty <- certificate$n_legal_universe == 0
  covered <- empty | (certificate$exact %in% TRUE)
  covered[is.na(covered)] <- FALSE
  covered
}

# Decision-entry check (design section 4.6.5.5): before any binding is used, a
# test whose omitted combinations can still change the verdict is refused. An
# empty legal universe needs no coverage: there is no X competition at all.
# The un-gated business family is returned so the exit check can tell whether
# an uncertified individual could have joined an S3 pool.
.x_scope_gate_entry <- function(assignment, cross_competition) {
  certificate <- .x_scope_certificate(
    cross_competition, assignment$individual_id
  )
  covered <- .x_top1_covered(certificate)
  assigned <- assignment$status == "ASSIGNED"
  blocked <- assigned & !covered
  potential <- rep(NA_character_, nrow(assignment))
  business <- assigned & !(assignment$top1_family %in% cross_competition$x_ids)
  potential[business] <- as.character(assignment$top1_family[business])
  if (any(blocked)) {
    assignment$status[blocked] <- "REJECT"
    assignment$assigned_family[blocked] <- "REJECT"
    assignment$reject_reason[blocked] <- .x_add_reason(
      assignment$reject_reason[blocked], "x_search_incomplete"
    )
  }
  list(
    assignment = assignment,
    blocked = blocked,
    potential_family = potential,
    risk = any(!is.na(potential[business]) & blocked[business])
  )
}

# Registered or latent families whose resolution gate reads the X side of a
# shared parent. Every pool member with a legal partner is a competitor there,
# whether or not this run scored it, so only an exact scan certifies the row.
.x_shared_parent_family <- function(predictive, cross_competition,
                                         family) {
  parent <- predictive$resolution_parent_id
  role <- predictive$resolution_role
  if (is.null(parent) || is.null(role)) {
    return(rep(FALSE, length(family)))
  }
  parent <- unname(parent[family])
  role <- unname(role[family])
  cross <- cross_competition$cross
  matched <- (role == "sire" & parent %in% cross$x_legal_sire_parents) |
    (role == "dam" & parent %in% cross$x_legal_dam_parents)
  matched[is.na(matched)] <- FALSE
  matched
}

# Families the SPC/CSO stages may write into. An uncertified individual that
# could have been assigned anywhere changes these pools for every target, so
# the exit check refuses all of them together.
.x_s3_family_ids <- function(reference_check, ref_sib_table,
                                  scored_family_ids, single_parent,
                                  cluster_self) {
  if (is.null(reference_check)) {
    return(character(0))
  }
  ids <- character(0)
  if (isTRUE(single_parent)) {
    families <- reference_check$families
    target <- families$reference_composition %in% "1P+1O" &
      families$status %in% "INSUFFICIENT_INFORMATION" &
      !(families$assignment_ready %in% TRUE)
    target[is.na(target)] <- FALSE
    ids <- c(ids, families$family_id[target])
  }
  if (isTRUE(cluster_self)) {
    targets <- .cluster_tier_targets(
      reference_check = reference_check,
      ref_sib_table = ref_sib_table,
      scored_family_ids = scored_family_ids
    )
    ids <- c(ids, vapply(targets, function(target) {
      as.character(target$family_id)
    }, character(1)))
  }
  unique(ids[!is.na(ids)])
}

# Publish check (design section 4.6.5.5): after SPC/CSO/L, every final
# ASSIGNED row must still be covered, and a latent or shared-parent binding
# must rest on an exact scan. When any binding is refused here, the S3 pools
# it took part in may differ from the full run's, so every target family's
# assignments are refused as well.
.x_scope_gate_exit <- function(assignment, cross_competition, predictive,
                                    potential_risk, s3_family_ids) {
  certificate <- .x_scope_certificate(
    cross_competition, assignment$individual_id
  )
  empty_universe <- certificate$n_legal_universe == 0
  covered <- .x_top1_covered(certificate)
  exact <- certificate$exact %in% TRUE
  assigned <- assignment$status == "ASSIGNED"
  family <- as.character(assignment$assigned_family)
  is_x <- !is.na(family) & family %in% cross_competition$x_ids
  latent <- !is.na(assignment$assigned_node_type) &
    assignment$assigned_node_type == "latent_parent"
  # The family whose binding this check protects is the one being assigned,
  # not the top-1 node: the single-parent stages may have re-labelled it.
  shared <- .x_shared_parent_family(
    predictive, cross_competition, family
  )
  needs_exact <- assigned & !is.na(empty_universe) & !empty_universe &
    (latent | shared)
  denied <- assigned & (!covered | is_x)
  denied[needs_exact & !exact] <- TRUE
  pool_risk <- isTRUE(potential_risk) || any(denied)
  pool_blocked <- assigned & !denied & family %in% s3_family_ids & pool_risk
  refused <- denied | pool_blocked
  refused_family <- character(0)
  if (any(refused)) {
    refused_family <- as.character(assignment$assigned_family[refused])
    assignment$status[refused] <- "REJECT"
    assignment$assigned_family[refused] <- "REJECT"
    assignment$reject_reason[refused] <- .x_add_reason(
      assignment$reject_reason[refused], "x_search_incomplete"
    )
    if ("label_evidence_scope" %in% names(assignment)) {
      assignment$label_evidence_scope[refused] <- NA_character_
    }
    # The cluster tier's evidence flag is a statement about a binding that is
    # being undone here. Leaving it TRUE would have the same row say both
    # "bound with cluster-only evidence" and "REJECT".
    if ("no_indirect_parentage_evidence" %in% names(assignment)) {
      assignment$no_indirect_parentage_evidence[refused] <- NA
    }
  }
  list(
    assignment = assignment,
    denied = denied,
    pool_blocked = pool_blocked,
    refused = refused,
    refused_family = refused_family
  )
}

# The two call sites in `assign_families()` (design section 4.6.5.5). They take the
# switch themselves so the main function gains no branch: under `full`, or
# whenever the cross competition is absent, each returns its input untouched.
.x_scope_active <- function(x_scope, cross_competition) {
  identical(x_scope, "screened") && !is.null(cross_competition)
}

.x_scope_entry <- function(assignment, cross_competition, x_scope) {
  if (!.x_scope_active(x_scope, cross_competition)) {
    return(list(assignment = assignment, blocked = NULL, risk = FALSE))
  }
  .x_scope_gate_entry(
    assignment = assignment,
    cross_competition = cross_competition
  )
}

.x_scope_publish <- function(entry, assignment, cross_competition,
                                  x_scope, predictive, reference_check,
                                  ref_sib_table, scored_family_ids,
                                  single_parent, cluster_self) {
  if (!.x_scope_active(x_scope, cross_competition)) {
    return(list(
      assignment = assignment,
      refused_ids = character(0),
      refused_family = character(0)
    ))
  }
  scope_exit <- .x_scope_gate_exit(
    assignment = assignment,
    cross_competition = cross_competition,
    predictive = predictive,
    potential_risk = entry$risk,
    s3_family_ids = .x_s3_family_ids(
      reference_check = reference_check,
      ref_sib_table = ref_sib_table,
      scored_family_ids = scored_family_ids,
      single_parent = single_parent,
      cluster_self = cluster_self
    )
  )
  annotated <- .x_scope_annotate(
    assignment = scope_exit$assignment,
    cross_competition = cross_competition,
    blocked = entry$blocked | scope_exit$denied,
    pool_blocked = scope_exit$pool_blocked,
    certificate = .x_scope_certificate(
      cross_competition, scope_exit$assignment$individual_id
    )
  )
  list(
    assignment = annotated,
    refused_ids = as.character(
      scope_exit$assignment$individual_id[scope_exit$refused]
    ),
    refused_family = scope_exit$refused_family
  )
}

# The scope gate refuses a binding after SPC/CSO have already reported it. The
# final publication is the decision, so the diagnostics must not keep counting
# the refused individuals as assigned: the CSO tier's count, member table and
# family outcome all move with the public rows. A proposal that the gate
# refused stays visible under `refused_members`, which keeps the stage record
# without presenting it as a successful assignment.
.x_scope_reconcile_stages <- function(assignment, cluster_tier, spc_tier,
                                           refused_ids, refused_family) {
  if (length(refused_ids) == 0L) {
    return(list(cluster_tier = cluster_tier, spc_tier = spc_tier))
  }
  ids <- as.character(assignment$individual_id)
  status <- as.character(assignment$status)
  row <- match(refused_ids, ids)
  # A later stage may have assigned the individual again; only an individual
  # still rejected at publication lost its binding here.
  still <- !is.na(row) & status[row] %in% "REJECT"
  refused_ids <- refused_ids[still]
  refused_family <- refused_family[still]
  if (length(refused_ids) == 0L) {
    return(list(cluster_tier = cluster_tier, spc_tier = spc_tier))
  }
  scope <- if ("label_evidence_scope" %in% names(assignment)) {
    as.character(assignment$label_evidence_scope)
  } else {
    rep(NA_character_, nrow(assignment))
  }
  list(
    cluster_tier = .x_reconcile_cso(
      cluster_tier, ids, status, scope, refused_ids
    ),
    spc_tier = .x_reconcile_spc(
      spc_tier, refused_ids, refused_family
    )
  )
}

.x_reconcile_cso <- function(tier, ids, status, scope, refused_ids) {
  diagnostics <- tier$diagnostics
  if (is.null(diagnostics) || is.null(diagnostics$members) ||
    nrow(diagnostics$members) == 0L) {
    return(tier)
  }
  members <- diagnostics$members
  member_id <- as.character(members$individual_id)
  row <- match(member_id, ids)
  kept <- !is.na(row) & status[row] %in% "ASSIGNED" &
    scope[row] %in% "CLUSTER_SELF_ONLY"
  kept[is.na(kept)] <- FALSE
  refused <- !kept & member_id %in% refused_ids
  diagnostics$members <- members[kept, , drop = FALSE]
  diagnostics$n_assigned <- sum(kept)
  if (any(refused)) {
    diagnostics$refused_members <- members[refused, , drop = FALSE]
  }
  families <- diagnostics$families
  if (nrow(families) > 0L && any(refused)) {
    live <- as.character(diagnostics$members$family_id)
    lost <- as.character(members$family_id[refused])
    outcome <- as.character(families$outcome)
    outcome[outcome %in% "ASSIGNED" &
      families$family_id %in% lost &
      !families$family_id %in% live] <- "REFUSED_BY_X_SCOPE"
    families$outcome <- outcome
    diagnostics$families <- families
  }
  tier$diagnostics <- diagnostics
  tier
}

.x_reconcile_spc <- function(tier, refused_ids, refused_family) {
  diagnostics <- tier$diagnostics
  if (is.null(diagnostics) || is.null(diagnostics$families) ||
    nrow(diagnostics$families) == 0L) {
    return(tier)
  }
  families <- diagnostics$families
  in_tier <- refused_family %in% as.character(families$family_id)
  if (!any(in_tier)) {
    return(tier)
  }
  counts <- table(refused_family[in_tier])
  matched <- match(names(counts), as.character(families$family_id))
  n_refused <- as.integer(counts)
  families$n_kept[matched] <- pmax(families$n_kept[matched] - n_refused, 0L)
  # The refused rows left the pool as REJECT, so they are counted with the
  # tier's own demotions; `n_pool` then still equals kept + demoted.
  families$n_demoted[matched] <- families$n_demoted[matched] + n_refused
  # Both operands must be taken through `matched`: the first is already one
  # value per refused family, while the full outcome column is longer. Mixing
  # the two recycles the shorter operand and can point at the wrong family.
  kept_matched <- families$n_kept[matched]
  outcome_matched <- as.character(families$outcome)[matched]
  lost <- kept_matched == 0L & outcome_matched %in% "VERIFIED"
  families$outcome[matched[lost]] <- "REFUSED_BY_X_SCOPE"
  diagnostics$families <- families
  # The overall total uses the same definition as the family rows: X-scope
  # refusals join the tier's own demotions.
  diagnostics$n_demoted <- sum(families$n_demoted)
  diagnostics$refused_members <- data.frame(
    individual_id = refused_ids[in_tier],
    family_id = refused_family[in_tier],
    stringsAsFactors = FALSE
  )
  tier$diagnostics <- diagnostics
  tier
}

# The per-individual search record (design section 4.6.5.5). Only added under
# `screened`; a full result keeps its original columns.
.x_scope_annotate <- function(assignment, cross_competition,
                                   blocked, pool_blocked, certificate) {
  cross <- cross_competition$cross
  coverage <- cross$coverage
  screen <- cross$screen$params
  cover <- match(assignment$individual_id, coverage$test_id)
  universe <- certificate$n_legal_universe
  covered <- .x_top1_covered(certificate)
  certified <- certificate$certified %in% TRUE
  exact <- certificate$exact %in% TRUE
  reason <- certificate$incomplete_reason
  reason[!is.na(universe) & universe == 0] <- "no_legal_universe"
  has_bound <- is.finite(certificate$pair_gap_lower)
  pair_gap_status <- ifelse(
    is.na(universe), "not_computed",
    ifelse(
      universe == 0, "no_legal_universe",
      ifelse(exact, "exact", ifelse(has_bound, "bounds", "not_computed"))
    )
  )
  n <- nrow(assignment)
  record <- data.frame(
    x_scope = rep.int("screened", n),
    x_scope_rule_version = rep.int(.x_scope_rule_version, n),
    x_search_scanned = !is.na(certificate$row),
    x_search_certified = certified,
    x_search_top1_proven = certificate$top1_proven %in% TRUE,
    x_search_exact = exact,
    x_search_incomplete = !covered,
    # Under exact-only certification, coverage and certification are the same
    # event: a completed scan settles the pair gap as well. The second flag is
    # kept in the published schema so the earlier draft's readers do not see a
    # missing column; it is FALSE by construction now.
    x_search_pair_gap_incomplete = covered & !certified,
    x_search_stop_reason = reason,
    x_search_blocked = blocked,
    x_search_pool_blocked = pool_blocked,
    x_legal_universe = universe,
    x_scored_pairs = coverage$n_scored[cover],
    x_retained_sire = coverage$n_retained_sire[cover],
    x_retained_dam = coverage$n_retained_dam[cover],
    x_screen_marker_rule = rep.int("complete_marker_set", n),
    x_screen_markers = rep.int(as.integer(screen$n_markers), n),
    x_screen_top = rep.int(as.integer(screen$screen_top), n),
    x_screen_slack = rep.int(as.numeric(screen$screen_slack), n),
    x_omitted_upper_log_bf = certificate$omitted_upper,
    x_pair_gap_lower_log_bf = certificate$pair_gap_lower,
    x_pair_gap_corrected_lower_log_bf = certificate$corrected_lower,
    x_pair_gap_status = pair_gap_status,
    stringsAsFactors = FALSE
  )
  out <- cbind(assignment, record)
  rownames(out) <- rownames(assignment)
  out
}

# ============================================================================
# Screened cross competition (design section 4.6.5)
# ============================================================================
#
# The object returned here matches the bounded layout's contract field by
# field, so every downstream stage (relation gate, resolution gate, X labels,
# provisional scan) runs unchanged. What differs is what `candidates` and the
# state contain: only the pairs the screen kept or the verification expanded
# to, never the pool's full product. `n_examined` stays the legal universe C0
# so the multiplicity penalty is the one the full scan would apply.

.screened_competition <- function(genotype, parent_entries,
                                             reference_check, pool,
                                             predictive, mode_table,
                                             reference_family_table, prior,
                                             test_ids, error_rate,
                                             population_af, backend,
                                             cross_block_bytes, top_k,
                                             mating_system, n_cores,
                                             tau_pair_gap,
                                             multiplicity_correction) {
  sire_ids <- unique(as.character(pool$parent_id[pool$role == "sire"]))
  dam_ids <- unique(as.character(pool$parent_id[pool$role == "dam"]))
  registered <- .x_registered_pairs(parent_entries)
  # A legal X universe does not require a scorable registered family. The
  # predictive matrix then has no family columns, and the empty registration
  # axis is `character(0)`, not NULL, everywhere downstream.
  registered_family_ids <- colnames(predictive$log_bf_matrix)
  if (is.null(registered_family_ids) || length(registered_family_ids) == 0L) {
    registered_family_ids <- character(0)
  } else {
    registered_family_ids <- as.character(registered_family_ids)
  }
  universe <- .x_universe(sire_ids, dam_ids, registered)
  # An empty legal universe gives the full layout no candidate table and no
  # cross object; the screened run must match that instead of publishing a
  # scan that examined nothing.
  if (universe$n <= 0) {
    return(NULL)
  }
  scan <- .x_sparse_scan(
    genotype = genotype,
    sire_ids = sire_ids,
    dam_ids = dam_ids,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    backend = backend,
    n_cores = n_cores,
    tau_pair_gap = tau_pair_gap,
    registered = registered,
    reserved = registered_family_ids,
    cross_block_bytes = cross_block_bytes,
    skip_conflict = FALSE,
    multiplicity_correction = multiplicity_correction
  )
  candidates <- .x_screened_candidates(pool, scan$scored$results)
  collision <- intersect(candidates$proposed_family_id, registered_family_ids)
  if (length(collision) > 0L) {
    cli::cli_abort(c(
      "Cross-candidate node IDs collide with registered family IDs.",
      "x" = "Colliding: {.val {collision}}"
    ))
  }
  x_ids <- candidates$proposed_family_id
  groups <- .cross_resolution_groups(
    predictive = predictive,
    candidates = candidates,
    reference_check = reference_check,
    mating_system = mating_system
  )
  state <- .x_state_from_scored(
    test_ids = test_ids,
    x_ids = x_ids,
    top_k = top_k,
    scored = scan$scored$results,
    groups = groups
  )
  alternative <- .relationship_alternative(
    full_sib_loglik = predictive$predictive_loglik_matrix,
    paternal_half_sib_loglik = predictive$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = predictive$maternal_half_sib_loglik_matrix,
    unknown_loglik = predictive$background_loglik
  )
  legal <- .x_legal_parent_sets(sire_ids, dam_ids, registered)
  n_test <- length(test_ids)
  state_bytes <- .cross_state_bytes(
    n_test, top_k, length(x_ids), n_groups = length(groups)
  )
  cross <- list(
    layout = "bounded",
    screened = TRUE,
    relation = alternative,
    state = state,
    state_bytes = state_bytes,
    state_peak_bytes = .cross_state_peak_bytes(
      n_test, top_k, length(x_ids), n_groups = length(groups)
    ),
    # A screened call never forms the full-universe posterior: the retained
    # pairs are not the denominator, so a posterior over them would be a
    # local quantity wearing a global label (design section 4.6.5.3).
    posterior_enabled = FALSE,
    posterior_bytes = 0,
    backend_used = scan$scored$backend_used,
    blocks = scan$scored$blocks,
    cross_block_bytes = scan$scored$cross_block_bytes,
    n_block_calls = scan$scored$n_block_calls,
    screen = scan$screen,
    tasks = scan$tasks,
    coverage = scan$coverage,
    verification = scan$verification,
    expanded = scan$expanded,
    params = scan$params,
    x_legal_sire_parents = legal$sire,
    x_legal_dam_parents = legal$dam,
    x_rule_version = .x_scope_rule_version
  )
  predictive <- .cross_attach_nodes(
    predictive, x_ids, registered_family_ids
  )
  tables <- .cross_extend_tables(
    mode_table, reference_family_table, prior, candidates
  )
  list(
    predictive = predictive,
    mode_table = tables$mode_table,
    reference_family_table = tables$reference_family_table,
    prior = tables$prior,
    candidates = candidates,
    cross = cross,
    x_ids = x_ids,
    registered_family_ids = registered_family_ids,
    # The legal universe can exceed the integer range for very large candidate
    # pools (about 46k parents on each side); keep it as a double so the
    # multiplicity denominator never turns into NA.
    n_examined = universe$n,
    n_pool_sire = length(sire_ids),
    n_pool_dam = length(dam_ids),
    multiplicity_correction = multiplicity_correction,
    scope = "screened"
  )
}
