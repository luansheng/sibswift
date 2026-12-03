# ============================================================================
# predictive_score.R — Test scoring blocks and result filtering
# ============================================================================
#
# Owns .score_tests()/piece blocks and merge, score piece checks, family-score
# filtering, reliability, mode labels and empty top-k/assignment frames.

# Per-individual scoring (design §10.5.3). Individuals are independent of one
# another, so the unit of division is the **test individual**: contiguous
# segments are cut with `parallel::splitIndices`, each worker gets one call per
# segment, and the main process reassembles by **original position**. The
# family-side log tables (family × marker × genotype), background frequencies,
# and evidence mask are whole read-only inputs; workers neither rebuild nor
# re-estimate them and write only their own rows — no number of lanes pays the
# assembly cost again.
#
# Backend selection is decided **once in the main process**: compiled-kernel
# availability, and the whole-mask property "fall back to pure R when the
# evidence mask contains NA" (it is not a property of particular rows). This
# decision sitting **outside** `if (length(scored))` is itself invariant:
# `backend = "cpp"` means "the compiled kernel must be used, error if not", and
# it does not depend on whether this call has any scorable individual; moving
# it inside the branch would make "no kernel + every individual all-missing"
# return all NA quietly instead of raising an error. Workers receive the
# already-decided value and do not decide again in each child process: PSOCK
# workers do not inherit the caller's `options()` (step ⑤), so deciding again
# there would diverge from the selection rule above.
.score_tests <- function(test_genotype, predictive_obs,
                              paternal_half_sib_obs,
                              maternal_half_sib_obs, background_obs,
                              informative, relationship_informative,
                              n_cores = 1L) {
  # Nested parallelism is forbidden by the same rule as the other parallel
  # entry points (design §10.5.5 item 6): requesting multiple lanes inside a
  # worker always raises an error, and this question comes **first** — placed
  # after the "how many test individuals" check below it would become a rule
  # that depends on the input: allowed with one test individual, refused with
  # two. `n_cores = 1L` is how the package itself pins inner calls, and it
  # still works inside a worker.
  .parallel_guard(n_cores, ".score_tests()")
  n_test <- nrow(test_genotype)
  score_backend <- .score_backend("score_tests_block_cpp")
  if (score_backend == "cpp" &&
    (anyNA(informative) || anyNA(relationship_informative))) {
    score_backend <- "R"
  }

  if (n_cores > 1L && n_test > 1L) {
    blocks <- parallel::splitIndices(n_test, min(as.integer(n_cores), n_test))
    if (length(blocks) > 1L) {
      pieces <- .parallel_map_blocks(blocks, function(rows) {
        .score_tests_piece(
          rows = rows,
          test_genotype = test_genotype,
          predictive_obs = predictive_obs,
          paternal_half_sib_obs = paternal_half_sib_obs,
          maternal_half_sib_obs = maternal_half_sib_obs,
          background_obs = background_obs,
          informative = informative,
          relationship_informative = relationship_informative,
          score_backend = score_backend
        )
      }, n_cores)
      return(.merge_score_tests(
        pieces = pieces,
        test_ids = rownames(test_genotype),
        family_ids = dimnames(predictive_obs)[[1L]]
      ))
    }
  }

  # One lane (and the single-test-individual case) runs **exactly the same**
  # code as the blocked path, with `rows` taking the full set: serial and
  # parallel share one implementation instead of two, so there is no second
  # path for the numbers to diverge along.
  .score_tests_piece(
    rows = seq_len(n_test),
    test_genotype = test_genotype,
    predictive_obs = predictive_obs,
    paternal_half_sib_obs = paternal_half_sib_obs,
    maternal_half_sib_obs = maternal_half_sib_obs,
    background_obs = background_obs,
    informative = informative,
    relationship_informative = relationship_informative,
    score_backend = score_backend
  )
}

# The six tables and the background log likelihood for one segment of test
# individuals (`rows` are this segment's **global row numbers** in
# `test_genotype`). The division decides only which rows arrive here;
# everything within the rows — marker order, summation order, family blocking
# — is unchanged word for word.
.score_tests_piece <- function(rows, test_genotype, predictive_obs,
                                    paternal_half_sib_obs,
                                    maternal_half_sib_obs, background_obs,
                                    informative, relationship_informative,
                                    score_backend) {
  test_ids <- rownames(test_genotype)[rows]
  family_ids <- dimnames(predictive_obs)[[1L]]
  n_test <- length(rows)
  n_family <- length(family_ids)
  n_marker <- dim(predictive_obs)[2L]
  log_bf <- matrix(0, n_test, n_family, dimnames = list(test_ids, family_ids))
  predictive_loglik <- log_bf
  paternal_half_sib_loglik <- log_bf
  maternal_half_sib_loglik <- log_bf
  effective <- matrix(0L, n_test, n_family, dimnames = list(test_ids, family_ids))
  relationship_effective <- effective
  background_loglik <- stats::setNames(numeric(n_test), test_ids)

  # Each individual's observed markers and background log probability. The
  # background term is family-independent and is computed once here; an
  # all-missing individual is decided here too — all five output columns are
  # set to NA and it takes no further part.
  observed_rows <- vector("list", n_test)
  empty <- logical(n_test)
  n_background <- nrow(background_obs)
  for (individual in seq_len(n_test)) {
    row <- test_genotype[rows[[individual]], ]
    # `which()` carries marker names, but markers / genotype / log_background
    # are used afterwards only for indexing and summation, so names riding
    # along just waste memory (about 3 × marker count pointers per individual);
    # they are dropped at the source. Measured: this step has no discernible
    # effect on runtime (the difference is in the noise).
    markers <- unname(which(!is.na(row)))
    if (length(markers) == 0L) {
      empty[individual] <- TRUE
      next
    }
    # In column-major order the linear position of element (marker i, genotype
    # j) is `i + (j-1) * nrow`, so use linear indexing directly instead of
    # letting `cbind()` build a two-column index. Measured at production
    # dimensions (1,100 markers): this expression takes 13.5 µs per call and
    # the `cbind()` version 17.0 µs — the difference comes from cbind building
    # the index matrix itself and is **unrelated to names**: with both inputs
    # passed through `unname()` it is still 18.5 µs, in the noise. Across all
    # new individuals this saves about 3.5 ms, negligible against the scoring
    # inner loop, so it is only a convenience here; the main cost is in the
    # blocked loop below.
    log_background <- log(background_obs[markers + row[markers] * n_background])
    background_loglik[[individual]] <- sum(log_background)
    observed_rows[[individual]] <- list(
      markers = markers,
      genotype = row[markers] + 1L,
      log_background = log_background
    )
  }
  if (any(empty)) {
    log_bf[empty, ] <- NA_real_
    predictive_loglik[empty, ] <- NA_real_
    paternal_half_sib_loglik[empty, ] <- NA_real_
    maternal_half_sib_loglik[empty, ] <- NA_real_
    background_loglik[empty] <- NA_real_
  }
  scored <- which(!empty)

  # `score_backend` is decided by the caller in the main process and passed in
  # (see `.score_tests()`).
  if (length(scored)) {
    # Family blocking. The block size bounds the number of elements in the
    # block's log table (`block × markers × 3`) and **changes no value**; the
    # whole block is logged once and each individual then only takes a column
    # subset and sums — when called repeatedly, `log()` is one of the main
    # costs here.
    family_block <- max(1L, min(n_family, as.integer(2^20 / max(1L, n_marker))))
    # The switch between the compiled kernel and the pure-R reference (see
    # R/compiled_kernels.R). The pure-R branch is **kept in full**, both as the
    # fallback and as the truth oracle for the compiled kernel. The kernel
    # relies on the invariant "the evidence mask contains no NA": the kernel
    # tests `ci[f] != 0`, and the integer value of `NA_LOGICAL` is nonzero, so
    # it would count as "evidence"; on the R side `as.integer(rowSums(x))`
    # gives **NA** for a row containing NA. That is a **silent numerical
    # divergence** (the kernel counts one extra) with no error on either side —
    # NA in a logical subscript is skipped in R, unlike integer subscripts,
    # which raise "NAs are not allowed". So fall back to pure R when NA is
    # present; the caller decides that on the whole mask and passes it in as
    # `score_backend`, and this code only follows the backend it was given.
    if (score_backend == "cpp") {
      # The three per-individual lists do not change across the block loop, so
      # they are built once outside it.
      observed_scored <- observed_rows[scored]
      markers_list <- lapply(observed_scored, `[[`, "markers")
      genotype_list <- lapply(observed_scored, `[[`, "genotype")
      log_background_list <- lapply(observed_scored, `[[`, "log_background")
    }
    for (start in seq.int(1L, n_family, by = family_block)) {
      families <- seq.int(start, min(start + family_block - 1L, n_family))
      size <- length(families)
      log_predictive <- log(predictive_obs[families, , , drop = FALSE])
      log_paternal <- log(paternal_half_sib_obs[families, , , drop = FALSE])
      log_maternal <- log(maternal_half_sib_obs[families, , , drop = FALSE])
      # Change only `dim`, never reorder content: the flat order of the
      # three-dimensional table (family, marker, genotype) is
      # `family + size * ((marker - 1) + n_marker * (geno - 1))`, so reading it
      # as a (size, 3 * n_marker) matrix makes column
      # `(marker - 1) + n_marker * (geno - 1) + 1` exactly the whole column for
      # (marker, genotype).
      #
      # An individual then needs one **matrix column subset**: a column subset
      # copies whole columns at the C level, with no need to build a linear
      # index of length `size * marker_count` in R and then gather with it.
      # That index is pure R overhead; at production dimensions (size = 928,
      # marker_count ≈ 1108, that is 1.02e6 elements) it measured 17.2 ms per
      # individual, while gather + matrix + rowSums together took only 4.8 ms —
      # building the index was always the bulk of the inner loop. With the
      # column subset, the same individual went from 38.3 ms to 19.0 ms.
      dim(log_predictive) <- c(size, 3L * n_marker)
      dim(log_paternal) <- c(size, 3L * n_marker)
      dim(log_maternal) <- c(size, 3L * n_marker)
      informative_block_all <- informative[families, , drop = FALSE]
      relationship_block_all <- relationship_informative[families, , drop = FALSE]
      if (score_backend == "cpp") {
        block_scores <- .score_tests_block_cpp(
          log_predictive, log_paternal, log_maternal,
          informative_block_all, relationship_block_all,
          markers_list, genotype_list, log_background_list, n_marker
        )
        # One matrix subassignment instead of six row assignments per
        # individual. R's `m[rows, cols] <- mat` fills in column-major order,
        # matching the kernel output's (n_scored, size) layout; the order of
        # `scored` and `families` is the row and column order.
        predictive_loglik[scored, families] <- block_scores$predictive_loglik
        paternal_half_sib_loglik[scored, families] <-
          block_scores$paternal_half_sib_loglik
        maternal_half_sib_loglik[scored, families] <-
          block_scores$maternal_half_sib_loglik
        log_bf[scored, families] <- block_scores$log_bf
        effective[scored, families] <- block_scores$effective
        relationship_effective[scored, families] <-
          block_scores$relationship_effective
        next
      }
      for (individual in scored) {
        item <- observed_rows[[individual]]
        markers <- item$markers
        # The position of each (marker, geno) pair on the flattened column
        # axis; its length is marker_count.
        cols <- markers + n_marker * (item$genotype - 1L)
        log_probability <- log_predictive[, cols, drop = FALSE]
        predictive_loglik[individual, families] <- rowSums(log_probability)
        paternal_half_sib_loglik[individual, families] <- rowSums(
          log_paternal[, cols, drop = FALSE]
        )
        maternal_half_sib_loglik[individual, families] <- rowSums(
          log_maternal[, cols, drop = FALSE]
        )
        informative_block <- informative_block_all[, markers, drop = FALSE]
        # This row's sum is needed again below when deciding "no informative
        # marker", so compute it once and keep it. Equivalence:
        # `informative_block` is a logical matrix, `rowSums` is non-negative and
        # always an integer count, and `as.integer()` is lossless, so
        # `as.integer(rowSums(x)) == 0L` and `rowSums(x) == 0L` are bitwise
        # identical (both true and both false for the same x).
        n_informative <- rowSums(informative_block)
        effective[individual, families] <- as.integer(n_informative)
        relationship_effective[individual, families] <- as.integer(rowSums(
          relationship_block_all[, markers, drop = FALSE]
        ))
        # Non-evidence markers are explicitly written as 0 rather than
        # multiplied by a 0/1 mask: mask multiplication would carry NaN at
        # excluded positions into the sum. Adding 0 is exact, so this is
        # bitwise identical to "sum only the evidence markers".
        log_ratio <- log_probability - rep(item$log_background, each = size)
        log_ratio[!informative_block] <- 0
        evidence <- rowSums(log_ratio)
        evidence[n_informative == 0L] <- 0
        log_bf[individual, families] <- evidence
      }
    }
  }
  list(
    log_bf = log_bf,
    predictive_loglik = predictive_loglik,
    paternal_half_sib_loglik = paternal_half_sib_loglik,
    maternal_half_sib_loglik = maternal_half_sib_loglik,
    effective = effective,
    relationship_effective = relationship_effective,
    background_loglik = background_loglik
  )
}

# Reassemble the pieces by **original position** (design §10.5.5 item 2).
# Validate first, write second: pieces land one segment after another in
# order, and each piece's row names must equal word for word the `test_ids`
# segment it should occupy, its column names must equal `family_ids` word for
# word, and its types must match the serial output; row count and coverage
# together must equal exactly all test individuals, and one extra row, one
# missing row, a misplaced piece, or a duplicate raises an error here at once.
#
# No padding, no reordering, no dropping a piece: a misplaced row would
# silently score the wrong individuals — exactly the class of change this
# feature promises will not happen — so failing the whole call is preferable.
# The validation a scoring block must pass before any of its values are read.
# Split one check per helper so each failure names the block it came from, and
# so the merge loop below stays a loop over writes rather than over tests.
.score_piece_names <- function(piece, position, n_pieces, matrices) {
  if (!is.list(piece) || !all(matrices %in% names(piece)) ||
    !("background_loglik" %in% names(piece))) {
    cli::cli_abort(c(
      "Scoring block {position} of {n_pieces} came back malformed.",
      "x" = "The merge is positional; a block missing one of its six matrices is refused.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  invisible(piece)
}

.score_piece_rows <- function(piece, position, n_pieces, at, n_test) {
  rows <- nrow(piece$log_bf)
  if (rows < 1L || at + rows > n_test) {
    cli::cli_abort(c(
      paste(
        "Scoring block {position} of {n_pieces} has {rows} row{?s} at",
        "position {at + 1L}, past the {n_test} test individual{?s}."
      ),
      "x" = paste(
        "Blocks are merged by original position, so the total must be exactly",
        "the scored individuals."
      ),
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  rows
}

.score_piece_matrices <- function(piece, position, n_pieces, at, rows, span,
                                       test_ids, family_ids, matrices,
                                       integer_matrices) {
  for (name in matrices) {
    x <- piece[[name]]
    if (!is.matrix(x) ||
      !identical(rownames(x), test_ids[span]) ||
      !identical(colnames(x), family_ids) ||
      !identical(typeof(x), if (name %in% integer_matrices) "integer" else "double")) {
      cli::cli_abort(c(
        "Scoring block {position} of {n_pieces} does not line up on {.field {name}}.",
        "x" = paste(
          "Its rows must be test individuals {at + 1L}-{at + rows}, in that order,",
          "with column names and type as in the serial path."
        ),
        "i" = "The call aborts rather than returning mislabelled rows."
      ))
    }
  }
  invisible(piece)
}

.score_piece_background <- function(piece, position, n_pieces, at, rows,
                                         span, test_ids) {
  background <- piece$background_loglik
  if (!is.double(background) || !identical(names(background), test_ids[span])) {
    cli::cli_abort(c(
      "Scoring block {position} of {n_pieces} does not line up on {.field background_loglik}.",
      "x" = "Its names must be test individuals {at + 1L}-{at + rows}, in that order.",
      "i" = "The call aborts rather than returning mislabelled rows."
    ))
  }
  background
}

.merge_score_tests <- function(pieces, test_ids, family_ids) {
  n_test <- length(test_ids)
  n_family <- length(family_ids)
  n_pieces <- length(pieces)
  matrices <- c(
    "log_bf", "predictive_loglik", "paternal_half_sib_loglik",
    "maternal_half_sib_loglik", "effective", "relationship_effective"
  )
  integer_matrices <- c("effective", "relationship_effective")

  log_bf <- matrix(0, n_test, n_family, dimnames = list(test_ids, family_ids))
  out <- list(
    log_bf = log_bf,
    predictive_loglik = log_bf,
    paternal_half_sib_loglik = log_bf,
    maternal_half_sib_loglik = log_bf,
    effective = matrix(0L, n_test, n_family, dimnames = list(test_ids, family_ids)),
    relationship_effective = NULL,
    background_loglik = stats::setNames(numeric(n_test), test_ids)
  )
  out$relationship_effective <- out$effective

  at <- 0L
  for (position in seq_len(n_pieces)) {
    piece <- pieces[[position]]
    .score_piece_names(piece, position, n_pieces, matrices)
    rows <- .score_piece_rows(piece, position, n_pieces, at, n_test)
    span <- at + seq_len(rows)
    .score_piece_matrices(
      piece, position, n_pieces, at, rows, span,
      test_ids, family_ids, matrices, integer_matrices
    )
    out$background_loglik[span] <-
      .score_piece_background(piece, position, n_pieces, at, rows, span, test_ids)
    for (name in matrices) {
      out[[name]][span, ] <- piece[[name]]
    }
    at <- at + rows
  }
  if (at != n_test) {
    cli::cli_abort(c(
      "The scoring blocks cover {at} of {n_test} test individual{?s}.",
      "x" = "A gap means some individuals were never scored; a duplicate means some were scored twice.",
      "i" = "The call aborts rather than returning partial results."
    ))
  }
  out
}

.filter_family_scores <- function(out) {
  supported <- rowSums(out$informative_marker) > 0L
  if (!any(supported)) {
    cli::cli_abort("At least one family must have family-specific marker evidence.")
  }
  if (all(supported)) {
    return(out)
  }

  family_ids <- rownames(out$informative_marker)[supported]
  out$log_bf_matrix <- out$log_bf_matrix[, family_ids, drop = FALSE]
  out$predictive_loglik_matrix <- out$predictive_loglik_matrix[, family_ids, drop = FALSE]
  out$paternal_half_sib_loglik_matrix <- out$paternal_half_sib_loglik_matrix[
    , family_ids,
    drop = FALSE
  ]
  out$maternal_half_sib_loglik_matrix <- out$maternal_half_sib_loglik_matrix[
    , family_ids,
    drop = FALSE
  ]
  out$relation_gap_matrix <- out$relation_gap_matrix[, family_ids, drop = FALSE]
  out$effective_marker_count <- out$effective_marker_count[, family_ids, drop = FALSE]
  out$relationship_effective_marker_count <- out$relationship_effective_marker_count[
    , family_ids,
    drop = FALSE
  ]
  out$informative_marker <- out$informative_marker[family_ids, , drop = FALSE]
  out$relationship_informative_marker <- out$relationship_informative_marker[
    family_ids, ,
    drop = FALSE
  ]
  if (!is.null(out$conflict_probability)) {
    out$conflict_probability <- out$conflict_probability[
      family_ids, ,
      drop = FALSE
    ]
  }
  out$mode_table <- out$mode_table[
    match(family_ids, out$mode_table$family_id), ,
    drop = FALSE
  ]
  out$parent_support <- out$parent_support[family_ids]
  out$ref_sib_support <- out$ref_sib_support[family_ids]
  out$record_log_bf <- out$record_log_bf[family_ids]
  if (!is.null(out$joint_model)) {
    out$joint_model$predictive_obs <- out$joint_model$predictive_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$paternal_half_sib_obs <- out$joint_model$paternal_half_sib_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$maternal_half_sib_obs <- out$joint_model$maternal_half_sib_obs[
      family_ids, , ,
      drop = FALSE
    ]
    out$joint_model$informative <- out$joint_model$informative[
      family_ids, ,
      drop = FALSE
    ]
    out$joint_model$relationship_informative <- out$joint_model$relationship_informative[
      family_ids, ,
      drop = FALSE
    ]
    out$joint_model$family_log_state <- out$joint_model$family_log_state[
      family_ids, , ,
      ,
      drop = FALSE
    ]
    out$joint_model$record_log_bf <- out$joint_model$record_log_bf[family_ids]
  }
  alternative <- .relationship_alternative(
    full_sib_loglik = out$predictive_loglik_matrix,
    paternal_half_sib_loglik = out$paternal_half_sib_loglik_matrix,
    maternal_half_sib_loglik = out$maternal_half_sib_loglik_matrix,
    unknown_loglik = out$background_loglik
  )
  out$relation_gap_matrix <- alternative$relation_gap
  out$relationship_alternative_loglik <- alternative$alternative_loglik
  out$top_alternative_relationship <- alternative$relationship
  out$top_alternative_family <- alternative$family_id
  out
}

.predictive_reliability <- function(effective_marker_count, mode_table) {
  reliability <- matrix(
    NA_real_,
    nrow = nrow(effective_marker_count),
    ncol = ncol(effective_marker_count),
    dimnames = dimnames(effective_marker_count)
  )

  for (ff in seq_len(ncol(reliability))) {
    family_id <- colnames(reliability)[[ff]]
    mode_row <- mode_table[match(family_id, mode_table$family_id), ]
    effective <- effective_marker_count[, ff]
    strength <-
      0.08 * log1p(effective) +
      0.25 * log1p(mode_row$n_ref_sibs) +
      0.35 * mode_row$n_known_parents
    reliability[, ff] <- ifelse(effective > 0, 1 - exp(-strength), 0)
  }

  reliability
}

.result_mode_label <- function(mode) {
  switch(mode,
    trio_ref_sib = "trio+ref_sib",
    duo_ref_sib = "duo+ref_sib",
    ref_sib_only = "ref_sib-only",
    trio_no_ref_sib = "parent-only",
    duo_no_ref_sib = "parent-only",
    unsupported = "unsupported",
    mode
  )
}

.empty_topk <- function() {
  data.frame(
    rank = integer(0),
    family_id = character(0),
    score = numeric(0),
    log_bf = numeric(0),
    conditional_log_bf = numeric(0),
    record_log_bf = numeric(0),
    family_log_prior_odds = numeric(0),
    conflict = numeric(0),
    effective_marker_count = integer(0),
    effective_block_count = integer(0),
    reference_family_status = character(0),
    candidate_family_set = character(0),
    joint_family_status = character(0),
    joint_support_n = integer(0),
    joint_activated = logical(0),
    best_mode = character(0),
    stringsAsFactors = FALSE
  )
}

.empty_assignment_row <- function(individual_id) {
  data.frame(
    individual_id = individual_id,
    assigned_family = "REJECT",
    status = "REJECT",
    reject_reason = "no_supported_evidence;",
    best_mode = NA_character_,
    top1_family = NA_character_,
    top1_score = NA_real_,
    top1_log_bf = NA_real_,
    top1_conditional_log_bf = NA_real_,
    top1_record_log_bf = NA_real_,
    top1_family_log_prior_odds = NA_real_,
    top1_posterior = NA_real_,
    unknown_posterior = NA_real_,
    top2_family = NA_character_,
    top2_score = NA_real_,
    top2_log_bf = NA_real_,
    top2_conditional_log_bf = NA_real_,
    top2_record_log_bf = NA_real_,
    score = NA_real_,
    evidence_score = NA_real_,
    reliability = NA_real_,
    confidence = NA_real_,
    family_gap_log_bf = NA_real_,
    known_vs_unknown_llr = NA_real_,
    unknown_margin = NA_real_,
    effective_marker_count = 0L,
    # `.decide_one` always writes NA_integer_ for this column, and the compiled
    # path (`.decide_ranked`) is all NA as well; this line originally wrote 0L,
    # an existing drift, changed to NA for consistency.
    effective_block_count = NA_integer_,
    # The next two columns are **the same two expressions** as
    # `parent_support` / `ref_sib_support` immediately below in `.decide_one`
    # — mode$n_known_parents /
    # mode$n_ref_sibs. This line previously filled only the two support entries
    # and omitted the two count entries, so the column set was two columns
    # narrower than the scored rows — `do.call(rbind, ...)` therefore crashed
    # with "numbers of columns do not match" when some individuals had no
    # evidence.
    parent_evidence_count = 0L,
    ref_sib_evidence_count = 0L,
    parent_support = 0L,
    ref_sib_support = 0L,
    possible_parent_error = NA,
    possible_ref_sib_mislabel = NA,
    reference_family_status = NA_character_,
    candidate_family_set = NA_character_,
    family_identifiable = NA,
    joint_family_status = NA_character_,
    joint_support_n = NA_integer_,
    joint_activated = FALSE,
    stringsAsFactors = FALSE
  )
}
