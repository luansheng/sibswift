# ============================================================================
# cross_provisional.R — Provisional parent-pair diagnostics
# ============================================================================
#
# Owns unscanned ledger, provisional meta targets, parent-pair rescan, bounded
# provisional scan, pair rows and pair conflict rate. Formal competition,
# latent nodes, bounded X state and public workflow remain in their files.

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
    sire_geno = .genotype_row(genotype, sire_id),
    dam_geno = .genotype_row(genotype, dam_id)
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
