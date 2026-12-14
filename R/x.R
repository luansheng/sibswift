# ============================================================================
# x.R — Mode-aware likelihood and robustness helpers for sibswift-X
# ============================================================================

# Effective reference siblings require positive weight and, whenever genotypes
# are available, at least one non-missing marker call.
.effective_ref_sib_mask <- function(ref_sib_table, genotype = NULL) {
  if (is.null(ref_sib_table) || nrow(ref_sib_table) == 0L) {
    return(logical(0))
  }
  n <- nrow(ref_sib_table)
  has_weight <- if ("weight" %in% names(ref_sib_table)) {
    is.finite(ref_sib_table$weight) & ref_sib_table$weight > .Machine$double.eps
  } else {
    rep(TRUE, n)
  }
  ids <- as.character(ref_sib_table$individual_id)
  geno <- attr(ref_sib_table, "geno")
  if (!is.null(geno)) {
    if (!is.null(rownames(geno)) && all(ids %in% rownames(geno))) {
      geno <- geno[ids, , drop = FALSE]
    } else if (nrow(geno) != n) {
      geno <- NULL
    }
  }
  if (is.null(geno) && !is.null(genotype) && !is.null(rownames(genotype)) &&
    all(ids %in% rownames(genotype))) {
    geno <- genotype[ids, , drop = FALSE]
  }
  if (is.null(geno)) {
    return(has_weight)
  }
  has_weight & (rowSums(!is.na(geno)) > 0L)
}

#' Classify assignment evidence mode for candidate families
#'
#' Classify each candidate family into the strongest assignment mode supported
#' by the available parents and reference siblings.
#'
#' @param genotype Optional numeric genotype matrix with individuals in rows and
#'   markers in columns.
#' @param parents Optional parent table or parent list. A data frame must contain
#'   `family_id` and may contain `sire_id` and `dam_id`; single-parent families
#'   can use `NA` or empty IDs for the missing parent.
#' @param ref_sibs Optional `sibswift_ref_sibs` object or compatible data frame with
#'   `individual_id` and `family_id`. Reference siblings require a weight above
#'   `.Machine$double.eps` and, when genotypes are available, at least one
#'   observed marker to count as effective evidence.
#' @return A data frame with one row per family and columns describing known
#'   parent availability, the effective reference-sibling count `n_ref_sibs`,
#'   and selected `mode`.
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(n_families = 2, n_snps = 50)
#' mode <- classify_assignment_mode(sim$genotype, sim$parents, sim$ref_sibs)
#' mode$mode
#' @export
classify_assignment_mode <- function(genotype = NULL, parents = NULL, ref_sibs = NULL) {
  if (!is.null(genotype)) {
    .validate_genotype_matrix(genotype)
  }

  parent_entries <- .normalize_parents(parents, genotype)
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)

  family_ids <- union(names(parent_entries), unique(ref_sib_table$family_id))
  family_ids <- family_ids[!is.na(family_ids) & family_ids != ""]

  if (length(family_ids) == 0) {
    cli::cli_abort("At least one parent family or reference-sibling family is required to detect an assignment mode.")
  }

  out <- data.frame(
    family_id = family_ids,
    has_sire = FALSE,
    has_dam = FALSE,
    n_known_parents = integer(length(family_ids)),
    n_ref_sibs = integer(length(family_ids)),
    mode = character(length(family_ids)),
    stringsAsFactors = FALSE
  )
  effective_ref <- .effective_ref_sib_mask(ref_sib_table, genotype)

  for (ii in seq_along(family_ids)) {
    fid <- family_ids[[ii]]
    parent <- parent_entries[[fid]]

    has_sire <- !is.null(parent) && if (is.null(genotype)) {
      .has_id(parent$sire_id)
    } else {
      .entry_has_parent(parent, "sire")
    }
    has_dam <- !is.null(parent) && if (is.null(genotype)) {
      .has_id(parent$dam_id)
    } else {
      .entry_has_parent(parent, "dam")
    }
    n_known <- as.integer(has_sire) + as.integer(has_dam)
    n_ref_sibs <- sum(ref_sib_table$family_id[effective_ref] == fid)

    out$has_sire[[ii]] <- has_sire
    out$has_dam[[ii]] <- has_dam
    out$n_known_parents[[ii]] <- n_known
    out$n_ref_sibs[[ii]] <- n_ref_sibs
    out$mode[[ii]] <- .mode_label(n_known, n_ref_sibs)
  }

  structure(out, class = c("sibswift_mode_table", "data.frame"))
}

#' Compute error-aware parentage log-likelihoods
#'
#' Compute per-individual log-likelihoods under each candidate family using
#' available parental genotypes. Families with both parents use trio likelihood;
#' families with one parent use duo likelihood by marginalising the missing
#' parent through population allele frequencies.
#'
#' @param genotype Numeric matrix with dosage encoding `0/1/2/NA`.
#' @param parents Parent table or parent list. Single-parent families are
#'   supported when one parent ID or genotype is missing.
#' @param test_ids Character vector of individuals to score. If `NULL`, all
#'   non-parent individuals in `genotype` are used.
#' @param error_rate Scalar or marker-length vector of genotyping error rates.
#'   Defaults to `0.01` when omitted; an explicit value is used unchanged.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker in
#'   `[0, 1]`. Named values are aligned by marker ID; unnamed values follow
#'   marker column order. This is not the `reference_allele` or folded
#'   minor-allele frequency. An unnamed scalar is broadcast to every marker;
#'   a named scalar is not broadcast and must name every marker or the call
#'   errors. If `NULL`, frequencies are estimated from genotype
#'   records **not** listed in `test_ids`; if no such reference record exists,
#'   the call stops and requires `population_af`. Supplying `population_af` is
#'   preferred when the reference sample is small or related. After QC, subset
#'   by retained marker names.
#' @param backend Computation backend. `"cpp"` (the default) requires the
#'   compiled kernel and stops with a toolchain-oriented error when the required
#'   symbol is not loaded, the package was compiled with relaxed floating-point
#'   settings (for example `-ffast-math`), or the native build is otherwise
#'   unavailable. `"R"` selects the pure-R numerical reference.
#' @return A numeric matrix of log-likelihoods. Attributes
#'   `effective_marker_count` and `parent_mode` store the number of markers used
#'   and the family-level mode.
#' @family scoring
#' @examples
#' sim <- simulate_sibship_data(n_families = 2, n_snps = 50, error_rate = 0)
#' ll <- parentage_log_likelihood(sim$genotype, sim$parents)
#' dim(ll)
#' @export
parentage_log_likelihood <- function(genotype, parents, test_ids = NULL,
                                   error_rate = 0.01,
                                   population_af = NULL,
                                   backend = c("cpp", "R")) {
  backend <- match.arg(backend)
  .native_fp_admit(backend, "parent likelihood")
  .validate_genotype_matrix(genotype)
  parent_entries <- .normalize_parents(parents, genotype)

  if (length(parent_entries) == 0) {
    cli::cli_abort("`parents` must contain at least one candidate family.")
  }

  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )

  if (is.null(test_ids)) {
    parent_ids <- unique(unlist(lapply(parent_entries, function(parent) {
      c(parent$sire_id, parent$dam_id)
    }), use.names = FALSE))
    parent_ids <- parent_ids[!is.na(parent_ids) & parent_ids != ""]
    test_ids <- setdiff(rownames(genotype), parent_ids)
  }

  checkmate::assert_character(test_ids, min.len = 1)
  missing_test <- setdiff(test_ids, rownames(genotype))
  if (length(missing_test) > 0) {
    cli::cli_abort(c(
      "Test individuals not found in genotype matrix.",
      "x" = "Missing: {.val {utils::head(missing_test, 5)}}"
    ))
  }

  # Use only non-test records for an estimated background, matching the main
  # assignment pipeline. If every genotyped individual is a test individual,
  # require an explicit population_af rather than reusing the test cohort.
  population_af <- .prepare_background(genotype, test_ids, population_af)$population_af

  family_ids <- names(parent_entries)
  .native_kernel_available("parent_likelihood_cpp", backend, "parent likelihood")
  if (backend == "cpp") {
    return(.parent_likelihood_cpp(
      genotype,
      parent_entries,
      test_ids,
      error_rate,
      population_af
    ))
  }

  loglik <- matrix(NA_real_, nrow = length(test_ids), ncol = length(family_ids))
  effective <- matrix(0L, nrow = length(test_ids), ncol = length(family_ids))
  rownames(loglik) <- test_ids
  colnames(loglik) <- family_ids
  rownames(effective) <- test_ids
  colnames(effective) <- family_ids

  family_modes <- character(length(family_ids))
  names(family_modes) <- family_ids

  for (fi in seq_along(parent_entries)) {
    parent <- parent_entries[[fi]]
    family_modes[[fi]] <- .parent_mode(parent)

    if (identical(family_modes[[fi]], "no_parent")) {
      next
    }

    for (ii in seq_along(test_ids)) {
      stats <- .offspring_loglik(
        child_geno = genotype[test_ids[[ii]], ],
        sire_geno = parent$sire_geno,
        dam_geno = parent$dam_geno,
        population_af = population_af,
        error_rate = error_rate
      )
      loglik[[ii, fi]] <- stats$loglik
      effective[[ii, fi]] <- stats$n_effective
    }
  }

  attr(loglik, "effective_marker_count") <- effective
  attr(loglik, "parent_mode") <- family_modes
  loglik
}


#' Compute known-vs-unknown likelihood-ratio diagnostics
#'
#' Convert a family score matrix into top-candidate and known-versus-unknown
#' diagnostics.
#' Higher input scores must indicate better support.
#'
#' @param score_mat Numeric matrix with individuals in rows and families in
#'   columns.
#' @param background Numeric unknown/background score. Supply either one value
#'   shared by all individuals or one value per row of `score_mat`. When
#'   `score_mat` already contains known-family log Bayes factors relative to the
#'   unknown model, use the default value zero.
#' @return Data frame with top-1/top-2 families, score gap, background score,
#'   and known-vs-unknown log-likelihood ratio.
#' @details Top-k ranking follows `options(sibswift.score_backend = )`.
#'   `"cpp"` (the default) requires the compiled top-k kernel; `"R"` selects the
#'   pure-R ranking. A missing symbol or unsafe build stops instead of falling
#'   back to R.
#' @family assignment
#' @examples
#' scores <- matrix(
#'   c(5.2, 2.1, 1.4, 3.3),
#'   nrow = 2,
#'   byrow = TRUE,
#'   dimnames = list(c("T1", "T2"), c("FAM1", "FAM2"))
#' )
#' assignment_diagnostics(scores, background = 0)
#' @export
assignment_diagnostics <- function(score_mat, background = 0) { # nolint: object_length_linter.
  # The public API name is frozen; renaming it belongs to an interface change.
  checkmate::assert_matrix(score_mat, mode = "numeric", min.rows = 1, min.cols = 1)
  checkmate::assert_numeric(background, any.missing = FALSE, min.len = 1)

  if (is.null(rownames(score_mat)) || is.null(colnames(score_mat))) {
    cli::cli_abort("`score_mat` must have row names and column names.")
  }

  if (length(background) == 1L) {
    background <- rep(background, nrow(score_mat))
  } else if (length(background) != nrow(score_mat)) {
    cli::cli_abort("`background` must be scalar or have one value per row of `score_mat`.")
  } else if (!is.null(names(background))) {
    missing_background <- setdiff(rownames(score_mat), names(background))
    if (length(missing_background) > 0) {
      cli::cli_abort("Named `background` values must cover every row of `score_mat`.")
    }
    background <- background[rownames(score_mat)]
  }

  out <- data.frame(
    individual_id = rownames(score_mat),
    top1_family = NA_character_,
    top1_score = NA_real_,
    top2_family = NA_character_,
    top2_score = NA_real_,
    score_gap = NA_real_,
    background_score = NA_real_,
    known_vs_unknown_llr = NA_real_,
    stringsAsFactors = FALSE
  )

  rank_backend <- .score_backend("topk_cpp")
  if (identical(rank_backend, "cpp")) {
    ranked <- .topk_indices_cpp(
      score_mat,
      colnames(score_mat),
      min(2L, ncol(score_mat))
    )
    has_top1 <- !is.na(ranked$score[, 1L])
    top1_index <- ranked$family_index[, 1L]
    out$top1_family[has_top1] <- colnames(score_mat)[top1_index[has_top1]]
    out$top1_score[has_top1] <- ranked$score[has_top1, 1L]
    out$background_score[has_top1] <- background[has_top1]
    out$known_vs_unknown_llr[has_top1] <-
      ranked$score[has_top1, 1L] - background[has_top1]
    has_top2 <- rep(FALSE, nrow(score_mat))
    if (ncol(ranked$score) >= 2L) {
      has_top2 <- !is.na(ranked$score[, 2L])
      top2_index <- ranked$family_index[, 2L]
      out$top2_family[has_top2] <- colnames(score_mat)[top2_index[has_top2]]
      out$top2_score[has_top2] <- ranked$score[has_top2, 2L]
      paired <- has_top1 & has_top2
      out$score_gap[paired] <- ranked$score[paired, 1L] - ranked$score[paired, 2L]
      same_infinite <- paired & is.infinite(ranked$score[, 1L]) &
        ranked$score[, 1L] == ranked$score[, 2L]
      out$score_gap[same_infinite] <- 0
    }
    out$score_gap[has_top1 & !has_top2] <- Inf
    return(out)
  }

  for (ii in seq_len(nrow(score_mat))) {
    scores <- score_mat[ii, ]
    if (all(is.na(scores))) {
      next
    }

    ord <- .rank_family_indices(scores, colnames(score_mat))
    top1 <- ord[[1]]
    top2 <- if (length(ord) >= 2) ord[[2]] else NA_integer_

    bg <- background[[ii]]

    out$top1_family[[ii]] <- colnames(score_mat)[[top1]]
    out$top1_score[[ii]] <- scores[[top1]]
    if (!is.na(top2)) {
      out$top2_family[[ii]] <- colnames(score_mat)[[top2]]
      out$top2_score[[ii]] <- scores[[top2]]
      same_infinite_score <- is.infinite(scores[[top1]]) &&
        identical(scores[[top1]], scores[[top2]])
      out$score_gap[[ii]] <- if (same_infinite_score) {
        0
      } else {
        scores[[top1]] - scores[[top2]]
      }
    } else {
      out$score_gap[[ii]] <- Inf
    }
    out$background_score[[ii]] <- bg
    out$known_vs_unknown_llr[[ii]] <- scores[[top1]] - bg
  }

  out
}

#' Check reference-sibling family-label trust with leave-one-out evidence
#'
#' Return the reference-sibling-level view of [check_reference_records()]. Each reference sibling is
#' excluded from the family model used to score it, and its recorded family,
#' competing families, and the unknown background are normalized jointly.
#'
#' @param genotype Numeric genotype matrix.
#' @param ref_sibs `sibswift_ref_sibs` object or compatible reference-sibling data frame.
#' @param parents Optional parent table or parent list used for parent
#'   likelihood consistency.
#' @param error_rate Scalar or marker-length vector of genotyping error rates.
#'   Defaults to `0.01` when omitted; an explicit value is used unchanged.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker,
#'   in `[0, 1]`. An unnamed scalar is broadcast to every marker; a named
#'   scalar is not broadcast and must name every marker or the call errors.
#'   This is not the `reference_allele` and not the folded minor-allele
#'   frequency. When `NULL`, frequencies come from the supplied parent and
#'   reference-sibling records. After QC, subset by retained marker names.
#' @param ref_sib_mislabel_prior Prior probability that a reference sibling's whole family
#'   label is wrong or unknown.
#' @param min_effective_markers Minimum effective markers for a decisive ref_check.
#' @param n_cores Number of lanes to compute in, passed through to
#'   [check_reference_records()]. `1L` (the default) runs the serial path; the
#'   reference check's own `params$n_cores` and `params$n_cores_requested` record the run.
#'   As in [assign_families()], `"auto"` uses forked workers on Unix except
#'   macOS and uses a socket cluster on macOS and Windows. The backend can be
#'   named with `options(sibswift.parallel_backend = )`. The ref_check refuses
#'   nested parallelism and does not detect outer parallelism; see
#'   [assign_families()] for the full note.
#' @return Data frame with leave-one-out family Bayes factors, posterior
#'   probabilities, suggested labels, responsibilities, and ref_check statuses.
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 4,
#'   n_ref_sibs_per_family = 2, seed = 23
#' )
#' trust <- ref_sib_evidence(sim$genotype, sim$ref_sibs, sim$parents)
#' head(trust)
#' @export
ref_sib_evidence <- function(genotype, ref_sibs, parents = NULL,
                              error_rate = 0.01, population_af = NULL,
                              ref_sib_mislabel_prior = 0.05,
                              min_effective_markers = 20L, n_cores = 1L) {
  checkmate::assert_count(n_cores, positive = TRUE)
  .parallel_guard(n_cores, "ref_sib_evidence()")
  ref_check <- check_reference_records(
    genotype = genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_mislabel_prior = ref_sib_mislabel_prior,
    min_effective_markers = min_effective_markers,
    n_cores = n_cores
  )
  ref_check$ref_sibs
}

#' Check family-level parent record repair candidates
#'
#' Compare the recorded parent pair of each family against role-compatible
#' alternatives and an unsampled-parent background. This function reports
#' suggestions and never modifies the supplied parent records.
#'
#' @param genotype Numeric genotype matrix.
#' @param parents Complete or partial parent table/list.
#' @param family_members Independently selected, high-confidence offspring as a
#'   data frame with `individual_id` and `family_id`, or a named list mapping
#'   families to member IDs. Do not select these members with the parent pair
#'   being checked.
#' @param error_rate Scalar or marker-length vector of genotyping error rates.
#'   Defaults to `0.01` when omitted; an explicit value is used unchanged.
#' @param max_parent_pairs Maximum number of alternative pairs to evaluate. A
#'   truncated comparison cannot confirm the recorded pair.
#' @param population_af Optional named numeric vector of dosage-allele
#'   frequencies (the allele counted by dosage `2`), one value per marker,
#'   in `[0, 1]`. An unnamed scalar is broadcast to every marker; a named
#'   scalar is not broadcast and must name every marker or the call errors.
#'   This is not the `reference_allele` and not the folded minor-allele
#'   frequency. When `NULL`, frequencies come from the supplied parent and
#'   reference-sibling records. After QC, subset by retained marker names.
#' @param min_parent_support Minimum number of usable family members required
#'   for a decisive parent ref_check.
#' @param min_effective_markers Minimum effective markers required for each
#'   supporting family member.
#' @param tau_parent_bf Minimum alternative-versus-recorded log-likelihood gain
#'   required to flag a possible parent error.
#' @return Data frame with recorded and alternative parent-pair evidence.
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 4,
#'   n_ref_sibs_per_family = 2, seed = 29
#' )
#' offspring <- grep("_OFF", rownames(sim$genotype), value = TRUE)
#' members <- split(offspring, sim$true_labels[offspring])
#' repair <- parent_repair_candidates(sim$genotype, sim$parents, members)
#' head(repair)
#' @export
parent_repair_candidates <- function(genotype, parents, family_members,
                               error_rate = 0.01,
                               max_parent_pairs = 10000,
                               population_af = NULL,
                               min_parent_support = 2L,
                               min_effective_markers = 20L,
                               tau_parent_bf = log(100)) {
  .validate_genotype_matrix(genotype)
  checkmate::assert_count(max_parent_pairs, positive = TRUE)
  checkmate::assert_count(min_parent_support)
  checkmate::assert_count(min_effective_markers)
  members <- .normalize_family_members(family_members)
  ref_sibs <- do.call(rbind, lapply(names(members), function(family_id) {
    data.frame(
      individual_id = members[[family_id]],
      family_id = family_id,
      weight = 1,
      stringsAsFactors = FALSE
    )
  }))
  parent_entries <- .normalize_parents(parents, genotype)
  .validate_ref_sib_families(parent_entries, ref_sibs)
  ref_sib_object <- .prepare_ref_sibs(ref_sibs, genotype)
  error_rate <- .normalize_marker_vector(
    error_rate,
    ncol(genotype),
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = colnames(genotype)
  )
  background <- .reference_background(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    population_af = population_af
  )
  member_check <- data.frame(
    individual_id = ref_sib_object$individual_id,
    responsibility = 1,
    status = "CONFIRMED",
    loo_converged = TRUE,
    peer_ref_sib_count = as.integer(table(factor(
      ref_sib_object$family_id,
      levels = unique(ref_sib_object$family_id)
    ))[match(ref_sib_object$family_id, unique(ref_sib_object$family_id))]) - 1L,
    stringsAsFactors = FALSE
  )
  .check_parent_records(
    genotype = genotype,
    parent_entries = parent_entries,
    ref_sibs = ref_sib_object,
    ref_sib_check = member_check,
    population_af = background$population_af,
    error_rate = error_rate,
    parent_error_prior = 0.01,
    tau_parent_bf = tau_parent_bf,
    tau_bundle_bf = 0,
    min_parent_posterior = 0.95,
    min_effective_markers = min_effective_markers,
    min_parent_support = min_parent_support,
    max_parent_pairs = max_parent_pairs,
    ref_sib_contamination = 0,
    ref_sib_mislabel_prior = 0.01,
    max_bundle_states = 4096L,
    mode_aware_support = FALSE
  )
}

.mode_label <- function(n_known_parents, n_ref_sibs) {
  if (n_known_parents >= 2 && n_ref_sibs > 0) {
    "trio_ref_sib"
  } else if (n_known_parents == 1 && n_ref_sibs > 0) {
    "duo_ref_sib"
  } else if (n_known_parents == 0 && n_ref_sibs > 0) {
    "ref_sib_only"
  } else if (n_known_parents >= 2) {
    "trio_no_ref_sib"
  } else if (n_known_parents == 1) {
    "duo_no_ref_sib"
  } else {
    "unsupported"
  }
}

.parent_mode <- function(parent) {
  has_sire <- .entry_has_parent(parent, "sire")
  has_dam <- .entry_has_parent(parent, "dam")
  if (has_sire && has_dam) {
    "trio"
  } else if (has_sire) {
    "duo_sire"
  } else if (has_dam) {
    "duo_dam"
  } else {
    "no_parent"
  }
}

.normalize_parents <- function(parents, genotype = NULL) {
  if (is.null(parents)) {
    return(list())
  }
  if (is.data.frame(parents)) {
    return(.parents_from_df(parents, genotype))
  }
  .parents_from_list(parents, genotype)
}

.parents_from_df <- function(parents, genotype) {
  if (!"family_id" %in% names(parents)) {
    cli::cli_abort("Parent data frames must contain a `family_id` column.")
  }
  parents$family_id <- as.character(parents$family_id)
  invalid_family <- anyNA(parents$family_id) || any(parents$family_id == "") ||
    anyDuplicated(parents$family_id)
  if (invalid_family) {
    cli::cli_abort("Parent data frames must contain unique, non-missing `family_id` values.")
  }
  entries <- lapply(seq_len(nrow(parents)), function(index) {
    sire_id <- .optional_id(parents, "sire_id", index)
    dam_id <- .optional_id(parents, "dam_id", index)
    .validate_sire_dam_ids(sire_id, dam_id)
    sire_geno <- .align_optional_genotype(
      .parent_genotype_from_id(sire_id, genotype),
      genotype,
      "sire_geno"
    )
    dam_geno <- .align_optional_genotype(
      .parent_genotype_from_id(dam_id, genotype),
      genotype,
      "dam_geno"
    )
    list(
      family_id = parents$family_id[[index]],
      sire_id = sire_id,
      dam_id = dam_id,
      sire_geno = sire_geno,
      dam_geno = dam_geno
    )
  })
  names(entries) <- parents$family_id
  entries
}

.parents_from_list <- function(parents, genotype) {
  checkmate::assert_list(parents)
  if (length(parents) == 0L) {
    return(list())
  }
  parent_names <- names(parents)
  if (is.null(parent_names) || anyNA(parent_names) || any(parent_names == "") || anyDuplicated(parent_names)) {
    cli::cli_abort("Parent lists must be named by unique family IDs.")
  }
  entries <- Map(.parent_entry, parents, parent_names, MoreArgs = list(
    genotype = genotype
  ))
  names(entries) <- parent_names
  entries
}

.parent_entry <- function(parent, family_id, genotype) {
  if (!is.list(parent)) {
    cli::cli_abort("Each parent entry must be a list.")
  }
  supplied_family <- if ("family_id" %in% names(parent)) {
    as.character(parent$family_id)
  } else {
    family_id
  }
  if (length(supplied_family) != 1L || is.na(supplied_family) ||
        !nzchar(supplied_family) || !identical(supplied_family, family_id)) {
    cli::cli_abort("Each parent entry's `family_id` must match its name in the parent list.")
  }
  sire_id <- .parent_field_id(parent, "sire_id")
  dam_id <- .parent_field_id(parent, "dam_id")
  sire_geno <- if ("sire_geno" %in% names(parent)) parent$sire_geno else NULL
  dam_geno <- if ("dam_geno" %in% names(parent)) parent$dam_geno else NULL
  .require_parent_id(sire_id, sire_geno, "sire_geno")
  .require_parent_id(dam_id, dam_geno, "dam_geno")
  .validate_sire_dam_ids(sire_id, dam_id)
  list(
    family_id = family_id,
    sire_id = sire_id,
    dam_id = dam_id,
    sire_geno = .resolve_parent_geno(sire_geno, sire_id, genotype, "sire_geno"),
    dam_geno = .resolve_parent_geno(dam_geno, dam_id, genotype, "dam_geno")
  )
}

.parent_field_id <- function(parent, field) {
  if (!field %in% names(parent) || length(parent[[field]]) == 0L) {
    return(NA_character_)
  }
  if (length(parent[[field]]) != 1L) {
    cli::cli_abort("{.arg {field}} must contain one parent ID.")
  }
  if (is.na(parent[[field]]) || !nzchar(as.character(parent[[field]]))) {
    return(NA_character_)
  }
  as.character(parent[[field]])
}

.require_parent_id <- function(parent_id, parent_geno, arg) {
  if (!.has_id(parent_id) && .has_genetic_evidence(parent_geno)) {
    cli::cli_abort("A supplied {.arg {arg}} requires a traceable parent ID.")
  }
  invisible(TRUE)
}

.validate_sire_dam_ids <- function(sire_id, dam_id) {
  if (.has_id(sire_id) && .has_id(dam_id) &&
        identical(as.character(sire_id), as.character(dam_id))) {
    cli::cli_abort("A sire and dam cannot be the same individual.")
  }
  invisible(TRUE)
}

.resolve_parent_geno <- function(parent_geno, parent_id, genotype, arg) {
  if (is.null(parent_geno)) {
    parent_geno <- .parent_genotype_from_id(parent_id, genotype)
  }
  resolved <- .align_optional_genotype(parent_geno, genotype, arg)
  if (is.null(genotype) || !.has_id(parent_id) || is.null(resolved)) {
    return(resolved)
  }
  expected <- as.numeric(genotype[as.character(parent_id), , drop = TRUE])
  if (!identical(as.numeric(resolved), expected)) {
    cli::cli_abort(
      "{.arg {arg}} does not match the genotype row for parent {.val {parent_id}}."
    )
  }
  resolved
}

.parent_genotype_from_id <- function(parent_id, genotype) {
  if (!.has_id(parent_id)) {
    return(NULL)
  }
  if (is.null(genotype)) {
    return(NULL)
  }
  if (!parent_id %in% rownames(genotype)) {
    cli::cli_abort("Parent {.val {parent_id}} not found in genotype matrix.")
  }
  .genotype_row(genotype, parent_id)
}

.align_optional_genotype <- function(parent_geno, genotype, arg) {
  if (!.has_genetic_evidence(parent_geno)) {
    return(NULL)
  }

  if (!is.atomic(parent_geno) || is.matrix(parent_geno)) {
    cli::cli_abort("{.arg {arg}} must be an atomic genotype vector when supplied.")
  }

  parent_names <- names(parent_geno)
  parent_geno <- stats::setNames(as.numeric(parent_geno), parent_names)
  invalid <- !is.na(parent_geno) & !parent_geno %in% c(0, 1, 2)
  if (any(invalid)) {
    cli::cli_abort("{.arg {arg}} must use dosage encoding 0/1/2/NA.")
  }

  if (!is.null(genotype)) {
    if (is.null(names(parent_geno))) {
      if (length(parent_geno) != ncol(genotype)) {
        cli::cli_abort("{.arg {arg}} must have one value per genotype marker.")
      }
      names(parent_geno) <- colnames(genotype)
    }

    missing_markers <- setdiff(colnames(genotype), names(parent_geno))
    if (length(missing_markers) > 0) {
      cli::cli_abort("{.arg {arg}} must contain all genotype markers.")
    }
    parent_geno <- parent_geno[colnames(genotype)]
  }

  parent_geno
}

.optional_id <- function(dat, col, row) {
  if (!col %in% names(dat)) {
    return(NA_character_)
  }
  value <- dat[[col]][[row]]
  if (.has_id(value)) as.character(value) else NA_character_
}

.has_id <- function(value) {
  length(value) == 1 && !is.na(value) && nzchar(as.character(value))
}

.has_genetic_evidence <- function(genotype) {
  !is.null(genotype) && length(genotype) > 0L && any(!is.na(genotype))
}

.entry_has_parent <- function(parent, which = c("sire", "dam")) {
  which <- match.arg(which)
  .has_genetic_evidence(parent[[paste0(which, "_geno")]])
}

.normalize_ref_sibs <- function(ref_sibs, genotype = NULL) {
  if (is.null(ref_sibs)) {
    return(data.frame(
      individual_id = character(0),
      family_id = character(0),
      weight = numeric(0),
      stringsAsFactors = FALSE
    ))
  }

  if (!is.data.frame(ref_sibs)) {
    cli::cli_abort("`ref_sibs` must be a data frame or `sibswift_ref_sibs` object.")
  }

  required_cols <- c("individual_id", "family_id")
  if (!all(required_cols %in% names(ref_sibs))) {
    cli::cli_abort("`ref_sibs` must contain `individual_id` and `family_id` columns.")
  }

  ref_sibs <- as.data.frame(ref_sibs, stringsAsFactors = FALSE)
  ref_sibs$individual_id <- as.character(ref_sibs$individual_id)
  ref_sibs$family_id <- as.character(ref_sibs$family_id)
  if (!"weight" %in% names(ref_sibs)) {
    ref_sibs$weight <- 1
  }
  .validate_ref_sib_weights(ref_sibs$weight)

  if (anyNA(ref_sibs$individual_id) || any(ref_sibs$individual_id == "") || anyDuplicated(ref_sibs$individual_id)) {
    cli::cli_abort("`ref_sibs$individual_id` must be unique and non-missing.")
  }
  if (anyNA(ref_sibs$family_id) || any(ref_sibs$family_id == "")) {
    cli::cli_abort("`ref_sibs$family_id` must be non-missing.")
  }

  if (!is.null(genotype)) {
    missing_ids <- setdiff(ref_sibs$individual_id, rownames(genotype))
    if (length(missing_ids) > 0) {
      cli::cli_abort("Reference-sibling individuals not found in genotype matrix.")
    }
  }

  ref_sibs
}

.prepare_ref_sibs <- function(ref_sibs, genotype) {
  ref_sibs <- .normalize_ref_sibs(ref_sibs, genotype)
  ref_sib_geno <- attr(ref_sibs, "geno")
  if (is.null(ref_sib_geno)) {
    ref_sib_geno <- genotype[ref_sibs$individual_id, , drop = FALSE]
  }
  if (is.null(colnames(ref_sib_geno)) || anyDuplicated(colnames(ref_sib_geno)) || anyNA(colnames(ref_sib_geno))) {
    cli::cli_abort("Reference-sibling genotypes must have unique marker names.")
  }
  missing_markers <- setdiff(colnames(genotype), colnames(ref_sib_geno))
  if (length(missing_markers) > 0) {
    cli::cli_abort("Reference-sibling genotypes must contain all genotype markers.")
  }
  ref_sib_geno <- ref_sib_geno[ref_sibs$individual_id, colnames(genotype), drop = FALSE]
  storage.mode(ref_sib_geno) <- "numeric"
  expected <- genotype[ref_sibs$individual_id, colnames(genotype), drop = FALSE]
  storage.mode(expected) <- "numeric"
  if (!identical(as.numeric(ref_sib_geno), as.numeric(expected))) {
    cli::cli_abort(
      "Stored reference-sibling genotypes do not match their rows in the genotype matrix."
    )
  }
  structure(ref_sibs, class = c("sibswift_ref_sibs", "data.frame"), geno = ref_sib_geno)
}

.normalize_marker_vector <- function(x, n_markers, arg, lower, upper,
                                          marker_ids = NULL,
                                          allow_named_scalar = TRUE) {
  checkmate::assert_numeric(x, any.missing = FALSE, min.len = 1)
  if (length(x) == 1L && (is.null(names(x)) || allow_named_scalar)) {
    x <- rep(unname(x), n_markers)
  } else if (length(x) != n_markers) {
    if (length(x) == 1L) {
      cli::cli_abort(c(
        "A named {.arg {arg}} scalar cannot be broadcast across markers.",
        "i" = "Supply one value per marker, or use an unnamed scalar for a common value."
      ))
    }
    cli::cli_abort("{.arg {arg}} must be a scalar or have one value per marker.")
  }
  if (!is.null(names(x)) && !is.null(marker_ids)) {
    if (anyNA(names(x)) || any(names(x) == "") || anyDuplicated(names(x))) {
      cli::cli_abort("Named {.arg {arg}} values must have unique, non-missing marker names.")
    }
    if (!setequal(names(x), marker_ids)) {
      cli::cli_abort("Named {.arg {arg}} values must match the genotype marker IDs exactly.")
    }
    x <- x[marker_ids]
  }
  if (any(x < lower) || any(x >= upper)) {
    cli::cli_abort("{.arg {arg}} must be in [{lower}, {upper}).")
  }
  x
}

.population_af <- function(genotype, population_af = NULL) {
  if (is.null(population_af)) {
    af <- colMeans(genotype, na.rm = TRUE) / 2
    af[is.nan(af) | is.na(af)] <- 0.5
    return(pmin(pmax(af, 0), 1))
  }

  af <- .normalize_marker_vector(
    population_af,
    ncol(genotype),
    "population_af",
    lower = 0,
    upper = 1 + .Machine$double.eps,
    marker_ids = colnames(genotype),
    allow_named_scalar = FALSE
  )
  pmin(pmax(af, 0), 1)
}

.offspring_loglik <- function(child_geno, sire_geno, dam_geno,
                                   population_af, error_rate) {
  loglik <- 0
  n_effective <- 0L

  for (jj in seq_along(child_geno)) {
    obs <- child_geno[[jj]]
    if (is.na(obs)) {
      next
    }

    sire_known <- !is.null(sire_geno) && !is.na(sire_geno[[jj]])
    dam_known <- !is.null(dam_geno) && !is.na(dam_geno[[jj]])
    if (!sire_known && !dam_known) {
      next
    }

    p_sire <- if (sire_known) sire_geno[[jj]] / 2 else population_af[[jj]]
    p_dam <- if (dam_known) dam_geno[[jj]] / 2 else population_af[[jj]]
    true_prob <- c(
      (1 - p_sire) * (1 - p_dam),
      p_sire * (1 - p_dam) + (1 - p_sire) * p_dam,
      p_sire * p_dam
    )

    emission <- rep(error_rate[[jj]] / 2, 3)
    emission[[as.integer(obs) + 1L]] <- 1 - error_rate[[jj]]
    p_obs <- sum(true_prob * emission)
    loglik <- loglik + if (p_obs > 0) log(p_obs) else -Inf
    n_effective <- n_effective + 1L
  }

  list(loglik = loglik, n_effective = n_effective)
}


.normalize_family_members <- function(family_members) {
  if (is.data.frame(family_members)) {
    required <- c("individual_id", "family_id")
    if (!all(required %in% names(family_members))) {
      cli::cli_abort("`family_members` data frames must contain `individual_id` and `family_id`.")
    }
    split(as.character(family_members$individual_id), as.character(family_members$family_id))
  } else {
    checkmate::assert_list(family_members, min.len = 1, names = "unique")
    lapply(family_members, as.character)
  }
}

.top_r_weighted_mean <- function(scores, weights, top_r) {
  valid <- !is.na(scores) & !is.na(weights)
  if (!any(valid)) {
    return(NA_real_)
  }

  scores <- scores[valid]
  weights <- weights[valid]
  ord <- order(scores, decreasing = TRUE)
  keep <- ord[seq_len(min(top_r, length(ord)))]
  if (sum(weights[keep]) <= 0) {
    return(NA_real_)
  }
  stats::weighted.mean(scores[keep], weights[keep])
}

# The tie-break must not vary with locale: the default `order()` character
# ordering depends on the runtime locale, while the C++ `topk_cpp` uses
# `strcmp` (byte order). `method = "radix"` sorts characters in the C locale
# (byte order); under ASCII it gives the same result as the default, and for
# non-ASCII family IDs that tie exactly, both backends still return the same
# top-k. radix requires the second key to be a vector compared as characters:
# a factor is sorted by its level integer codes (silently dropping the label
# byte order), while NULL/zero-length family_ids (the empty-reference path)
# raises "argument 2 is not a vector"; convert with as.character first to get
# a character vector. The C++ kernel accepts character vectors only, not
# factors.
.rank_family_indices <- function(scores, family_ids) {
  valid <- !is.na(scores)
  index <- which(valid)
  index[order(-scores[valid], as.character(family_ids[valid]), na.last = NA, method = "radix")]
}
