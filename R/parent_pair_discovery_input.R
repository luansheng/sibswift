# ============================================================================
# parent_pair_discovery_input.R — Input preparation for zero-registration
# candidate parent-pair discovery
# ============================================================================

#' Prepare inputs for zero-registration parent-pair discovery
#'
#' Validate and align the inputs used by candidate parent-pair discovery when
#' no registered family, reference-sibling record, or reference check is available.
#'
#' @param genotype A numeric matrix with individuals in rows and markers in
#'   columns, encoded as dosage `0/1/2/NA`.
#' @param candidate_parents An `sibswift_candidate_parents` catalog with unique
#'   `parent_id` values and roles `SIRE` or `DAM`. Its `geno` attribute must
#'   match the candidate rows in `genotype`. `parent_id` is normalized to
#'   character before validation and in the returned catalog; numeric and
#'   factor IDs therefore keep character-based row lookup downstream.
#' @param test_ids Character vector of test-individual IDs present in
#'   `genotype`. `NULL` means every genotype row that is not a candidate
#'   parent.
#' @param population_af Optional dosage-allele frequencies (the allele counted
#'   by dosage `2`): a scalar or one value per marker in `[0, 1]`. Named values
#'   are aligned by marker ID; unnamed values follow marker column order. Only
#'   an unnamed scalar is broadcast; a named scalar must name every marker or
#'   the call errors. When `NULL`, frequencies are estimated from
#'   candidate-parent rows only. This is not the `reference_allele` or folded
#'   minor-allele frequency.
#' @param error_rate A scalar or one value per marker in `[0, 1)`. Defaults to
#'   `0.01` when omitted.
#' @param parent_role `"pair"` requires at least one usable `SIRE` and one
#'   usable `DAM` candidate. `"dam"` or `"sire"` (single-parent discovery,
#'   design §4.6.8) requires at least one usable candidate of that role only;
#'   catalog rows of the other role are kept, are not searched, and still
#'   contribute to estimated frequencies when `population_af = NULL`.
#' @return A list with `test_ids`, `candidate_parents`, `population_af`,
#'   `error_rate`, and `background_metadata`. `candidate_parents` is returned
#'   with character `parent_id` and its original `geno` row order. The metadata contains
#'   `frequency_source`, `sample_ids`, `marker_ids`, `n_reference_samples`,
#'   `n_all_missing_markers`, `candidate_observation_counts`, and
#'   `zero_observation_candidate_ids`. `candidate_observation_counts` is an
#'   integer vector named by `marker_ids`.
#' @details
#' Candidate parents are a convenience reference, not a validated population
#' sample. With `population_af = NULL`, only candidate-parent rows with at
#' least one observed call contribute; test individuals and other genotype rows
#' are excluded. A warning is issued when fewer than 20 usable candidate parents
#' contribute.
#'
#' Catalog parents with no observed calls are listed in
#' `zero_observation_candidate_ids` and trigger a warning naming up to five of
#' them. Markers with no observed candidate-parent call receive frequency 0.5,
#' matching the package's existing frequency rule. Those markers are counted in
#' `n_all_missing_markers` and trigger a separate warning, even when at least
#' 20 usable candidate parents contributed.
#'
#' `candidate_parents` must already be aligned to `genotype`: the same markers
#' in the same order, and the same genotypes for each candidate row. Unique
#' parent IDs mean one individual cannot hold both the `SIRE` and `DAM` role,
#' so a self-pair cannot be introduced through duplicated catalog records.
#' @noRd
.prepare_parent_pair_input <- function(genotype, candidate_parents, # nolint: object_length_linter.
                                            test_ids = NULL,
                                            population_af = NULL,
                                            error_rate = 0.01,
                                            parent_role = "pair") {
  checkmate::assert_choice(parent_role, c("pair", "dam", "sire"))
  .validate_genotype_matrix(genotype)
  marker_ids <- colnames(genotype)
  n_markers <- ncol(genotype)

  checkmate::assert_character(test_ids, null.ok = TRUE, any.missing = FALSE)
  error_rate <- .normalize_marker_vector(
    error_rate,
    n_markers,
    "error_rate",
    lower = 0,
    upper = 1,
    marker_ids = marker_ids
  )

  if (is.data.frame(candidate_parents) &&
      "parent_id" %in% names(candidate_parents)) {
    candidate_parents$parent_id <- as.character(candidate_parents$parent_id)
  }
  .validate_candidate_parents( # nolint: object_usage_linter.
    candidate_parents,
    n_markers = n_markers,
    marker_ids = marker_ids
  )
  if (nrow(candidate_parents) == 0L) {
    cli::cli_abort(c(
      "`candidate_parents` must contain at least one candidate parent.",
      "i" = "Zero-registration discovery still requires a genotyped candidate roster."
    ))
  }

  candidate_ids <- as.character(candidate_parents$parent_id)
  missing_candidates <- setdiff(candidate_ids, rownames(genotype))
  if (length(missing_candidates) > 0L) {
    cli::cli_abort(c(
      "Candidate parents were not found in `genotype`.",
      "x" = "Missing: {.val {utils::head(missing_candidates, 5L)}}"
    ))
  }

  candidate_geno <- attr(candidate_parents, "geno")
  genotype_candidate_rows <- genotype[candidate_ids, , drop = FALSE]
  if (!identical(as.numeric(candidate_geno), as.numeric(genotype_candidate_rows))) {
    cli::cli_abort(c(
      "`attr(candidate_parents, \"geno\")` must match the candidate rows in `genotype`.",
      "i" = "The candidate catalog and `genotype` must come from the same source."
    ))
  }

  roles <- as.character(candidate_parents$role)
  usable <- .x_rankable_parents(genotype, candidate_ids) # nolint: object_usage_linter.
  .check_parent_pair_roles(roles, usable, parent_role)

  if (is.null(test_ids)) {
    test_ids <- setdiff(rownames(genotype), candidate_ids)
  } else {
    test_ids <- unname(as.character(test_ids))
    if (any(!nzchar(test_ids))) {
      cli::cli_abort("`test_ids` must contain non-empty individual IDs.")
    }
    if (anyDuplicated(test_ids)) {
      cli::cli_abort("`test_ids` must contain unique individual IDs.")
    }
    missing_tests <- setdiff(test_ids, rownames(genotype))
    if (length(missing_tests) > 0L) {
      cli::cli_abort(c(
        "Test individuals were not found in `genotype`.",
        "x" = "Missing: {.val {utils::head(missing_tests, 5L)}}"
      ))
    }
  }

  if (length(test_ids) == 0L) {
    cli::cli_abort(c(
      "No test individuals are available for parent-pair discovery.",
      "i" = "Supply `test_ids` or add non-candidate rows to `genotype`."
    ))
  }

  overlap <- intersect(test_ids, candidate_ids)
  if (length(overlap) > 0L) {
    cli::cli_abort(c(
      "Test individuals must not also be candidate parents.",
      "x" = "Overlapping IDs: {.val {utils::head(overlap, 5L)}}",
      "i" = "Candidate parents define the searched pairs; a test row cannot also enter that roster."
    ))
  }

  candidate_observation_counts <- as.integer(colSums(!is.na(candidate_geno)))
  names(candidate_observation_counts) <- marker_ids
  zero_observation_candidate_ids <- candidate_ids[!usable]
  n_zero_candidates <- length(zero_observation_candidate_ids)
  if (n_zero_candidates > 0L) {
    cli::cli_warn(c(
      sprintf(
        "%d candidate parent%s %s no observed genotype calls and no genotype evidence for pair scoring.",
        n_zero_candidates,
        if (n_zero_candidates == 1L) "" else "s",
        if (n_zero_candidates == 1L) "has" else "have"
      ),
      "x" = "Excluded IDs: {.val {utils::head(zero_observation_candidate_ids, 5L)}}"
    ))
  }

  if (is.null(population_af)) {
    reference_ids <- candidate_ids[usable]
    if (!identical(parent_role, "pair") && length(reference_ids) == 1L) {
      cli::cli_abort(c(
        "Single-parent discovery requires `population_af` with only one usable parent in the catalog.",
        "i" = "Supply allele frequencies estimated from an independent population reference."
      ))
    }
    reference_geno <- genotype[reference_ids, , drop = FALSE]
    population_af <- .population_af(reference_geno)
    zero_observation_markers <- marker_ids[candidate_observation_counts == 0L]
    n_zero_markers <- length(zero_observation_markers)
    background_metadata <- list(
      frequency_source = "candidate_parents_unvalidated",
      sample_ids = reference_ids,
      marker_ids = marker_ids,
      n_reference_samples = length(reference_ids),
      n_all_missing_markers = n_zero_markers,
      candidate_observation_counts = candidate_observation_counts,
      zero_observation_candidate_ids = zero_observation_candidate_ids
    )
    if (n_zero_markers > 0L) {
      cli::cli_warn(c(
        sprintf(
          "%d marker%s %s no candidate-parent observations and received allele frequency 0.5.",
          n_zero_markers,
          if (n_zero_markers == 1L) "" else "s",
          if (n_zero_markers == 1L) "has" else "have"
        ),
        "x" = "Markers: {.val {utils::head(zero_observation_markers, 5L)}}"
      ))
    }
    min_reference_samples <- 20L
    if (length(reference_ids) < min_reference_samples) {
      cli::cli_warn(c(
        "Population allele frequencies were estimated from a small candidate-parent reference.",
        "i" = "Only {length(reference_ids)} usable parent{?s} contributed.",
        "i" = "Candidate parents are not a validated population reference; supply `population_af` if available."
      ))
    }
  } else {
    population_af <- .population_af(genotype, population_af)
    background_metadata <- list(
      frequency_source = "user_supplied",
      sample_ids = character(0),
      marker_ids = marker_ids,
      n_reference_samples = 0L,
      n_all_missing_markers = 0L,
      candidate_observation_counts = candidate_observation_counts,
      zero_observation_candidate_ids = zero_observation_candidate_ids
    )
  }

  list(
    test_ids = test_ids,
    candidate_parents = candidate_parents,
    population_af = population_af,
    error_rate = error_rate,
    background_metadata = background_metadata
  )
}

#' Check that the searched candidate roles are usable
#'
#' `"pair"` requires one usable `SIRE` and one usable `DAM`. A single-parent
#' role (design §4.6.8) requires only its own role and announces how many
#' catalog rows of the other role are kept but not searched.
#'
#' @param roles Character catalog roles, `SIRE` or `DAM`.
#' @param usable Logical; whether each catalog row has an observed call.
#' @param parent_role One of `"pair"`, `"dam"`, or `"sire"`.
#' @return `NULL`, invisibly; aborts when a searched role has no usable row.
#' @noRd
.check_parent_pair_roles <- function(roles, usable, parent_role) {
  if (identical(parent_role, "pair")) {
    if (!any(roles == "SIRE" & usable)) {
      cli::cli_abort(c(
        "At least one usable {.val SIRE} candidate is required.",
        "x" = "No SIRE candidate has an observed genotype call."
      ))
    }
    if (!any(roles == "DAM" & usable)) {
      cli::cli_abort(c(
        "At least one usable {.val DAM} candidate is required.",
        "x" = "No DAM candidate has an observed genotype call."
      ))
    }
  } else {
    searched <- toupper(parent_role)
    if (!any(roles == searched & usable)) {
      cli::cli_abort(c(
        sprintf(
          "At least one usable {.val %s} candidate is required for `parent_role = \"%s\"`.",
          searched, parent_role
        ),
        "x" = sprintf("No %s candidate has an observed genotype call.", searched)
      ))
    }
    n_other <- sum(roles != searched)
    if (n_other > 0L) {
      cli::cli_inform(c(
        "i" = sprintf(
          "%d candidate parent%s outside role %s %s not searched.",
          n_other, if (n_other == 1L) "" else "s", searched,
          if (n_other == 1L) "is" else "are"
        ),
        " " = paste0(
          "With `population_af = NULL` their calls still contribute to the ",
          "estimated allele frequencies."
        )
      ))
    }
  }
  invisible(NULL)
}
