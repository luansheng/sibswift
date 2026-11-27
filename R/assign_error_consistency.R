# ============================================================================
# assign_error_consistency.R — post-assignment genotyping-error consistency
# ============================================================================
#
# Read-only diagnostic: it never changes an assignment, score, rejection reason
# or parallel path. Shared helpers used by decision code stay in R/assign.R.

# Design section 4.2.2 "pre-slim observation copy". The diagnostic reads the
# matrices assembled before `.slim_node_matrices()` drops X/L columns.
# The copy is read-only and never enters the result.
.ec_observation_copy <- function(result, enabled) {
  if (!isTRUE(enabled)) {
    return(NULL)
  }
  list(
    conflict_matrix = result$conflict_matrix,
    conflict_effective_marker_count = result$conflict_effective_marker_count
  )
}

# Direct callers (tests and internal recomputation) carry no separate pre-slim
# copy. Falling back to the published matrices is safe for them because the two
# assemblies coincide whenever no columns were dropped.
.ec_resolve_observation <- function(observation, result) {
  if (!is.null(observation)) {
    return(observation)
  }
  list(
    conflict_matrix = result$conflict_matrix,
    conflict_effective_marker_count = result$conflict_effective_marker_count
  )
}

# Registered-family columns must survive slimming bit for bit. A difference
# means the observation copy and the published matrix are not the same
# assembly, so no reading taken from either side would be traceable.
.ec_check_observation <- function(observation, result, registered) {
  if (length(registered) == 0L) {
    return(invisible(TRUE))
  }
  fields <- c("conflict_matrix", "conflict_effective_marker_count")
  for (field in fields) {
    copy <- observation[[field]]
    published <- result[[field]]
    if (!is.matrix(copy) || !is.matrix(published)) {
      .ec_abort(
        "The pre-slim observation copy is not a matrix.",
        sprintf("Field: %s.", field)
      )
    }
    missing_copy <- setdiff(registered, colnames(copy))
    missing_published <- setdiff(registered, colnames(published))
    if (length(missing_copy) > 0L || length(missing_published) > 0L) {
      .ec_abort(
        "Registered family columns are missing from an observation matrix.",
        sprintf(
          paste0(
            "Field %s; missing from the pre-slim copy: %s; ",
            "missing from the published matrix: %s."
          ),
          field,
          if (length(missing_copy) == 0L) {
            "none"
          } else {
            paste(missing_copy, collapse = ", ")
          },
          if (length(missing_published) == 0L) {
            "none"
          } else {
            paste(missing_published, collapse = ", ")
          }
        )
      )
    }
    if (!identical(rownames(copy), rownames(published))) {
      .ec_abort(
        "The pre-slim copy and the published matrix cover different individuals.",
        sprintf("Field: %s.", field)
      )
    }
    if (!identical(
      copy[, registered, drop = FALSE],
      published[, registered, drop = FALSE]
    )) {
      .ec_abort(
        "Registered family columns differ between the pre-slim copy and the published matrix.",
        sprintf("Field: %s.", field)
      )
    }
  }
  invisible(TRUE)
}

# Append the read-only diagnostic after the final result is settled. The
# parent object and predictive model are the pair behind the published Static
# conflict matrix. An empty reference has no parent object to read.
.ec_append <- function(result, mode, scoring_parents, predictive, genotype,
                            error_rate, error_rate_mode = NULL,
                            error_rate_mode_note = NA_character_,
                            observation = NULL) {
  if (mode == "none") {
    return(result)
  }
  final_registered <- .ec_registered(result$reference_family_table)
  observation <- .ec_resolve_observation(observation, result)
  .ec_check_observation(observation, result, final_registered)
  sources <- .ec_final_sources(final_registered)
  diagnostic_parents <- if (sources$parent_source == "none" ||
    length(scoring_parents) == 0L) {
    NULL
  } else {
    scoring_parents
  }
  # A reference built only from reference siblings registers families and publishes a
  # conflict matrix without carrying any parent record at all. The diagnostic
  # can still run -- every family will report `no_trio` and the overall count
  # will be zero -- so label the source truthfully as `"none"` instead of
  # claiming a parent object that does not exist. The conflict-matrix label
  # still names the assembly that produced the published matrix.
  parent_source <- if (is.null(diagnostic_parents)) {
    "none"
  } else {
    sources$parent_source
  }
  result$error_consistency <- .error_consistency(
    assignment = result$assignment,
    conflict_matrix = observation$conflict_matrix,
    effective_count = observation$conflict_effective_marker_count,
    conflict_probability = predictive$conflict_probability,
    genotype = genotype,
    parents = diagnostic_parents,
    error_rate = error_rate,
    reference_family_table = result$reference_family_table,
    parent_source = parent_source,
    conflict_matrix_source = sources$conflict_matrix_source,
    mode = mode,
    error_rate_mode = error_rate_mode,
    error_rate_mode_note = error_rate_mode_note
  )
  result
}

# The shape that enters a call and, when it had to be inferred, the note that
# says so. A supplied rate keeps the shape recorded at the call site; an
# unsupplied rate reads the shape the frozen ref_check recorded before it expanded
# its own copy. Checks created before that field existed carry only the expanded
# vector, so its length cannot recover a scalar input: infer from the length and
# label the result as inferred.
.ec_input_mode <- function(supplied, supplied_mode,
                                reference_check = NULL) {
  if (supplied || is.null(reference_check)) {
    return(list(mode = supplied_mode, note = NA_character_))
  }
  recorded <- reference_check$error_rate_mode
  if (is.character(recorded) && length(recorded) == 1L &&
      !is.na(recorded) && recorded %in% c("scalar", "marker_vector")) {
    return(list(mode = recorded, note = NA_character_))
  }
  list(
    mode = .error_rate_shape(reference_check$error_rate),
    note = "inferred"
  )
}

# Direct diagnostic calls hand in the rate before it is expanded inside
# `.error_consistency()`, so an absent shape is readable from its length.
.ec_mode_from_rate <- function(mode, error_rate) {
  if (is.null(mode)) {
    return(.error_rate_shape(error_rate))
  }
  mode
}

.ec_final_sources <- function(final_registered) {
  if (length(final_registered) == 0L) {
    return(list(
      parent_source = "none",
      conflict_matrix_source = "empty_reference"
    ))
  }
  list(
    parent_source = "raw_scoring_parents",
    conflict_matrix_source = "raw"
  )
}

# ============================================================================
# Post-assignment genotyping-error consistency (design section 4.2.2)
# ============================================================================

#' Post-assignment genotyping-error consistency diagnostic
#'
#' Compares the Mendelian conflicts observed on the `ASSIGNED` set with the
#' conflicts the same calls would produce under the error rate the assignment
#' actually used. The comparison is read-only: it changes no decision, writes
#' no error rate back, and never starts a re-ref_check or a re-assignment.
#'
#' Only complete trios enter the denominator: an individual, its assigned
#' registered family, and both parent genotypes must be non-missing at a
#' marker. The expected conflict probability for one family and marker is the
#' posterior-predictive mass on offspring dosages outside the set the observed
#' parents can produce, exactly as `.build_family_models()` computes it.
#' The diagnostic is therefore a comparison against the fitted model, not a
#' comparison of the observed conflict rate with the raw `error_rate`.
#'
#' Conflict counts are correlated within families and across markers, so the
#' intervals are descriptive: the overall interval is a delete-one-family
#' sensitivity summary, and the family and marker intervals are Poisson working
#' approximations. They are not calibrated confidence intervals and are not
#' used for a formal test.
#'
#' @param assignment The final individual-level assignment data frame. Only
#'   rows with `status = "ASSIGNED"` enter the denominator.
#' @param conflict_matrix The final individual-by-family Mendelian conflict
#'   rate matrix, with individuals in rows and family columns. Columns outside
#'   the registered set (X candidate types) are read for observed readings only.
#' @param effective_count The final individual-by-family count of markers at
#'   which the individual and both parents are non-missing, published as
#'   `result$conflict_effective_marker_count`.
#' @param conflict_probability A family-by-marker matrix of expected conflict
#'   probabilities, aligned by family ID to the columns of `conflict_matrix` and
#'   by marker ID to the columns of `genotype`. It is produced alongside the
#'   posterior-predictive model and is not stored on the result object.
#' @param genotype The genotype matrix used for assignment.
#' @param parents The parent object that produced `conflict_matrix`, or `NULL`
#'   when the run has no parent record at all (no scoring reference, or an
#'   reference-sibling-only reference). In that state every family is a `no_trio` row and
#'   `parent_source` is `"none"`.
#' @param error_rate The marker error rate vector actually used by the call.
#' @param reference_family_table The final reference family table. Registered
#'   families are identified by `status`, not by table membership: rows whose
#'   status is `"UNREGISTERED_CROSS"` (X candidate type) or
#'   `"LATENT_PARENT_NODE"` (L candidate type) are diagnostics candidates and are
#'   excluded. Both candidate types are appended to this table, so membership
#'   alone would wrongly treat them as registered.
#' @param parent_source Label recorded in `settings$parent_source`.
#' @param conflict_matrix_source Label recorded in
#'   `settings$conflict_matrix_source`.
#' @param mode One of `"summary"`, `"marker"`, or `"none"`. `"none"` returns
#'   `NULL`; `"marker"` adds the per-marker table when the `2e8` cell budget is
#'   respected.
#' @param error_rate_mode The shape of the rate before expansion: `"scalar"`
#'   when one value was supplied, `"marker_vector"` when one value per marker
#'   was supplied, even if all values are equal. `NULL` derives the shape from
#'   the length of `error_rate`.
#' @param error_rate_mode_note `"inferred"` when `error_rate_mode` could only be
#'   inferred from a frozen ref_check created before the reference check recorded the input
#'   shape; `NA` otherwise.
#'
#' @return `NULL` for `mode = "none"`; otherwise a list with `overall` (one
#'   row), `by_family` (one row per family carrying at least one assigned
#'   individual, zero-call rows included; a family outside the final reference
#'   table reports observed calls and conflicts when its trio is scorable, with
#'   `expected_conflicts = NA` and note `no_predictive_model`, and a `no_trio`
#'   zero-call row when it has no scorable trio; such families never enter the
#'   overall totals), `by_marker` (`NULL`
#'   unless computed), and `settings`. Status words are `NO_CONFLICT`, `EXPECTED_ZERO`,
#'   `WITHIN_ASSUMED`, `ABOVE_ASSUMED`, and `INSUFFICIENT`. There is no
#'   `BELOW_ASSUMED`: a deployed error rate is an upper bound, so a low observed
#'   rate is not an anomaly.
#'
#' @family assignment
#' @examples
#' sim <- simulate_sibship_data(n_families = 2, n_snps = 80, seed = 1)
#' tmp_parents <- tempfile(fileext = ".csv")
#' write.csv(sim$parents, tmp_parents, row.names = FALSE)
#' parents <- read_parents(tmp_parents, sim$genotype)
#' tmp_ref_sibs <- tempfile(fileext = ".csv")
#' write.csv(sim$ref_sibs, tmp_ref_sibs, row.names = FALSE)
#' ref_sibs <- read_ref_sibs(tmp_ref_sibs, sim$genotype)
#' result <- assign_families(sim$genotype, parents, ref_sibs)
#' str(result$error_consistency)
#' unlink(c(tmp_parents, tmp_ref_sibs))
#' @keywords internal
.error_consistency <- function(
    assignment, conflict_matrix, effective_count,
    conflict_probability, genotype, parents, error_rate,
    reference_family_table, parent_source, conflict_matrix_source,
    mode = c("summary", "marker", "none"), error_rate_mode = NULL,
    error_rate_mode_note = NA_character_) {
  mode <- match.arg(mode)
  if (mode == "none") {
    return(NULL)
  }
  # `assign_families()` passes the shape it recorded before expanding the rate.
  # Direct callers hand in the rate before the expansion below, so their input
  # shape is still readable from its length.
  error_rate_mode <- .ec_mode_from_rate(error_rate_mode, error_rate)
  error_rate_mode <- match.arg(error_rate_mode, c("scalar", "marker_vector"))
  level <- 0.95
  min_expected <- 5
  marker_ids <- colnames(genotype)
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, length(marker_ids))
  }
  registered <- .ec_registered(reference_family_table)
  .ec_validate(
    assignment, conflict_matrix, effective_count,
    genotype, error_rate, registered
  )
  if (length(registered) == 0L) {
    parent_source <- "none"
    conflict_matrix_source <- "empty_reference"
  }
  .ec_check_sources(parent_source, conflict_matrix_source)

  assigned <- assignment[assignment$status == "ASSIGNED", , drop = FALSE]
  n_assigned_total <- nrow(assigned)
  assigned_id <- as.character(assigned$individual_id)
  assigned_family <- as.character(assigned$assigned_family)
  scorable <- intersect(registered, colnames(conflict_matrix))
  not_scorable <- !(assigned_family %in% scorable)
  # A family that is registered but has no final conflict column cannot be
  # matched by ID. Silently dropping it would make the denominator depend on a
  # matrix-assembly defect, so the diagnostic aborts instead.
  missing_column <- assigned_family %in% registered & not_scorable
  if (any(missing_column)) {
    .ec_abort(
      "A registered assigned family has no column in `conflict_matrix`.",
      sprintf(
        "Families: %s",
        paste(unique(assigned_family[missing_column]), collapse = ", ")
      )
    )
  }
  # Every family carrying an assigned individual gets a `by_family` row, even
  # when it is not in the registered set. An empty formal reference can still
  # hand a business assignment to a family with no reference record
  # (`CLUSTER_SELF_ONLY` does exactly that), and the published contract is one
  # row per family with assigned individuals -- zero-call rows included.
  family_ids <- unique(assigned_family[!is.na(assigned_family)])
  family_index <- match(assigned_family, family_ids)
  scorable_family <- family_ids %in% scorable
  # `scorable` is the denominator set. A non-registered family may still own a
  # conflict-matrix column (X candidate types do), so observed conflicts are
  # looked up on the wider column set while overall totals stay registered-only.
  scorable_index <- match(assigned_family, scorable)
  observed_index <- match(assigned_family, colnames(conflict_matrix))
  # `parent_source = "none"` is the honest state of a reference-sibling-only reference:
  # there is no parent record, so every family is a `no_trio` row. Any other
  # label declares a parent object and must be able to supply it.
  if (length(family_ids) > 0L && is.null(parents) &&
      !identical(parent_source, "none")) {
    .ec_abort(
      "The parent object is missing for registered assigned families.",
      "The parent object must be the one that produced `conflict_matrix`."
    )
  }
  availability <- .ec_availability(
    parents, family_ids, marker_ids, genotype
  )
  # A non-registered family keeps the availability its parent record supports.
  # An X candidate with both parents and a conflict column is scorable: its
  # observed calls and conflicts are reported, its expected mass stays `NA`
  # because the fitted model has no row for it, and it never enters the overall
  # totals. A family with no scorable trio stays a zero-call row.
  marker_requested <- mode == "marker"
  budget_exceeded <- .ec_marker_budget(
    n_assigned_total, length(marker_ids)
  )
  marker_computed <- marker_requested && !budget_exceeded
  marker_reason <- if (!marker_requested) {
    "not_requested"
  } else if (budget_exceeded) {
    "compute_budget"
  } else {
    NA_character_
  }
  # The budget must gate the counting as well as the table: the per-marker
  # conflict pass is the expensive part of the sweep.
  accumulated <- .ec_accumulate(
    genotype = genotype,
    ids = assigned_id,
    family_ids = family_ids,
    family_index = family_index,
    vectors = availability,
    marker_detail = marker_computed,
    aggregate_family = scorable_family
  )
  # A scorable trio whose family has no observation column is an assembly
  # defect, not a zero-conflict reading. The missing cell would otherwise stay
  # `NA` and the family and overall sums would silently count it as zero.
  missing_observed <- is.na(observed_index) & accumulated$n_calls > 0
  if (any(missing_observed)) {
    first <- which(missing_observed)[[1L]]
    .ec_abort(
      "A scorable assigned family has no column in the observation conflict matrix.",
      sprintf(
        "%d row(s); first: individual %s, family %s, calls %d.",
        sum(missing_observed),
        assigned_id[[first]],
        assigned_family[[first]],
        as.integer(accumulated$n_calls[[first]])
      )
    )
  }
  observed <- .ec_observed_counts(
    assigned = assigned,
    scorable_index = scorable_index,
    observed_index = observed_index,
    calls = accumulated$n_calls,
    conflict_matrix = conflict_matrix,
    effective_count = effective_count
  )
  included <- observed$included
  conflicts <- observed$counts
  registered_rows <- !is.na(scorable_index)
  n_included <- sum(included)
  n_calls <- sum(accumulated$n_calls[registered_rows])

  # Expected mass is only defined for families the fitted model covers. A
  # non-registered family has no predictive row even when its trio is scorable,
  # so its expected mass stays `NA`; the observed side is still reported.
  expected_family <- rep(NA_real_, length(family_ids))
  expected_marker <- if (marker_computed) numeric(length(marker_ids)) else NULL
  unavailable <- FALSE
  if (any(scorable_family)) {
    expected_state <- .ec_expected_mass(
      conflict_probability,
      family_ids[scorable_family],
      marker_ids,
      accumulated$n_fm[scorable_family, , drop = FALSE],
      marker_detail = marker_computed
    )
    unavailable <- expected_state$unavailable
    expected_family[scorable_family] <- expected_state$expected_family
    expected_marker <- expected_state$expected_marker
  }
  expected_total <- .pairwise_sum(expected_family[scorable_family])
  n_informative <- sum(expected_family[scorable_family] > 0)

  family_calls <- numeric(length(family_ids))
  family_conflicts <- numeric(length(family_ids))
  family_included <- integer(length(family_ids))
  for (family in seq_along(family_ids)) {
    rows <- which(family_index == family)
    family_included[[family]] <- sum(included[rows])
    family_calls[[family]] <- sum(accumulated$n_calls[rows])
    family_conflicts[[family]] <- sum(conflicts[rows], na.rm = TRUE)
  }

  excluded <- .ec_excluded(
    assignment = assignment,
    assigned_family = assigned_family,
    not_scorable = not_scorable,
    family_index = family_index,
    family_notes = availability$notes,
    calls = accumulated$n_calls,
    included = included
  )
  counted <- sum(unlist(excluded, use.names = FALSE)) + n_included
  if (counted != nrow(assignment)) {
    .ec_abort(
      "Individual exclusion classes do not add up to the assignment rows.",
      sprintf("Counted %d of %d.", counted, nrow(assignment))
    )
  }

  # The delete-one summary must see the same family set as the totals: an
  # outside family's conflicts are reported in `by_family` but contribute to
  # neither side of the overall ratio, so they are zeroed here.
  overall_family_conflicts <- family_conflicts
  overall_family_conflicts[!scorable_family] <- 0
  overall_family_expected <- expected_family
  overall_family_expected[!scorable_family] <- 0
  overall <- .ec_overall(
    n_included = n_included,
    n_families = sum(family_included > 0L),
    n_informative_families = n_informative,
    n_calls = n_calls,
    n_conflicts = sum(conflicts[registered_rows], na.rm = TRUE),
    expected_conflicts = expected_total,
    family_conflicts = overall_family_conflicts,
    family_expected = overall_family_expected,
    level = level,
    min_expected = min_expected,
    fallback_note = .ec_overall_note(
      n_assigned_total, length(registered), n_calls
    )
  )
  by_family <- .ec_family_table(
    family_ids = family_ids,
    notes = availability$notes,
    family_included = family_included,
    calls = family_calls,
    conflicts = family_conflicts,
    expected = expected_family,
    level = level,
    min_expected = min_expected,
    unavailable = unavailable
  )
  by_marker <- if (marker_computed) {
    .ec_marker_table(
      marker_ids = marker_ids,
      n_fm = accumulated$n_fm,
      conflicts = accumulated$marker_conflicts,
      expected = if (unavailable) {
        rep(NA_real_, length(marker_ids))
      } else {
        expected_marker
      },
      level = level,
      min_expected = min_expected,
      unavailable = unavailable
    )
  } else {
    NULL
  }
  if (unavailable) {
    overall <- .ec_force_unavailable(overall)
    overall$note <- "predictive_model_unavailable"
    by_family <- .ec_force_unavailable(by_family)
    by_marker <- .ec_force_unavailable(by_marker)
  }

  settings <- list(
    error_rate_source = "params$error_rate",
    error_rate_mode = error_rate_mode,
    error_rate_mode_note = error_rate_mode_note,
    error_rate_summary = list(
      min = min(error_rate),
      median = stats::median(error_rate),
      max = max(error_rate)
    ),
    n_assigned_total = n_assigned_total,
    parent_source = parent_source,
    conflict_matrix_source = conflict_matrix_source,
    trio_definition = "individual_and_both_parents_non_missing",
    excluded = excluded,
    marker_min_expected_conflicts = min_expected,
    interval_level = level,
    ci_method_overall = "delete_one_family_sensitivity",
    ci_method_family = "poisson_working_approximation",
    ci_method_marker = "poisson_working_approximation",
    error_consistency_mode = mode,
    diagnostic_version = "sibswift_error_consistency_v1",
    marker_detail = list(
      requested = marker_requested,
      computed = marker_computed,
      reason = marker_reason
    )
  )
  if (unavailable) {
    settings$unavailable_reason <- "predictive_model_unavailable"
  }
  list(
    overall = overall,
    by_family = by_family,
    by_marker = by_marker,
    settings = settings
  )
}

.ec_abort <- function(message, detail = NULL) {
  cli::cli_abort(c(message, "x" = detail))
}

# Registered families are identified by the explicit `status` marker, never by
# table membership: the X and L candidate types are appended to the final
# reference family table and would otherwise
# enter the denominator if a future release lets them reach `ASSIGNED`.
.ec_registered <- function(reference_family_table) {
  if (!is.data.frame(reference_family_table) ||
      !"family_id" %in% names(reference_family_table)) {
    .ec_abort(
      "`reference_family_table` must carry a `family_id` column.",
      "The diagnostic matches families by ID, never by position."
    )
  }
  ids <- as.character(reference_family_table$family_id)
  if (anyNA(ids) || anyDuplicated(ids)) {
    .ec_abort(
      "`reference_family_table$family_id` must be unique and non-missing."
    )
  }
  keep <- rep(TRUE, length(ids))
  if ("status" %in% names(reference_family_table)) {
    keep <- !reference_family_table$status %in%
      c("UNREGISTERED_CROSS", "LATENT_PARENT_NODE")
  }
  ids[keep]
}

.ec_marker_budget <- function(n_assigned, n_marker) {
  # Cast before multiplying: integer overflow would turn the comparison into
  # `NA` and silently skip the budget.
  as.numeric(n_assigned) * as.numeric(n_marker) > 2e8
}

.ec_check_sources <- function(parent_source, conflict_matrix_source) {
  if (!parent_source %in% c(
    "raw_scoring_parents", "static_references_parents", "none"
  )) {
    .ec_abort("Unknown `parent_source` label.", parent_source)
  }
  if (!conflict_matrix_source %in% c(
    "raw", "static_baseline", "empty_reference"
  )) {
    .ec_abort(
      "Unknown `conflict_matrix_source` label.", conflict_matrix_source
    )
  }
  invisible(TRUE)
}

.ec_validate <- function(assignment, conflict_matrix, effective_count,
                              genotype, error_rate, registered) {
  ids <- .ec_validate_assignment(assignment)
  .ec_validate_matrix(
    assignment, ids, conflict_matrix, effective_count, genotype
  )
  .ec_validate_error_rate(error_rate, ncol(genotype))
  if (anyDuplicated(registered)) {
    .ec_abort("Registered family IDs are duplicated.")
  }
  invisible(TRUE)
}

.ec_validate_assignment <- function(assignment) {
  required <- c("individual_id", "assigned_family", "status")
  if (!is.data.frame(assignment) || !all(required %in% names(assignment))) {
    .ec_abort(
      "`assignment` must carry `individual_id`, `assigned_family`, and `status`."
    )
  }
  if (!all(assignment$status %in% c("ASSIGNED", "REJECT"))) {
    .ec_abort(
      "`assignment$status` carries a state this diagnostic does not handle.",
      "Only `ASSIGNED` enters the denominator."
    )
  }
  ids <- as.character(assignment$individual_id)
  if (anyNA(ids) || anyDuplicated(ids)) {
    .ec_abort("`assignment$individual_id` must be unique and non-missing.")
  }
  ids
}

.ec_validate_matrix <- function(assignment, ids, conflict_matrix,
                                     effective_count, genotype) {
  if (!is.matrix(conflict_matrix) ||
      !identical(dim(conflict_matrix), dim(effective_count)) ||
      !identical(dimnames(conflict_matrix), dimnames(effective_count))) {
    .ec_abort(
      "The conflict matrix and its effective-marker count are not paired."
    )
  }
  if (is.null(colnames(genotype))) {
    .ec_abort("`genotype` must carry marker column names.")
  }
  # An empty reference publishes an N-by-0 matrix with no dimnames. There is
  # then nothing to match by ID, so the name check only applies once a column
  # exists.
  if (ncol(conflict_matrix) > 0L &&
      (is.null(rownames(conflict_matrix)) ||
       is.null(colnames(conflict_matrix)))) {
    .ec_abort(
      "A non-empty conflict matrix must carry row and column names."
    )
  }
  assigned_ids <- ids[assignment$status == "ASSIGNED"]
  if (ncol(conflict_matrix) > 0L &&
      !all(assigned_ids %in% rownames(conflict_matrix))) {
    .ec_abort(
      "Assigned individuals are missing from `conflict_matrix`.",
      "The conflict matrix and assignment must describe the same test set."
    )
  }
  invisible(TRUE)
}

.ec_validate_error_rate <- function(error_rate, n_marker) {
  if (length(error_rate) == 1L) {
    error_rate <- rep(error_rate, n_marker)
  }
  if (length(error_rate) != n_marker ||
      anyNA(error_rate) || any(!is.finite(error_rate)) ||
      any(error_rate < 0 | error_rate > 1)) {
    .ec_abort(
      "`error_rate` must be one value or one value per marker, in [0, 1]."
    )
  }
  invisible(TRUE)
}

.ec_parent_vector <- function(parent, which, marker_ids) {
  n_marker <- length(marker_ids)
  genotype <- if (is.null(parent)) NULL else parent[[paste0(which, "_geno")]]
  if (is.null(genotype)) {
    return(rep(NA_integer_, n_marker))
  }
  if (!is.null(names(genotype))) {
    if (!all(marker_ids %in% names(genotype))) {
      .ec_abort(
        "A parent genotype vector does not cover every marker.",
        sprintf("Role: %s.", which)
      )
    }
    genotype <- genotype[marker_ids]
  }
  if (length(genotype) != n_marker) {
    .ec_abort(
      "A parent genotype vector has the wrong length.",
      sprintf("Role: %s.", which)
    )
  }
  invalid <- !is.na(genotype) & (
    genotype < 0 | genotype > 2 | genotype != as.integer(genotype)
  )
  if (any(invalid)) {
    .ec_abort(
      "A parent genotype vector does not use dosage encoding 0/1/2/NA.",
      sprintf("Role: %s.", which)
    )
  }
  as.integer(genotype)
}

.ec_availability <- function(parents, family_ids, marker_ids, genotype) {
  n_family <- length(family_ids)
  notes <- rep(NA_character_, n_family)
  sire_list <- vector("list", n_family)
  dam_list <- vector("list", n_family)
  # The Joint route publishes the raw parent table, the raw route publishes a
  # resolved lookup. `.normalize_parents()` is the package's single bridge
  # between those shapes: it resolves ID-only rows from `genotype` exactly as
  # the scoring call did, so the diagnostic reads the same parent dosages.
  parent_map <- .normalize_parents(parents, genotype)
  for (family in seq_len(n_family)) {
    family_id <- family_ids[[family]]
    parent <- parent_map[[family_id]]
    sire <- .ec_parent_vector(parent, "sire", marker_ids)
    dam <- .ec_parent_vector(parent, "dam", marker_ids)
    sire_list[[family]] <- sire
    dam_list[[family]] <- dam
    registered_trio <- !is.null(parent) &&
      (.has_id(parent$sire_id) || !is.null(parent$sire_geno)) &&
      (.has_id(parent$dam_id) || !is.null(parent$dam_geno))
    if (!registered_trio) {
      notes[[family]] <- "no_trio"
      next
    }
    # All-missing parent genotypes are a separate diagnostic from an incomplete
    # registered trio, even though they carry no parental genetic evidence.
    if (!any(!is.na(sire)) || !any(!is.na(dam))) {
      notes[[family]] <- "no_parent_genotype"
      next
    }
    if (!any(!is.na(sire) & !is.na(dam))) {
      notes[[family]] <- "no_joint_parent_marker"
    }
  }
  list(notes = notes, sire = sire_list, dam = dam_list)
}

.ec_allowed_grid <- function() {
  grid <- array(FALSE, dim = c(3L, 3L, 3L))
  for (sire in 0:2) {
    for (dam in 0:2) {
      grid[sire + 1L, dam + 1L, ] <-
        .compute_allowed_genotypes(sire, dam)[1L, ]
    }
  }
  grid
}

# Split a position vector into consecutive blocks so that one
# individual-by-marker block never exceeds `cell_budget` cells. Bounding the
# block bounds the peak of the sweep independently of how many markers the
# genotype carries; without it, 1,000 assigned individuals at 100,000 markers
# would materialize a 400 MB integer matrix per family block, and four
# same-sized logical copies (`valid`, `conflicts`, `hit`, and the expanded
# parent pattern) would add 1.6 GB on top.
.ec_marker_blocks <- function(index, n_row, cell_budget = 1e6) {
  size <- max(1L, floor(cell_budget / max(1L, n_row)))
  split(index, ceiling(seq_along(index) / size))
}

.ec_accumulate <- function(genotype, ids, family_ids, family_index,
                                vectors, marker_detail,
                                aggregate_family = rep(TRUE, length(family_ids)),
                                chunk_size = 1000L, cell_budget = 1e6) {
  n_marker <- ncol(genotype)
  n_family <- length(family_ids)
  n_fm <- matrix(
    0L,
    nrow = n_family,
    ncol = n_marker,
    dimnames = list(family_ids, colnames(genotype))
  )
  n_calls <- numeric(length(ids))
  marker_conflicts <- if (marker_detail) numeric(n_marker) else NULL
  allowed_grid <- .ec_allowed_grid()
  for (family in seq_len(n_family)) {
    rows <- which(family_index == family)
    if (length(rows) == 0L) {
      next
    }
    sire <- vectors$sire[[family]]
    dam <- vectors$dam[[family]]
    parent_ok <- !is.na(sire) & !is.na(dam)
    if (!any(parent_ok)) {
      next
    }
    size <- sum(parent_ok)
    allowed <- matrix(FALSE, nrow = size, ncol = 3L)
    for (child in 0:2) {
      allowed[, child + 1L] <- allowed_grid[cbind(
        sire[parent_ok] + 1L,
        dam[parent_ok] + 1L,
        child + 1L
      )]
    }
    positions <- seq_len(n_marker)[parent_ok]
    blocks <- split(rows, ceiling(seq_along(rows) / chunk_size))
    for (block in blocks) {
      marker_blocks <- .ec_marker_blocks(
        seq_along(positions), length(block), cell_budget
      )
      for (chunk in marker_blocks) {
        markers <- positions[chunk]
        called <- genotype[ids[block], markers, drop = FALSE]
        valid <- !is.na(called)
        n_fm[family, markers] <- n_fm[family, markers] + colSums(valid)
        n_calls[block] <- n_calls[block] + rowSums(valid)
        # Per-family and per-marker aggregates feed the denominator and the
        # marker table, so families outside the denominator contribute calls
        # only. Their `n_fm` row is zeroed after the sweep.
        if (!marker_detail || !aggregate_family[[family]]) {
          next
        }
        conflicts <- matrix(
          FALSE,
          nrow = nrow(called),
          ncol = length(markers)
        )
        for (child in 0:2) {
          hit <- !is.na(called) & called == child
          if (!any(hit)) {
            next
          }
          bad <- !allowed[chunk, child + 1L]
          conflicts[hit] <- rep(bad, each = nrow(called))[hit]
        }
        marker_conflicts[markers] <-
          marker_conflicts[markers] + colSums(conflicts)
      }
    }
  }
  n_fm[!aggregate_family, ] <- 0L
  list(n_fm = n_fm, n_calls = n_calls, marker_conflicts = marker_conflicts)
}

.ec_observed_counts <- function(assigned, scorable_index, observed_index,
                                     calls, conflict_matrix, effective_count) {
  n_assigned <- nrow(assigned)
  counts <- rep(NA_real_, n_assigned)
  # `included` is the denominator flag: registered families with at least one
  # call. `observed` is wider: a non-registered family with a conflict column
  # gets its observed readings without entering any overall total.
  included <- !is.na(scorable_index) & calls > 0
  observed <- which(!is.na(observed_index))
  if (length(observed) > 0L) {
    index <- cbind(
      match(
        as.character(assigned$individual_id[observed]),
        rownames(conflict_matrix)
      ),
      match(
        as.character(assigned$assigned_family[observed]),
        colnames(conflict_matrix)
      )
    )
    if (anyNA(index)) {
      .ec_abort(
        "An assigned individual and family pair is missing from `conflict_matrix`."
      )
    }
    effective <- effective_count[index]
    if (anyNA(effective) || any(effective != calls[observed])) {
      mismatch <- which(is.na(effective) | effective != calls[observed])
      first <- observed[mismatch[[1L]]]
      .ec_abort(
        "`conflict_effective_marker_count` does not match the trio call counts.",
        sprintf(
          "%d mismatched rows; first: %s/%s matrix=%s computed=%s.",
          length(mismatch),
          as.character(assigned$individual_id[first]),
          as.character(assigned$assigned_family[first]),
          format(effective[mismatch[[1L]]]),
          format(calls[first])
        )
      )
    }
  }
  counted <- observed[calls[observed] > 0]
  if (length(counted) == 0L) {
    return(list(counts = counts, included = included))
  }
  index <- cbind(
    match(as.character(assigned$individual_id[counted]),
          rownames(conflict_matrix)),
    match(as.character(assigned$assigned_family[counted]),
          colnames(conflict_matrix))
  )
  rate <- conflict_matrix[index]
  if (anyNA(rate)) {
    .ec_abort(
      "Observed individuals carry a missing conflict rate.",
      "The conflict matrix and the trio definition are not from the same run."
    )
  }
  scaled <- rate * calls[counted]
  if (max(abs(scaled - round(scaled))) >= 1e-6) {
    .ec_abort(
      "A conflict rate does not restore to an integer conflict count."
    )
  }
  counts[counted] <- round(scaled)
  list(counts = counts, included = included)
}

# Row sums with vectorised compensated (Neumaier) accumulation: one pass over
# the columns, each pass adding a whole column at once. The expected-conflict
# boundary needs a family total of exactly one from six equal marker terms;
# a plain double row sum gives 0.99999999999999989 on platforms where long
# double is double, while the compensated sum rounds to one everywhere.
.compensated_row_sums <- function(values) {
  if (ncol(values) == 0L) {
    return(numeric(nrow(values)))
  }
  total <- numeric(nrow(values))
  compensation <- numeric(nrow(values))
  for (column in seq_len(ncol(values))) {
    updated <- .neumaier_add(
      total, compensation, as.numeric(values[, column])
    )
    total <- updated$total
    compensation <- updated$compensation
  }
  total + compensation
}

# Resolve the expected-conflict mass for the assigned families. A missing
# predictive model is a declared state, not an error: the observed side is
# still reported, while every ratio and interval stays NA. An empty assigned
# set is not that state -- there is simply nothing to weigh.
.ec_expected_mass <- function(conflict_probability, family_ids,
                                   marker_ids, n_fm, marker_detail = FALSE,
                                   cell_budget = 1e6) {
  if (length(family_ids) == 0L) {
    return(list(
      unavailable = FALSE,
      probability = NULL,
      expected_family = numeric(0),
      expected_marker = if (marker_detail) numeric(length(marker_ids)) else NULL
    ))
  }
  if (is.null(conflict_probability)) {
    return(list(
      unavailable = TRUE,
      probability = NULL,
      expected_family = rep(NA_real_, length(family_ids)),
      expected_marker = NULL
    ))
  }
  probability <- .ec_probability(
    conflict_probability, family_ids, marker_ids
  )
  # Multiply in marker blocks as well: the full family-by-marker product is a
  # second copy of the largest matrix the diagnostic holds, and it is avoidable
  # at no extra pass over the cells.
  expected_family <- numeric(length(family_ids))
  compensation <- numeric(length(family_ids))
  expected_marker <- if (marker_detail) numeric(length(marker_ids)) else NULL
  blocks <- .ec_marker_blocks(
    seq_along(marker_ids), length(family_ids), cell_budget
  )
  for (block in blocks) {
    weighted <- n_fm[, block, drop = FALSE] *
      probability[, block, drop = FALSE]
    # The boundary fixture has five families at an expected mass of exactly
    # one. A plain double row sum reaches 0.99999999999999989 there and the
    # total falls below `min_expected`; the compensated row sum rounds it to
    # one on every platform. Block totals are added with compensation too, so
    # a multi-block run keeps the same guarantee.
    updated <- .neumaier_add(
      expected_family, compensation, .compensated_row_sums(weighted)
    )
    expected_family <- updated$total
    compensation <- updated$compensation
    if (marker_detail) {
      expected_marker[block] <- colSums(weighted)
    }
  }
  expected_family <- expected_family + compensation
  list(
    unavailable = FALSE,
    probability = probability,
    expected_family = expected_family,
    expected_marker = expected_marker
  )
}

.ec_probability <- function(conflict_probability, family_ids,
                                 marker_ids) {
  if (!is.matrix(conflict_probability) ||
      is.null(rownames(conflict_probability)) ||
      is.null(colnames(conflict_probability))) {
    .ec_abort(
      "`conflict_probability` must be a named family-by-marker matrix."
    )
  }
  missing_family <- setdiff(family_ids, rownames(conflict_probability))
  missing_marker <- setdiff(marker_ids, colnames(conflict_probability))
  if (length(missing_family) > 0L || length(missing_marker) > 0L) {
    .ec_abort(
      "`conflict_probability` is not aligned with the conflict matrix.",
      sprintf(
        "%d family and %d marker IDs are missing.",
        length(missing_family), length(missing_marker)
      )
    )
  }
  out <- conflict_probability[family_ids, marker_ids, drop = FALSE]
  # A probability mass may round a hair above one; anything further out is a
  # model defect rather than arithmetic, so the bound keeps a small tolerance.
  if (any(!is.finite(out)) || any(out < 0 | out > 1 + 1e-9)) {
    .ec_abort(
      "`conflict_probability` carries non-finite or out-of-range values."
    )
  }
  out
}

.ec_excluded <- function(assignment, assigned_family, not_scorable,
                              family_index, family_notes, calls, included) {
  # Every vector except `assignment` has one entry per ASSIGNED row. A rejected
  # row is therefore never in `not_scorable`, even though `assign_families()`
  # writes the literal `"REJECT"` into `assigned_family`; the classes stay
  # exclusive in the design's fixed order.
  notes <- family_notes[family_index]
  # Non-registered assigned families also carry a `by_family` row, so their
  # individuals must not be counted a second time in the zero-call classes.
  # `n_not_registered_family` owns them.
  registered_rows <- !not_scorable
  list(
    n_reject = sum(assignment$status == "REJECT"),
    n_not_registered_family = sum(not_scorable),
    n_no_trio_family = sum(
      registered_rows & !is.na(notes) & notes == "no_trio"
    ),
    n_no_parent_genotype = sum(
      registered_rows & !is.na(notes) & notes == "no_parent_genotype"
    ),
    n_no_joint_parent_marker = sum(
      registered_rows & !is.na(notes) & notes == "no_joint_parent_marker"
    ),
    n_no_informative_marker = sum(
      registered_rows & is.na(notes) & !included
    )
  )
}

.ec_overall_note <- function(n_assigned_total, n_registered, n_calls) {
  # `no_scoring_reference` comes first: with no registered family nothing can
  # be assigned, so the reverse order would make this note unreachable.
  if (n_registered == 0L) {
    return("no_scoring_reference")
  }
  if (n_assigned_total == 0L) {
    return("no_assigned")
  }
  if (n_calls == 0L) {
    return("no_calls")
  }
  NA_character_
}

.ec_row_values <- function(n_calls, n_conflicts, expected_conflicts,
                                level, min_expected) {
  n <- length(n_calls)
  status <- rep(NA_character_, n)
  note <- rep(NA_character_, n)
  ratio <- rep(NA_real_, n)
  ci_low <- rep(NA_real_, n)
  ci_high <- rep(NA_real_, n)
  ci_method <- rep(NA_character_, n)

  zero_call <- n_calls == 0
  status[zero_call] <- "INSUFFICIENT"
  note[zero_call] <- "no_calls"

  # A called family outside the fitted model's family set has observed
  # readings but no expected side: the ratio and interval stay `NA` rather than
  # borrowing another family's model. Zero-call rows keep their availability
  # note instead, because they say why no call exists at all.
  no_model <- !zero_call & is.na(expected_conflicts)
  status[no_model] <- "INSUFFICIENT"
  note[no_model] <- "no_predictive_model"

  expected_zero <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts == 0
  status[expected_zero & n_conflicts == 0] <- "NO_CONFLICT"
  status[expected_zero & n_conflicts > 0] <- "EXPECTED_ZERO"
  note[expected_zero & n_conflicts > 0] <-
    "conflicts_under_zero_expectation"

  low_expected <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts > 0 & expected_conflicts < min_expected
  status[low_expected] <- "INSUFFICIENT"
  note[low_expected] <- "expected_conflicts_below_5"

  usable <- !zero_call & !is.na(expected_conflicts) &
    expected_conflicts >= min_expected
  ratio[usable] <- n_conflicts[usable] / expected_conflicts[usable]

  alpha <- 1 - level
  lower <- rep(NA_real_, n)
  upper <- rep(NA_real_, n)
  positive <- usable & n_conflicts > 0
  lower[positive] <- stats::qgamma(
    alpha / 2,
    shape = n_conflicts[positive]
  )
  lower[usable & n_conflicts == 0] <- 0
  upper[usable] <- stats::qgamma(
    1 - alpha / 2,
    shape = n_conflicts[usable] + 1
  )
  ci_ok <- usable & is.finite(lower) & is.finite(upper)
  ci_low[ci_ok] <- lower[ci_ok] / expected_conflicts[ci_ok]
  ci_high[ci_ok] <- upper[ci_ok] / expected_conflicts[ci_ok]
  ci_method[ci_ok] <- "poisson_working_approximation"
  status[ci_ok] <- ifelse(
    ci_low[ci_ok] > 1,
    "ABOVE_ASSUMED",
    "WITHIN_ASSUMED"
  )
  degenerate <- usable & !ci_ok
  status[degenerate] <- "INSUFFICIENT"
  note[degenerate] <- "degenerate_interval"

  observed <- ifelse(n_calls > 0, n_conflicts / n_calls, NA_real_)
  expected_rate <- ifelse(
    n_calls > 0,
    expected_conflicts / n_calls,
    NA_real_
  )
  data.frame(
    n_calls = n_calls,
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    observed_rate = observed,
    expected_rate = expected_rate,
    excess = observed - expected_rate,
    ratio = ratio,
    ci_low = ci_low,
    ci_high = ci_high,
    ci_method = ci_method,
    status = status,
    note = note,
    stringsAsFactors = FALSE
  )
}

.ec_family_table <- function(family_ids, notes, family_included,
                                  calls, conflicts, expected, level,
                                  min_expected, unavailable) {
  values <- .ec_row_values(
    calls, conflicts, expected, level, min_expected
  )
  zero_call <- calls == 0
  values$note[zero_call] <- ifelse(
    is.na(notes[zero_call]),
    "no_informative_marker",
    notes[zero_call]
  )
  if (unavailable) {
    values <- .ec_force_unavailable(values)
  }
  out <- data.frame(
    family_id = family_ids,
    n_included = as.integer(family_included),
    values,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

.ec_marker_table <- function(marker_ids, n_fm, conflicts, expected,
                                  level, min_expected, unavailable) {
  n_calls <- colSums(n_fm)
  n_families <- colSums(n_fm > 0)
  values <- .ec_row_values(
    n_calls, conflicts, expected, level, min_expected
  )
  if (unavailable) {
    values <- .ec_force_unavailable(values)
  }
  out <- data.frame(
    marker_id = marker_ids,
    n_families = as.integer(n_families),
    values,
    stringsAsFactors = FALSE
  )
  rownames(out) <- NULL
  out
}

.ec_overall <- function(n_included, n_families, n_informative_families,
                             n_calls, n_conflicts, expected_conflicts,
                             family_conflicts, family_expected, level,
                             min_expected, fallback_note) {
  values <- .ec_row_values(
    n_calls, n_conflicts, expected_conflicts, level, min_expected
  )
  values <- .ec_overall_values(
    values = values,
    n_calls = n_calls,
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    n_informative_families = n_informative_families,
    family_conflicts = family_conflicts,
    family_expected = family_expected,
    level = level,
    min_expected = min_expected,
    fallback_note = fallback_note
  )
  data.frame(
    n_included = as.integer(n_included),
    n_families = as.integer(n_families),
    n_informative_families = as.integer(n_informative_families),
    values,
    stringsAsFactors = FALSE
  )
}

.ec_overall_values <- function(values, n_calls, n_conflicts,
                                    expected_conflicts,
                                    n_informative_families,
                                    family_conflicts, family_expected,
                                    level, min_expected, fallback_note) {
  if (n_calls == 0L) {
    values$note <- fallback_note
    return(values)
  }
  # The zero-expectation statuses are already settled by
  # `.ec_row_values()`, which is the design's priority order: they are
  # decided before the overall sufficiency rule is consulted.
  if (is.na(expected_conflicts) || expected_conflicts < min_expected) {
    return(values)
  }
  if (n_calls < 30L || n_informative_families < 5L) {
    values$status <- "INSUFFICIENT"
    values$ratio <- NA_real_
    values$ci_low <- NA_real_
    values$ci_high <- NA_real_
    values$ci_method <- NA_character_
    values$note <- if (n_calls < 30L) {
      "insufficient_calls"
    } else {
      "insufficient_informative_families"
    }
    return(values)
  }
  if (n_conflicts == 0) {
    values$status <- "WITHIN_ASSUMED"
    values$ratio <- 0
    values$ci_low <- 0
    values$ci_high <- NA_real_
    values$ci_method <- NA_character_
    values$note <- "all_zero_observed"
    return(values)
  }
  summary <- .ec_jackknife(
    n_conflicts = n_conflicts,
    expected_conflicts = expected_conflicts,
    family_conflicts = family_conflicts,
    family_expected = family_expected,
    level = level
  )
  values$status <- summary$status
  values$ratio <- summary$ratio
  values$ci_low <- summary$ci_low
  values$ci_high <- summary$ci_high
  values$ci_method <- summary$ci_method
  values$note <- summary$note
  values
}

# Delete-one-family sensitivity summary of the observed-to-expected ratio.
# A family enters the deletion set when it contributes to either side of the
# ratio: positive expected mass, or at least one observed conflict. A family
# with zero expected mass but conflicts would otherwise stay in every
# leave-one-out numerator while never being deleted, so the interval would not
# reflect its influence. Families contributing nothing are skipped because
# deleting them leaves the ratio unchanged. When fewer than two finite
# estimates remain, or they carry no spread, the interval degenerates and the
# caller reports INSUFFICIENT with the point ratio kept.
.ec_jackknife <- function(n_conflicts, expected_conflicts,
                               family_conflicts, family_expected, level) {
  theta <- n_conflicts / expected_conflicts
  deletable <- family_expected > 0 | family_conflicts > 0
  theta_minus <- (
    n_conflicts - family_conflicts[deletable]
  ) / (
    expected_conflicts - family_expected[deletable]
  )
  spread <- if (all(is.finite(theta_minus))) length(theta_minus) else 0L
  se <- if (spread > 1L) {
    sqrt(
      (spread - 1) / spread *
        sum((theta_minus - mean(theta_minus))^2)
    )
  } else {
    NA_real_
  }
  if (!is.finite(se) || se == 0) {
    return(list(
      status = "INSUFFICIENT",
      ratio = theta,
      ci_low = NA_real_,
      ci_high = NA_real_,
      ci_method = NA_character_,
      note = "degenerate_jackknife"
    ))
  }
  half <- stats::qt(1 - (1 - level) / 2, df = spread - 1) * se
  ci_low <- theta - half
  list(
    status = if (ci_low > 1) "ABOVE_ASSUMED" else "WITHIN_ASSUMED",
    ratio = theta,
    ci_low = ci_low,
    ci_high = theta + half,
    ci_method = "delete_one_family_sensitivity",
    note = NA_character_
  )
}

.ec_force_unavailable <- function(table) {
  if (is.null(table)) {
    return(NULL)
  }
  table$status <- "INSUFFICIENT"
  table$ratio <- NA_real_
  table$ci_low <- NA_real_
  table$ci_high <- NA_real_
  table$ci_method <- NA_character_
  if ("note" %in% names(table)) {
    table$note[table$n_calls > 0] <- "predictive_model_unavailable"
  }
  table
}
