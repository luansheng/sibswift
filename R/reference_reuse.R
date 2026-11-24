# Frozen-ref_check reuse: versioned source record and same-source verification
# (design section 3.4 / 4.6; adjudication of 2026-10-25).
#
# A ref_check built with `candidate_parents` may be handed back to
# `sibswift_assign()` together with the same catalog. Before any scoring, the
# materials this call supplies are checked against the source record the
# reference check froze when it ran: marker axis, reference genotypes,
# registered parents, reference siblings, the full candidate roster,
# background/frequency, error rate and every ref_check condition. A mismatch
# aborts and names the field, ID and marker; nothing is re-checked, dropped or
# switched to a different frequency.
#
# Only the small conclusion tables are frozen by reference. Matrices and the
# effective parent/reference-sibling materials are frozen compactly (IDs, roles and
# shapes) and their content is re-checked against the frozen reference rows,
# so a reused ref_check does not carry a second copy of large genotype blocks.

.reference_contract_id <- "sibswift-reference-contract-v2"
.genotype_encoding <- "0-1-2-NA"
.check_run_record <- c("n_cores", "n_cores_requested")

.ref_sib_contract_map <- function(ref_sibs) {
  as.data.frame(
    ref_sibs[, c("individual_id", "family_id", "weight"), drop = FALSE],
    stringsAsFactors = FALSE
  )
}

.matrix_shape <- function(x) {
  if (is.null(x)) {
    return(NULL)
  }
  list(dim = dim(x), dimnames = dimnames(x), typeof = typeof(x))
}

.extra_attributes <- function(x, remove) {
  attrs <- attributes(x)
  if (is.null(attrs)) {
    return(NULL)
  }
  attrs[names(attrs) %in% remove] <- NULL
  attrs
}

# Small conclusion tables are frozen by reference: R's copy-on-write keeps the
# ref_check and the record sharing one object until either side is modified, so the
# record is tamper-evident without paying for a second copy in memory.
# Effective parent/reference-sibling materials carry genotype rows; those are
# recorded by ID, role and shape and re-derived against `reference_genotype` at
# verification time.
.check_conclusions <- function(ref_check) {
  list(
    parents = ref_check$parents,
    ref_sibs = ref_check$ref_sibs,
    bundles = ref_check$bundles,
    provisional_parent_pairs = ref_check$provisional_parent_pairs,
    component_ambiguity = ref_check$component_ambiguity,
    families = ref_check$families,
    checked_parent_class = class(ref_check$checked_parents),
    checked_parent_map = .parent_map(ref_check$checked_parents),
    checked_ref_sib_class = class(ref_check$checked_ref_sibs),
    checked_ref_sib_columns = names(ref_check$checked_ref_sibs),
    checked_ref_sib_map = .ref_sib_contract_map(ref_check$checked_ref_sibs),
    ref_sib_log_bf = .matrix_shape(ref_check$ref_sib_log_bf_matrix),
    ref_sib_effective_marker_count =
      .matrix_shape(ref_check$ref_sib_effective_marker_count),
    convergence = ref_check$convergence
  )
}

.frozen_candidate_roster <- function(candidate_parents, marker_ids,
                                          reference_genotype) {
  if (is.null(candidate_parents)) {
    return(NULL)
  }
  ids <- as.character(candidate_parents$parent_id)
  missing <- setdiff(ids, rownames(reference_genotype))
  if (length(missing) > 0L) {
    cli::cli_abort(c(
      "`candidate_parents` must all have a genotype row in `genotype`.",
      "x" = "Missing: {.val {utils::head(missing, 5L)}}"
    ))
  }
  geno <- attr(candidate_parents, "geno")
  list(
    frozen = TRUE,
    class = class(candidate_parents),
    columns = names(candidate_parents),
    row_names = attr(candidate_parents, "row.names"),
    n_row = nrow(candidate_parents),
    table = as.list(candidate_parents),
    ids = ids,
    # The sorted copy is frozen here, not re-sorted at verification time: a
    # different R session may order strings differently (case or non-ASCII
    # IDs), and the self-check must compare the reference check with itself.
    sorted_ids = sort(ids),
    roles = as.character(candidate_parents$role),
    marker_ids = marker_ids,
    genotype_dim = dim(geno),
    genotype_dimnames = dimnames(geno),
    genotype_attributes = .extra_attributes(geno, c("dim", "dimnames")),
    extra_attributes = .extra_attributes(
      candidate_parents, c("names", "class", "row.names", "geno")
    )
  )
}

.reference_contract_v2 <- function(genotype, parent_entries, ref_sibs,
                                        family_ids, candidate_parents,
                                        background, population_af, error_rate,
                                        error_rate_mode, params, conclusions,
                                        ref_sib_effective_map = NULL,
                                        permutation_applied = FALSE,
                                        permutation_map = NULL) {
  parent_entries <- .complete_parent_entries(parent_entries, family_ids)
  parent_ids <- .parent_ids(parent_entries)
  candidate_ids <- if (is.null(candidate_parents)) {
    character(0)
  } else {
    as.character(candidate_parents$parent_id)
  }
  if (!is.null(candidate_parents) && !isTRUE(params$candidate_parents_used)) {
    cli::cli_abort(
      "Internal error: a candidate roster needs an checked catalog record."
    )
  }
  reference_ids <- unique(c(
    parent_ids, ref_sibs$individual_id, background$sample_ids, candidate_ids
  ))
  reference_ids <- reference_ids[!is.na(reference_ids) & nzchar(reference_ids)]
  missing <- setdiff(reference_ids, rownames(genotype))
  if (length(missing) > 0L) {
    cli::cli_abort(c(
      "Frozen reference IDs must have genotype rows in `genotype`.",
      "x" = "Missing: {.val {utils::head(missing, 5L)}}"
    ))
  }
  marker_ids <- colnames(genotype)
  reference_genotype <- genotype[reference_ids, , drop = FALSE]
  ref_sib_map <- .ref_sib_contract_map(ref_sibs)
  if (is.null(ref_sib_effective_map)) {
    ref_sib_effective_map <- ref_sib_map
  }
  list(
    version = .reference_contract_id,
    marker_ids = marker_ids,
    marker_count = length(marker_ids),
    marker_encoding = .genotype_encoding,
    family_ids = family_ids,
    parent_ids = parent_ids,
    ref_sib_ids = ref_sibs$individual_id,
    parent_map = .parent_map(parent_entries),
    ref_sib_map = ref_sib_map,
    ref_sib_effective_map = ref_sib_effective_map,
    reference_ids = reference_ids,
    reference_genotype = reference_genotype,
    background = list(
      frequency_source = background$frequency_source,
      sample_ids = background$sample_ids
    ),
    population_af = as.numeric(population_af),
    error_rate = as.numeric(error_rate),
    error_rate_mode = error_rate_mode,
    check_conditions = params[setdiff(names(params), .check_run_record)],
    candidate_parent_ids = sort(candidate_ids),
    candidate_roster = .frozen_candidate_roster(
      candidate_parents, marker_ids, reference_genotype
    ),
    permutation_applied = isTRUE(permutation_applied),
    permutation_map = permutation_map,
    conclusions = conclusions
  )
}

# Same-source comparison. `num.eq = FALSE` separates 0 from -0 and
# `single.NA = FALSE` separates NA from NaN, so two materials that would score
# the same but are not the same source do not pass.
.same_numeric <- function(left, right) {
  identical(
    as.numeric(left),
    as.numeric(right),
    num.eq = FALSE,
    single.NA = FALSE
  )
}

# The reference check's own frequency and error vectors are the ones scoring reads, so
# their marker correspondence is part of the source, not only their values. A
# stored vector is either positional in the frozen marker order (unnamed, how
# the reference check stores a scalar or an unnamed input) or carries exactly the frozen
# marker axis. Names in any other order would be re-sorted by name downstream
# and pair values with other markers, so that is refused rather than repaired:
# the values here and the values scoring uses have to be the same by position.
.check_stored_vector_axis <- function(x, marker_ids, what) {
  axis <- names(x)
  if (is.null(axis) || identical(axis, marker_ids)) {
    return(invisible(TRUE))
  }
  first <- if (length(axis) == length(marker_ids)) {
    which(!vapply(seq_along(axis), function(index) {
      identical(axis[[index]], marker_ids[[index]])
    }, logical(1)))
  } else {
    integer(0)
  }
  detail <- if (length(first) > 0L) {
    sprintf(
      "Marker order differs at position %d (`%s` versus `%s`).",
      first[[1L]], axis[[first[[1L]]]], marker_ids[[first[[1L]]]]
    )
  } else {
    sprintf(
      "It carries %d marker names; the reference check froze %d.",
      length(axis), length(marker_ids)
    )
  }
  cli::cli_abort(c(
    "`reference_check` {what} is not on the frozen marker axis.",
    "x" = detail
  ))
}

# The no-catalog reuse path predates the source record, so it keeps its old
# value comparison. Checks that do carry the current record still get the
# marker-axis check on the two stored vectors, which costs no tolerance and
# does not touch the legacy path.
.check_stored_vector_axes <- function(reference_check) {
  contract <- reference_check$contract
  if (!is.list(contract) ||
      !identical(contract$version, .reference_contract_id)) {
    return(invisible(TRUE))
  }
  .check_stored_vector_axis(
    reference_check$population_af, contract$marker_ids, "population frequencies"
  )
  .check_stored_vector_axis(
    reference_check$error_rate, contract$marker_ids, "error rate"
  )
  invisible(TRUE)
}

.first_changed_marker <- function(left, right, marker_ids) {
  same <- vapply(seq_along(marker_ids), function(index) {
    .same_numeric(left[[index]], right[[index]])
  }, logical(1))
  marker_ids[which(!same)[[1L]]]
}

.first_changed_value <- function(left, right) {
  same <- vapply(seq_along(left), function(index) {
    .same_numeric(left[[index]], right[[index]])
  }, logical(1))
  which(!same)[[1L]]
}

.marker_axis_reason <- function(current, frozen) {
  if (length(current) != length(frozen)) {
    return(sprintf(
      "`genotype` has %d markers; the reference check froze %d.",
      length(current), length(frozen)
    ))
  }
  removed <- setdiff(frozen, current)
  added <- setdiff(current, frozen)
  if (length(removed) > 0L || length(added) > 0L) {
    return(sprintf(
      "Marker IDs differ (missing: %s; unexpected: %s).",
      paste(utils::head(removed, 3L), collapse = ", "),
      paste(utils::head(added, 3L), collapse = ", ")
    ))
  }
  first <- which(current != frozen)[[1L]]
  sprintf(
    "Marker order differs at position %d (`%s` versus `%s`).",
    first, current[[first]], frozen[[first]]
  )
}

# Compare rows in blocks so a large roster neither copies the whole matrix nor
# serializes a second one. On mismatch, locate the first individual and marker.
.check_frozen_genotypes <- function(frozen, current, ids, marker_ids,
                                         label) {
  if (length(ids) == 0L) {
    return(invisible(TRUE))
  }
  missing <- setdiff(ids, rownames(current))
  if (length(missing) > 0L) {
    cli::cli_abort(c(
      "Frozen {label} are missing from the supplied material.",
      "x" = "Missing IDs: {.val {utils::head(missing, 5L)}}"
    ))
  }
  block <- 256L
  starts <- seq.int(1L, max(length(ids), 1L), by = block)
  for (start in starts) {
    index <- seq.int(start, min(start + block - 1L, length(ids)))
    left <- frozen[ids[index], , drop = FALSE]
    right <- current[ids[index], , drop = FALSE]
    if (.same_numeric(left, right)) {
      next
    }
    for (position in seq_along(index)) {
      if (.same_numeric(
        left[position, , drop = FALSE],
        right[position, , drop = FALSE]
      )) {
        next
      }
      marker <- .first_changed_marker(
        left[position, ], right[position, ], marker_ids
      )
      cli::cli_abort(c(
        "Frozen {label} do not match the supplied material.",
        "x" = sprintf(
          "Individual %s differs at marker %s.",
          ids[index[[position]]], marker
        ),
        "i" = sprintf(
          "Frozen value %s; supplied value %s.",
          left[position, marker], right[position, marker]
        )
      ))
    }
  }
  invisible(TRUE)
}

.require_reuse_contract <- function(contract) {
  version <- if (is.list(contract)) contract$version else NULL
  wanted <- .reference_contract_id
  if (!identical(version, wanted)) {
    cli::cli_abort(c(
      "`reference_check` does not carry the versioned source record needed to reuse it with a candidate catalog.",
      "x" = if (is.null(version)) {
        "Its `contract` has no source-record version."
      } else {
        "Its source-record version is {.val {version}}; this version needs {.val {wanted}}."
      },
      "i" = paste0(
        "Rebuild the reference check with `sibswift_check_references(candidate_parents = ",
        "...)` in this version. An ref_check that recorded only candidate IDs ",
        "cannot be upgraded afterwards."
      )
    ))
  }
  roster <- contract$candidate_roster
  if (is.null(roster) || !isTRUE(roster$frozen)) {
    cli::cli_abort(c(
      "`reference_check` does not record the source of a full candidate catalog.",
      "i" = paste0(
        "Rebuild the reference check with the same `candidate_parents`; ",
        "a catalog cannot be added to a reference check afterwards."
      )
    ))
  }
  invisible(TRUE)
}

# The catalog is part of the checked source. Reusing the reference check without it
# would switch the candidate (X) competition off and no longer reproduce the
# checked analysis, so the omission is refused instead of passing quietly.
# An ref_check that never saw a catalog keeps its standalone reuse unchanged.
#
# The decision is read from the frozen source record first, not from the outer
# `params` flag: that flag is a second, mutable copy of the same fact, and a
# one-sided change to it must not open a route the record closes. Any frozen
# evidence of catalog use -- the recorded condition, the frozen roster, the
# frozen candidate IDs -- refuses the omission even when the outer flag has
# been set to FALSE, removed, set to NA, or says something else.
.require_reused_catalog <- function(reference_check) {
  contract <- reference_check$contract
  conditions <- if (is.list(contract)) contract$check_conditions else NULL
  roster <- if (is.list(contract)) contract$candidate_roster else NULL
  frozen_ids <- if (is.list(contract)) contract$candidate_parent_ids else NULL
  frozen_use <- isTRUE(conditions$candidate_parents_used) ||
    (is.list(roster) && isTRUE(roster$frozen)) ||
    length(frozen_ids) > 0L
  claimed <- isTRUE(reference_check$params$candidate_parents_used)
  if (!frozen_use && !claimed) {
    # Standalone reuse is granted here, and the stored vectors are what
    # scoring will read, so the marker-axis check belongs on this branch too:
    # the value comparison further down tolerates a re-ordered copy, but the
    # downstream re-sort by name would then meet values with other markers.
    # Checks from before the source record keep their old comparison.
    .check_stored_vector_axes(reference_check)
    return(invisible(TRUE))
  }
  if (is.list(roster) && isTRUE(roster$frozen)) {
    cli::cli_abort(c(
      "`reference_check` was built with a candidate catalog; pass that same catalog to `sibswift_assign()`.",
      "x" = paste0(
        "Without `candidate_parents`, the candidate (X) competition would be ",
        "switched off and the reuse would not reproduce the checked analysis."
      ),
      "i" = paste0(
        "Pass `candidate_parents = <the catalog checked>`; its source record ",
        "is checked before scoring."
      )
    ))
  }
  detail <- if (claimed) {
    "Its `params` record candidate use, but the source record has no frozen roster."
  } else {
    "Its source record says a catalog was used, although `params$candidate_parents_used` does not."
  }
  cli::cli_abort(c(
    "`reference_check` records candidate-parent use but does not carry a frozen catalog source record.",
    "x" = detail,
    "i" = "Rebuild the reference check with the current version and the same `candidate_parents`."
  ))
}

.contract_abort <- function(detail) {
  cli::cli_abort(c(
    "`reference_check` source record is internally inconsistent.",
    "x" = detail
  ))
}

.check_contract_axes <- function(contract) {
  marker_ok <- identical(contract$marker_count,
                         as.integer(length(contract$marker_ids))) &&
    identical(contract$marker_encoding, .genotype_encoding)
  reference <- contract$reference_genotype
  genotype_ok <- is.matrix(reference) &&
    identical(colnames(reference), contract$marker_ids) &&
    identical(rownames(reference), contract$reference_ids)
  if (!marker_ok || !genotype_ok) {
    .contract_abort(
      "Its marker axis or frozen reference genotype does not match its own recorded IDs."
    )
  }
  covered <- unique(c(
    contract$parent_ids,
    contract$ref_sib_ids,
    contract$background$sample_ids,
    contract$candidate_roster$ids
  ))
  missing <- setdiff(covered, contract$reference_ids)
  if (length(missing) > 0L) {
    .contract_abort(paste0(
      "Some reference IDs have no frozen genotype row: ",
      paste(utils::head(missing, 5L), collapse = ", "), "."
    ))
  }
  if (length(contract$population_af) != contract$marker_count ||
      length(contract$error_rate) != contract$marker_count) {
    .contract_abort(
      "Its population frequencies or error rate do not have one value per frozen marker."
    )
  }
  if (!isTRUE(contract$error_rate_mode %in% c("scalar", "marker_vector"))) {
    .contract_abort("Its recorded `error_rate` shape is not a defined value.")
  }
  invisible(TRUE)
}

.check_contract_roster <- function(contract) {
  if (!isTRUE(contract$check_conditions$candidate_parents_used)) {
    .contract_abort(
      "It carries a candidate roster but does not record that the reference check used one."
    )
  }
  if (!identical(contract$candidate_parent_ids,
                 contract$candidate_roster$sorted_ids)) {
    .contract_abort("Its frozen candidate IDs do not match the frozen roster.")
  }
  invisible(TRUE)
}

.check_contract_perm <- function(contract) {
  effective <- contract$ref_sib_effective_map
  expected <- contract$ref_sib_map
  applied <- isTRUE(contract$permutation_applied)
  if (applied) {
    plan <- contract$permutation_map
    if (is.null(plan) || !all(c("individual_id", "from_family", "to_family") %in%
      names(plan))) {
      .contract_abort(
        "It records an applied reference-sibling permutation without a usable permutation map."
      )
    }
    index <- match(plan$individual_id, expected$individual_id)
    if (anyNA(index) ||
        !identical(expected$family_id[index], plan$from_family)) {
      .contract_abort(
        "Its permutation map does not describe the frozen original reference-sibling records."
      )
    }
    expected$family_id[index] <- plan$to_family
  } else if (!is.null(contract$permutation_map)) {
    .contract_abort(
      "It carries a permutation map but does not mark the permutation as applied."
    )
  }
  if (!identical(effective, expected)) {
    .contract_abort(
      "Its effective reference-sibling map is not consistent with the original map and the permutation record."
    )
  }
  # The setting records the request; the applied flag records the outcome. A
  # requested permutation that found no unambiguous two-family swap applies
  # nothing, and the reference check remains a valid frozen source. An applied swap with
  # no such request is the inconsistent combination.
  if (applied && !isTRUE(contract$check_conditions$apply_permutation)) {
    .contract_abort(
      "It records an applied reference-sibling permutation although its ref_check conditions did not request one."
    )
  }
  invisible(TRUE)
}

.check_contract_tables <- function(contract) {
  required <- c(
    "parents", "ref_sibs", "bundles", "provisional_parent_pairs",
    "component_ambiguity", "families", "convergence"
  )
  if (!is.list(contract$conclusions) ||
      !all(required %in% names(contract$conclusions))) {
    .contract_abort("Its frozen ref_check conclusions are incomplete.")
  }
  invisible(TRUE)
}

.check_contract_self <- function(contract) {
  .check_contract_axes(contract)
  .check_contract_roster(contract)
  .check_contract_perm(contract)
  .check_contract_tables(contract)
  invisible(TRUE)
}

.check_reuse_markers <- function(contract, genotype) {
  if (!identical(contract$marker_ids, colnames(genotype))) {
    cli::cli_abort(c(
      "`genotype` marker IDs do not match the reference check's frozen marker axis.",
      "x" = .marker_axis_reason(colnames(genotype), contract$marker_ids)
    ))
  }
  invisible(TRUE)
}

.check_registered_parents <- function(contract, parents, genotype) {
  parent_entries <- .normalize_parents(parents, genotype)
  parent_entries <- .complete_parent_entries(
    parent_entries, contract$family_ids
  )
  if (!identical(.parent_map(parent_entries), contract$parent_map)) {
    cli::cli_abort(c(
      "Registered parent records do not match those frozen in `reference_check`.",
      "x" = "Family IDs, parent IDs or their order changed."
    ))
  }
  invisible(TRUE)
}

.check_registered_ref_sibs <- function(contract, ref_sibs, genotype) {
  ref_sib_table <- .normalize_ref_sibs(ref_sibs, genotype)
  if (!identical(
    .ref_sib_contract_map(ref_sib_table), contract$ref_sib_map
  )) {
    cli::cli_abort(c(
      "Registered reference-sibling records do not match those frozen in `reference_check`.",
      "x" = "Individual IDs, family labels, weights or their order changed."
    ))
  }
  # An explicit reference-sibling genotype attribute must not be skipped because
  # the IDs match: its marker axis and values are checked as its own material.
  geno <- attr(ref_sib_table, "geno")
  if (is.null(geno)) {
    return(list(table = ref_sib_table, genotype = NULL))
  }
  if (!is.matrix(geno)) {
    cli::cli_abort("`attr(ref_sibs, \"geno\")` must be a matrix.")
  }
  ids <- as.character(ref_sib_table$individual_id)
  if (is.null(rownames(geno)) || anyNA(rownames(geno)) ||
      anyDuplicated(rownames(geno))) {
    cli::cli_abort("Reference-sibling genotype attributes must have unique, non-missing row names.")
  }
  if (!setequal(rownames(geno), ids)) {
    cli::cli_abort(c(
      "Reference-sibling genotype attributes do not describe the supplied reference siblings.",
      "x" = "Row names and `individual_id` describe different individuals."
    ))
  }
  markers <- colnames(geno)
  if (is.null(markers) || anyNA(markers) || anyDuplicated(markers)) {
    cli::cli_abort(c(
      "Reference-sibling genotype attribute marker IDs do not match the reference check's frozen marker axis.",
      "x" = "Its marker names are missing, missing-valued or duplicated."
    ))
  }
  if (!setequal(markers, contract$marker_ids)) {
    removed <- setdiff(contract$marker_ids, markers)
    added <- setdiff(markers, contract$marker_ids)
    cli::cli_abort(c(
      "Reference-sibling genotype attribute marker IDs do not match the reference check's frozen marker axis.",
      "x" = sprintf(
        "Marker IDs differ (missing: %s; unexpected: %s).",
        if (length(removed) == 0L) {
          "none"
        } else {
          paste(utils::head(removed, 3L), collapse = ", ")
        },
        if (length(added) == 0L) {
          "none"
        } else {
          paste(utils::head(added, 3L), collapse = ", ")
        }
      )
    ))
  }
  # Values are compared by marker name, as the one-shot path does: the same
  # material with columns in another order is the same source, not a mismatch.
  geno <- geno[, contract$marker_ids, drop = FALSE]
  .check_frozen_genotypes(
    contract$reference_genotype,
    geno[ids, , drop = FALSE],
    ids,
    contract$marker_ids,
    "reference-sibling genotype attributes"
  )
  list(table = ref_sib_table, genotype = geno[ids, , drop = FALSE])
}

.check_roster_columns <- function(roster, candidate_parents) {
  current <- as.list(candidate_parents)
  for (column in roster$columns) {
    reference <- roster$table[[column]]
    supplied <- current[[column]]
    if (identical(reference, supplied, num.eq = FALSE, single.NA = FALSE)) {
      next
    }
    changed <- which(!vapply(seq_along(supplied), function(index) {
      identical(
        reference[index], supplied[index],
        num.eq = FALSE, single.NA = FALSE
      )
    }, logical(1)))
    detail <- if (length(changed) > 0L) {
      sprintf(
        "Column %s first differs at row %s.",
        column, roster$ids[changed[[1L]]]
      )
    } else {
      sprintf("Column %s differs in its attributes or names.", column)
    }
    cli::cli_abort(c(
      "`candidate_parents` differs from the catalog frozen in `reference_check`.",
      "x" = detail
    ))
  }
  invisible(TRUE)
}

.check_roster_genotypes <- function(roster, candidate_parents, genotype,
                                         contract) {
  ids <- as.character(candidate_parents$parent_id)
  geno <- attr(candidate_parents, "geno")
  if (!identical(dim(geno), roster$genotype_dim) ||
      !identical(dimnames(geno), roster$genotype_dimnames) ||
      !identical(
        .extra_attributes(geno, c("dim", "dimnames")),
        roster$genotype_attributes,
        num.eq = FALSE, single.NA = FALSE
      )) {
    cli::cli_abort(c(
      "`attr(candidate_parents, \"geno\")` does not match the catalog frozen in `reference_check`.",
      "x" = "Its shape, marker axis or attributes changed."
    ))
  }
  .check_frozen_genotypes(
    contract$reference_genotype,
    geno,
    ids,
    contract$marker_ids,
    "candidate parent genotype attributes"
  )
  .check_frozen_genotypes(
    contract$reference_genotype,
    genotype,
    ids,
    contract$marker_ids,
    "candidate parent rows in `genotype`"
  )
  invisible(TRUE)
}

.check_candidate_roster <- function(roster, candidate_parents, genotype,
                                         contract) {
  .validate_candidate_parents(
    candidate_parents,
    n_markers = contract$marker_count,
    marker_ids = contract$marker_ids
  )
  if (!identical(class(candidate_parents), roster$class) ||
      !identical(names(candidate_parents), roster$columns)) {
    cli::cli_abort(c(
      "`candidate_parents` does not match the catalog frozen in `reference_check`.",
      "x" = "Its class or column set changed."
    ))
  }
  ids <- as.character(candidate_parents$parent_id)
  if (!identical(ids, roster$ids)) {
    added <- setdiff(ids, roster$ids)
    removed <- setdiff(roster$ids, ids)
    # Compare element by element: `identical()` over the whole vector answers
    # one boolean for the pair, so asking it for a position always said 1 and
    # named the first row even when the change was further down.
    first <- if (length(ids) == length(roster$ids)) {
      which(!vapply(seq_along(ids), function(index) {
        identical(ids[[index]], roster$ids[[index]])
      }, logical(1)))
    } else {
      integer(0)
    }
    detail <- if (length(added) > 0L || length(removed) > 0L) {
      parts <- character(0)
      if (length(added) > 0L) {
        parts <- c(parts, paste0(
          "Added (not frozen): ",
          paste(utils::head(added, 3L), collapse = ", "), "."
        ))
      }
      if (length(removed) > 0L) {
        parts <- c(parts, paste0(
          "Missing (frozen): ",
          paste(utils::head(removed, 3L), collapse = ", "), "."
        ))
      }
      paste(parts, collapse = " ")
    } else if (length(first) > 0L) {
      sprintf(
        "First order difference at position %d (`%s` versus `%s`).",
        first[[1L]], ids[[first[[1L]]]], roster$ids[[first[[1L]]]]
      )
    } else {
      sprintf(
        "The same IDs appear with different multiplicities (%d versus %d rows).",
        length(ids), length(roster$ids)
      )
    }
    cli::cli_abort(c(
      "`candidate_parents` does not match the catalog frozen in `reference_check`.",
      "x" = detail
    ))
  }
  if (!identical(attr(candidate_parents, "row.names"), roster$row_names) ||
      !identical(nrow(candidate_parents), roster$n_row)) {
    cli::cli_abort(c(
      "`candidate_parents` does not match the catalog frozen in `reference_check`.",
      "x" = "Its row labels or row count changed."
    ))
  }
  roles <- as.character(candidate_parents$role)
  if (!identical(roles, roster$roles)) {
    position <- which(roles != roster$roles)[[1L]]
    cli::cli_abort(c(
      "`candidate_parents` roles do not match the catalog frozen in `reference_check`.",
      "x" = sprintf(
        "Individual %s: frozen %s, supplied %s.",
        ids[[position]], roster$roles[[position]], roles[[position]]
      )
    ))
  }
  if (!identical(
    .extra_attributes(
      candidate_parents, c("names", "class", "row.names", "geno")
    ),
    roster$extra_attributes,
    num.eq = FALSE, single.NA = FALSE
  )) {
    cli::cli_abort(c(
      "`candidate_parents` does not match the catalog frozen in `reference_check`.",
      "x" = "Attributes other than the table columns and genotype matrix changed."
    ))
  }
  .check_roster_columns(roster, candidate_parents)
  .check_roster_genotypes(roster, candidate_parents, genotype, contract)
  invisible(TRUE)
}

.check_frozen_background <- function(contract, reference_check, genotype,
                                          population_af) {
  metadata <- reference_check$background_metadata
  if (!identical(metadata$marker_ids, contract$marker_ids) ||
      !identical(
        contract$background,
        metadata[c("frequency_source", "sample_ids")]
      )) {
    cli::cli_abort(c(
      "`reference_check` background metadata do not match its source record.",
      "x" = "Frequency source, sample IDs or marker axis changed."
    ))
  }
  .check_stored_vector_axis(
    reference_check$population_af, contract$marker_ids, "population frequencies"
  )
  if (!.same_numeric(reference_check$population_af,
                          contract$population_af)) {
    cli::cli_abort(c(
      "`reference_check` population frequencies do not match its source record.",
      "x" = "The stored frequency vector changed."
    ))
  }
  if (is.null(population_af)) {
    return(invisible(TRUE))
  }
  supplied <- .population_af(genotype, population_af)
  if (length(supplied) != contract$marker_count) {
    cli::cli_abort("`population_af` does not have one value per frozen marker.")
  }
  if (!.same_numeric(supplied, contract$population_af)) {
    index <- .first_changed_value(supplied, contract$population_af)
    cli::cli_abort(c(
      "`population_af` does not match the frequencies frozen in `reference_check`.",
      "x" = sprintf(
        "Marker %s: frozen %.17g, supplied %.17g.",
        contract$marker_ids[[index]],
        contract$population_af[[index]],
        supplied[[index]]
      )
    ))
  }
  invisible(TRUE)
}

.check_frozen_parameters <- function(contract, error_rate,
                                          error_rate_supplied,
                                          ref_sib_contamination,
                                          contamination_supplied) {
  if (error_rate_supplied) {
    supplied <- .normalize_marker_vector(
      error_rate,
      contract$marker_count,
      "error_rate",
      lower = 0,
      upper = 1,
      marker_ids = contract$marker_ids
    )
    if (!.same_numeric(supplied, contract$error_rate)) {
      index <- .first_changed_value(supplied, contract$error_rate)
      cli::cli_abort(c(
        "`error_rate` does not match the values frozen in `reference_check`.",
        "x" = sprintf(
          "Marker %s: frozen %.17g, supplied %.17g.",
          contract$marker_ids[[index]],
          contract$error_rate[[index]],
          supplied[[index]]
        )
      ))
    }
  }
  if (contamination_supplied) {
    frozen <- contract$check_conditions$ref_sib_contamination
    if (!.same_numeric(ref_sib_contamination, frozen)) {
      cli::cli_abort(c(
        "`ref_sib_contamination` does not match the value frozen in `reference_check`.",
        "x" = sprintf(
          "Frozen %.17g, supplied %.17g.",
          frozen, ref_sib_contamination
        )
      ))
    }
  }
  invisible(TRUE)
}

.check_check_conditions <- function(contract, reference_check) {
  known <- c(names(contract$check_conditions), .check_run_record)
  extra <- setdiff(names(reference_check$params), known)
  if (length(extra) > 0L) {
    cli::cli_abort(c(
      "`reference_check` ref_check conditions do not match its source record.",
      "x" = "It carries conditions the source record never froze: {.val {utils::head(extra, 5L)}}."
    ))
  }
  if (!identical(
    reference_check$params[names(contract$check_conditions)],
    contract$check_conditions,
    num.eq = FALSE, single.NA = FALSE
  )) {
    cli::cli_abort(c(
      "`reference_check` ref_check conditions do not match its source record.",
      "x" = "Prior, threshold, iteration, state-space or permutation settings changed."
    ))
  }
  .check_stored_vector_axis(
    reference_check$error_rate, contract$marker_ids, "error rate"
  )
  if (!.same_numeric(reference_check$error_rate, contract$error_rate) ||
      !identical(reference_check$error_rate_mode, contract$error_rate_mode)) {
    cli::cli_abort(c(
      "`reference_check` error rate does not match its source record.",
      "x" = "The stored error rate vector or its input shape changed."
    ))
  }
  invisible(TRUE)
}

.check_check_conclusions <- function(contract, reference_check) {
  reference <- contract$conclusions
  for (field in c(
    "parents", "ref_sibs", "bundles", "provisional_parent_pairs",
    "component_ambiguity", "families"
  )) {
    if (!identical(
      reference_check[[field]], reference[[field]],
      num.eq = FALSE, single.NA = FALSE
    )) {
      cli::cli_abort(c(
        "`reference_check` ref_check conclusions do not match its source record.",
        "x" = "The frozen field {.field {field}} changed after the reference check was built."
      ))
    }
  }
  if (!identical(
    .matrix_shape(reference_check$ref_sib_log_bf_matrix),
    reference$ref_sib_log_bf
  ) || !identical(
    .matrix_shape(reference_check$ref_sib_effective_marker_count),
    reference$ref_sib_effective_marker_count
  )) {
    cli::cli_abort(c(
      "`reference_check` ref_check conclusions do not match its source record.",
      "x" = "A reference-sibling score or effective-marker matrix changed shape, axis or type."
    ))
  }
  if (!identical(
    reference_check$convergence, reference$convergence,
    num.eq = FALSE, single.NA = FALSE
  )) {
    cli::cli_abort(c(
      "`reference_check` ref_check conclusions do not match its source record.",
      "x" = "The convergence record changed."
    ))
  }
  invisible(TRUE)
}

.check_checked_materials <- function(contract, reference_check) {
  reference <- contract$conclusions
  parents <- reference_check$checked_parents
  ref_sibs <- reference_check$checked_ref_sibs
  if (!identical(class(parents), reference$checked_parent_class)) {
    cli::cli_abort(c(
      "`reference_check` effective parent materials changed.",
      "x" = "Their class no longer matches the frozen source record."
    ))
  }
  if (!identical(.parent_map(parents), reference$checked_parent_map)) {
    cli::cli_abort(c(
      "`reference_check` effective parent materials changed.",
      "x" = "The retained families or their parent IDs differ from the frozen source record."
    ))
  }
  for (family_id in names(parents)) {
    entry <- parents[[family_id]]
    for (role in c("sire", "dam")) {
      id <- entry[[paste0(role, "_id")]]
      if (!.has_id(id)) {
        next
      }
      geno <- entry[[paste0(role, "_geno")]]
      if (is.null(geno)) {
        cli::cli_abort(c(
          "`reference_check` effective parent materials changed.",
          "x" = "Family {.val {family_id}} {role} {.val {id}} has no genotype."
        ))
      }
      frozen <- contract$reference_genotype[as.character(id), , drop = FALSE]
      if (!.same_numeric(geno, frozen)) {
        marker <- .first_changed_marker(
          as.numeric(geno), as.numeric(frozen), contract$marker_ids
        )
        cli::cli_abort(c(
          "`reference_check` effective parent genotypes do not match the frozen reference.",
          "x" = sprintf(
            "Family %s %s %s differs at marker %s.",
            family_id, role, id, marker
          )
        ))
      }
    }
  }
  if (!identical(class(ref_sibs), reference$checked_ref_sib_class) ||
      !identical(names(ref_sibs), reference$checked_ref_sib_columns) ||
      !identical(
        .ref_sib_contract_map(ref_sibs),
        reference$checked_ref_sib_map
      )) {
    cli::cli_abort(c(
      "`reference_check` effective reference-sibling materials changed.",
      "x" = "Their class, columns, membership, weights or family labels differ from the frozen source record."
    ))
  }
  ids <- as.character(ref_sibs$individual_id)
  if (length(ids) > 0L) {
    geno <- attr(ref_sibs, "geno")
    if (is.null(geno) || !identical(colnames(geno), contract$marker_ids)) {
      cli::cli_abort(c(
        "`reference_check` effective reference-sibling genotypes do not match the frozen reference.",
        "x" = "The reference-sibling genotype attribute is missing or on a different marker axis."
      ))
    }
    .check_frozen_genotypes(
      contract$reference_genotype,
      geno,
      ids,
      contract$marker_ids,
      "effective reference-sibling genotypes"
    )
  }
  invisible(TRUE)
}

.check_permutation_record <- function(contract, reference_check) {
  if (!identical(
    reference_check$permutation_applied,
    isTRUE(contract$permutation_applied)
  ) || !identical(
    reference_check$permutation_map, contract$permutation_map,
    num.eq = FALSE, single.NA = FALSE
  )) {
    cli::cli_abort(c(
      "`reference_check` permutation record does not match its source record.",
      "x" = "The applied flag or permutation map changed."
    ))
  }
  original <- reference_check$ref_sibs_original
  if (!isTRUE(contract$permutation_applied)) {
    if (!is.null(original)) {
      cli::cli_abort(c(
        "`reference_check` permutation record does not match its source record.",
        "x" = "It carries original reference siblings although no permutation was applied."
      ))
    }
    return(invisible(TRUE))
  }
  if (is.null(original)) {
    cli::cli_abort(c(
      "`reference_check` permutation record does not match its source record.",
      "x" = "The original reference-sibling records are missing."
    ))
  }
  if (!identical(.ref_sib_contract_map(original), contract$ref_sib_map)) {
    cli::cli_abort(c(
      "`reference_check` original reference-sibling records do not match the frozen source.",
      "x" = "Their IDs, family labels or weights changed."
    ))
  }
  geno <- attr(original, "geno")
  ids <- as.character(original$individual_id)
  if (!is.null(geno) && length(ids) > 0L) {
    if (!identical(colnames(geno), contract$marker_ids)) {
      cli::cli_abort(c(
        "`reference_check` original reference-sibling genotypes are on a different marker axis.",
        "x" = .marker_axis_reason(colnames(geno), contract$marker_ids)
      ))
    }
    .check_frozen_genotypes(
      contract$reference_genotype,
      geno[ids, , drop = FALSE],
      ids,
      contract$marker_ids,
      "original reference-sibling genotypes"
    )
  }
  invisible(TRUE)
}

#' Verify that a supplied frozen ref_check matches the materials of this call
#'
#' Called only when `sibswift_assign()` receives both `reference_check` and
#' `candidate_parents`. Every item in the reference check's versioned source
#' record is compared with the materials supplied here before any scoring:
#' marker axis, frozen reference genotypes, registered parents, reference
#' siblings, the full candidate roster, background/frequency, error rate and
#' ref_check conditions, plus the integrity of the frozen conclusions. A
#' mismatch aborts and names the field, individual and marker. Nothing is
#' re-checked, dropped, or replaced by a different frequency.
#'
#' @param reference_check A furnished `sibswift_reference_check` object.
#' @param genotype The genotype matrix supplied to `sibswift_assign()`.
#' @param parents The registered parents supplied to `sibswift_assign()`.
#' @param ref_sibs The reference siblings supplied to `sibswift_assign()`.
#' @param candidate_parents The candidate catalog supplied to `sibswift_assign()`.
#' @param population_af The caller's `population_af`, or `NULL`.
#' @param error_rate The caller's `error_rate`.
#' @param error_rate_supplied Whether `error_rate` was supplied explicitly.
#' @param ref_sib_contamination The caller's `ref_sib_contamination`.
#' @param contamination_supplied Whether it was supplied explicitly.
#' @return The input ref_check, invisibly.
#' @keywords internal
.validate_reuse_contract <- function(reference_check, genotype, parents,
                                          ref_sibs, candidate_parents,
                                          population_af, error_rate,
                                          error_rate_supplied,
                                          ref_sib_contamination,
                                          contamination_supplied) {
  if (!inherits(reference_check, "sibswift_reference_check")) {
    cli::cli_abort("`reference_check` must inherit from `sibswift_reference_check`.")
  }
  contract <- reference_check$contract
  .require_reuse_contract(contract)
  .check_contract_self(contract)
  .check_reuse_markers(contract, genotype)
  .check_frozen_genotypes(
    contract$reference_genotype,
    genotype,
    contract$reference_ids,
    contract$marker_ids,
    "reference genotypes"
  )
  .check_registered_parents(contract, parents, genotype)
  .check_registered_ref_sibs(contract, ref_sibs, genotype)
  .check_candidate_roster(
    contract$candidate_roster, candidate_parents, genotype, contract
  )
  .check_frozen_background(
    contract, reference_check, genotype, population_af
  )
  .check_frozen_parameters(
    contract, error_rate, error_rate_supplied,
    ref_sib_contamination, contamination_supplied
  )
  .check_check_conditions(contract, reference_check)
  .check_check_conclusions(contract, reference_check)
  .check_checked_materials(contract, reference_check)
  .check_permutation_record(contract, reference_check)
  invisible(reference_check)
}
