# ============================================================================
# cross_candidates.R — Registered parent records and cross candidates
# ============================================================================
#
# Owns registered-parent records, role-compatible sire/dam candidates,
# candidate classes, virtual parent IDs and the candidate-to-parent conversion.
# Block scoring, bounded state, competition, provisional search, latent nodes
# and public workflow remain in their respective modules.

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
# persistent socket cluster too small for the scan that follows. A
# single-parent scan (`parent_role = "dam"` or `"sire"`) has one column per
# searched parent, so its bound is that role's count alone.
.cross_scan_axis <- function(candidate_parents, parent_entries,
                             parent_role = "pair") {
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
  if (!identical(parent_role, "pair")) {
    return(as.integer(role_ids(parent_role)))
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

# Single-parent discovery: one candidate per searched parent. The other
# parent's ID is missing, so the X scorer draws that parent's gamete from the
# population frequency. The key `DAM:<parent_id>` or `SIRE:<parent_id>` has no
# sire-dam separator, so the parent ID is used without escaping. The roster
# order of `records` is kept.
.reg_single_parent_candidates <- function(records, role) {
  records <- .complete_parent_fields(records)
  if (nrow(records) == 0L) {
    return(.empty_cross_candidates())
  }
  own <- function(field) as.character(records[[field]])
  missing <- rep(NA_character_, nrow(records))
  is_sire <- identical(role, "sire")
  side <- function(field, sire_side) {
    if (identical(is_sire, sire_side)) own(field) else missing
  }
  data.frame(
    proposed_family_id = paste0(toupper(role), ":", own("parent_id")),
    sire_id = side("parent_id", TRUE),
    dam_id = side("parent_id", FALSE),
    sire_source_family_ids = side("source_family_ids", TRUE),
    dam_source_family_ids = side("source_family_ids", FALSE),
    sire_source_statuses = side("source_statuses", TRUE),
    dam_source_statuses = side("source_statuses", FALSE),
    sire_reference_class = side("reference_class", TRUE),
    dam_reference_class = side("reference_class", FALSE),
    candidate_reference_class = own("reference_class"),
    stringsAsFactors = FALSE
  )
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

.cross_parents <- function(candidates, genotype) {
  # A single-parent candidate has one missing ID; its genotype stays NULL so
  # the scorers treat that parent as unsampled.
  parent_row <- function(parent_id) {
    if (.has_id(parent_id)) .genotype_row(genotype, parent_id) else NULL # nolint: object_usage_linter.
  }
  cross_parents <- lapply(seq_len(nrow(candidates)), function(index) {
    sire_id <- candidates$sire_id[[index]]
    dam_id <- candidates$dam_id[[index]]
    list(
      family_id = candidates$proposed_family_id[[index]],
      sire_id = sire_id,
      dam_id = dam_id,
      sire_geno = parent_row(sire_id),
      dam_geno = parent_row(dam_id)
    )
  })
  names(cross_parents) <- candidates$proposed_family_id
  class(cross_parents) <- "sibswift_parents"
  cross_parents
}
