#' Validate a sibswift result
#'
#' Check the structure, identifiers, dimensions and status columns of an
#' assignment result or an offspring-only reconstruction result. The two main
#' functions call the same validator before returning, so an inconsistent result
#' is reported at the source rather than when a table is exported.
#'
#' @param x An object returned by [sibswift_assign()] or
#'   [sibswift_reconstruct_sibs()].
#' @return `x`, invisibly, when the result is valid. An invalid result stops
#'   with an error that names the failed component.
#' @details The validator checks the output contract, not the genetic model.
#'   It does not re-score candidates or re-run an assignment decision rule. A valid result
#'   may still carry `NA` in a numeric evidence column, and an empty candidate
#'   set is valid when the corresponding matrix has zero columns. For a
#'   reconstruction, every pair label is cross-checked against the membership
#'   FS/HS status and group IDs used by the public relation table.
#' @family result-contract
#' @examples
#' sim <- simulate_sibswift_data(
#'   n_families = 2, n_snps = 60, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 7
#' )
#' fit <- sibswift_assign(
#'   sim$genotype, sim$parents, sim$ref_sibs,
#'   backend = "R", n_cores = 1L
#' )
#' validate_sibswift_result(fit)
#' @export
validate_sibswift_result <- function(x) {
  result_classes <- c("sibswift_result", "sibswift_fs_reconstruction")
  # Use the repository's checkmate assertion, then preserve the established
  # cli error text for this public entry point.
  tryCatch(
    checkmate::assert_multi_class(x, result_classes, .var.name = "x"),
    error = function(e) {
      cli::cli_abort(c(
        "`x` is not a sibswift result.",
        "x" = "Expected class `sibswift_result` or `sibswift_fs_reconstruction`."
      ))
    }
  )
  if (inherits(x, "sibswift_result")) {
    .validate_assignment_result(x)
  } else if (inherits(x, "sibswift_fs_reconstruction")) {
    .validate_recon_result(x)
  }
  invisible(x)
}

.validate_result_abort <- function(component, message) {
  cli::cli_abort(c(
    "Invalid sibswift result in {.field {component}}.",
    "x" = message
  ))
}

.validate_result_versions <- function(x) {
  if (!identical(x$schema_version, .sibswift_schema_version)) {
    .validate_result_abort(
      "schema_version",
      "Expected the current output structure version."
    )
  }
  if (!is.character(x$package_version) || length(x$package_version) != 1L ||
      is.na(x$package_version) || !nzchar(x$package_version)) {
    .validate_result_abort(
      "package_version",
      "Expected one non-missing package version string."
    )
  }
  invisible(NULL)
}

.validate_result_frame <- function(x, component, required) {
  if (!is.data.frame(x)) {
    .validate_result_abort(component, "Expected a data frame.")
  }
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      component,
      paste("Missing columns:", paste(missing, collapse = ", "), ".")
    )
  }
  invisible(NULL)
}

.validate_result_matrix <- function(x, component, ids, family_ids = NULL) {
  if (!is.matrix(x)) {
    .validate_result_abort(component, "Expected a matrix.")
  }
  # R drops zero-length dimnames, so a matrix with no individuals has NULL
  # row names rather than `character(0)`. Treat that as the empty ID vector so
  # an empty result can still be validated and exported.
  rn <- if (is.null(rownames(x)) && nrow(x) == 0L) character(0) else rownames(x)
  if (!identical(rn, ids)) {
    .validate_result_abort(
      component,
      "Row names must be the assignment individual IDs in the same order."
    )
  }
  cn <- colnames(x)
  if (ncol(x) > 0L) {
    if (is.null(cn) || anyNA(cn) || any(!nzchar(cn)) || anyDuplicated(cn)) {
      .validate_result_abort(
        component,
        "Column names must be unique, non-missing and nonblank (zero columns are allowed)."
      )
    }
  } else if (!is.null(cn) && length(cn)) {
    .validate_result_abort(
      component,
      "A zero-column matrix must not carry column names."
    )
  }
  if (!is.null(family_ids) && !identical(cn, family_ids)) {
    .validate_result_abort(
      component,
      "Column names must match the scored family axis."
    )
  }
  invisible(NULL)
}

.validate_assignment_result <- function(x) {
  .validate_result_versions(x)
  required <- c(
    "assignment", "topk", "score_matrix", "conditional_score_matrix",
    "conflict_matrix", "ibs_matrix", "reference_family_table", "params"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "result",
      paste("Missing components:", paste(missing, collapse = ", "), ".")
    )
  }
  asgn <- .validate_assignment_table(x$assignment)
  ids <- as.character(asgn$individual_id)
  family_ids <- .validate_assignment_matrices(x, ids)
  .validate_assignment_topk(x, ids, family_ids)
  invisible(NULL)
}

.validate_assignment_table <- function(asgn) {
  .validate_result_frame(asgn, "assignment", c(
    "individual_id", "assigned_family", "status", "reject_reason",
    "top1_family", "top1_log_bf", "top1_score", "top2_family",
    "top2_log_bf", "top2_score", "family_gap_log_score",
    "parent_evidence_count", "ref_sib_evidence_count"
  ))
  ids <- as.character(asgn$individual_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "assignment$individual_id",
      "Individual IDs must be unique, non-missing and nonblank."
    )
  }
  status <- as.character(asgn$status)
  if (anyNA(status) || any(!status %in% c("ASSIGNED", "REJECT"))) {
    .validate_result_abort(
      "assignment$status",
      "Status must be `ASSIGNED` or `REJECT`."
    )
  }
  reason <- as.character(asgn$reject_reason)
  if (any(status == "REJECT" & (is.na(reason) | !nzchar(reason)))) {
    .validate_result_abort(
      "assignment$reject_reason",
      "Every not-assigned (REJECT) individual must carry a reason."
    )
  }
  assigned <- as.character(asgn$assigned_family)
  if (any(status == "ASSIGNED" & (is.na(assigned) | !nzchar(assigned)))) {
    .validate_result_abort(
      "assignment$assigned_family",
      "Every assigned individual must carry an assigned_family label."
    )
  }
  for (column in c("top1_log_bf", "top1_score", "family_gap_log_score")) {
    if (!is.numeric(asgn[[column]])) {
      .validate_result_abort(
        paste0("assignment$", column),
        "Expected a numeric evidence column."
      )
    }
  }
  asgn
}

.validate_assignment_matrices <- function(x, ids) {
  .validate_result_matrix(x$score_matrix, "score_matrix", ids)
  family_ids <- colnames(x$score_matrix)
  for (component in c(
    "conditional_score_matrix", "conflict_matrix", "ibs_matrix"
  )) {
    .validate_result_matrix(x[[component]], component, ids, family_ids)
  }
  family_ids
}

.validate_assignment_topk <- function(x, ids, family_ids) {
  topk_names <- if (is.null(names(x$topk)) && !length(x$topk)) {
    character(0)
  } else {
    names(x$topk)
  }
  if (!is.list(x$topk) || !identical(topk_names, ids)) {
    .validate_result_abort(
      "topk",
      "Expected a named list with one table per assignment individual, in order."
    )
  }
  universe <- unique(c(
    family_ids,
    if (is.data.frame(x$reference_family_table)) {
      as.character(x$reference_family_table$family_id)
    } else {
      character(0)
    }
  ))
  for (i in seq_along(x$topk)) {
    .validate_topk_table(x$topk[[i]], ids[[i]], universe)
  }
  invisible(NULL)
}

.validate_topk_table <- function(tab, id, universe) {
  .validate_result_frame(
    tab, paste0("topk$", id), c("rank", "family_id", "score", "log_bf")
  )
  if (!nrow(tab)) {
    return(invisible(NULL))
  }
  fam <- as.character(tab$family_id)
  if (anyNA(fam) || any(!nzchar(fam)) || any(!fam %in% universe)) {
    .validate_result_abort(
      paste0("topk$", id, "$family_id"),
      "Candidate families must trace to the scored or reference family set."
    )
  }
  if (!is.numeric(tab$score) || !is.numeric(tab$log_bf)) {
    .validate_result_abort(
      paste0("topk$", id),
      "`score` and `log_bf` must be numeric."
    )
  }
  if (anyNA(tab$rank) || anyDuplicated(tab$rank)) {
    .validate_result_abort(
      paste0("topk$", id, "$rank"),
      "Candidate ranks must be unique and non-missing."
    )
  }
  invisible(NULL)
}

.validate_recon_result <- function(x) {
  .validate_result_versions(x)
  required <- c(
    "membership", "fs_groups", "hs_groups", "pairs", "diagnostics", "params"
  )
  missing <- setdiff(required, names(x))
  if (length(missing)) {
    .validate_result_abort(
      "result",
      paste("Missing components:", paste(missing, collapse = ", "), ".")
    )
  }
  mem <- .validate_recon_membership(x$membership)
  .validate_group_table(
    x$fs_groups, "fs_groups", "fs_group_id",
    mem$fs_group_id, mem$fs_status, "FS"
  )
  .validate_group_table(
    x$hs_groups, "hs_groups", "hs_group_id",
    mem$hs_group_id, mem$hs_status, "HS"
  )
  if (!is.null(x$pairs)) {
    .validate_recon_pairs(x$pairs, mem, x$params)
  }
  invisible(NULL)
}

.validate_recon_membership <- function(mem) {
  .validate_result_frame(mem, "membership", c(
    "individual_id", "fs_group_id", "fs_status", "reason",
    "hs_group_id", "hs_status"
  ))
  ids <- as.character(mem$individual_id)
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) {
    .validate_result_abort(
      "membership$individual_id",
      "Individual IDs must be unique, non-missing and nonblank."
    )
  }
  fs <- .validate_recon_level(mem, "fs", "FS", "full-sib")
  hs <- .validate_recon_level(mem, "hs", "HS", "shared-parent")
  list(
    ids = ids,
    fs_status = fs$status, fs_group_id = fs$group_id,
    hs_status = hs$status, hs_group_id = hs$group_id
  )
}

.validate_recon_level <- function(mem, level, asserted, label) {
  status <- as.character(mem[[paste0(level, "_status")]])
  if (anyNA(status) || any(!status %in% c(asserted, "NOT_ASSERTED", "UNRESOLVED"))) {
    .validate_result_abort(
      paste0("membership$", level, "_status"),
      paste0(
        label, " status must be `", asserted,
        "`, `NOT_ASSERTED` or `UNRESOLVED`."
      )
    )
  }
  group <- as.character(mem[[paste0(level, "_group_id")]])
  if (anyNA(group)) {
    .validate_result_abort(
      paste0("membership$", level, "_group_id"),
      "Group IDs must not be missing; use an empty string when absent."
    )
  }
  if (any(status == asserted & !nzchar(group)) ||
      any(status != asserted & nzchar(group))) {
    .validate_result_abort(
      paste0("membership$", level, "_group_id"),
      paste0(
        "A ", label, " group ID must be present exactly for `",
        asserted, "` rows."
      )
    )
  }
  list(status = status, group_id = group)
}

.validate_recon_pairs <- function(pairs, mem, params) {
  .validate_result_frame(pairs, "pairs", c("id1", "id2", "relation_status"))
  ids <- mem$ids
  id1 <- as.character(pairs$id1)
  id2 <- as.character(pairs$id2)
  rel <- as.character(pairs$relation_status)
  if (anyNA(id1) || anyNA(id2) || any(id1 == id2) ||
      any(!id1 %in% ids) || any(!id2 %in% ids)) {
    .validate_result_abort(
      "pairs",
      "Pair IDs must be distinct members of the membership table."
    )
  }
  if (anyNA(rel) || any(!rel %in% c("FS", "HS", "NOT_ASSERTED", "UNRESOLVED"))) {
    .validate_result_abort(
      "pairs$relation_status",
      "Pair status must be `FS`, `HS`, `NOT_ASSERTED` or `UNRESOLVED`."
    )
  }
  canonical <- as.character(params$canonical_sample_order)
  if (length(canonical) != length(ids) || any(!ids %in% canonical)) {
    .validate_result_abort(
      "params$canonical_sample_order",
      "Expected the canonical order of every membership individual."
    )
  }
  r1 <- match(id1, canonical)
  r2 <- match(id2, canonical)
  if (any(r1 >= r2)) {
    .validate_result_abort(
      "pairs",
      "Each unordered pair must appear once with `id1` before `id2` in the canonical order."
    )
  }
  key <- paste(pmin(r1, r2), pmax(r1, r2), sep = "-")
  if (anyDuplicated(key)) {
    .validate_result_abort(
      "pairs",
      "Each unordered pair must appear exactly once."
    )
  }
  pos1 <- match(id1, ids)
  pos2 <- match(id2, ids)
  fs1 <- mem$fs_status[pos1]
  fs2 <- mem$fs_status[pos2]
  fsg1 <- mem$fs_group_id[pos1]
  fsg2 <- mem$fs_group_id[pos2]
  hs1 <- mem$hs_status[pos1]
  hs2 <- mem$hs_status[pos2]
  hsg1 <- mem$hs_group_id[pos1]
  hsg2 <- mem$hs_group_id[pos2]
  same_fs <- fs1 == "FS" & fs2 == "FS" &
    nzchar(fsg1) & fsg1 == fsg2
  same_hs <- hs1 == "HS" & hs2 == "HS" &
    nzchar(hsg1) & hsg1 == hsg2
  resolved <- fs1 != "UNRESOLVED" & fs2 != "UNRESOLVED"
  expected <- ifelse(
    same_fs, "FS",
    ifelse(resolved & same_hs & !same_fs, "HS",
           ifelse(resolved, "NOT_ASSERTED", "UNRESOLVED"))
  )
  mismatch <- which(rel != expected)
  if (length(mismatch)) {
    i <- mismatch[[1L]]
    .validate_result_abort(
      "pairs$relation_status",
      paste0(
        "Pair ", id1[[i]], "-", id2[[i]], " has status `", rel[[i]],
        "` but membership implies `", expected[[i]], "`."
      )
    )
  }
  invisible(NULL)
}

.validate_group_table <- function(groups, component, id_column, member_ids, status, level) {
  if (!is.data.frame(groups) || !all(c(id_column, "n_members") %in% names(groups))) {
    .validate_result_abort(
      component,
      paste("Expected a data frame with", id_column, "and n_members.")
    )
  }
  group_ids <- as.character(groups[[id_column]])
  if (anyNA(group_ids) || any(!nzchar(group_ids)) || anyDuplicated(group_ids)) {
    .validate_result_abort(
      paste0(component, "$", id_column),
      "Group IDs must be unique, non-missing and nonblank."
    )
  }
  expected_ids <- unique(member_ids[status == level])
  if (!setequal(expected_ids, group_ids)) {
    .validate_result_abort(
      component,
      "Group IDs must match the membership rows carrying that status."
    )
  }
  expected_n <- vapply(group_ids, function(g) sum(member_ids == g), integer(1))
  if (!identical(as.integer(groups$n_members), as.integer(expected_n))) {
    .validate_result_abort(
      paste0(component, "$n_members"),
      "Member counts must match the membership table."
    )
  }
  invisible(NULL)
}
