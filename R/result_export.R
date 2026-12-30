#' Write sibswift results to CSV
#'
#' Write the public tables of an assignment result, an offspring-only
#' reconstruction result, a candidate parent-pair discovery result or an
#' individual pedigree to a directory of CSV files. The result is validated
#' before any file is written.
#'
#' @param x A `sibswift_result`, `sibswift_fs_reconstruction`,
#'   `sibswift_parent_pair_discovery` or `sibswift_pedigree` object.
#' @param directory A new or existing directory. The directory is created when
#'   it does not exist; its parent must exist.
#' @param overwrite Logical. If `FALSE` (default), any existing target file
#'   stops the write before a file is changed.
#' @return A named character vector of written file paths, invisibly. Names are
#'   the CSV file names.
#' @details Assignment results write `assignments.csv`, `top_candidates.csv`,
#'   `reference_families.csv`, `rejection_reasons.csv` and `run_summary.csv`.
#'   Reconstruction results write `membership.csv`, `full_sib_groups.csv`,
#'   `shared_parent_groups.csv`, `family_partition.csv`, `pairs.csv` (when pairs are present) and
#'   `run_summary.csv`. A no-pairs reconstruction never writes `pairs.csv`; a
#'   stale `pairs.csv` in the target directory is treated as an existing target
#'   when `overwrite = FALSE` and removed when `overwrite = TRUE`. Discovery
#'   results write `discovery.csv`, `top_candidates.csv`, `candidate_pairs.csv`,
#'   `rejection_reasons.csv` and `run_summary.csv`; the candidate-pair export
#'   flattens `supporting_individual_ids` from the result object's list column
#'   to a semicolon-separated character column. Pedigree results write only
#'   `individual_pedigree.csv`. Their two parent ID columns use `0` for missing
#'   parents in CSV, while other missing fields keep the standard empty CSV
#'   representation. The R pedigree object continues to use `NA`. This export
#'   does not add founder rows, reorder individuals or infer parental sex.
#'   All export tables are checked for a common flat-table contract before any
#'   file is written; a table-level failure therefore leaves no earlier CSV
#'   behind. Empty tables are written with their header so a script can read
#'   every expected file. Matrices and nested diagnostics stay in the R object;
#'   they are not expanded into wide CSV tables.
#' @family result-contract
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 60, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 7
#' )
#' fit <- assign_families(
#'   sim$genotype, sim$parents, sim$ref_sibs,
#'   backend = "R", n_cores = 1L
#' )
#' out <- tempfile("sibswift-")
#' files <- write_result_tables(fit, out)
#' names(files)
#' unlink(out, recursive = TRUE)
#' @export
write_result_tables <- function(x, directory, overwrite = FALSE) {
  validate_result_object(x)
  checkmate::assert_string(directory)
  checkmate::assert_flag(overwrite)
  if (file.exists(directory) && !dir.exists(directory)) {
    cli::cli_abort("`directory` exists and is not a directory.")
  }
  is_reconstruction <- inherits(x, "sibswift_fs_reconstruction")
  is_discovery <- inherits(x, "sibswift_parent_pair_discovery")
  is_pedigree <- inherits(x, "sibswift_pedigree")
  pair_path <- if (is_reconstruction) file.path(directory, "pairs.csv") else NULL
  tables <- if (is_pedigree) {
    .pedigree_export_tables(x) # nolint: object_usage_linter. # Defined in pedigree_export.R.
  } else if (inherits(x, "sibswift_result")) {
    .assignment_export_tables(x)
  } else if (is_discovery) {
    .discovery_export_tables(x)
  } else {
    .reconstruction_export_tables(x)
  }
  .validate_export_tables(tables)
  paths <- file.path(directory, paste0(names(tables), ".csv"))
  targets <- paths
  if (is_reconstruction && is.null(x$pairs)) {
    targets <- c(targets, pair_path)
  }
  existing <- targets[file.exists(targets)]
  if (length(existing) && !overwrite) {
    cli::cli_abort(c(
      "Target files already exist and `overwrite = FALSE`.",
      "x" = "Existing: {.file {existing}}."
    ))
  }
  if (!dir.exists(directory)) {
    created <- dir.create(directory, recursive = FALSE, showWarnings = FALSE)
    if (!created) {
      cli::cli_abort("Could not create `directory`; its parent must exist.")
    }
  }
  for (i in seq_along(tables)) {
    data.table::fwrite(
      tables[[i]], paths[[i]], sep = ",", quote = TRUE, na = "",
      col.names = TRUE, encoding = "UTF-8"
    )
  }
  if (is_reconstruction && is.null(x$pairs) && file.exists(pair_path)) {
    if (!file.remove(pair_path)) {
      cli::cli_abort(c(
        "Could not remove stale `pairs.csv`.",
        "x" = "Path: {.file {pair_path}}."
      ))
    }
  }
  invisible(stats::setNames(paths, paste0(names(tables), ".csv")))
}

.assert_flat_table <- function(table, name) {
  if (!is.data.frame(table)) {
    cli::cli_abort("Export table `{name}` must be a data frame.")
  }
  list_columns <- names(table)[vapply(table, is.list, logical(1))]
  if (length(list_columns)) {
    cli::cli_abort(c(
      "Export table `{name}` contains list columns.",
      "x" = "List columns: {.val {list_columns}}."
    ))
  }
  invisible(table)
}

.validate_export_tables <- function(tables) {
  for (i in seq_along(tables)) {
    .assert_flat_table(tables[[i]], names(tables)[[i]])
  }
  invisible(tables)
}

.assignment_export_tables <- function(x) {
  asgn <- x$assignment
  reject <- .rejection_reason_long(asgn)
  top <- .top_candidates_long(x)
  ref <- x$reference_family_table
  list(
    assignments = asgn,
    top_candidates = top,
    reference_families = ref,
    rejection_reasons = reject,
    run_summary = .assignment_run_summary(x)
  )
}

.reconstruction_export_tables <- function(x) {
  tables <- list(
    membership = x$membership,
    full_sib_groups = x$fs_groups,
    shared_parent_groups = x$hs_groups,
    family_partition = x$family_partition
  )
  if (!is.null(x$pairs)) {
    tables$pairs <- x$pairs
  }
  tables$run_summary <- .reconstruction_run_summary(x)
  tables
}

.discovery_export_tables <- function(x) {
  list(
    discovery = x$discovery,
    top_candidates = .discovery_top_candidates_long(x),
    candidate_pairs = .discovery_candidate_export(x),
    rejection_reasons = .discovery_reason_long(x),
    run_summary = .discovery_run_summary(x)
  )
}

.discovery_top_candidates_long <- function(x) {
  ids <- names(x$topk)
  rows <- lapply(ids, function(id) {
    tab <- x$topk[[id]]
    if (is.null(tab) || !nrow(tab)) {
      return(NULL)
    }
    cbind(individual_id = rep(id, nrow(tab)), tab, stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(data.frame(
      individual_id = character(), rank = integer(),
      candidate_id = character(), sire_id = character(), dam_id = character(),
      log_bf = numeric(), conflict_rate = numeric(),
      effective_marker_count = integer(), relation_gap_log_bf = numeric(),
      relationship_effective_marker_count = integer(),
      top_alternative_relationship = character(), stringsAsFactors = FALSE
    ))
  }
  as.data.frame(data.table::rbindlist(rows, fill = TRUE))
}

.discovery_candidate_export <- function(x) {
  candidates <- x$candidates
  supporting <- vapply(
    candidates$supporting_individual_ids,
    .collapse_support_ids,
    character(1)
  )
  data.frame(
    candidate_id = as.character(candidates$candidate_id),
    sire_id = as.character(candidates$sire_id),
    dam_id = as.character(candidates$dam_id),
    candidate_reference_class = as.character(candidates$candidate_reference_class),
    n_candidate_support = as.integer(candidates$n_candidate_support),
    cohort_supported = as.logical(candidates$cohort_supported),
    supporting_individual_ids = supporting,
    stringsAsFactors = FALSE
  )
}

.collapse_support_ids <- function(ids) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids) & nzchar(ids)]
  paste(ids, collapse = ";")
}

.discovery_reason_long <- function(x) {
  discovery <- x$discovery
  uncertain <- discovery$discovery_status == "UNCERTAIN"
  rejection <- .reason_long(
    discovery$individual_id[uncertain],
    discovery$reject_reason[uncertain]
  )
  flagged <- discovery$discovery_status == "CANDIDATE" &
    !is.na(discovery$review_reason)
  review <- .reason_long(
    discovery$individual_id[flagged],
    discovery$review_reason[flagged]
  )
  rbind(rejection, review)
}

.reason_long <- function(individual_id, reject_reason) {
  individual_id <- as.character(individual_id)
  reject_reason <- as.character(reject_reason)
  rows <- lapply(seq_along(individual_id), function(i) {
    reasons <- trimws(strsplit(reject_reason[[i]], ";", fixed = TRUE)[[1L]])
    reasons <- reasons[!is.na(reasons) & nzchar(reasons)]
    if (!length(reasons)) {
      return(NULL)
    }
    data.frame(
      individual_id = rep(individual_id[[i]], length(reasons)),
      reason = reasons, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(data.frame(
      individual_id = character(), reason = character(),
      stringsAsFactors = FALSE
    ))
  }
  rownames(out) <- NULL
  out
}

.rejection_reason_long <- function(asgn) {
  rejected <- asgn[
    asgn$status == "REJECT", c("individual_id", "reject_reason"), drop = FALSE
  ]
  .reason_long(rejected$individual_id, rejected$reject_reason)
}

.top_candidates_long <- function(x) {
  ids <- names(x$topk)
  rows <- lapply(ids, function(id) {
    tab <- x$topk[[id]]
    if (is.null(tab) || !nrow(tab)) {
      return(NULL)
    }
    cbind(individual_id = rep(id, nrow(tab)), tab, stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) {
    return(data.frame(
      individual_id = character(), rank = integer(), family_id = character(),
      score = numeric(), log_bf = numeric(), stringsAsFactors = FALSE
    ))
  }
  out <- as.data.frame(data.table::rbindlist(rows, fill = TRUE))
  out
}

.assignment_run_summary <- function(x) {
  asgn <- x$assignment
  data.frame(
    schema_version = x$schema_version,
    package_version = x$package_version,
    model = x$params$model,
    n_individuals = nrow(asgn),
    n_assigned = sum(asgn$status == "ASSIGNED"),
    n_rejected = sum(asgn$status == "REJECT"),
    n_scored_families = ncol(x$score_matrix),
    frequency_source = x$params$background_frequency_source,
    backend = x$params$backend_used,
    n_cores_requested = x$params$n_cores_requested,
    n_cores = x$params$n_cores,
    stringsAsFactors = FALSE
  )
}

.reconstruction_run_summary <- function(x) {
  data.frame(
    schema_version = x$schema_version,
    package_version = x$package_version,
    n_individuals = nrow(x$membership),
    n_fs_groups = nrow(x$fs_groups),
    n_hs_groups = nrow(x$hs_groups),
    frequency_source = x$params$population_af_source,
    reduction_backend = x$params$reduction_backend,
    n_cores_requested = x$params$n_cores_requested,
    n_cores = x$params$n_cores,
    stringsAsFactors = FALSE
  )
}

.discovery_run_summary <- function(x) {
  status <- as.character(x$discovery$discovery_status)
  clean <- x$discovery$clean_new_mating_candidate %in% TRUE
  data.frame(
    schema_version = x$schema_version,
    package_version = x$package_version,
    model = x$params$model,
    parent_role = .discovery_parent_role(x$params), # nolint: object_usage_linter. # Defined in parent_pair_discovery.R.
    n_individuals = nrow(x$discovery),
    n_candidate = sum(clean),
    n_flagged_candidate = sum(status == "CANDIDATE" & !clean),
    n_uncertain = sum(status == "UNCERTAIN"),
    n_examined = as.integer(x$params$n_examined),
    n_pool_sire = as.integer(x$params$n_pool_sire),
    n_pool_dam = as.integer(x$params$n_pool_dam),
    n_markers = as.integer(x$params$n_markers),
    frequency_source = x$params$background_metadata$frequency_source,
    backend = x$params$backend_used,
    n_cores_requested = as.integer(x$params$n_cores_requested),
    n_cores = as.integer(x$params$n_cores),
    stringsAsFactors = FALSE
  )
}
