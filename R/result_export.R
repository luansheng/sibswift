#' Write sibswift results to CSV
#'
#' Write the public tables of an assignment result or an offspring-only
#' reconstruction result to a directory of CSV files. The result is validated
#' before any file is written.
#'
#' @param x A `sibswift_result` or `sibswift_fs_reconstruction` object.
#' @param directory A new or existing directory. The directory is created when
#'   it does not exist; its parent must exist.
#' @param overwrite Logical. If `FALSE` (default), any existing target file
#'   stops the write before a file is changed.
#' @return A named character vector of written file paths, invisibly. Names are
#'   the CSV file names.
#' @details Assignment results write `assignments.csv`, `top_candidates.csv`,
#'   `reference_families.csv`, `rejection_reasons.csv` and `run_summary.csv`.
#'   Reconstruction results write `membership.csv`, `full_sib_groups.csv`,
#'   `shared_parent_groups.csv`, `pairs.csv` (when pairs are present) and
#'   `run_summary.csv`. A no-pairs reconstruction never writes `pairs.csv`; a
#'   stale `pairs.csv` in the target directory is treated as an existing target
#'   when `overwrite = FALSE` and removed when `overwrite = TRUE`. Empty tables
#'   are written with their header so a script can read every expected file.
#'   Matrices and nested diagnostics stay in the R object; they are not expanded
#'   into wide CSV tables.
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
#' out <- tempfile("sibswift-")
#' files <- write_sibswift_results(fit, out)
#' names(files)
#' unlink(out, recursive = TRUE)
#' @export
write_sibswift_results <- function(x, directory, overwrite = FALSE) {
  validate_sibswift_result(x)
  checkmate::assert_string(directory)
  checkmate::assert_flag(overwrite)
  if (file.exists(directory) && !dir.exists(directory)) {
    cli::cli_abort("`directory` exists and is not a directory.")
  }
  if (!dir.exists(directory)) {
    created <- dir.create(directory, recursive = FALSE, showWarnings = FALSE)
    if (!created) {
      cli::cli_abort("Could not create `directory`; its parent must exist.")
    }
  }
  is_reconstruction <- inherits(x, "sibswift_fs_reconstruction")
  pair_path <- if (is_reconstruction) file.path(directory, "pairs.csv") else NULL
  tables <- if (inherits(x, "sibswift_result")) {
    .assignment_export_tables(x)
  } else {
    .reconstruction_export_tables(x)
  }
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
  for (i in seq_along(tables)) {
    .assert_flat_table(tables[[i]], names(tables)[[i]])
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

.assignment_export_tables <- function(x) {
  asgn <- x$assignment
  reject <- .rejection_reason_long(asgn)
  top <- .top_candidates_long(x)
  ref <- x$reference_family_table
  if (!is.data.frame(ref)) {
    ref <- data.frame(
      family_id = character(), status = character(),
      assignment_ready = logical(), stringsAsFactors = FALSE
    )
  }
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
    shared_parent_groups = x$hs_groups
  )
  if (!is.null(x$pairs)) {
    tables$pairs <- x$pairs
  }
  tables$run_summary <- .reconstruction_run_summary(x)
  tables
}

.rejection_reason_long <- function(asgn) {
  rejected <- asgn[asgn$status == "REJECT", c("individual_id", "reject_reason"), drop = FALSE]
  if (!nrow(rejected)) {
    return(data.frame(individual_id = character(), reason = character(), stringsAsFactors = FALSE))
  }
  rows <- lapply(seq_len(nrow(rejected)), function(i) {
    reasons <- trimws(strsplit(as.character(rejected$reject_reason[[i]]), ";", fixed = TRUE)[[1L]])
    reasons <- reasons[nzchar(reasons)]
    if (!length(reasons)) {
      return(NULL)
    }
    data.frame(
      individual_id = rep(rejected$individual_id[[i]], length(reasons)),
      reason = reasons, stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(data.frame(individual_id = character(), reason = character(), stringsAsFactors = FALSE))
  }
  rownames(out) <- NULL
  out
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
