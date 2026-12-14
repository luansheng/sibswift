# ============================================================================
# assign_methods.R — S3 print and summary methods for assignment results
# ============================================================================
#
# Formatting and display only. Assignment decisions, result fields and printed
# text are owned by the established result contract.

#' Print method for sibswift_result
#'
#' @param x An \code{sibswift_result} object.
#' @param ... Additional arguments (ignored).
#' @return `x`, invisibly.
#' @family assignment
#' @export
print.sibswift_result <- function(x, ...) {
  asgn <- x$assignment
  n_total <- nrow(asgn)
  n_assigned <- sum(asgn$status == "ASSIGNED")
  n_rejected <- sum(asgn$status == "REJECT")
  pct_assigned <- if (n_total > 0L) round(100 * n_assigned / n_total, 1) else 0
  pct_rejected <- if (n_total > 0L) round(100 * n_rejected / n_total, 1) else 0

  cli::cli_h1(paste(.brand(), "Assignment Result"))
  cli::cli_text(sprintf("Total individuals: %d", n_total))
  cli::cli_text(sprintf("Assigned: %d (%.1f%%)", n_assigned, pct_assigned))
  cli::cli_text(sprintf("Not assigned (REJECT): %d (%.1f%%)", n_rejected, pct_rejected))
  cli::cli_text(sprintf(
    "Scored family columns: %d (candidate columns, not registered-family count)",
    ncol(x$score_matrix)
  ))
  cli::cli_text(paste0(
    "Not assigned includes UNKNOWN controls and records whose evidence did ",
    "not meet the assignment criteria; it is not an error rate or proof of ",
    "unrelatedness."
  ))
  cli::cli_text(
    sprintf(
      "Model: %s (%s); background=%s; top_k=%s; min_log_BF=%.3f; min_gap=%.3f",
      x$params$model,
      x$params$backend_used,
      x$params$background_frequency_source,
      x$params$top_k,
      x$params$tau_known_bf,
      x$params$tau_gap_bf
    )
  )
  invisible(x)
}

#' Summary method for sibswift_result
#'
#' @param object An \code{sibswift_result} object.
#' @param ... Additional arguments (ignored).
#' @return A `sibswift_assignment_summary` object. The method itself does not
#'   write to the console; use [print.sibswift_assignment_summary()] for
#'   display.
#' @details `n_rejected` counts test individuals with status `REJECT`. It
#'   includes UNKNOWN controls and individuals whose evidence did not meet the
#'   assignment criteria; it is not an error rate, an exclusion count or proof
#'   of unrelatedness. `n_scored_families` counts candidate family columns in
#'   `score_matrix`, including registered families, `VIRTUAL:` candidate crosses
#'   and `LATENT:` nodes; it is not a registered-family count. The print method
#'   shows compact `n`, missing/non-finite, quantile and range lines for the
#'   numeric evidence fields instead of printing raw summary lists.
#' @section Reference checks:
#' `reference_audit` is `NULL` without a reference check. Otherwise it reports
#' the reference-sibling convergence flag (`converged`), the number of checked
#' families (`n_checked`), the count with status `PASS` (`n_passed`), the count
#' with `assignment_ready` at the check (`n_ready`) and the count present in
#' the score matrix (`n_scored`). Only IDs in the original check are counted.
#' `n_passed_unscored` and `n_scored_without_ready` describe discrepancies.
#' The `families` table retains the original check status, readiness and
#' exclusion fields and adds `scored`. A provisional family can enter scoring
#' before formal confirmation. If the check did not converge, inspect the
#' reference records before interpreting a batch with no scored families.
#' The summary never changes eligibility, scores or assignments.
#' @examples
#' sim <- simulate_sibship_data(n_families = 3, n_snps = 100, seed = 1)
#' fit <- assign_families(sim$genotype, sim$parents, sim$ref_sibs)
#' summary(fit)$reference_audit$n_ready
#' @family assignment
#' @export
summary.sibswift_result <- function(object, ...) {
  asgn <- object$assignment
  scored_family_ids <- colnames(object$score_matrix)
  if (is.null(scored_family_ids)) {
    scored_family_ids <- character()
  }
  status <- as.character(asgn$status)
  assigned <- asgn[status == "ASSIGNED", , drop = FALSE]
  rejected <- asgn[status == "REJECT", , drop = FALSE]
  assigned_family <- as.character(assigned$assigned_family)
  assigned_family <- assigned_family[!is.na(assigned_family)]
  family_ids <- union(scored_family_ids, unique(assigned_family))
  family_counts <- data.frame(
    family_id = family_ids,
    n_assigned = as.integer(table(factor(assigned_family, levels = family_ids))),
    stringsAsFactors = FALSE
  )
  reasons <- unlist(strsplit(as.character(rejected$reject_reason), ";", fixed = TRUE))
  reasons <- trimws(reasons)
  reasons <- reasons[nzchar(reasons)]
  rejection_counts <- if (length(reasons)) {
    counts <- table(reasons)
    data.frame(
      reason = names(counts),
      n_individuals = as.integer(counts),
      stringsAsFactors = FALSE
    )
  } else {
    data.frame(reason = character(), n_individuals = integer(), stringsAsFactors = FALSE)
  }
  rownames(rejection_counts) <- NULL
  structure(list(
    schema_version = object$schema_version,
    package_version = object$package_version,
    n_individuals = nrow(asgn),
    n_assigned = nrow(assigned),
    n_rejected = nrow(rejected),
    n_scored_families = length(scored_family_ids),
    status_counts = table(factor(status, levels = c("ASSIGNED", "REJECT"))),
    family_counts = family_counts,
    rejection_counts = rejection_counts,
    rejection_counts_note = paste0(
      "One individual can contribute more than one reason; counts are not ",
      "mutually exclusive. REJECT is non-assignment, not an error rate or ",
      "proof of unrelatedness."
    ),
    top1_log_bf = .assignment_summary_numeric(asgn$top1_log_bf),
    top1_score = .assignment_summary_numeric(asgn$top1_score),
    family_gap_log_score = .assignment_summary_numeric(asgn$family_gap_log_score),
    frequency_source = object$params$background_frequency_source,
    backend = object$params$backend_used,
    n_cores_requested = object$params$n_cores_requested,
    n_cores = object$params$n_cores,
    reference_audit = .assignment_reference_audit(object$reference_check, scored_family_ids)
  ), class = "sibswift_assignment_summary")
}

.assignment_reference_audit <- function(check, scored_ids) {
  if (is.null(check)) {
    return(NULL)
  }
  extra <- intersect(c("exclusion_reason", "exclusion_basis"), names(check$families))
  fields <- c("family_id", "status", "assignment_ready", extra)
  families <- check$families[, fields, drop = FALSE]
  families$scored <- families$family_id %in% scored_ids
  passed <- families$status == "PASS"
  list(
    converged = check$convergence$converged,
    n_checked = nrow(families),
    n_passed = sum(passed),
    n_ready = sum(families$assignment_ready),
    n_scored = sum(families$scored),
    n_passed_unscored = sum(passed & !families$scored),
    n_scored_without_ready = sum(families$scored & !families$assignment_ready),
    families = families
  )
}

.assignment_summary_numeric <- function(x) {
  finite <- is.finite(x)
  values <- x[finite]
  if (!length(values)) {
    return(list(
      n_finite = 0L, n_missing = length(x), min = NA_real_, q1 = NA_real_,
      median = NA_real_, mean = NA_real_, q3 = NA_real_, max = NA_real_
    ))
  }
  qs <- stats::quantile(values, probs = c(0.25, 0.5, 0.75), names = FALSE, type = 7)
  list(
    n_finite = length(values), n_missing = length(x) - length(values),
    min = min(values), q1 = qs[[1L]], median = qs[[2L]], mean = mean(values),
    q3 = qs[[3L]], max = max(values)
  )
}

.format_summary_numeric <- function(x) {
  if (!x$n_finite) {
    return(paste0(
      "n = 0; missing/non-finite = ", x$n_missing,
      "; no finite value"
    ))
  }
  format_value <- function(value) {
    formatC(value, digits = 4L, format = "g")
  }
  paste0(
    "n = ", x$n_finite,
    "; missing/non-finite = ", x$n_missing,
    "; min = ", format_value(x$min),
    "; q1 = ", format_value(x$q1),
    "; median = ", format_value(x$median),
    "; mean = ", format_value(x$mean),
    "; q3 = ", format_value(x$q3),
    "; max = ", format_value(x$max)
  )
}

#' @rdname summary.sibswift_result
#' @param x A `sibswift_assignment_summary` object.
#' @param ... Additional arguments (ignored).
#' @export
print.sibswift_assignment_summary <- function(x, ...) {
  cli::cli_h1(paste(.brand(), "Assignment Summary"))
  cli::cli_text(
    paste0(
      "Individuals: {x$n_individuals}; assigned: {x$n_assigned}; ",
      "not assigned (REJECT): {x$n_rejected}; ",
      "scored family columns: {x$n_scored_families}."
    )
  )
  cli::cli_text(paste0(
    "Not assigned includes UNKNOWN controls and records whose evidence did ",
    "not meet the assignment criteria; it is not an error rate or proof of ",
    "unrelatedness. Scored family columns include registered families, ",
    "VIRTUAL: candidate crosses and LATENT: nodes, not only registered families."
  ))
  audit <- x$reference_audit
  if (!is.null(audit)) {
    cli::cli_h2("Registered families")
    cli::cli_text(paste0(
      "Checked {audit$n_checked}, PASS {audit$n_passed}, ready at check ",
      "{audit$n_ready}, scored {audit$n_scored}."
    ))
    if (identical(audit$converged, FALSE)) {
      cli::cli_text("Reference-sibling checking did not converge.")
    }
    if (audit$n_passed_unscored > 0L || audit$n_scored_without_ready > 0L) {
      cli::cli_text(paste0(
        "Passed without scoring {audit$n_passed_unscored}, ",
        "scored without initial readiness {audit$n_scored_without_ready}."
      ))
    }
  }
  cli::cli_h2("Status counts")
  print(x$status_counts)
  cli::cli_h2("Assignments per family label")
  print(x$family_counts)
  cli::cli_h2("Reasons for non-assignment (not mutually exclusive)")
  print(x$rejection_counts)
  cli::cli_h2("Known-family vs unknown log Bayes factor")
  cli::cli_text(.format_summary_numeric(x$top1_log_bf))
  cli::cli_h2("Decision score")
  cli::cli_text(.format_summary_numeric(x$top1_score))
  cli::cli_h2("Family gap log score (not a probability)")
  cli::cli_text(.format_summary_numeric(x$family_gap_log_score))
  cli::cli_text(
    paste0(
      "Frequency source: {x$frequency_source}; backend: {x$backend}; ",
      "n_cores: {x$n_cores} (requested {x$n_cores_requested})."
    )
  )
  invisible(x)
}
