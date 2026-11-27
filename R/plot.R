# ============================================================================
# plot.R — Visualization functions for sibswift
# ============================================================================
#
# Empty-score contract: when the score vectors consumed by plotting contain no
# finite value — either the score matrix is N×0, making `topk[[id]]` zero
# rows, or rejected individuals make `top1_log_bf` / `family_gap_log_score` all NA —
# each function's base branch goes through `.empty_score_plot()` to draw
# an empty plot labelled "No plottable data" and returns `invisible(NULL)`.
# Empty scores are normal output, not an error: no error, no warning, just a
# note on the message stream.
#
# The criterion is written inline in the three functions: the score vector
# uses `any(is.finite(x))`; the scatter requires **corresponding** finite
# values in both columns (`plot()`'s xlim/ylim each require finite values, so
# checking one column is not enough). When `ggplot2` is available this branch
# is not used — a ggplot object can be built and rendered on empty input, and
# its object contract is covered by existing tests, so it stays as is.

#' Plot score distribution
#'
#' Visualize the selected family's conditional known-family versus unknown log
#' Bayes factor (natural-log units) for assigned and not-assigned (REJECT)
#' individuals. The groups are assignment outcomes, not an error rate.
#'
#' @param result An \code{sibswift_result} object.
#' @param type One of \code{"histogram"} or \code{"density"}.
#'   Default: \code{"histogram"}.
#' @return A ggplot2 object (if ggplot2 is available), otherwise a base
#'   R plot is produced and NULL is returned invisibly.
#' @family visualization
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 31
#' )
#' test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
#' fit <- assign_families(
#'   sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
#'   error_rate = 0, backend = "R", n_cores = 1L
#' )
#' plot_score_distribution(fit)
#' @export
plot_score_distribution <- function(result, type = "histogram") {
  .validate_plot_result(result, assignment_fields = c("top1_log_bf", "status"))
  checkmate::assert_choice(type, c("histogram", "density"))
  asgn <- result$assignment
  plot_data <- data.frame(
    log_bf = asgn$top1_log_bf,
    status = asgn$status,
    stringsAsFactors = FALSE
  )

  if (.has_ggplot2()) {
    score_col <- "log_bf"
    status_col <- "status"
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(x = plot_data[[score_col]], fill = plot_data[[status_col]])
    ) +
      ggplot2::geom_histogram(
        bins = 30, alpha = 0.7,
        position = "identity"
      ) +
      ggplot2::labs(
        title = paste(.brand(), "Score Distribution"),
        x = "Known-family vs unknown log Bayes factor",
        y = "Count", fill = "Status"
      ) +
      ggplot2::theme_minimal()
    if (type == "density") {
      p <- ggplot2::ggplot(
        plot_data,
        ggplot2::aes(x = plot_data[[score_col]], fill = plot_data[[status_col]])
      ) +
        ggplot2::geom_density(alpha = 0.5) +
        ggplot2::labs(
          title = paste(.brand(), "Score Distribution"),
          x = "Known-family vs unknown log Bayes factor",
          y = "Density", fill = "Status"
        ) +
        ggplot2::theme_minimal()
    }
    return(p)
  }

  # Base R fallback
  assigned_scores <- plot_data$log_bf[plot_data$status == "ASSIGNED"]
  rejected_scores <- plot_data$log_bf[plot_data$status == "REJECT"]
  has_assigned <- any(is.finite(assigned_scores))
  has_rejected <- any(is.finite(rejected_scores))

  # When neither group has a finite value, range(..., na.rm = TRUE) returns
  # c(Inf, -Inf) and hist() stops in pretty(range(x)), so draw the empty plot
  # first.
  if (!has_assigned && !has_rejected) {
    return(.empty_score_plot(
      main = paste(.brand(), "Score Distribution"),
      xlab = "Known-family vs unknown log Bayes factor",
      ylab = "Count"
    ))
  }

  xlim <- range(c(assigned_scores, rejected_scores), na.rm = TRUE)
  if (has_assigned) {
    graphics::hist(assigned_scores,
      col = grDevices::rgb(0.2, 0.6, 0.2, 0.5),
      xlim = xlim, main = paste(.brand(), "Score Distribution"),
      xlab = "Known-family vs unknown log Bayes factor", ylab = "Count"
    )
    # Only the group with finite values joins the overlay (hist(numeric(0))
    # likewise stops on breaks).
    if (has_rejected) {
      graphics::hist(rejected_scores,
        col = grDevices::rgb(0.8, 0.2, 0.2, 0.5),
        add = TRUE
      )
    }
  } else {
    # Only the rejected group has scores: use it as the plot base.
    graphics::hist(rejected_scores,
      col = grDevices::rgb(0.8, 0.2, 0.2, 0.5),
      xlim = xlim, main = paste(.brand(), "Score Distribution"),
      xlab = "Known-family vs unknown log Bayes factor", ylab = "Count"
    )
  }
  graphics::legend("topright",
    legend = c("Assigned", "Not assigned (REJECT)"),
    fill = c(
      grDevices::rgb(0.2, 0.6, 0.2, 0.5),
      grDevices::rgb(0.8, 0.2, 0.2, 0.5)
    )
  )
  invisible(NULL)
}

#' Plot top-k candidates for an individual
#'
#' Show the top-k candidate families and their scores for a specific
#' test individual, useful for diagnosing ambiguous or not-assigned (REJECT)
#' cases.
#'
#' @param result An \code{sibswift_result} object.
#' @param individual_id Character; the ID of the individual to plot.
#' @return A ggplot2 object (if ggplot2 is available); otherwise a base R plot
#'   is drawn and `NULL` is returned invisibly.
#' @family visualization
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 32
#' )
#' test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
#' fit <- assign_families(
#'   sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
#'   error_rate = 0, backend = "R", n_cores = 1L
#' )
#' plot_topk(fit, test_ids[[1L]])
#' @export
plot_topk <- function(result, individual_id) {
  .validate_plot_result(result, result_fields = c("topk", "params"))
  checkmate::assert_string(individual_id)
  if (!individual_id %in% names(result$topk)) {
    cli::cli_abort(
      "Individual {.val {individual_id}} not found in results."
    )
  }

  topk <- result$topk[[individual_id]]
  missing_topk <- setdiff(c("family_id", "score", "conflict"), names(topk))
  if (length(missing_topk) > 0L) {
    cli::cli_abort(
      "This result lacks current top-k fields: {paste(missing_topk, collapse = ', ')}."
    )
  }
  if (anyDuplicated(as.character(topk$family_id))) {
    cli::cli_abort(
      "Top-k candidate families must be unique for plotting."
    )
  }
  topk$conflict_label <- sprintf("C=%.3f", topk$conflict)
  topk$family_id <- factor(topk$family_id,
    levels = rev(topk$family_id)
  )
  score_label <- if (is.null(result$params$family_prior)) {
    "Known-family vs unknown log Bayes factor"
  } else {
    "Decision log score (conditional BF + prior odds)"
  }

  if (.has_ggplot2()) {
    p <- ggplot2::ggplot(
      topk,
      ggplot2::aes(x = topk$score, y = topk$family_id)
    ) +
      ggplot2::geom_col(fill = "steelblue") +
      ggplot2::geom_text(
        ggplot2::aes(label = topk$conflict_label),
        hjust = -0.1,
        size = 3
      ) +
      ggplot2::labs(
        title = paste("Top-k Candidates:", individual_id),
        x = score_label, y = "Family"
      ) +
      ggplot2::theme_minimal()
    return(p)
  }

  # Base R fallback
  # With zero top-k rows (N×0 score matrix) or all-NA scores, barplot() stops
  # in range().
  if (!any(is.finite(topk$score))) {
    return(.empty_score_plot(
      main = paste("Top-k Candidates:", individual_id),
      xlab = score_label
    ))
  }
  graphics::barplot(rev(topk$score),
    names.arg = rev(topk$family_id),
    horiz = TRUE, col = "steelblue",
    main = paste("Top-k Candidates:", individual_id),
    xlab = score_label
  )
  invisible(NULL)
}

#' Plot non-assignment diagnostics
#'
#' Visualize the relationship between log Bayes factor, family gap, and
#' conflict rate, with non-assignment threshold lines. The conflict axis is a
#' Mendelian conflict proportion, not a genotyping error rate.
#'
#' @param result An \code{sibswift_result} object.
#' @return A ggplot2 object (if ggplot2 is available); otherwise a base R plot
#'   is drawn and `NULL` is returned invisibly.
#' @details The vertical axis uses the `family_gap_log_score` column of the assignment
#'   table, which is the top-1 minus top-2 score gap (a log Bayes-factor gap, or
#'   a decision-score gap when a family prior was supplied). It is a separation
#'   score, not a probability or a confidence level.
#' @family visualization
#' @examples
#' sim <- simulate_sibship_data(
#'   n_families = 2, n_snps = 80, n_offspring_per_family = 3,
#'   n_ref_sibs_per_family = 2, n_unknown = 1, seed = 33
#' )
#' test_ids <- grep("_OFF|^UNKNOWN", rownames(sim$genotype), value = TRUE)
#' fit <- assign_families(
#'   sim$genotype, sim$parents, sim$ref_sibs, test_ids = test_ids,
#'   error_rate = 0, backend = "R", n_cores = 1L
#' )
#' plot_rejection_diagnostics(fit)
#' @export
plot_rejection_diagnostics <- function(result) {
  .validate_plot_result(
    result,
    assignment_fields = c("individual_id", "top1_log_bf", "family_gap_log_score", "status"),
    result_fields = c("topk", "params"),
    param_fields = c("tau_known_bf", "tau_gap_bf")
  )
  missing_conflict <- vapply(result$topk, function(tab) {
    nrow(tab) > 0L && !"conflict" %in% names(tab)
  }, logical(1))
  if (any(missing_conflict)) {
    cli::cli_abort(
      "This result lacks the top-k `conflict` field required for plotting."
    )
  }
  asgn <- result$assignment
  params <- result$params

  # Get conflict for best family per individual
  best_conflict <- vapply(seq_len(nrow(asgn)), function(i) {
    tid <- asgn$individual_id[i]
    topk <- result$topk[[tid]]
    if (nrow(topk) == 0) NA_real_ else topk$conflict[[1]]
  }, numeric(1))

  finite_gap <- asgn$family_gap_log_score[is.finite(asgn$family_gap_log_score)]
  gap_cap <- if (length(finite_gap) > 0) {
    max(params$tau_gap_bf * 1.2, stats::quantile(finite_gap, 0.95, names = FALSE))
  } else {
    params$tau_gap_bf * 1.2
  }
  plot_data <- data.frame(
    individual_id = asgn$individual_id,
    log_bf = asgn$top1_log_bf,
    family_gap_log_score = pmin(asgn$family_gap_log_score, gap_cap),
    conflict = best_conflict,
    status = asgn$status,
    stringsAsFactors = FALSE
  )
  gap_label <- if (is.null(params$family_prior)) {
    "Top1 - top2 log Bayes-factor gap"
  } else {
    "Top1 - top2 decision-score gap"
  }

  if (.has_ggplot2()) {
    p <- ggplot2::ggplot(
      plot_data,
      ggplot2::aes(
        x = plot_data$log_bf,
        y = plot_data$family_gap_log_score,
        color = plot_data$status,
        size = plot_data$conflict
      )
    ) +
      ggplot2::geom_point(alpha = 0.7) +
      ggplot2::geom_vline(
        xintercept = params$tau_known_bf,
        linetype = "dashed", color = "red"
      ) +
      ggplot2::geom_hline(
        yintercept = params$tau_gap_bf,
        linetype = "dashed", color = "orange"
      ) +
      ggplot2::labs(
        title = paste(.brand(), "Rejection Diagnostics"),
        x = "Known-family vs unknown log Bayes factor",
        y = gap_label,
        color = "Status",
        size = "Conflict Rate"
      ) +
      ggplot2::theme_minimal()
    return(p)
  }

  # Base R fallback
  # When no point has both a finite log BF and a finite gap (zero assignment
  # rows, or rejected individuals with both columns all NA), plot() stops in
  # range().
  if (!any(is.finite(plot_data$log_bf) & is.finite(plot_data$family_gap_log_score))) {
    return(.empty_score_plot(
      main = paste(.brand(), "Rejection Diagnostics"),
      xlab = "Known-family vs unknown log Bayes factor",
      ylab = gap_label
    ))
  }
  cols <- ifelse(plot_data$status == "ASSIGNED", "blue", "red")
  graphics::plot(plot_data$log_bf, plot_data$family_gap_log_score,
    col = cols, pch = 19,
    cex = 1 + plot_data$conflict * 3,
    main = paste(.brand(), "Rejection Diagnostics"),
    xlab = "Known-family vs unknown log Bayes factor",
    ylab = gap_label
  )
  graphics::abline(v = params$tau_known_bf, lty = 2, col = "red")
  graphics::abline(h = params$tau_gap_bf, lty = 2, col = "orange")
  graphics::legend("topright",
    legend = c("Assigned", "Not assigned (REJECT)"),
    col = c("blue", "red"), pch = 19
  )
  invisible(NULL)
}

# Whether ggplot2 is installed. Extracted into a function so the base branch
# can be mocked in tests (same approach as `.pair_openmp`); runtime
# semantics are the same as an inline requireNamespace.
.has_ggplot2 <- function() {
  requireNamespace("ggplot2", quietly = TRUE)
}

# The single exit for empty scores: title and axis labels come from the
# caller, the plotting region is fixed at [0, 1], and the centre says there is
# no data to plot. Returns invisible(NULL), matching the existing return of the
# base branch.
.empty_score_plot <- function(main, xlab = "", ylab = "") {
  cli::cli_alert_info("No finite score to plot; drew an empty plot ({.val {main}}).")
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  graphics::title(main = main, xlab = xlab, ylab = ylab)
  graphics::text(0.5, 0.5, labels = "No plottable data", col = "grey30")
  graphics::box()
  invisible(NULL)
}

.validate_plot_result <- function(result, assignment_fields = character(),
                                       result_fields = character(), param_fields = character()) {
  checkmate::assert_class(result, "sibswift_result")
  missing_result <- setdiff(result_fields, names(result))
  missing_assignment <- if (is.data.frame(result$assignment)) {
    setdiff(assignment_fields, names(result$assignment))
  } else {
    assignment_fields
  }
  missing_params <- if (is.list(result$params)) {
    setdiff(param_fields, names(result$params))
  } else {
    param_fields
  }
  missing <- c(
    if (length(missing_result) > 0L) paste0("result$", missing_result),
    if (length(missing_assignment) > 0L) paste0("assignment$", missing_assignment),
    if (length(missing_params) > 0L) paste0("params$", missing_params)
  )
  if (length(missing) > 0L) {
    cli::cli_abort(c(
      "This plot requires fields from the current posterior-predictive result contract.",
      "x" = "Missing: {paste(missing, collapse = ', ')}."
    ))
  }
  invisible(result)
}
