# ============================================================================
# test-plot.R — Visualization contract tests
# ============================================================================

test_that("posterior-predictive result plots use log Bayes-factor semantics", {
  skip_if_not_installed("ggplot2")
  sim <- suppressMessages(simulate_sibship_data(
    n_families = 3,
    n_snps = 60,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 1,
    seed = 91
  ))
  result <- suppressMessages(assign_families(sim$genotype, sim$parents, sim$ref_sibs))
  individual_id <- result$assignment$individual_id[[1]]

  score_plot <- plot_score_distribution(result)
  density_plot <- plot_score_distribution(result, type = "density")
  topk_plot <- plot_topk(result, individual_id)
  rejection_plot <- plot_rejection_diagnostics(result)

  expect_s3_class(score_plot, "ggplot")
  expect_s3_class(density_plot, "ggplot")
  expect_s3_class(topk_plot, "ggplot")
  expect_s3_class(rejection_plot, "ggplot")
  expect_match(score_plot$labels$x, "log Bayes factor")
  expect_match(topk_plot$labels$x, "log Bayes factor")
  expect_match(rejection_plot$labels$x, "log Bayes factor")
  expect_equal(score_plot$data$log_bf, result$assignment$top1_log_bf)
  expect_equal(rejection_plot$data$log_bf, result$assignment$top1_log_bf)

  prior_result <- result
  prior_result$params$family_prior <- stats::setNames(rep(0.2, 3), colnames(result$score_matrix))
  prior_result$params$unknown_prior <- 0.4
  prior_plot <- plot_topk(prior_result, individual_id)
  expect_match(prior_plot$labels$x, "Decision log score")

  old_result <- result
  old_result$params$tau_known_bf <- NULL
  expect_error(
    plot_rejection_diagnostics(old_result),
    "current posterior-predictive result contract"
  )

  duplicate <- result
  duplicate$topk[[1L]]$family_id[[2L]] <-
    duplicate$topk[[1L]]$family_id[[1L]]
  expect_error(
    plot_topk(duplicate, individual_id),
    "must be unique"
  )

  missing_conflict <- result
  missing_conflict$topk[[1L]]$conflict <- NULL
  expect_error(
    plot_rejection_diagnostics(missing_conflict),
    "conflict"
  )
})
