# ============================================================================
# test-result-validation.R — result-contract regressions
#
# These cases pin the validator boundaries that previously let a malformed
# result reach export or plotting: assignment status against family labels,
# the reference-family schema, top-k/params/matrix structure, and posterior
# values that contradict an ASSIGNED verdict.
# ============================================================================

.rv_fit <- local({
  cached <- NULL
  function() {
    if (is.null(cached)) {
      sim <- simulate_sibship_data(
        n_families = 3, n_snps = 80, n_offspring_per_family = 5,
        n_ref_sibs_per_family = 3, n_unknown = 2, seed = 11
      )
      test_ids <- c(
        grep("_OFF", rownames(sim$genotype), value = TRUE),
        grep("^UNKNOWN", rownames(sim$genotype), value = TRUE)
      )
      cached <<- list(
        sim = sim,
        test_ids = test_ids,
        fit = suppressMessages(assign_families(
          sim$genotype, sim$parents, sim$ref_sibs,
          test_ids = test_ids, backend = "R", n_cores = 1L
        ))
      )
    }
    cached
  }
})

test_that("validator cross-checks assignment status and family labels", {
  fit <- .rv_fit()$fit
  assigned <- which(fit$assignment$status == "ASSIGNED")

  x <- fit
  x$assignment$status[[assigned[[1L]]]] <- "REJECT"
  x$assignment$reject_reason[[assigned[[1L]]]] <- "forced_reject;"
  expect_error(
    validate_result_object(x),
    "assignment\\$assigned_family"
  )

  x <- fit
  x$assignment$assigned_family[[assigned[[1L]]]] <- "GHOST_FAM"
  expect_error(
    validate_result_object(x),
    "assignment\\$assigned_family"
  )

  x <- fit
  x$assignment$assigned_family[[assigned[[1L]]]] <- "REJECT"
  expect_error(
    validate_result_object(x),
    "assignment\\$assigned_family"
  )

  x <- fit
  x$assignment$top1_family[[assigned[[1L]]]] <- "GHOST_FAM"
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_family"
  )
})

test_that("validator requires the complete reference-family schema", {
  fit <- .rv_fit()$fit

  x <- fit
  x$reference_family_table <- data.frame(family_id = "FAM001")
  expect_error(
    validate_result_object(x),
    "reference_family_table"
  )

  x <- fit
  x$reference_family_table <- data.frame()
  expect_error(
    validate_result_object(x),
    "reference_family_table"
  )

  x <- fit
  x$reference_family_table <- "garbage"
  expect_error(
    validate_result_object(x),
    "reference_family_table"
  )

  x <- fit
  x$reference_family_table$assignment_ready <-
    as.integer(x$reference_family_table$assignment_ready)
  expect_error(
    validate_result_object(x),
    "reference_family_table\\$assignment_ready"
  )
})

test_that("the unchecked reference policy keeps its own required schema", {
  genotype <- rbind(
    S1 = rep(0, 40),
    D1 = rep(0, 40),
    T1 = rep(1, 40)
  )
  colnames(genotype) <- paste0("M", seq_len(ncol(genotype)))
  storage.mode(genotype) <- "numeric"
  parents <- data.frame(family_id = "F1", sire_id = "S1", dam_id = "D1")
  fit <- suppressMessages(assign_families(
    genotype, parents, test_ids = "T1",
    population_af = rep(0.5, ncol(genotype)),
    reference_policy = "none"
  ))
  expect_false("bundle_status" %in% names(fit$reference_family_table))
  expect_identical(validate_result_object(fit), fit)

  x <- fit
  x$reference_family_table$joint_status <- NULL
  expect_error(
    validate_result_object(x),
    "reference_family_table"
  )
})

test_that("export refuses an invalid reference table before writing", {
  fit <- .rv_fit()$fit
  x <- fit
  x$reference_family_table <- data.frame(family_id = "FAM001")
  directory <- withr::local_tempdir()

  expect_error(
    write_result_tables(x, directory),
    "reference_family_table"
  )
  expect_false(file.exists(file.path(directory, "reference_families.csv")))
  expect_false(file.exists(file.path(directory, "assignments.csv")))
})

test_that("validator checks assignment, matrix, top-k and params structure", {
  fit <- .rv_fit()$fit

  x <- fit
  x$assignment$top2_score <- as.character(x$assignment$top2_score)
  expect_error(validate_result_object(x), "assignment\\$top2_score")

  x <- fit
  x$score_matrix[] <- as.character(x$score_matrix)
  expect_error(validate_result_object(x), "score_matrix")

  x <- fit
  x$topk[[1L]]$family_id[[2L]] <- x$topk[[1L]]$family_id[[1L]]
  expect_error(validate_result_object(x), "topk\\$.*family_id")

  x <- fit
  x$topk[[1L]]$conflict <- NULL
  expect_error(validate_result_object(x), "conflict")

  x <- fit
  x$topk[[1L]]$rank[[2L]] <- x$topk[[1L]]$rank[[1L]]
  expect_error(validate_result_object(x), "topk\\$.*rank")

  x <- fit
  x$params <- "garbage"
  expect_error(validate_result_object(x), "params")
  directory <- withr::local_tempdir()
  expect_error(write_result_tables(x, directory), "params")
  expect_false(file.exists(file.path(directory, "assignments.csv")))

  x <- fit
  x$params$model <- NULL
  expect_error(validate_result_object(x), "model")
})

test_that("prior log odds stay finite for a subnormal unknown prior", {
  prepare <- getFromNamespace(".prepare_priors", test_pkg_name())
  prior <- prepare(
    c("F1", "F2"), c(F1 = 0.5, F2 = 0.5), unknown_prior = 5e-324
  )
  expect_true(all(is.finite(prior$family_log_odds)))
  expect_true(all(prior$family_log_odds > 0))
})

test_that("duplicate prior names are refused at the source", {
  prepare <- getFromNamespace(".prepare_priors", test_pkg_name())
  expect_error(
    prepare(c("F1", "F2"), c(F1 = 0.5, F1 = 0.5), unknown_prior = 0),
    "names must be unique"
  )
})

test_that("an extreme prior does not return ASSIGNED with zero posterior", {
  fixture <- .rv_fit()
  family_ids <- colnames(fixture$fit$score_matrix)
  prior <- stats::setNames(
    rep(1 / length(family_ids), length(family_ids)), family_ids
  )
  extreme <- suppressMessages(assign_families(
    fixture$sim$genotype, fixture$sim$parents, fixture$sim$ref_sibs,
    test_ids = fixture$test_ids, backend = "R", n_cores = 1L,
    family_prior = prior, unknown_prior = 5e-324
  ))
  assigned <- extreme$assignment$status == "ASSIGNED"
  expect_true(any(assigned))
  expect_true(all(is.finite(extreme$assignment$top1_posterior[assigned])))
  expect_true(all(extreme$assignment$top1_posterior[assigned] > 0))
  expect_true(all(is.finite(
    extreme$assignment$top1_family_log_prior_odds[assigned]
  )))
  expect_identical(validate_result_object(extreme), extreme)
})

test_that("validator rejects contradictory posterior values", {
  fit <- .rv_fit()$fit
  assigned <- which(fit$assignment$status == "ASSIGNED")[[1L]]

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- 0
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_posterior"
  )

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- Inf
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_posterior"
  )

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- NaN
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_posterior"
  )

  x <- fit
  x$assignment$top1_family_log_prior_odds[[assigned]] <- Inf
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_family_log_prior_odds"
  )
})

test_that("posterior boundary allows one ULP above one but not more", {
  fit <- .rv_fit()$fit
  assigned <- which(fit$assignment$status == "ASSIGNED")[[1L]]
  upper <- 1 + .Machine$double.eps

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- upper
  expect_identical(validate_result_object(x), x)

  x <- fit
  x$assignment$unknown_posterior[[assigned]] <- upper
  expect_identical(validate_result_object(x), x)

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- 1 + 2 * .Machine$double.eps
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_posterior"
  )

  x <- fit
  x$assignment$top1_posterior[[assigned]] <- -.Machine$double.eps
  expect_error(
    validate_result_object(x),
    "assignment\\$top1_posterior"
  )
})
