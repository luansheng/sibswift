test_that("compiled predictive scores match R across mixed evidence modes", {
  sim <- simulate_sibswift_data(
    n_families = 3,
    n_snps = 47,
    n_offspring_per_family = 3,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 311
  )

  genotype <- sim$genotype
  parents <- sim$parents[1:2, , drop = FALSE]
  parents$dam_id[[2]] <- NA_character_
  ref_sibs <- sim$ref_sibs
  ref_sibs$weight <- rep(c(0.5, 1.5), length.out = nrow(ref_sibs))
  test_ids <- grep("_OFF", rownames(genotype), value = TRUE)

  genotype[test_ids[[1]], c(2, 11)] <- NA_integer_
  genotype[parents$sire_id[[1]], 7] <- NA_integer_
  genotype[ref_sibs$individual_id[[2]], 13] <- NA_integer_

  error_rate <- stats::setNames(
    seq(0.0001, 0.02, length.out = ncol(genotype)),
    colnames(genotype)
  )
  population_af <- stats::setNames(
    seq(0.12, 0.88, length.out = ncol(genotype)),
    colnames(genotype)
  )
  error_rate <- error_rate[rev(names(error_rate))]
  population_af <- population_af[rev(names(population_af))]
  predictive_r <- getFromNamespace(".predictive_scores_r", test_pkg_name())
  predictive_compiled <- getFromNamespace(".predictive_scores_cpp", test_pkg_name())

  expected <- predictive_r(
    genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_contamination = 0.03
  )
  observed <- predictive_compiled(
    genotype,
    parents = parents,
    ref_sibs = ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af,
    ref_sib_contamination = 0.03
  )

  expect_equal(observed$log_bf_matrix, expected$log_bf_matrix, tolerance = 1e-10)
  expect_equal(
    observed$predictive_loglik_matrix,
    expected$predictive_loglik_matrix,
    tolerance = 1e-10
  )
  expect_equal(observed$background_loglik, expected$background_loglik, tolerance = 1e-10)
  expect_identical(observed$effective_marker_count, expected$effective_marker_count)
  expect_identical(observed$informative_marker, expected$informative_marker)
  expect_identical(observed$mode_table, expected$mode_table)
  expect_identical(observed$parent_support, expected$parent_support)
  expect_identical(observed$ref_sib_support, expected$ref_sib_support)
  expect_equal(observed$record_log_bf, expected$record_log_bf, tolerance = 1e-10)
  expect_identical(names(observed), names(expected))
  expect_identical(
    unname(observed$mode_table$mode),
    c("trio_ref_sib", "duo_ref_sib", "ref_sib_only")
  )
})

test_that("compiled predictive scoring returns the R-equivalent joint model", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 3,
    n_snps = 31,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 2,
    n_unknown = 0,
    missing_rate = 0.01,
    seed = 702
  ))
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  predictive <- getFromNamespace(".family_predictive_scores", test_pkg_name())
  expected <- predictive(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    test_ids,
    backend = "R",
    return_model = TRUE
  )
  observed <- predictive(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    test_ids,
    backend = "cpp",
    return_model = TRUE
  )

  expect_equal(observed$joint_model, expected$joint_model, tolerance = 1e-10)
  expect_identical(
    dimnames(observed$joint_model$family_log_state),
    dimnames(expected$joint_model$family_log_state)
  )
})

test_that("compiled predictive scores preserve all-missing test semantics", {
  sim <- simulate_sibswift_data(
    n_families = 2,
    n_snps = 19,
    n_offspring_per_family = 2,
    n_ref_sibs_per_family = 1,
    n_unknown = 0,
    missing_rate = 0,
    error_rate = 0,
    seed = 312
  )

  genotype <- sim$genotype
  test_ids <- grep("_OFF", rownames(genotype), value = TRUE)[1:2]
  genotype[test_ids[[1]], ] <- NA_integer_
  error_rate <- seq(0.001, 0.01, length.out = ncol(genotype))
  population_af <- rep(0.35, ncol(genotype))
  predictive_r <- getFromNamespace(".predictive_scores_r", test_pkg_name())
  predictive_compiled <- getFromNamespace(".predictive_scores_cpp", test_pkg_name())

  expected <- predictive_r(
    genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af
  )
  observed <- predictive_compiled(
    genotype,
    parents = sim$parents,
    ref_sibs = sim$ref_sibs,
    test_ids = test_ids,
    error_rate = error_rate,
    population_af = population_af
  )

  expect_equal(observed$log_bf_matrix, expected$log_bf_matrix, tolerance = 1e-10)
  expect_equal(
    observed$predictive_loglik_matrix,
    expected$predictive_loglik_matrix,
    tolerance = 1e-10
  )
  expect_equal(observed$background_loglik, expected$background_loglik, tolerance = 1e-10)
  expect_identical(observed$effective_marker_count, expected$effective_marker_count)
  expect_identical(observed$informative_marker, expected$informative_marker)
  expect_true(all(is.na(observed$log_bf_matrix[test_ids[[1]], ])))
  expect_true(all(is.na(observed$predictive_loglik_matrix[test_ids[[1]], ])))
  expect_true(is.na(observed$background_loglik[[test_ids[[1]]]]))
  expect_identical(unname(observed$effective_marker_count[test_ids[[1]], ]), c(0L, 0L))
})

test_that("compiled predictive scores drop families without family-specific evidence", {
  genotype <- matrix(
    c(0, 2, 0),
    ncol = 1,
    dimnames = list(c("A_zero", "A_live", "T1"), "M1")
  )
  ref_sibs <- data.frame(
    individual_id = c("A_zero", "A_live"),
    family_id = c("F_zero", "F_live"),
    weight = c(0, 1)
  )
  predictive_r <- getFromNamespace(".predictive_scores_r", test_pkg_name())
  predictive_compiled <- getFromNamespace(".predictive_scores_cpp", test_pkg_name())

  expected <- predictive_r(
    genotype,
    ref_sibs = ref_sibs,
    test_ids = "T1",
    error_rate = 0.01,
    population_af = 0.5
  )
  observed <- predictive_compiled(
    genotype,
    ref_sibs = ref_sibs,
    test_ids = "T1",
    error_rate = 0.01,
    population_af = 0.5
  )

  expect_identical(colnames(observed$log_bf_matrix), "F_live")
  expect_equal(observed$log_bf_matrix, expected$log_bf_matrix, tolerance = 1e-10)
  expect_identical(observed$informative_marker, expected$informative_marker)
  expect_identical(observed$mode_table, expected$mode_table)
})

test_that("compiled and R assignment backends produce identical decisions", {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 4,
    n_snps = 180,
    n_offspring_per_family = 4,
    n_ref_sibs_per_family = 2,
    n_unknown = 4,
    missing_rate = 0.02,
    error_rate = 0.003,
    seed = 313
  ))
  test_ids <- setdiff(names(sim$true_labels), sim$ref_sibs$individual_id)

  result_r <- suppressMessages(sibswift_assign(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    test_ids = test_ids,
    error_rate = 0.003,
    backend = "R"
  ))
  result_cpp <- suppressMessages(sibswift_assign(
    sim$genotype,
    sim$parents,
    sim$ref_sibs,
    test_ids = test_ids,
    error_rate = 0.003,
    backend = "cpp"
  ))

  expect_equal(result_cpp$score_matrix, result_r$score_matrix, tolerance = 1e-10)
  expect_identical(result_cpp$effective_marker_count, result_r$effective_marker_count)
  decision_fields <- c(
    "individual_id", "assigned_family", "status", "reject_reason", "best_mode",
    "top1_family", "top2_family", "effective_marker_count"
  )
  expect_identical(
    result_cpp$assignment[decision_fields],
    result_r$assignment[decision_fields]
  )
  expect_identical(
    lapply(result_cpp$topk, function(x) x$family_id),
    lapply(result_r$topk, function(x) x$family_id)
  )
})

.predictive_repeat_error <- function(call, expected, times = 20L) {
  messages <- vapply(seq_len(times), function(index) {
    tryCatch({
      call()
      "native call unexpectedly succeeded"
    }, error = function(e) conditionMessage(e))
  }, character(1))
  testthat::expect_identical(unname(messages), rep(expected, times))
}

test_that("predictive encoding errors preserve messages and later success", {
  n_family <- 4L
  n_marker <- 8L
  test <- matrix(0, nrow = 2L, ncol = n_marker)
  sire <- matrix(0, nrow = n_family, ncol = n_marker)
  dam <- sire
  ref_sib <- matrix(numeric(), nrow = 0L, ncol = n_marker)
  native_call <- function(test_geno) {
    .Call(
      "family_predictive_scores_cpp",
      test_geno, sire, dam, ref_sib, integer(), numeric(),
      rep(0.01, n_marker), rep(0.5, n_marker), 0, FALSE, FALSE,
      PACKAGE = test_pkg_name()
    )
  }
  bad_test <- test
  bad_test[1L, 1L] <- 1.5
  .predictive_repeat_error(
    function() native_call(bad_test),
    "Test genotypes must use dosage encoding 0/1/2/NA."
  )
  expect_no_error(native_call(test))
})
