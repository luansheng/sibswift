# H3 native dispatch on the ordinary build path (no reference-check cache).
# The reference-check cached path keeps its own cold/hot/partial matrix in
# test-h3-model.R; these tests exercise the inputs the other build callers pass:
# no cache, the public predictive entry, the registered-cross scoring entry,
# optional model fields, and both `matprod` settings.

h3_normal_fixture <- function(seed = 20261125L, n_families = 3L,
                              n_snps = 40L) {
  simulate_sibship_data(
    n_families = n_families,
    n_snps = n_snps,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 2L,
    n_unknown = 1L,
    seed = seed
  )
}

h3_normal_scores <- function(sim, backend) {
  score <- getFromNamespace(".family_predictive_scores", test_pkg_name()) # nolint: object_usage_linter. # helper fn
  test_ids <- grep("_OFF", rownames(sim$genotype), value = TRUE)
  withr::with_options(list(sibswift.h3_family_model = backend,
                           sibswift.score_backend = "R"), {
    score(
      genotype = sim$genotype,
      parents = sim$parents,
      ref_sibs = sim$ref_sibs,
      test_ids = test_ids,
      error_rate = 0.001,
      backend = "R",
      return_model = TRUE,
      request_conflict_probability = TRUE
    )
  })
}

test_that("the ordinary public predictive build matches R for both stages", {
  h3_test_kernel()
  h3_test_require()
  sim <- h3_normal_fixture()
  reference <- h3_normal_scores(sim, "r")
  for (backend in c("auto", "full")) {
    .h3_reset()
    kernel <- h3_normal_scores(sim, backend)
    expect_h3_model_same(reference$joint_model, kernel$joint_model)
    expect_identical(reference$log_bf_matrix, kernel$log_bf_matrix)
    expect_identical(
      reference$predictive_loglik_matrix,
      kernel$predictive_loglik_matrix
    )
    status <- .h3_status()
    expect_identical(status[[if (backend == "full") "full" else "assembly"]], 1L)
    expect_identical(status$fallback, 0L)
    expect_identical(status$r, 0L)
  }
})

test_that("the ordinary registered-cross build matches R and uses the kernel", {
  h3_test_kernel()
  h3_test_require()
  sim <- h3_normal_fixture(seed = 11L, n_snps = 30L)
  genotype <- sim$genotype
  parents <- getFromNamespace(".normalize_parents", test_pkg_name())( # nolint: object_usage_linter. # helper fn
    sim$parents, genotype
  )
  test_ids <- grep("_OFF", rownames(genotype), value = TRUE)[[1L]]
  population_af <- stats::setNames(rep(0.5, ncol(genotype)), colnames(genotype))
  error_rate <- rep(0.001, ncol(genotype))
  cross <- getFromNamespace(".cross_scores_r", test_pkg_name()) # nolint: object_usage_linter. # helper fn

  reference <- withr::with_options(
    list(sibswift.h3_family_model = "r"),
    cross(genotype, parents, test_ids, error_rate, population_af)
  )
  .h3_reset()
  automatic <- withr::with_options(
    list(sibswift.h3_family_model = "auto"),
    cross(genotype, parents, test_ids, error_rate, population_af)
  )
  expect_identical(reference, automatic)
  expect_identical(.h3_status()$assembly, 1L)
  expect_identical(.h3_status()$fallback, 0L)
  expect_identical(.h3_status()$r, 0L)
})

test_that("optional model fields and matprod do not change the ordinary build", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  for (return_log_state in c(FALSE, TRUE)) {
    for (conflict in c(FALSE, TRUE)) {
      reference <- h3_test_build(
        fixture, "r", cache = NULL,
        return_log_state = return_log_state,
        return_conflict_probability = conflict
      )
      kernel <- h3_test_build(
        fixture, "auto", cache = NULL,
        return_log_state = return_log_state,
        return_conflict_probability = conflict
      )
      expect_h3_model_same(reference$model, kernel$model)
    }
  }
  for (value in c("default", "internal")) {
    withr::with_options(list(matprod = value), {
      reference <- h3_test_build(fixture, "r", cache = NULL)
      kernel <- h3_test_build(fixture, "assembly", cache = NULL)
      expect_h3_model_same(reference$model, kernel$model)
    })
  }
})

test_that("assignment and top-k are unchanged with H3 auto", {
  h3_test_kernel()
  h3_test_require()
  sim <- h3_normal_fixture(seed = 7L, n_snps = 30L)
  decision_cols <- c("individual_id", "assigned_family", "status", "reject_reason")
  withr::local_options(list(
    sibswift.candidate_kernel = "R",
    sibswift.score_backend = "R"
  ))
  run <- function(h3_backend) {
    withr::with_options(list(sibswift.h3_family_model = h3_backend), {
      suppressWarnings(suppressMessages(assign_families(
        sim$genotype, sim$parents, sim$ref_sibs,
        backend = "R", n_cores = 1L
      )))
    })
  }
  reference <- run("r")
  .h3_reset()
  automatic <- run("auto")
  expect_identical(
    reference$assignment[, decision_cols],
    automatic$assignment[, decision_cols]
  )
  expect_identical(reference$topk, automatic$topk)
  expect_identical(reference$score_matrix, automatic$score_matrix)
  expect_true(automatic$params$native_status$h3$assembly +
              automatic$params$native_status$h3$full > 0L)
  expect_identical(automatic$params$native_status$h3$r, 0L)
})

test_that("the ordinary build raises the same zero-probability error as R", {
  h3_test_kernel()
  h3_test_require()
  fixture <- h3_test_fixture(2L, 3L, "two_parent", n_ref_sib = 2L)
  fixture$error_rate[] <- 0
  fixture$ref_sib_contamination <- 0
  run <- function(backend) {
    tryCatch(
      h3_test_build(fixture, backend, cache = NULL),
      error = function(e) e
    )
  }
  reference <- run("r")
  expect_true(inherits(reference, "error"))
  for (backend in c("assembly", "full")) {
    kernel <- run(backend)
    expect_true(inherits(kernel, "error"), info = backend)
    expect_identical(class(kernel), class(reference), info = backend)
    expect_identical(
      conditionMessage(kernel),
      conditionMessage(reference),
      info = backend
    )
  }
})
