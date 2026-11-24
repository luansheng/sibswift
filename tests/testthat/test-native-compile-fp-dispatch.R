# Compile-FP false dispatch: auto must reach R, explicit native must stop.

.fp_dispatch_fixture <- function(seed = 20261122L, n_snps = 40L) {
  sim <- suppressMessages(simulate_sibswift_data(
    n_families = 2L,
    n_snps = n_snps,
    n_offspring_per_family = 3L,
    n_ref_sibs_per_family = 2L,
    n_unknown = 0L,
    missing_rate = 0,
    error_rate = 0,
    seed = seed
  ))
  # The two constructors are defined in helper-package.R; suppress only this test-only linter.
  list(
    sim = sim,
    parents = make_parents_object(sim$genotype, sim$parents), # nolint: object_usage_linter.
    ref_sibs = make_ref_sibs_object(sim$genotype, sim$ref_sibs), # nolint: object_usage_linter.
    test_ids = grep("_OFF", rownames(sim$genotype), value = TRUE)
  )
}

.fp_dispatch_off <- function(env = parent.frame()) {
  testthat::local_mocked_bindings(
    .sibswift_compile_fp_safe = function() FALSE,
    .package = "sibswift",
    .env = env
  )
}

test_that("relaxed-FP builds route public scoring routes to R", {
  .fp_dispatch_off()
  fixture <- .fp_dispatch_fixture()

  reference <- mendelian_conflict(
    fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "R"
  )
  automatic <- mendelian_conflict(
    fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "auto"
  )
  expect_identical(automatic, reference)
  expect_error(
    mendelian_conflict(
      fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "cpp"
    ),
    "relaxed floating-point"
  )

  reference <- ref_sib_ibs(
    fixture$sim$genotype, fixture$ref_sibs, fixture$test_ids, backend = "R"
  )
  automatic <- ref_sib_ibs(
    fixture$sim$genotype, fixture$ref_sibs, fixture$test_ids, backend = "auto"
  )
  expect_identical(automatic, reference)
  expect_error(
    ref_sib_ibs(
      fixture$sim$genotype, fixture$ref_sibs, fixture$test_ids, backend = "cpp"
    ),
    "relaxed floating-point"
  )

  reference <- sibswift_parent_likelihood(
    fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "R"
  )
  automatic <- sibswift_parent_likelihood(
    fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "auto"
  )
  expect_identical(automatic, reference)
  expect_error(
    sibswift_parent_likelihood(
      fixture$sim$genotype, fixture$parents, fixture$test_ids, backend = "cpp"
    ),
    "relaxed floating-point"
  )
})

test_that("posterior-predictive dispatch follows the same compile-FP gate", {
  .fp_dispatch_off()
  fixture <- .fp_dispatch_fixture()

  reference <- .family_predictive_scores(
    genotype = fixture$sim$genotype,
    parents = fixture$parents,
    test_ids = fixture$test_ids,
    error_rate = 0,
    backend = "R"
  )
  automatic <- .family_predictive_scores(
    genotype = fixture$sim$genotype,
    parents = fixture$parents,
    test_ids = fixture$test_ids,
    error_rate = 0,
    backend = "auto"
  )
  expect_identical(automatic$backend_used, "R")
  expect_identical(automatic$loglik, reference$loglik)
  expect_error(
    .family_predictive_scores(
      genotype = fixture$sim$genotype,
      parents = fixture$parents,
      test_ids = fixture$test_ids,
      error_rate = 0,
      backend = "cpp"
    ),
    "relaxed floating-point"
  )
})

test_that("score option and top-k dispatch follow the same gate", {
  .fp_dispatch_off()
  score_backend <- getFromNamespace(".score_backend", test_pkg_name())

  withr::local_options(sibswift.score_backend = "auto")
  expect_identical(score_backend("score_tests_block_cpp"), "R")
  expect_identical(score_backend("parent_loglik_block_cpp"), "R")
  expect_identical(score_backend("relative_pair_loglik_cpp"), "R")

  withr::local_options(sibswift.score_backend = "cpp")
  expect_error(
    score_backend("score_tests_block_cpp"),
    "relaxed floating-point"
  )

  scores <- matrix(
    c(5, 2, 3, 1),
    nrow = 2L,
    dimnames = list(c("T1", "T2"), c("F1", "F2"))
  )
  expect_no_error(sibswift_unknown_likelihood_ratio(scores, background = 0))
})

test_that("assignment auto uses R and explicit cpp fails before scoring", {
  .fp_dispatch_off()
  testthat::local_mocked_bindings(
    .predictive_scores_cpp = function(...) stop("NATIVE_PREDICTIVE_CALLED"),
    .topk_indices_cpp = function(...) stop("NATIVE_TOPK_CALLED"),
    .mendelian_conflict_cpp = function(...) stop("NATIVE_CONFLICT_CALLED"),
    .package = "sibswift"
  )
  fixture <- .fp_dispatch_fixture()

  automatic <- suppressMessages(sibswift_assign(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    backend = "auto",
    n_cores = 1L
  ))
  reference <- suppressMessages(sibswift_assign(
    fixture$sim$genotype,
    fixture$sim$parents,
    fixture$sim$ref_sibs,
    backend = "R",
    n_cores = 1L
  ))

  expect_identical(automatic$params$backend_used, "R")
  expect_identical(automatic$assignment, reference$assignment)
  expect_error(
    sibswift_assign(
      fixture$sim$genotype,
      fixture$sim$parents,
      fixture$sim$ref_sibs,
      backend = "cpp",
      n_cores = 1L
    ),
    "relaxed floating-point"
  )
})

test_that("parent-pair discovery auto uses R and explicit cpp stops", {
  .fp_dispatch_off()
  fixture <- .fp_dispatch_fixture()
  parent_ids <- c(fixture$sim$parents$sire_id, fixture$sim$parents$dam_id)
  candidates <- structure(
    data.frame(
      parent_id = parent_ids,
      role = rep(c("SIRE", "DAM"), each = nrow(fixture$sim$parents)),
      stringsAsFactors = FALSE
    ),
    class = c("sibswift_candidate_parents", "data.frame"),
    geno = fixture$sim$genotype[parent_ids, , drop = FALSE]
  )

  automatic <- suppressMessages(sibswift_discover_parent_pairs(
    fixture$sim$genotype,
    candidates,
    test_ids = fixture$test_ids[[1L]],
    population_af = rep(0.5, ncol(fixture$sim$genotype)),
    min_effective_markers = 10L,
    backend = "auto"
  ))
  expect_identical(automatic$params$backend_used, "R")

  expect_error(
    sibswift_discover_parent_pairs(
      fixture$sim$genotype,
      candidates,
      test_ids = fixture$test_ids[[1L]],
      population_af = rep(0.5, ncol(fixture$sim$genotype)),
      min_effective_markers = 10L,
      backend = "cpp"
    ),
    "relaxed floating-point"
  )
})

test_that("internal scan dispatch reports R and rejects cpp", {
  .fp_dispatch_off()
  scan_backend <- getFromNamespace(".x_scan_backend", test_pkg_name())
  expect_identical(scan_backend("auto"), "R")
  expect_identical(scan_backend("R"), "R")
  expect_error(scan_backend("cpp"), "relaxed floating-point")
})

test_that("direct wrappers and the H3 proof entry share the gate", {
  .fp_dispatch_off()
  scores <- matrix(
    1,
    nrow = 1L,
    dimnames = list("T1", "F1")
  )
  expect_error(
    .topk_indices_cpp(scores, "F1", 1L),
    "relaxed floating-point"
  )

  testthat::local_mocked_bindings(
    .h3_compile_fp_safe = function() FALSE,
    .package = "sibswift"
  )
  expect_error(
    .h3_primitive(1L, list()),
    "relaxed floating-point"
  )
})
