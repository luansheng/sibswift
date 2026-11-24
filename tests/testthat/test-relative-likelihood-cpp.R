test_that("relative C++ likelihoods match the R oracle across randomized inputs", {
  skip_if_not(is.loaded("relative_pair_loglik_cpp", PACKAGE = test_pkg_name()))
  set.seed(11409)
  for (iteration in seq_len(30L)) {
    n_marker <- sample(c(1L, 7L, 80L, 301L), 1L)
    n_test <- sample(c(1L, 2L, 9L, 31L), 1L)
    parent <- matrix(sample(c(0:2, NA_integer_), 2L * n_marker, replace = TRUE), 2L)
    test <- matrix(
      sample(c(0:2, NA_real_), n_test * n_marker, replace = TRUE), n_test,
      dimnames = list(paste0("T", seq_len(n_test)), paste0("M", seq_len(n_marker)))
    )
    test[1L, ] <- NA_real_
    af <- stats::runif(n_marker, 0.01, 0.99)
    error <- sample(c(0, 0.001, 0.02, 0.5, 0.9), n_marker, replace = TRUE)
    model <- .relative_parent_model(af, error)
    reference <- .relative_pair_loglik_r(parent[1L, ], parent[2L, ], test, model)
    compiled <- .relative_pair_loglik_cpp(parent[1L, ], parent[2L, ], test, model)
    expect_identical(dimnames(compiled), dimnames(reference))
    expect_identical(is.na(compiled), is.na(reference))
    expect_identical(is.nan(compiled), is.nan(reference))
    expect_identical(is.infinite(compiled), is.infinite(reference))
    expect_equal(compiled, reference, tolerance = 1e-10)
  }
})

test_that("relative likelihood dispatch honors the shared scoring backend", {
  skip_if_not(is.loaded("relative_pair_loglik_cpp", PACKAGE = test_pkg_name()))
  test <- matrix(c(0, NA, 1, 2, 0, NA), 2L, dimnames = list(c("A", "B"), NULL))
  model <- .relative_parent_model(rep(0.5, 3L), 0.02)
  sire <- c(0, NA, 2)
  dam <- c(1, 0, NA)
  reference <- .relative_pair_loglik_r(sire, dam, test, model)
  withr::local_options(sibswift.score_backend = "cpp")
  expect_equal(.relative_pair_loglik(sire, dam, test, model), reference, tolerance = 1e-10)
  testthat::local_mocked_bindings(
    .relative_pair_loglik_cpp = function(...) stop("The R path must not enter C++.")
  )
  withr::local_options(sibswift.score_backend = "R")
  expect_identical(.relative_pair_loglik(sire, dam, test, model), reference)
})

test_that("relative likelihood preserves impossible observations and empty dimensions", {
  skip_if_not(is.loaded("relative_pair_loglik_cpp", PACKAGE = test_pkg_name()))
  model <- .relative_parent_model(c(0, 1, 0.5), 0)
  for (test in list(
    matrix(c(2, 0, NA, 0, 2, NA, 1, 1, NA), 3L),
    matrix(c(NA_real_, NaN, 1, 0, 2, NA_real_), 2L),
    matrix(c(0L, 2L, 1L), 1L),
    matrix(numeric(), 0L, 3L),
    matrix(NA_real_, 1L, 3L)
  )) {
    reference <- .relative_pair_loglik_r(c(0, 2, NA), c(0, 2, NA), test, model)
    compiled <- .relative_pair_loglik_cpp(c(0, 2, NA), c(0, 2, NA), test, model)
    expect_identical(compiled, reference)
  }
  zero <- .relative_parent_model(numeric(), numeric())
  test <- matrix(numeric(), 2L, 0L)
  expect_identical(
    .relative_pair_loglik_cpp(numeric(), numeric(), test, zero),
    .relative_pair_loglik_r(numeric(), numeric(), test, zero)
  )
})

test_that("relative backend choice preserves discovery decisions in both layouts", {
  skip_if_not(is.loaded("relative_pair_loglik_cpp", PACKAGE = test_pkg_name()))
  sim <- simulate_sibswift_data(
    n_families = 2L, n_snps = 120L, n_offspring_per_family = 2L,
    n_ref_sibs_per_family = 2L, n_unknown = 0L, seed = 11409L
  )
  ids <- c(sim$true_parents$sire_id, sim$true_parents$dam_id)
  candidates <- .build_candidate_parents(
    role_table = data.frame(sample_id = ids, role = rep(c("SIRE", "DAM"), each = 2L)),
    genotype = sim$genotype
  )
  genotype <- rbind(sim$genotype, EMPTY = NA_real_)
  test_ids <- c(grep("_OFF", rownames(genotype), value = TRUE), "EMPTY")
  for (full in c(FALSE, TRUE)) {
    run <- function(backend) {
      withr::with_options(
        list(sibswift.score_backend = backend),
        sibswift_discover_parent_pairs(
          genotype, candidates,
          test_ids = test_ids, population_af = 0.5,
          min_effective_markers = 10L, store_full_matrices = full, backend = "cpp"
        )
      )
    }
    reference <- run("R")
    compiled <- run("cpp")
    for (field in c("candidate_id", "discovery_status", "reject_reason", "effective_marker_count")) {
      expect_identical(compiled$discovery[[field]], reference$discovery[[field]])
    }
    expect_equal(compiled$discovery, reference$discovery, tolerance = 1e-10)
    expect_equal(compiled$topk, reference$topk, tolerance = 1e-10)
    expect_identical(compiled$candidates, reference$candidates)
  }
})
